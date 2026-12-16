"""Which diseases the target-based drugging paradigm solves (#197): pathways tried and approved per disease, the
diseases labelled under #198's rules (preclin.disease_endpoint), and each labelled disease's two labels from the
published estimates (#195).

    python -m report.single_target

Pathways tried: the pathways (preclin.mechanism_pathway, kind specific) of every novel Phase 2 entry of 2008-2019 that
counts toward a mechanism in its atlas disease (preclin.atlas_member, excluded null). A tried pathway is approved in
the disease when an FDA-labelled entity acting through it is indicated for the disease (preclin.label_indication).

Pathways approved: every pathway of an entity whose current FDA label is indicated for the disease, any approval
year. An entity with no resolvable target counts toward the disease's labelled entities but no pathway, and the share
is reported. Every atlas disease with an FDA-labelled entity must have a row in
preclin.disease_endpoint (pipeline.single_target endpoints) whose tier matches its approved pathways today; the 18
diseases registered by hand keep their registered tier (original_set), and the outputs flag them. An atlas disease with
no FDA-labelled entity is tier no_approved_drug and unsolved.

Labels (rules in pipeline.single_target, registered in #198), computed here and not stored, for every disease with
status labelled. A mean_change disease is labelled on its estimated responder shares (estimated rows: the share
improving by at least the scale's MCID, from per-arm mean changes), and is cant_compare without them; its largest
standardised mean difference is shown as description either way, and its label is flagged estimated. Subgroup estimates are left out, since #198 reads a network meta-analysis, pooled trials or a whole
trial; a stack position held by a subgroup estimate takes the same pathway's whole-trial estimate instead
(whole_trial). One drug's effect is the placebo-adjusted share of a one-drug response estimate in naive patients
(percentage points / 100), or 1 - the ratio of a one-drug events (hazard) or rates (rate) estimate; the stack's is the
best multi-drug regimen's share in naive patients or stacked_rrr() of the events or rates stack
(preclin.mechanism_response). how_solved() is read at SOLVED_AT and SOLVED_SENSITIVITY. For a disease one drug does
not solve at SOLVED_AT, why_not_one_drug() takes the endpoint type, the retained effect of each crossover comparison
(prior failure share / naive share, naive share above zero) and combination_beats_single() over the disease's
preclin.combination_trial rows. Each risk factor -> outcome pair is read across from the pair estimates.

Sensitivity, not part of the registered rule: how_solved at SOLVED_AT using only estimates whose drugs all have an FDA
approval (an entity of preclin.fda_application_moiety, matched by name or alias).

Universe: every atlas disease, counted once (a same_patients row under the
disease counted in its place, an umbrella row under its atlas parts) as solved by one drug, solved by stacking,
unsolved with approved drugs, unsolved with no approved drug, no controlled evidence, or can't compare (not
comparable, or mean changes with no estimated share), at SOLVED_AT; numbers.json gives the counts with the estimated
labels and without them (estimated labels counted as can't compare).

Writes report/output/single_target/: shortlist.csv (every disease of preclin.disease_endpoint), universe.csv (every
atlas disease with its tier, outcome and best drug), universe_by_area.csv, tried_by_area.csv, labels.csv,
crossover.csv, pairs.csv, estimates.csv and numbers.json (label counts for the original 17, the 44 of the
all-qualifying-diseases pass, every labelled disease, and the universe). cohort tells the three passes apart:
original (the 17 registered by hand with three or more pathways), qualifying (the 27 added with three or more
pathways and a responder, event or rate endpoint from the endpoint decision) and remaining (the rest).
"""
from __future__ import annotations

import json
import os

import pandas as pd

from pipeline.single_target import (CROSSOVER_QUESTIONS, LABEL_ENTITY, PAIRS, SOLVED_AT, SOLVED_SENSITIVITY, TIERS,
                                    Endpoint, combination_beats_single, how_solved, labelled_diseases,
                                    labelled_pathways, pathway_counts, stacked_rrr, tier, universe_diseases,
                                    why_not_one_drug)
from report import frame

OUT = os.path.join(frame.REPO, "report", "output", "single_target")

TRIED_SQL = """SELECT a.mondo_id, i.label, i.area, a.entity_id, unnest(mp.pathways) AS pathway
               FROM preclin.atlas_member a JOIN preclin.atlas_indication i USING (mondo_id)
               JOIN preclin.mechanism_pathway mp ON mp.mechanism_key = a.mechanism_key
               WHERE a.excluded IS NULL AND mp.kind = 'specific'"""
ENDPOINTS_SQL = """SELECT mondo_id, disease, original_set, status, tier, endpoint_type, endpoint, weeks, duplicate_of,
                          conversion_decision_id IS NOT NULL AS converted, parts,
                          resolution_decision_id IS NOT NULL AS resolved, reason
                   FROM preclin.disease_endpoint ORDER BY original_set DESC, status, mondo_id"""
RESPONSES_SQL = """SELECT mondo_id, question, risk_factor_mondo_id, regimen, pathways, one_drug, endpoint, measure,
                          population, failed_pathway, background_pathways, stack_position, pair_key, estimate, ci_low,
                          ci_high, trial_weeks, per_unit, source_kind, source_name, pmid, drugs, subgroup, estimated
                   FROM preclin.mechanism_response ORDER BY mondo_id, question, response_id"""
APPROVED_NAMES_SQL = """SELECT DISTINCT lower(n) AS name FROM preclin.moiety m, unnest(m.name || coalesce(m.aliases, '{}')) n
                        WHERE EXISTS (SELECT 1 FROM preclin.fda_application_moiety a WHERE a.moiety_id = m.moiety_id)"""
LABELLED_NAMES_SQL = f"""SELECT DISTINCT li.mondo_id, lower(n) AS name
                         FROM preclin.label_indication li JOIN {LABEL_ENTITY} le USING (set_id)
                         JOIN preclin.moiety m USING (moiety_id), unnest(m.name || coalesce(m.aliases, '{{}}')) n"""
SOURCE_RANK = {"nma": 0, "pooled_trials": 1, "trial": 2}
COMBOS_SQL = "SELECT mondo_id, relation, result, stopped_for_safety FROM preclin.combination_trial"
THRESHOLDS = (SOLVED_AT, *SOLVED_SENSITIVITY)
RATIO_QUESTIONS = ("events", "rates")


def cohort(original_set: bool, disease_tier: str, status: str, endpoint_type: str | None, converted: bool) -> str:
    """Which pass labelled a disease: original (the 17 registered by hand with three or more pathways), qualifying
    (#208's 27: three or more pathways, a responder, event or rate endpoint from the endpoint decision), remaining."""
    if original_set and disease_tier == "three_or_more":
        return "original"
    if (not original_set and disease_tier == "three_or_more" and status == "labelled" and not converted
            and endpoint_type != "mean_change"):
        return "qualifying"
    return "remaining"


def shortlist_table(tried: pd.DataFrame, approved: pd.DataFrame, endpoints: pd.DataFrame) -> pd.DataFrame:
    """Per disease of preclin.disease_endpoint: its status, tier and endpoint, pathways tried in 2008-2019 and how many
    reached approval, approved pathways of any year, labelled entities without a pathway, and the tier today's labels
    give it (tier_today)."""
    out = []
    for e in endpoints.itertuples():
        a = approved[approved.mondo_id == e.mondo_id]
        ok = sorted({p for ps in a.pathways for p in ps})
        t = sorted(set(tried.loc[tried.mondo_id == e.mondo_id, "pathway"]))
        out.append({"mondo_id": e.mondo_id, "disease": e.disease, "original_set": e.original_set,
                    "cohort": cohort(e.original_set, e.tier, e.status, e.endpoint_type, e.converted),
                    "status": e.status, "tier": e.tier, "endpoint_type": e.endpoint_type, "endpoint": e.endpoint,
                    "weeks": e.weeks, "duplicate_of": e.duplicate_of, "converted": e.converted,
                    "resolved": e.resolved, "parts": "; ".join(e.parts) if e.parts is not None else None,
                    "tried_pathways": len(t), "tried_approved": len(set(t) & set(ok)), "approved_pathways": len(ok),
                    "labelled_entities": len(a), "labelled_without_pathway": int((a.kind != "specific").sum()),
                    "tier_today": tier(len(ok) if len(a) else None), "approved": "; ".join(ok),
                    "reason": e.reason})
    return pd.DataFrame(out)


def tried_by_area(tried: pd.DataFrame) -> pd.DataFrame:
    """Per disease area: diseases, and the median and range of distinct pathways tried per disease in 2008-2019, areas with
    most diseases first."""
    per = tried.groupby(["area", "mondo_id"]).pathway.nunique().rename("pathways").reset_index()
    g = per.groupby("area").pathways
    t = pd.DataFrame({"diseases": g.size(), "median_pathways": g.median(), "max_pathways": g.max()}).reset_index()
    return t.sort_values("diseases", ascending=False)


def effect(measure: str, estimate: float) -> float:
    """An estimate on the labels' common scale: a share in percentage points as a fraction, a hazard or rate ratio as
    1 - the ratio."""
    return estimate / 100 if measure == "share" else 1 - estimate


def whole_trial(rows: pd.DataFrame) -> pd.DataFrame:
    """A disease's estimates without subgroup estimates. A stack position held by a subgroup estimate takes the
    whole-trial estimate of the same pathways instead: the preferred source kind (network meta-analysis, pooled trials,
    trial), then the longest trial; the position is dropped when there is none."""
    whole = rows[~rows.subgroup]
    out = [whole]
    for _, r in rows[rows.subgroup & rows.stack_position.notna()].iterrows():
        same = whole[whole.question.eq(r.question) & whole.stack_position.isna()
                     & whole.pathways.map(lambda ps: sorted(ps) == sorted(r.pathways)).astype(bool)]
        if len(same):
            best = same.assign(rank=same.source_kind.map(SOURCE_RANK), weeks=-same.trial_weeks.fillna(0)) \
                       .sort_values(["rank", "weeks"]).iloc[0]
            out.append(best.drop(["rank", "weeks"]).to_frame().T.assign(stack_position=r.stack_position))
    return pd.concat(out).astype({"one_drug": bool, "estimate": float})


def one_drug_effects(rows: pd.DataFrame) -> pd.DataFrame:
    """A disease's one-drug estimates that count toward how_solved, with their effect, largest first: response rows in
    naive patients and every events or rates row (each against placebo, on whatever background)."""
    r = rows[rows.one_drug & ((rows.question.eq("response") & rows.population.eq("naive"))
                              | rows.question.isin(RATIO_QUESTIONS))].copy()
    r["effect"] = [effect(m, e) for m, e in zip(r.measure, r.estimate)]
    return r.sort_values("effect", ascending=False)


def stack_effect(rows: pd.DataFrame) -> tuple[float | None, str]:
    """The best multi-drug regimen's effect and its description: for events or rates, stacked_rrr() of the stack's
    ratios in position order; otherwise the largest share of a multi-drug response regimen in naive patients."""
    chain = rows[rows.question.isin(RATIO_QUESTIONS) & rows.stack_position.notna()].sort_values("stack_position")
    if len(chain):
        return stacked_rrr(list(chain.estimate)), " + ".join(chain.regimen)
    multi = rows[rows.question.eq("response") & rows.population.eq("naive") & ~rows.one_drug]
    if multi.empty:
        return None, ""
    best = multi.loc[multi.estimate.idxmax()]
    return best.estimate / 100, best.regimen


def crossover_pairs(rows: pd.DataFrame) -> pd.DataFrame:
    """One row per crossover comparison: the pathway failed, the next regimen, its prior-failure and naive shares, and
    the retained effect (prior / naive; null when the naive share is not above zero)."""
    out = []
    for key, g in rows[rows.question.isin(CROSSOVER_QUESTIONS)].groupby("pair_key"):
        prior = g[g.population.eq("prior_failure")]
        naive = g[g.population.eq("naive")]
        if prior.empty or naive.empty:
            continue
        p, n = prior.iloc[0], naive.iloc[0]
        out.append({"pair_key": key, "failed_pathway": p.failed_pathway, "regimen": p.regimen,
                    "pathways": "; ".join(p.pathways), "endpoint": p.endpoint, "prior_failure": p.estimate,
                    "naive": n.estimate, "retained": p.estimate / n.estimate if n.estimate > 0 else None,
                    "source": f"{p.source_name} / {n.source_name}"})
    return pd.DataFrame(out, columns=["pair_key", "failed_pathway", "regimen", "pathways", "endpoint",
                                      "prior_failure", "naive", "retained", "source"])


def best_smd(rows: pd.DataFrame) -> pd.Series | None:
    """A mean_change disease's one-drug estimate with the largest standardised mean difference against placebo."""
    smd = rows[rows.question.eq("smd") & rows.one_drug]
    return smd.loc[smd.estimate.idxmax()] if len(smd) else None


def disease_labels(rows: pd.DataFrame, combos: list[dict], kind: str, approved_pathways: int) -> dict:
    """Both labels of one disease from its estimates, its combination trials, its endpoint type and its tier: how
    solved at each threshold, the best one drug and the pathways it spans, the stack, and why one drug is not enough
    where it is not at SOLVED_AT. A mean_change disease reads its estimated shares (estimated true when it has any)
    and shows its largest standardised mean difference (best_smd); without estimated shares its best one drug is the
    drug with that SMD."""
    rows = whole_trial(rows)
    ones = one_drug_effects(rows)
    stack, stack_regimen = stack_effect(rows)
    smd = best_smd(rows) if kind == "mean_change" else None
    best = ones.iloc[0] if len(ones) else smd
    labels = {t: how_solved(kind, list(ones.effect), stack, t) for t in THRESHOLDS}
    retained = [r for r in crossover_pairs(rows).retained if r is not None and not pd.isna(r)]
    beats = combination_beats_single(combos)
    solved_alone = labels[SOLVED_AT] == "solved_by_one_drug"
    return {**{f"how_solved_{round(t * 100)}": labels[t] for t in THRESHOLDS},
            "estimated": kind == "mean_change" and labels[SOLVED_AT] != "cant_compare",
            "best_one_drug": best.regimen if best is not None else None,
            "best_one_drug_effect": round(float(ones.iloc[0].effect), 3) if len(ones) else None,
            "best_smd": round(float(smd.estimate), 3) if smd is not None else None,
            "best_one_drug_pathways": len(best.pathways) if best is not None else None,
            "stack": stack_regimen or None, "stack_effect": round(stack, 3) if stack is not None else None,
            "crossover_pairs": len(retained),
            "median_retained": round(float(pd.Series(retained).median()), 2) if retained else None,
            "combination_beats_single": beats,
            "why_not_one_drug": None if solved_alone else why_not_one_drug(kind, approved_pathways, retained, beats)}


def drug_names(drugs: list[str]) -> str:
    """How an estimate's drugs are named in a figure: the drugs, or the first with 'class' for a pooled class."""
    return " + ".join(drugs) if len(drugs) <= 2 else f"{drugs[0]} class"


def shown_drugs(rows: pd.DataFrame, labelled: set[str]) -> dict:
    """What a figure shows for a disease: its best single drug among those with a current FDA label for this
    disease (labelled: their lower-case names and aliases) with its effect, so that a drug tried in the disease but
    labelled for another does not stand for it, and the drugs of its stack (stack_effect)."""
    rows = whole_trial(rows)
    ones = one_drug_effects(rows)
    ones = ones[ones.drugs.map(lambda d: fda_approved(d, labelled)).astype(bool)]
    chain = rows[rows.question.isin(RATIO_QUESTIONS) & rows.stack_position.notna()].sort_values("stack_position")
    multi = rows[rows.question.eq("response") & rows.population.eq("naive") & ~rows.one_drug]
    stack = ([d for ds in chain.drugs for d in ds] if len(chain) else
             list(multi.loc[multi.estimate.idxmax()].drugs) if len(multi) else [])
    return {"best_labelled_drug": drug_names(list(ones.iloc[0].drugs)) if len(ones) else None,
            "best_labelled_effect": round(float(ones.iloc[0].effect), 3) if len(ones) else None,
            "stack_drugs": " + ".join(dict.fromkeys(stack)) or None}


def fda_approved(drugs: list[str], approved: set[str]) -> bool:
    """Whether every drug of an estimate has an FDA approval (approved: lower-case names and aliases of approved
    entities)."""
    return all(d.strip().lower() in approved for d in drugs)


def label_table(responses: pd.DataFrame, combos: pd.DataFrame, approved: set[str],
                diseases: dict[str, Endpoint], cohorts: dict[str, str],
                labelled: dict[str, set[str]]) -> pd.DataFrame:
    """labels.csv: disease_labels() for every labelled disease, with its tier and cohort and flagged when it is one of
    the 18 registered by hand (original_set), and the sensitivity label at SOLVED_AT from estimates whose drugs all
    have an FDA approval, and what a figure shows for it (shown_drugs; labelled: disease -> names of its labelled
    drugs)."""
    out = []
    for mondo_id, e in diseases.items():
        rows = responses[responses.mondo_id.eq(mondo_id) & responses.question.ne("pair")]
        trials = combos[combos.mondo_id.eq(mondo_id)].to_dict("records")
        fda = disease_labels(rows[rows.drugs.map(lambda d: fda_approved(d, approved)).astype(bool)], trials, e.kind,
                             e.pathways)
        out.append({"mondo_id": mondo_id, "disease": e.disease, "original_set": e.original,
                    "cohort": cohorts[mondo_id], "tier": e.tier, "endpoint": e.kind,
                    "endpoint_name": e.endpoint, "estimates": len(rows),
                    "approved_pathways": e.pathways, **disease_labels(rows, trials, e.kind, e.pathways),
                    "how_solved_50_fda_approved_only": fda["how_solved_50"],
                    "best_one_drug_fda_approved_only": fda["best_one_drug"],
                    **shown_drugs(rows, labelled.get(mondo_id, set()))})
    return pd.DataFrame(out)


def pair_table(responses: pd.DataFrame, labels: pd.DataFrame) -> pd.DataFrame:
    """pairs.csv: per risk factor -> outcome pair, the risk factor's label and best one drug, the outcome-event effect
    of the drug read across (with trial length and the risk-factor change it achieved), the outcome's own label, and
    the Mendelian randomisation estimates of lifelong lowering."""
    by = labels.set_index("mondo_id")
    out = []
    for risk, outcome in PAIRS:
        p = responses[responses.question.eq("pair") & responses.mondo_id.eq(outcome)
                      & responses.risk_factor_mondo_id.eq(risk)]
        trial = p[p.population.ne("lifelong_genetic") & ~p.subgroup]
        mr = p[p.population.eq("lifelong_genetic")]
        t = trial.iloc[0] if len(trial) else None
        out.append({"risk_factor": by.loc[risk, "disease"], "outcome": by.loc[outcome, "disease"],
                    "risk_factor_label": by.loc[risk, "how_solved_50"],
                    "risk_factor_best": by.loc[risk, "best_one_drug"],
                    "risk_factor_effect": by.loc[risk, "best_one_drug_effect"],
                    "outcome_drug": t.regimen if t is not None else None,
                    "outcome_hr": t.estimate if t is not None else None,
                    "outcome_risk_reduction": round(1 - t.estimate, 3) if t is not None else None,
                    "trial_weeks": t.trial_weeks if t is not None else None,
                    "risk_factor_change": t.per_unit if t is not None else None,
                    "outcome_label": by.loc[outcome, "how_solved_50"],
                    "mendelian_randomisation": "; ".join(
                        f"{m.measure} {m.estimate:g} {m.per_unit or ''} ({m.source_name})".replace("  ", " ")
                        for m in mr.itertuples()) or None})
    return pd.DataFrame(out)


UNIVERSE_OUTCOMES = ("solved_by_one_drug", "solved_by_stacking", "unsolved_with_drugs", "no_approved_drug",
                     "no_controlled_evidence", "cant_compare")


def universe_outcome(disease_tier: str, status: str | None, how: str | None, source: str = "atlas") -> str | None:
    """Where a disease is counted in the universe, from its tier, its preclin.disease_endpoint status (None without a
    row), its how-solved label and its source: None for a disease counted under others (same_patients, umbrella). An
    older indication (pipeline.single_target.universe_diseases) entered on an FDA-approved programme, so without a
    current FDA label for it its approvals are no longer on a label (no_current_label), not missing."""
    if disease_tier == "no_approved_drug":
        return "no_current_label" if source == "older" else "no_approved_drug"
    if status in ("same_patients", "umbrella"):
        return None
    if status == "no_controlled_evidence":
        return "no_controlled_evidence"
    if status == "not_comparable" or how == "cant_compare":
        return "cant_compare"
    return "unsolved_with_drugs" if how == "unsolved" else how


def universe_table(universe: pd.DataFrame, approved: pd.DataFrame, short: pd.DataFrame,
                   labels: pd.DataFrame) -> pd.DataFrame:
    """universe.csv: every disease of the single-drug set (atlas and older) with its source, area,
    programs, approved pathways, tier, status,
    the diseases it is counted under (same_patients, umbrella), its labels and best drug, whether its label is
    estimated, and its universe outcome at each threshold (outcome_50 at SOLVED_AT). A disease without a preclin.disease_endpoint row has no FDA-labelled entity."""
    counts = pathway_counts(approved)
    rows = short.set_index("mondo_id")
    lab = labels.set_index("mondo_id")
    out = []
    for u in universe.sort_values(["area", "disease"]).itertuples():
        r = rows.loc[u.mondo_id] if u.mondo_id in rows.index else None
        lb = lab.loc[u.mondo_id] if u.mondo_id in lab.index else None
        disease_tier = r.tier if r is not None else tier(None)
        rec = {"mondo_id": u.mondo_id, "disease": u.disease, "source": u.source, "area": u.area,
               "programs": u.n_programs,
               "approved_pathways": counts.get(u.mondo_id, 0), "tier": disease_tier,
               "original_set": bool(r is not None and r.original_set),
               "cohort": r.cohort if r is not None else "remaining",
               "status": r.status if r is not None else "no_approved_drug",
               "counted_under": (r.parts if r.status == "umbrella" else r.duplicate_of) if r is not None else None,
               "endpoint_type": r.endpoint_type if r is not None else None,
               "endpoint": r.endpoint if r is not None else None}
        for t in THRESHOLDS:
            col = f"how_solved_{round(t * 100)}"
            how = lb[col] if lb is not None else None
            rec[col] = how if r is not None else "unsolved"
            rec[f"outcome_{round(t * 100)}"] = universe_outcome(disease_tier, rec["status"], how, u.source)
        for col in ("why_not_one_drug", "best_one_drug", "best_one_drug_effect", "best_smd", "stack", "stack_effect",
                    "best_labelled_drug", "best_labelled_effect", "stack_drugs"):
            rec[col] = lb[col] if lb is not None else None
        rec["estimated"] = bool(lb is not None and lb["estimated"])
        out.append(rec)
    return pd.DataFrame(out)


def universe_counts(u: pd.DataFrame) -> dict:
    """Universe outcomes at each threshold, and at SOLVED_AT by tier and by area, each disease counted once."""
    once = u[u.outcome_50.notna()]
    return {"diseases": len(u), "counted_once": len(once), "counted_under_another": int(u.outcome_50.isna().sum()),
            **{f"outcome_{round(t * 100)}": once[f"outcome_{round(t * 100)}"].value_counts().to_dict()
               for t in THRESHOLDS},
            "by_tier": {t: g.outcome_50.value_counts().to_dict() for t, g in once.groupby("tier")},
            "why_not_one_drug": once.why_not_one_drug.dropna().value_counts().to_dict()}


def without_estimated(t: pd.DataFrame) -> pd.DataFrame:
    """A labels or universe table with every estimated label read as cant_compare (how_solved_* and, in the universe,
    outcome_*), and why one drug is not enough not_assessed, as before the shares were estimated."""
    t = t.copy()
    for col in [c for c in t.columns if c.startswith(("how_solved_", "outcome_")) and "fda" not in c]:
        t.loc[t.estimated, col] = "cant_compare"
    t.loc[t.estimated, "why_not_one_drug"] = "not_assessed"
    return t


def universe_by_area(u: pd.DataFrame) -> pd.DataFrame:
    """universe_by_area.csv: per area, diseases counted once by tier (tier_*) and by outcome at SOLVED_AT."""
    once = u[u.outcome_50.notna()]
    by_tier = pd.crosstab(once.area, once.tier).reindex(columns=list(TIERS), fill_value=0).add_prefix("tier_")
    by_outcome = pd.crosstab(once.area, once.outcome_50).reindex(columns=list(UNIVERSE_OUTCOMES), fill_value=0)
    t = by_tier.join(by_outcome)
    t.insert(0, "diseases", by_tier.sum(axis=1))
    return t.sort_values("diseases", ascending=False).reset_index()


def label_counts(labels: pd.DataFrame) -> dict:
    """How solved at each threshold and why one drug is not enough, as counts."""
    return {**{f"how_solved_{round(t * 100)}": labels[f"how_solved_{round(t * 100)}"].value_counts().to_dict()
               for t in THRESHOLDS},
            "estimated": int(labels.estimated.sum()),
            "why_not_one_drug": labels.why_not_one_drug.dropna().value_counts().to_dict(),
            "how_solved_50_fda_approved_only": labels.how_solved_50_fda_approved_only.value_counts().to_dict()}


def main() -> None:
    tried = frame.query(TRIED_SQL)
    endpoints = frame.query(ENDPOINTS_SQL)
    with frame.connection().cursor() as cur:
        universe = universe_diseases(cur).rename(columns={"label": "disease"})
    with frame.connection().cursor() as cur:
        approved = labelled_pathways(cur)
        diseases = labelled_diseases(cur)
    short = shortlist_table(tried, approved, endpoints)
    area = tried_by_area(tried)
    stale = short[~short.original_set & short.tier.ne(short.tier_today)]
    unread = sorted(set(approved.mondo_id) & set(universe.mondo_id) - set(short.mondo_id))
    if len(stale) or unread:
        raise SystemExit(f"preclin.disease_endpoint is behind the labels: {stale.disease.tolist()} changed tier and "
                         f"{unread} have labelled drugs without a row; run pipeline.single_target endpoints")
    responses = frame.query(RESPONSES_SQL)
    labels = label_table(responses, frame.query(COMBOS_SQL), set(frame.query(APPROVED_NAMES_SQL).name), diseases,
                         dict(zip(short.mondo_id, short.cohort)),
                         frame.query(LABELLED_NAMES_SQL).groupby("mondo_id").name.agg(set).to_dict())
    pairs = pair_table(responses, labels)
    crossover = pd.concat([crossover_pairs(responses[responses.mondo_id.eq(m) & ~responses.subgroup]).assign(mondo_id=m)
                           for m, e in diseases.items() if e.kind == "responder"])
    full = universe_table(universe, approved, short, labels)
    by_area = universe_by_area(full)
    os.makedirs(OUT, exist_ok=True)
    short.to_csv(os.path.join(OUT, "shortlist.csv"), index=False)
    full.to_csv(os.path.join(OUT, "universe.csv"), index=False)
    by_area.to_csv(os.path.join(OUT, "universe_by_area.csv"), index=False)
    area.to_csv(os.path.join(OUT, "tried_by_area.csv"), index=False)
    labels.to_csv(os.path.join(OUT, "labels.csv"), index=False)
    pairs.to_csv(os.path.join(OUT, "pairs.csv"), index=False)
    crossover.to_csv(os.path.join(OUT, "crossover.csv"), index=False)
    responses.to_csv(os.path.join(OUT, "estimates.csv"), index=False)
    rows = short[~short.original_set]
    numbers = {"rows": len(rows), "rows_by_tier_and_status": {t: g.status.value_counts().to_dict()
                                                             for t, g in rows.groupby("tier")},
               "converted": short[short.converted].endpoint_type.fillna("not_comparable").value_counts().to_dict(),
               "resolved": short[short.resolved].assign(
                   to=lambda d: d.endpoint_type.where(d.status.eq("labelled"), d.status)).to.value_counts().to_dict(),
               "labelled_by_endpoint": labels.endpoint.value_counts().to_dict(),
               "original_meeting_rule_today": int((short.cohort.eq("original")
                                                   & short.tier_today.eq("three_or_more")).sum()),
               "atlas_diseases": int(tried.mondo_id.nunique()),
               "labelled_entities": int(approved.moiety_id.nunique()),
               "labelled_without_pathway": int(approved.loc[approved.kind != "specific", "moiety_id"].nunique()),
               "estimates": len(responses), "estimates_by_question": responses.question.value_counts().to_dict(),
               "subgroup_estimates": int(responses.subgroup.sum()),
               "crossover_comparisons": int(crossover.retained.notna().sum()),
               "labelled": {"diseases": len(labels), **label_counts(labels)},
               "labelled_without_estimated": {"diseases": len(labels), **label_counts(without_estimated(labels))},
               "qualifying_44": {"diseases": int(labels.cohort.ne("remaining").sum()),
                                 **label_counts(labels[labels.cohort.ne("remaining")])},
               "original_17": {"diseases": int(labels.cohort.eq("original").sum()),
                               **label_counts(labels[labels.cohort.eq("original")])},
               "universe": universe_counts(full),
               "universe_without_estimated": universe_counts(without_estimated(full))}
    with open(os.path.join(OUT, "numbers.json"), "w") as f:
        json.dump(numbers, f, indent=2)
    print(labels.drop(columns="mondo_id").to_string(index=False))
    print(pairs.to_string(index=False))
    print(by_area.to_string(index=False))
    print(json.dumps(numbers, indent=2))


if __name__ == "__main__":
    main()
