"""What first proposed a target for a disease, and how often its programs stopped because the target was not causal:
the registered step 6 of issue #146, hypothesis O1.

    python -m report.target_origin

Cohort: the US-developed Phase 2 and 3 entries 2008-2019 of report.evidence_lines.build, with each entry's traced stop
split into failure modes as in report.failure_modes (with_modes). Phase 1 entries are left out: no Phase 1 stop has a
target-history row (preclin.stop_target_history), so none can stop as "target not causal".

Origin of an entry. An entry's pairs are its entity's primary target genes (pipeline.target_history.targets) crossed
with its program's disease, each a row of preclin.target_disease with its labelled origin
(preclin.target_disease_origin, basis labelled). An entry takes the one origin all its pairs share; otherwise it gets a
status that keeps it out of every origin group (entry_origin, in this order):
- pathogen: the entity acts on a pathogen (preclin.moiety.target_kind), so it has no human target and no pair;
- no_target: no human primary target (no single target, or unknown);
- supporting_role: in this program the entity only supports another treatment (preclin.program_role: it protects
  against another drug's harm, is hormone add-back, raises another drug's exposure, or prevents a complication of
  another treatment), so it tests no hypothesis about its target in the disease;
- validated_at_entry: a pair was already validated at entry (preclin.target_disease.validated_at_entry);
- no_pair: its program has no disease, or none of its gene-disease pairs is in preclin.target_disease;
- unlabelled: a pair has no labelled origin (it was first tested before 2008, or is not in the hub);
- mixed: its pairs carry different origins.
A pair's origin enters the test only as stored, which is a stated or pattern label the check supported (any other row
holds unclear, disputed or not_reached).

O1 (registered 2026-11-19): the adjusted risk ratio of a "target not causal" stop (report.engaged_modes) per entry for
entries whose origin is an observational biomarker association or a diseased-tissue change against entries whose origin
is human genetics, each of the two also alone; modified Poisson clustered by primary-target set
(report.section3.estimate), adjusted for disease area, modality, entry period, novelty and phase (COVARS). Sensitivities
(contrasts): unclear entries added to each compared group in turn, and again with the disputed and not_reached entries
(UNSETTLED), which the registration's unclear held before the check stored them apart; Phase 2 entries only; labels from sources of any
date, which also admits the labels the check failed only because a source was dated in or after the pair's first
entry year (any_date_labels). Descriptive: for every origin and status, the entries' failure modes and approval; for
every labelled pair, origin and discovery route by disease area and entry period.

Descriptive, not registered (descriptive_contrasts): the O1 contrasts with two other outcomes, a not-causal stop by the
stop's own verdict (STRICT) and a stop whose target never worked in this disease (NEVER_WORKED). An origin of an earlier
drug for another disease (CIRCULAR_ORIGINS) is the target's record the not-causal rule reads; it is reported alone.

Circularity check, not registered (first_in_class): the registered contrasts and the route contrasts among entries
whose target had no FDA-approved drug for any disease at entry, where the record the not-causal rule reads (an
approval for another disease) cannot be known at entry.

Descriptive, not registered (route_contrasts): for each route of target selection (ROUTES) and the genetic routes
pooled, the crude risk ratio of approval (APPROVED) and of a not-causal stop (OUTCOME) against every other settled
origin, CIRCULAR_ORIGINS left out of the not-causal comparisons, and as a robustness check the same ratio adjusted
for COVARS; a program that stopped although its target was causal counts as not stopping for a non-causal target.
How each route's entries and those of its comparison spread over the levels of COVARS is route_composition.
The same contrasts, their composition and their strata are also fitted on every Phase 2 and 3 entry of the window,
developed in the US or not (the files ending ALL_PROGRAMS): the programs the counts of targets below are drawn from,
since a target is counted wherever it was first tested, and the cohort of the paper's figures and tables. Programs not
developed in the US seldom seek FDA approval, so approval is rarer in this cohort; the ratios compare routes within it.

What first proposed the target (origin_counts): counted per target, not per gene. Within each disease, the
genes one drug acting on the disease carries as primary targets form one drug group (drug_groups: a receptor complex,
a multi-kinase inhibitor's kinases), which takes the earliest settled origin of its pairs (group_frame); groups are
built from the pairs the latest build still finds (current) and counted against those a supported label settles (any
origin but UNSETTLED), with the genetic origins (GENETIC) together. The pair counts are kept beside them
(origins_pairs). Descriptive, not registered: the route contrasts with entries taking their drug group's origin
(routes_drug_groups), and without entries whose drug is itself the missing gene product (REPLACEMENT;
routes_without_replacement). The route contrasts are also fitted within each disease class of the disease map
(preclin.disease_class; route_contrasts_by_class.csv) and within each disease area (bio_area;
route_contrasts_by_area.csv), for strata with at least MIN_STRATUM_ENTRIES entries; estimate leaves a stratum's ratio
empty when it has too few exposed targets or no events in an arm.

Writes report/output/target_origin/: by_origin.csv, tests.csv, origin_counts.csv, origin_by_area.csv,
origin_by_period.csv, origin_trend.csv, origin_trend_by_year.csv, trend_targets.csv (the drug groups behind the
trend, one row each with disease, origin, year and approval), route_by_area.csv, route_by_period.csv, route_contrasts.csv,
route_composition.csv, route_contrasts_by_class.csv, route_contrasts_by_area.csv, the four route files again for
every entry (ALL_PROGRAMS) and numbers.json.
"""
from __future__ import annotations

import json
import os

import pandas as pd
from statsmodels.stats.proportion import proportion_confint

from pipeline.stops import keys
from pipeline.target_history import targets
from pipeline.target_origin import approval_fact, current_origin
from report import frame
from report.engaged_modes import ENGAGED_MODES, engaged_modes
from report.evidence_analysis import COVARS_23, traced_stops
from report.evidence_lines import build, us
from report.failure_modes import with_modes
from report.section3 import ERA_BINS, ERA_LABELS, Evidence, estimate, jsonable

OUT = os.path.join(frame.REPO, "report", "output", "target_origin")
COVARS = tuple(c for c in COVARS_23 if c != "precedent")  # the registered set, plus phase for the pooled phases
OUTCOME = "mode_not_causal"
# Descriptive outcomes beside the registered one (history_outcomes), each among the engaged-without-benefit stops:
# not causal by the verdict read from the stop's own sources (target_not_causal), not from the target's fate alone;
# and the target never worked in this disease, by its fate whatever the mode.
STRICT = "not_causal_by_verdict"
NEVER_WORKED = "target_never_worked_here"
NEVER_WORKED_FATES = ("worked_elsewhere_only", "worked_related", "never_worked_single", "never_worked_tried_again")
# An origin that is the target's record the not_causal rule reads: a drug on the target approved for another disease
# is the worked_elsewhere_only fate before entry, so its stops are not causal largely by construction. It is reported
# on its own, compared with the other origins on approval only, and in no group a not-causal comparison draws on.
CIRCULAR_ORIGINS = ("earlier_drug_other_disease",)
MODES = [f"mode_{m}" for m in ENGAGED_MODES]
# Statuses that keep an entry out of every origin group (entry_origin), in the order they are assigned
STATUSES = ("pathogen", "no_target", "supporting_role", "validated_at_entry", "no_pair", "unlabelled", "mixed")
# The origins a pair carries when no supported label settles it (they enter the test only in its sensitivities)
UNSETTLED = ("unclear", "disputed", "not_reached")
# The two pilot gates' results (pipeline.target_origin gate), kept beside the run's audit
GATES = {"set_a": "report/audits/target_origin_gate_set_a.json", "set_b": "report/audits/target_origin_gate.json"}
# Origins that are genetics of any kind: inherited human variants, the tumour's own mutations, and mouse genetics
GENETIC = ("human_genetics", "tumour_genetics", "mouse_genetics")
EXPOSED = ("observational_biomarker", "diseased_tissue")
REFERENCE = ("human_genetics",)
# The routes of target selection compared with every other settled origin (route_contrasts), and the genetic routes
# pooled under "genetics"; each also against approval of the program (APPROVED, approval_date not null)
ROUTES = {"genetics": ("human_genetics", "tumour_genetics"),
          **{o: (o,) for o in ("human_genetics", "tumour_genetics", "diseased_tissue", "human_cell_perturbation",
                               "cell_line_perturbation", "mouse_genetics", "animal_model_pharmacology",
                               "observational_biomarker", "clinical_observation", "earlier_drug_other_disease")}}
APPROVED = "approved"
ALL_PROGRAMS = "_all_programs"  # suffix of the route files fitted on every entry, developed in the US or not
RATIO = ("rr", "lo", "hi", "p")  # a contrast's risk ratio, its 95% interval and p
# The routes whose covariate composition numbers.json carries (all are in route_composition.csv)
COMPOSITION_ROUTES = ("genetics", "human_genetics")
MIN_STRATUM_ENTRIES = 50  # entries below which a stratum's route contrasts are not fitted
CLASS_SQL = "SELECT mondo_id, class FROM preclin.disease_class"
# Registered contrasts: name -> (exposed origins, reference origins)
CONTRASTS = {"o1": (EXPOSED, REFERENCE),
             "observational_biomarker": (("observational_biomarker",), REFERENCE),
             "diseased_tissue": (("diseased_tissue",), REFERENCE)}

ORIGINS_SQL = """SELECT h.ensembl_id, h.mondo_id, h.first_entry, h.validated_at_entry, h.current, h.programs,
                        h.cde_trials, o.origin, o.origin_year,
                        o.grade,
                        o.check_outcome, o.discovery_route, a.bio_area
                 FROM preclin.target_disease h
                 LEFT JOIN preclin.target_disease_origin o
                   ON (o.ensembl_id, o.mondo_id) = (h.ensembl_id, h.mondo_id) AND o.basis = 'labelled'
                 LEFT JOIN preclin.mondo_bio_area a ON a.mondo_id = h.mondo_id"""
# The genes each drug acting on a disease (program_role acts_on_disease, or a CDE registration's drug acting on its
# disease) carries as primary targets: genes one drug acts on together in one disease are one drug group (drug_groups)
GROUP_LINKS_SQL = """SELECT r.moiety_id::text AS moiety_id, r.mondo_id, t.ensembl_id FROM preclin.program_role r
                     JOIN preclin.moiety_target mt ON mt.moiety_id = r.moiety_id AND mt.is_primary
                     JOIN public.targets t ON t.id = mt.target_id
                     WHERE r.role = 'acts_on_disease' AND t.ensembl_id IS NOT NULL
                     UNION
                     SELECT coalesce(c.moiety_id::text, 'cde:' || lower(c.drug_en)), c.mondo_id, unnest(c.ensembl_ids)
                     FROM preclin.cde_trial_resolution c
                     WHERE c.industry AND c.role = 'acts_on_disease' AND c.mondo_id IS NOT NULL"""
# The action of a drug that is itself the missing gene product (enzyme or factor replacement, gene therapy), whose
# genetic origin is the deficiency it replaces; the genetics route is also compared without these entries
REPLACEMENT = "replacement"
# Order in which an unsettled origin stands for a drug group none of whose pairs is settled
UNSETTLED_ORDER = ("unclear", "disputed", "not_reached")
# Follow-up for the trend in targets (trend): a drug group first tested by the end of the window has had it by the
# snapshot, so every period is judged on the same horizon
TREND_YEARS = 6
# Programs in which the entity only supports another treatment: they make no target-disease hypothesis
SUPPORTING_SQL = "SELECT moiety_id, mondo_id FROM preclin.program_role WHERE role <> 'acts_on_disease'"
# What each labelled pair's row of the pair table (pair_table) adds to ORIGINS_SQL: its names, sources and quote
PAIR_TEXT_SQL = """SELECT h.ensembl_id, h.mondo_id, h.symbol, t.label AS disease, o.sources, o.quote
                   FROM preclin.target_disease h
                   JOIN preclin.target_disease_origin o
                     ON (o.ensembl_id, o.mondo_id) = (h.ensembl_id, h.mondo_id) AND o.basis = 'labelled'
                   LEFT JOIN preclin.ontology_term t ON t.term_id = h.mondo_id"""
# Labels the check failed on the source's year alone: the label as read, from its decision
ANY_DATE_SQL = """SELECT o.ensembl_id, o.mondo_id, d.parsed_output->>'origin' AS origin,
                         d.parsed_output->>'grade' AS grade
                  FROM preclin.target_disease_origin o JOIN pv_evidence.llm_decision d USING (llm_decision_id)
                  WHERE o.basis = 'labelled' AND o.check_fields->>'year' = 'no'
                    AND o.check_fields->>'quote' = 'yes' AND o.check_fields->>'category' = 'yes'"""


def any_date_labels(pairs: pd.DataFrame, year_only: pd.DataFrame) -> pd.DataFrame:
    """pairs with the origin of each label the check failed only on the year field (year_only: ensembl_id, mondo_id,
    origin and grade as read) put back, when the label as read is graded stated or pattern."""
    graded = year_only[year_only.grade.isin(("stated", "pattern"))]
    read = {(e, m): current_origin(o) for e, m, o in zip(graded.ensembl_id, graded.mondo_id, graded.origin)}
    keys = list(zip(pairs.ensembl_id, pairs.mondo_id))
    return pairs.assign(origin=[read.get(k, o) for k, o in zip(keys, pairs.origin)])


def entry_origin(d: pd.DataFrame, genes: dict, pairs: pd.DataFrame, supporting: set = frozenset()) -> pd.DataFrame:
    """d (moiety_id, mondo_id, target_kind) with `pairs`, the keys "ensembl_id|mondo_id" of its gene-disease pairs in
    the hub, and `origin`: the one labelled origin its pairs share, or the first status of STATUSES that applies
    (`supporting`: the (moiety_id, mondo_id) programs whose role is not acts_on_disease)."""
    hub = {(e, m): (v, o) for e, m, v, o in zip(pairs.ensembl_id, pairs.mondo_id, pairs.validated_at_entry,
                                                 pairs.origin)}
    keys, origin = [], []
    for kind, moiety, mondo in zip(d.target_kind, d.moiety_id, d.mondo_id):
        gs = genes.get(moiety, []) if isinstance(mondo, str) else []
        found = [((g, mondo), hub[(g, mondo)]) for g in gs if (g, mondo) in hub]
        keys.append(tuple(f"{g}|{m}" for (g, m), _ in found))
        labels = {o for _, (_, o) in found}
        origin.append("pathogen" if kind == "pathogen" else
                      "no_target" if not genes.get(moiety) else
                      "supporting_role" if (moiety, mondo) in supporting else
                      "validated_at_entry" if any(v for _, (v, _) in found) else
                      "no_pair" if not found else
                      "unlabelled" if len(found) < len(gs) or any(pd.isna(o) for o in labels) else
                      "mixed" if len(labels) > 1 else next(iter(labels)))
    return d.assign(pairs=keys, origin=origin)


def history_outcomes(d: pd.DataFrame, key: pd.Series, h: pd.DataFrame) -> pd.DataFrame:
    """d with STRICT and NEVER_WORKED: 0/1 per entry, from the target-history row (h: key, target_fate, verdict,
    mode) of its traced stop, counted only where the stop engaged the target without benefit (stop_no_benefit)."""
    by_key = h.set_index("key")
    stopped = d.stop_no_benefit > 0
    strict = key.map(by_key["mode"].eq("not_causal") & by_key.verdict.eq("target_not_causal"))
    never = key.map(by_key.target_fate.isin(NEVER_WORKED_FATES))
    return d.assign(**{STRICT: (stopped & strict.fillna(False).astype(bool)).astype(float),
                       NEVER_WORKED: (stopped & never.fillna(False).astype(bool)).astype(float)})


def group(d: pd.DataFrame, outcome: str = OUTCOME) -> dict:
    """Entries, distinct pairs, distinct primary-target sets and events of a group of entries."""
    return {"entries": int(len(d)), "pairs": len({k for ks in d.pairs for k in ks}),
            "targets": int(d.target.nunique()), "events": int(d[outcome].sum()),
            "rate": float(d[outcome].mean()) if len(d) else None}


def contrast(d: pd.DataFrame, exposed: tuple[str, ...], reference: tuple[str, ...], outcome: str = OUTCOME,
             covars: tuple[str, ...] = COVARS) -> dict:
    """The risk ratio of `outcome` for entries whose origin is in `exposed` against those in `reference`, adjusted for
    `covars` (none: the crude ratio, still clustered by primary-target set; report.section3.estimate: nothing when too
    few exposed targets or an arm has no event), with each group's size."""
    x = d[d.origin.isin(exposed + reference)]
    x = x.assign(x=x.origin.isin(exposed).astype(float))
    r = estimate(x, outcome, "x", covars)
    return {**{k: r.get(k) for k in RATIO}, "outcome": outcome,
            "exposed": {"origins": list(exposed), **group(x[x.x > 0], outcome)},
            "reference": {"origins": list(reference), **group(x[x.x <= 0], outcome)}}


def contrasts(d: pd.DataFrame, d_any_date: pd.DataFrame) -> dict:
    """Every registered contrast in the primary cohort and each sensitivity; the primary contrasts also carry their
    crude ratio (crude_rr, crude_lo, crude_hi, crude_p), not registered."""
    out = {"primary": {k: {**contrast(d, e, r),
                           **{f"crude_{f}": v for f, v in contrast(d, e, r, covars=()).items() if f in RATIO}}
                       for k, (e, r) in CONTRASTS.items()}}
    for name, added in (("unclear", ("unclear",)), ("unsettled", UNSETTLED)):
        out[f"{name}_as_exposed"] = {k: contrast(d, e + added, r) for k, (e, r) in CONTRASTS.items()}
        out[f"{name}_as_reference"] = {k: contrast(d, e, r + added) for k, (e, r) in CONTRASTS.items()}
    out["phase2"] = {k: contrast(d[d.phase.eq(2)], e, r) for k, (e, r) in CONTRASTS.items()}
    out["any_date"] = {k: contrast(d_any_date, e, r) for k, (e, r) in CONTRASTS.items()}
    out["first_in_class"] = {k: contrast(first_in_class(d), e, r) for k, (e, r) in CONTRASTS.items()}
    return out


def first_in_class(d: pd.DataFrame) -> pd.DataFrame:
    """The entries whose target had no FDA-approved drug for any disease at entry (precedent 0). The not-causal rule
    reads a target that worked only in other diseases; among these entries no such approval is known at entry, so no
    origin or evidence line can carry it."""
    return d[d.precedent.fillna(0).eq(0)]


def descriptive_contrasts(d: pd.DataFrame) -> dict:
    """The O1 contrasts with each descriptive outcome in place of the registered one; not registered."""
    return {name: {k: contrast(d, e, r, name) for k, (e, r) in CONTRASTS.items()} for name in (STRICT, NEVER_WORKED)}


def settled_origins(d: pd.DataFrame) -> tuple[str, ...]:
    """The origins of d that settle an entry: any origin but a status or UNSETTLED."""
    return tuple(sorted(o for o in d.origin.unique() if o not in STATUSES and o not in UNSETTLED))


def route_reference(settled: tuple[str, ...], origins: tuple[str, ...], outcome: str) -> tuple[str, ...]:
    """The origins a route of `origins` is compared with on `outcome`: every other settled origin, without
    CIRCULAR_ORIGINS for OUTCOME."""
    return tuple(o for o in settled if o not in origins and (outcome == APPROVED or o not in CIRCULAR_ORIGINS))


def route_contrasts(d: pd.DataFrame) -> pd.DataFrame:
    """Per route of ROUTES and outcome (APPROVED, OUTCOME): the crude risk ratio (rr, lo, hi, p) for entries of the
    route against entries of every other settled origin (settled_origins), and as a robustness check the ratio adjusted
    for COVARS (adj_rr, adj_lo, adj_hi, adj_p), with each group's entries and events. For OUTCOME, CIRCULAR_ORIGINS are
    in no reference group and their own row is not estimated. d needs `origin`, APPROVED, OUTCOME and COVARS."""
    settled = settled_origins(d)
    rows = []
    for route, origins in ROUTES.items():
        for outcome in (APPROVED, OUTCOME):
            if outcome == OUTCOME and set(origins) & set(CIRCULAR_ORIGINS):
                rows.append({"route": route, "outcome": outcome})
                continue
            others = route_reference(settled, origins, outcome)
            r = contrast(d, origins, others, outcome, covars=())
            adj = contrast(d, origins, others, outcome)
            rows.append({"route": route, "outcome": outcome, **{k: r[k] for k in RATIO},
                         **{f"adj_{k}": adj[k] for k in RATIO},
                         **{f"{side}_{k}": r[side][k] for side in ("exposed", "reference")
                            for k in ("entries", "events", "rate")}})
    return pd.DataFrame(rows)


def route_composition(d: pd.DataFrame) -> pd.DataFrame:
    """Per route of ROUTES, the entries of the route (group "route") and of every other settled origin it is compared
    with on approval (group "others", route_reference) in each level of each covariate of COVARS: entries and share
    of the group. The cohort and groups are those of route_contrasts' approval rows."""
    settled = settled_origins(d)
    rows = []
    for route, origins in ROUTES.items():
        for group_, members in (("route", origins), ("others", route_reference(settled, origins, APPROVED))):
            g = d[d.origin.isin(members)]
            for c in COVARS:
                counts = g[c].astype(str).value_counts()
                rows += [{"route": route, "group": group_, "covariate": c, "level": level, "entries": int(n),
                          "share": n / len(g)} for level, n in counts.items()]
    return pd.DataFrame(rows)


def route_contrasts_by(d: pd.DataFrame, by: str) -> pd.DataFrame:
    """route_contrasts within each value of column `by` with at least MIN_STRATUM_ENTRIES entries, with the stratum
    and its entries."""
    sizes = d[by].value_counts()
    return pd.concat([route_contrasts(d[d[by].eq(s)]).assign(stratum=s, stratum_entries=int(n))
                      for s, n in sizes.items() if n >= MIN_STRATUM_ENTRIES], ignore_index=True)


def circular(d: pd.DataFrame, key: pd.Series, h: pd.DataFrame) -> dict:
    """For each CIRCULAR_ORIGINS origin: its entries, its OUTCOME events and how many of them the target's fate
    alone made not causal (worked_elsewhere_only), split by whether the entry has one primary target."""
    fate = key.map(h.set_index("key").target_fate)
    out = {}
    for origin in CIRCULAR_ORIGINS:
        m = d.origin.eq(origin)
        single = m & d.pairs.map(len).eq(1)
        hit = d[OUTCOME] > 0
        out[origin] = {"entries": int(m.sum()), "events": int((m & hit).sum()),
                       "events_by_fate_worked_elsewhere_only": int((m & hit & fate.eq("worked_elsewhere_only")).sum()),
                       "single_target_stops_engaged": int((single & (d.stop_no_benefit > 0)).sum()),
                       "single_target_events": int((single & hit).sum()),
                       "single_target_events_by_fate_worked_elsewhere_only":
                           int((single & hit & fate.eq("worked_elsewhere_only")).sum())}
    return out


def contrasts_table(t: dict) -> pd.DataFrame:
    return pd.DataFrame([{"analysis": a, "contrast": c, **{k: r[k] for k in ("outcome", *RATIO)},
                          **{f"crude_{k}": r.get(f"crude_{k}") for k in RATIO},
                          **{f"{side}_{k}": r[side][k] for side in ("exposed", "reference")
                             for k in ("entries", "pairs", "targets", "events", "rate")}}
                         for a, cs in t.items() for c, r in cs.items()])


def by_origin(d: pd.DataFrame) -> pd.DataFrame:
    """Per origin or status: entries, pairs, targets, the share stopping in each failure mode (with the Wilson 95%
    interval of OUTCOME's), the share stopping engaged without benefit, and the share whose program reached approval."""
    rows = []
    for origin, g in d.groupby("origin"):  # each origin alone: none is pooled with the others
        k = int(g[OUTCOME].sum())
        lo, hi = proportion_confint(k, len(g), method="wilson")
        rows.append({"origin": origin, **{c: v for c, v in group(g).items() if c != "rate"},
                     **{c: float(g[c].mean()) for c in MODES}, "not_causal_lo": lo, "not_causal_hi": hi,
                     "stop_no_benefit": float(g.stop_no_benefit.mean()),
                     **{c: float(g[c].mean()) for c in (STRICT, NEVER_WORKED)},
                     "circular": origin in CIRCULAR_ORIGINS,
                     "approved": float(g.approval_date.notna().mean())})
    return pd.DataFrame(rows).sort_values("entries", ascending=False).reset_index(drop=True)


def pair_frame(pairs: pd.DataFrame) -> pd.DataFrame:
    """The labelled pairs with origin (validated_at_entry in place of the origin where the pair was), discovery route,
    disease area and entry period."""
    p = pairs[pairs.grade.notna()]
    return p.assign(origin=p.origin.where(~p.validated_at_entry.astype(bool), "validated_at_entry"),
                    bio_area=p.bio_area.fillna("unmapped"),
                    period=pd.cut(pd.to_datetime(p.first_entry).dt.year, ERA_BINS, labels=ERA_LABELS).astype(str))


def in_window(units: pd.DataFrame) -> pd.Series:
    """Whether each unit (pair or drug group) first entered Phase 2 or 3 in one of the ERA_LABELS periods; a unit
    labelled when its first entry was in the window can move out of it as registry dates are corrected."""
    return pd.cut(pd.to_datetime(units.first_entry).dt.year, ERA_BINS, labels=ERA_LABELS).notna()


def drug_groups(pairs: pd.DataFrame, links: pd.DataFrame) -> pd.DataFrame:
    """pairs with `group`: within each disease, the pairs linked by a drug that acts on the disease through several of
    the genes (links: moiety_id, mondo_id, ensembl_id) form one group, keyed by its first member "ensembl_id|mondo_id";
    a pair no such drug links is a group of its own."""
    parent: dict[tuple[str, str], tuple[str, str]] = {}

    def find(x):
        while parent.get(x, x) != x:
            x = parent[x]
        return x
    nodes = set(zip(pairs.ensembl_id, pairs.mondo_id))
    for (_, mondo), g in links.groupby(["moiety_id", "mondo_id"]):
        members = sorted((e, mondo) for e in set(g.ensembl_id) if (e, mondo) in nodes)
        for m in members[1:]:
            a, b = find(members[0]), find(m)
            if a != b:
                parent[max(a, b)] = min(a, b)
    return pairs.assign(group=[f"{r[0]}|{r[1]}" for r in (find(n) for n in zip(pairs.ensembl_id, pairs.mondo_id))])


def group_frame(pairs: pd.DataFrame) -> pd.DataFrame:
    """One row per drug group (pairs with `group`): its disease, genes, first entry, whether any pair was validated at
    entry, its disease area and its origin: the earliest settled origin of its labelled pairs (by origin_year, then
    name), else the first of UNSETTLED_ORDER they hold; grade and discovery route are those of the pair chosen."""
    rows = []
    for key, g in pairs.groupby("group", sort=True):
        labelled = g[g.grade.notna()]
        settled = labelled[~labelled.origin.isin(UNSETTLED)].sort_values(["origin_year", "origin"])
        if len(settled):
            pick = settled.iloc[0]
        else:
            held = [o for o in UNSETTLED_ORDER if o in set(labelled.origin)]
            pick = labelled[labelled.origin.eq(held[0])].iloc[0] if held else None
        rows.append({"group": key, "mondo_id": g.mondo_id.iloc[0], "genes": len(g),
                     "first_entry": g.first_entry.min(), "validated_at_entry": bool(g.validated_at_entry.any()),
                     "bio_area": g.bio_area.dropna().iloc[0] if g.bio_area.notna().any() else None,
                     "origin": None if pick is None else pick.origin, "grade": None if pick is None else pick.grade,
                     "discovery_route": None if pick is None else pick.discovery_route})
    return pd.DataFrame(rows)


def grouped_labels(pairs: pd.DataFrame, groups: pd.DataFrame) -> pd.DataFrame:
    """pairs (with `group`) carrying their drug group's origin in place of their own, so an entry whose drug acts on
    several genes takes one origin (entry_origin)."""
    g = groups.set_index("group")
    return pairs.assign(origin=pairs.group.map(g.origin), grade=pairs.group.map(g.grade))


def trend_targets(grouped: pd.DataFrame, groups: pd.DataFrame, ev: Evidence, snap) -> pd.DataFrame:
    """The drug groups first tested in the window, not validated at entry, whose origin is settled, with `year` of
    first entry, `period` and `approved`: whether the disease gained an FDA approval of a drug on any of the group's
    genes within TREND_YEARS of first entry (pipeline.target_origin.approval_fact close)."""
    g = pair_frame(groups)
    g = g[~g.origin.isin(UNSETTLED + ("validated_at_entry",)) & g.period.isin(ERA_LABELS)]
    members = grouped.groupby("group")[["ensembl_id", "mondo_id"]].apply(lambda x: list(zip(x.ensembl_id, x.mondo_id)))
    by = pd.to_datetime(g.first_entry) + pd.DateOffset(years=TREND_YEARS)
    if (by > pd.Timestamp(snap)).any():
        raise ValueError(f"a group's {TREND_YEARS}-year follow-up runs past the snapshot {snap}")
    return g.assign(year=pd.to_datetime(g.first_entry).dt.year,
                    approved=[any(approval_fact(ev, e, m, w) == "close" for e, m in members[k])
                              for k, w in zip(g.group, by)])


def pair_table(grouped: pd.DataFrame, text: pd.DataFrame, ev: Evidence, snap) -> pd.DataFrame:
    """One row per current labelled pair (grouped: pairs with `group`; text: PAIR_TEXT_SQL): gene, disease, first
    entry, whether that is in the window, origin with its year, grade, sources and quote, whether a drug on the gene
    was approved for the disease at entry and whether one was within TREND_YEARS of it (approval_fact close; empty
    where that follow-up runs past the snapshot), and its drug group."""
    p = grouped[grouped.current & grouped.grade.notna()].merge(text, on=["ensembl_id", "mondo_id"], validate="1:1")
    by = pd.to_datetime(p.first_entry) + pd.DateOffset(years=TREND_YEARS)
    approved = [approval_fact(ev, e, m, w) == "close" if w <= pd.Timestamp(snap) else None
                for e, m, w in zip(p.ensembl_id, p.mondo_id, by)]
    p = p.assign(in_window=in_window(p), approved_within_years=approved, sources=p.sources.map(lambda x: "; ".join(x or [])))
    return p.sort_values(["symbol", "disease", "mondo_id"])[
        ["symbol", "ensembl_id", "disease", "mondo_id", "first_entry", "in_window", "origin", "origin_year", "grade",
         "sources", "quote", "validated_at_entry", "approved_within_years", "group"]]


def trend(g: pd.DataFrame) -> pd.DataFrame:
    """Per entry period and origin of trend_targets (the period "all" pools them): the targets tried, their share of
    the period's targets, those approved within TREND_YEARS, and that share with its Wilson 95% interval."""
    rows = []
    for period, p in [*g.groupby("period"), ("all", g)]:
        for origin, o in p.groupby("origin"):
            k, n = int(o.approved.sum()), len(o)
            lo, hi = proportion_confint(k, n, method="wilson")
            rows.append({"period": period, "origin": origin, "targets": n, "share": n / len(p), "approved": k,
                         "approved_share": k / n, "lo": lo, "hi": hi})
    return pd.DataFrame(rows)


def trend_by_year(g: pd.DataFrame) -> pd.DataFrame:
    """Per year of first entry and origin of trend_targets: the targets tried and approved within TREND_YEARS that
    year, the year's share of new targets, and both counts summed from the window's first year."""
    c = g.groupby(["origin", "year"]).agg(targets=("group", "size"), approved=("approved", "sum"))
    years = range(int(g.year.min()), int(g.year.max()) + 1)
    c = c.reindex(pd.MultiIndex.from_product([sorted(g.origin.unique()), years], names=["origin", "year"]),
                  fill_value=0).reset_index()
    c["share"] = c.targets / c.groupby("year").targets.transform("sum")
    return c.assign(cumulative_targets=c.groupby("origin").targets.cumsum(),
                    cumulative_approved=c.groupby("origin").approved.cumsum())


def origin_counts(units: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    """Labelled units (drug groups or pairs; origin not null) by origin, each with its share of the settled units
    (none for an UNSETTLED origin), and the totals: labelled, settled, each unsettled origin, the genetic origins'
    share."""
    c = units.origin.dropna().value_counts()
    settled = int(c.drop(list(UNSETTLED), errors="ignore").sum())
    t = c.rename("targets").rename_axis("origin").reset_index()
    t = t.assign(settled_share=[None if o in UNSETTLED else n / settled for o, n in zip(t.origin, t.targets)])
    genetic = int(c.reindex(list(GENETIC)).fillna(0).sum())
    return t, {"labelled": int(c.sum()), "settled": settled,
               **{o: int(c.get(o, 0)) for o in UNSETTLED},
               "genetic": genetic, "genetic_share": genetic / settled,
               "share": {o: float(n / settled) for o, n in c.items() if o not in UNSETTLED},
               "counts": {o: int(n) for o, n in c.items()}}


def agreement() -> dict:
    """Each pilot gate's agreement (GATES): Cohen's kappa between the origin as labelled and an independent blind
    reading of the same pairs, and the number of pairs read."""
    out = {}
    for name, path in GATES.items():
        g = json.load(open(os.path.join(frame.REPO, path)))
        out[name] = {"kappa": g["kappa_raw"], "pairs": g["n"]}
    return out


def shares(p: pd.DataFrame, by: str, of: str) -> pd.DataFrame:
    """Units (drug groups) of each value of `of` within each value of `by`, as counts and shares of the `by` group."""
    c = p.groupby([by, of]).size().rename("targets").reset_index()
    return c.assign(share=c.targets / c.groupby(by).targets.transform("sum"))


def by_area(p: pd.DataFrame) -> dict:
    """Per disease area, the settled targets not validated at entry (pair_frame rows) and each settled origin's share
    of them, as figures.target_origin_by_area draws them."""
    s = p[~p.origin.isin([*UNSETTLED, "validated_at_entry"])]
    return {area: {"targets": int(len(g)), **g.origin.value_counts(normalize=True).to_dict()}
            for area, g in s.groupby("bio_area")}


def china(current: pd.DataFrame, grouped: pd.DataFrame) -> dict:
    """What China's drug-trial registry (pipeline.cde) adds to the labelled pairs of the window: pairs a CDE
    registration enters, pairs only CDE registrations enter (no development program), and drug groups all of whose
    pairs only CDE registrations enter."""
    lab = current[current.grade.notna()]
    g = grouped[grouped.grade.notna()]
    only = g.groupby("group").programs.max().eq(0)
    return {"pairs_entered": int(lab.cde_trials.gt(0).sum()), "pairs_only": int(lab.programs.eq(0).sum()),
            "groups_only": int(only.sum()), "groups": int(len(only))}


def phase_entries(d: pd.DataFrame) -> pd.DataFrame:
    """The Phase 2 and 3 entries of a build, or of its US-developed entries, with what entry_origin and the contrasts
    read: an entity without a target as its own primary-target set, traced stops, failure modes and the entity's
    target kind."""
    d = d.assign(target=d.target.fillna("entity " + d.moiety_id.astype(str)))
    d = with_modes(traced_stops(d[d.phase.between(2, 3)]))
    return d.merge(frame.query("SELECT moiety_id, target_kind FROM preclin.moiety"), on="moiety_id", how="left")


def main() -> None:
    os.makedirs(OUT, exist_ok=True)
    full = build()
    d = phase_entries(us(full))
    t = targets()[["moiety_id", "ens"]].drop_duplicates()
    genes = t.groupby("moiety_id").ens.apply(lambda s: sorted(set(s))).to_dict()
    pairs = frame.query(ORIGINS_SQL)
    year_only = frame.query(ANY_DATE_SQL)
    role = frame.query(SUPPORTING_SQL)
    supporting = set(zip(role.moiety_id, role.mondo_id))
    h = engaged_modes()
    key = pd.Series(keys(d), index=d.index)
    d = history_outcomes(d, key, h)
    e = entry_origin(d, genes, pairs, supporting)
    e = e.assign(**{APPROVED: e.approval_date.notna().astype(float)})
    e_any = entry_origin(d, genes, any_date_labels(pairs, year_only), supporting)
    t = contrasts(e, e_any)
    desc = descriptive_contrasts(e)
    contrasts_table({**t, **{f"descriptive_{k}": v for k, v in desc.items()}}).to_csv(
        os.path.join(OUT, "tests.csv"), index=False)
    routes = route_contrasts(e)
    routes.to_csv(os.path.join(OUT, "route_contrasts.csv"), index=False)
    composition = route_composition(e)
    composition.to_csv(os.path.join(OUT, "route_composition.csv"), index=False)
    route_contrasts_by(e, "bio_area").to_csv(os.path.join(OUT, "route_contrasts_by_area.csv"), index=False)
    cls = frame.query(CLASS_SQL).set_index("mondo_id")["class"]
    route_contrasts_by(e.assign(genetics=e.mondo_id.map(cls)), "genetics").to_csv(
        os.path.join(OUT, "route_contrasts_by_class.csv"), index=False)
    e_all = entry_origin(phase_entries(full), genes, pairs, supporting)
    e_all = e_all.assign(**{APPROVED: e_all.approval_date.notna().astype(float)}, genetics=e_all.mondo_id.map(cls))
    routes_all = route_contrasts(e_all)
    settled_all = e_all[e_all.origin.isin(settled_origins(e_all))]
    for table, t_ in (("route_contrasts", routes_all), ("route_composition", route_composition(e_all)),
                      ("route_contrasts_by_area", route_contrasts_by(e_all, "bio_area")),
                      ("route_contrasts_by_class", route_contrasts_by(e_all, "genetics"))):
        t_.to_csv(os.path.join(OUT, f"{table}{ALL_PROGRAMS}.csv"), index=False)
    routes_fic = route_contrasts(first_in_class(e))
    links = frame.query(GROUP_LINKS_SQL)
    grouped = drug_groups(pairs, links)
    groups = group_frame(grouped[grouped.current])
    e_grp = entry_origin(d, genes, grouped_labels(grouped, group_frame(grouped)), supporting)
    e_grp = e_grp.assign(**{APPROVED: e_grp.approval_date.notna().astype(float)})
    routes_grp = route_contrasts(e_grp)
    replacing = set(targets().loc[lambda x: x.action.eq(REPLACEMENT), "moiety_id"])
    routes_norep = route_contrasts(e[~e.moiety_id.isin(replacing)])
    table = by_origin(e)
    table.to_csv(os.path.join(OUT, "by_origin.csv"), index=False)
    current = pairs[pairs.current]
    p = pair_frame(groups)
    win = groups[in_window(groups)]  # the drug groups first tested in the window, as every count of targets
    counts, origins = origin_counts(win)
    _, origins_pairs = origin_counts(current[in_window(current)])
    counts.to_csv(os.path.join(OUT, "origin_counts.csv"), index=False)
    ev = Evidence(frame.programs())
    tt = trend_targets(grouped[grouped.current], groups, ev, frame.snapshot())
    pair_table(grouped, frame.query(PAIR_TEXT_SQL), ev, frame.snapshot()).to_csv(os.path.join(OUT, "pairs.csv"),
                                                                                 index=False)
    tt[["group", "mondo_id", "origin", "year", "approved"]].to_csv(os.path.join(OUT, "trend_targets.csv"), index=False)
    trends = trend(tt)
    trends.to_csv(os.path.join(OUT, "origin_trend.csv"), index=False)
    trend_by_year(tt).to_csv(os.path.join(OUT, "origin_trend_by_year.csv"), index=False)
    for by in ("bio_area", "period"):
        shares(p, by, "origin").to_csv(os.path.join(OUT, f"origin_by_{by.replace('bio_', '')}.csv"), index=False)
        shares(p, by, "discovery_route").to_csv(os.path.join(OUT, f"route_by_{by.replace('bio_', '')}.csv"),
                                                index=False)
    multi = e[e.pairs.map(len) > 1]
    n = {"cohort": {"entries": int(len(e)), "phase2": int(e.phase.eq(2).sum()), "phase3": int(e.phase.eq(3).sum()),
                    "events": int(e[OUTCOME].sum()), "events_phase2": int(e.loc[e.phase.eq(2), OUTCOME].sum())},
         "status": {s: int(e.origin.eq(s).sum()) for s in STATUSES},
         "status_events": {s: int(e.loc[e.origin.eq(s), OUTCOME].sum()) for s in STATUSES},
         "multi_target": {"entries": int(len(multi)), "single_origin": int((~multi.origin.isin(STATUSES)).sum()),
                          "mixed": int(multi.origin.eq("mixed").sum()),
                          "unlabelled": int(multi.origin.eq("unlabelled").sum())},
         "infectious_host_target": int((e.bio_area.eq("infectious_disease") & ~e.origin.isin(STATUSES)).sum()),
         "any_date": {"labels_restored": int(year_only.grade.isin(("stated", "pattern")).sum()),
                      "entries_moved": int((e.origin != e_any.origin).sum())},
         "origins": origins, "origins_pairs": origins_pairs, "agreement": agreement(),
         "drug_groups": {"groups": int(win.origin.notna().sum()), "pairs": origins_pairs["labelled"],
                         "multi_gene": int((win.origin.notna() & win.genes.gt(1)).sum()),
                         "largest": int(win.loc[win.origin.notna(), "genes"].max()),
                         "status": {s: int(e_grp.origin.eq(s).sum()) for s in STATUSES}},
         "replacement": {"entities": len(replacing),
                         "entries": int(e.moiety_id.isin(replacing).sum()),
                         "genetic_entries": int((e.moiety_id.isin(replacing)
                                                 & e.origin.isin(ROUTES["genetics"])).sum())},
         "china": china(current[in_window(current)], grouped[grouped.current & grouped.group.isin(win.group)]),
         "by_area": by_area(p),
         "pairs": {"labelled": int(len(p)), "validated_at_entry": int(p.origin.eq("validated_at_entry").sum()),
                   "origin": p.origin.value_counts().to_dict(),
                   "discovery_route": p.discovery_route.value_counts().to_dict()},
         "covariates": list(COVARS), "outcome": OUTCOME,
         "route_composition": {route: {grp: {c: dict(zip(x.level, x.share)) for c, x in g_.groupby("covariate")}
                                       for grp, g_ in g.groupby("group")}
                               for route, g in composition[composition.route.isin(COMPOSITION_ROUTES)]
                               .groupby("route")},
         "tests": t,
         "descriptive_tests": {"registered": False,
                               "outcomes": {STRICT: "the stop's own verdict reads the target as not causal "
                                                    "(target_not_causal), not its fate alone",
                                            NEVER_WORKED: "the target never worked in this disease (fate "
                                                          + ", ".join(NEVER_WORKED_FATES) + ")"},
                               "events": {c: int(e[c].sum()) for c in (STRICT, NEVER_WORKED)}, **desc},
         "circular_origins": {"origins": list(CIRCULAR_ORIGINS),
                              "note": "a drug on the target approved for another disease is the worked_elsewhere_only "
                                      "fate the not_causal rule reads; reported alone, in no not-causal comparison with the other "
                                      "origins", **circular(e, key, h)},
         **{name: {route: {o: {k: v for k, v in r.items() if k not in ("route", "outcome")}
                                 for o, r in g.set_index("outcome").to_dict("index").items()}
                         for route, g in t_.groupby("route")}
            for name, t_ in (("routes", routes), ("routes_all_programs", routes_all),
                             ("routes_first_in_class", routes_fic),
                             ("routes_drug_groups", routes_grp), ("routes_without_replacement", routes_norep))},
         "all_programs": {"entries": int(len(e_all)), "not_us": int((~e_all.us_site).sum()),
                          "settled": int(len(settled_all)), "approved": int(settled_all[APPROVED].sum())},
         "trend": {"years": TREND_YEARS,
                   **{period: {"targets": int(t_.targets.sum()), "approved": int(t_.approved.sum()),
                               **{r["origin"]: {k: r[k] for k in ("targets", "share", "approved", "approved_share",
                                                                    "lo", "hi")}
                                  for r in t_.to_dict("records")}}
                      for period, t_ in trends.groupby("period")}},
         "first_in_class": {"entries": int(len(first_in_class(e))), "events": int(first_in_class(e)[OUTCOME].sum())},
         "by_origin": {r["origin"]: {k: v for k, v in r.items() if k != "origin"} for r in table.to_dict("records")}}
    with open(os.path.join(OUT, "numbers.json"), "w") as f:
        json.dump(jsonable(n), f, indent=1)
    print(json.dumps(jsonable({k: {c: {f: r.get(f) for f in ("rr", "lo", "hi")} for c, r in v.items()}
                               for k, v in t.items()})), flush=True)


if __name__ == "__main__":
    main()
