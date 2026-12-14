"""Markers of a predictive model: which features of the atlas models behind Fig. 3, of how they were used and of
their setting mark the positive efficacy predictions that held in patients, beyond carrying the disease or its cause
(report.model_fidelity). Hypotheses, labels and analysis are fixed in report/audits/model_markers_rubric.md.

    python -m report.model_markers design     # a redacted description of each model's experimental design
    python -m report.model_markers label      # two blind labelling passes and the adjudication of disagreements
    python -m report.model_markers analyse    # every marker against holding; writes report/output/model_markers/

`design` and `label` call models and keep the responses under .cache/model_fidelity; `analyse` reads the database
(evidence facts, disease class, atlas members) and writes nothing to it.
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np
import pandas as pd

from report import figures, frame
from report import model_fidelity as mf
from report import paper_figures as pf

RUBRIC = os.path.join(frame.REPO, "report", "audits", "model_markers_rubric.md")
LABELS = os.path.join(frame.REPO, "report", "audits", "model_markers_labels.csv")
OUT = os.path.join(figures.OUT, "model_markers")

# Each blind label and its levels, in the rubric's order
LEVELS = {"species": ["human", "nonhuman_primate", "other_nonrodent", "rodent", "none"],
          "target_relation": ["the_cause", "mediator", "symptom"],
          "population_match": ["same_driver", "subset_driver", "different_or_unknown"],
          "mechanism_contained": ["complete", "missing_component", "not_stated"],
          "readout_level": ["molecular_cellular", "tissue_organ", "organism"],
          "patient_endpoint_type": ["measured", "rated", "not_stated"],
          "conserved_physiology": ["yes", "no"],
          "timing": ["established", "preventive", "not_applicable", "not_stated"],
          "background_therapy": ["on_standard", "alone", "not_applicable", "not_stated"],
          "duration": ["acute", "short", "long", "not_applicable", "not_stated"]}
UNDEFINED = ("not_stated", "not_applicable")  # levels left out of a marker's tests
# The atlas entry fields the design redaction reads
DESIGN_FIELDS = mf.ENTRY_FIELDS + ("judgement", "confidence_note", "product_in_model")


def rubric() -> str:
    lines = open(RUBRIC).read().splitlines()
    return "\n".join(lines[lines.index("RUBRIC START") + 1:lines.index("RUBRIC END")]).strip()


# Design redaction ---------------------------------------------------------------------------------------------------

DESIGN_SYSTEM = """You prepare a blinded description of how one preclinical or early-clinical model experiment was \
run, for coders who must not learn how the drug fared in the model or in patients.

You receive the disease, patient population and mechanism, and the atlas entries in which this model's efficacy \
prediction was compared with patients. The entries mix the model's side with the patients' results. Write one \
neutral field, design, covering only the model experiment, in this order:

- when the drug was first given relative to the disease in the model: before, with or after the insult, tumour \
implantation, infection or challenge, and whether disease was already present or measurable when dosing began;
- how long the drug was given and when the readout was taken;
- whether it was given alone against vehicle or placebo, against an active comparator, or together with or after \
the treatment patients with the disease ordinarily receive;
- whether the molecule tested was the clinical drug itself or a surrogate or tool compound.

For each of the four, write "not stated" when the entries do not say; never fill a gap from what you know about \
how such a model is usually run. Never write any result, effect, direction or verdict for the model or for the \
patients: no "worked", "failed", "improved", "reduced", "no effect", "met", "missed", "positive", "negative", \
"approved", "stopped", "confirmed", "contradicted", no response rates or p-values, no trial names that reveal an \
outcome, no years. Describe what was done, never what was found."""

DESIGN_SCHEMA = {"type": "object", "additionalProperties": False, "required": ["design"],
                 "properties": {"design": {"type": "string"}}}


def design_payloads() -> dict[str, dict]:
    out = {}
    for (slug, model_id), _ in pf.fig3_predictions().groupby(["slug", "model_id"]):
        tile = json.load(open(os.path.join(mf.DRAFTS, f"{slug}.json")))
        entries = [{k: e.get(k) for k in DESIGN_FIELDS if e.get(k) not in (None, "")}
                   for e in tile["cells"].get("efficacy", []) if e.get("model_id") == model_id]
        out[mf.model_key(slug, model_id)] = {"disease": tile["disease"], "population": tile.get("population"),
                                             "mechanism": tile["mechanism"], "entries": entries}
    return out


def design() -> pd.DataFrame:
    """Redact every model's design, check each for leaked outcomes and redact a leaking one again (up to two
    retries); writes .cache/model_fidelity/marker_inputs.csv, the labellers' input."""
    payloads, calls = design_payloads(), []

    def one(key):
        feedback = None
        for attempt in range(3):
            r = mf.cached_call("design", f"{key}#{attempt}", mf.REDACTOR, DESIGN_SYSTEM,
                               mf.redact_user(payloads[key], feedback), DESIGN_SCHEMA)
            calls.append(r)
            check = mf.cached_call("design_leak", f"{key}#{attempt}", mf.LEAK_CHECKER, mf.LEAK_SYSTEM,
                                   r["out"]["design"], mf.LEAK_SCHEMA, "low")
            calls.append(check)
            if not check["out"]["leaks"]:
                return {"design": r["out"]["design"], "design_redactions": attempt + 1, "design_leak_left": ""}
            feedback = check["out"]["phrases"]
        return {"design": r["out"]["design"], "design_redactions": 3, "design_leak_left": "; ".join(feedback)}

    done = mf.run_all(one, list(payloads))
    inputs = pd.read_csv(os.path.join(mf.CACHE, "inputs.csv"), keep_default_na=False)
    d = inputs.assign(**{c: [done[f"{s}::{m}"][c] for s, m in zip(inputs.slug, inputs.model_id)]
                         for c in ("design", "design_redactions", "design_leak_left")})
    d["description"] = d.description + "\nDesign: " + d.design
    d.to_csv(os.path.join(mf.CACHE, "marker_inputs.csv"), index=False)
    usd, n = mf.cost(calls)
    print(f"designs for {len(d)} models; {int(d.design_redactions.gt(1).sum())} redacted again; "
          f"{int(d.design_leak_left.ne('').sum())} still flagged; {n} calls, ${usd:.2f}")
    return d


# Labelling ----------------------------------------------------------------------------------------------------------

LABEL_SCHEMA = {"type": "object", "additionalProperties": False, "required": [*LEVELS, "reason"],
                "properties": {**{k: {"type": "string", "enum": v} for k, v in LEVELS.items()},
                               "reason": {"type": "string"}}}

ADJ_PREAMBLE = """Two coders labelled the model system below independently under the rubric that follows, and \
disagreed on at least one label. Read the description, both coders' labels and reasons, and decide every label \
under the rubric. Your reason names which coder you followed on each disagreement and why.

"""


def label() -> pd.DataFrame:
    inputs = pd.read_csv(os.path.join(mf.CACHE, "marker_inputs.csv"), keep_default_na=False)
    desc = dict(zip(inputs.slug + "::" + inputs.model_id, inputs.description))
    system, calls, coded = rubric(), [], {}
    for coder, model in mf.CODERS.items():
        res = mf.run_all(lambda k, m=model, c=coder: mf.cached_call(f"markers_{c}", k, m, system, desc[k],
                                                                    LABEL_SCHEMA), list(desc))
        calls += res.values()
        coded[coder] = {k: r["out"] for k, r in res.items()}
    split = [k for k in desc if any(coded["a"][k][f] != coded["b"][k][f] for f in LEVELS)]

    def adj_user(k):
        a, b = coded["a"][k], coded["b"][k]
        said = lambda c: ", ".join(f"{f}={c[f]}" for f in LEVELS)  # noqa: E731
        return f"{desc[k]}\n\nCoder 1: {said(a)}. Reason: {a['reason']}\nCoder 2: {said(b)}. Reason: {b['reason']}"

    adj = mf.run_all(lambda k: mf.cached_call("markers_adjudicate", k, mf.ADJUDICATOR, ADJ_PREAMBLE + system,
                                              adj_user(k), LABEL_SCHEMA), split)
    calls += adj.values()
    rows = []
    for r in inputs.itertuples():
        k = f"{r.slug}::{r.model_id}"
        a, b = coded["a"][k], coded["b"][k]
        final = adj[k]["out"] if k in adj else a
        rows.append({"slug": r.slug, "model_id": r.model_id, "design": r.design,
                     **{f: final[f] for f in LEVELS}, **{f"{f}_a": a[f] for f in LEVELS},
                     **{f"{f}_b": b[f] for f in LEVELS}, "adjudicated": k in adj, "reason_a": a["reason"],
                     "reason_b": b["reason"], "adjudication_note": adj[k]["out"]["reason"] if k in adj else ""})
    out = pd.DataFrame(rows)
    out.to_csv(LABELS, index=False)
    usd, n = mf.cost(calls)
    print(f"labelled {len(out)} models; {len(split)} adjudicated; {n} calls, ${usd:.2f}")
    for f in LEVELS:
        print(f"  {f}: kappa {mf.kappa(out[f + '_a'], out[f + '_b']):.2f}, agree "
              f"{(out[f + '_a'] == out[f + '_b']).mean():.1%}; {out[f].value_counts().to_dict()}")
    return out


# Stored markers -----------------------------------------------------------------------------------------------------

def entry_markers(question: str = "efficacy") -> pd.DataFrame:
    """Per atlas model (slug, model_id), the markers its entries of one question store: whether the clinical product
    was tested, whether a regulatory filing reports the model, its source tier, prediction level, first-use year, and
    for the entries compared with patients whether those patients were biomarker-selected or on a combination."""
    rows = []
    for t in json.load(open(os.path.join(mf.DRAFTS, "tiles.json"))):
        tile = json.load(open(os.path.join(mf.DRAFTS, f"{t['slug']}.json")))
        by = {}
        for e in tile["cells"].get(question, []):
            by.setdefault(e["model_id"], []).append(e)
        for model_id, es in by.items():
            compared = [e for e in es if e.get("status") in ("same", "contra", "neg", "other")]
            known = lambda k: [e[k] for e in es if e.get(k) is not None]  # noqa: E731
            rows.append({"slug": t["slug"], "model_id": model_id,
                         "product_in_model": any(known("product_in_model")) if known("product_in_model") else None,
                         "model_filed": any(known("model_filed")) if known("model_filed") else None,
                         "model_src_tier": min(known("model_src_tier"), default=None),
                         "prediction_level": es[0].get("prediction_level"),
                         "first_use_year": min(known("model_first_use_year"), default=None),
                         "biomarker_selected": any(e.get("population_group") == "biomarker_selected"
                                                   for e in compared),
                         "combination": any(e.get("combination_with") for e in compared)})
    return pd.DataFrame(rows)


def pair_markers() -> pd.DataFrame:
    """Per disease-mechanism pair (slug), from the evidence facts of its member drugs at Phase 2 entry (true when any
    member has it; null when no member has an evidence entry) and the class of its disease."""
    tiles = pd.DataFrame(json.load(open(os.path.join(mf.DRAFTS, "tiles.json"))))[["slug", "mondo_id",
                                                                                 "mechanism_key", "modality_groups"]]
    facts = frame.query("""
        SELECT m.mondo_id, m.mechanism_key, m.moiety_id, f.fact_key, f.value, f.value_num
        FROM preclin.atlas_member m
        JOIN preclin.evidence_entry_fact f ON f.moiety_id = m.moiety_id AND f.mondo_id = m.program_mondo_id
        WHERE m.mechanism_key IS NOT NULL AND f.phase = 2
          AND f.fact_key IN ('best_approval', 'genetic_strength', 'mutation', 'in_people', 'best_pchembl')""")
    facts["value_num"] = pd.to_numeric(facts.value_num)

    def any_member(key, test):
        g = facts[facts.fact_key.eq(key)]
        return g.assign(hit=test(g)).groupby(["mondo_id", "mechanism_key"]).hit.any()

    pchembl = facts[facts.fact_key.eq("best_pchembl") & facts.value_num.notna()]
    cols = {"precedent": any_member("best_approval", lambda g: g.value.eq("same_or_close")),
            "human_genetics": any_member("genetic_strength", lambda g: g.value.isin(["strong", "supported"])),
            "tumour_mutation": any_member("mutation", lambda g: ~g.value.isin(["none", "unknown"])),
            "engaged_in_people": any_member("in_people", lambda g: g.value.eq("yes")),
            "potent": pchembl.assign(hit=pchembl.value_num.ge(7)).groupby(["mondo_id", "mechanism_key"]).hit.any()}
    out = tiles.join(pd.DataFrame(cols), on=["mondo_id", "mechanism_key"])
    out["genetic_or_mutation"] = out.human_genetics.fillna(False) | out.tumour_mutation.fillna(False)
    out.loc[out.human_genetics.isna(), "genetic_or_mutation"] = None
    cls = frame.query("SELECT mondo_id, class AS disease_class FROM preclin.disease_class")
    out = out.merge(cls, on="mondo_id", how="left")
    out["modality"] = out.modality_groups.map(lambda m: m[0] if len(m) == 1 else "several")
    return out.drop(columns=["modality_groups", "mondo_id", "mechanism_key"])


def agreement_markers(f: pd.DataFrame) -> pd.DataFrame:
    """Per prediction of f: how many other model families gave a positive efficacy prediction for its pair (every
    prediction made before patients, compared or not; retrodictions left out), and whether another model of the pair
    that carries the disease or its cause is among Fig. 3's predictions."""
    fam = pd.read_csv(os.path.join(figures.ATLAS, "families.csv"))
    fam = fam[fam.question.eq("efficacy") & fam.pred.eq("yes") & fam.final.ne("retro")]
    families = fam.groupby("slug").family.agg(set)
    carriers = f[f.carries].groupby("slug").model_id.agg(set)
    other = [len(families.get(s, set()) - {fa}) for s, fa in zip(f.slug, f.family)]
    sibling = [bool(carriers.get(s, set()) - {m}) for s, m in zip(f.slug, f.model_id)]
    return pd.DataFrame({"other_families": other, "carrying_sibling": sibling}, index=f.index)


def predictions() -> pd.DataFrame:
    """Fig. 3's predictions with every marker: the fidelity labels, the blind labels of LABELS, and the stored and
    evidence markers."""
    f = mf.labelled()
    f["carries"] = f.disease_content.isin(pf.CARRIES)
    lab = pd.read_csv(LABELS, keep_default_na=False)[["slug", "model_id", *LEVELS]]
    f = f.merge(lab, on=["slug", "model_id"], how="left", validate="many_to_one")
    f = f.merge(entry_markers(), on=["slug", "model_id"], how="left", validate="many_to_one")
    f = f.merge(pair_markers(), on="slug", how="left", validate="many_to_one")
    return f.join(agreement_markers(f))


# The markers tested: name -> (hypothesis, column, the subset it is defined in, the level expected to hold more
# often). A marker's test uses its column's levels; its contrast is the expected level against every other level.
def markers(f: pd.DataFrame) -> dict[str, tuple[str, pd.Series, pd.Series, object]]:
    everyone = pd.Series(True, index=f.index)
    animals = f.species.isin(["nonhuman_primate", "other_nonrodent", "rodent"])
    return {
        "species_nonrodent": ("H1", f.species.map({"nonhuman_primate": "nonrodent", "other_nonrodent": "nonrodent",
                                                  "rodent": "rodent"}), animals, "nonrodent"),
        "species": ("H1", f.species, everyone, "human"),
        "target_relation": ("H2", f.target_relation, everyone, "the_cause"),
        "population_match": ("H3", f.population_match, everyone, "same_driver"),
        "mechanism_contained": ("H4", f.mechanism_contained, everyone, "complete"),
        "readout_level": ("H5", f.readout_level, everyone, "molecular_cellular"),
        "patient_endpoint_type": ("H6", f.patient_endpoint_type, everyone, "measured"),
        "conserved_physiology": ("H7", f.conserved_physiology, everyone, "yes"),
        "timing": ("H8", f.timing, everyone, "established"),
        "background_therapy": ("H9", f.background_therapy, everyone, "on_standard"),
        "duration": ("H10", f.duration, everyone, "long"),
        "product_in_model": ("H11", f.product_in_model, everyone, True),
        "other_families": ("H12", f.other_families.clip(upper=2).map({0: "0", 1: "1", 2: "2+"}), everyone, "2+"),
        "carrying_sibling": ("H13", f.carrying_sibling, ~f.carries, True),
        "prediction_level": ("H14", f.prediction_level, everyone, "patient"),
        "model_filed": ("H15", f.model_filed, everyone, True),
        "biomarker_selected": ("H16", f.biomarker_selected, everyone, True),
        "first_use_2010_on": ("H17", f.first_use_year.ge(2010).where(f.first_use_year.notna()), everyone, True),
        "combination": ("H18", f.combination, everyone, True),
        "modality": ("H18", f.modality, everyone, "small molecule"),
        "precedent": ("H19", f.precedent, everyone, True),
        "human_genetics": ("H20", f.human_genetics, everyone, True),
        "genetic_or_mutation": ("H20", f.genetic_or_mutation, everyone, True),
        "engaged_in_people": ("H21", f.engaged_in_people, everyone, True),
        "potent": ("H22", f.potent, everyone, True),
    }


# Analysis -----------------------------------------------------------------------------------------------------------

MIN_LEVEL = 8  # a level with fewer predictions is counted and left out of the marker's test


def wald(d: pd.DataFrame, adjust: str | None) -> float | None:
    """P of the joint cluster-robust Wald test of the marker's levels (column x) in a logistic model of holding,
    alone or adjusted for one covariate; None when a level never or always held, which the model cannot fit."""
    import statsmodels.api as sm
    import statsmodels.formula.api as smf
    if d.x.nunique() < 2 or d.groupby("x").y.agg(lambda s: s.all() or not s.any()).any():
        return None
    formula = "y ~ C(x)" + (f" + C({adjust})" if adjust else "")
    try:
        fit = smf.glm(formula, d, family=sm.families.Binomial()).fit(
            cov_type="cluster", cov_kwds={"groups": d.slug.astype("category").cat.codes})
        terms = [p for p in fit.params.index if p.startswith("C(x)")]
        return float(fit.wald_test(np.eye(len(fit.params))[[fit.params.index.get_loc(t) for t in terms]],
                                   scalar=True).pvalue)
    except Exception:
        return None


def difference(d: pd.DataFrame, rng) -> tuple[float, float, float]:
    """Share held where the contrast is true minus where it is false, with a 95% interval from resampling pairs."""
    by = d.assign(a=d.c & d.held, na=d.c, b=~d.c & d.held, nb=~d.c).groupby("slug")[["a", "na", "b", "nb"]].sum()
    draws = rng.integers(0, len(by), size=(figures.ATLAS_BOOT, len(by)))
    s = by.to_numpy()[draws].sum(axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        diffs = s[:, 0] / s[:, 1] - s[:, 2] / s[:, 3]
    diffs = diffs[np.isfinite(diffs)]
    t = by.sum()
    return float(t.a / t.na - t.b / t.nb), float(np.quantile(diffs, 0.025)), float(np.quantile(diffs, 0.975))


def benjamini_hochberg(p: pd.Series) -> pd.Series:
    known = p.dropna().sort_values()
    q = (known * len(known) / np.arange(1, len(known) + 1))[::-1].cummin()[::-1].clip(upper=1)
    return q.reindex(p.index)


def analyse_markers(f: pd.DataFrame, rng) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Per marker: the level table (overall and within carrying and other models) and one summary row with the
    contrast's difference and the three tests."""
    levels, summary = [], []
    for name, (hyp, col, subset, expected) in markers(f).items():
        d = f[subset].assign(x=col[subset])
        d = d[d.x.notna() & ~d.x.isin(UNDEFINED)]
        left_out = int(subset.sum()) - len(d)
        d = d.assign(x=d.x.astype(str))
        for scope, g in [("all", d), ("carries", d[d.carries]), ("other trigger", d[~d.carries])]:
            if len(g):
                levels.append(mf.rate_rows(g, ["x"], rng).rename(columns={"x": "level"}).assign(marker=name,
                                                                                                scope=scope))
        big = d[d.x.map(d.x.value_counts()).ge(MIN_LEVEL)]
        row = {"hypothesis": hyp, "marker": name, "expected": str(expected), "n": len(d), "left_out": left_out,
               "p_alone": wald(big, None), "p_given_carries": wald(big, "carries") if big.carries.nunique() > 1
               else wald(big, None), "p_given_area": wald(big, "area3")}
        c = d.assign(c=d.x.eq(str(expected)))
        for scope, g in [("", c), ("_carries", c[c.carries]), ("_other", c[~c.carries])]:
            if g.c.any() and (~g.c).any():
                diff, lo, hi = difference(g, rng)
                row.update({f"held{scope}": f"{int((g.c & g.held).sum())}/{int(g.c.sum())}",
                            f"rest{scope}": f"{int((~g.c & g.held).sum())}/{int((~g.c).sum())}",
                            f"diff{scope}": diff, f"lo{scope}": lo, f"hi{scope}": hi})
        summary.append(row)
    s = pd.DataFrame(summary)
    s["q_given_carries"] = benjamini_hochberg(s.p_given_carries)
    return pd.concat(levels), s


def within_class(f: pd.DataFrame, rng) -> pd.DataFrame:
    """H23: share held for carrying against other models within each class of disease."""
    return mf.rate_rows(f.assign(carries=f.carries.map({True: "carries", False: "other trigger"})),
                        ["disease_class", "carries"], rng)


def together(f: pd.DataFrame, chosen: list[str]) -> dict:
    """Carrying alone against carrying plus the chosen markers, on the predictions where every chosen marker is
    defined: likelihood-ratio test and grouped 10-fold cross-validated AUROC."""
    import statsmodels.api as sm
    import statsmodels.formula.api as smf
    from scipy import stats
    from sklearn.metrics import roc_auc_score
    m = markers(f)
    d = f.assign(**{f"m_{k}": m[k][1].astype(object) for k in chosen})
    for k in chosen:
        d = d[m[k][2].reindex(d.index) & d[f"m_{k}"].notna() & ~d[f"m_{k}"].isin(UNDEFINED)]
        d[f"m_{k}"] = d[f"m_{k}"].astype(str)
    base, full = "y ~ carries", "y ~ carries + " + " + ".join(f"C(m_{k})" for k in chosen)
    out = {"n": len(d), "markers": chosen}
    for name, formula in (("carries", base), ("carries+markers", full)):
        fit = smf.glm(formula, d, family=sm.families.Binomial()).fit()
        folds = [np.random.default_rng(mf.CV_SEED + r).permutation(d.slug.unique()) for r in range(mf.CV_REPEATS)]
        auc = [roc_auc_score(d.y, mf.held_out(d, formula, np.array_split(o, mf.CV_FOLDS))) for o in folds]
        out[name] = {"aic": float(fit.aic), "loglik": float(fit.llf), "df": int(fit.df_model),
                     "cv10_auroc": float(np.mean(auc))}
    chi2 = 2 * (out["carries+markers"]["loglik"] - out["carries"]["loglik"])
    df = out["carries+markers"]["df"] - out["carries"]["df"]
    out["lr"] = {"chi2": float(chi2), "df": df, "p": float(stats.chi2.sf(chi2, df))}
    return out


def dose_control(rng) -> pd.DataFrame:
    """The stored markers against the atlas's positive dose predictions that were compared with patients."""
    fam = pd.read_csv(os.path.join(figures.ATLAS, "families.csv"))
    d = fam[fam.question.eq("dose") & fam.pred.eq("yes") & fam.final.isin(["same", "other", "contra"])]
    d = d.assign(held=d.final.ne("contra")).merge(entry_markers("dose"), on=["slug", "model_id"], how="left")
    d = d.merge(pair_markers(), on="slug", how="left")
    rows = []
    for col in ("product_in_model", "model_filed", "prediction_level", "precedent", "human_genetics",
                "engaged_in_people", "potent"):
        g = d[d[col].notna()]
        rows.append(mf.rate_rows(g.assign(level=g[col].astype(str)), ["level"], rng).assign(marker=col))
    return pd.concat(rows)


def analyse() -> None:
    os.makedirs(OUT, exist_ok=True)
    f = predictions()
    rng = np.random.default_rng(figures.ATLAS_SEED)
    lab = pd.read_csv(LABELS, keep_default_na=False)
    kappas = {k: {"kappa": mf.kappa(lab[k + "_a"], lab[k + "_b"]),
                  "agree": float((lab[k + "_a"] == lab[k + "_b"]).mean())} for k in LEVELS}
    levels, summary = analyse_markers(f, rng)
    cls = within_class(f, rng)
    dose = dose_control(rng)
    f.drop(columns=["texts"]).to_csv(os.path.join(OUT, "predictions.csv"), index=False)
    levels.to_csv(os.path.join(OUT, "levels.csv"), index=False)
    summary.to_csv(os.path.join(OUT, "summary.csv"), index=False)
    cls.to_csv(os.path.join(OUT, "within_disease_class.csv"), index=False)
    dose.to_csv(os.path.join(OUT, "dose_control.csv"), index=False)
    chosen = summary[summary.p_given_carries.lt(0.05)].marker.tolist()
    num = {"kappa": kappas, "together": together(f, chosen) if chosen else None}
    json.dump(num, open(os.path.join(OUT, "numbers.json"), "w"), indent=1)
    pd.set_option("display.width", 250, "display.max_rows", 400, "display.max_columns", 40)
    print(json.dumps(kappas, indent=1))
    print(summary.round(3).to_string(index=False))
    print(levels[["marker", "scope", "level", "held", "n", "share", "boot_lo", "boot_hi"]].round(2)
          .to_string(index=False))
    print(cls.round(2).to_string(index=False))
    print(dose[["marker", "level", "held", "n", "share", "boot_lo", "boot_hi"]].round(2).to_string(index=False))
    print(json.dumps(num["together"], indent=1))


if __name__ == "__main__":
    {"design": design, "label": label, "analyse": analyse}[sys.argv[1]]()
