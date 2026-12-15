"""Model fidelity: the atlas models behind Fig. 3 relabelled on two pre-specified axes, how much of the patients'
disease a model contains (disease_content) and whether it was read out on the patients' endpoint (endpoint_match),
by the rubric report/audits/model_fidelity_rubric.md.

    python -m report.model_fidelity redact     # neutral description of each model, outcomes removed
    python -m report.model_fidelity label      # two blind labelling passes and the adjudication of disagreements
    python -m report.model_fidelity analyse    # hold rates by the new axes against Fig. 3's kinds

Inputs are the atlas tile drafts (analyses/model-system-atlas/drafts) and lessons families.csv; no database access.
Model responses are kept under .cache/model_fidelity so a rerun resends nothing it already has. `label` writes
report/audits/model_fidelity_labels.csv; `analyse` writes report/output/model_fidelity/.
"""
from __future__ import annotations

import json
import os
import sys
import threading
from concurrent.futures import ThreadPoolExecutor

import anthropic
import numpy as np
import pandas as pd
from dotenv import load_dotenv

from report import figures, frame
from report import paper_figures as pf

load_dotenv(os.path.join(frame.REPO, ".env"))

DRAFTS = os.path.join(frame.REPO, "analyses", "model-system-atlas", "drafts")
RUBRIC = os.path.join(frame.REPO, "report", "audits", "model_fidelity_rubric.md")
LABELS = pf.FIDELITY_LABELS
CACHE = os.path.join(frame.REPO, ".cache", "model_fidelity")
OUT = os.path.join(figures.OUT, "model_fidelity")

REDACTOR, LEAK_CHECKER = "claude-opus-5", "claude-haiku-5-5"
CODERS = {"a": "claude-opus-5", "b": "claude-sonnet-5-5"}
REFUSAL_TRIES = 4  # a call refused this many times stops the run
ADJUDICATOR = "claude-opus-4-8"
# USD per million input / output tokens, for the cost line of each pass
PRICE = {"claude-opus-5": (5, 25), "claude-opus-5-5": (5, 25), "claude-sonnet-5-5": (3, 15),
         "claude-haiku-5-5": (1, 5), "claude-opus-4-8": (5, 25)}

CONTENT = ["patients_disease", "engineered_cause", "provoked_disease", "healthy_system_symptom"]
ENDPOINT = ["same", "proxy"]
# The fields of an atlas efficacy entry the redaction pass reads: what the model and the patients were, and the
# entry's own prose; status, verdict, magnitude and the rest of the scoring are never sent
ENTRY_FIELDS = ("model", "model_kind", "drug", "route", "population", "subjects", "combination_with", "endpoint_role",
                "short", "note", "quote")


def rubric() -> str:
    """The rubric between its RUBRIC START and RUBRIC END marker lines, verbatim."""
    lines = open(RUBRIC).read().splitlines()
    return "\n".join(lines[lines.index("RUBRIC START") + 1:lines.index("RUBRIC END")]).strip()


def model_key(slug: str, model_id: str) -> str:
    return f"{slug}::{model_id}"


def tile_payloads() -> dict[str, dict]:
    """Per model of Fig. 3a, what the redaction pass reads: the tile's disease, population and mechanism, and every
    efficacy entry of the model with ENTRY_FIELDS only."""
    out = {}
    for (slug, model_id), _ in pf.fig3_predictions().groupby(["slug", "model_id"]):
        tile = json.load(open(os.path.join(DRAFTS, f"{slug}.json")))
        entries = [{k: e.get(k) for k in ENTRY_FIELDS if e.get(k) not in (None, "")}
                   for e in tile["cells"].get("efficacy", []) if e.get("model_id") == model_id]
        out[model_key(slug, model_id)] = {"disease": tile["disease"], "population": tile.get("population"),
                                          "mechanism": tile["mechanism"], "entries": entries}
    return out


# Calls --------------------------------------------------------------------------------------------------------------

_lock = threading.Lock()


def cached_call(name: str, key: str, model: str, system: str, user: str, schema: dict, effort: str = "medium") -> dict:
    """One structured Messages call, kept in .cache/model_fidelity/<name>.jsonl keyed by key and the request's text,
    so a rerun reuses it."""
    os.makedirs(CACHE, exist_ok=True)
    path = os.path.join(CACHE, f"{name}.jsonl")
    sig = f"{model}\n{system}\n{user}"
    with _lock:
        if os.path.exists(path):
            for line in open(path):
                r = json.loads(line)
                if r["key"] == key and r["sig"] == sig:
                    return r
    api = anthropic.Anthropic(max_retries=8)
    refusals = 0
    while True:
        msg = api.messages.create(model=model, max_tokens=16000,
                                  system=[{"type": "text", "text": system, "cache_control": {"type": "ephemeral"}}],
                                  output_config={"effort": effort, "format": {"type": "json_schema", "schema": schema}},
                                  messages=[{"role": "user", "content": user}])
        if msg.stop_reason != "refusal":
            break
        refusals += 1
        if refusals == REFUSAL_TRIES:
            raise RuntimeError(f"{model} refused {key} {refusals} times")
    text = next(b.text for b in msg.content if b.type == "text")
    u = msg.usage
    r = {"key": key, "sig": sig, "model": model, "refusals": refusals, "out": json.loads(text),
         "usage": {"input": u.input_tokens + (u.cache_read_input_tokens or 0) + (u.cache_creation_input_tokens or 0),
                   "output": u.output_tokens}}
    with _lock, open(path, "a") as f:
        f.write(json.dumps(r) + "\n")
    return r


def run_all(fn, keys: list[str], workers: int = 16) -> dict[str, dict]:
    with ThreadPoolExecutor(workers) as ex:
        return dict(zip(keys, ex.map(fn, keys)))


def cost(rs) -> tuple[float, int]:
    usd = sum((r["usage"]["input"] * PRICE[r["model"]][0] + r["usage"]["output"] * PRICE[r["model"]][1]) / 1e6
              for r in rs)
    return usd, len(rs)


# Redaction ----------------------------------------------------------------------------------------------------------

REDACT_SYSTEM = """You prepare a blinded description of one preclinical or early-clinical model system for coders who \
must not learn how the drug fared in patients.

You receive the disease, patient population and mechanism, and the atlas entries in which this model's efficacy \
prediction was compared with patients. The entries mix the model's side with the patients' results. Write three \
neutral fields:

- system: what the model system is: species, strain or cell type; whether it comes from patients, healthy donors or \
volunteers, an engineered line or animal, or an induced condition, and how any disease or disease-like state was \
produced (mutation, transgene, implanted tumour line or patient tumour, infection, chemical, diet, surgery, \
immunisation, allergen, acute challenge); and how the drug or tool was applied. Keep every specific name (strain, \
line, mutation, inducing agent).
- model_readout: what was measured in the model to make the efficacy prediction (the quantity or behaviour scored).
- patient_endpoint: the patient measure the prediction was compared with: name the measure (e.g. HbA1c change, \
objective response rate, ACR20, viral load, FEV1, a named rating scale, mutation at relapse) and whether it was the \
trial's primary or proof-of-concept endpoint, as far as the entries say.

Never write any result, number of effect, direction or verdict for the model or for the patients: no "worked", \
"failed", "improved", "reduced", "no effect", "met", "missed", "futility", "positive", "negative", "approved", \
"stopped", "confirmed", "contradicted", "as predicted", no response rates or p-values, no trial names that reveal an \
outcome, no years. Describe what was measured, never what was found. If the entries do not say something, write \
"not stated"."""

REDACT_SCHEMA = {"type": "object", "additionalProperties": False, "required": ["system", "model_readout",
                                                                                "patient_endpoint"],
                 "properties": {"system": {"type": "string"}, "model_readout": {"type": "string"},
                                "patient_endpoint": {"type": "string"}}}

LEAK_SYSTEM = """You audit a blinded description of a model system used to predict a drug's efficacy. The \
description must say what the model was and what was measured, and must reveal nothing about results: not whether \
the drug or class worked in the model or in patients, not whether the prediction held, not effect sizes, response \
rates, significance, trial success or failure, approval, discontinuation, or any hint of these. Naming a measure \
(e.g. "objective response rate", "tumour growth") is allowed; stating its value or direction is not. Study design \
is allowed too: durations, doses, arms, comparisons that were run, primary or secondary status, a prespecified \
threshold. Flag only text that states or implies what was found. Report leaks=true with the offending phrases, or \
leaks=false."""

LEAK_SCHEMA = {"type": "object", "additionalProperties": False, "required": ["leaks", "phrases"],
               "properties": {"leaks": {"type": "boolean"}, "phrases": {"type": "array", "items": {"type": "string"}}}}


def redact_user(p: dict, feedback: list[str] | None = None) -> str:
    text = json.dumps(p, indent=1, ensure_ascii=False)
    if feedback:
        text += ("\n\nAn earlier description leaked these outcome phrases; leave out anything like them:\n- "
                 + "\n- ".join(feedback))
    return text


def described(p: dict, r: dict) -> str:
    """The labeller's input: the model's identity and the redacted fields, nothing else."""
    first = p["entries"][0] if p["entries"] else {}
    drugs = sorted({e["drug"] for e in p["entries"] if e.get("drug") and e["drug"] != "class"})
    return "\n".join([f"Disease: {p['disease']}", f"Patient population: {p.get('population') or 'not stated'}",
                      f"Mechanism: {p['mechanism']}", f"Drugs: {', '.join(drugs) or 'the class'}",
                      f"Model (atlas name): {first.get('model', '')}", f"System type: {first.get('model_kind', '')}",
                      f"System: {r['system']}", f"Model readout: {r['model_readout']}",
                      f"Patient endpoint compared: {r['patient_endpoint']}"])


# Outcome text the leak check still flagged after the retries, cut by hand from the redacted fields (model_id ->
# phrases); the other flagged phrases describe the model's side or the trial design and stay
HAND_CUTS = {"hd-mouse-aso-phenotype": [" (specified at week 101, with an ad hoc analysis at week 69 in a trial "
                                        "halted early)"],
             "psoriasis-xenograft-agr129": [" Regulatory assessment (CHMP) cited the xenograft work as the mechanistic "
                                            "proof of concept."]}


def redact() -> pd.DataFrame:
    """Redact every model, check each for leaked outcomes, and redact a leaking one again with the phrases named
    (up to two retries); writes the inputs to .cache/model_fidelity/inputs.csv."""
    payloads = tile_payloads()
    calls = []

    def one(key):
        p, feedback = payloads[key], None
        for attempt in range(3):
            r = cached_call("redact", f"{key}#{attempt}", REDACTOR, REDACT_SYSTEM, redact_user(p, feedback),
                            REDACT_SCHEMA)
            calls.append(r)
            text = "\n".join(r["out"].values())
            check = cached_call("leak", f"{key}#{attempt}", LEAK_CHECKER, LEAK_SYSTEM, text, LEAK_SCHEMA, "low")
            calls.append(check)
            if not check["out"]["leaks"]:
                return {**r["out"], "redactions": attempt + 1, "leak_left": ""}
            feedback = check["out"]["phrases"]
        return {**r["out"], "redactions": 3, "leak_left": "; ".join(feedback)}

    done = run_all(one, list(payloads))
    rows = []
    for key, r in done.items():
        slug, model_id = key.split("::")
        for cut in HAND_CUTS.get(model_id, []):
            hit = [f for f in ("system", "model_readout", "patient_endpoint") if cut in r[f]]
            assert hit, f"{model_id}: hand cut not found"
            r = {**r, **{f: r[f].replace(cut, "") for f in hit}}
        rows.append({"slug": slug, "model_id": model_id, **r, "description": described(payloads[key], r)})
    d = pd.DataFrame(rows)
    d.to_csv(os.path.join(CACHE, "inputs.csv"), index=False)
    usd, n = cost(calls)
    print(f"redacted {len(d)} models; {int(d.redactions.gt(1).sum())} redacted again; "
          f"{int(d.leak_left.ne('').sum())} still flagged; {n} calls, ${usd:.2f}")
    return d


# Labelling ----------------------------------------------------------------------------------------------------------

LABEL_SCHEMA = {"type": "object", "additionalProperties": False,
                "required": ["disease_content", "endpoint_match", "reason"],
                "properties": {"disease_content": {"type": "string", "enum": CONTENT},
                               "endpoint_match": {"type": "string", "enum": ENDPOINT},
                               "reason": {"type": "string"}}}

ADJ_PREAMBLE = """Two coders labelled the model system below independently under the rubric that follows, and \
disagreed on at least one label. Read the description, both coders' labels and reasons, and decide each label under \
the rubric. Your reason names which coder you followed on each disagreement and why.

"""


def label() -> pd.DataFrame:
    """Two blind passes over the redacted inputs, a third pass on every model where they disagree on either label;
    writes LABELS."""
    inputs = pd.read_csv(os.path.join(CACHE, "inputs.csv"), keep_default_na=False)
    desc = dict(zip(inputs.slug + "::" + inputs.model_id, inputs.description))
    system, calls = rubric(), []
    coded = {}
    for coder, model in CODERS.items():
        res = run_all(lambda k, m=model, c=coder: cached_call(f"label_{c}", k, m, system, desc[k], LABEL_SCHEMA),
                      list(desc))
        calls += res.values()
        coded[coder] = {k: {**r["out"], "model": r["model"]} for k, r in res.items()}
    split = [k for k in desc if any(coded["a"][k][f] != coded["b"][k][f] for f in ("disease_content",
                                                                                   "endpoint_match"))]

    def adj_user(k):
        a, b = coded["a"][k], coded["b"][k]
        return (f"{desc[k]}\n\nCoder 1: disease_content={a['disease_content']}, endpoint_match={a['endpoint_match']}. "
                f"Reason: {a['reason']}\nCoder 2: disease_content={b['disease_content']}, "
                f"endpoint_match={b['endpoint_match']}. Reason: {b['reason']}")

    adj = run_all(lambda k: cached_call("adjudicate", k, ADJUDICATOR, ADJ_PREAMBLE + system, adj_user(k),
                                        LABEL_SCHEMA), split)
    calls += adj.values()
    rows = []
    for r in inputs.itertuples():
        k = f"{r.slug}::{r.model_id}"
        a, b = coded["a"][k], coded["b"][k]
        final = adj[k]["out"] if k in adj else a
        rows.append({"slug": r.slug, "model_id": r.model_id, "system": r.system, "model_readout": r.model_readout,
                     "patient_endpoint": r.patient_endpoint,
                     "content_a": a["disease_content"], "content_b": b["disease_content"],
                     "endpoint_a": a["endpoint_match"], "endpoint_b": b["endpoint_match"],
                     "disease_content": final["disease_content"], "endpoint_match": final["endpoint_match"],
                     "adjudicated": k in adj, "model_a": a["model"], "model_b": b["model"], "reason_a": a["reason"], "reason_b": b["reason"],
                     "adjudication_note": adj[k]["out"]["reason"] if k in adj else ""})
    out = pd.DataFrame(rows)
    out.to_csv(LABELS, index=False)
    usd, n = cost(calls)
    print(f"labelled {len(out)} models; {len(split)} adjudicated; {n} calls, ${usd:.2f}")
    return out


# Analysis -----------------------------------------------------------------------------------------------------------

def kappa(a: pd.Series, b: pd.Series, order: list[str] | None = None) -> float:
    """Cohen's kappa of two label columns; with order, linearly weighted on that order."""
    cats = order or sorted(set(a) | set(b))
    idx = {c: i for i, c in enumerate(cats)}
    m = np.zeros((len(cats), len(cats)))
    for x, y in zip(a, b):
        m[idx[x], idx[y]] += 1
    m /= m.sum()
    k = len(cats)
    w = (np.abs(np.subtract.outer(np.arange(k), np.arange(k))) / (k - 1) if order
         else (1 - np.eye(k)))
    expected = np.outer(m.sum(1), m.sum(0))
    return float(1 - (w * m).sum() / (w * expected).sum())


def wilson(k: int, n: int) -> tuple[float, float]:
    from statsmodels.stats.proportion import proportion_confint
    return tuple(float(x) for x in proportion_confint(k, n, method="wilson"))


def rate_rows(f: pd.DataFrame, by: list[str], rng) -> pd.DataFrame:
    rows = []
    for key, g in f.groupby(by):
        k, n, lo, hi = pf.held_rate(g, rng)
        wl, wh = wilson(k, n)
        rows.append({**dict(zip(by, key if isinstance(key, tuple) else (key,))), "held": k, "n": n,
                     "share": k / n, "models": g[["slug", "model_id"]].drop_duplicates().shape[0],
                     "pairs": g.slug.nunique(), "wilson_lo": wl, "wilson_hi": wh, "boot_lo": lo, "boot_hi": hi})
    return pd.DataFrame(rows)


KIND_GROUP = {"human_genetics": "human", "clinical_observation": "human",
              "human_cell_perturbation": "cells", "cell_line_perturbation": "cells",
              "mouse_genetics": "animals", "animal_model_pharmacology": "animals"}
AREA_OF = {a: title for title, areas in pf.FIG3_AREAS if areas for a in areas}
TRANSPLANTED = ("xenograft_cell_line", "syngeneic_tumour")


def labelled() -> pd.DataFrame:
    """The predictions of Fig. 3a with their model's final labels, broad group of kinds and disease area."""
    f = pf.fidelity_predictions()
    return f.assign(group=f.kind.map(KIND_GROUP), area3=f.area.map(AREA_OF).fillna("Every other area"),
                    y=f.held.astype(int))


def fits(f: pd.DataFrame) -> dict:
    """Kind-only, fidelity-only and both, as logistic and modified-Poisson models with standard errors clustered
    on disease-mechanism pairs: AIC, likelihood-ratio tests of each axis over the other, and AUROC under
    leave-one-pair-out cross-validation."""
    import statsmodels.formula.api as smf
    import statsmodels.api as sm
    from scipy import stats
    from sklearn.metrics import roc_auc_score

    groups = f.slug.astype("category").cat.codes
    specs = {"kind": "y ~ C(kind)", "content": "y ~ C(disease_content)", "endpoint": "y ~ C(endpoint_match)",
             "fidelity": "y ~ C(disease_content) + C(endpoint_match)",
             "kind+fidelity": "y ~ C(kind) + C(disease_content) + C(endpoint_match)",
             "kind+content": "y ~ C(kind) + C(disease_content)", "area": "y ~ C(area3)",
             "area+content": "y ~ C(area3) + C(disease_content)", "area+endpoint": "y ~ C(area3) + C(endpoint_match)",
             "area+kind": "y ~ C(area3) + C(kind)"}
    folds = [np.random.default_rng(CV_SEED + r).permutation(f.slug.unique()) for r in range(CV_REPEATS)]
    out = {"models": {}}
    llf = {}
    for name, formula in specs.items():
        logit = smf.glm(formula, f, family=sm.families.Binomial()).fit(cov_type="cluster",
                                                                     cov_kwds={"groups": groups})
        llf[name] = logit.llf
        pois = smf.glm(formula, f, family=sm.families.Poisson()).fit(cov_type="cluster", cov_kwds={"groups": groups})
        preds = held_out(f, formula, [[s] for s in f.slug.unique()])
        kfold = [roc_auc_score(f.y, held_out(f, formula, np.array_split(order, CV_FOLDS))) for order in folds]
        out["models"][name] = {"formula": formula, "df_model": int(logit.df_model), "aic": float(logit.aic),
                               "loglik": float(logit.llf),
                               "auroc_in_sample": float(roc_auc_score(f.y, logit.predict(f))),
                               "cv_auroc": float(roc_auc_score(f.y, preds)), "cv10_auroc": float(np.mean(kfold)),
                               "cv_logloss": float(-np.mean(f.y * np.log(preds) + (1 - f.y) * np.log(1 - preds))),
                               "rr": {k: [float(np.exp(pois.params[k])), float(np.exp(pois.conf_int().loc[k, 0])),
                                          float(np.exp(pois.conf_int().loc[k, 1])), float(pois.pvalues[k])]
                                      for k in pois.params.index if k != "Intercept"}}

    def lr(big, small):
        d = 2 * (llf[big] - llf[small])
        df = out["models"][big]["df_model"] - out["models"][small]["df_model"]
        return {"chi2": float(d), "df": df, "p": float(stats.chi2.sf(d, df))}

    out["lr"] = {"fidelity_over_kind": lr("kind+fidelity", "kind"), "kind_over_fidelity": lr("kind+fidelity",
                                                                                              "fidelity"),
                 "content_over_kind": lr("kind+content", "kind"), "endpoint_over_content": lr("fidelity", "content"),
                 "content_over_endpoint": lr("fidelity", "endpoint"),
                 "content_over_area": lr("area+content", "area"), "endpoint_over_area": lr("area+endpoint", "area"),
                 "kind_over_area": lr("area+kind", "area")}
    return out


CV_FOLDS, CV_REPEATS, CV_SEED = 10, 20, 20261212  # grouped 10-fold cross-validation over pairs, repeated


def held_out(f: pd.DataFrame, formula: str, groups) -> np.ndarray:
    """Predicted probability of holding for each prediction from a logistic fit without its group of pairs."""
    import statsmodels.formula.api as smf
    import statsmodels.api as sm
    preds = np.zeros(len(f))
    for g in groups:
        test = f.slug.isin(g).to_numpy()
        m = smf.glm(formula, f[~test], family=sm.families.Binomial()).fit()
        preds[test] = np.clip(m.predict(f[test]).to_numpy(), 1e-6, 1 - 1e-6)
    return preds


def within(f: pd.DataFrame, col: str, rng) -> pd.DataFrame:
    """Hold rate of each level of the axis col inside each broad group of kinds and inside each disease area."""
    return pd.concat([rate_rows(f, ["group", col], rng).rename(columns={"group": "stratum"}).assign(by="kind group"),
                      rate_rows(f, ["area3", col], rng).rename(columns={"area3": "stratum"}).assign(by="area")])


def mantel_haenszel(f: pd.DataFrame, strata: str, col: str, top: str) -> dict:
    """Pooled odds ratio of holding, top level of col against the rest, across strata (statsmodels StratifiedTable)."""
    from statsmodels.stats.contingency_tables import StratifiedTable
    tables = []
    for _, g in f.groupby(strata):
        t = np.array([[((g[col] == top) & g.held).sum(), ((g[col] == top) & ~g.held).sum()],
                      [((g[col] != top) & g.held).sum(), ((g[col] != top) & ~g.held).sum()]], dtype=float)
        if (t.sum(1) > 0).all():
            tables.append(t + 0.5 * (t == 0).any())
    s = StratifiedTable(tables)
    lo, hi = s.oddsratio_pooled_confint()
    return {"or": float(s.oddsratio_pooled), "lo": float(lo), "hi": float(hi), "p": float(s.test_null_odds().pvalue),
            "strata": len(tables)}


def analyse() -> dict:
    os.makedirs(OUT, exist_ok=True)
    lab = pd.read_csv(LABELS)
    f = labelled()
    rng = np.random.default_rng(figures.ATLAS_SEED)
    num = {"predictions": len(f), "held": int(f.held.sum()), "models": len(lab), "pairs": int(f.slug.nunique()),
           "kappa": {"disease_content": kappa(lab.content_a, lab.content_b),
                     "disease_content_linear": kappa(lab.content_a, lab.content_b, CONTENT),
                     "endpoint_match": kappa(lab.endpoint_a, lab.endpoint_b),
                     "agree_content": float((lab.content_a == lab.content_b).mean()),
                     "agree_endpoint": float((lab.endpoint_a == lab.endpoint_b).mean()),
                     "adjudicated": int(lab.adjudicated.sum())}}
    tables = {"by_content": rate_rows(f, ["disease_content"], rng),
              "by_endpoint": rate_rows(f, ["endpoint_match"], rng),
              "by_cross": rate_rows(f, ["disease_content", "endpoint_match"], rng),
              "by_kind": rate_rows(f, ["kind"], rng),
              "by_family_content": rate_rows(f, ["kind", "family", "disease_content", "endpoint_match"], rng),
              "within_content": within(f, "disease_content", rng),
              "within_endpoint": within(f, "endpoint_match", rng)}
    s = f.copy()
    s.loc[s.family.isin(TRANSPLANTED) & s.disease_content.eq("engineered_cause"), "disease_content"] = \
        "provoked_disease"
    tables["sensitivity_transplanted"] = rate_rows(s, ["disease_content"], rng)
    p = f.copy()
    p.loc[p.family.isin(TRANSPLANTED) & p.disease_content.eq("engineered_cause"), "disease_content"] = \
        "patients_disease"
    tables["sensitivity_transplanted_patients"] = rate_rows(p, ["disease_content"], rng)
    for name, t in tables.items():
        t.to_csv(os.path.join(OUT, f"{name}.csv"), index=False)
    f["patients"] = f.disease_content.eq("patients_disease")
    num["fits"] = fits(f)
    num["fits_sensitivity_transplanted"] = fits(s)["models"]
    num["fits_sensitivity_transplanted_patients"] = fits(p)["models"]
    num["mantel_haenszel"] = {
        "patients_disease_vs_rest_within_kind": mantel_haenszel(f, "kind", "disease_content", "patients_disease"),
        "patients_disease_vs_rest_within_area": mantel_haenszel(f, "area3", "disease_content", "patients_disease"),
        "same_vs_proxy_within_kind": mantel_haenszel(f, "kind", "endpoint_match", "same"),
        "same_vs_proxy_within_content": mantel_haenszel(f, "disease_content", "endpoint_match", "same"),
        "same_vs_proxy_within_area": mantel_haenszel(f, "area3", "endpoint_match", "same")}
    # Exploratory, not pre-specified: the two levels that carry the disease or its cause against the two that do not
    f["has_disease"] = f.disease_content.isin(["patients_disease", "engineered_cause"]).map({True: "yes", False: "no"})
    two = pd.concat([rate_rows(f, ["has_disease"], rng).assign(stratum="all"),
                     rate_rows(f, ["group", "has_disease"], rng).rename(columns={"group": "stratum"}),
                     rate_rows(f, ["area3", "has_disease"], rng).rename(columns={"area3": "stratum"})])
    two.to_csv(os.path.join(OUT, "exploratory_two_level.csv"), index=False)
    num["mantel_haenszel"]["exploratory_has_disease_within_kind"] = mantel_haenszel(f, "kind", "has_disease", "yes")
    num["mantel_haenszel"]["exploratory_has_disease_within_area"] = mantel_haenszel(f, "area3", "has_disease", "yes")
    num["crosstab_kind_content"] = pd.crosstab(f.kind, f.disease_content).to_dict()
    num["crosstab_family_content"] = {fam: g.disease_content.value_counts().to_dict()
                                      for fam, g in f.groupby("family")}
    json.dump(num, open(os.path.join(OUT, "numbers.json"), "w"), indent=1)
    for name in ("by_content", "by_endpoint", "by_cross", "by_kind", "sensitivity_transplanted",
                 "sensitivity_transplanted_patients"):
        print(f"\n{name}\n", tables[name].round(3).to_string(index=False))
    print(json.dumps({k: num[k] for k in ("kappa", "mantel_haenszel")}, indent=1))
    print(two.round(3).to_string(index=False))
    print(json.dumps({k: {x: v[x] for x in ("aic", "auroc_in_sample", "cv_auroc", "cv10_auroc", "df_model")} for k, v in num["fits"]["models"].items()},
                     indent=1))
    print(json.dumps(num["fits"]["lr"], indent=1))
    return num


if __name__ == "__main__":
    {"redact": redact, "label": label, "analyse": analyse}[sys.argv[1]]()
