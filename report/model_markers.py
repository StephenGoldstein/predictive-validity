"""Markers of a predictive model: which features of the atlas models behind Fig. 3, of how they were used and of
their setting mark the positive efficacy predictions that held in patients, beyond carrying the disease or its cause
(report.model_fidelity). Hypotheses, labels and analysis are fixed in report/audits/model_markers_rubric.md.

    python -m report.model_markers design     # a redacted description of each model's experimental design
    python -m report.model_markers label      # two blind labelling passes and the adjudication of disagreements
    python -m report.model_markers sources    # design read from each model's publication where the atlas is silent
    python -m report.model_markers relabel    # timing, background therapy and duration labelled again from it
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


# Design read from the model's own publication -----------------------------------------------------------------------

SOURCE_READER = "claude-sonnet-5-5"
SOURCE_TOOLS = [{"type": "web_search_20260209", "name": "web_search", "max_uses": 3},
                {"type": "web_fetch_20260209", "name": "web_fetch", "max_uses": 3, "max_content_tokens": 25000}]
SOURCE_LABELS = ("timing", "background_therapy", "duration")  # the labels taken from the source-read design
SOURCE_SYSTEM = DESIGN_SYSTEM.replace(
    "You receive the disease, patient population and mechanism, and the atlas entries in which this model's efficacy "
    "prediction was compared with patients. The entries mix the model's side with the patients' results.",
    "You receive the disease and mechanism, the drugs, the model system, and the sources cited for the model. Find "
    "and read the publication that reports the model experiment itself (fetch the cited source first; search only "
    "if it cannot be read or does not describe the experiment). Read its methods.").replace(
    'write "not stated" when the entries do not say', 'write "not stated" when the publication does not say') + """

Answer with one JSON object and nothing else: {"found": true or false, "source": the URL of the publication you \
read or "", "design": the description, or "not found" when no publication describing the experiment could be read}."""
SOURCE_SCHEMA = {"type": "object", "additionalProperties": False, "required": ["found", "source", "design"],
                 "properties": {"found": {"type": "boolean"}, "source": {"type": "string"},
                                "design": {"type": "string"}}}
SCRUB_SYSTEM = """Rewrite the description of an experiment's design below so that it states nothing about results: \
remove every phrase that says or implies what was found, in the model or in patients, and keep every statement of \
what was done. Answer with the rewritten description only, as the design field."""


def searched_call(key: str, user: str) -> dict:
    """One web-search call of SOURCE_READER, kept in .cache/model_fidelity/source_design.jsonl; a paused turn is
    resumed, and the answer is the JSON object in the last text block."""
    import anthropic
    path = os.path.join(mf.CACHE, "source_design.jsonl")
    sig = f"{SOURCE_READER}\n{SOURCE_SYSTEM}\n{user}"
    with mf._lock:
        if os.path.exists(path):
            for line in open(path):
                r = json.loads(line)
                if r["key"] == key and r["sig"] == sig:
                    return r
    api = anthropic.Anthropic(max_retries=8)
    messages, content, usage = [{"role": "user", "content": user}], [], {"input": 0, "output": 0, "searches": 0}
    for _ in range(5):
        msg = api.messages.create(model=SOURCE_READER, max_tokens=8000, system=SOURCE_SYSTEM, tools=SOURCE_TOOLS,
                                  messages=messages)
        content += msg.content
        usage["input"] += msg.usage.input_tokens + (msg.usage.cache_read_input_tokens or 0)
        usage["output"] += msg.usage.output_tokens
        server = getattr(msg.usage, "server_tool_use", None)
        usage["searches"] += (server.web_search_requests or 0) if server else 0
        if msg.stop_reason != "pause_turn":
            break
        messages = [messages[0], {"role": "assistant", "content": content}]
    text = next((b.text for b in reversed(content) if b.type == "text"), "")
    try:
        out = json.loads(text[text.index("{"):text.rindex("}") + 1])
        out = {"found": bool(out.get("found")), "source": str(out.get("source", "")), "design": str(out["design"])}
    except (ValueError, KeyError):
        out = {"found": False, "source": "", "design": "not found"}
    r = {"key": key, "sig": sig, "model": SOURCE_READER, "out": out, "usage": usage}
    with mf._lock, open(path, "a") as f:
        f.write(json.dumps(r) + "\n")
    return r


def sources() -> pd.DataFrame:
    """For each animal or ex vivo model with timing, background therapy or duration not stated, the design read from
    its publication, leak-checked and scrubbed when it leaks; writes .cache/model_fidelity/source_inputs.csv."""
    lab = pd.read_csv(LABELS, keep_default_na=False)
    kind = pf.fig3_predictions().drop_duplicates(["slug", "model_id"]).set_index(["slug", "model_id"]).model_kind
    inputs = pd.read_csv(os.path.join(mf.CACHE, "inputs.csv"), keep_default_na=False).set_index(["slug", "model_id"])
    need = [(r.slug, r.model_id) for r in lab.itertuples()
            if kind[(r.slug, r.model_id)] in ("animal", "ex_vivo")
            and any(getattr(r, c) == "not_stated" for c in SOURCE_LABELS)]
    calls = []

    def one(km):
        slug, model_id = km
        tile = json.load(open(os.path.join(mf.DRAFTS, f"{slug}.json")))
        es = [e for e in tile["cells"].get("efficacy", []) if e.get("model_id") == model_id]
        cited = list(dict.fromkeys(u for e in es for u in (e.get("model_src"), e.get("src"))
                                   if u and "clinicaltrials.gov" not in u))
        drugs = sorted({e["drug"] for e in es if e.get("drug") and e["drug"] != "class"})
        user = "\n".join([f"Disease: {tile['disease']}", f"Mechanism: {tile['mechanism']}",
                          f"Drugs: {', '.join(drugs) or 'the class'}", f"Model: {es[0].get('model', '')}",
                          f"System: {inputs.loc[(slug, model_id), 'system']}", "Sources cited for the model:",
                          *[f"- {u}" for u in cited]])
        r = searched_call(mf.model_key(slug, model_id), user)
        calls.append(r)
        text, left = r["out"]["design"], ""
        if r["out"]["found"]:
            for attempt in range(3):
                check = mf.cached_call("source_leak", f"{slug}::{model_id}#{attempt}", mf.LEAK_CHECKER,
                                       mf.LEAK_SYSTEM, text, mf.LEAK_SCHEMA, "low")
                if not check["out"]["leaks"]:
                    left = ""
                    break
                left = "; ".join(check["out"]["phrases"])
                text = mf.cached_call("source_scrub", f"{slug}::{model_id}#{attempt}", mf.REDACTOR, SCRUB_SYSTEM,
                                      text + "\n\nPhrases to remove:\n- " + "\n- ".join(check["out"]["phrases"]),
                                      DESIGN_SCHEMA)["out"]["design"]
        return {"slug": slug, "model_id": model_id, "found": r["out"]["found"], "source": r["out"]["source"],
                "source_design": text, "source_leak_left": left}

    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(16) as ex:
        d = pd.DataFrame(list(ex.map(one, need)))
    d["description"] = [inputs.loc[(s, m), "description"] + "\nDesign: " + t
                        for s, m, t in zip(d.slug, d.model_id, d.source_design)]
    d.to_csv(os.path.join(mf.CACHE, "source_inputs.csv"), index=False)
    tok = sum(c["usage"]["input"] for c in calls), sum(c["usage"]["output"] for c in calls)
    usd = (tok[0] * 3 + tok[1] * 15) / 1e6 + sum(c["usage"]["searches"] for c in calls) * 0.01
    print(f"read sources for {len(d)} models; found {int(d.found.sum())}; {int(d.source_leak_left.ne('').sum())} "
          f"still flagged; about ${usd:.2f} before the leak checks")
    return d


def relabel() -> pd.DataFrame:
    """Label timing, background_therapy and duration again from the source-read designs (two coders, adjudication on
    a disagreement over those three), and replace a not_stated first label with it; rewrites LABELS with the first
    labels kept in <label>_first."""
    src = pd.read_csv(os.path.join(mf.CACHE, "source_inputs.csv"), keep_default_na=False)
    src = src[src.found]
    desc = dict(zip(src.slug + "::" + src.model_id, src.description))
    system, calls, coded = rubric(), [], {}
    for coder, model in mf.CODERS.items():
        res = mf.run_all(lambda k, m=model, c=coder: mf.cached_call(f"markers2_{c}", k, m, system, desc[k],
                                                                    LABEL_SCHEMA), list(desc))
        calls += res.values()
        coded[coder] = {k: r["out"] for k, r in res.items()}
    split = [k for k in desc if any(coded["a"][k][f] != coded["b"][k][f] for f in SOURCE_LABELS)]

    def adj_user(k):
        a, b = coded["a"][k], coded["b"][k]
        said = lambda c: ", ".join(f"{f}={c[f]}" for f in LEVELS)  # noqa: E731
        return f"{desc[k]}\n\nCoder 1: {said(a)}. Reason: {a['reason']}\nCoder 2: {said(b)}. Reason: {b['reason']}"

    adj = mf.run_all(lambda k: mf.cached_call("markers2_adjudicate", k, mf.ADJUDICATOR, ADJ_PREAMBLE + system,
                                              adj_user(k), LABEL_SCHEMA), split)
    calls += adj.values()
    lab = pd.read_csv(LABELS, keep_default_na=False)
    key = lab.slug + "::" + lab.model_id
    for f in SOURCE_LABELS:
        first = lab[f + "_first"] if f + "_first" in lab else lab[f]
        second = key.map(lambda k: (adj[k]["out"] if k in adj else coded["a"][k])[f] if k in desc else "")
        lab[f + "_first"] = first
        lab[f + "_source"] = second
        lab[f] = np.where(first.eq("not_stated") & second.ne(""), second, first)
        both = key.isin(desc)
        a2, b2 = key[both].map(lambda k: coded["a"][k][f]), key[both].map(lambda k: coded["b"][k][f])
        print(f"  {f}: second-pass kappa {mf.kappa(a2, b2):.2f}; now {lab[f].value_counts().to_dict()}")
    lab.to_csv(LABELS, index=False)
    usd, n = mf.cost(calls)
    print(f"relabelled {len(desc)} models; {len(split)} adjudicated; {n} calls, ${usd:.2f}")
    return lab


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
    either = out.human_genetics.eq(True) | out.tumour_mutation.eq(True)
    out["genetic_or_mutation"] = either.astype(object).where(out.human_genetics.notna())
    cls = frame.query("SELECT mondo_id, class AS disease_class FROM preclin.disease_class")
    out = out.merge(cls, on="mondo_id", how="left")
    out["pair_modality"] = out.modality_groups.map(lambda m: m[0] if len(m) == 1 else "several")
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
        "modality": ("H18", f.pair_modality, everyone, "small molecule"),
        "precedent": ("H19", f.precedent, everyone, True),
        "human_genetics": ("H20", f.human_genetics, everyone, True),
        "genetic_or_mutation": ("H20", f.genetic_or_mutation, everyone, True),
        "engaged_in_people": ("H21", f.engaged_in_people, everyone, True),
        "potent": ("H22", f.potent, everyone, True),
    }


# Analysis -----------------------------------------------------------------------------------------------------------

MIN_LEVEL = 8  # a level with fewer predictions is counted and left out of the marker's test
# Markers that follow from the outcome, reported and left out of the multiplicity family and the joint model: a
# model is in a regulatory filing only when a member drug was filed
CIRCULAR = {"model_filed"}
# The exploratory tally: the markers a prediction can have, each a column of predictions() and its favourable level
TALLY = {"carries": True, "target_relation": "the_cause", "population_match": "same_driver",
         "patient_endpoint_type": "measured"}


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
    s["circular"] = s.marker.isin(CIRCULAR)
    s["q_given_carries"] = benjamini_hochberg(s.p_given_carries.where(~s.circular))
    return pd.concat(levels), s


def tally(f: pd.DataFrame, rng) -> pd.DataFrame:
    """Exploratory: share held by how many of TALLY's markers a prediction has."""
    n = sum((f[c] == v).astype(int) for c, v in TALLY.items())
    return mf.rate_rows(f.assign(markers=n), ["markers"], rng)


def cause_cross(f: pd.DataFrame, rng) -> pd.DataFrame:
    """Exploratory: among carrying models, share held by whether the drug's target is the cause and whether the
    patients tested share the model's driver."""
    g = f[f.carries].assign(target_is_cause=f.target_relation.eq("the_cause"),
                            same_driver=f.population_match.eq("same_driver"))
    return mf.rate_rows(g, ["target_is_cause", "same_driver"], rng)


def stratified(f: pd.DataFrame) -> pd.DataFrame:
    """Mantel-Haenszel odds ratio of holding for each binary contrast within disease class, disease area and the four
    levels of disease content."""
    rows = []
    for name, (col, top) in {"carries": ("carries", True), **{k: (k, v) for k, v in TALLY.items() if k != "carries"},
                             "conserved_physiology": ("conserved_physiology", "yes")}.items():
        g = f.assign(c=(f[col] == top).map({True: "yes", False: "no"}))
        for strata in ("disease_class", "area3", "disease_content"):
            if name == "carries" and strata == "disease_content":
                continue
            rows.append({"marker": name, "within": strata, **mf.mantel_haenszel(g, strata, "c", "yes")})
    return pd.DataFrame(rows)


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
    extra = {"tally": tally(f, rng), "cause_cross": cause_cross(f, rng), "stratified": stratified(f)}
    for name, t in extra.items():
        t.to_csv(os.path.join(OUT, f"{name}.csv"), index=False)
    chosen = summary[summary.p_given_carries.lt(0.05) & ~summary.circular].marker.tolist()
    num = {"kappa": kappas, "together": together(f, chosen) if chosen else None,
           "together_blind": together(f, ["target_relation", "population_match", "patient_endpoint_type",
                                          "conserved_physiology"])}
    json.dump(num, open(os.path.join(OUT, "numbers.json"), "w"), indent=1)
    pd.set_option("display.width", 250, "display.max_rows", 400, "display.max_columns", 40)
    print(json.dumps(kappas, indent=1))
    print(summary.round(3).to_string(index=False))
    print(levels[["marker", "scope", "level", "held", "n", "share", "boot_lo", "boot_hi"]].round(2)
          .to_string(index=False))
    print(cls.round(2).to_string(index=False))
    print(dose[["marker", "level", "held", "n", "share", "boot_lo", "boot_hi"]].round(2).to_string(index=False))
    for t in extra.values():
        print(t.round(2).to_string(index=False))
    print(json.dumps({k: num[k] for k in ("together", "together_blind")}, indent=1))


# Figure -------------------------------------------------------------------------------------------------------------

# The figure's rows: (label, column of predictions(), level drawn filled, name of the filled dot's side, name of the
# open dot's side, the predictions the row is drawn on: every one, the carrying models or the others)
FIGURE_ROWS = [
    ("The model", [
        ("Carries the disease or its cause", "carries", "True", "all"),
        ("The drug's target is that cause", "target_relation", "the_cause", "carries"),
        ("The patients tested share the model's driver", "population_match", "same_driver", "carries"),
        ("Species other than a rodent (animal models)", "species_nonrodent", "nonrodent", "all"),
        ("The clinical molecule itself was tested", "product_in_model", "True", "all")]),
    ("The readout", [
        ("Patient endpoint measured, not rated", "patient_endpoint_type", "measured", "all"),
        ("Same physiological variable in model and patients", "conserved_physiology", "yes", "other"),
        ("Model read on organ function or outcome, not a cell marker", "readout_level", "higher", "all")]),
    ("The experiment", [
        ("Established disease treated, not prevention", "timing", "established", "other"),
        ("Tested on top of standard treatment", "background_therapy", "on_standard", "all"),
        ("Dosed for four weeks or longer", "duration", "long", "all")]),
    ("The setting", [
        ("Two or more other kinds of model agreed", "other_families", "2+", "all"),
        ("Target already approved in a close disease", "precedent", "True", "all"),
        ("Human genetics links the target to the disease", "human_genetics", "True", "all"),
        ("Drug shown to act on its target in people", "engaged_in_people", "True", "all")])]
SCOPE_NOTE = {"all": "", "carries": "\namong models driven by the cause", "other": "\namong models driven by another trigger"}


def figure_frame(f: pd.DataFrame) -> pd.DataFrame:
    m = markers(f)
    cols = {name: col.astype(object).where(subset) for name, (_, col, subset, _) in m.items()}
    g = f.assign(**{k: v for k, v in cols.items() if k not in f.columns or k in ("species_nonrodent",)})
    g["other_families"] = cols["other_families"]
    g["readout_level"] = f.readout_level.map({"molecular_cellular": "cell", "tissue_organ": "higher",
                                              "organism": "higher"})
    return g


@pf.styled
def figure() -> pd.DataFrame:
    """One row per marker: the share of positive efficacy predictions that held with the marker (filled) and without
    it (open), with the 95% interval of the difference from resampling disease-mechanism pairs at right."""
    import matplotlib.lines
    import matplotlib.pyplot as plt
    journal = pf.journal
    f = figure_frame(predictions())
    rng = np.random.default_rng(figures.ATLAS_SEED)
    fig = plt.figure(figsize=(journal.DOUBLE, 125 * journal.MM))
    ax = fig.add_axes((0.36, 0.09, 0.30, 0.83))
    values, ticks, labels, y = [], [], [], 0.0
    for heading, rows in FIGURE_ROWS:
        ax.text(-0.02, y, heading, transform=ax.get_yaxis_transform(), ha="right", va="center", fontweight="bold")
        y -= 1
        for title, col, top, scope in rows:
            g = f if scope == "all" else f[f.carries] if scope == "carries" else f[~f.carries]
            x = g[col].astype(object)
            g = g[x.notna() & ~x.isin(UNDEFINED)]
            c = g[col].astype(str).eq(top)
            d = g.assign(c=c)
            diff, lo, hi = difference(d, rng)
            with_, without = (int((c & g.held).sum()), int(c.sum())), (int((~c & g.held).sum()), int((~c).sum()))
            xs = [k / n * 100 for k, n in (with_, without)]
            ax.plot(xs, [y, y], color=journal.MID, linewidth=0.75, zorder=1)
            for x_, fill in zip(xs, (journal.INK, "white")):
                ax.plot(x_, y, "o", markersize=4, color=journal.INK, markeredgewidth=0.8, markerfacecolor=fill,
                        zorder=3, clip_on=False)
            ax.text(103, y, f"{with_[0]} of {with_[1]} vs {without[0]} of {without[1]};  "
                            f"{diff * 100:+.0f} ({lo * 100:.0f} to {hi * 100:.0f})",
                    va="center", fontsize=journal.FLOOR, clip_on=False)
            values.append({"group": heading, "marker": title, "column": col, "scope": scope, "held_with": with_[0],
                           "n_with": with_[1], "held_without": without[0], "n_without": without[1],
                           "difference": diff, "lo": lo, "hi": hi})
            ticks.append(y)
            labels.append(title + SCOPE_NOTE[scope])
            y -= 1
        y -= 0.4
    ax.set_yticks(ticks, labels)
    ax.set_ylim(y + 0.6, 0.6)
    pf.axis_share(ax)
    handles = [matplotlib.lines.Line2D([], [], marker="o", linestyle="", color=journal.INK, markersize=4,
                                       markerfacecolor=fill, markeredgewidth=0.8, label=label)
               for fill, label in ((journal.INK, "With the feature"), ("white", "Without it"))]
    ax.legend(handles=handles, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2, fontsize=journal.FLOOR,
              handletextpad=0.2, borderaxespad=0.2)
    out = pd.DataFrame(values)
    journal.save(fig, os.path.join(pf.PAPER, "extended_model_markers"), out)
    return out

FAILURE_MODES = [  # first that applies: (key, label, what to change)
    ("healthy", "Healthy system given\na symptom or challenge", lambda f: f.disease_content.eq("healthy_system_symptom")),
    ("provoked", "Disease provoked by a trigger\nother than the patients' cause", lambda f: f.disease_content.eq("provoked_disease")),
    ("downstream", "Carries the cause; the drug\nacts downstream of it", lambda f: f.target_relation.ne("the_cause")),
    ("unselected", "Drug hits the cause; patients\nnot selected for it",
     lambda f: f.population_match.ne("same_driver")),
    ("matched", "Cause, target and\npatients all matched", lambda f: pd.Series(True, index=f.index))]


def failure_modes(f: pd.DataFrame) -> pd.DataFrame:
    """Each prediction under the first mismatch in FAILURE_MODES between its model and the trial, with the counts
    that held and failed."""
    mode = pd.Series(None, index=f.index, dtype=object)
    for key, _, test in FAILURE_MODES:
        mode = mode.where(mode.notna() | ~test(f), key)
    g = f.assign(mode=mode).groupby("mode").held.agg(held="sum", predictions="count")
    g = g.reindex([k for k, _, _ in FAILURE_MODES]).reset_index()
    return g.assign(failed=g.predictions - g.held, label=[label for _, label, _ in FAILURE_MODES])


MIN_FAMILY = 8  # a family with fewer predictions is drawn with the other small ones
PER_ROW = 9     # squares across one cell


@pf.styled
def figure_failures() -> pd.DataFrame:
    """One square per positive efficacy prediction, placed by the kind of model that made it (rows) and the first
    mismatch between that model and the trial (columns); dark where it failed in patients, light where it held."""
    import matplotlib.patches
    import matplotlib.pyplot as plt
    journal = pf.journal
    f = predictions()
    mode = pd.Series(None, index=f.index, dtype=object)
    for key, _, test in FAILURE_MODES:
        mode = mode.where(mode.notna() | ~test(f), key)
    name = f.family.map(pf.family_names()).fillna(f.family)
    big = name.map(name.value_counts()).ge(MIN_FAMILY)
    f = f.assign(mode=mode, model=name.where(big, "Other kinds of model"))
    t = f.groupby(["model", "mode"]).held.agg(held="sum", predictions="count").reset_index()
    t["failed"] = t.predictions - t.held
    order = (f.groupby("model").held.mean().drop("Other kinds of model").sort_values().index.tolist()
             + ["Other kinds of model"])
    lines = {m: max(1, int(np.ceil(t[t.model.eq(m)].predictions.max() / PER_ROW))) for m in order}
    fig = plt.figure(figsize=(journal.DOUBLE, 121 * journal.MM))
    ax = fig.add_axes((0.20, 0.0, 0.79, 0.89))
    width, y, ticks = PER_ROW + 2.5, 0.0, []
    for m in order:
        ticks.append(y - lines[m] / 2)
        for j, (key, _, _) in enumerate(FAILURE_MODES):
            r = t[t.model.eq(m) & t["mode"].eq(key)]
            if r.empty:
                continue
            failed, n = int(r.failed.iloc[0]), int(r.predictions.iloc[0])
            for i in range(n):
                ax.add_patch(matplotlib.patches.Rectangle(
                    (j * width + i % PER_ROW + 0.08, y - i // PER_ROW - 0.92), 0.84, 0.84, linewidth=0,
                    facecolor=journal.EFFICACY[0] if i < failed else journal.EFFICACY[3]))
        y -= lines[m] + 0.9
        ax.axhline(y + 0.45, color=journal.LIGHT, linewidth=0.5, zorder=0)
    for j, (key, label, _) in enumerate(FAILURE_MODES):
        g = f[f["mode"].eq(key)]
        ax.text(j * width, 1.0, f"{label}\n{int(g.held.sum())} of {len(g)} held", va="bottom", ha="left",
                fontsize=journal.FLOOR, linespacing=1.15)
    ax.set_xlim(0, len(FAILURE_MODES) * width - 2.5)
    ax.set_ylim(y + 0.9, 0.5)
    ax.set_yticks(ticks, order)
    ax.set_xticks([])
    ax.set_aspect("equal", adjustable="box", anchor="NW")
    ax.spines[["left", "bottom"]].set_visible(False)
    ax.tick_params(axis="y", length=0)
    handles = [matplotlib.patches.Patch(color=c, label=label)
               for c, label in ((journal.EFFICACY[0], "Failed in patients"), (journal.EFFICACY[3], "Held in patients"))]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.20, 1.0), ncol=2, fontsize=journal.FLOOR,
               handletextpad=0.4)
    out = t[["model", "mode", "predictions", "failed", "held"]]
    journal.save(fig, os.path.join(pf.PAPER, "extended_model_failures"), out)
    return out


if __name__ == "__main__":
    {"design": design, "label": label, "sources": sources, "relabel": relabel, "analyse": analyse, "figure": figure,
     "failures": figure_failures}[sys.argv[1]]()
