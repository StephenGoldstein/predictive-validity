"""Which diseases the target-based drugging paradigm solves (#197): definitions registered in #198, the pathway of
every atlas mechanism, and randomised trials of two pathways against one (#196).

    python -m pipeline.single_target indications  # LLM: atlas diseases each FDA label treats -> preclin.label_indication
    python -m pipeline.single_target pathways     # LLM: pathways of atlas and labelled mechanisms -> preclin.mechanism_pathway
    python -m pipeline.single_target endpoints    # LLM + web: each labelled disease's shared endpoint; for a
                                                  #   not-comparable one a responder rate or mean changes only,
                                                  #   and for one still not comparable a main treatment goal, an
                                                  #   umbrella or no controlled evidence -> preclin.disease_endpoint
    python -m pipeline.single_target regimens     # LLM: alone or with a partner, for each success on a stopped target
                                                  #   -> preclin.trial_regimen, preclin.stop_target_history
    python -m pipeline.single_target combos [--diseases new]     # LLM + web: randomised trials of two pathways vs one
                                                                 #   -> preclin.combination_trial
    python -m pipeline.single_target responses [--diseases new]  # LLM + web: published responder shares, crossover,
                                                                 #   event hazard and rate ratios, standardised mean
                                                                 #   differences and the per-arm mean changes
                                                                 #   responder shares are estimated from, risk factor
                                                                 #   -> outcome
                                                                 #   -> preclin.mechanism_response

Each labelled disease (preclin.disease_endpoint) gets two labels. How solved: by one drug (one molecule, up to three
pathways), by stacking drugs, or unsolved; for a disease whose trials report only mean changes, on responder shares
estimated from them and the scale's minimal clinically important difference, else can't compare. Why one drug is not
enough, where it is not: different patients need different targets, each patient needs several, or the data can't
tell; not assessed for a disease with one approved pathway. A disease with no
FDA-labelled drug is unsolved; one whose approved drugs have no controlled trial is apart (no controlled evidence). Counting needs pathways rather than targets
(IL-17A and IL-17A/F antibodies act through one pathway; an IL-17A/TNF bispecific through two). All rules are fixed
here before any response or regimen data is pulled.
"""
from __future__ import annotations

import argparse
import math
import re
import statistics
import uuid
from collections import Counter
from dataclasses import dataclass

import pandas as pd
from psycopg2.extras import execute_values
from scipy import stats

from pipeline import llm
from pipeline.outcomes import squash
from pipeline.target_history import History, stored
from report import frame
from report.section3 import CLOSE

# The entities of each current FDA label, as (set_id, moiety_id): those whose substance code the label lists, and the
# principal ingredients of the label's application. A label lists the code of the salt or ester it contains
# (atorvastatin calcium), an entity the code of its active moiety, so the code alone misses such a drug.
LABEL_ENTITY = """(SELECT l.set_id, m.moiety_id FROM preclin.fda_label l JOIN preclin.moiety m ON m.unii = ANY(l.unii)
                   UNION
                   SELECT l.set_id, am.moiety_id FROM preclin.fda_label l
                   JOIN preclin.fda_application ap ON ap.appl_type || ap.appl_no = ANY(l.application_numbers)
                   JOIN preclin.fda_application_moiety am USING (appl_no))"""

# Disease areas whose target lies in a tumour or a pathogen (preclin.atlas_indication.area). Their labels are mapped
# against their own disease list (indications), their trials are read against the control arm (CONTROL), and in an
# infection a drug acting on the pathogen takes the pathogen molecule as its pathway (pathogen_pathways).
EVOLVING_AREAS = ("oncology", "infectious_disease")
# How the estimate and endpoint tasks read a disease of EVOLVING_AREAS, shown with the disease (#198, amended
# 2026-12-13): placebo-controlled trials are rare where withholding treatment is not ethical, and a tumour that
# progresses later is not a patient brought to the goal.
CONTROL_ARM = (
    "Control. Withholding active treatment is often not ethical in this disease. Wherever these instructions say "
    "placebo, read the control arm of the randomised trial: placebo, best supportive care or no treatment, cytotoxic "
    "chemotherapy alone, or the standard regimen that both arms received with the tested drug added to it. A share "
    "is the tested arm's share minus the control arm's; a hazard or rate ratio is against the control arm. Cytotoxic "
    "chemotherapy, radiotherapy, surgery and supportive care are background care, not drugs of a specific pathway. A "
    "trial of a drug against an active drug on another specific pathway, with no shared background, does not give "
    "the drug's effect against control. Where every pivotal trial compares active regimens because an effective "
    "treatment already existed, and the goal does not happen without treatment, the endpoint is that goal as a "
    "responder endpoint and a regimen's effect is the share of patients reaching it on the regimen, the control "
    "share taken as zero and derivation saying so: a single drug given alone is one_drug true, a regimen of several "
    "drugs on specific pathways one_drug false. Read the disease as named, in previously untreated patients where "
    "trials in them exist, not a marker-selected or later-line subgroup unless the disease as named is that subgroup."
)
CONTROL = {
    "oncology": CONTROL_ARM + (
        " This is a cancer. Its endpoint is the event death (overall survival) wherever pivotal trials report it "
        "against a control arm, in first-line treatment of advanced disease unless most approved pathways treat "
        "another setting. Progression-free survival, disease-free survival and tumour response are not the goal: "
        "never give them in place of death, and leave out a drug with no survival result against control. Only a "
        "cancer whose treatment is judged on a response that does not happen untreated and that survival follows "
        "(major molecular response in chronic myeloid leukaemia, complete remission in acute promyelocytic "
        "leukaemia) takes that response as a responder endpoint."),
    "infectious_disease": CONTROL_ARM + (
        " This is an infection. The goal is cure or sustained suppression of the pathogen (sustained virologic "
        "response, clinical or microbiological cure, viral load below detection), or for a preventive drug the "
        "infection or its recurrence as an event. A drug acting on the pathogen is a drug of a specific pathway: its "
        "pathway is the pathogen molecule it acts on, written as in the canonical list where one is given."),
}
# What counts as a combination when a later success on a target is read (#194). For the two-pathway evidence of #195
# and #196, a randomised add-on trial also counts: a drug on a new pathway added to a fixed background on another,
# against background alone, in the same patients.
COMBINATION = (
    "A combination is two active agents acting through different pathways given together as the tested regimen: a "
    "fixed-dose co-formulation, one molecule acting through two pathways (a bispecific antibody or a multi-receptor "
    "agonist), or a protocol-specified regimen pairing the drug with another investigational or newly paired agent. "
    "Background standard of care that every arm receives (methotrexate in rheumatoid arthritis, metformin in type 2 "
    "diabetes, stable conventional therapy) does not make a combination; a drug tested on top of it is tested alone."
)


# Endpoint types on which drugs are compared; a disease whose trials report only mean changes on a scale is labelled
# with type mean_change: its how-solved label reads responder shares estimated from the per-arm mean changes and the
# scale's minimal clinically important difference (estimated_share), and its standardised mean differences are
# description.
COMPARED_TYPES = ("responder", "event", "rate")
ENDPOINT_TYPES = (*COMPARED_TYPES, "mean_change")

# Tiers of a disease by the distinct pathways of its current FDA labels (#198, amended 2026-11-30, second line):
# three_or_more, fewer_than_three (1 or 2 pathways, or labelled drugs with no resolved pathway), no_approved_drug
# (unsolved by definition). Axis 1 is read in every tier; Axis 2 from AXIS2_MIN_PATHWAYS approved pathways.
TIERS = ("three_or_more", "fewer_than_three", "no_approved_drug")


def tier(approved_pathways: int | None) -> str:
    """A disease's tier from its approved pathways (None: no FDA-labelled drug)."""
    if approved_pathways is None:
        return "no_approved_drug"
    return "three_or_more" if approved_pathways >= MIN_APPROVED_PATHWAYS else "fewer_than_three"


@dataclass(frozen=True)
class Endpoint:
    disease: str
    kind: str      # one of ENDPOINT_TYPES
    endpoint: str  # the responder goal, the event, the counted episode, or the mean-change scale
    weeks: str     # the assessment window, or trial length for an event or rate endpoint
    original: bool  # one of the 18 diseases registered by hand in #198
    tier: str      # three_or_more or fewer_than_three
    pathways: int = 0  # distinct pathways of its current FDA labels (pathway_counts)

    @property
    def registered(self) -> bool:
        """One of the 17 diseases registered by hand and labelled on both axes, whose rows a scope-new run keeps."""
        return self.original and self.tier == "three_or_more"


def axis2(e: Endpoint) -> bool:
    """Whether why one drug is not enough is read for the disease: at least AXIS2_MIN_PATHWAYS approved pathways."""
    return e.pathways >= AXIS2_MIN_PATHWAYS


def questions(e: Endpoint) -> tuple[str, ...]:
    """Questions of the estimate tasks a labelled disease asks: a responder disease single-drug and regimen shares, and
    crossover shares where Axis 2 is read (axis2); an event or rate disease ratios of single drugs and of each
    pathway added to a background; a mean_change disease standardised mean differences, the MCID and per-arm mean
    changes its responder shares are estimated from (mcid), and where Axis 2 is read standardised mean differences in
    patients who failed an earlier pathway (smd_crossover)."""
    if e.kind == "responder":
        return ("response", "crossover") if axis2(e) else ("response",)
    if e.kind == "mean_change":
        return ("smd", "mcid", "smd_crossover") if axis2(e) else ("smd", "mcid")
    return {"event": ("events",), "rate": ("rates",)}[e.kind]


def labelled_diseases(cur) -> dict[str, Endpoint]:
    """The diseases that get labels (preclin.disease_endpoint, status labelled), originals first, each with its
    approved pathways."""
    counts = pathway_counts(labelled_pathways(cur))
    cur.execute("""SELECT mondo_id, disease, endpoint_type, endpoint, weeks, original_set, tier
                   FROM preclin.disease_endpoint WHERE status = 'labelled' ORDER BY original_set DESC, mondo_id""")
    return {m: Endpoint(d, k, e, w, o, t, counts.get(m, 0)) for m, d, k, e, w, o, t in cur.fetchall()}


# Both labels are read for a disease whose current FDA labels act through at least MIN_APPROVED_PATHWAYS distinct
# pathways, any approval year (#193). The 18 diseases registered by hand keep their registered endpoints and tiers
# (preclin.disease_endpoint.original_set): hidradenitis suppurativa, with two (TNF, IL-17), is fewer_than_three.
MIN_APPROVED_PATHWAYS = 3
# Axis 2 is read for a disease with at least this many approved pathways (#198, amended 2026-12-04): two give one
# (failed pathway -> next pathway) pair, whose retained effect is then the median.
AXIS2_MIN_PATHWAYS = 2

# Axis 1, how solved. Effects share one scale: for a responder endpoint the placebo-adjusted share of patients naive
# to advanced therapy reaching it, for an event endpoint the relative risk reduction (1 - HR), for a rate endpoint the
# relative rate reduction (1 - RR). One drug is one molecule
# (approved, or positive in Phase 3) acting through at most MAX_PATHWAYS_ONE_DRUG pathways: bispecifics, trispecifics
# and multi-receptor agonists count, co-formulations of separate drugs do not. A stack is the best regimen of several
# drugs: for a responder endpoint its placebo-adjusted share, for an event or rate endpoint stacked_rrr() of the
# add-on ratios. The report also shows the labels at SOLVED_SENSITIVITY.
SOLVED_AT = 0.50
SOLVED_SENSITIVITY = (0.40, 0.60)
MAX_PATHWAYS_ONE_DRUG = 3
HOW_SOLVED = ("solved_by_one_drug", "solved_by_stacking", "unsolved", "cant_compare")

# Axis 2, why one drug is not enough, asked of every disease one drug does not solve. Retained effect: pathway B's
# placebo-adjusted effect in patients who failed pathway A, over its effect in naive patients; its median over the
# disease's (A, B) pairs decides. Event and rate endpoints have no crossover estimates, so they come out cant_tell.
RETAINED_DIFFERENT = 0.75
RETAINED_SEVERAL = 0.50
WHY_NOT_ONE_DRUG = ("different_patients", "several_targets", "cant_tell", "not_assessed")

# Risk factor and the outcome disease it is treated to prevent: the drug that solves the risk factor is read across to
# the outcome's events, with trial length beside each estimate, since short trials in established disease understate
# what lifelong lowering does.
PAIRS = (
    ("MONDO:0021187", "MONDO:0005010"),  # hyperlipidemia -> coronary artery disease
    ("MONDO:0001134", "MONDO:0005010"),  # essential hypertension -> coronary artery disease
    ("MONDO:0011122", "MONDO:0005010"),  # obesity -> coronary artery disease
    ("MONDO:0005148", "MONDO:0005300"),  # type 2 diabetes -> chronic kidney disease
    ("MONDO:0005148", "MONDO:0005252"),  # type 2 diabetes -> heart failure
)


def stacked_rrr(add_on_ratios: list[float]) -> float:
    """Risk (or rate) reduction of a stack of pathways, each hazard (or rate) ratio measured against the background of
    those before it."""
    return 1 - math.prod(add_on_ratios)


def how_solved(kind: str, one_drug: list[float], stack: float | None, solved_at: float = SOLVED_AT) -> str:
    """Axis 1. kind: the disease's endpoint type; one_drug: the effect of each qualifying single drug; stack: the
    effect of the best multi-drug regimen. A mean_change disease reads its estimated responder shares, and is
    cant_compare when it has none."""
    if kind == "mean_change" and not one_drug and stack is None:
        return "cant_compare"
    if any(e >= solved_at for e in one_drug):
        return "solved_by_one_drug"
    if stack is not None and stack >= solved_at:
        return "solved_by_stacking"
    return "unsolved"


def why_not_one_drug(kind: str, approved_pathways: int, retained: list[float], combination_beats_single: bool) -> str:
    """Axis 2. kind: the disease's endpoint type; a disease with fewer than AXIS2_MIN_PATHWAYS approved pathways is not
    assessed; only a responder disease (shares) and a mean_change disease (standardised mean differences) have
    crossover estimates, so an event or rate disease cannot tell. retained: retained effect of each (failed pathway,
    next pathway) pair with an estimate.
    combination_beats_single: a randomised trial in the disease of two pathways against one (a combination, an add-on
    to a fixed background, or a multi-pathway drug head to head) met its efficacy primary endpoint, and the two-pathway
    arm was not stopped or abandoned for safety.

    Several targets needs both: a winning combination alone also arises when different patients respond to different
    drugs, and lost effect alone also arises because patients who failed a drug are harder to treat."""
    if approved_pathways < AXIS2_MIN_PATHWAYS:
        return "not_assessed"
    if kind not in ("responder", "mean_change") or not retained:
        return "cant_tell"
    kept = statistics.median(retained)
    if kept >= RETAINED_DIFFERENT:
        return "different_patients"
    if kept < RETAINED_SEVERAL and combination_beats_single:
        return "several_targets"
    return "cant_tell"


PATHWAY_SYSTEM = """You name the signalling pathways a drug mechanism acts through, so that mechanisms acting through the same pathway can be counted together.

A pathway is:
- a ligand or hormone with its receptors: IL-17 (IL-17A, IL-17F, IL-17RA, IL-17RC), TNF, GLP-1, CGRP, VEGF, PD-1/PD-L1;
- an intracellular cascade, when the target is a kinase or other component inside it: JAK-STAT (every JAK and TYK2 inhibitor), MAPK, PI3K-AKT-mTOR;
- for a drug that depletes or kills cells carrying a surface marker, the cell population it removes: B cells (CD20, CD19), plasma cells; for a tumour antigen, name the antigen;
- otherwise the target's own family or physiological system (SGLT, PCSK9-LDL receptor, acetylcholinesterase).

Rules:
- Upstream and downstream cytokines are separate pathways: IL-23 and IL-17 are two pathways.
- A drug whose targets lie in two pathways spans both: anti-IL12B (p40) acts through IL-12 and IL-23; a GIPR/GLP1R agonist through GIP and GLP-1; a GCGR/GLP1R agonist through glucagon and GLP-1; an IL-17A/TNF bispecific through IL-17 and TNF.
- Several targets inside one pathway stay one pathway: IL-17A/IL-17F antibodies act through IL-17; JAK1/JAK2 inhibitors through JAK-STAT.
- Ignore the direction of action: agonists and antagonists of a receptor act through the same pathway.
- Use short, conventional names written the same way each time: "IL-17", "IL-23", "TNF", "JAK-STAT", "GLP-1", "B cells".

kind:
- specific: one to three named pathways;
- broad: more than three, or a process rather than a pathway (multikinase inhibitors without a main target, cytotoxic chemotherapy, cell therapy without a defined antigen, general immunosuppression); pathways empty;
- no_target: no human target is given or the target is a pathogen; pathways empty.

You are given the mechanism (target genes and action), its display label, and some of its drugs with the diseases they were tested in."""

PATHWAY_SCHEMA = {
    "type": "object",
    "properties": {
        "kind": {"type": "string", "enum": ["specific", "broad", "no_target"]},
        "pathways": {"type": "array", "items": {"type": "string"}},
        "reason": {"type": "string"},
    },
    "required": ["kind", "pathways", "reason"],
    "additionalProperties": False,
}


def validate_pathway(_payload: dict, out: dict) -> None:
    if (out["kind"] == "specific") != (1 <= len(out["pathways"]) <= 3):
        raise ValueError(f"kind {out['kind']} with {len(out['pathways'])} pathways")


def render_pathway(p: dict) -> str:
    return (f"Mechanism: {p['label']}\nTarget genes: {p['target_label']}\nAction: {p['action']}\n"
            f"Drugs (diseases tested): {'; '.join(p['drugs']) or 'none listed'}")


PATHWAY_TASK = llm.Task(name="mechanism_pathway", prompt_version="v1", schema_version="v1", system=PATHWAY_SYSTEM,
                        schema=PATHWAY_SCHEMA, render=render_pathway, subject_type="atlas_mechanism",
                        validate=validate_pathway, model="claude-opus-5-5", effort="low", max_tokens=2000)

MERGE_SYSTEM = """You are given pathway names that were assigned to drug mechanisms one mechanism at a time, with how many mechanisms carry each. The same pathway was sometimes written in different ways or at different levels of detail.

A pathway is a ligand or hormone with its receptors, an intracellular cascade, a cell population a depleting drug removes, or otherwise a target family. Map every name to the canonical pathway names it stands for:
- Spelling variants of one pathway share one canonical name, the shortest conventional form ("IL-17", "JAK-STAT", "GLP-1", "B cells").
- A receptor subtype or transporter of a transmitter or ligand belongs to that transmitter's pathway: "Serotonin 5-HT2A", "serotonin 5-HT1B/1D" and "Serotonin transporter" are "Serotonin"; "Dopamine D2" and "Dopamine transporter" are "Dopamine"; "PPAR-gamma" is "PPAR".
- An integrin keeps its own heterodimer, written one way ("α4β7 integrin"); a name covering two heterodimers maps to both.
- A name joining two pathways that are separate maps to both: "IL-4/IL-13" is "IL-4" and "IL-13"; "EGFR/HER2" is "EGFR" and "HER2". A name for one complex or one ligand-receptor pair stays one: "PD-1/PD-L1", "CDK4/6", "BAFF/APRIL", "Na+/K+-ATPase".
- Never merge different pathways, even closely related ones: IL-23 and IL-17, GLP-1 and GIP, IL-4 and IL-13, PD-1/PD-L1 and CTLA-4 stay apart.

Return every input name exactly once, with one or more canonical names."""

MERGE_SCHEMA = {
    "type": "object",
    "properties": {"names": {"type": "array", "items": {
        "type": "object",
        "properties": {"name": {"type": "string"},
                       "canonical": {"type": "array", "items": {"type": "string"}}},
        "required": ["name", "canonical"], "additionalProperties": False}}},
    "required": ["names"],
    "additionalProperties": False,
}


def validate_merge(payload: dict, out: dict) -> None:
    given = {n for n, _ in payload["names"]}
    got = [m["name"] for m in out["names"]]
    if set(got) != given or len(got) != len(given):
        raise ValueError(f"mapped {len(set(got) & given)} of {len(given)} names")
    if any(not m["canonical"] or not all(c.strip() for c in m["canonical"]) for m in out["names"]):
        raise ValueError("a name mapped to no canonical name")


def render_merge(p: dict) -> str:
    return "Pathway names (mechanisms carrying each):\n" + "\n".join(f"{n} ({c})" for n, c in p["names"])


MERGE_TASK = llm.Task(name="pathway_names", prompt_version="v2", schema_version="v2", system=MERGE_SYSTEM,
                      schema=MERGE_SCHEMA, render=render_merge, subject_type="pathway_name_set",
                      validate=validate_merge, model="claude-opus-5-5", effort="medium", max_tokens=64000)
PATHWAY_METHOD = "mechanism_pathway@v1+pathway_names@v2"


def mechanism_keys(cur) -> dict[int, tuple[str, str, str]]:
    """Entity -> (mechanism_key, target_label, action) for every entity with a current FDA label: its reviewed target
    and action where the atlas reviewed it, else its primary targets and their actions."""
    cur.execute(f"SELECT DISTINCT moiety_id FROM {LABEL_ENTITY} le")
    labelled = [r[0] for r in cur.fetchall()]
    cur.execute("SELECT moiety_id, target_label, coalesce(action, '') FROM preclin.atlas_moiety_review "
                "WHERE moiety_id = ANY(%s)", (labelled,))
    out = {mid: (f"{target}|{action}", target, action) for mid, target, action in cur.fetchall()}
    cur.execute("""SELECT mt.moiety_id, string_agg(DISTINCT t.symbol, ';' ORDER BY t.symbol),
                          string_agg(DISTINCT mt.action, ';' ORDER BY mt.action)
                   FROM preclin.moiety_target mt JOIN public.targets t ON t.id = mt.target_id
                   WHERE mt.is_primary AND mt.moiety_id = ANY(%s) AND t.symbol IS NOT NULL GROUP BY 1""",
                ([m for m in labelled if m not in out],))
    out.update({mid: (f"{target}|{action}", target, action) for mid, target, action in cur.fetchall()})
    return out


def pathways(_args) -> None:
    """Name the pathways of every atlas mechanism and every labelled entity's mechanism, merge spelling variants into
    canonical names, store the table."""
    with llm.connect() as conn, conn.cursor() as cur:
        cur.execute("SELECT mechanism_key, target_label, action, label FROM preclin.atlas_mechanism")
        mechanisms = {key: (target, action, label) for key, target, action, label in cur.fetchall()}
        cur.execute("""SELECT a.mechanism_key, m.name, string_agg(DISTINCT i.label, ', ')
                       FROM preclin.atlas_member a JOIN preclin.moiety m ON m.moiety_id = a.entity_id
                       JOIN preclin.atlas_indication i ON i.mondo_id = a.mondo_id
                       WHERE a.mechanism_key IS NOT NULL GROUP BY 1, 2 ORDER BY 1, 2""")
        drugs: dict[str, list[str]] = {}
        for key, name, diseases in cur.fetchall():
            drugs.setdefault(key, []).append(f"{name} ({diseases})")
        labelled = mechanism_keys(cur)
        cur.execute("SELECT moiety_id, name FROM preclin.moiety WHERE moiety_id = ANY(%s)", (list(labelled),))
        names = dict(cur.fetchall())
    for mid, (key, target, action) in sorted(labelled.items()):
        mechanisms.setdefault(key, (target, action, f"{target} {action}"))
        if key not in drugs or len(drugs[key]) < 5:
            drugs.setdefault(key, []).append(f"{names[mid]} (FDA-approved)")
    items = {key: {"label": label, "target_label": target, "action": action, "drugs": drugs.get(key, [])[:5]}
             for key, (target, action, label) in mechanisms.items()}
    named = {key: (decision_id, out) for key, decision_id, out in llm.decisions(llm.run(PATHWAY_TASK, items))}

    counts = Counter(p for _, out in named.values() for p in out["pathways"])
    merge_run = llm.run(MERGE_TASK, {"atlas": {"names": sorted(counts.items())}})
    [(_, merge_id, merged)] = llm.decisions(merge_run)
    canonical = {m["name"]: m["canonical"] for m in merged["names"]}

    rows = [(key, out["kind"], sorted({c for p in out["pathways"] for c in canonical[p]}), decision_id,
             merge_id if out["kind"] == "specific" else None)
            for key, (decision_id, out) in named.items()]
    with llm.connect() as conn, conn.cursor() as cur:
        llm.record_method(cur, PATHWAY_METHOD, "Pathways of atlas and labelled mechanisms",
                          PATHWAY_SYSTEM + "\n\n" + MERGE_SYSTEM,
                          ["preclin.atlas_mechanism", "preclin.atlas_member", "preclin.atlas_moiety_review",
                           "preclin.moiety_target", "preclin.fda_label", "preclin.moiety"],
                          {"tasks": [PATHWAY_TASK.name, MERGE_TASK.name],
                           "prompt_versions": [PATHWAY_TASK.prompt_version, MERGE_TASK.prompt_version],
                           "model": PATHWAY_TASK.model, "merge_run": str(merge_run)})
        cur.execute("DELETE FROM preclin.mechanism_pathway")
        execute_values(cur, """INSERT INTO preclin.mechanism_pathway (mechanism_key, kind, pathways, llm_decision_id,
                                 merge_decision_id) VALUES %s""", rows, page_size=2000)
        conn.commit()
    print(f"mechanisms={len(rows)} kinds={dict(Counter(r[1] for r in rows))} "
          f"names={len(counts)} canonical={len({c for cs in canonical.values() for c in cs})}")


INDICATION_SYSTEM = """You read the Indications and Usage section of a US FDA drug label and say which diseases on a fixed list the label treats or prevents.

A disease counts when the label is indicated to treat it, to control its defining measure (blood pressure for hypertension, LDL cholesterol for hyperlipidemia, HbA1c for type 2 diabetes, weight for obesity), or, for a disease defined by events, to reduce those events: a drug indicated to reduce the risk of myocardial infarction, stroke or cardiovascular death in patients with coronary heart disease counts for coronary artery disease; one reducing stroke and systemic embolism in nonvalvular atrial fibrillation counts for atrial fibrillation; one reducing cardiovascular death or hospitalisation in heart failure counts for heart failure.

A disease does not count when the label mentions it only as a population restriction, a contraindication, a comorbidity of the treated patients, or a different disease that shares a word (ocular hypertension is not essential hypertension; pulmonary arterial hypertension is its own entry; acute migraine treatment counts for migraine). Treating only a symptom or complication shared by many diseases (pain, fever, nausea, oedema, infection) does not count for the diseases it occurs in.

The list holds diseases at different levels of generality. Give every listed entry the indication covers: the entry that names the indicated disease, and any entry naming the same patients under another name or as a broader or narrower term that holds most of them (a label for hypertension counts for hypertensive disorder and essential hypertension; one for heart failure with reduced ejection fraction counts for heart failure and systolic heart failure). Do not add a narrower entry whose patients the label does not name (hypertension does not give resistant hypertension), nor a broad grouping (cardiovascular disorder, skin disorder) unless the label treats it as such. Return an empty list when none applies.

Diseases:
"""


def indication_task(diseases: dict[str, str]) -> llm.Task:
    """The label task over a disease list (MONDO id -> name), which goes in the system prompt and the schema's enum."""
    system = INDICATION_SYSTEM + "\n".join(f"{mid}: {name}" for mid, name in diseases.items())
    schema = {"type": "object",
              "properties": {"diseases": {"type": "array", "items": {"type": "string", "enum": list(diseases)}},
                             "reason": {"type": "string"}},
              "required": ["diseases", "reason"], "additionalProperties": False}
    return llm.Task(name="label_indication", prompt_version="v3", schema_version="v3", system=system, schema=schema,
                    render=lambda p: f"Indications and Usage:\n{p['text']}", subject_type="label_indications_text",
                    model="claude-opus-5-5", effort="low", max_tokens=2000)


INDICATION_METHOD = "label_indication@v3"


# Older indications (#198, amended 2026-12-04): every MONDO disease with an FDA-approved program
# (preclin.dev_program_approval) that is not an atlas disease, not a program disease the atlas
# groups under one (preclin.atlas_member), not a grouping term (preclin.disease_term_scope), and not within Lin CLOSE
# of an atlas disease either way. Most were drugged
# before the atlas window (a Phase 2 entry in 2008-2019) and have had no new programme since.
OLDER_SQL = """SELECT p.mondo_id, o.label, a.bio_area AS area, count(DISTINCT p.program_id) AS n_programs
               FROM preclin.dev_program p
               JOIN preclin.ontology_term o ON o.ontology = 'MONDO' AND o.term_id = p.mondo_id
               JOIN preclin.mondo_bio_area a ON a.mondo_id = p.mondo_id
               WHERE p.mondo_id NOT IN (SELECT mondo_id FROM preclin.atlas_indication)
                 AND p.mondo_id NOT IN (SELECT program_mondo_id FROM preclin.atlas_member)
                 AND p.mondo_id NOT IN (SELECT mondo_id FROM preclin.disease_term_scope WHERE scope = 'grouping')
               GROUP BY 1, 2, 3
               HAVING bool_or(EXISTS (SELECT 1 FROM preclin.dev_program_approval d
                                      WHERE d.program_id = p.program_id AND d.approved = 'yes'))"""
ATLAS_SQL = "SELECT mondo_id, label, area, n_programs FROM preclin.atlas_indication"


def universe_diseases(cur) -> pd.DataFrame:
    """The single-drug disease set: every disease of preclin.atlas_indication (merge rules applied; source atlas),
    and every older indication (OLDER_SQL) not within Lin CLOSE of an atlas disease
    (source older); columns mondo_id, label, area, n_programs, source."""
    from report.section3 import neighbourhood
    cur.execute(ATLAS_SQL)
    atlas = pd.DataFrame(cur.fetchall(), columns=["mondo_id", "label", "area", "n_programs"]).assign(source="atlas")
    cur.execute(OLDER_SQL)
    older = pd.DataFrame(cur.fetchall(), columns=["mondo_id", "label", "area", "n_programs"]).assign(source="older")
    nb = neighbourhood()
    near = {m: nb.terms(m, CLOSE) for m in atlas.mondo_id}
    close = set().union(*near.values()) if near else set()
    older = older[[m not in close and not (nb.terms(m, CLOSE) & set(atlas.mondo_id)) for m in older.mondo_id]]
    return pd.concat([atlas, older], ignore_index=True).sort_values("mondo_id").reset_index(drop=True)


def atlas_diseases(cur) -> dict[str, tuple[str, int]]:
    """The diseases labels are mapped to (universe_diseases), MONDO id -> (name, programs)."""
    u = universe_diseases(cur)
    return {m: (label, int(n)) for m, label, n in zip(u.mondo_id, u.label, u.n_programs)}


def controls(cur) -> dict[str, str]:
    """Disease -> the CONTROL text of its area for every disease of EVOLVING_AREAS, to go in its items."""
    u = universe_diseases(cur)
    return {m: CONTROL[a] for m, a in zip(u.mondo_id, u.area) if a in CONTROL}


def indications(_args) -> None:
    """Which diseases of the set each current FDA label treats, decided once per distinct indications text and per
    list: the diseases of EVOLVING_AREAS are one list and every other disease another, so that neither prompt holds
    the whole set."""
    with llm.connect() as conn, conn.cursor() as cur:
        cur.execute("SELECT set_id, indications_text FROM preclin.fda_label WHERE indications_text IS NOT NULL")
        labels = cur.fetchall()
        u = universe_diseases(cur)
    by_text: dict[str, list[str]] = {}
    for set_id, text in labels:
        by_text.setdefault(llm.sha256_text(text), []).append(set_id)
    texts = {llm.sha256_text(text): text for _, text in labels}
    evolving = u.area.isin(EVOLVING_AREAS)
    decided, runs = [], []
    for part, extra in ((u[~evolving], {}), (u[evolving], {"list": "cancers and infections"})):
        task = indication_task(dict(zip(part.mondo_id, part.label)))
        run_id = llm.run(task, {h: {"text": t, **extra} for h, t in texts.items()})
        of_part = llm.decisions(run_id)
        if missing := set(texts) - {h for h, _, _ in of_part}:  # the table is replaced whole
            raise SystemExit(f"run {run_id}: {len(missing)} texts without a valid decision; run again (decided ones "
                             "are reused)")
        decided += of_part
        runs.append(str(run_id))
    rows = [(set_id, mid, decision_id) for h, decision_id, out in decided
            for mid in sorted(set(out["diseases"])) for set_id in by_text[h]]
    with llm.connect() as conn, conn.cursor() as cur:
        llm.record_method(cur, INDICATION_METHOD, "Atlas diseases an FDA label treats", task.system,
                          ["preclin.fda_label", "preclin.atlas_indication"],
                          {"task": task.name, "prompt_version": task.prompt_version, "model": task.model,
                           "runs": runs})
        cur.execute("DELETE FROM preclin.label_indication")
        execute_values(cur, "INSERT INTO preclin.label_indication (set_id, mondo_id, llm_decision_id) VALUES %s",
                       rows, page_size=5000)
        conn.commit()
    print(f"labels={len(labels)} texts={len(texts)} rows={len(rows)} diseases={len({r[1] for r in rows})}")


def pathogen_pathways(cur) -> dict[int, list[str]]:
    """Entity -> the pathogen molecules it acts on (preclin.pathogen_target, primary), for every entity acting on at
    most MAX_PATHWAYS_ONE_DRUG of them: the pathways of a drug whose target lies in the pathogen."""
    cur.execute("""SELECT moiety_id, array_agg(DISTINCT molecule ORDER BY molecule) FROM preclin.pathogen_target
                   WHERE is_primary GROUP BY 1 HAVING count(DISTINCT molecule) <= %s""", (MAX_PATHWAYS_ONE_DRUG,))
    return dict(cur.fetchall())


def entity_pathways(cur) -> dict[int, tuple[str, list[str]]]:
    """Entity -> (kind, pathways) of its mechanism (preclin.mechanism_pathway), for every entity with a current FDA
    label and a mechanism."""
    cur.execute("SELECT mechanism_key, kind, pathways FROM preclin.mechanism_pathway")
    of_mechanism = {k: (kind, ps) for k, kind, ps in cur.fetchall()}
    return {mid: of_mechanism[key] for mid, (key, _, _) in mechanism_keys(cur).items() if key in of_mechanism}


def disease_pathways(cur) -> dict[tuple[str, int], tuple[str, list[str]]]:
    """(disease, entity) -> (kind, pathways) for every entity with a current FDA label indicated for the disease: the
    pathways of its mechanism (entity_pathways), or, in an infection where that names none, the pathogen molecules it
    acts on (pathogen_pathways); unresolved with no pathways when neither names any. An antibiotic labelled for a
    disease that is not an infection keeps no pathway there."""
    cur.execute(f"SELECT DISTINCT li.mondo_id, le.moiety_id FROM preclin.label_indication li JOIN {LABEL_ENTITY} le "
                "USING (set_id)")
    labelled = cur.fetchall()
    human, pathogen = entity_pathways(cur), pathogen_pathways(cur)
    u = universe_diseases(cur)
    infections = set(u.mondo_id[u.area.eq("infectious_disease")])
    out = {}
    for mondo_id, moiety_id in labelled:
        kind, ps = human.get(moiety_id, ("unresolved", []))
        if not ps and mondo_id in infections and moiety_id in pathogen:
            kind, ps = "specific", pathogen[moiety_id]
        out[mondo_id, moiety_id] = (kind, ps)
    return out


def canonical_names(cur) -> list[str]:
    """The canonical pathway names estimates are written in: those of preclin.mechanism_pathway, then the pathogen
    molecules of pathogen_pathways not already among them under another case."""
    cur.execute("SELECT DISTINCT p FROM preclin.mechanism_pathway, unnest(pathways) p ORDER BY 1")
    names = [r[0] for r in cur.fetchall()]
    known = {n.lower() for n in names}
    molecules = sorted({m for ms in pathogen_pathways(cur).values() for m in ms})
    return names + [m for m in molecules if m.lower() not in known]


def approved_pathways(pathways: dict[tuple[str, int], tuple[str, list[str]]]) -> pd.DataFrame:
    """One row per disease and labelled entity (pathways: (mondo_id, moiety_id) -> (kind, pathways)): its pathways,
    empty when its target is unresolved or not specific."""
    rows = [{"mondo_id": mondo_id, "moiety_id": moiety_id, "kind": kind, "pathways": ps}
            for (mondo_id, moiety_id), (kind, ps) in pathways.items()]
    return pd.DataFrame(rows, columns=["mondo_id", "moiety_id", "kind", "pathways"])


def labelled_pathways(cur) -> pd.DataFrame:
    """approved_pathways() of every disease and entity with a current FDA label indicated for it."""
    return approved_pathways(disease_pathways(cur))


def pathway_counts(approved: pd.DataFrame) -> dict[str, int]:
    """Disease -> distinct pathways of its labelled entities."""
    return {m: len({p for ps in g.pathways for p in ps}) for m, g in approved.groupby("mondo_id")}


ENDPOINT_SYSTEM = """You name the efficacy endpoint on which a disease's approved drugs can be compared, for a study of which diseases one drug can solve.

You are given a disease and the drugs with a current FDA label for it, with their pathways. Find the endpoint that the pivotal placebo-controlled trials of those drugs share and commonly report, so that every drug's effect can be read on one scale, and say which type it is:
- responder: the share of patients reaching a goal, a good outcome: a response threshold (PASI 90, ACR50, a 50% reduction in monthly migraine days), remission, or a target value (HbA1c below 7%), read as the placebo-adjusted share. weeks is the window in which the trials assess it, e.g. "12-16".
- event: a harmful clinical event the drugs prevent (death, hospitalisation, stroke, fracture, rejection, a flare, a kidney composite), read as a hazard ratio against placebo, also when the trials report the share of patients who had it. weeks is "trial length".
- rate: the annualised rate of recurring episodes (attacks, relapses, exacerbations, flares), read as a rate ratio against placebo. weeks is "trial length".
- not_comparable: there is no such shared endpoint: the trials report only mean changes on a scale with no commonly reported responder threshold; the drug classes are measured on different endpoints with none in common; the drugs treat different settings of the disease (acute episodes for some, prevention for others) with no endpoint most pathways share; or the labelled drugs treat symptoms or complications rather than the disease. endpoint and weeks are null.

Prefer the endpoint network meta-analyses of the disease compare drugs on; when several fit, the one most of the approved pathways report in their pivotal trials. Name it exactly as the trials do, with its threshold, as in "PASI 90", "clinical remission (modified Mayo score)", "weight loss of 15% or more", "cardiovascular death or heart failure hospitalisation", "annualised relapse rate". Where the disease also has topical treatments, consider systemic drugs only.

same_patients_as: the MONDO id of another listed disease that names the same patients, so that labelling both would count one disease twice: the same disease under another name, or a broader or narrower term whose approved drugs and endpoint are largely the same (hypertensive disorder and essential hypertension; systolic heart failure and heart failure; relapsing-remitting and all multiple sclerosis). A disease with its own patients, drugs or endpoint stays its own (psoriatic arthritis beside psoriasis; lupus nephritis beside systemic lupus erythematosus): null.

reason: one or two sentences: where the endpoint comes from (the network meta-analysis or the pivotal trials that share it), or why the disease is not comparable.
sources: URLs from your own web_search results or web_fetch calls that show the endpoint in use, copied character for character as the tool returned them. Judge from pages you retrieved, not from memory."""

ENDPOINT_SCHEMA = {
    "type": "object",
    "properties": {
        "endpoint_type": {"type": "string", "enum": [*COMPARED_TYPES, "not_comparable"]},
        "endpoint": {"type": ["string", "null"]},
        "weeks": {"type": ["string", "null"]},
        "same_patients_as": {"type": ["string", "null"]},
        "reason": {"type": "string"},
        "sources": {"type": "array", "items": {"type": "string"}},
    },
    "required": ["endpoint_type", "endpoint", "weeks", "same_patients_as", "reason", "sources"],
    "additionalProperties": False,
}


def validate_endpoint(p: dict, out: dict) -> None:
    retrieved = out.get("retrieved_urls", [])
    if not out["sources"] or any(retrieved_source(s, retrieved) is None for s in out["sources"]):
        raise ValueError("no sources, or cites sources it did not retrieve")
    comparable = out["endpoint_type"] != "not_comparable"
    if comparable != bool(out["endpoint"] and out["endpoint"].strip() and out["weeks"] and out["weeks"].strip()):
        raise ValueError(f"{out['endpoint_type']} with endpoint {out['endpoint']!r}, weeks {out['weeks']!r}")
    others = {line.split(": ", 1)[0] for line in p["others"]}
    if out["same_patients_as"] is not None and out["same_patients_as"] not in others:
        raise ValueError(f"same_patients_as {out['same_patients_as']!r} is not another listed disease")


def render_endpoint(p: dict) -> str:
    labelled = "\n".join(f"- {d}" for d in p["labelled"])
    others = "\n".join(p["others"])
    return (f"Disease: {p['disease']} ({p['mondo_id']})\n\nDrugs with a current FDA label for it (their pathways):\n"
            f"{labelled}\n\nOther diseases considered (for same_patients_as):\n{others}"
            + (f"\n\n{p['control']}" if "control" in p else ""))


ENDPOINT_TOOLS = [{"type": "web_search_20260209", "name": "web_search", "max_uses": 10},
                  {"type": "web_fetch_20260209", "name": "web_fetch", "max_uses": 5}]
ENDPOINT_TASK = llm.Task(name="disease_endpoint", prompt_version="v2", schema_version="v1", system=ENDPOINT_SYSTEM,
                         schema=ENDPOINT_SCHEMA, render=render_endpoint, subject_type="mondo_disease",
                         validate=validate_endpoint, model="claude-opus-5-5", effort="medium", max_tokens=16000,
                         tools=ENDPOINT_TOOLS)


def same_patient_groups(edges: dict[str, str | None], original: set[str], rank: dict[str, tuple]) -> dict[str, str]:
    """Disease -> the disease labelled in its place, for every disease another names the same patients as or that
    names another (edges: disease -> same_patients_as). Each connected group keeps its original disease where it has
    one, else its disease ranked highest (rank: larger first)."""
    parent = {m: m for e in edges.items() for m in e if m is not None}

    def root(m: str) -> str:
        while parent[m] != m:
            parent[m] = parent[parent[m]]
            m = parent[m]
        return m

    for a, b in edges.items():
        if b is not None:
            parent[root(a)] = root(b)
    groups: dict[str, list[str]] = {}
    for m in parent:
        groups.setdefault(root(m), []).append(m)
    kept = {}
    for members in groups.values():
        keep = max(members, key=lambda m: (m in original, rank.get(m, ()), m))
        kept |= {m: keep for m in members if m != keep}
    return kept


CONVERSION_SYSTEM = """You decide, for a study of which diseases one drug can solve, whether a disease's approved drugs can be compared on a responder rate after all.

An earlier reading found no shared responder, event or rate endpoint across the disease's approved drugs and gave its reason; you are given that reason, the disease and the drugs with a current FDA label for it, with their pathways. Search the pivotal placebo-controlled trials and network meta-analyses of those drugs and decide:
- responder: the trials or network meta-analyses commonly report the share of patients reaching a response or remission threshold on the disease's main efficacy scale, as a primary or secondary endpoint, for most of the approved pathways (HAM-D or MADRS response or remission in depression; a 30% or 50% or greater reduction in PANSS in schizophrenia; ACR Pedi 30 or 70 in juvenile arthritis; a 50% or greater reduction in seizure frequency, or seizure freedom, in epilepsy; reaching a target intraocular pressure in glaucoma; a 50% or greater reduction in incontinence episodes in overactive bladder). endpoint names it exactly as the trials do, with its threshold; weeks is the window in which the trials assess it, e.g. "6-8".
- mean_change: the trials and network meta-analyses report only mean changes on a shared scale, with no responder threshold reported for most pathways. endpoint names the scale whose mean change they compare ("change in PANSS total score", "change in ADAS-Cog"); weeks is the usual assessment window.
- not_comparable: neither: the drugs treat different settings or different diseases under an umbrella term, have no placebo-controlled trials, or share no scale. endpoint and weeks are null.

Prefer the endpoint network meta-analyses of the disease compare drugs on. Consider systemic drugs where the disease also has topical treatments, unless only topical drugs are labelled.

reason: one or two sentences: which trials or network meta-analysis report the responder rate or the mean changes, or why the drugs cannot be compared.
sources: URLs from your own web_search results or web_fetch calls that show it, copied character for character as the tool returned them; may be empty only for not_comparable. Judge a responder or mean_change answer from pages you retrieved, not from memory."""

CONVERSION_SCHEMA = {
    "type": "object",
    "properties": {
        "endpoint_type": {"type": "string", "enum": ["responder", "mean_change", "not_comparable"]},
        "endpoint": {"type": ["string", "null"]},
        "weeks": {"type": ["string", "null"]},
        "reason": {"type": "string"},
        "sources": {"type": "array", "items": {"type": "string"}},
    },
    "required": ["endpoint_type", "endpoint", "weeks", "reason", "sources"],
    "additionalProperties": False,
}


def validate_conversion(_p: dict, out: dict) -> None:
    """A conversion naming an endpoint cites retrieved sources; one keeping the disease not comparable keeps the
    endpoint decision's reason and sources, so it may cite none."""
    retrieved = out.get("retrieved_urls", [])
    if any(retrieved_source(s, retrieved) is None for s in out["sources"]):
        raise ValueError("cites sources it did not retrieve")
    if not out["sources"] and out["endpoint_type"] != "not_comparable":
        raise ValueError(f"{out['endpoint_type']} without sources")
    named = bool(out["endpoint"] and out["endpoint"].strip() and out["weeks"] and out["weeks"].strip())
    if (out["endpoint_type"] != "not_comparable") != named:
        raise ValueError(f"{out['endpoint_type']} with endpoint {out['endpoint']!r}, weeks {out['weeks']!r}")


def render_conversion(p: dict) -> str:
    labelled = "\n".join(f"- {d}" for d in p["labelled"])
    return (f"Disease: {p['disease']} ({p['mondo_id']})\n\nDrugs with a current FDA label for it (their pathways):\n"
            f"{labelled}\n\nWhy the earlier reading found no shared endpoint:\n{p['not_comparable_reason']}"
            + (f"\n\n{p['control']}" if "control" in p else ""))


CONVERSION_TASK = llm.Task(name="responder_endpoint", prompt_version="v1", schema_version="v1",
                           system=CONVERSION_SYSTEM, schema=CONVERSION_SCHEMA, render=render_conversion,
                           subject_type="mondo_disease", validate=validate_conversion, model="claude-opus-5-5",
                           effort="medium", max_tokens=16000, tools=ENDPOINT_TOOLS)

RESOLUTIONS = ("main_goal", "mean_change", "umbrella", "no_controlled_evidence", "not_comparable")

RESOLUTION_SYSTEM = """You resolve, for a study of which diseases one drug can solve, a disease whose approved drugs could not be compared.

Two earlier readings found no shared responder, event or rate endpoint across the disease's approved drugs, and no responder rate or mean-change scale they share; you are given their reasons, the disease and the drugs with a current FDA label for it, with their pathways. Search (pivotal trials, trial registries, PubMed, treatment guidelines, regulatory reviews) and give the one resolution that fits:
- main_goal: the disease has a main treatment goal that randomised placebo- or standard-of-care-controlled trials of most of its approved pathways report, or let one read, as a responder, event or rate endpoint, even if the trials named different primary endpoints or some drugs treat another setting. Name that goal as the endpoint: the share reaching it (gout: serum urate below 6 mg/dL; neovascular age-related macular degeneration: losing fewer than 15 ETDRS letters; graft-versus-host disease: overall response; pemphigus: complete remission off corticosteroids), an event prevented (endpoint_type event), or a rate of attacks or episodes (endpoint_type rate; hereditary angioedema prevention: attack rate). Where the drugs treat different settings, take the setting most approved pathways treat. weeks: the assessment window for a responder endpoint, e.g. "24-52"; "trial length" for an event or rate.
- mean_change: the only obstacle is that the trials report mean changes on one shared scale, with no responder threshold. endpoint names the scale ("change in total serum IgE"), weeks the usual window.
- umbrella: the disease is a broad term spanning separate diseases whose drugs are separate (allergic disease, eye disorder, inborn errors of metabolism, hemoglobinopathy, cardiac rhythm disease). parts: the MONDO ids, from the atlas disease list below, of the specific diseases it spans that its labelled drugs treat; empty when none is listed (say so in reason).
- no_controlled_evidence: no randomised efficacy trial of any approved drug against placebo or standard of care exists in the disease: approvals rest on single-arm, historical-control, case-series, pharmacokinetic or biomarker-surrogate data, or old drugs were approved without such trials. sources show the approval basis.
- not_comparable: none of these fits; reason says why.

Systemic drugs only where the disease also has topical treatments, unless only topical drugs are labelled. Drugs with no specific human pathway (electrolyte and dialysis solutions, nutrients, binders, lubricants) do not count toward a goal: a disease whose labelled drugs are all of that kind is no_controlled_evidence when they lack controlled trials, else not_comparable.

endpoint_type is responder, event or rate for main_goal and null otherwise; endpoint and weeks are null for umbrella, no_controlled_evidence and not_comparable; parts is empty except for umbrella.
reason: one or two sentences: where the goal or scale comes from, which diseases the umbrella spans, or why there is no controlled evidence.
sources: URLs from your own web_search results or web_fetch calls that show it, copied character for character as the tool returned them; may be empty only for umbrella and not_comparable. Judge from pages you retrieved, not from memory."""

RESOLUTION_SCHEMA = {
    "type": "object",
    "properties": {
        "resolution": {"type": "string", "enum": list(RESOLUTIONS)},
        "endpoint_type": {"anyOf": [{"type": "string", "enum": list(COMPARED_TYPES)}, {"type": "null"}]},
        "endpoint": {"type": ["string", "null"]},
        "weeks": {"type": ["string", "null"]},
        "parts": {"type": "array", "items": {"type": "string"}},
        "reason": {"type": "string"},
        "sources": {"type": "array", "items": {"type": "string"}},
    },
    "required": ["resolution", "endpoint_type", "endpoint", "weeks", "parts", "reason", "sources"],
    "additionalProperties": False,
}


def validate_resolution(p: dict, out: dict) -> None:
    """A main goal names a compared endpoint type, endpoint and weeks; mean changes a scale and weeks; an umbrella's
    parts are other atlas diseases; anything but an umbrella or a disease kept not comparable cites retrieved
    sources."""
    retrieved = out.get("retrieved_urls", [])
    if any(retrieved_source(s, retrieved) is None for s in out["sources"]):
        raise ValueError("cites sources it did not retrieve")
    r = out["resolution"]
    if not out["sources"] and r not in ("umbrella", "not_comparable"):
        raise ValueError(f"{r} without sources")
    named = bool(out["endpoint"] and out["endpoint"].strip() and out["weeks"] and out["weeks"].strip())
    if named != (r in ("main_goal", "mean_change")):
        raise ValueError(f"{r} with endpoint {out['endpoint']!r}, weeks {out['weeks']!r}")
    if (out["endpoint_type"] is not None) != (r == "main_goal"):
        raise ValueError(f"{r} with endpoint_type {out['endpoint_type']!r}")
    atlas = {line.split(": ", 1)[0] for line in p["atlas"]} - {p["mondo_id"]}
    if r != "umbrella" and out["parts"]:
        raise ValueError(f"{r} with parts")
    if unknown := [m for m in out["parts"] if m not in atlas]:
        raise ValueError(f"parts not other atlas diseases: {unknown}")


def render_resolution(p: dict) -> str:
    labelled = "\n".join(f"- {d}" for d in p["labelled"])
    atlas = "\n".join(p["atlas"])
    return (f"Disease: {p['disease']} ({p['mondo_id']})\n\nDrugs with a current FDA label for it (their pathways):\n"
            f"{labelled}\n\nWhy the first reading found no shared endpoint:\n{p['not_comparable_reason']}\n\n"
            f"Why the second found no responder rate or mean-change scale:\n{p['conversion_reason']}\n\n"
            f"Atlas diseases (for umbrella parts):\n{atlas}" + (f"\n\n{p['control']}" if "control" in p else ""))


RESOLUTION_TASK = llm.Task(name="endpoint_resolution", prompt_version="v1", schema_version="v1",
                           system=RESOLUTION_SYSTEM, schema=RESOLUTION_SCHEMA, render=render_resolution,
                           subject_type="mondo_disease", validate=validate_resolution, model="claude-opus-5-5",
                           effort="medium", max_tokens=16000, tools=ENDPOINT_TOOLS)
ENDPOINT_METHOD = "disease_endpoint@v2+responder_endpoint@v1+endpoint_resolution@v1"


def endpoint_row(m: str, disease: str, disease_tier: str, decided: tuple[int, dict], instead: str | None,
                 converted: tuple[int, dict] | None, resolved: tuple[int, dict] | None = None) -> tuple:
    """The preclin.disease_endpoint row of a non-original disease: (mondo_id, disease, original_set, status, tier,
    endpoint_type, endpoint, weeks, reason, duplicate_of, sources, llm_decision_id, conversion_decision_id, parts,
    resolution_decision_id), from its endpoint decision, the disease counted in its place (if any), its responder
    conversion decision when the endpoint decision found it not comparable, and its resolution decision when the
    conversion found neither. The last of these decisions settles the row and gives its reason, and its sources
    unless it cites none (then the endpoint decision's)."""
    decision_id, out = decided
    settled = resolved[1] if resolved else converted[1] if converted else out
    if instead:
        status, kind = "same_patients", None
    elif resolved:
        r = settled["resolution"]
        kind = settled["endpoint_type"] if r == "main_goal" else "mean_change" if r == "mean_change" else None
        status = "labelled" if kind else r
    else:
        kind = None if settled["endpoint_type"] == "not_comparable" else settled["endpoint_type"]
        status = "labelled" if kind else "not_comparable"
    cited = settled if settled["sources"] else out
    sources = sorted({retrieved_source(u, cited["retrieved_urls"]) for u in cited["sources"]})
    weeks = None if not kind else "trial length" if kind in ("event", "rate") else settled["weeks"]
    return (m, disease, False, status, disease_tier, kind, settled["endpoint"] if kind else None, weeks,
            out["reason"] if instead else settled["reason"], instead, sources, decision_id,
            converted[0] if converted else None, sorted(settled["parts"]) if status == "umbrella" else None,
            resolved[0] if resolved else None)


def endpoints(_args) -> None:
    """Name the shared endpoint of every disease of the set with a current FDA label (the originals
    aside), ask each one found not comparable whether its trials commonly report a responder rate or only mean
    changes, resolve each one still not comparable (a main goal, mean changes, an umbrella, no controlled evidence),
    count diseases naming the same patients once, and replace the non-original rows of preclin.disease_endpoint."""
    with llm.connect() as conn, conn.cursor() as cur:
        universe = atlas_diseases(cur)
        counts = pathway_counts(labelled_pathways(cur))
        drugs = labelled_drugs(cur)
        control = {m: {"control": c} for m, c in controls(cur).items()}
        cur.execute("SELECT mondo_id, disease FROM preclin.disease_endpoint WHERE original_set")
        originals = dict(cur.fetchall())
    candidates = sorted(m for m in universe if m not in originals and m in counts)
    listed = {**originals, **{m: universe[m][0] for m in candidates}}
    items = {m: {"mondo_id": m, "disease": universe[m][0], "labelled": drugs[m],
                 "others": [f"{o}: {name}" for o, name in sorted(listed.items()) if o != m], **control.get(m, {})}
             for m in candidates}
    run_id = llm.run(ENDPOINT_TASK, items, context=("others",))
    decided = {m: (decision_id, out) for m, decision_id, out in llm.decisions(run_id)}
    if missing := set(items) - set(decided):
        raise SystemExit(f"no valid decision for {sorted(missing)}; run again (decided ones are reused)")
    rank = {m: (counts.get(m, 0), universe.get(m, ("", 0))[1]) for m in listed}
    instead = same_patient_groups({m: out["same_patients_as"] for m, (_, out) in decided.items()}, set(originals),
                                  rank)
    asked = {m: {"mondo_id": m, "disease": universe[m][0], "labelled": drugs[m],
                 "not_comparable_reason": out["reason"], **control.get(m, {})}
             for m, (_, out) in decided.items() if m not in instead and out["endpoint_type"] == "not_comparable"}
    conversion_run = llm.run(CONVERSION_TASK, asked)
    converted = {m: (decision_id, out) for m, decision_id, out in llm.decisions(conversion_run)}
    if missing := set(asked) - set(converted):
        raise SystemExit(f"no valid conversion for {sorted(missing)}; run again (decided ones are reused)")
    atlas = [f"{o}: {name}" for o, (name, _) in sorted(universe.items())]
    unresolved = {m: {**asked[m], "conversion_reason": out["reason"], "atlas": atlas}
                  for m, (_, out) in converted.items() if out["endpoint_type"] == "not_comparable"}
    resolution_run = llm.run(RESOLUTION_TASK, unresolved, context=("atlas",))
    resolved = {m: (decision_id, out) for m, decision_id, out in llm.decisions(resolution_run)}
    if missing := set(unresolved) - set(resolved):
        raise SystemExit(f"no valid resolution for {sorted(missing)}; run again (decided ones are reused)")
    rows = [endpoint_row(m, universe[m][0], tier(counts[m]), decided[m], instead.get(m), converted.get(m),
                         resolved.get(m)) for m in candidates]
    rows.sort(key=lambda r: r[9] is not None)  # a disease another is counted under goes in before it
    with llm.connect() as conn, conn.cursor() as cur:
        llm.record_method(cur, ENDPOINT_METHOD, "Shared endpoint of each disease with a labelled drug",
                          ENDPOINT_SYSTEM + "\n\n" + CONVERSION_SYSTEM + "\n\n" + RESOLUTION_SYSTEM,
                          ["web search", "preclin.atlas_indication", "preclin.label_indication",
                           "preclin.mechanism_pathway"],
                          {"tasks": [ENDPOINT_TASK.name, CONVERSION_TASK.name, RESOLUTION_TASK.name],
                           "prompt_versions": [ENDPOINT_TASK.prompt_version, CONVERSION_TASK.prompt_version,
                                               RESOLUTION_TASK.prompt_version],
                           "model": ENDPOINT_TASK.model, "min_approved_pathways": MIN_APPROVED_PATHWAYS,
                           "run": str(run_id), "conversion_run": str(conversion_run),
                           "resolution_run": str(resolution_run)})
        cur.execute("DELETE FROM preclin.disease_endpoint WHERE NOT original_set")
        execute_values(cur, """INSERT INTO preclin.disease_endpoint (mondo_id, disease, original_set, status, tier,
                                 endpoint_type, endpoint, weeks, reason, duplicate_of, sources, llm_decision_id,
                                 conversion_decision_id, parts, resolution_decision_id) VALUES %s""", rows,
                       page_size=10000)
        conn.commit()
    for t in TIERS[:2]:
        of = [r for r in rows if r[4] == t]
        print(f"{t}: diseases={len(of)} status={dict(Counter(r[3] for r in of))} "
              f"types={dict(Counter(r[5] for r in of if r[5]))} converted={sum(r[12] is not None for r in of)} "
              f"resolved={dict(Counter(r[3] for r in of if r[14] is not None))}")


REGIMENS = ("monotherapy", "add_on_background", "combination")
ALONE = ("monotherapy", "add_on_background")
SUCCESS_FATES = ("worked_here", "worked_here_selected")
RECORD_CHARS = 12000  # of the summary and of the arm groups, each

REGIMEN_SYSTEM = f"""You read a clinical trial's registry record and decide how one drug, the drug of interest, was tested in it: alone or together with a partner drug.

{COMBINATION}

regimen:
- monotherapy: some experimental arm gives the drug of interest without any other active agent (placebo, vehicle or rescue medication do not count), whether against placebo, an active comparator or another dose;
- add_on_background: the drug of interest is added to background therapy that every arm receives, including the control arm (methotrexate, metformin, standard of care, stable conventional therapy, the same chemotherapy backbone in every arm), and no experimental arm pairs it with a further agent the control arm lacks;
- combination: every experimental arm that gives the drug of interest also gives another active agent on a different pathway that the control arm does not receive (or there is no control arm and the regimen is the pairing): a fixed-dose co-formulation, a protocol-specified pairing, or a drug added to a new partner.
When one arm gives the drug alone and another gives it with a partner, the regimen is monotherapy. Another drug acting through the same pathway as the drug of interest is not a partner. Hormone add-back therapy or an agent given to offset a side effect, when the control arm lacks it, is still a partner.

partner: for a combination, the paired agent or agents as the record names them; null otherwise. partner_moiety_id: for a combination, the entity id of the partner from the interventions list (the one newest to the regimen when there are several); null when the regimen is not combination or the partner has no entity id listed. Never give the drug of interest's own entity id.
quote: the record text (title, summary or arm group) that shows the regimen, copied exactly."""

REGIMEN_SCHEMA = {
    "type": "object",
    "properties": {
        "regimen": {"type": "string", "enum": list(REGIMENS)},
        "partner": {"type": ["string", "null"]},
        "partner_moiety_id": {"type": ["integer", "null"]},
        "quote": {"type": "string"},
    },
    "required": ["regimen", "partner", "partner_moiety_id", "quote"],
    "additionalProperties": False,
}


def render_regimen(p: dict) -> str:
    interventions = "\n".join(
        f"- {i['name']} ({i['type']}; arms: {', '.join(i['arms']) or 'not given'}; entities: "
        f"{', '.join(f'{n} [id {m}]' for m, n in i['entities']) or 'none'})" for i in p["interventions"])
    return (f"Drug of interest: {p['drug']} [id {p['moiety_id']}]\n\nTitle: {p['title']}\nOfficial title: "
            f"{p['official_title']}\n\nBrief summary:\n{p['summary']}\n\nArm groups:\n{p['arms']}\n\n"
            f"Interventions:\n{interventions}")


def validate_regimen(p: dict, out: dict) -> None:
    combination = out["regimen"] == "combination"
    if combination != bool(out["partner"] and out["partner"].strip()):
        raise ValueError(f"regimen {out['regimen']} with partner {out['partner']!r}")
    listed = {m for i in p["interventions"] for m, _ in i["entities"]} - {p["moiety_id"]}
    if out["partner_moiety_id"] is not None and (not combination or out["partner_moiety_id"] not in listed):
        raise ValueError(f"partner_moiety_id {out['partner_moiety_id']} with regimen {out['regimen']}")
    record = squash(" ".join([p["title"], p["official_title"], p["summary"], p["arms"]]))
    fragments = [f.strip() for f in re.split(r"\.\.\.|…", squash(out["quote"])) if f.strip()]
    if not fragments or any(f not in record for f in fragments):  # an ellipsis may join exact fragments
        raise ValueError(f"quote not in the record: {out['quote'][:120]}")


REGIMEN_TASK = llm.Task(name="trial_regimen", prompt_version="v1", schema_version="v1", system=REGIMEN_SYSTEM,
                        schema=REGIMEN_SCHEMA, render=render_regimen, validate=validate_regimen,
                        subject_type="trial_drug", model="claude-opus-5-5", effort="low", max_tokens=1500)
REGIMEN_METHOD = "trial_regimen@v1"
REGIMEN_DESCRIPTION = f"""Cohort: the stops of preclin.stop_target_history with target_fate {' or '.join(SUCCESS_FATES)}.
Their successes are those pipeline.target_history counts: another drug on the target (a partner there) approved for this
disease (MONDO Lin >= {CLOSE}) or with a Phase 2/3 trial there that met its primary endpoint (preclin.trial_outcome).
An approval is read through the met Phase 2/3 trials of the same program; an approval with none is a success of unknown
regimen. Each met trial is read for the drug that makes it a success (task {REGIMEN_TASK.name}
{REGIMEN_TASK.prompt_version}, model {REGIMEN_TASK.model}, effort {REGIMEN_TASK.effort}, no web): title, summary, arm
groups and interventions with the entities they resolve to, into monotherapy, add_on_background or combination under
the combination definition registered in #198, with the partner. success_regimen: alone when any success trial is
monotherapy or add_on_background; with_partner when every success is a combination trial; unknown otherwise (an approval
with no met trial). For with_partner, the met trials in the disease of each combination partner not approved for it are
read the same way, with the partner as the drug; partner_works_alone is true when every partner is approved in the
disease or tested alone in a met trial there, false when a resolved partner is neither, null when a partner did not
resolve to an entity."""


def success_regimen(regimens: list[str], unread_approvals: int) -> str:
    """How a target worked in a disease, from the regimens of its success trials and the number of its approvals with
    no met trial to read: alone if any success tested the drug alone, with_partner only if every one paired it."""
    if any(r in ALONE for r in regimens):
        return "alone"
    if regimens and not unread_approvals:
        return "with_partner"
    return "unknown"


def partner_works_alone(partners: list[int | None], works_alone: set[int]) -> bool | None:
    """Whether the partners of a with_partner success (one per combination trial, None when unresolved) all work on
    their own in the disease."""
    if any(p is not None and p not in works_alone for p in partners):
        return False
    if any(p is None for p in partners):
        return None
    return True


def met_trials() -> dict[tuple[int, str], set[str]]:
    """(entity, disease) -> its Phase 2/3 trials that met their primary endpoint, as pipeline.target_history counts
    them."""
    met = frame.query("""
        SELECT DISTINCT p.moiety_id, p.mondo_id, o.nct_id FROM preclin.trial_outcome o
        JOIN preclin.dev_program_trial dt USING (nct_id) JOIN preclin.dev_program p USING (program_id)
        WHERE dt.phase >= 2 AND p.mondo_id IS NOT NULL AND o.primary_endpoint = 'met'""")
    return met.groupby(["moiety_id", "mondo_id"]).nct_id.apply(set).to_dict()


def regimen_items(pairs: set[tuple[str, int]]) -> dict[str, dict]:
    """Payload per (trial, drug of interest), keyed nct_id|moiety_id."""
    ncts = sorted({n for n, _ in pairs})
    with llm.connect() as conn, conn.cursor() as cur:
        cur.execute("""SELECT nct_id, brief_title, official_title, brief_summary, arm_groups
                       FROM preclin.ctgov_study WHERE nct_id = ANY(%s)""", (ncts,))
        studies = {r[0]: r[1:] for r in cur.fetchall()}
        cur.execute("""SELECT sd.nct_id, d.display_name, sd.intervention_type, sd.arm_types,
                              coalesce(array_agg(m.moiety_id ORDER BY m.moiety_id) FILTER (WHERE m.moiety_id IS NOT NULL), '{}'),
                              coalesce(array_agg(m.name ORDER BY m.moiety_id) FILTER (WHERE m.moiety_id IS NOT NULL), '{}')
                       FROM preclin.ctgov_study_drug sd JOIN preclin.drug d USING (drug_id)
                       LEFT JOIN preclin.drug_moiety dm USING (drug_id) LEFT JOIN preclin.moiety m USING (moiety_id)
                       WHERE sd.nct_id = ANY(%s) GROUP BY 1, 2, 3, 4 ORDER BY 1, 2""", (ncts,))
        interventions: dict[str, list[dict]] = {}
        for nct, name, kind, arms, ids, names in cur.fetchall():
            interventions.setdefault(nct, []).append({"name": name, "type": kind, "arms": arms or [],
                                                      "entities": list(zip(ids, names))})
        cur.execute("SELECT moiety_id, name FROM preclin.moiety WHERE moiety_id = ANY(%s)",
                    (sorted({m for _, m in pairs}),))
        names = dict(cur.fetchall())
    items = {}
    for nct, m in sorted(pairs):
        title, official, summary, arms = studies[nct]
        arm_text = "\n".join(f"- {a.get('label', '')} ({a.get('type', 'type not given')}): {a.get('description', '')}"
                             f" Interventions: {', '.join(a.get('interventionNames', []))}" for a in arms or [])
        items[f"{nct}|{m}"] = {"moiety_id": m, "drug": names[m], "title": title or "", "official_title": official or "",
                               "summary": (summary or "")[:RECORD_CHARS],
                               "arms": arm_text[:RECORD_CHARS] or "(not registered)",
                               "interventions": interventions.get(nct, [])}
    return items


def read_regimens(pairs: set[tuple[str, int]]) -> tuple[uuid.UUID, dict[tuple[str, int], tuple[int, dict]]]:
    """Run the regimen task on (trial, drug) pairs: the run id and (trial, drug) -> (decision id, output). Every pair
    must validate; a rerun reuses the validated decisions and asks again for the rest."""
    run_id = llm.run(REGIMEN_TASK, regimen_items(pairs))
    read = {(k.split("|")[0], int(k.split("|")[1])): (i, o) for k, i, o in llm.decisions(run_id)}
    if missing := pairs - set(read):
        raise SystemExit(f"run {run_id}: {len(missing)} of {len(pairs)} decisions failed validation; rerun to retry")
    return run_id, read


def regimens(_args) -> None:
    """Read the regimen of every success behind a worked_here stop, and of its partners' trials in the disease when it
    needed a partner; store preclin.trial_regimen and the two regimen columns of preclin.stop_target_history."""
    d = stored()
    d = d[d.target_fate.isin(SUCCESS_FATES)]
    h = History()
    trials = met_trials()
    behind: dict[str, tuple[set[tuple[str, int]], int]] = {}  # stop -> (success trial, drug) pairs, unread approvals
    for r in d.itertuples():
        close = h.nb.terms(r.mondo_id, CLOSE)
        here = {(s.moiety_id, s.mondo_id, s.kind) for o in h.partners.get(r.moiety_id, ())
                for s in h.succ.get(o, ()) if s.mondo_id in close}
        pairs = {(n, m) for m, x, kind in here if kind == "met" for n in trials[(m, x)]}
        unread = sum(1 for m, x, kind in here if kind == "approved" and (m, x) not in trials)
        behind[r.key] = (pairs, unread)
    run_id, read = read_regimens({p for pairs, _ in behind.values() for p in pairs})

    regimen = {}
    for r in d.itertuples():
        pairs, unread = behind[r.key]
        regimen[r.key] = success_regimen([read[p][1]["regimen"] for p in pairs], unread)
    # partners of with_partner successes, and their met trials in the disease where they are not approved for it
    partners_of = {k: [read[p][1]["partner_moiety_id"] for p in behind[k][0]] for k, v in regimen.items()
                   if v == "with_partner"}
    asked: dict[str, tuple[set[int], set[tuple[str, int]]]] = {}  # stop -> (approved partners, partner trial pairs)
    for r in d[d.key.isin(set(partners_of))].itertuples():
        close = h.nb.terms(r.mondo_id, CLOSE)
        approved, pairs = set(), set()
        for p in {p for p in partners_of[r.key] if p is not None}:
            for s in h.succ.get(p, ()):
                if s.mondo_id in close and s.kind == "approved":
                    approved.add(p)
                elif s.mondo_id in close:
                    pairs |= {(n, p) for n in trials[(p, s.mondo_id)]}
        asked[r.key] = (approved, {q for q in pairs if q[1] not in approved})
    todo = {q for _, pairs in asked.values() for q in pairs} - set(read)
    partner_run, partner_read = read_regimens(todo) if todo else (None, {})
    read |= partner_read
    alone_partner = {k: partner_works_alone(partners_of[k], approved | {p for n, p in pairs
                                                                        if read[(n, p)][1]["regimen"] in ALONE})
                     for k, (approved, pairs) in asked.items()}

    rows = [(n, m, o["regimen"], o["partner"], o["partner_moiety_id"], o["quote"], i) for (n, m), (i, o) in read.items()]
    with llm.connect() as conn, conn.cursor() as cur:
        llm.record_method(cur, REGIMEN_METHOD, "Alone or with a partner: the regimen of a success on a stopped target",
                          REGIMEN_DESCRIPTION,
                          ["preclin.stop_target_history", "preclin.trial_outcome", "preclin.dev_program_trial",
                           "preclin.dev_program_approval", "preclin.ctgov_study", "preclin.ctgov_study_drug",
                           "preclin.drug_moiety"],
                          {"task": REGIMEN_TASK.name, "prompt_version": REGIMEN_TASK.prompt_version,
                           "model": REGIMEN_TASK.model, "effort": REGIMEN_TASK.effort, "close": CLOSE,
                           "run": str(run_id), "partner_run": str(partner_run) if partner_run else None})
        cur.execute("DELETE FROM preclin.trial_regimen")
        execute_values(cur, """INSERT INTO preclin.trial_regimen (nct_id, moiety_id, regimen, partner, partner_moiety_id,
                                 quote, llm_decision_id) VALUES %s""", rows, page_size=5000)
        cur.execute("UPDATE preclin.stop_target_history SET success_regimen = NULL, partner_works_alone = NULL")
        execute_values(cur, """UPDATE preclin.stop_target_history h SET success_regimen = v.regimen,
                                 partner_works_alone = v.alone
                               FROM (VALUES %s) AS v(moiety_id, mondo_id, phase, regimen, alone)
                               WHERE (h.moiety_id, h.mondo_id, h.phase) = (v.moiety_id, v.mondo_id, v.phase)""",
                       [(int(k.split("|")[0]), k.split("|")[1], int(k.split("|")[2]), v, alone_partner.get(k))
                        for k, v in regimen.items()], template="(%s, %s, %s, %s, %s::boolean)")
        conn.commit()
    print(f"trials read={len(rows)} {dict(Counter(r[2] for r in rows))} run={run_id} partner_run={partner_run}")
    regimen_summary(None)


def regimen_summary(_args) -> None:
    """Counts by success regimen and partner, over every worked_here stop and those with a phase entry in the
    headline window, and across the #158 stops (worked_here with verdict target_not_causal)."""
    d = stored()
    print(f"engaged-without-benefit stops: {len(d)}, with a phase entry in the window: {int(d.headline.sum())}")
    d = d[d.target_fate.isin(SUCCESS_FATES)].copy()
    d["partner"] = d.partner_works_alone.map({True: "works alone", False: "not alone"})
    d["partner"] = d.partner.where(d.partner.notna(), d.success_regimen.eq("with_partner").map({True: "cannot tell",
                                                                                                False: "-"}))
    for name, g in (("all", d), ("phase entry in window", d[d.headline]),
                    ("#158: worked_here, target_not_causal", d[d.target_fate.eq("worked_here")
                                                               & d.verdict.eq("target_not_causal")]),
                    ("#158 in window", d[d.headline & d.target_fate.eq("worked_here")
                                         & d.verdict.eq("target_not_causal")])):
        print(f"\n{name}: {len(g)} stops")
        print(pd.crosstab([g.target_fate, g.success_regimen.fillna("(none)")], g.partner, margins=True).to_string())


# Randomised trials of two pathways against one (#196), the trial half of the several-targets rule
# (combination_beats_single). Known trials seed each disease's search; the model finds the rest.
SEED_TRIALS = {
    "MONDO:0005083": ["BE RADIANT, Reich 2021 (PMID 33891380): bimekizumab (IL-17A and IL-17F) vs secukinumab (IL-17A)"],
    "MONDO:0008383": ["Genovese 2004 (PMID 15146410): anakinra plus etanercept vs etanercept",
                      "Weinblatt 2007 (PMID 16935912): abatacept added to a TNF blocker vs the TNF blocker alone"],
    "MONDO:0011122": ["SURMOUNT-5: tirzepatide (GIP and GLP-1) vs semaglutide (GLP-1)"],
    "MONDO:0005148": ["SURPASS-2: tirzepatide vs semaglutide"],
    "MONDO:0005252": ["PARADIGM-HF: sacubitril/valsartan vs enalapril", "DAPA-HF: dapagliflozin added to background",
                      "EMPEROR-Reduced: empagliflozin added to background", "RALES: spironolactone added to background",
                      "EMPHASIS-HF: eplerenone added to background"],
    "MONDO:0005300": ["CREDENCE, DAPA-CKD, EMPA-KIDNEY: an SGLT2 inhibitor added to a renin-angiotensin blocker",
                      "FIDELIO-DKD: finerenone added to a renin-angiotensin blocker",
                      "VA NEPHRON-D and ALTITUDE: a second renin-angiotensin blocker added to the first"],
    "MONDO:0005010": ["IMPROVE-IT: ezetimibe added to simvastatin", "FOURIER and ODYSSEY OUTCOMES: a PCSK9 antibody "
                      "added to a statin", "COMPASS: rivaroxaban added to aspirin", "CANTOS: canakinumab added to "
                      "background"],
    "MONDO:0004981": ["ACTIVE A: clopidogrel added to aspirin"],
    "MONDO:0015924": ["AMBITION: ambrisentan plus tadalafil vs either alone", "GRIPHON: selexipag added to background",
                      "STELLAR: sotatercept added to background", "SERAPHIN: macitentan, most patients on background"],
}

COMBO_DESIGNS = ("combination", "add_on", "head_to_head_multi_pathway")
COMBO_RELATIONS = ("same_pathway", "parallel", "independent")
COMBO_RESULTS = ("met_primary", "missed_primary")
COMBO_LIMITS = ("none", "efficacy", "safety")
EFFECT_MEASURES = ("risk_difference", "hazard_ratio", "rate_ratio", "mean_difference", "other")


def combos_system(pathway_names: list[str]) -> str:
    return f"""You find randomised trials that test two pathways against one in one disease, and read each one.

Qualifying trials are randomised, Phase 2b or 3 or a large Phase 2, in the disease you are given, and compare an arm acting through two pathways with an arm acting through one of them:
- combination: two drugs on different pathways given together vs one of them alone (or vs one of them plus placebo);
- add_on: a drug on a new pathway added to a fixed background on another pathway vs the background alone (with placebo). For diseases read on events or on rates of attacks, relapses or exacerbations (heart failure, coronary artery disease, chronic kidney disease, atrial fibrillation, pulmonary arterial hypertension, asthma) these add-on trials are the main evidence; the background may span several pathways;
- head_to_head_multi_pathway: one molecule acting through two pathways (a bispecific, a multi-receptor agonist) or a co-formulation vs a drug acting through only one of them.
Both arms' pathways must be specific. Conventional background with no specific pathway (methotrexate, azathioprine, 6-mercaptopurine, ciclosporin, corticosteroids, other general immunosuppressants or cytotoxics) is background care: a drug added to it, or combined with it, is tested alone, and the trial does not qualify (infliximab plus azathioprine vs infliximab; a biologic plus methotrexate vs methotrexate). A trial of a drug against placebo with no shared background pathway does not qualify, nor does a trial of two drugs on the same single pathway with no second pathway (two TNF blockers), nor a trial comparing two different single pathways head to head.

{COMBINATION}

relation, how the added pathway relates to the comparator's pathway:
- same_pathway: both arms act on one pathway; the two-pathway arm only blocks more of it (IL-17A vs IL-17A plus IL-17F; a second renin-angiotensin blocker on the first);
- parallel: different pathways converging on the same disease process (IL-17 and TNF in psoriasis; GIP and GLP-1 in obesity; a statin and ezetimibe lowering LDL; an SGLT2 inhibitor added to renin-angiotensin blockade for heart failure);
- independent: unrelated disease processes (an anti-inflammatory added to lipid lowering in coronary disease; an anticoagulant added to an antiplatelet).

result: met_primary when the two-pathway arm was statistically superior to the one-pathway arm on the trial's primary efficacy endpoint; otherwise missed_primary (including a non-inferiority primary with no superiority shown, and a trial stopped before its primary was read).
effect: the primary endpoint estimate of the two-pathway arm against the one-pathway arm: for a responder endpoint the difference in the share of patients responding in percentage points (risk_difference, e.g. 13.5 for 61.7% vs 48.2%); for an event endpoint the hazard ratio (hazard_ratio); for a rate of attacks, relapses or exacerbations the rate ratio (rate_ratio); a mean difference for a continuous primary; with the 95% confidence interval when reported, null otherwise. effect_text states it in words with the endpoint and time point.
limited_by: what held the two-pathway arm back: none (it won and was safe enough to use), efficacy (no or too small a gain), safety (more harm: serious infections, hyperkalaemia, kidney injury, bleeding). A trial that met its primary but whose regimen was dropped for harm is safety.
stopped_for_safety: true when the trial or its two-pathway arm was stopped early for harm, or the two-pathway regimen was abandoned or advised against because of harm seen in it (e.g. a regulator warning or a guideline recommending against the combination on safety grounds).

pathways: name each with the canonical names below, written exactly as listed, wherever one fits; only when none does, use a short conventional name. comparator_pathways: the pathways of the one-pathway arm only (for an add-on trial, the background's main pathways). added_pathway: the pathway the two-pathway arm adds (for same_pathway, the shared pathway itself). When a trial has two monotherapy arms (A plus B vs A vs B), compare against the monotherapy the primary analysis names, or else the first-listed, and list only that arm's pathway: AMBITION is comparator ["Endothelin"], added "NO-cGMP".

Canonical pathway names: {"; ".join(pathway_names)}

How to search: start with the seed trials given (find each one's publication and registration) and then search for further trials in the disease: trial registries (ClinicalTrials.gov), PubMed, journal pages, systematic reviews and network meta-analyses of combination or add-on therapy, regulatory reviews. Return up to 12 trials per disease: the largest and most cited, every head-to-head multi-pathway trial, and well-known negative or safety-stopped ones. Return none when the disease has none.

Judge only from pages you retrieved; never fill an NCT id, PMID or number from memory. For each trial give nct_id (NCT followed by 8 digits) and pmid (digits) of the primary results paper as shown on a page you retrieved, null if not found; leave out a trial for which you found neither. One entry per trial: a paper reporting two trials gives two entries, each with its own NCT id; studies registered under one NCT id (study A and study B of one programme) are one entry, read on their pooled or first-reported result. sources: URLs from your own web_search results or web_fetch calls that show the trial's design and result, copied character for character as the tool returned them (never shortened, never a URL you did not see returned); a PubMed link counts only if a search returned it or you fetched it. quote: the sentence from a source that states the primary result."""


COMBO_SCHEMA = {
    "type": "object",
    "properties": {"trials": {"type": "array", "items": {
        "type": "object",
        "properties": {
            "trial_name": {"type": "string"},
            "nct_id": {"type": ["string", "null"]},
            "pmid": {"type": ["string", "null"]},
            "year": {"type": ["integer", "null"]},
            "phase": {"type": "string"},
            "n_randomised": {"type": ["integer", "null"]},
            "two_pathway_arm": {"type": "string"},
            "one_pathway_arm": {"type": "string"},
            "comparator_pathways": {"type": "array", "items": {"type": "string"}},
            "added_pathway": {"type": "string"},
            "design": {"type": "string", "enum": list(COMBO_DESIGNS)},
            "relation": {"type": "string", "enum": list(COMBO_RELATIONS)},
            "primary_endpoint": {"type": "string"},
            "result": {"type": "string", "enum": list(COMBO_RESULTS)},
            "effect_measure": {"type": "string", "enum": list(EFFECT_MEASURES)},
            "effect": {"type": ["number", "null"]},
            "ci_low": {"type": ["number", "null"]},
            "ci_high": {"type": ["number", "null"]},
            "effect_text": {"type": "string"},
            "limited_by": {"type": "string", "enum": list(COMBO_LIMITS)},
            "stopped_for_safety": {"type": "boolean"},
            "sources": {"type": "array", "items": {"type": "string"}},
            "quote": {"type": "string"},
        },
        "required": ["trial_name", "nct_id", "pmid", "year", "phase", "n_randomised", "two_pathway_arm",
                     "one_pathway_arm", "comparator_pathways", "added_pathway", "design", "relation",
                     "primary_endpoint", "result", "effect_measure", "effect", "ci_low", "ci_high", "effect_text",
                     "limited_by", "stopped_for_safety", "sources", "quote"],
        "additionalProperties": False}}},
    "required": ["trials"],
    "additionalProperties": False,
}


def trial_key(t: dict) -> str:
    """The trial's key within a disease: its NCT id, else PMID:n."""
    return t["nct_id"] or f"PMID:{t['pmid']}"


def retrieved_source(source: str, retrieved: list[str]) -> str | None:
    """The retrieved URL a cited source stands for: the same URL, or one it is a truncation of (the model shortens
    long URLs); None when it stands for none."""
    cited = llm.norm_url(source)
    return next((u for u in retrieved if llm.norm_url(u) == cited), None) or next(
        (u for u in retrieved if len(cited) >= 30 and llm.norm_url(u).startswith(cited)), None)


def validate_combos(_payload: dict, out: dict) -> None:
    retrieved = out.get("retrieved_urls", [])
    if not retrieved:
        raise ValueError("no search returned anything, so no answer either way")
    keys = []
    for t in out["trials"]:
        name = t["trial_name"]
        if t["nct_id"] is not None and not re.fullmatch(r"NCT\d{8}", t["nct_id"]):
            raise ValueError(f"{name}: nct_id {t['nct_id']!r}")
        if t["pmid"] is not None and not re.fullmatch(r"\d{6,9}", t["pmid"]):
            raise ValueError(f"{name}: pmid {t['pmid']!r}")
        if not (t["nct_id"] or t["pmid"]):
            raise ValueError(f"{name}: neither an NCT id nor a PMID")
        if not t["sources"]:
            raise ValueError(f"{name}: no sources")
        unknown = [s for s in t["sources"] if retrieved_source(s, retrieved) is None]
        if unknown:
            raise ValueError(f"{name}: cites sources it did not retrieve: {unknown[:3]}")
        if not t["comparator_pathways"] or not t["added_pathway"].strip():
            raise ValueError(f"{name}: pathways missing")
        if (t["relation"] == "same_pathway") != (t["added_pathway"] in t["comparator_pathways"]):
            raise ValueError(f"{name}: relation {t['relation']} with added {t['added_pathway']} on "
                             f"{t['comparator_pathways']}")
        if t["effect_measure"] in ("hazard_ratio", "rate_ratio") and t["effect"] is not None and t["effect"] <= 0:
            raise ValueError(f"{name}: {t['effect_measure']} {t['effect']}")
        if None not in (t["ci_low"], t["ci_high"]) and t["ci_low"] > t["ci_high"]:
            raise ValueError(f"{name}: confidence interval reversed")
        keys.append(trial_key(t))
    if len(keys) != len(set(keys)):
        raise ValueError(f"a trial listed twice: {sorted(k for k, n in Counter(keys).items() if n > 1)}")


def render_combos(p: dict) -> str:
    seeds = "\n".join(f"- {s}" for s in p["seeds"]) or "(none)"
    return (f"Disease: {p['disease']} ({p['mondo_id']})\nEndpoint it is measured on: {p['endpoint']}\n\n"
            f"Seed trials:\n{seeds}" + (f"\n\n{p['control']}" if "control" in p else "")
            + "\n\nSearch before answering, also when you expect no such trial: an answer without a search is not read.")


COMBO_TOOLS = [{"type": "web_search_20260209", "name": "web_search", "max_uses": 25},
               {"type": "web_fetch_20260209", "name": "web_fetch", "max_uses": 12}]
COMBO_METHOD = "combination_trial@v3"


def combos_task(pathway_names: list[str]) -> llm.Task:
    return llm.Task(name="combination_trial", prompt_version="v3", schema_version="v2",
                    system=combos_system(pathway_names), schema=COMBO_SCHEMA, render=render_combos,
                    subject_type="mondo_disease", validate=validate_combos, model="claude-opus-5-5",
                    effort="medium", max_tokens=32000, tools=COMBO_TOOLS)


def combination_beats_single(rows: list[dict]) -> bool:
    """Whether a disease's randomised trials (rows of preclin.combination_trial) show two pathways beating one: a
    trial whose two arms differ by a second pathway (not same_pathway) met its efficacy primary endpoint, and its
    two-pathway arm was not stopped or abandoned for safety."""
    return any(r["relation"] != "same_pathway" and r["result"] == "met_primary" and not r["stopped_for_safety"]
               for r in rows)


# Rows a scope-new run replaces: those of every disease outside the 17 registered by hand with three or more pathways
# (Endpoint.registered), so a disease that has left the labelled set loses its rows too.
OUTSIDE_REGISTERED = ("mondo_id NOT IN (SELECT mondo_id FROM preclin.disease_endpoint "
                      "WHERE original_set AND tier = 'three_or_more')")


def in_scope(diseases: dict[str, Endpoint], scope: str) -> dict[str, Endpoint]:
    """The labelled diseases a writer reads: all of them, or (scope new) those outside the 17 registered by hand with
    three or more pathways, whose stored rows then stay as they are."""
    return {m: e for m, e in diseases.items() if scope == "all" or not e.registered}


def combos(args) -> None:
    """Find and read the randomised trials of two pathways against one of each labelled disease in scope whose Axis 2
    is read (axis2); replace the table (with scope new, the rows of every disease
    outside the registered 17)."""
    with llm.connect() as conn, conn.cursor() as cur:
        names = canonical_names(cur)
        diseases = {m: e for m, e in in_scope(labelled_diseases(cur), args.diseases).items() if axis2(e)}
        control = controls(cur)
    task = combos_task(names)
    items = {mondo: {"mondo_id": mondo, "disease": e.disease, "endpoint": e.endpoint,
                     "seeds": SEED_TRIALS.get(mondo, []), **({"control": control[mondo]} if mondo in control else {})}
             for mondo, e in diseases.items()}
    run_id = llm.run(task, items)
    decided = {mondo for mondo, _, _ in llm.decisions(run_id)}
    if decided != set(items):  # rows are replaced, so a disease without a decision would lose its rows
        raise SystemExit(f"no valid decision for {sorted(set(items) - decided)}; run again (decided ones are reused)")
    rows = [(mondo, trial_key(t), t["trial_name"], t["nct_id"], t["pmid"], t["year"], t["phase"],
             t["n_randomised"], t["two_pathway_arm"], t["one_pathway_arm"], t["comparator_pathways"],
             t["added_pathway"], t["design"], t["relation"], t["primary_endpoint"], t["result"],
             t["effect_measure"], t["effect"], t["ci_low"], t["ci_high"], t["effect_text"], t["limited_by"],
             t["stopped_for_safety"], sorted({retrieved_source(u, out["retrieved_urls"]) for u in t["sources"]}),
             t["quote"], decision_id)
            for mondo, decision_id, out in llm.decisions(run_id) for t in out["trials"]]
    with llm.connect() as conn, conn.cursor() as cur:
        llm.record_method(cur, COMBO_METHOD, "Randomised trials of two pathways against one", task.system,
                          ["web search", "preclin.mechanism_pathway", "preclin.disease_endpoint"],
                          {"task": task.name, "prompt_version": task.prompt_version, "model": task.model,
                           "run": str(run_id), "diseases": args.diseases})
        cur.execute(f"DELETE FROM preclin.combination_trial WHERE %s OR {OUTSIDE_REGISTERED}", (args.diseases == "all",))
        execute_values(cur, """INSERT INTO preclin.combination_trial (mondo_id, trial_key, trial_name, nct_id, pmid,
                                 year, phase, n_randomised, two_pathway_arm, one_pathway_arm, comparator_pathways,
                                 added_pathway, design, relation, primary_endpoint, result, effect_measure, effect,
                                 ci_low, ci_high, effect_text, limited_by, stopped_for_safety, sources, quote,
                                 llm_decision_id) VALUES %s""", rows)
        conn.commit()
    by_disease: dict[str, list[dict]] = {}
    for r in rows:
        by_disease.setdefault(r[0], []).append({"relation": r[13], "result": r[15], "stopped_for_safety": r[22]})
    print(f"diseases={len(items)} trials={len(rows)} "
          f"relations={dict(Counter(r[13] for r in rows))} results={dict(Counter(r[15] for r in rows))}")
    for mondo, e in diseases.items():
        trials = by_disease.get(mondo, [])
        print(f"  {e.disease}: trials={len(trials)} combination_beats_single={combination_beats_single(trials)}")


# Published estimates behind the labels (#195), one decision per labelled disease and question, or per risk factor ->
# outcome pair. A pair's decision is shown the risk factor's response estimates, so pairs run after the rest.
MEASURES = ("share", "hazard_ratio", "rate_ratio", "odds_ratio")  # of task mechanism_response; smd has its own task
POPULATIONS = ("naive", "prior_failure", "on_background", "lifelong_genetic")
SOURCE_KINDS = ("nma", "pooled_trials", "trial", "mendelian_randomisation")

QUESTION_TEXT = {
    "response": """Question: response. For every drug approved (US or EU) for the disease, and for drugs positive in Phase 3 for it, give its placebo-adjusted share reaching the endpoint in the window, in patients naive to advanced therapy (no prior biologic or targeted synthetic drug; for a metabolic or cardiovascular disease, patients on no drug of a specific pathway beyond the background care named below). Where a network meta-analysis pools a class, one row for the class is enough; give separate rows for molecules the source separates when they differ materially. Add every multi-drug regimen (two or more separate drugs on specific pathways, started together) tested against placebo or against background care alone on this endpoint, one_drug false; the best one matters most. A drug added to a background drug on a specific pathway, against that background alone, is population on_background with the background in background_pathways. population is naive or on_background.""",
    "crossover": """Question: crossover. For every (failed pathway A -> pathway B) comparison you can find, give two rows sharing one pair_key: B's placebo-adjusted share in patients who failed or were intolerant of A (an inadequate-responder trial such as TNF-IR in rheumatoid arthritis, psoriatic arthritis, ankylosing spondylitis, ulcerative colitis or Crohn disease, a prior-biologic subgroup of a placebo-controlled trial, or a network meta-analysis of the prior-failure population), population prior_failure with failed_pathway A; and B's placebo-adjusted share in naive patients from the same source family (the same network meta-analysis, the same programme's naive trial, or the naive subgroup of the same trial), population naive, on the same endpoint and time point, so that the ratio is like for like. The registered endpoint is preferred; when the source family reports the prior-failure result only on another responder endpoint (ACR20, clinical response), use that endpoint for both rows. Write endpoint in the same words in both rows of a pair, with what differs between the rows in derivation; leave out a pair whose rows cannot share one endpoint and time point. Each row gives B's pathways in pathways. Search (trial registries, PubMed, reviews of resistant or refractory disease) before concluding; return no rows only when your searches found no such comparison.""",
    "events": """Question: events. measure hazard_ratio throughout, on the registered event endpoint (or the closest composite the trial reports, named in endpoint). (a) For every drug approved or Phase 3-positive for the disease with a placebo-controlled outcome trial, its hazard ratio against placebo; population naive when the trial had no background on a specific pathway, otherwise on_background with those pathways in background_pathways (a drug added to background care is still that one drug's effect against placebo). (b) The disease's best stack: a sequence of pathways where position 1 was tested against placebo, and each later position was added to a background that included the pathways of the positions before it, against that background with placebo; mark those rows with stack_position 1, 2, 3, ... Prefer the stack modern guidelines recommend. Use the randomised add-on trials listed in the message where they fit, with their published hazard ratios on this endpoint. When an outcome trial reports only the relative risk of the event, give that and say so in derivation. When the drug arm had no events, so no ratio is estimable, give the risk ratio with 0.5 added to every cell of the 2x2 table and show that arithmetic in derivation. trial_weeks is the median follow-up in weeks.""",
    "rates": """Question: rates. measure rate_ratio throughout: the annualised rate of the registered episode (attacks, relapses, exacerbations, flares) on the drug against placebo, on the registered endpoint or the closest the trial reports (named in endpoint). (a) For every drug approved or Phase 3-positive for the disease with a placebo-controlled trial reporting the rate, its rate ratio against placebo; population naive when the trial had no background on a specific pathway, otherwise on_background with those pathways in background_pathways (a drug added to background care is still that one drug's effect against placebo). (b) The disease's best stack: a sequence of pathways where position 1 was tested against placebo, and each later position was added to a background that included the pathways of the positions before it, against that background with placebo; mark those rows with stack_position 1, 2, 3, ... Prefer the stack modern guidelines recommend. Use the randomised add-on trials listed in the message where they fit. trial_weeks is the treatment period in weeks over which the rate was counted.""",
    "pair": """Question: pair. The risk factor's own response estimates are listed in the message. (a) Take the drug (or class) with the largest one-drug placebo-adjusted share there: the drug that best solves the risk factor. Give its hazard ratio on the outcome disease's event endpoint from its placebo-controlled outcome trial, with trial_weeks and in per_unit the risk-factor change the trial achieved. When that drug has no placebo-controlled outcome trial on the endpoint, give the drug of the same pathway closest to it that has one and say so in derivation; when the pathway has none, give the outcome trial of the next-best drug on the risk-factor list. (b) Any Mendelian randomisation estimate of lifelong genetically lower risk factor (or of variants in the solving drug's target gene) on the outcome: population lifelong_genetic, source_kind mendelian_randomisation, measure odds_ratio (or hazard_ratio when the study reports one), per_unit the change it is scaled to, trial_weeks null; regimen names the genetic exposure, drugs is empty, and pathways is the target gene's pathway or empty for variants across the genome. Give the largest or most cited, at most three.""",
}


def responses_system(pathway_names: list[str]) -> str:
    return f"""You collect published effect estimates of drugs and drug regimens in one disease, for a study of which diseases one drug can solve. The user message names the disease, its registered endpoint and window, and the question to answer.

One drug is one molecule acting through at most 3 pathways: bispecifics, trispecifics and multi-receptor agonists (tirzepatide) count as one drug; co-formulations of separate drugs and regimens of several drugs do not (one_drug false). A pooled class of such molecules is one_drug true. A pathway is a ligand or hormone with its receptors, an intracellular cascade, a cell population a depleting drug removes, or otherwise the target's family.

Background care that every arm receives and that is not a drug of a specific pathway does not count as a drug: methotrexate and other conventional DMARDs, corticosteroids, aminosalicylates, thiopurines, topical therapy, stable conventional therapy, lifestyle advice, and metformin in type 2 diabetes. A drug tested on top of such background against placebo on the same background is tested alone (population naive). Any other background drug (a statin, a renin-angiotensin blocker, an SGLT2 inhibitor, a TNF blocker) is a background pathway.

Sources, in order of preference: the most recent network meta-analysis that covers the drug and reports the endpoint on the estimate's own scale (for a share, the absolute share per arm or the risk difference against placebo; for an event, the hazard ratio); else pooled placebo-controlled Phase 3 trials (a pooled analysis, or the programme's Phase 3 trials pooled by patient numbers); else the largest placebo-controlled Phase 3 trial (trial). Leave out trials that enrolled only biomarker-selected patients. Systemic drugs only for a disease that also has topical treatments: leave out creams, ointments and other topical forms. Read every estimate in patients with the disease as named: leave out trials restricted to a narrower syndrome or subtype that is a disease of its own (Dravet or Lennox-Gastaut syndrome or tuberous sclerosis within epilepsy, diabetic macular oedema within macular oedema), just as biomarker-selected trials are left out. Use the registered endpoint in the registered window; when no source reports it, use the closest responder threshold or time point and name it exactly in endpoint.

Every estimate:
- regimen: the drug, class or regimen as the source names it; drugs: the generic names of its active drugs in lower case (every member for a class); pathways: its pathways, written exactly as in the canonical list below (choose the closest canonical name; never invent one).
- measure share: placebo-adjusted percentage points of patients reaching the endpoint, active share minus placebo share (e.g. 66.3 for 70.9% vs 4.6%), both shares as the source reports them. Never convert a risk ratio or odds ratio into a share: a ratio against a small placebo share is unstable and an assumed placebo rate is not data. When a network meta-analysis reports only ratios, use pooled Phase 3 shares (or the largest Phase 3 trial) instead. ci_low and ci_high only when the source reports the interval of the difference in percentage points, null otherwise.
- measure hazard_ratio: against placebo (or against the background with placebo), with its 95% CI.
- measure rate_ratio: the annualised episode rate on the drug over that on placebo (or on the background with placebo), with its 95% CI; a reported percentage reduction r in the rate is the rate ratio 1 - r/100.
- trial_weeks: the week the share was assessed, or the outcome trial's median follow-up in weeks.
- source_kind, source_name (first author, year, trial or review name), pmid of that source as shown on a page you retrieved (null if not found).
- quote: text copied from a retrieved source that states the numbers used; derivation: the arithmetic from those numbers to estimate (or "as reported").
- sources: URLs from your own web_search results or web_fetch calls that show the numbers, copied character for character as the tool returned them; a PubMed link counts only if a search returned it or you fetched it.

Judge only from pages you retrieved; never fill a number, PMID or URL from memory. Leave out an estimate you could not find on a retrieved page, and one of a drug with no human pathway (an antibiotic acting on gut bacteria). Fields that do not apply to the question are null (failed_pathway, stack_position, pair_key, per_unit) or empty (background_pathways). Return at most 30 estimates.

Canonical pathway names: {"; ".join(pathway_names)}"""


RESPONSE_SCHEMA = {
    "type": "object",
    "properties": {"estimates": {"type": "array", "items": {
        "type": "object",
        "properties": {
            "regimen": {"type": "string"},
            "drugs": {"type": "array", "items": {"type": "string"}},
            "pathways": {"type": "array", "items": {"type": "string"}},
            "one_drug": {"type": "boolean"},
            "endpoint": {"type": "string"},
            "measure": {"type": "string", "enum": list(MEASURES)},
            "population": {"type": "string", "enum": list(POPULATIONS)},
            "failed_pathway": {"type": ["string", "null"]},
            "background_pathways": {"type": "array", "items": {"type": "string"}},
            "stack_position": {"type": ["integer", "null"]},
            "pair_key": {"type": ["string", "null"]},
            "estimate": {"type": "number"},
            "ci_low": {"type": ["number", "null"]},
            "ci_high": {"type": ["number", "null"]},
            "trial_weeks": {"type": ["number", "null"]},
            "per_unit": {"type": ["string", "null"]},
            "source_kind": {"type": "string", "enum": list(SOURCE_KINDS)},
            "source_name": {"type": "string"},
            "pmid": {"type": ["string", "null"]},
            "sources": {"type": "array", "items": {"type": "string"}},
            "quote": {"type": "string"},
            "derivation": {"type": "string"},
        },
        "required": ["regimen", "drugs", "pathways", "one_drug", "endpoint", "measure", "population",
                     "failed_pathway", "background_pathways", "stack_position", "pair_key", "estimate", "ci_low",
                     "ci_high", "trial_weeks", "per_unit", "source_kind", "source_name", "pmid", "sources",
                     "quote", "derivation"],
        "additionalProperties": False}}},
    "required": ["estimates"],
    "additionalProperties": False,
}

# What each question may return: (measures, populations). An events or rates trial in patients who failed an earlier
# pathway (a later line of cancer treatment) is still that drug's effect against its control.
QUESTION_ROWS = {
    "response": ({"share"}, {"naive", "on_background"}),
    "crossover": ({"share"}, {"naive", "prior_failure"}),
    "events": ({"hazard_ratio"}, {"naive", "on_background", "prior_failure"}),
    "rates": ({"rate_ratio"}, {"naive", "on_background", "prior_failure"}),
    "smd": ({"smd"}, {"naive", "on_background"}),
    "smd_crossover": ({"smd"}, {"naive", "prior_failure"}),
    "pair": ({"hazard_ratio", "odds_ratio"}, {"naive", "on_background", "lifelong_genetic"}),
}


SMD_RANGE = 5  # a standardised mean difference beyond it is a misread
CROSSOVER_QUESTIONS = ("crossover", "smd_crossover")  # questions whose rows pair a prior-failure and a naive estimate


def canonical_pathway(name: str, names: dict[str, str]) -> str | None:
    """The canonical spelling of a pathway name (names: lower case -> canonical), None when it is not canonical."""
    return names.get(name.strip().lower())


UNRESOLVED = "pathway not resolved"  # how labelled_drugs() lists a labelled drug with no specific pathway


def targetless(labelled: list[str]) -> bool:
    """Whether none of a disease's labelled drugs (labelled_drugs() lines) has a resolved pathway, so that an estimate
    decision may find nothing to estimate without searching."""
    return bool(labelled) and all(d.endswith(f"({UNRESOLVED})") for d in labelled)


def check_estimates(question: str, out: dict, names: dict[str, str], may_be_empty: bool = False) -> None:
    """Raise when a decision's estimates break the question's rules: sources not retrieved, a pathway not canonical,
    a measure or population the question does not take, a crossover comparison that is not one prior-failure and one
    naive row on one endpoint, or a stack whose positions are not 1..n."""
    retrieved = out.get("retrieved_urls", [])
    if not retrieved and not (may_be_empty and not out["estimates"]):
        raise ValueError("no search returned anything, so no answer either way")
    measures, populations = QUESTION_ROWS[question]
    for e in out["estimates"]:
        name = e["regimen"]
        if not e["sources"] or any(retrieved_source(s, retrieved) is None for s in e["sources"]):
            raise ValueError(f"{name}: no sources, or cites sources it did not retrieve")
        if e["pmid"] is not None and not re.fullmatch(r"\d{6,9}", e["pmid"]):
            raise ValueError(f"{name}: pmid {e['pmid']!r}")
        if (not e["drugs"] or not e["pathways"]) and e["population"] != "lifelong_genetic":
            raise ValueError(f"{name}: no drugs or no pathways")
        unknown = [p for p in e["pathways"] + e["background_pathways"] if canonical_pathway(p, names) is None]
        if unknown:
            raise ValueError(f"{name}: pathways not in the canonical list: {unknown}")
        if e["one_drug"] and len(e["pathways"]) > MAX_PATHWAYS_ONE_DRUG:
            raise ValueError(f"{name}: one drug on {len(e['pathways'])} pathways")
        if e["measure"] not in measures or e["population"] not in populations:
            raise ValueError(f"{name}: {e['measure']} / {e['population']} in question {question}")
        if (e["population"] == "prior_failure") != bool(e["failed_pathway"]):
            raise ValueError(f"{name}: population {e['population']} with failed_pathway {e['failed_pathway']!r}")
        if (e["population"] == "lifelong_genetic") != (e["source_kind"] == "mendelian_randomisation"):
            raise ValueError(f"{name}: population {e['population']} from a {e['source_kind']}")
        if e["measure"] == "share" and not -100 <= e["estimate"] <= 100:
            raise ValueError(f"{name}: share {e['estimate']}")
        if e["measure"] == "smd" and not -SMD_RANGE <= e["estimate"] <= SMD_RANGE:
            raise ValueError(f"{name}: standardised mean difference {e['estimate']}")
        if e["measure"] not in ("share", "smd") and e["estimate"] <= 0:
            raise ValueError(f"{name}: ratio {e['estimate']}")
        if None not in (e["ci_low"], e["ci_high"]) and e["ci_low"] > e["ci_high"]:
            raise ValueError(f"{name}: confidence interval reversed")
        if e["trial_weeks"] is not None and e["trial_weeks"] <= 0:
            raise ValueError(f"{name}: trial_weeks {e['trial_weeks']}")
        if question in CROSSOVER_QUESTIONS and not e["pair_key"]:  # other questions' pair_key is ignored (response_rows)
            raise ValueError(f"{name}: crossover estimate without a pair_key")
        if e["stack_position"] is not None and question not in ("events", "rates"):
            raise ValueError(f"{name}: stack_position in question {question}")
    if question in CROSSOVER_QUESTIONS:
        pairs: dict[str, list[dict]] = {}
        for e in out["estimates"]:
            pairs.setdefault(e["pair_key"], []).append(e)
        for key, rows in pairs.items():
            if sorted(r["population"] for r in rows) != ["naive", "prior_failure"]:
                raise ValueError(f"comparison {key}: {[r['population'] for r in rows]}")
            if len({squash(r["endpoint"]).lower() for r in rows}) != 1:
                raise ValueError(f"comparison {key}: two endpoints")
    positions = sorted(e["stack_position"] for e in out["estimates"] if e["stack_position"] is not None)
    if positions != list(range(1, len(positions) + 1)):
        raise ValueError(f"stack positions {positions}")


# Drugs the labels leave out because no human target carries their effect: they are not target-based drugs, so they
# cannot show what the target-based paradigm solves.
NO_TARGET = ("Leave out drugs with no specific human pathway: gut-acting antibiotics, phosphate and bile-acid "
             "binders, osmotic and lubricant laxatives, mucosal protectants, tear substitutes and lubricants, "
             f"nutrients and amino acids given as such. A labelled drug listed with '{UNRESOLVED}' is one "
             "of these unless a canonical pathway carries its effect.")


def render_responses(p: dict) -> str:
    if p["question"] == "pair":
        listed = "\n".join(f"- {s}" for s in p["risk_estimates"]) or "(none stored)"
        return (f"Risk factor: {p['risk_factor']} ({p['risk_mondo_id']}); its endpoint: {p['risk_endpoint']}\n"
                f"Outcome disease: {p['disease']} ({p['mondo_id']}); event endpoint: {p['endpoint']}\n\n"
                f"Risk factor response estimates (one drug, placebo-adjusted share):\n{listed}\n\n"
                f"{QUESTION_TEXT['pair']}")
    labelled = "\n".join(f"- {d}" for d in p["labelled"]) or "(none listed)"
    text = (f"Disease: {p['disease']} ({p['mondo_id']})\nRegistered endpoint: {p['endpoint']}\n"
            f"Window: {p['weeks']}{' weeks' if p['question'] in ('response', 'crossover') else ''}\n\n"
            f"Drugs with a current FDA label for the disease (their pathways), a starting list, not a limit:\n"
            f"{labelled}\n\n{QUESTION_TEXT[p['question']]}\n\n{NO_TARGET}")
    if p["question"] in ("events", "rates"):
        trials = "\n".join(f"- {t}" for t in p["add_on_trials"]) or "(none)"
        text += f"\n\nRandomised add-on and combination trials found for the disease:\n{trials}"
    return text + (f"\n\n{p['control']}" if "control" in p else "")


RESPONSE_TOOLS = [{"type": "web_search_20260209", "name": "web_search", "max_uses": 30},
                  {"type": "web_fetch_20260209", "name": "web_fetch", "max_uses": 15}]
RESPONSE_METHOD = ("mechanism_response@v4+mean_change_effect@v1+mean_change_crossover@v1+mcid_response@v2"
                   "+response_subgroup@v1")


def responses_task(pathway_names: list[str]) -> llm.Task:
    names = {n.lower(): n for n in pathway_names}
    return llm.Task(name="mechanism_response", prompt_version="v4", schema_version="v2",
                    system=responses_system(pathway_names), schema=RESPONSE_SCHEMA, render=render_responses,
                    subject_type="disease_question",
                    validate=lambda p, out: check_estimates(p["question"], out, names,
                                                            targetless(p.get("labelled", []))),
                    model="claude-opus-5-5", effort="medium", max_tokens=48000, tools=RESPONSE_TOOLS)


def smd_system(pathway_names: list[str]) -> str:
    return f"""You collect published standardised mean differences of drugs against placebo in one disease, for a study of which diseases one drug can solve. The disease's trials report only mean changes on a scale, so its drugs are compared on the standardised mean difference (SMD) of that change, as description.

The user message names the disease, the scale and the window. For every drug approved (US or EU) for the disease, and for drugs positive in Phase 3 for it, give its SMD against placebo on the scale's mean change in the window. One drug is one molecule acting through at most 3 pathways (one_drug true; a pooled class of such molecules too); a regimen of several drugs is one_drug false.

Sources, in order of preference: the most recent network meta-analysis that reports SMDs (Hedges g or Cohen d) of the drugs against placebo (nma); else a pairwise meta-analysis of the drug's placebo-controlled trials (pooled_trials); else the largest placebo-controlled Phase 3 trial reporting an effect size (trial). Where a source pools a class, one row for the class is enough; give separate rows for molecules it separates. Never compute an SMD yourself from means and standard deviations; leave out a drug no retrieved source gives one for. An SMD beyond {SMD_RANGE} in either direction is a source's error in the spread it used, not an effect: leave that value out and take the drug's SMD from the next source in the order. Systemic drugs only for a disease that also has topical treatments, unless only topical drugs are approved. Leave out trials restricted to a narrower syndrome that is a disease of its own, and biomarker-selected trials.

Every estimate:
- measure smd; estimate: the SMD, positive when the drug is better than placebo (flip the sign of a source that reports improvement as a negative difference, and say so in derivation), with its 95% CI in ci_low and ci_high when reported, null otherwise.
- population naive, or on_background when the drug was added to a background drug of a specific pathway (that pathway in background_pathways).
- regimen: the drug, class or regimen as the source names it; drugs: generic names in lower case (every member for a class); pathways: its pathways, written exactly as in the canonical list below (choose the closest canonical name; never invent one).
- endpoint: the scale and time point as the source names them; trial_weeks: the week it was assessed, null if not reported.
- source_kind, source_name (first author, year, review or trial name), pmid of that source as shown on a page you retrieved (null if not found).
- quote: text copied from a retrieved source that states the SMD; derivation: "as reported", or the sign flip.
- sources: URLs from your own web_search results or web_fetch calls that show the number, copied character for character as the tool returned them; a PubMed link counts only if a search returned it or you fetched it.
- failed_pathway, stack_position, pair_key and per_unit are null.

Judge only from pages you retrieved; never fill a number, PMID or URL from memory. Return at most 30 estimates.

Canonical pathway names: {"; ".join(pathway_names)}"""


SMD_SCHEMA = {**RESPONSE_SCHEMA, "properties": {"estimates": {
    **RESPONSE_SCHEMA["properties"]["estimates"],
    "items": {**RESPONSE_SCHEMA["properties"]["estimates"]["items"],
              "properties": {**RESPONSE_SCHEMA["properties"]["estimates"]["items"]["properties"],
                             "measure": {"type": "string", "enum": ["smd"]}}}}}}


def render_smd(p: dict) -> str:
    labelled = "\n".join(f"- {d}" for d in p["labelled"]) or "(none listed)"
    return (f"Disease: {p['disease']} ({p['mondo_id']})\nScale: {p['endpoint']}\nWindow: {p['weeks']} weeks\n\n"
            f"Drugs with a current FDA label for the disease (their pathways), a starting list, not a limit:\n"
            f"{labelled}\n\n{NO_TARGET}" + (f"\n\n{p['control']}" if "control" in p else ""))


def smd_task(pathway_names: list[str]) -> llm.Task:
    names = {n.lower(): n for n in pathway_names}
    return llm.Task(name="mean_change_effect", prompt_version="v1", schema_version="v1",
                    system=smd_system(pathway_names), schema=SMD_SCHEMA, render=render_smd,
                    subject_type="disease_question", validate=lambda p, out: check_estimates("smd", out, names,
                                                                                     targetless(p["labelled"])),
                    model="claude-opus-5-5", effort="medium", max_tokens=32000, tools=RESPONSE_TOOLS)


def smd_crossover_system(pathway_names: list[str]) -> str:
    return f"""You collect published standardised mean differences of drugs against placebo in one disease, in patients who failed an earlier drug and in patients naive to it, for a study of which diseases one drug can solve. The disease's trials report only mean changes on a scale, so its drugs are compared on the standardised mean difference (SMD) of that change.

The user message names the disease, the scale and the window. For every (failed pathway A -> pathway B) comparison you can find, give two rows sharing one pair_key: B's SMD against placebo in patients who failed or were intolerant of a drug of pathway A (an inadequate-responder trial, a prior-treatment subgroup of a placebo-controlled trial, or a network meta-analysis of the prior-failure population), population prior_failure with failed_pathway A; and B's SMD against placebo in patients who had not failed A from the same source family (the same network meta-analysis, the same programme's trial in untreated patients, or the other subgroup of the same trial), population naive, on the same scale and time point, so that the ratio is like for like. Search (trial registries, PubMed, reviews of resistant or refractory disease) before concluding; return no rows only when your searches found no such comparison.

Never compute an SMD yourself from means and standard deviations; use one a retrieved source reports (Hedges g or Cohen d). Leave out trials restricted to a narrower syndrome that is a disease of its own, and biomarker-selected trials.

Every estimate:
- measure smd; estimate: the SMD, positive when the drug is better than placebo (flip the sign of a source that reports improvement as a negative difference, and say so in derivation), with its 95% CI in ci_low and ci_high when reported, null otherwise.
- population prior_failure (failed_pathway: pathway A, written exactly as in the canonical list below) or naive (failed_pathway null); pair_key: a short key shared by the two rows of one comparison.
- regimen: the drug or class as the source names it; drugs: generic names in lower case; pathways: B's pathways, written exactly as in the canonical list below (choose the closest canonical name; never invent one); one_drug true for one molecule acting through at most 3 pathways.
- endpoint: the scale and time point as the source names them; trial_weeks: the week it was assessed, null if not reported.
- source_kind, source_name (first author, year, review or trial name), pmid of that source as shown on a page you retrieved (null if not found).
- quote: text copied from a retrieved source that states the SMD; derivation: "as reported", or the sign flip.
- sources: URLs from your own web_search results or web_fetch calls that show the number, copied character for character as the tool returned them; a PubMed link counts only if a search returned it or you fetched it.
- background_pathways is empty; stack_position and per_unit are null.

Judge only from pages you retrieved; never fill a number, PMID or URL from memory. Return at most 30 estimates.

Canonical pathway names: {"; ".join(pathway_names)}"""


def smd_crossover_task(pathway_names: list[str]) -> llm.Task:
    names = {n.lower(): n for n in pathway_names}
    return llm.Task(name="mean_change_crossover", prompt_version="v1", schema_version="v1",
                    system=smd_crossover_system(pathway_names), schema=SMD_SCHEMA, render=render_smd,
                    subject_type="disease_question",
                    validate=lambda p, out: check_estimates("smd_crossover", out, names,
                                                            targetless(p["labelled"])),
                    model="claude-opus-5-5", effort="medium", max_tokens=32000, tools=RESPONSE_TOOLS)


def arm_sd(n: int, sd: float | None, se: float | None, ci_low: float | None, ci_high: float | None) -> float | None:
    """The standard deviation of an arm's change from what the source reports: the SD itself, else the standard error
    of the arm's mean x sqrt(n), else its 95% confidence interval as sqrt(n) x width / (2 t), t the 0.975 quantile on
    n - 1 degrees of freedom; None when none is given."""
    if sd is not None:
        return sd
    if se is not None:
        return se * math.sqrt(n)
    if ci_low is not None and ci_high is not None:
        return math.sqrt(n) * (ci_high - ci_low) / (2 * float(stats.t.ppf(0.975, max(n - 1, 1))))
    return None


def responder_share(improvement: float, sd: float, mcid: float) -> float:
    """Share of an arm improving by at least mcid when its improvements are normal with mean improvement and SD sd."""
    return float(stats.norm.cdf((improvement - mcid) / sd))


def estimated_share(arm: tuple[float, float], placebo: tuple[float, float], mcid: float) -> float:
    """Placebo-adjusted share reaching the MCID in percentage points, each arm given as (mean improvement, SD)."""
    return 100 * (responder_share(*arm, mcid) - responder_share(*placebo, mcid))


MCID_SYSTEM = """You collect the numbers needed to estimate, in one disease, the share of patients on each drug and on placebo whose improvement on the disease's main scale reaches the minimal clinically important difference, for a study of which diseases one drug can solve. The disease's trials report only mean changes on the scale; the shares are computed from your numbers in code, under a normal approximation. Never compute a share, an SD or a pooled number yourself.

The user message names the disease, the scale and the window.

1. The minimal clinically important difference (MCID) on the scale: the smallest within-patient improvement patients perceive as beneficial (a minimal important change, a meaningful within-patient change threshold, or the responder threshold regulators or consensus groups apply to this scale), not a between-group difference used to power trials. Prefer an anchor-based estimate in this disease and in the age group the trials enrolled (an adult value for adult trials), then a regulatory or consensus threshold, then a distribution-based one. A sponsor's trial-success or responder threshold in a protocol or statistical analysis plan is not an MCID; use it only when no study of the scale gives one, and say so in mcid_source_name. mcid is the size of the improvement, positive, in the units the trials report the mean change in (points, or percent when they report percent change). improvement_is: decrease when a lower score is better, increase when higher is better. mcid_source_name: first author and year as the retrieved page shows them, or the guidance; mcid_quote: text copied from a retrieved source that states it; mcid_sources: URLs. When no retrieved source gives an MCID for the scale, mcid and the source fields are null and estimates is empty.

2. estimates: for every drug approved (US or EU) for the disease, and drugs positive in Phase 3 for it, one estimate at its approved dose from placebo-controlled trials on the scale in the window: the drug arm's and the placebo arm's mean change from baseline, each with the sign the source reports, the number of patients analysed, and the spread of the change: the standard deviation, or else the standard error of the arm's mean, or else the 95% confidence interval of the arm's mean change (only what the source gives; the others null). When the source reports both an observed mean change with its standard deviation and a model-based (least-squares) mean with its standard error, give the observed mean, its standard deviation and the n it was observed in. Both arms from one source. Sources, in order of preference: a network meta-analysis or pooled analysis that reports per-arm means and spreads (nma, pooled_trials); else the largest placebo-controlled Phase 3 trial reporting them (trial), from its paper, its supplement, its ClinicalTrials.gov results or its regulatory review. A multi-drug regimen tested against placebo is one_drug false. Leave out a drug for which no retrieved source gives both arms' mean, spread and n.

Every estimate:
- regimen: the drug, class or regimen as the source names it; drugs: generic names in lower case; pathways: its pathways, written exactly as in the canonical list below (choose the closest canonical name; never invent one).
- population naive, or on_background when the drug was added to a background drug of a specific pathway (that pathway in background_pathways).
- endpoint: the scale and time point as the source names them; trial_weeks: the week it was assessed.
- source_kind, source_name (first author, year, trial or review name), pmid of that source as shown on a page you retrieved (null if not found).
- quote: text copied from a retrieved source that states the arm numbers; derivation: where each number is in the source (table, figure, results section), or "as reported".
- sources: URLs from your own web_search results or web_fetch calls that show the numbers, copied character for character as the tool returned them; a PubMed link counts only if a search returned it or you fetched it.

Systemic drugs only for a disease that also has topical treatments, unless only topical drugs are approved. Leave out trials restricted to a narrower syndrome that is a disease of its own, and biomarker-selected trials. Judge only from pages you retrieved; never fill a number, PMID or URL from memory. Return at most 20 estimates.

Canonical pathway names: {names}"""

ARM_FIELDS = ("mean_change", "n", "sd", "se", "ci_low", "ci_high")
MCID_ESTIMATE = {
    "type": "object",
    "properties": {
        **{k: RESPONSE_SCHEMA["properties"]["estimates"]["items"]["properties"][k] for k in (
            "regimen", "drugs", "pathways", "one_drug", "endpoint", "background_pathways", "trial_weeks",
            "source_kind", "source_name", "pmid", "sources", "quote", "derivation")},
        "population": {"type": "string", "enum": ["naive", "on_background"]},
        **{f"{arm}_{k}": {"type": "integer" if k == "n" else "number"} if k in ("mean_change", "n") else
           {"type": ["number", "null"]} for arm in ("arm", "placebo") for k in ARM_FIELDS},
    },
    "additionalProperties": False,
}
MCID_ESTIMATE["required"] = list(MCID_ESTIMATE["properties"])
MCID_SCHEMA = {
    "type": "object",
    "properties": {
        "mcid": {"type": ["number", "null"]},
        "improvement_is": {"type": "string", "enum": ["decrease", "increase"]},
        "mcid_source_name": {"type": ["string", "null"]},
        "mcid_quote": {"type": ["string", "null"]},
        "mcid_sources": {"type": "array", "items": {"type": "string"}},
        "estimates": {"type": "array", "items": MCID_ESTIMATE},
    },
    "required": ["mcid", "improvement_is", "mcid_source_name", "mcid_quote", "mcid_sources", "estimates"],
    "additionalProperties": False,
}


def estimated_estimates(out: dict) -> list[dict]:
    """An MCID decision's estimates as response estimates (measure share, population as read): the placebo-adjusted
    share reaching the MCID (estimated_share), with the MCID, its source and each arm's improvement, SD and n."""
    sign = -1 if out["improvement_is"] == "decrease" else 1
    rows = []
    for e in out["estimates"]:
        arms = {a: (sign * e[f"{a}_mean_change"], arm_sd(e[f"{a}_n"], *(e[f"{a}_{k}"] for k in ARM_FIELDS[2:])),
                    e[f"{a}_n"]) for a in ("arm", "placebo")}
        share = estimated_share(arms["arm"][:2], arms["placebo"][:2], out["mcid"])
        rows.append({**{k: e[k] for k in MCID_ESTIMATE["properties"] if not k.startswith(("arm_", "placebo_"))},
                     "measure": "share", "estimate": share, "ci_low": None, "ci_high": None, "failed_pathway": None,
                     "stack_position": None, "pair_key": None, "per_unit": None, "mcid": out["mcid"],
                     "mcid_source": f"{out['mcid_source_name']}: {out['mcid_quote']}",
                     "mcid_sources": out["mcid_sources"], "arms": arms})
    return rows


def check_mcid(out: dict, names: dict[str, str], may_be_empty: bool = False) -> None:
    """Raise when an MCID decision breaks its rules: estimates without an MCID, an MCID that is not positive or not
    sourced from a retrieved page, an arm without a positive n and a usable spread, or estimates that break the
    response question's rules (check_estimates)."""
    retrieved = out.get("retrieved_urls", [])
    if out["mcid"] is None:
        if out["estimates"]:
            raise ValueError("estimates without an MCID")
    elif (out["mcid"] <= 0 or not (out["mcid_source_name"] and out["mcid_quote"]) or not out["mcid_sources"]
          or any(retrieved_source(u, retrieved) is None for u in out["mcid_sources"])):
        raise ValueError(f"MCID {out['mcid']} not positive, or without a retrieved source")
    for e in out["estimates"]:
        for a in ("arm", "placebo"):
            if e[f"{a}_n"] < 1:
                raise ValueError(f"{e['regimen']}: {a} n {e[f'{a}_n']}")
            sd = arm_sd(e[f"{a}_n"], *(e[f"{a}_{k}"] for k in ARM_FIELDS[2:]))
            if sd is None or sd <= 0:
                raise ValueError(f"{e['regimen']}: {a} has no usable spread")
    check_estimates("response", {**out, "estimates": estimated_estimates(out)}, names, may_be_empty)


def render_mcid(p: dict) -> str:
    labelled = "\n".join(f"- {d}" for d in p["labelled"]) or "(none listed)"
    return (f"Disease: {p['disease']} ({p['mondo_id']})\nScale: {p['endpoint']}\nWindow: {p['weeks']} weeks\n\n"
            f"Drugs with a current FDA label for the disease (their pathways), a starting list, not a limit:\n"
            f"{labelled}\n\n{NO_TARGET}" + (f"\n\n{p['control']}" if "control" in p else ""))


def mcid_task(pathway_names: list[str]) -> llm.Task:
    names = {n.lower(): n for n in pathway_names}
    return llm.Task(name="mcid_response", prompt_version="v2", schema_version="v1",
                    system=MCID_SYSTEM.format(names="; ".join(pathway_names)), schema=MCID_SCHEMA, render=render_mcid,
                    subject_type="disease_question",
                    validate=lambda p, out: check_mcid(out, names, targetless(p["labelled"])),
                    model="claude-opus-5-5", effort="medium", max_tokens=32000, tools=RESPONSE_TOOLS)


def drug_mechanisms(cur) -> dict[str, set[str]]:
    """Lower-case entity name or alias -> its mechanism keys (atlas membership, and the labelled entity's mechanism)."""
    cur.execute("SELECT DISTINCT entity_id, mechanism_key FROM preclin.atlas_member WHERE mechanism_key IS NOT NULL")
    by_entity: dict[int, set[str]] = {}
    for entity, key in cur.fetchall():
        by_entity.setdefault(entity, set()).add(key)
    for mid, (key, _, _) in mechanism_keys(cur).items():
        by_entity.setdefault(mid, set()).add(key)
    cur.execute("SELECT moiety_id, name, aliases FROM preclin.moiety WHERE moiety_id = ANY(%s)", (list(by_entity),))
    out: dict[str, set[str]] = {}
    for mid, name, aliases in cur.fetchall():
        for n in [name, *(aliases or [])]:
            out.setdefault(n.strip().lower(), set()).update(by_entity[mid])
    return out


def labelled_drugs(cur) -> dict[str, list[str]]:
    """Disease -> 'drug (pathways)' for every entity with a current FDA label indicated for it."""
    pathways = disease_pathways(cur)
    cur.execute(f"""SELECT DISTINCT li.mondo_id, m.moiety_id, m.name FROM preclin.label_indication li
                    JOIN {LABEL_ENTITY} le USING (set_id) JOIN preclin.moiety m USING (moiety_id) ORDER BY 1, 3""")
    out: dict[str, list[str]] = {}
    for mondo, mid, name in cur.fetchall():
        ps = pathways[mondo, mid][1]
        out.setdefault(mondo, []).append(f"{name} ({', '.join(ps) or UNRESOLVED})")
    return out


def add_on_trials(cur) -> dict[str, list[str]]:
    """Disease -> one line per preclin.combination_trial row, for the events question."""
    cur.execute("""SELECT mondo_id, trial_name, two_pathway_arm, one_pathway_arm, added_pathway, comparator_pathways,
                          primary_endpoint, effect_measure, effect, ci_low, ci_high, result
                   FROM preclin.combination_trial ORDER BY 1, 2""")
    out: dict[str, list[str]] = {}
    for mondo, name, two, one, added, base, endpoint, measure, effect, lo, hi, result in cur.fetchall():
        ci = f" ({lo}-{hi})" if lo is not None and hi is not None else ""
        out.setdefault(mondo, []).append(
            f"{name}: {two} vs {one}; adds {added} to {', '.join(base)}; primary {endpoint}; "
            f"{measure} {effect if effect is not None else 'not given'}{ci}; {result}")
    return out


def risk_estimates(rows: list[dict]) -> list[str]:
    """One line per one-drug naive response estimate of a risk factor, largest first."""
    best = sorted((e for e in rows if e["one_drug"] and e["population"] == "naive"), key=lambda e: -e["estimate"])
    return [f"{e['regimen']} ({', '.join(e['pathways'])}): {e['estimate']:g} points, {e['endpoint']} "
            f"[{e['source_name']}]" for e in best]


def response_rows(question: str, mondo: str, risk_mondo: str | None, decision_id: int, out: dict,
                  names: dict[str, str], mechanisms: dict[str, set[str]],
                  subgroup: dict[tuple[int, int], tuple[bool, int]]) -> list[tuple]:
    """Table rows of one decision: pathway names in their canonical spelling, drugs resolved to mechanism keys,
    whether each estimate comes from a subgroup, and for an MCID decision (question mcid, stored as response) whether
    it is estimated with the MCID and the arms it is estimated from."""
    def canon(ps: list[str]) -> list[str]:
        return sorted({names[p.strip().lower()] for p in ps})

    def estimated(e: dict) -> tuple:
        if "arms" not in e:
            return (False, *[None] * 9)
        (ai, asd, an), (pi, psd, pn) = e["arms"]["arm"], e["arms"]["placebo"]
        return (True, e["mcid"], e["mcid_source"], sorted({retrieved_source(u, out["retrieved_urls"])
                                                           for u in e["mcid_sources"]}),
                ai, asd, an, pi, psd, pn)

    stored_as = "response" if question == "mcid" else question
    return [(mondo, stored_as, risk_mondo, e["regimen"], [d.strip().lower() for d in e["drugs"]],
             canon(e["pathways"]), sorted({k for d in e["drugs"] for k in mechanisms.get(d.strip().lower(), ())}),
             e["one_drug"], e["endpoint"], e["measure"], e["population"], e["failed_pathway"],
             canon(e["background_pathways"]), e["stack_position"], e["pair_key"] if question in CROSSOVER_QUESTIONS else None,
             e["estimate"], e["ci_low"],
             e["ci_high"], e["trial_weeks"], e["per_unit"], e["source_kind"], e["source_name"], e["pmid"],
             sorted({retrieved_source(u, out["retrieved_urls"]) for u in e["sources"]}), e["quote"],
             e["derivation"], decision_id, *subgroup[(decision_id, i)], *estimated(e))
            for i, e in enumerate(out["estimates"])]


SUBGROUP_SYSTEM = """You read one published effect estimate recorded for a study of drug response and say whether it comes from a subgroup.

The study takes estimates from a network meta-analysis, pooled trials or a whole trial. An estimate is a subgroup estimate when it is restricted to a subset of the source's randomised or analysed population defined by a patient characteristic: a baseline-therapy subgroup (patients already on an SGLT2 inhibitor), a disease-type or severity subgroup, a region, age or biomarker subgroup, or any post hoc stratum.

One restriction does not count: prior advanced therapy, when the estimate's population is the one the study asks for. An estimate in advanced-therapy-naive (biologic-naive, TNF-naive) patients with population naive, or in patients who failed a named pathway with population prior_failure, is not a subgroup estimate, whether the source reports it as a stratum of a trial or as its own trial. A trial whose whole population is restricted by design (a trial enrolling only patients with HFpEF and obesity, or only ACE-inhibitor-intolerant patients) is a whole trial, not a subgroup. A secondary endpoint or a post hoc endpoint analysed in the whole trial is not a subgroup either."""

SUBGROUP_SCHEMA = {"type": "object", "properties": {"subgroup": {"type": "boolean"}, "reason": {"type": "string"}},
                   "required": ["subgroup", "reason"], "additionalProperties": False}


def render_subgroup(p: dict) -> str:
    return (f"Disease: {p['disease']}\nEstimate population: {p['population']}"
            f"{' (failed ' + p['failed_pathway'] + ')' if p['failed_pathway'] else ''}\nRegimen: {p['regimen']}\n"
            f"Endpoint: {p['endpoint']}\nSource: {p['source_name']} ({p['source_kind']})\nQuote: {p['quote']}\n"
            f"Derivation: {p['derivation']}")


SUBGROUP_TASK = llm.Task(name="response_subgroup", prompt_version="v1", schema_version="v1", system=SUBGROUP_SYSTEM,
                         schema=SUBGROUP_SCHEMA, render=render_subgroup, subject_type="mechanism_response_estimate",
                         model="claude-opus-5-5", effort="low", max_tokens=1500)


def subgroups(decisions: dict[str, tuple[int, dict]], disease: dict[str, str]) -> dict[tuple[int, int], tuple[bool, int]]:
    """(decision id, estimate index) -> (subgroup, decision id of the subgroup call) for every estimate. Each call is
    keyed by the estimate decision's key and the estimate's index, so an estimate a rerun reuses keeps its call."""
    items = {f"{key}#{i}": {"disease": disease[key], **{k: e[k] for k in (
                 "population", "failed_pathway", "regimen", "endpoint", "source_name", "source_kind", "quote",
                 "derivation")}}
             for key, (_, out) in decisions.items() for i, e in enumerate(out["estimates"])}
    run_id = llm.run(SUBGROUP_TASK, items)
    read = {k: (o["subgroup"], i) for k, i, o in llm.decisions(run_id)}
    if missing := set(items) - set(read):
        raise SystemExit(f"run {run_id}: {len(missing)} subgroup decisions failed validation; run again")
    return {(decision_id, i): read[f"{key}#{i}"] for key, (decision_id, out) in decisions.items()
            for i in range(len(out["estimates"]))}


def responses(args) -> None:
    """Collect the published estimates behind the labels for every labelled disease in scope (for a mean_change
    disease, standardised mean differences and shares estimated from per-arm mean changes and the MCID), and with scope all for every risk factor -> outcome pair; replace the
    table (with scope new, the rows of every disease outside the registered 17)."""
    with llm.connect() as conn, conn.cursor() as cur:
        pathway_names = canonical_names(cur)
        control = controls(cur)
        labelled = labelled_drugs(cur)
        trials = add_on_trials(cur)
        mechanisms = drug_mechanisms(cur)
        every_disease = labelled_diseases(cur)
    diseases = in_scope(every_disease, args.diseases)
    names = {n.lower(): n for n in pathway_names}
    task = responses_task(pathway_names)
    effect_task = smd_task(pathway_names)
    crossover_task = smd_crossover_task(pathway_names)
    threshold_task = mcid_task(pathway_names)

    def item(question: str, mondo: str, e: Endpoint) -> dict:
        return {"question": question, "mondo_id": mondo, "disease": e.disease, "endpoint": e.endpoint,
                "weeks": e.weeks, "labelled": labelled.get(mondo, []),
                **({"add_on_trials": trials.get(mondo, [])} if question in ("events", "rates") else {}),
                **({"control": control[mondo]} if mondo in control else {})}

    items = {f"{mondo}|{q}": item(q, mondo, e) for mondo, e in diseases.items() for q in questions(e)}
    run_id = llm.run(task, {k: p for k, p in items.items() if p["question"] not in ("smd", "mcid", "smd_crossover")})
    smd_items = {k: p for k, p in items.items() if p["question"] == "smd"}
    smd_run = llm.run(effect_task, smd_items) if smd_items else None
    smd_crossover_items = {k: p for k, p in items.items() if p["question"] == "smd_crossover"}
    smd_crossover_run = llm.run(crossover_task, smd_crossover_items) if smd_crossover_items else None
    mcid_items = {k: p for k, p in items.items() if p["question"] == "mcid"}
    mcid_run = llm.run(threshold_task, mcid_items) if mcid_items else None
    decided = {key: (decision_id, out) for r in (run_id, smd_run, smd_crossover_run, mcid_run) if r
               for key, decision_id, out in llm.decisions(r)}
    if missing := set(items) - set(decided):  # rows are replaced
        raise SystemExit(f"no valid decision for {sorted(missing)}; run again (decided ones are reused)")
    decided |= {key: (decision_id, {"estimates": estimated_estimates(out), "retrieved_urls": out["retrieved_urls"]})
                for key, (decision_id, out) in decided.items() if items[key]["question"] == "mcid"}

    pair_items = {f"{risk}>{outcome}|pair": {
        "question": "pair", "mondo_id": outcome, "disease": every_disease[outcome].disease,
        "endpoint": every_disease[outcome].endpoint, "risk_mondo_id": risk, "risk_factor": every_disease[risk].disease,
        "risk_endpoint": every_disease[risk].endpoint,
        "risk_estimates": risk_estimates(decided[f"{risk}|response"][1]["estimates"])}
        for risk, outcome in PAIRS} if args.diseases == "all" else {}
    pair_run = llm.run(task, pair_items) if pair_items else None
    paired = {key: (decision_id, out) for key, decision_id, out in llm.decisions(pair_run)} if pair_run else {}
    if missing := set(pair_items) - set(paired):
        raise SystemExit(f"no valid decision for {sorted(missing)}; run again (decided ones are reused)")

    every = {**items, **pair_items}
    flagged = subgroups({**decided, **paired}, {key: p["disease"] for key, p in every.items()})
    rows = [r for key, (decision_id, out) in {**decided, **paired}.items()
            for r in response_rows(every[key]["question"], every[key]["mondo_id"], every[key].get("risk_mondo_id"),
                                   decision_id, out, names, mechanisms, flagged)]
    with llm.connect() as conn, conn.cursor() as cur:
        llm.record_method(cur, RESPONSE_METHOD, "Published estimates behind the single-drug labels", task.system,
                          ["web search", "preclin.mechanism_pathway", "preclin.label_indication",
                           "preclin.combination_trial", "preclin.atlas_member", "preclin.moiety",
                           "preclin.disease_endpoint"],
                          {"task": task.name, "prompt_version": task.prompt_version, "model": task.model,
                           "effort": task.effort, "questions": QUESTION_TEXT, "run": str(run_id),
                           "pair_run": str(pair_run) if pair_run else None, "diseases": args.diseases,
                           "smd_task": effect_task.name, "smd_prompt_version": effect_task.prompt_version,
                           "smd_run": str(smd_run) if smd_run else None,
                           "smd_crossover_task": crossover_task.name,
                           "smd_crossover_prompt_version": crossover_task.prompt_version,
                           "smd_crossover_run": str(smd_crossover_run) if smd_crossover_run else None,
                           "mcid_task": threshold_task.name, "mcid_prompt_version": threshold_task.prompt_version,
                           "mcid_run": str(mcid_run) if mcid_run else None,
                           "subgroup_task": SUBGROUP_TASK.name, "subgroup_prompt": SUBGROUP_SYSTEM})
        cur.execute(f"DELETE FROM preclin.mechanism_response WHERE %s OR ({OUTSIDE_REGISTERED} AND question <> 'pair')",
                    (args.diseases == "all",))
        execute_values(cur, """INSERT INTO preclin.mechanism_response (mondo_id, question, risk_factor_mondo_id,
                                 regimen, drugs, pathways, mechanism_keys, one_drug, endpoint, measure, population,
                                 failed_pathway, background_pathways, stack_position, pair_key, estimate, ci_low,
                                 ci_high, trial_weeks, per_unit, source_kind, source_name, pmid, sources, quote,
                                 derivation, llm_decision_id, subgroup, subgroup_decision_id, estimated, mcid,
                                 mcid_source, mcid_sources, arm_improvement, arm_sd, arm_n, placebo_improvement,
                                 placebo_sd, placebo_n) VALUES %s""", rows)
        conn.commit()
    print(f"run={run_id} smd_run={smd_run} mcid_run={mcid_run} pair_run={pair_run} rows={len(rows)} "
          f"by question={dict(Counter(r[1] for r in rows))} with mechanism keys={sum(bool(r[6]) for r in rows)} "
          f"subgroup={sum(r[27] for r in rows)} estimated={sum(r[29] for r in rows)}")


def main() -> None:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(required=True)
    for name, fn in (("indications", indications), ("pathways", pathways), ("endpoints", endpoints),
                     ("regimens", regimens), ("regimen-summary", regimen_summary), ("combos", combos),
                     ("responses", responses)):
        p = sub.add_parser(name)
        p.set_defaults(fn=fn)
        if fn in (combos, responses):
            p.add_argument("--diseases", choices=("all", "new"), default="all",
                           help="new: only diseases outside the 18 registered by hand, leaving their rows as stored")
    args = ap.parse_args()
    args.fn(args)


if __name__ == "__main__":
    main()
