"""Render the report's two tabs, REPORT.md and REPORT_APPENDIX.md, from report/*.template.md and
the generated outputs.

    python -m report.render

Tables are built from report/output/section*/ CSVs; inline numbers use
{{key}} placeholders resolved against report/output/numbers.json (written by
report.section1, report.section2, report.section3, report.attribution and report.quality). Narrative blocks live
in report/narrative/*.md with the same placeholders.
"""
from __future__ import annotations

import json
import os
import re

import numpy as np
import pandas as pd

from report import bio, frame
from report.evidence_lines import FACTS
from report.section2 import DRUG, LIABILITIES
from report.attribution import SUBCAUSE_LABELS
from report.stop_causes import CAUSE_LABELS

OUT = os.path.join(frame.REPO, "report", "output")
NARRATIVE = os.path.join(frame.REPO, "report", "narrative")
BIO = {"bio.loa": f"{bio.LOA}%", "bio.loa_novel": f"{bio.LOA_NOVEL}%",
       **{f"bio.ph{ph}": f"{v}%" for ph, v in bio.TRANSITIONS.items()},
       **{f"bio.{k}": f"{v}%" for k, v in {**bio.AREA_LOA, **bio.MODALITY_LOA}.items()}}


def pct(x, digits=1):
    return "–" if pd.isna(x) else f"{100 * x:.{digits}f}%"


FORMATS = {"": str, "pct": pct, "pct0": lambda v: pct(v, 0), "int": lambda v: f"{int(v):,}",
           "x2": "{:.2f}".format, "x3": "{:.3f}".format, "p": lambda v: p_value(v),
           "reduction": lambda rr: pct(1 - rr, 0),  # a risk ratio below 1 as the share fewer
           "inverse": lambda share: f"{1 / share:.0f}"}  # a share as "one in N"
def ci(lo, hi, digits=1):
    return "" if pd.isna(lo) else f" ({100 * lo:.{digits}f}–{100 * hi:.{digits}f})"


def table(df: pd.DataFrame) -> str:
    head = "| " + " | ".join(df.columns) + " |\n| " + " | ".join(":----" for _ in df.columns) + " |\n"
    return head + "\n".join("| " + " | ".join(str(v) for v in row) + " |" for row in df.itertuples(index=False))


def transitions_table() -> str:
    df = pd.read_csv(os.path.join(OUT, "section1", "loa_overall.csv")).set_index("label")
    cohorts = {"all programs": "All programs", "programs with a US-sited industry trial in the phase": "Developed in the US"}
    rows = []
    for ph, label in [(1, "Phase 1 → Phase 2"), (2, "Phase 2 → Phase 3"), (3, "Phase 3 → Approval")]:
        row = [label]
        for key in cohorts:
            o = df.loc[key]
            n = int(o[f"ph{ph}_n_advanced"] + o[f"ph{ph}_n_suspended"])
            row.append(f"{pct(o[f'ph{ph}_rate'])}{ci(o[f'ph{ph}_lo'], o[f'ph{ph}_hi'])}, n={n:,}")
        rows.append(row + [f"{bio.TRANSITIONS[ph]:.1f}%"])
    rows.append(["**Phase 1 → Approval (LOA)**"]
                + [f"**{pct(df.at[k, 'loa'])}**{ci(df.at[k, 'loa_lo'], df.at[k, 'loa_hi'])}" for k in cohorts]
                + [f"**{bio.LOA}%** (novel drugs {bio.LOA_NOVEL}%)"])
    return table(pd.DataFrame(rows, columns=["Transition", *[f"{v} (95% CI)" for v in cohorts.values()],
                                             "BIO 2011–2020"]))


def period_table() -> str:
    df = pd.read_csv(os.path.join(OUT, "section1", "loa_by_period.csv"))
    rows = [[r.label.replace("-", "–"), f"{r.n_entities:,}", pct(r.ph1_rate), pct(r.ph2_rate), pct(r.ph3_rate),
             f"{pct(r.loa)}{ci(r.loa_lo, r.loa_hi)}", pct(r.us_ph3_rate), f"{pct(r.us_loa)}{ci(r.us_loa_lo, r.us_loa_hi)}"]
            for r in df.itertuples()]
    return table(pd.DataFrame(rows, columns=["Phase entry", "Entities", "Phase 1 → 2", "Phase 2 → 3", "Phase 3 → approval",
                                             "LOA (95% CI)", "US-developed: Phase 3 → approval", "US-developed: LOA (95% CI)"]))


def year_table() -> str:
    df = pd.read_csv(os.path.join(OUT, "section1", "rates_by_entry_year.csv"))
    rate = df.pivot(index="entry_year", columns="phase", values="rate")
    running = df.pivot(index="entry_year", columns="phase", values="censored_share")
    rows = [[str(y)] + [f"{pct(rate.at[y, ph], 0)} ({pct(running.at[y, ph], 0)})" for ph in (1, 2, 3)] for y in rate.index]
    return table(pd.DataFrame(rows, columns=["Phase entry year", "Phase 1 → 2 (share still running)", "Phase 2 → 3 (share still running)",
                                             "Phase 3 → approval (share still running)"]))


def running_table() -> str:
    from report.section1 import RUNNING_WHY
    df = pd.read_csv(os.path.join(OUT, "section1", "still_running.csv")).set_index("phase")
    rows = [[f"Phase {ph}", f"{int(r.running):,} ({pct(r.running / r.entered, 0)} of entrants)",
             *[f"{int(r[k]):,} ({pct(r[k] / r.running, 0)})" for k in RUNNING_WHY]] for ph, r in df.iterrows()]
    return table(pd.DataFrame(rows, columns=["Phase entered", "Still running", *RUNNING_WHY.values()]))


def failure_definitions_table() -> str:
    """Every cause of a stop and its subcauses, with the definitions the classifiers were given."""
    from pipeline.stop_causes import SUBCAUSE_MEANING
    from report.attribution import SUBCAUSE_LABELS
    from report.stop_causes import BREAKDOWN, CAUSE_LABELS, CAUSE_MEANING, FATE_MEANING, SUBCAUSE_NAMES
    rows = []
    for cause, label in CAUSE_LABELS.items():
        rows.append([f"**{label}**", "", CAUSE_MEANING[cause]])
        if cause == "efficacy":
            rows += [["", short, sentence_case(long.split(": ", 1)[-1])] for long, short in SUBCAUSE_LABELS.values()]
        for sub in BREAKDOWN.get(cause, []):
            meaning = (FATE_MEANING if cause == "unknown" else SUBCAUSE_MEANING)[sub].replace("not_stated", '"not stated"')
            rows.append(["", SUBCAUSE_NAMES[sub], sentence_case(meaning)])
    return table(pd.DataFrame(rows, columns=["Cause", "Subcause", "Definition"]))


def evidence_definitions_table() -> str:
    """Each kind of evidence with facts, by broad category: what counts as having it, and where it comes from."""
    from report.evidence_lines import CATEGORIES, KINDS
    rows = []
    for category, title in CATEGORIES.items():
        rows.append([f"**{title}**", "", ""])
        rows += [[k.label.split(":")[0] + (" (about the drug)" if k.about == "drug" else ""), k.definition, k.source]
                 for k in KINDS.values() if k.category == category and k.column]
    return table(pd.DataFrame(rows, columns=["Evidence", "What counts", "Source and dating"]))


def sensitivity_table() -> str:
    df = pd.read_csv(os.path.join(OUT, "section1", "loa_overall.csv"))
    df = df.assign(**{"Cohort or definition": df.label.map(sentence_case),
                      "Phase 1 → 2": df.ph1_rate.map(pct), "Phase 2 → 3": df.ph2_rate.map(pct), "Phase 3 → approval": df.ph3_rate.map(pct),
                      "LOA (95% CI)": [f"{pct(r.loa)}{ci(r.loa_lo, r.loa_hi)}" for r in df.itertuples()]})
    return table(df.iloc[:, -5:])


STRATUM_NAMES = {"sirna_rnai": "siRNA / RNAi", "car_t": "CAR-T", "mrna": "mRNA (non-vaccine)",
                 "antibody_drug_conjugate": "Antibody–drug conjugate", "other_cell_therapy": "Other cell therapy",
                 "microbiome_or_live_biotherapeutic": "Microbiome or live biotherapeutic",
                 "infectious_disease": "Infectious disease"}


def stratum_name(key: str) -> str:
    return STRATUM_NAMES.get(key, key.replace("_", " ").capitalize())


def sentence_case(text: str) -> str:
    return text[:1].upper() + text[1:]


def stratum_table(csv: str, label: str, ref: dict) -> str:
    df = pd.read_csv(os.path.join(OUT, "section1", csv)).dropna(subset=["loa"])
    df = df.assign(**{label: df.label.map(stratum_name),
                      "All programs, LOA (95% CI)": [f"{pct(r.loa)}{ci(r.loa_lo, r.loa_hi)}" for r in df.itertuples()],
                      "Entities": df.n_entities.map("{:,}".format),
                      "Developed in the US, LOA (95% CI)": [
                          f"{pct(r.us_loa)}{ci(r.us_loa_lo, r.us_loa_hi)}" if pd.notna(getattr(r, "us_loa", np.nan)) else "–"
                          for r in df.itertuples()],
                      "BIO 2011–2020": [f"{ref[k]:.1f}%" if k in ref else "–" for k in df.label]})
    return table(df[[label, "All programs, LOA (95% CI)", "Entities", "Developed in the US, LOA (95% CI)",
                     "BIO 2011–2020"]])


def failure_table() -> str:
    df = pd.read_csv(os.path.join(OUT, "section1", "failure_modes_by_phase.csv")).set_index("reason")
    share = df.div(df.sum(axis=0), axis=1)
    out = pd.DataFrame({f"Phase {c}": [f"{pct(share.at[r, c], 0)} ({int(df.at[r, c]):,})" for r in df.index]
                        for c in df.columns}, index=df.index).reset_index().rename(columns={"reason": "Reason"})
    return table(out)


def attribution_table() -> str:
    n = json.load(open(os.path.join(OUT, "attribution", "numbers.json")))
    cols = {"Phase 2": n["by_phase"]["2"], "Phase 3": n["by_phase"]["3"], "Phase 2 and 3": n["phase23"],
            "Outside oncology": n["outside_oncology"]}
    rows = [[label] + [f"{pct(c['subcauses'][g]['share'], 0)} ({int(c['subcauses'][g]['n']):,})" for c in cols.values()]
            for g, (label, _) in SUBCAUSE_LABELS.items()]
    rows.append(["**Not engaged, of failures whose mechanism was tested**"]
                + [f"**{pct(c['testable']['not_engaged_share'], 0)}**{ci(c['testable']['lo'], c['testable']['hi'], 0)}"
                   for c in cols.values()])
    rows.append(["Programs (entities)"] + [f"{c['programs']:,} ({c['entities']:,})" for c in cols.values()])
    return table(pd.DataFrame(rows, columns=["What the evidence shows"] + list(cols)))


def stop_cause_table() -> str:
    n = json.load(open(os.path.join(OUT, "stop_causes", "numbers.json")))
    rows = [[name] + [f"{pct(n[k][c]['share'], 0)} ({n[k][c]['n']:,})" for k in ("recorded", "evidence", "likely")]
            for c, name in CAUSE_LABELS.items()]
    return table(pd.DataFrame(rows, columns=["Cause of the stop", "As registered", "After tracing: sourced",
                                             "After tracing: sourced or likely"]))


GROUP_NAMES = {"not_causal": "Target not causal", "causal": "Target causal", "unclear": "Unclear"}
# The failure modes under a group that holds more than one, named with their group
SUBCATEGORY_NAMES = {"drug_fell_short": "Causal: drug fell short", "wrong_patients": "Causal: wrong patients",
                     "wrong_time": "Causal: wrong time", "trial_could_not_answer": "Unclear: trial couldn't answer",
                     "unresolved": "Unclear: unresolved"}


def engaged_area_table(detail: bool = False) -> str:
    """Engaged-without-benefit stops in each disease area, largest area first, by top-level group, or with detail by
    failure mode."""
    n = json.load(open(os.path.join(OUT, "stop_causes", "numbers.json")))["drilldown"]
    areas = sorted(n["engaged_by_area"].items(), key=lambda kv: -kv[1]["stops"])
    whole = {**n["engaged"], "groups": {g: n["engaged_groups"][g] for g in GROUP_NAMES}}
    names = {"not_causal": GROUP_NAMES["not_causal"], **SUBCATEGORY_NAMES} if detail else GROUP_NAMES
    rows = [[sentence_case(a.replace("_", " ")), f"{g['stops']:,}"]
            + [pct((g if detail else g["groups"])[m]["share"], 0) for m in names]
            for a, g in [("all areas", whole), *areas]]
    return table(pd.DataFrame(rows, columns=["Disease area", "Stops", *names.values()]))


ENGAGED_EVIDENCE_ROWS = {"tier_rare_only": "Human genetics, rare variants", "tier_common_only": "Human genetics, GWAS only",
                         "somatic_concordant": "Tumour mutation matching the drug",
                         "expression": "Diseased tissue: RNA level differs",
                         "mouse_genetics": "Mouse genetics resembling the disease",
                         "area_measured": "Binding to the target measured",
                         "lit_animal_disease": "Animal model pharmacology (today the program's own drug)",
                         "validated_at_entry": "A drug on the target approved for this disease (validated)",
                         "approved_other_disease": "A drug on the target approved for another disease"}


def engaged_disease_table() -> str:
    """Engaged-without-benefit stops for every disease with at least MIN_DISEASE_STOPS of them, by top-level group and
    then by failure mode."""
    t = pd.read_csv(os.path.join(OUT, "stop_causes", "engaged_by_disease.csv"))
    t = t[t.stops >= MIN_DISEASE_STOPS]
    rows = [[sentence_case(str(r.disease)), sentence_case(r.area.replace("_", " ")), f"{r.stops:,}"]
            + [pct(getattr(r, f"group_{g}") / r.stops, 0) for g in GROUP_NAMES]
            + [pct(getattr(r, m) / r.stops, 0) for m in SUBCATEGORY_NAMES] for r in t.itertuples()]
    return table(pd.DataFrame(rows, columns=["Disease", "Area", "Stops", *GROUP_NAMES.values(),
                                             *SUBCATEGORY_NAMES.values()]))


MIN_DISEASE_STOPS = 10


def engaged_evidence_table() -> str:
    """Risk ratio per phase entry of each failure mode with each evidence line against without it, Phase 1-3 entries
    (report.failure_modes, all entries)."""
    t = pd.read_csv(os.path.join(OUT, "failure_modes", "modes_all.csv")).drop_duplicates("column").set_index("column")
    cell = lambda r, c: ("not testable" if pd.isna(r.get(f"{c}_rr")) else  # noqa: E731
                         ("**" if r[f"{c}_lo"] > 1 or r[f"{c}_hi"] < 1 else "")
                         + f"{r[f'{c}_rr']:.2f} ({r[f'{c}_lo']:.2f}–{r[f'{c}_hi']:.2f})"
                         + ("**" if r[f"{c}_lo"] > 1 or r[f"{c}_hi"] < 1 else ""))
    cols = {"stop_not_reached": "Target never reached", "mode_not_causal": "Target not causal",
            "mode_wrong_patients": "Wrong patients", "mode_drug_fell_short": "Drug fell short"}
    rows = [[f"{name} ({int(t.loc[k, 'exposed']):,})"] + [cell(t.loc[k], c) for c in cols]
            for k, name in ENGAGED_EVIDENCE_ROWS.items() if k in t.index]
    return table(pd.DataFrame(rows, columns=["Evidence before entry (entries)", *cols.values()]))


def attribution_sensitivity_table() -> str:
    df = pd.read_csv(os.path.join(OUT, "attribution", "sensitivity.csv"))
    out = pd.DataFrame({"Variant": df.variant.map(sentence_case), "Programs": df.programs.map("{:,}".format),
                        "Mechanism tested": df.testable.map("{:,}".format),
                        "Not engaged, of tested (95% CI)": [pct(v, 0) + ci(lo, hi, 0) for v, lo, hi
                                                            in zip(df.not_engaged_of_testable, df.lo, df.hi)],
                        "No engagement data": df.no_engagement_data.map(lambda v: pct(v, 0))})
    return table(out)


GROUPS = [("**Safety risk of the target** (not specific to the disease)", LIABILITIES),
          ("**The molecule** (assays of the drug itself, not evidence for the disease)", DRUG)]


def evidence_groups(df: pd.DataFrame, features: pd.Series) -> pd.DataFrame:
    """`df` with the disease-evidence rows first, then each group of GROUPS (by `features`) under its divider row."""
    grouped = [features.isin(members).to_numpy() for _, members in GROUPS]
    parts = [df[~np.logical_or.reduce(grouped)]]
    for (title, _), rows in zip(GROUPS, grouped):
        if rows.any():
            parts += [pd.DataFrame([[title] + [""] * (df.shape[1] - 1)], columns=df.columns), df[rows]]
    return pd.concat(parts, ignore_index=True)


def rs_table() -> str:
    df = pd.read_csv(os.path.join(OUT, "section2", "relative_success.csv")).dropna(subset=["rs"]).sort_values("rs", ascending=False)
    df = df.assign(**{"Evidence line": df.label,
                      "Programs with it": df.n_with.map("{:,}".format),
                      "LOA with / without": [f"{pct(a)} / {pct(b)}" for a, b in zip(df.loa_with, df.loa_without)],
                      "Relative success (95% CI)": [f"{r:.2f} ({lo:.2f}–{hi:.2f})"
                                                    for r, lo, hi in zip(df.rs, df.rs_lo, df.rs_hi)]})
    return table(evidence_groups(df.iloc[:, -4:], df.feature))


def ratio_cell(r, prefix: str) -> str:
    """'1.23 (1.01–1.50)' for one estimate of a lines.csv row; '–' when not estimated."""
    v = r.get(f"{prefix}_rr")
    return "–" if v is None or pd.isna(v) else f"{v:.2f} ({r[f'{prefix}_lo']:.2f}–{r[f'{prefix}_hi']:.2f})"


def kinds_table() -> str:
    """Every line of the evidence structure on US-developed programs, by broad category: each kind of evidence, the
    values of its facts, and the lines derived from them."""
    from report.evidence_lines import CATEGORIES
    df = pd.read_csv(os.path.join(OUT, "evidence_analysis", "lines.csv"))
    out = []
    for category, title in [*CATEGORIES.items(), ("adjustment", "Adjustment")]:
        out.append([f"**{title}**", "", "", "", "", "", ""])
        for r in df[df.category.eq(category)].to_dict("records"):
            literature = isinstance(r.get("status"), str) and r["status"] != ""  # read from the published literature
            name = ("" if r["level"] in ("kind", "adjustment") else "· ") + r["label"] \
                + {"hindsight": " (hindsight)", "exploratory": " (exploratory)", "derived": " (derived)"}.get(
                    r["level"], "") + (" (exploratory)" if literature and r["level"] != "exploratory" else "")
            exposed = f"{int(r['exposed']):,} / {int(r['eligible']):,}"
            if not r["estimated"]:
                out.append([name, exposed, f"{int(r['targets']):,}", "Too rare to estimate", "–", "–", "–"])
                continue
            stop = ratio_cell(r, "safety_stop") + " (safety)" if category == "safety" \
                else ratio_cell(r, "efficacy_stop") if "efficacy_stop_rr" in r else "–"
            out.append([name, exposed, f"{int(r['targets']):,}",
                         f"{r['rs_rs']:.2f} ({r['rs_rs_lo']:.2f}–{r['rs_rs_hi']:.2f})" if pd.notna(r.get("rs_rs")) else "–",
                         ratio_cell(r, "s4"), ratio_cell(r, "s4_biomarker"), stop])
    return table(pd.DataFrame(out, columns=[
        "Evidence", "Entries with it / known", "Targets", "Relative success to approval (95% CI)",
        "Advancing from Phase 2, adjusted RR", "Same, biomarker enrolment held fixed", "Stop, adjusted RR"]))


def amendment_hypotheses_table() -> str:
    a = json.load(open(os.path.join(OUT, "evidence_analysis", "numbers.json")))
    rows = [("N1", "Small molecules measured on the primary target and an off-target: at least 10-fold selective "
                   "raises advancing from Phase 2", a["N1"], a["holm"].get("N1")),
            ("N2", "Small molecules: at most one Rule-of-5 violation raises advancing", a["N2"]["drug_like"],
             a["holm"].get("N2")),
            ("N2", "Neurology and psychiatry: brain-penetrant properties raise advancing", a["N2"]["brain_penetrant"],
             a["holm"].get("N2")),
            ("N3", "Outside oncology, small molecules: potency of 100 nM or better raises advancing, human genetics "
                   "and drug-likeness held fixed", a["N3"], a["holm"].get("N3"))]
    out = [[h, text, f"{int(r['n']):,} ({int(r['n_targets']):,} targets)" if r.get("n") is not None else "–",
            rr_ci(r), p_value(r.get("p")), p_value(hp),
            "supported" if hp is not None and hp < 0.05 else "not supported"] for h, text, r, hp in rows]
    return table(pd.DataFrame(out, columns=["Hypothesis", "Claim", "Exposed entries", "Risk ratio (95% CI)", "p",
                                            "Holm p", "Result"]))


def chembl_match_table() -> str:
    df = pd.read_csv(os.path.join(OUT, "section2", "chembl_match_by_modality.csv"))
    out = pd.DataFrame({"Modality": df.modality.map(stratum_name),
                        "Entities": df.iloc[:, 1:].sum(axis=1).map("{:,}".format),
                        "By a ChEMBL id of one of its names": df.drug_chembl_id.map("{:,}".format),
                        "By its UNII structure (InChIKey)": df.inchikey.map("{:,}".format),
                        "By a registered UNII name": df["name"].map("{:,}".format),
                        "Not matched": df.unmatched.map("{:,}".format)})
    return table(out)


def prediction_table() -> str:
    df = pd.read_csv(os.path.join(OUT, "section2", "prediction_metrics.csv"))
    splits = {"grouped_cv": "Held-out target sets", "temporal": "Temporal (later entrants held out)"}
    features = {"covariates": "Area, modality, novelty, year", "covariates+evidence": "… plus all evidence lines",
                "evidence": "Evidence lines only"}
    df = df.assign(**{"Validation": df.split.map(splits), "Features": df.features.map(features),
                      "AUC (95% CI)": [f"{a:.3f} ({lo:.3f}–{hi:.3f})" for a, lo, hi in zip(df.auc, df.auc_lo, df.auc_hi)],
                      "PR-AUC (base rate)": [f"{a:.3f} ({b:.3f})" for a, b in zip(df.pr_auc, df.base_rate)],
                      "Programs (approved)": [f"{n:,} ({p:,})" for n, p in zip(df.n, df.n_positive)]})
    return table(df.iloc[:, -5:])


def dose_table() -> str:
    df = pd.read_csv(os.path.join(OUT, "section2", "genetic_strength.csv"))
    names = dict(FACTS["genetic_strength"].values)
    df = df.assign(**{"Human genetic support before entry": df.band.map(names),
                      "Programs": df.n_programs.map("{:,}".format), "Targets": df.n_targets.map("{:,}".format),
                      "LOA (95% CI)": [f"{pct(r.loa)}{ci(r.loa_lo, r.loa_hi)}" for r in df.itertuples()]})
    return table(df.iloc[:, -4:])


def joint_table() -> str:
    df = pd.read_csv(os.path.join(OUT, "section2", "joint_rr_by_phase.csv"))
    rs = pd.read_csv(os.path.join(OUT, "section2", "relative_success.csv"))
    labels, order = rs.set_index("feature").label, {f: i for i, f in enumerate(rs.feature)}
    df["cell"] = [f"{r:.2f} ({lo:.2f}–{hi:.2f})" for r, lo, hi in zip(df.rr, df.rr_lo, df.rr_hi)]
    wide = df.pivot(index="feature", columns="phase", values="cell").fillna("–")
    wide = wide.loc[sorted(wide.index, key=lambda f: order.get(f, 99))]
    wide.columns = [{1: "Phase 1 → 2", 2: "Phase 2 → 3", 3: "Phase 3 → approval"}[c] for c in wide.columns]
    wide.insert(0, "Evidence", [labels.get(f, f) for f in wide.index])
    return table(evidence_groups(wide.reset_index(drop=True), pd.Series(wide.index)))


def area_rs_table() -> str:
    """Relative success of each evidence line within each disease-area group, beside the
    p-value for whether its Phase 2 effect differs between groups."""
    df = pd.read_csv(os.path.join(OUT, "section2", "relative_success_by_area.csv"))
    tests = pd.read_csv(os.path.join(OUT, "section2", "area_interaction_tests.csv")).set_index("feature")
    df["cell"] = [("–" if pd.isna(r.rs) else f"{r.rs:.2f} ({r.rs_lo:.2f}–{r.rs_hi:.2f})") + f", n={r.n_with:,}"
                  for r in df.itertuples()]
    order = df.groupby("group_label").n_without.max().sort_values(ascending=False).index
    wide = df.pivot(index="feature", columns="group_label", values="cell")[order]
    wide = wide.loc[[f for f in df.feature.drop_duplicates() if f in wide.index]]
    wide.insert(0, "Evidence line", df.drop_duplicates("feature").set_index("feature").label[wide.index])
    wide["Differs between groups, Phase 2 (p)"] = [
        "–" if pd.isna(tests.at[f, "p"]) else f"{tests.at[f, 'p']:.2f} ({int(tests.at[f, 'groups'])} groups)"
        for f in wide.index]
    return table(wide.reset_index(drop=True))


def ablation_table() -> str:
    df = pd.read_csv(os.path.join(OUT, "section2", "prediction_ablation.csv")).sort_values("auc_drop", ascending=False)
    df = df.assign(**{"Evidence removed": df.label,
                      "AUC change (95% CI)": [f"{-d:+.3f} ({-hi:+.3f} to {-lo:+.3f})"
                                              for d, lo, hi in zip(df.auc_drop, df.drop_lo, df.drop_hi)]})
    return table(df.iloc[:, -2:])


QUALITY_ROWS = [
    ("label_audit", "indication_mondo", "Condition → MONDO disease"),
    ("label_audit", "drug_moiety", "Intervention name → molecular entities"),
    ("label_audit", "fda_application_moiety", "FDA application → molecular entities"),
    ("label_audit", "fda_letter_approved_uses", "Approval letter → approved uses"),
    ("label_audit", "fda_supplement_document_approved_uses", "Supplement label or review → approved uses (no letter)"),
    ("outcome_audit", "stop_reason", "Trial stop reason"),
    ("outcome_audit", "primary_endpoint", "Primary endpoint met / not met (posted results)"),
    ("publication_audit", "primary_endpoint", "Primary endpoint met / not met (results papers)"),
    ("approval_audit", "yes_dated.approved", "Approval (sampled as approved, dated from 2008)"),
    ("approval_audit", "yes_dated.date", "Approval date (sampled as approved, dated from 2008)"),
    ("approval_audit", "yes_before_letters.approved", "Approval (sampled as approved before 2008)"),
    ("approval_audit", "no_entity_appr.approved", "Approval (sampled as not approved, Phase 2+ programs)"),
    ("approval_audit", "uncertain.approved", "Approval (sampled as uncertain)"),
]


def quality_table() -> str:
    q = json.load(open(os.path.join(OUT, "quality", "numbers.json")))
    rows = []
    for group, key, label in QUALITY_ROWS:
        r = q.get(group, {}).get(key)
        if r:
            rows.append([label, f"{r['n']:,}", f"{pct(r['accuracy'], 0)} ({pct(r['lo'], 0)}–{pct(r['hi'], 0)})",
                         str(r["wrong"])])
    return table(pd.DataFrame(rows, columns=["Label", "Audited", "Agreement (95% CI)", "Wrong"]))


def rr_ci(r, ratio="rr") -> str:
    """'1.23 (1.01–1.50)' from a dict or row with the ratio, lo and hi; '–' when not estimated."""
    v = r.get(ratio)
    return "–" if v is None or pd.isna(v) else f"{v:.2f} ({r.get('lo'):.2f}–{r.get('hi'):.2f})"


def p_value(p) -> str:
    return "–" if p is None or pd.isna(p) else "< 0.001" if p < 0.001 else f"{p:.3f}"


def s3_hypotheses_table() -> str:
    n = json.load(open(os.path.join(OUT, "section3", "numbers.json")))
    h4 = n["h4"]["fdaaa"]["interaction_per_step"]
    rows = [
        ("H1", "Outside oncology: genetics for the disease vs no germline genetics on the target, advancing "
               "within 4 years of Phase 2", "risk ratio", rr_ci(n["h1"]["g3"]), n["h1"]["g3"].get("p")),
        ("H2", "Same target in different diseases: genetics for the disease vs not (conditional logit)", "odds ratio", rr_ci(n["h2"], "or"),
         n["h2"].get("p")),
        ("H3", "Direction of genetic effect vs drug action (Open Targets direction fields): discordant < undirected < "
               "concordant", "risk ratio per step", rr_ci(n["h3"]["trend"]), n["h3"]["trend"].get("p")),
        ("H4", "Trials outside oncology: how the effect of genetics on missing the primary endpoint changes "
               "per step from proximal to distal endpoints (registry-posted results, FDAAA era)", "ratio of risk ratios", rr_ci(h4), h4.get("p")),
        ("H5", "Genetics for the disease lowers efficacy failure more than business or operational failure (Phases 2 and 3)",
         "ratio of risk ratios", rr_ci(n["h5"]["ratio_f_bizops_vs_f_efficacy"]),
         n["h5"]["ratio_f_bizops_vs_f_efficacy"].get("p")),
        ("H6", "Outside oncology, the target's safety risk raises safety failure, and more than efficacy failure (Phases "
               "1–3; intersection-union test)", "risk ratio, safety failure", rr_ci(n["h6"]["safety"]), n["h6"]["p"]),
        ("H7", "Oncology: a gene recurrently mutated in the cancer whose mutation matches the drug, advancing within 4 years of Phase 2",
         "risk ratio", rr_ci(n["h7"]), n["h7"].get("p")),
    ]
    out = [[text, measure, est, p_value(p), p_value(n["holm"].get(h)),
            "supported" if n["holm"].get(h, 1) < 0.05 else "not supported"] for h, text, measure, est, p in rows]
    return table(pd.DataFrame(out, columns=["Hypothesis", "Measure", "Estimate (95% CI)", "p", "Holm p", "Result"]))


# Evidence-map rows shown in the table and the figure: section3.MAP_FEATURES without the families no program had
# before entry (burden, IMPC, CRISPR) and the union of the three liability rows.
S3_MAP_ROWS = ["g3", "gwas", "gwas_strong", "gwas_mid", "gwas_weak", "mendelian", "mendelian_strong",
               "somatic", "somatic_concordant", "mgi", "mgi_strong", "expression", "reactome", "b1", "precedent",
               "pan_essential", "constrained", "ko_lethal"]


def s3_map_table() -> str:
    df = pd.read_csv(os.path.join(OUT, "section3", "evidence_map.csv"))
    c2, com, onc = (df[df.scope == s].set_index("feature") for s in ("C2", "C2 COM", "C2 ONC"))
    rows = []
    for f in S3_MAP_ROWS:
        r = c2.loc[f]
        rows.append([r.label, f"{int(r.n):,} ({int(r.n_targets):,})", f"{pct(r.ppv, 0)} / {pct(r.rate_without, 0)}",
                     pct(r.coverage, 0), rr_ci(r), rr_ci(com.loc[f]), rr_ci(onc.loc[f])])
    cols = ["Evidence for the disease, known before Phase 2", "Programs (targets)", "Advanced: with / without",
            "Share of all that advanced", "Risk ratio, all (95% CI)", "Risk ratio, non-oncology",
            "Risk ratio, oncology"]
    df = pd.DataFrame(rows, columns=cols)
    groups = {"b1": "**Earlier drugs on the same target**",
              "pan_essential": "**Safety risk of the target** (not specific to the disease)"}
    out = []
    for f, row in zip(S3_MAP_ROWS, df.values.tolist()):
        if f in groups:
            out.append([groups[f]] + [""] * (len(cols) - 1))
        out.append(row)
    return table(pd.DataFrame(out, columns=cols))


S3_ENDPOINTS = {"B1_target_engagement": "Target engagement", "B2_exploratory_biomarker": "Exploratory biomarker",
                "B3_regulatory_surrogate": "Regulatory surrogate (LDL-C, HbA1c, viral load…)",
                "B4_objective_physiological": "Objective physiology (6MWD, visual acuity, weight…)",
                "B5_clinician_scale": "Clinician-rated scale or responder index",
                "B6_patient_reported": "Patient-reported outcome",
                "B7_disease_events": "Disease events (relapses, exacerbations…)",
                "B8_hard_outcome": "Hard outcome (death, MI, stroke…)", "O1_tumor_response": "Tumour response",
                "O2_progression_free": "Progression-free survival", "O3_overall_survival": "Overall survival"}


def s3_endpoint_table() -> str:
    df = pd.read_csv(os.path.join(OUT, "section3", "endpoint_classes.csv"))
    a, f = (df[df.scope == s].set_index("endpoint_class") for s in ("all", "fdaaa"))
    rows = []
    for c, name in S3_ENDPOINTS.items():
        if c not in a.index:
            continue
        r = a.loc[c]
        rows.append([name, f"{int(r.n_cohort):,}", pct(r.not_met, 0), f"{int(r.n):,}",
                     f"{pct(r.ppv, 0)} / {pct(r.rate_without, 0)}", rr_ci(r),
                     rr_ci(f.loc[c]) if c in f.index else "–"])
    return table(pd.DataFrame(rows, columns=["Class of the governing primary endpoint", "Trials", "Missed primary endpoint",
                                             "Trials with genetics for the disease", "Missed: with / without genetics",
                                             "Risk ratio of a miss, all readable trials (95% CI)",
                                             "Risk ratio, registry-posted results (FDAAA era)"]))


REGIME_NAMES = {"all": "All", "COM": "Non-oncology", "ONC": "Oncology", "DD": "Hereditary"}


def s3_types() -> tuple[pd.DataFrame, pd.DataFrame]:
    return (pd.read_csv(os.path.join(OUT, "section3", "evidence_types.csv")),
            pd.read_csv(os.path.join(OUT, "section3", "refinements.csv")))


def holm_cell(p) -> str:
    return "–" if pd.isna(p) else p_value(p)


def s3_types_table() -> str:
    types, _ = s3_types()
    rows = []
    for _, r in types.iterrows():
        if r.type == "benchmark":
            rows.append(["**Benchmark** (clinical precedent, not preclinical evidence)", "", "", "", "", ""])
        tested = pd.notna(r.rr)
        rows.append([r.label, REGIME_NAMES[r.regime], f"{int(r.n):,} ({int(r.n_targets):,})",
                     f"{pct(r.ppv, 0)} / {pct(r.rate_without, 0)}",
                     rr_ci(r) if tested else f"too few programs ({int(r.n)}) to test",
                     "–" if r.type == "benchmark" else holm_cell(r.holm_p)])
    return table(pd.DataFrame(rows, columns=["Evidence before Phase 2", "Applies to", "With it (targets)",
                                             "Advanced: with / without", "Adjusted risk ratio (95% CI)",
                                             "Holm-corrected p"]))


def s3_refinements_table() -> str:
    types, refined = s3_types()
    parent = types.set_index("type").label
    rows = []
    for _, r in refined.iterrows():
        rows.append([r.label + ("" if r.registered else " (added after the plan)"), parent[r.parent],
                     f"{int(r.n):,} of {int(r.n_cohort):,}", f"{pct(r.ppv, 0)} / {pct(r.rate_without, 0)}",
                     rr_ci(r) if pd.notna(r.rr) else "too few to test", holm_cell(r.holm_p)])
    return table(pd.DataFrame(rows, columns=["More specific version", "Within programs with", "Programs",
                                             "Advanced: with / rest of the type", "Adjusted risk ratio (95% CI)",
                                             "Holm-corrected p"]))


def s3_rules() -> pd.DataFrame:
    return pd.read_csv(os.path.join(OUT, "section3", "rules.csv")).set_index("rule", drop=False)


def rule_name(r) -> str:
    """A rule as the report names it: its description, marked when it was added after the plan."""
    return f"{r.label}{'' if r.registered else ' (added after the plan)'}"


def s3_rules_table() -> str:
    rows = []
    for r in s3_rules().itertuples():
        def split(name):
            v = getattr(r, f"{name}_rr")
            if pd.isna(v) or v == 0:
                return "–" if pd.isna(v) else "none advanced"
            return f"{v:.2f} ({getattr(r, f'{name}_lo90'):.2f}–{getattr(r, f'{name}_hi90'):.2f})"
        rows.append([rule_name(r), REGIME_NAMES[r.regime],
                     f"{int(r.n):,} ({int(r.n_targets):,})", pct(r.ppv, 0) if r.n else "–",
                     pct(r.coverage, 0), "–" if pd.isna(r.adj_rr) else f"{r.adj_rr:.2f} ({r.adj_lo:.2f}–{r.adj_hi:.2f})",
                     split("discovery"), split("confirmation"),
                     "**predictive**" if r.predictive else ("not testable" if r.n == 0 else "no")])
    return table(pd.DataFrame(rows, columns=["Rule applied at Phase 2 entry", "Regime", "Programs (targets)",
                                             "Advanced", "Share of all that advanced", "Adjusted risk ratio (95% CI)",
                                             "Risk ratio, discovery targets (90% CI)",
                                             "Risk ratio, held-out targets (90% CI)", "Meets the bar"]))


# The O1 test (report.target_origin) and each of its registered sensitivities, then the descriptive outcomes
TARGET_ORIGIN_ANALYSES = {
    "primary": ("As registered", "registered"),
    "unclear_as_exposed": ("Unclear origins added to the biomarker or tissue group", "registered"),
    "unclear_as_reference": ("Unclear origins added to the human genetics group", "registered"),
    "unsettled_as_exposed": ("Unclear, disputed and unanswered origins added to the biomarker or tissue group",
                             "registered"),
    "unsettled_as_reference": ("Unclear, disputed and unanswered origins added to the human genetics group",
                               "registered"),
    "phase2": ("Phase 2 entries only", "registered"),
    "any_date": ("Labels from sources of any date, including those dated in or after the entry year", "registered"),
    "descriptive_not_causal_by_verdict": ("Outcome: the stop's own sources call the target not causal", "descriptive"),
    "descriptive_target_never_worked_here": ("Outcome: the target never worked in this disease, whatever the failure "
                                             "mode", "descriptive")}


def target_origin_tests_table() -> str:
    """Risk ratio (95% CI) of each target-origin contrast in each analysis, with the O1 groups' entries and events."""
    t = pd.read_csv(os.path.join(OUT, "target_origin", "tests.csv"))
    cell = lambda r: "not testable" if pd.isna(r.rr) else f"{r.rr:.2f} ({r.lo:.2f}–{r.hi:.2f})"  # noqa: E731
    rows = []
    for key, (name, kind) in TARGET_ORIGIN_ANALYSES.items():
        a = t[t.analysis.eq(key)].set_index("contrast")
        o1 = a.loc["o1"]
        rows.append([name, kind, f"{int(o1.exposed_events):,} of {int(o1.exposed_entries):,}",
                     f"{int(o1.reference_events):,} of {int(o1.reference_entries):,}", cell(o1),
                     cell(a.loc["observational_biomarker"]), cell(a.loc["diseased_tissue"])])
    return table(pd.DataFrame(rows, columns=["Analysis", "Kind", "Biomarker or tissue: stops of entries",
                                             "Human genetics: stops of entries", "Biomarker or tissue vs genetics",
                                             "Biomarker alone", "Tissue alone"]))


POLYGENICITY_TESTS = {"P1": "P1: more \"target not causal\" stops per entry (Phase 2 and 3)",
                      "P2": "P2: lower Phase 2 advance (S4)",
                      "P3": "P3: smaller benefit of human genetic support (interaction on S4)"}
POLYGENICITY_FAMILIES = {"gwas_size": "GWAS size (effective N as a covariate)",
                         "mendelian_form": "Mendelian form (none against a form), all unit diseases",
                         "negative_control": "Negative control: stops unrelated to the disease's biology, two-sided",
                         "k_corrected": "Corrected prevalence code (K), tertiles re-cut (decision of 2026-11-26)",
                         "post_hoc_residual": "Post hoc (2026-11-26): score residualised on GWAS size, tertiles re-cut, two-sided, no Holm"}
# computed and kept in sensitivities.csv and numbers.json, not tabled: rule v3 (run, graded worse, same null) is one
# appendix line by the decision of 2026-11-30 on issue #147
POLYGENICITY_NOT_TABLED = ("k_v3",)


def _polygenicity_rows(t: pd.DataFrame, names: dict) -> list[list]:
    cell = lambda r: "not estimable" if pd.isna(r.rr) else f"{r.rr:.2f} ({r.lo:.2f}–{r.hi:.2f})"  # noqa: E731
    p = lambda v: "" if pd.isna(v) else f"{v:.3f}" if v >= 0.001 else f"{v:.1e}"  # noqa: E731
    rows = []
    for r in t.itertuples():
        rows.append([names.get(r.test, r.test), cell(r), p(r.p if pd.isna(r.p_one_sided) else r.p_one_sided), p(r.p_holm), r.reading,
                     "" if pd.isna(r.exposed_entries) else f"{int(r.exposed_events):,} of {int(r.exposed_entries):,}",
                     "" if pd.isna(r.reference_entries) else f"{int(r.reference_events):,} of {int(r.reference_entries):,}"])
    return rows


def polygenicity_tests_table() -> str:
    """The three registered polygenicity tests: ratio (95% CI), one-sided p, Holm p, reading, and each group's
    events of entries (top tertile; bottom tertile)."""
    t = pd.read_csv(os.path.join(OUT, "polygenicity", "tests.csv"))
    cols = ["Test", "Ratio (95% CI)", "p (one-sided)", "p (Holm)", "Reading", "Top tertile: events of entries",
            "Bottom tertile: events of entries"]
    return table(pd.DataFrame(_polygenicity_rows(t, POLYGENICITY_TESTS), columns=cols))


def polygenicity_sensitivities_table() -> str:
    """The sensitivities as amended on 2026-11-24: GWAS size and the Mendelian form, each P1-P3 with Holm within
    itself, and the negative control, whose p is two-sided and outside any family; then the corrected-K sensitivity and
    the post hoc of the decision of 2026-11-26. Rule v3 stays in the file and out of the table (POLYGENICITY_NOT_TABLED)."""
    t = pd.read_csv(os.path.join(OUT, "polygenicity", "sensitivities.csv"))
    rows = []
    for family, g in t.groupby("family", sort=False):
        if family in POLYGENICITY_NOT_TABLED:
            continue
        for row in _polygenicity_rows(g, {"P1": "P1", "P2": "P2", "P3": "P3"}):
            rows.append([POLYGENICITY_FAMILIES.get(family, family)] + row)
    cols = ["Sensitivity", "Test", "Ratio (95% CI)", "p (one-sided; two-sided where the row says so)", "p (Holm)", "Reading",
            "Exposed: events of entries", "Reference: events of entries"]
    return table(pd.DataFrame(rows, columns=cols))


def polygenicity_tertiles_table() -> str:
    """Each tertile and the no-score group: diseases, entries, not-causal stops and Phase 2 advance."""
    t = pd.read_csv(os.path.join(OUT, "polygenicity", "tertiles.csv"))
    order = {"top": 0, "middle": 1, "bottom": 2, "none": 3}
    names = {"top": "Top tertile (most polygenic)", "middle": "Middle tertile", "bottom": "Bottom tertile", "none": "No score"}
    t = t.assign(o=t.tertile.map(order)).sort_values("o")
    rows = [[names[r.tertile], f"{int(r.diseases):,}", f"{int(r.entries):,}", f"{int(r.not_causal):,} ({r.not_causal_rate:.0%})",
             f"{int(r.s4):,} of {int(r.phase2_entries):,} ({r.s4_rate:.0%})", f"{int(r.without_target):,}"] for r in t.itertuples()]
    return table(pd.DataFrame(rows, columns=["Group", "Diseases", "Phase 2 and 3 entries", "Not-causal stops (share)",
                                             "Phase 2 advance (share)", "Entries without a resolved target"]))


NO_SCORE_REASONS = {"no_study": "No GWAS study of the disease or a subtype", "no_sumstats": "No public harmonised summary statistics",
                    "not_european": "No study of at least 90% European ancestry", "targeted_array": "Targeted genotyping array only",
                    "no_case_control": "No case-control study",
                    "no_effect": "Summary statistics without a usable effect (an X-chromosome-only study, or p-values alone)",
                    "run_failed": "The LDSC run failed",
                    "low_z": "Heritability estimate below z = 4", "zero_loci": "Heritability at z = 4 or more but no genome-wide significant locus",
                    "no_k": "No population prevalence (GBD or Pan-UKB)",
                    "out_of_bounds": "Liability-scale heritability outside (0, 1]"}


POLYGENICITY_CHECKS = {"z_at_least_2": "Heritability admitted at z ≥ 2 (tertiles recomputed)",
                       "gbd_k_only": "Scored diseases with a GBD prevalence only",
                       "catalog_loci": "The Catalog's associations merged within 500 kb in place of the clumped loci",
                       "gwas_genes": "GWAS-linked genes per 10,000 cases as the exposure (tertiles recomputed)"}


def polygenicity_descriptives_table() -> str:
    """The descriptive checks, none registered: diseases, and the P1-P3 ratio and reading of each (numbers.json
    descriptives); a check with too few diseases is 'not run'."""
    n = json.load(open(os.path.join(OUT, "polygenicity", "numbers.json")))["descriptives"]

    def cell(t):
        if not t:
            return "not run"
        if "rr" not in t:
            return t.get("reading", "not estimable")
        return f"{t['rr']:.2f} ({t['lo']:.2f}–{t['hi']:.2f}), {t['reading']}"
    rows = [[name, f"{int(n[k]['diseases']):,}"] + [cell(n[k].get("tests", {}).get(p)) for p in ("P1", "P2", "P3")]
            for k, name in POLYGENICITY_CHECKS.items() if k in n]
    return table(pd.DataFrame(rows, columns=["Check", "Diseases", "P1", "P2", "P3"]))


def polygenicity_area_table() -> str:
    """Diseases and entries of each disease area by tertile (the no-score group as a fourth column)."""
    a = pd.read_csv(os.path.join(OUT, "polygenicity", "area.csv"))
    levels = [lv for lv in ("top", "middle", "bottom", "none") if lv in set(a.tertile)]
    names = {"top": "Top tertile", "middle": "Middle tertile", "bottom": "Bottom tertile", "none": "No score"}
    piv = a.pivot_table(index="bio_area", columns="tertile", values=["diseases", "entries"], aggfunc="sum", fill_value=0)
    rows = []
    for area in sorted(piv.index, key=lambda x: -int(piv.loc[x, "entries"].sum())):
        rows.append([str(area).replace("_", " ")] + [f"{int(piv.loc[area, ('diseases', lv)]):,} / {int(piv.loc[area, ('entries', lv)]):,}"
                                                     if lv in piv.columns.get_level_values(1) else "0 / 0" for lv in levels])
    return table(pd.DataFrame(rows, columns=["Disease area (diseases / entries)"] + [names[lv] for lv in levels]))


def polygenicity_no_score_table() -> str:
    """Why the no-score diseases have no score: diseases and Phase 2 entries per reason."""
    t = pd.read_csv(os.path.join(OUT, "polygenicity", "no_score.csv"))
    order = list(NO_SCORE_REASONS)
    t = t.assign(o=t.ldsc_status.map(lambda x: order.index(x) if x in order else len(order))).sort_values("o")
    rows = [[NO_SCORE_REASONS.get(r.ldsc_status, r.ldsc_status), f"{int(r.diseases):,}", f"{int(r.entries):,}"] for r in t.itertuples()]
    return table(pd.DataFrame(rows, columns=["Reason", "Diseases", "Phase 2 entries"]))


TABLES = {"TRANSITIONS_TABLE": transitions_table,
          "POLYGENICITY_TESTS_TABLE": polygenicity_tests_table,
          "POLYGENICITY_SENSITIVITIES_TABLE": polygenicity_sensitivities_table,
          "POLYGENICITY_TERTILES_TABLE": polygenicity_tertiles_table, "POLYGENICITY_AREA_TABLE": polygenicity_area_table,
          "POLYGENICITY_NO_SCORE_TABLE": polygenicity_no_score_table,
          "POLYGENICITY_DESCRIPTIVES_TABLE": polygenicity_descriptives_table, "SENSITIVITY_TABLE": sensitivity_table,
          "PERIOD_TABLE": period_table, "YEAR_TABLE": year_table, "RUNNING_TABLE": running_table,
          "FAILURE_DEFINITIONS_TABLE": failure_definitions_table, "EVIDENCE_DEFINITIONS_TABLE": evidence_definitions_table,
          "AREA_TABLE": lambda: stratum_table("loa_by_area.csv", "Disease area", bio.AREA_LOA),
          "MODALITY_TABLE": lambda: stratum_table("loa_by_modality.csv", "Modality", bio.MODALITY_LOA),
          "FAILURE_TABLE": failure_table, "RS_TABLE": rs_table, "PREDICTION_TABLE": prediction_table, "CHEMBL_MATCH_TABLE": chembl_match_table,
          "DOSE_TABLE": dose_table, "JOINT_TABLE": joint_table, "ABLATION_TABLE": ablation_table,
          "AREA_RS_TABLE": area_rs_table,
          "QUALITY_TABLE": quality_table, "S3_HYPOTHESES_TABLE": s3_hypotheses_table, "S3_MAP_TABLE": s3_map_table,
          "S3_ENDPOINT_TABLE": s3_endpoint_table, "S3_RULES_TABLE": s3_rules_table,
          "S3_TYPES_TABLE": s3_types_table, "S3_REFINEMENTS_TABLE": s3_refinements_table,
          "ATTRIBUTION_TABLE": attribution_table,
          "ATTRIBUTION_SENSITIVITY_TABLE": attribution_sensitivity_table, "STOP_CAUSE_TABLE": stop_cause_table,
          "KINDS_TABLE": kinds_table, "ENGAGED_AREA_TABLE": engaged_area_table,
          "ENGAGED_AREA_MODES_TABLE": lambda: engaged_area_table(detail=True),
          "ENGAGED_EVIDENCE_TABLE": engaged_evidence_table,
          "ENGAGED_DISEASE_TABLE": engaged_disease_table, "AMENDMENT_HYPOTHESES_TABLE": amendment_hypotheses_table,
          "TARGET_ORIGIN_TESTS_TABLE": target_origin_tests_table}


def flatten(d, prefix=""):
    out = {}
    for k, v in d.items():
        key = f"{prefix}{k}"
        if isinstance(v, dict):
            out.update(flatten(v, key + "."))
        else:
            out[key] = v
    return out


def fill(text: str, numbers: dict) -> str:
    def sub(m):
        key, _, fmt = m.group(1).partition("|")
        if key in TABLES:
            return TABLES[key]()
        if key.isupper():  # narrative block
            return fill(open(os.path.join(NARRATIVE, key.lower() + ".md")).read(), numbers)
        return FORMATS[fmt](numbers[key])
    return re.sub(r"\{\{([A-Za-z0-9_.|+-]+)\}\}", sub, text)


TABS = [("REPORT.template.md", "REPORT.md"), ("APPENDIX.template.md", "REPORT_APPENDIX.md")]  # the doc's two tabs


def main() -> None:
    numbers = dict(BIO)
    for section in ("section1", "section2", "section3", "evidence_analysis", "attribution", "stop_causes", "failure_modes",
                    "target_origin", "polygenicity", "quality"):
        numbers.update(flatten(json.load(open(os.path.join(OUT, section, "numbers.json"))), section + "."))
    with open(os.path.join(OUT, "numbers.json"), "w") as f:
        json.dump(numbers, f, indent=1, default=float, sort_keys=True)
    for template, out in TABS:
        text = fill(open(os.path.join(frame.REPO, "report", template)).read(), numbers)
        left = re.findall(r"\{\{[^}]*\}\}", text)
        if left:
            raise ValueError(f"{out}: placeholders left unfilled: {sorted(set(left))[:10]}")
        with open(os.path.join(frame.REPO, out), "w") as f:
            f.write(text)
    print(f"{', '.join(out for _, out in TABS)} written; {len(numbers)} numbers")


if __name__ == "__main__":
    main()
