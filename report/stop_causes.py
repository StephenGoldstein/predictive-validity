"""Why Phase 2/3 programs stopped, after correcting and inferring the causes the registry leaves out.

    python -m report.stop_causes

Reads preclin.stop (pipeline.stop_causes assemble), preclin.stop_signal and the held-out validation decisions;
writes report/output/stop_causes/numbers.json, programs.csv, engaged_by_disease.csv, by_class.csv and by_area.csv. Stops are traced for phase entries in
report.windows.TRACING; the numbers are for entries in the Section 1 headline window (report.windows.SECTION1),
with the recent window (RECENT) and each of SECTION1_PERIODS alongside. programs.csv holds every traced stop with its
phase entry, `headline`, and `shown`, the cause it takes in the figure (SHOWN): the cause, or the guess where no source
states it; empty for a program that did not stop.
"""
from __future__ import annotations

import json
import os

import pandas as pd
from sklearn.metrics import cohen_kappa_score

from pipeline import llm
from pipeline.stop_causes import NOT_A_STOP, VALIDATE_METHOD
from pipeline.stops import CAUSE, CAUSES, COMPANY_ENDED, DISCONTINUED, FATES, REGISTRY_CAUSE, SUBCAUSES, keys
from report import frame, section1
from report.engaged_modes import ENGAGED_MODES, GROUP_OF, GROUPS, NOT_CAUSAL_BASES, engaged_modes
from report.windows import RECENT, SECTION1, SECTION1_PERIODS
from report.section3 import jsonable

OUT = os.path.join(frame.REPO, "report", "output", "stop_causes")
MAIN_PHASES = (2, 3)  # the headline numbers; Phase 1 stops are reported apart
CLASS_SQL = "SELECT mondo_id, class FROM preclin.disease_class"
CAUSE_LABELS = {"efficacy": "Efficacy or exposure (PK, dose, formulation)", "safety": "Safety",
                "sponsor_decision": "Sponsor decision (portfolio, commercial, partner, acquisition, funding or closure)",
                "operational": "Operational (enrollment, sites, supply, regulatory)",
                "positive_not_advanced": "Positive readout, not yet advanced", "unknown": "Unknown",
                "not_stopped": "Did not actually stop", "not_a_program": "Not a development program"}
CAUSE_MEANING = {
    "efficacy": "No or too little efficacy: futility, a missed primary endpoint, or efficacy not competitive with the "
                "standard of care; or a failure of exposure, pharmacokinetics, dose or formulation",
    "safety": "Adverse events, poor tolerability, a safety signal, or a clinical hold for safety",
    "sponsor_decision": "The sponsor chose to stop or could not go on: other programs put first, commercial or "
                        "competitive reasons, a partner leaving, an acquisition or merger, or running out of money",
    "operational": "Running the trial failed: enrollment, sites or drug supply, COVID-19, a regulatory or procedural "
                   "hold not about safety, or a trial redesigned or replaced",
    "positive_not_advanced": "The trial met its primary endpoint and the program still did not move on in the disease",
    "unknown": "No source gives the cause or allows a reasoned inference; described instead by what the drug and its "
               "sponsor did next",
    "not_stopped": "Development went on under another registry, region, name or combination, or the FDA "
                   "approved the drug for the disease",
    "not_a_program": "An academic study using an approved drug as a research tool, or a "
                     "drug-interaction or dosing study"}
FATE_MEANING = {"sponsor_went_quiet": "the sponsor started no registered trial more than 12 months after the stop",
                "drug_approved_elsewhere": "the drug has an FDA approval for another disease",
                "drug_continued_elsewhere": "the drug went on in other diseases",
                "drug_dropped": "none of these: the drug went no further while its sponsor stayed active"}
SHOWN = {"efficacy": CAUSE_LABELS["efficacy"], "safety": "Safety", "sponsor_decision": "Sponsor decision",
         "operational": "Operational", "positive_not_advanced": CAUSE_LABELS["positive_not_advanced"],
         "unknown": "Unknown"}  # the figure's categories; a program that did not stop is left out


BREAKDOWN = {**SUBCAUSES, "unknown": FATES}  # the causes broken down by subcause, and their subcauses in order
SUBCAUSE_NAMES = {
    "on_target_toxicity": "On-target toxicity", "off_target_toxicity": "Off-target toxicity",
    "animal_toxicology": "Animal toxicology finding", "harm_mechanism_not_stated": "Harm in patients, mechanism not stated",
    "regulatory_burden": "Regulator asked for more trials", "other_stated": "Other stated reason",
    "portfolio_prioritisation": "Portfolio prioritisation", "commercial_or_competitive": "Commercial or competitive",
    "partner_exit": "Partner exit or none found", "acquisition_or_merger": "Acquisition or merger",
    "funding_or_closure": "Funding or closure", "enrollment": "Enrollment", "site_or_supply": "Sites or supply",
    "trial_redesigned": "Trial redesigned or replaced",
    "covid_19": "COVID-19", "regulatory": "Regulatory hold on the trial", "approved_outside_us": "Approved outside the US",
    "regulator_declined": "Regulator declined approval", "replaced_by_successor": "Replaced by a successor",
    "sponsor_went_quiet": "Sponsor started no later trial", "drug_approved_elsewhere": "Drug approved in another disease",
    "drug_continued_elsewhere": "Drug continued in other diseases", "drug_dropped": "Drug dropped, sponsor active",
    "not_stated": "Not stated",
}


def load() -> pd.DataFrame:
    d = frame.query("""SELECT c.*, s.phase_entry, s.drug_continued_elsewhere, s.sponsor_active_after,
                              n.outcome AS continuation, n.on_date AS continued_on
                       FROM preclin.stop c JOIN preclin.stop_signal s USING (moiety_id, mondo_id, phase)
                       LEFT JOIN preclin.stop_continuation n USING (moiety_id, mondo_id, phase)""")
    d["key"] = keys(d)
    d["phase_entry"] = pd.to_datetime(d.phase_entry)
    d["headline"] = within(d, SECTION1) & d.phase.isin(MAIN_PHASES)
    d["recorded_cause"] = d.registry_reason.map(REGISTRY_CAUSE).map(CAUSE).fillna("unknown")
    d["likely"] = d.guess.where(d.cause.eq("unknown") & d.guess.notna(), d.cause)
    d["shown"] = d.likely.where(~d.likely.isin(NOT_A_STOP), "unknown").where(~left_out(d))
    d["subcause"] = d.subcause.where(~d.cause.isin(list(SUBCAUSES)) | d.subcause.notna(), "not_stated")
    return d


def left_out(d: pd.DataFrame) -> pd.Series:
    """The stops Section 1 does not count as stops (section1.traced): not a development program, or development went
    on to a later phase or is still going on. A stop tracing found went on and then went quiet stays a stop, of
    unknown cause, as does one only guessed not to have stopped."""
    snap = frame.snapshot()
    went_on = [c == "not_stopped" and section1.continued(o, pd.Timestamp(on) if pd.notna(on) else None, e, snap)
               is not None for c, o, on, e in zip(d.cause, d.continuation, d.continued_on, d.phase_entry)]
    return d.cause.eq("not_a_program") | pd.Series(went_on, index=d.index)


def within(d: pd.DataFrame, window) -> pd.Series:
    return d.phase_entry.between(pd.Timestamp(window[0]), pd.Timestamp(window[1]))


def distribution(d: pd.DataFrame, col: str, levels: list[str] = CAUSES) -> dict:
    counts = d[col].value_counts().reindex(levels, fill_value=0)
    return {c: {"n": int(n), "share": float(n / len(d)) if len(d) else None} for c, n in counts.items()}


def validation() -> dict:
    """Held-out agreement on the sample of the latest validation run (pipeline.stop_causes validate)."""
    run = frame.query("SELECT parameters->>'run' AS run FROM preclin.analysis_method WHERE method_id = %s",
                      (VALIDATE_METHOD,))
    if run.empty or run.run[0] is None:
        return {"n": 0}
    v = pd.DataFrame(llm.decisions(run.run[0]), columns=["key", "llm_decision_id", "parsed_output"])
    v["key"] = v.key.str.removesuffix("|heldout")
    reasons = frame.query("SELECT moiety_id, mondo_id, phase, registry_reason FROM preclin.stop "
                          "WHERE registry_reason = ANY(%s)", (list(REGISTRY_CAUSE),))
    reasons["key"] = keys(reasons)
    v = v.merge(reasons[["key", "registry_reason"]], on="key")
    v["truth"] = v.registry_reason.map(REGISTRY_CAUSE).map(CAUSE)
    v["cause"] = [CAUSE[o["cause"]] for o in v.parsed_output]
    v["likely"] = [CAUSE[o["likely_cause"]] for o in v.parsed_output]
    known = v[v.cause != "unknown"]
    return {"n": int(len(v)), "resolved": float((v.cause != "unknown").mean()),
            "cause_accuracy_resolved": float((known.cause == known.truth).mean()) if len(known) else None,
            "cause_kappa_resolved": float(cohen_kappa_score(known.truth, known.cause)) if len(known) > 1 else None,
            "likely_accuracy": float((v.likely == v.truth).mean()),
            "likely_kappa": float(cohen_kappa_score(v.truth, v.likely)),
            "by_truth": {t: {"n": int(len(g)), "likely_correct": float((g.likely == t).mean())}
                         for t, g in v.groupby("truth")},
            "precision_likely": {c: {"called": int(len(g)), "correct": float((g.truth == c).mean())}
                                 for c, g in v.groupby("likely") if c != "unknown"}}


def subcause_audit() -> dict:
    """Agreement of the two independent subcause passes in scripts.subcause_audit, over all causes."""
    audit = json.load(open(os.path.join(frame.REPO, "report", "audits", "subcause_audit.json")))
    causes = audit["causes"].values()
    return {"stops": sum(c["n"] for c in causes), "kappa_min": min(c["kappa"] for c in causes),
            "kappa_max": max(c["kappa"] for c in causes), "agree_min": min(c["agree"] for c in causes)}


DRILL_EFFICACY = {"engaged_no_benefit": "engaged_no_benefit", "not_engaged": "not_engaged",
                  "trial_design": "trial_design",
                  "no_engagement_data": "no_engagement_data"}  # any other subcause: the stop was not examined
DRILL_LEVELS = ["engaged_no_benefit", "not_engaged", "trial_design", "no_engagement_data", "not_examined"]
TARGET_FATES = ["worked_elsewhere_only", "worked_here", "worked_related", "never_worked_tried_again", "never_worked_single",
         "no_target"]  # pipeline.target_history, worked_here_selected counted with worked_here


def drilldown(d: pd.DataFrame, h: pd.DataFrame | None = None, strata: bool = True) -> dict:
    """The headline stops broken down three times: by the cause shown, the efficacy stops by what the evidence shows
    about engagement, and the engaged-without-benefit stops by top-level group and failure mode (report.engaged_modes),
    with the basis of each not-causal call, the target fates behind them, the groups and modes by disease area, and the
    modes as shares of every stop; and, with strata, the same within each disease class (by_class,
    preclin.disease_class; a stop whose disease has no class is unclassified) and each disease area (by_area,
    preclin.mondo_bio_area; one with no area is other). h: report.engaged_modes(), read when not given."""
    shown = d[d.shown.notna()]
    eff = shown[shown.shown.eq("efficacy")]
    kind = eff.subcause.map(DRILL_EFFICACY).fillna("not_examined")
    h = engaged_modes() if h is None else h
    fate_of = dict(zip(h.key, h.target_fate.replace({"worked_here_selected": "worked_here"})))
    mode_of = dict(zip(h.key, h["mode"]))
    basis_of = dict(zip(h.key, h.not_causal_basis))
    area = frame.query("SELECT mondo_id, bio_area FROM preclin.mondo_bio_area").set_index("mondo_id").bio_area
    engaged = eff[kind.eq("engaged_no_benefit")]
    engaged = engaged.assign(mode=engaged.key.map(mode_of).fillna("unresolved"),
                             area=engaged.mondo_id.map(area).fillna("other"))
    engaged = engaged.assign(group=engaged["mode"].map(GROUP_OF), basis=engaged.key.map(basis_of))
    not_causal = engaged[engaged["mode"].eq("not_causal")]
    fates = engaged.key.map(fate_of)
    out = {"stops": int(len(shown)), "shown": distribution(shown, "shown", list(SHOWN)),
            "efficacy": {"stops": int(len(eff)), **distribution(kind.to_frame("k"), "k", DRILL_LEVELS)},
            "engaged": {"stops": int(len(engaged)), "traced": int(fates.notna().sum()),
                        "engagement_borrowed": int(engaged.detail.eq("engagement_shown_in_other_trial").sum()),
                        "guessed_efficacy": int(engaged.cause.eq("unknown").sum()),
                        **distribution(engaged, "mode", ENGAGED_MODES),
                        "of_all_stops": {m: float(engaged["mode"].eq(m).sum() / len(shown)) if len(shown) else None
                                         for m in ENGAGED_MODES},
                        "not_causal_basis": distribution(not_causal, "basis", list(NOT_CAUSAL_BASES)),
                        "strict_not_causal": float(engaged.basis.eq("stop_evidence").mean()) if len(engaged) else None},
            "engaged_groups": {"stops": int(len(engaged)), **distribution(engaged, "group", list(GROUPS))},
            "engaged_fates": {"stops": int(len(engaged)), **distribution(fates.to_frame("f"), "f", TARGET_FATES)},
            "engaged_by_area": {a: {"stops": int(len(g)), **distribution(g, "mode", ENGAGED_MODES),
                                    "groups": distribution(g, "group", list(GROUPS))}
                                for a, g in engaged.groupby("area")}}
    if strata:
        cls = d.mondo_id.map(frame.query(CLASS_SQL).set_index("mondo_id")["class"]).fillna("unclassified")
        out["by_class"] = {c: drilldown(g, h, strata=False) for c, g in d.groupby(cls)}
        out["by_area"] = {a: drilldown(g, h, strata=False) for a, g in d.groupby(d.mondo_id.map(area).fillna("other"))}
    return out


def stratum_table(drill: dict, by: str) -> pd.DataFrame:
    """One row per stratum of drilldown by_<by> (class or area), bar and level: the stops by cause shown, the efficacy
    stops by engagement and the engaged-without-benefit stops by failure mode, with the level's count, its share of its
    bar and its share of all the stratum's stops."""
    rows = []
    for c, x in drill[f"by_{by}"].items():
        for bar, part, levels in (("cause", x["shown"], SHOWN), ("engagement", x["efficacy"], DRILL_LEVELS),
                                  ("mode", x["engaged"], ENGAGED_MODES)):
            rows += [{by: c, "stops": x["stops"], "bar": bar, "level": lv, "n": part[lv]["n"],
                      "share": part[lv]["share"], "of_all_stops": part[lv]["n"] / x["stops"]} for lv in levels]
    return pd.DataFrame(rows)


def engaged_by_disease(d: pd.DataFrame) -> pd.DataFrame:
    """One row per disease with headline engaged-without-benefit stops: its area, stops, and stops by top-level group
    (group_<group>) and by failure mode."""
    eff = d[d.shown.eq("efficacy") & d.subcause.eq("engaged_no_benefit")]
    h = engaged_modes()
    label = frame.query("SELECT term_id, label FROM preclin.ontology_term WHERE ontology = 'MONDO'") \
        .set_index("term_id").label
    area = frame.query("SELECT mondo_id, bio_area FROM preclin.mondo_bio_area").set_index("mondo_id").bio_area
    e = eff.assign(mode=eff.key.map(dict(zip(h.key, h["mode"]))).fillna("unresolved"))
    t = pd.crosstab(e.mondo_id, e["mode"]).reindex(columns=ENGAGED_MODES, fill_value=0)
    for g in reversed(list(GROUPS)):
        t.insert(0, f"group_{g}", t[[m for m in ENGAGED_MODES if GROUP_OF[m] == g]].sum(axis=1))
    t.insert(0, "stops", t[ENGAGED_MODES].sum(axis=1))
    t.insert(0, "area", t.index.map(area).fillna("other"))
    t.insert(0, "disease", t.index.map(label).fillna("No disease term (symptom or procedure)"))
    return t.sort_values("stops", ascending=False).reset_index()


def main() -> None:
    os.makedirs(OUT, exist_ok=True)
    traced = load()
    traced.drop(columns=["sources"]).to_csv(os.path.join(OUT, "programs.csv"), index=False)
    main = traced[traced.phase.isin(MAIN_PHASES)]
    d = traced[traced.headline]
    engaged_by_disease(d).to_csv(os.path.join(OUT, "engaged_by_disease.csv"), index=False)
    infer = d[d.traced]
    stopped = lambda x: x[x.shown.notna()]
    p1 = traced[within(traced, SECTION1) & traced.phase.eq(1)]
    p1_infer = p1[p1.traced]
    n = {"traced": {"stops": int(len(main)), "phase1": int(traced.phase.eq(1).sum()),
                    "from": int(traced.phase_entry.min().year), "to": int(traced.phase_entry.max().year)},
         "window": {"from": SECTION1[0].year, "to": SECTION1[1].year},
         "recent": {"from": RECENT[0].year, "to": RECENT[1].year,
                    "stops": int(within(main, RECENT).sum()),
                    "shown": distribution(stopped(main[within(main, RECENT)]), "shown", list(SHOWN))},
         "by_period": {f"{lo.year}-{hi.year}": {"stops": int(len(stopped(x := main[within(main, (lo, hi))]))),
                                               "shown": distribution(stopped(x), "shown", list(SHOWN))}
                       for lo, hi in SECTION1_PERIODS},
         "shown": distribution(stopped(d), "shown", list(SHOWN)),
         "phase1": {"stops": int(len(p1)), "shown": distribution(stopped(p1), "shown", list(SHOWN)),
                    "recorded": distribution(p1, "recorded_cause"),
                    "inferred": {"programs": int(len(p1_infer)), "resolved": float((p1_infer.cause != "unknown").mean()),
                                 "likely_resolved": float((p1_infer.likely != "unknown").mean())}},
         "stops": int(len(d)),
         "recorded": distribution(d, "recorded_cause"), "evidence": distribution(d, "cause"),
         "likely": distribution(d, "likely"),
         "inferred": {"programs": int(len(infer)), "resolved": float((infer.cause != "unknown").mean()),
                      "resolved_n": int((infer.cause != "unknown").sum()),
                      "likely_resolved": float((infer.likely != "unknown").mean()),
                      "cause": infer.cause.value_counts().to_dict()},
         "signals": {c: {"sponsor_inactive": float(g.sponsor_active_after.eq(False).mean())}
                     for c, g in [*infer.groupby("likely"),
                                  ("company_event", infer[infer.subcause.isin(COMPANY_ENDED)])]},
         "subcauses": {c: distribution(g, "subcause", BREAKDOWN[c]) for c, g in d.groupby("cause") if c in BREAKDOWN},
         "subcause_programs": {c: int(len(g)) for c, g in d.groupby("cause") if c in BREAKDOWN},
         "subcause_support": {c: g.subcause_support.value_counts().reindex(["stated", "likely"], fill_value=0)
                              .astype(int).to_dict() for c, g in d.groupby("cause") if c in SUBCAUSES},
         "not_a_stop": {c: int((main.cause == c).sum()) for c in NOT_A_STOP},
         "by_phase": {str(p): {"stops": int(len(stopped(x := traced[within(traced, SECTION1) & traced.phase.eq(p)]))),
                               "shown": distribution(stopped(x), "shown", list(SHOWN)),
                               "not_a_stop": {c: int((x.cause == c).sum()) for c in NOT_A_STOP}}
                      for p in (1, 2, 3)},
         "likely_only": {c: float((d.shown.eq(c) & d.cause.ne(c)).sum() / max(d.shown.eq(c).sum(), 1))
                         for c in SUBCAUSES},
         "sourced": {c: float((d.shown.eq(c) & d.cause.eq(c)).sum() / max(d.shown.eq(c).sum(), 1))
                     for c in SUBCAUSES},
         "named": {c: {"share": float(g.subcause.ne("not_stated").mean()),
                       "stated": float(g.subcause_support.eq("stated").mean()),
                       "likely": float(g.subcause_support.eq("likely").mean())}
                   for c, g in d.groupby("cause") if c in SUBCAUSES},
         "positive_discontinued": float(d[d.cause.eq("positive_not_advanced")].subcause.isin(DISCONTINUED).mean()),
         "validation": validation(), "subcause_audit": subcause_audit(), "drilldown": drilldown(d)}
    for by in ("class", "area"):
        stratum_table(n["drilldown"], by).to_csv(os.path.join(OUT, f"by_{by}.csv"), index=False)
    with open(os.path.join(OUT, "numbers.json"), "w") as f:
        json.dump(n, f, indent=1, default=jsonable)


if __name__ == "__main__":
    main()
