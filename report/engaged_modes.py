"""Why a drug that engaged its target and failed for efficacy did so: one failure mode per stop, under one of three
top-level groups (GROUPS, GROUP_OF):

- **Not causal** (`not_causal`): the target goes along with the disease but does not drive it.
- **Causal**: the target drives the disease, but the drug could not be dosed well enough (`drug_fell_short`), or the
  trial treated the wrong patients or at the wrong stage of the disease (`wrong_patients_or_time`). One primary reason
  per stop: a drug that fell short comes before wrong patients or wrong time.
- **Unclear**: the trial could not answer (`trial_could_not_answer`), or nothing settles it (`unresolved`).

The mode comes first from the target's record, what other drugs on it went on to do (preclin.stop_target_history,
pipeline.target_history), and where that record leaves the question open, from the verdict read from the program's
sources. A success in this disease counts for the target only when it shows the target works there: where every
success was a trial that met its endpoint giving the drug with a partner that works on its own in the disease
(success_regimen with_partner, partner_works_alone) and none is an FDA approval, the stop takes the fate it has on
the rest of the record (counted_fate). A target that worked only in a related disease is split by RELATED_MODES, a
reading of whether that disease is a subgroup or a stage of this one (wrong patients or wrong time) or a different
disease (not causal here). Where another drug on the target worked in this disease but the verdict reads the target
as not causal or is unclear, a comparison of that success with the program decides (COMPARISON_MODES). A drug with no
resolved target takes the verdict on its mechanism.
"""
from __future__ import annotations

import os

import pandas as pd

from pipeline import target_history
from pipeline.stops import keys
from report import frame

ENGAGED_MODES = ["not_causal", "wrong_patients_or_time", "drug_fell_short", "trial_could_not_answer", "unresolved"]
GROUPS = {
    "not_causal": "The target goes along with the disease but does not drive it: a biomarker, readout or surrogate, or "
                  "the biology routes around it.",
    "causal": "The target drives the disease, but the drug could not be dosed well enough (too little engagement, or a "
              "therapeutic window capped by effects elsewhere), or the trial treated the wrong patients or at the "
              "wrong time.",
    "unclear": "The trial could not answer, or nothing settles whether the target drives the disease."}
GROUP_OF = {"not_causal": "not_causal", "drug_fell_short": "causal", "wrong_patients_or_time": "causal",
            "trial_could_not_answer": "unclear", "unresolved": "unclear"}
# What a not_causal call rests on: the verdict read from the stop's own sources, or else the target's later record
NOT_CAUSAL_BASES = ("stop_evidence", "history")
RELATED_MODES = os.path.join(frame.REPO, "report", "audits", "related_success_modes.csv")
# The mode a comparison of the success here with the program gives (pipeline.target_history COMPARISONS); None where
# the success does not show the target works in this disease, which leaves the verdict to decide
COMPARISON_MODES = {"not_same_disease": None, "not_target_effect": None, "wrong_patients": "wrong_patients_or_time",
                    "wrong_stage_or_timing": "wrong_patients_or_time", "drug_inadequate": "drug_fell_short",
                    "trial_inadequate": "trial_could_not_answer", "unclear": "unresolved"}


def engaged_mode(fate: str | None, verdict: str | None, related: str | None, comparison: str | None = None) -> str:
    """The failure mode of one engaged-without-benefit stop from its target fate, its verdict, for a target that
    worked only in a related disease the reading of that disease (RELATED_MODES), and for a target that worked here
    the comparison of that success with the program (COMPARISON_MODES)."""
    if fate in ("worked_elsewhere_only", "never_worked_tried_again"):
        return "not_causal"
    if verdict == "drug_inadequate":  # the drug falling short is the primary reason, before wrong patients or time
        return "drug_fell_short"
    if fate == "worked_here" and COMPARISON_MODES.get(comparison):
        return COMPARISON_MODES[comparison]
    if fate == "worked_related":
        return {"different_disease": "not_causal", "wrong_time": "wrong_patients_or_time",
                "wrong_patients": "wrong_patients_or_time"}.get(related, "unresolved")
    if fate == "worked_here_selected":  # it worked here only in biomarker-selected patients, and this program did not select
        return "wrong_patients_or_time"
    by_verdict = {"wrong_patients": "wrong_patients_or_time", "wrong_stage_or_timing": "wrong_patients_or_time",
                  "trial_inadequate": "trial_could_not_answer"}
    if verdict in by_verdict:
        return by_verdict[verdict]
    if verdict == "target_not_causal" and (fate in ("never_worked_single", "no_target") or comparison is not None):
        return "not_causal"  # a comparison here found the success does not show the target works in this disease
    return "unresolved"  # an unclear verdict, or "not causal" where another drug on the target worked here


def not_causal_basis(mode: str, verdict: str | None) -> str | None:
    """What a not_causal call rests on: "stop_evidence" when the stop's own sources read the target as not causal,
    else "history" (no drug on the target went on to work in this disease); None for any other mode."""
    if mode != "not_causal":
        return None
    return "stop_evidence" if verdict == "target_not_causal" else "history"


def partner_explains(success_regimen: str | None, partner_works_alone: bool | None, approved_here: bool) -> bool:
    """Whether the successes of a target in a disease are explained by the drugs it was paired with: every one a met
    trial giving the drug in combination with a partner that works on its own there, and none an FDA approval."""
    return success_regimen == "with_partner" and partner_works_alone is True and not approved_here


def counted_fates(h: pd.DataFrame) -> pd.Series:
    """The target fate of each stop of h (moiety_id, mondo_id, target_fate, success_regimen, partner_works_alone)
    counting only successes that show the target works: a stop whose successes in the disease its partners explain
    (partner_explains) takes the fate of the rest of its record (pipeline.target_history.fate without them)."""
    paired = h.success_regimen.eq("with_partner") & h.partner_works_alone.eq(True)
    out = h.target_fate.copy()
    if not paired.any():
        return out
    record = target_history.History()
    for i, r in h[paired].iterrows():
        here, related, elsewhere, failed = record.split(int(r.moiety_id), r.mondo_id)
        if partner_explains(r.success_regimen, True, any(s.kind == "approved" for s in here)):
            out[i] = target_history.fate([], related, elsewhere, failed, False)
    return out


def engaged_modes() -> pd.DataFrame:
    """Every stop in preclin.stop_target_history with its key, target fate (counted_fates), verdict, comparison,
    failure mode, top-level group and, for a not_causal stop, the basis of the call."""
    h = frame.query("""SELECT moiety_id, mondo_id, phase, target_fate, verdict, comparison, success_regimen,
                              partner_works_alone
                       FROM preclin.stop_target_history""")
    h["key"] = keys(h)
    h["target_fate"] = counted_fates(h)
    h = h.drop(columns=["success_regimen", "partner_works_alone"])
    h["comparison"] = h.comparison.astype(object).where(h.comparison.notna(), None)  # a missing comparison is None
    related = pd.read_csv(RELATED_MODES).set_index("key").category.to_dict()
    h["mode"] = [engaged_mode(f, v, related.get(k), c)
                 for f, v, k, c in zip(h.target_fate, h.verdict, h.key, h.comparison)]
    h["group"] = h["mode"].map(GROUP_OF)
    h["not_causal_basis"] = [not_causal_basis(m, v) for m, v in zip(h["mode"], h.verdict)]
    return h
