import pandas as pd
import pytest

from pipeline.single_target import Endpoint, approved_pathways
from report.single_target import (crossover_pairs, disease_labels, label_table, shortlist_table, tried_by_area,
                                   universe_counts, universe_table, without_estimated)

PSORIASIS = "MONDO:0005083"
ENDPOINTS = pd.DataFrame([{"mondo_id": PSORIASIS, "disease": "psoriasis", "original_set": True, "status": "labelled",
                           "tier": "three_or_more", "endpoint_type": "responder", "endpoint": "PASI 90",
                           "weeks": "12-16", "duplicate_of": None, "converted": False, "resolved": False,
                           "parts": None, "reason": ""}])


def test_an_entity_without_a_resolved_target_counts_as_labelled_but_adds_no_pathway():
    out = approved_pathways({(PSORIASIS, 1): ("specific", ["IL-17"]), (PSORIASIS, 2): ("unresolved", [])})
    assert out.set_index("moiety_id").loc[1, "pathways"] == ["IL-17"]
    assert out.set_index("moiety_id").loc[2, "kind"] == "unresolved"


def test_a_disease_stays_with_three_approved_pathways_and_tried_success_is_the_overlap():
    approved = pd.DataFrame({"mondo_id": [PSORIASIS] * 3, "moiety_id": [1, 2, 3], "kind": ["specific"] * 3,
                             "pathways": [["IL-17"], ["IL-23"], ["TNF", "IL-17"]]})
    tried = pd.DataFrame({"mondo_id": [PSORIASIS] * 3, "pathway": ["IL-17", "JAK-STAT", "IL-23"]})
    row = shortlist_table(tried, approved, ENDPOINTS).set_index("mondo_id").loc[PSORIASIS]
    assert (row.approved_pathways, row.tried_pathways, row.tried_approved, row.tier_today) == (3, 3, 2, "three_or_more")
    assert row.cohort == "original"


def test_a_disease_with_two_approved_pathways_has_fewer_than_three_today():
    approved = pd.DataFrame({"mondo_id": [PSORIASIS] * 2, "moiety_id": [1, 2], "kind": ["specific"] * 2,
                             "pathways": [["IL-17"], ["IL-23"]]})
    row = shortlist_table(pd.DataFrame(columns=["mondo_id", "pathway"]), approved, ENDPOINTS) \
        .set_index("mondo_id").loc[PSORIASIS]
    assert row.tier_today == "fewer_than_three"


def test_areas_are_listed_by_how_many_diseases_they_hold():
    tried = pd.DataFrame({"area": ["oncology", "autoimmune", "autoimmune"], "mondo_id": ["a", "b", "c"],
                          "pathway": ["EGFR", "TNF", "IL-17"]})
    t = tried_by_area(tried)
    assert list(t.area) == ["autoimmune", "oncology"]
    assert t.set_index("area").loc["autoimmune", "diseases"] == 2


def estimate(**kw):
    row = {"mondo_id": PSORIASIS, "question": "response", "regimen": "drug", "pathways": ["IL-17"], "one_drug": True,
           "endpoint": "PASI 90", "measure": "share", "population": "naive", "failed_pathway": None,
           "stack_position": None, "pair_key": None, "estimate": 40.0, "source_name": "s", "source_kind": "trial",
           "trial_weeks": 100.0, "drugs": ["drug"], "subgroup": False}
    return {**row, **kw}


def test_one_drug_at_half_solves_and_its_pathways_are_counted():
    rows = pd.DataFrame([estimate(regimen="bimekizumab", estimate=70.0), estimate(regimen="bispecific", estimate=30.0,
                                                                                 pathways=["IL-17", "TNF"])])
    out = disease_labels(rows, [], "responder", 3)
    assert (out["how_solved_50"], out["best_one_drug"], out["best_one_drug_pathways"]) == ("solved_by_one_drug",
                                                                                          "bimekizumab", 1)
    assert out["why_not_one_drug"] is None


def test_a_prior_failure_estimate_does_not_count_toward_how_solved():
    rows = pd.DataFrame([estimate(estimate=45.0), estimate(question="crossover", population="prior_failure",
                                                           failed_pathway="TNF", pair_key="a", estimate=80.0)])
    out = disease_labels(rows, [], "responder", 3)
    assert (out["how_solved_40"], out["how_solved_50"]) == ("solved_by_one_drug", "unsolved")


def test_an_event_stack_multiplies_hazard_ratios_in_position_order():
    rows = pd.DataFrame([estimate(question="events", measure="hazard_ratio", estimate=hr, stack_position=i + 1,
                                  regimen=f"d{i}") for i, hr in enumerate([0.8, 0.7, 0.75])])
    out = disease_labels(rows, [], "event", 3)
    assert out["stack_effect"] == pytest.approx(1 - 0.8 * 0.7 * 0.75, abs=1e-3)
    assert (out["how_solved_50"], out["best_one_drug_effect"]) == ("solved_by_stacking", 0.3)
    assert out["why_not_one_drug"] == "cant_tell"


def test_a_multi_drug_regimen_against_placebo_is_the_stack_and_an_add_on_is_not():
    rows = pd.DataFrame([estimate(estimate=30.0), estimate(one_drug=False, estimate=55.0, regimen="a + b"),
                         estimate(one_drug=False, population="on_background", estimate=70.0)])
    out = disease_labels(rows, [], "responder", 3)
    assert (out["how_solved_50"], out["stack"]) == ("solved_by_stacking", "a + b")


def test_retained_effect_is_prior_failure_over_naive_per_comparison():
    rows = pd.DataFrame([estimate(estimate=20.0)]
                        + [estimate(question="crossover", population=p, failed_pathway="TNF" if p != "naive" else None,
                                    pair_key=k, estimate=e)
                           for k, p, e in [("a", "prior_failure", 10.0), ("a", "naive", 25.0),
                                           ("b", "prior_failure", 12.0), ("b", "naive", 30.0)]])
    pairs = crossover_pairs(rows)
    assert sorted(pairs.retained) == pytest.approx([0.4, 0.4])
    winning = [{"relation": "parallel", "result": "met_primary", "stopped_for_safety": False}]
    assert disease_labels(rows, winning, "responder", 3)["why_not_one_drug"] == "several_targets"
    assert disease_labels(rows, [], "responder", 3)["why_not_one_drug"] == "cant_tell"


def test_a_subgroup_estimate_does_not_solve_a_disease():
    rows = pd.DataFrame([estimate(estimate=30.0), estimate(estimate=70.0, subgroup=True)])
    assert disease_labels(rows, [], "responder", 3)["how_solved_50"] == "unsolved"


def test_a_subgroup_stack_position_takes_the_whole_trial_estimate_of_its_pathway():
    hr = {"question": "events", "measure": "hazard_ratio"}
    rows = pd.DataFrame([estimate(**hr, estimate=0.8, stack_position=1, pathways=["RAS"]),
                         estimate(**hr, estimate=0.4, stack_position=2, pathways=["MR"], subgroup=True),
                         estimate(**hr, estimate=0.82, pathways=["MR"], source_kind="trial"),
                         estimate(**hr, estimate=0.77, pathways=["MR"], source_kind="pooled_trials")])
    out = disease_labels(rows, [], "event", 3)
    assert out["stack_effect"] == pytest.approx(1 - 0.8 * 0.77, abs=1e-3)
    assert out["best_one_drug_effect"] == pytest.approx(0.23)


def test_the_fda_sensitivity_leaves_out_drugs_without_a_label():
    responses = pd.DataFrame([estimate(drugs=["netakimab"], estimate=64.0, regimen="netakimab"),
                              estimate(drugs=["bimekizumab"], estimate=34.0, regimen="bimekizumab")])
    combos = pd.DataFrame(columns=["mondo_id", "relation", "result", "stopped_for_safety"])
    row = label_table(responses, combos, {"bimekizumab"},
                      {PSORIASIS: Endpoint("psoriasis", "responder", "PASI 90", "12-16", True, 3)},
                      {PSORIASIS: "original"}, {PSORIASIS: {"bimekizumab"}}) \
        .set_index("mondo_id").loc[PSORIASIS]
    assert bool(row.original_set)
    assert (row.how_solved_50, row.how_solved_50_fda_approved_only) == ("solved_by_one_drug", "unsolved")
    assert row.best_one_drug_fda_approved_only == "bimekizumab"
    assert (row.best_labelled_drug, row.best_labelled_effect) == ("bimekizumab", 0.34)


def test_a_rate_stack_reads_like_an_event_stack_and_cannot_tell_why():
    rows = pd.DataFrame([estimate(question="rates", measure="rate_ratio", estimate=rr, stack_position=i + 1,
                                  regimen=f"d{i}") for i, rr in enumerate([0.6, 0.7])])
    out = disease_labels(rows, [{"relation": "parallel", "result": "met_primary", "stopped_for_safety": False}], "rate", 3)
    assert out["stack_effect"] == pytest.approx(1 - 0.6 * 0.7, abs=1e-3)
    assert (out["how_solved_50"], out["best_one_drug_effect"], out["why_not_one_drug"]) == (
        "solved_by_stacking", 0.4, "cant_tell")


def test_a_mean_change_disease_cannot_be_compared_and_shows_its_largest_smd():
    smd = {"question": "smd", "measure": "smd"}
    rows = pd.DataFrame([estimate(**smd, estimate=0.3, regimen="a"), estimate(**smd, estimate=0.55, regimen="b"),
                         estimate(**smd, estimate=0.9, regimen="a + b", one_drug=False)])
    out = disease_labels(rows, [], "mean_change", 3)
    assert (out["how_solved_50"], out["best_one_drug"], out["best_smd"]) == ("cant_compare", "b", 0.55)
    assert (out["best_one_drug_effect"], out["why_not_one_drug"], out["estimated"]) == (None, "cant_tell", False)


def test_a_mean_change_disease_with_estimated_shares_is_labelled_on_them_and_flagged():
    smd = {"question": "smd", "measure": "smd"}
    rows = pd.DataFrame([estimate(**smd, estimate=0.9, regimen="a"), estimate(estimate=42.0, regimen="a"),
                         estimate(estimate=55.0, regimen="b")])
    out = disease_labels(rows, [], "mean_change", 3)
    assert (out["how_solved_50"], out["how_solved_60"], out["estimated"]) == ("solved_by_one_drug", "unsolved", True)
    assert (out["best_one_drug"], out["best_one_drug_effect"], out["best_smd"]) == ("b", 0.55, 0.9)
    assert out["why_not_one_drug"] is None
    unsolved = disease_labels(rows.iloc[:2], [], "mean_change", 1)
    assert (unsolved["how_solved_50"], unsolved["why_not_one_drug"]) == ("unsolved", "not_assessed")


def test_mean_change_crossover_reads_retained_effect_on_standardised_mean_differences():
    x = {"question": "smd_crossover", "measure": "smd", "pair_key": "k"}
    rows = pd.DataFrame([estimate(question="smd", measure="smd", estimate=0.4, regimen="a"),
                         estimate(**x, population="prior_failure", failed_pathway="TNF", estimate=0.36, regimen="b"),
                         estimate(**x, estimate=0.4, regimen="b")])
    out = disease_labels(rows, [], "mean_change", 2)
    assert (out["crossover_pairs"], out["median_retained"], out["why_not_one_drug"]) == (1, 0.9, "different_patients")


def test_one_approved_pathway_gets_how_solved_and_no_why():
    out = disease_labels(pd.DataFrame([estimate(estimate=30.0)]), [], "responder", 1)
    assert (out["how_solved_50"], out["why_not_one_drug"]) == ("unsolved", "not_assessed")


def test_the_universe_counts_each_atlas_disease_once():
    ids = ("pso", "dup", "nc", "none", "eye", "pem", "ad")
    universe = pd.DataFrame([{"mondo_id": m, "disease": m, "area": "autoimmune", "n_programs": 1,
                              "source": "older" if m == "old" else "atlas"} for m in ids + ("old",)])
    approved = pd.DataFrame({"mondo_id": list(ids[:3] + ids[4:]), "moiety_id": [1, 2, 3, 4, 5, 6],
                             "kind": ["specific"] * 6, "pathways": [["IL-17"], ["IL-17"], ["TNF"], ["TNF"],
                                                                     ["B cells"], ["AChE"]]})
    rows = [("pso", "labelled", None, None, "responder"), ("dup", "same_patients", "pso", None, None),
            ("nc", "not_comparable", None, None, None), ("eye", "umbrella", None, "nc; pso", None),
            ("pem", "no_controlled_evidence", None, None, None), ("ad", "labelled", None, None, "mean_change")]
    short = pd.DataFrame([{"mondo_id": m, "original_set": False, "cohort": "remaining", "status": s,
                           "tier": "fewer_than_three", "duplicate_of": d, "parts": p, "endpoint_type": k,
                           "endpoint": None} for m, s, d, p, k in rows])

    def label(m, how, estimated):
        return {"mondo_id": m, "how_solved_50": how, "how_solved_40": how, "how_solved_60": "unsolved",
                "estimated": estimated, "why_not_one_drug": None, "best_one_drug": "x", "best_one_drug_effect": 0.55,
                "best_smd": None, "stack": None, "stack_effect": None, "best_labelled_drug": None,
                "best_labelled_effect": None, "stack_drugs": None}
    labels = pd.DataFrame([label("pso", "solved_by_one_drug", False), label("ad", "solved_by_one_drug", True)])
    u = universe_table(universe, approved, short, labels).set_index("mondo_id")
    assert u.outcome_50.dropna().to_dict() == {"pso": "solved_by_one_drug", "nc": "cant_compare",
                                               "none": "no_approved_drug", "pem": "no_controlled_evidence",
                                               "ad": "solved_by_one_drug", "old": "no_current_label"}
    assert (u.loc["pso", "outcome_60"], u.loc["none", "tier"], u.loc["dup", "counted_under"]) == (
        "unsolved_with_drugs", "no_approved_drug", "pso")
    assert (u.loc["eye", "counted_under"], bool(u.loc["ad", "estimated"])) == ("nc; pso", True)
    counts = universe_counts(u.reset_index())
    assert (counts["counted_once"], counts["outcome_50"]["solved_by_one_drug"]) == (6, 2)
    before = universe_counts(without_estimated(u.reset_index()))
    assert (before["outcome_50"]["solved_by_one_drug"], before["outcome_50"]["cant_compare"]) == (1, 2)
