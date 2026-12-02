import pytest

import math

from pipeline.single_target import (Endpoint, arm_sd, check_estimates, check_mcid, combination_beats_single,
                                    endpoint_row, estimated_estimates, estimated_share, how_solved,
                                    partner_works_alone, questions, responder_share, retrieved_source,
                                    same_patient_groups, stacked_rrr, success_regimen, targetless, tier,
                                    validate_combos, validate_conversion, validate_endpoint, validate_merge,
                                    validate_pathway, validate_regimen, validate_resolution, why_not_one_drug)


def test_one_drug_reaching_half_solves_the_disease():
    assert how_solved("responder", [0.70, 0.30], stack=None) == "solved_by_one_drug"


def test_a_stack_reaching_half_when_no_single_drug_does_is_solved_by_stacking():
    assert how_solved("responder", [0.25, 0.30], stack=1 - 0.70 * 0.80 * 0.75 * 0.80) == "solved_by_stacking"


def test_neither_reaching_half_is_unsolved():
    assert how_solved("responder", [0.20], stack=0.35) == "unsolved"
    assert how_solved("responder", [], stack=None) == "unsolved"


def test_the_sensitivity_threshold_moves_the_line():
    assert how_solved("responder", [0.46], stack=None) == "unsolved"
    assert how_solved("responder", [0.46], stack=None, solved_at=0.40) == "solved_by_one_drug"


def test_stacked_risk_reduction_multiplies_the_add_on_hazard_ratios():
    assert stacked_rrr([0.5, 0.8]) == pytest.approx(0.6)


def test_effect_that_survives_a_switch_means_different_patients():
    assert why_not_one_drug("responder", "three_or_more", [0.8, 0.9, 0.6], combination_beats_single=False) == "different_patients"


def test_several_targets_needs_both_lost_effect_and_a_winning_combination():
    assert why_not_one_drug("responder", "three_or_more", [0.3, 0.4], combination_beats_single=True) == "several_targets"
    assert why_not_one_drug("responder", "three_or_more", [0.3, 0.4], combination_beats_single=False) == "cant_tell"


def test_a_winning_combination_without_crossover_data_cannot_tell():
    assert why_not_one_drug("responder", "three_or_more", [], combination_beats_single=True) == "cant_tell"


@pytest.mark.parametrize("kind", ["event", "rate"])
def test_an_event_or_rate_disease_cannot_tell_whatever_it_is_given(kind):
    assert why_not_one_drug(kind, "three_or_more", [0.9, 0.95], combination_beats_single=False) == "cant_tell"
    assert why_not_one_drug(kind, "three_or_more", [0.2], combination_beats_single=True) == "cant_tell"


def test_retained_effect_between_the_thresholds_cannot_tell():
    assert why_not_one_drug("responder", "three_or_more", [0.6], combination_beats_single=True) == "cant_tell"


def test_a_specific_mechanism_names_one_to_three_pathways():
    validate_pathway({}, {"kind": "specific", "pathways": ["IL-17"]})
    validate_pathway({}, {"kind": "broad", "pathways": []})
    with pytest.raises(ValueError):
        validate_pathway({}, {"kind": "specific", "pathways": []})
    with pytest.raises(ValueError):
        validate_pathway({}, {"kind": "broad", "pathways": ["MAPK"]})


def test_the_merge_maps_every_name_exactly_once():
    payload = {"names": [("IL-17", 3), ("IL17", 1)]}
    validate_merge(payload, {"names": [{"name": "IL-17", "canonical": ["IL-17"]},
                                       {"name": "IL17", "canonical": ["IL-17"]}]})
    with pytest.raises(ValueError):
        validate_merge(payload, {"names": [{"name": "IL-17", "canonical": ["IL-17"]}]})
    with pytest.raises(ValueError):
        validate_merge(payload, {"names": [{"name": "IL-17", "canonical": ["IL-17"]}, {"name": "IL17", "canonical": []}]})


def test_one_success_tested_alone_makes_the_target_work_alone():
    assert success_regimen(["combination", "add_on_background"], unread_approvals=1) == "alone"
    assert success_regimen(["monotherapy"], unread_approvals=0) == "alone"


def test_with_partner_needs_every_success_to_be_a_combination():
    assert success_regimen(["combination", "combination"], unread_approvals=0) == "with_partner"


def test_an_approval_with_no_trial_to_read_leaves_combinations_unknown():
    assert success_regimen(["combination"], unread_approvals=1) == "unknown"
    assert success_regimen([], unread_approvals=2) == "unknown"


def test_partners_work_alone_only_when_every_one_does():
    assert partner_works_alone([7, 8], works_alone={7, 8}) is True
    assert partner_works_alone([7, 8], works_alone={7}) is False
    assert partner_works_alone([7, None], works_alone={7}) is None
    assert partner_works_alone([8, None], works_alone={7}) is False


REGIMEN_RECORD = {"moiety_id": 1, "title": "Drug A plus drug B in psoriasis", "official_title": "", "summary": "",
                  "arms": "- A+B (EXPERIMENTAL): A 10 mg and B 5 mg",
                  "interventions": [{"name": "A", "type": "DRUG", "arms": [], "entities": [(1, "a")]},
                                    {"name": "B", "type": "DRUG", "arms": [], "entities": [(2, "b")]}]}


def test_a_combination_names_a_listed_partner_and_quotes_the_record():
    validate_regimen(REGIMEN_RECORD, {"regimen": "combination", "partner": "B", "partner_moiety_id": 2,
                                      "quote": "Drug A plus drug B"})
    validate_regimen(REGIMEN_RECORD, {"regimen": "monotherapy", "partner": None, "partner_moiety_id": None,
                                      "quote": "A 10 mg"})
    validate_regimen(REGIMEN_RECORD, {"regimen": "combination", "partner": "B", "partner_moiety_id": 2,
                                      "quote": "A+B (EXPERIMENTAL): ... B 5 mg"})
    for bad in ({"regimen": "combination", "partner": None, "partner_moiety_id": None, "quote": "A 10 mg"},
                {"regimen": "monotherapy", "partner": "B", "partner_moiety_id": None, "quote": "A 10 mg"},
                {"regimen": "combination", "partner": "B", "partner_moiety_id": 1, "quote": "A 10 mg"},
                {"regimen": "combination", "partner": "B", "partner_moiety_id": 3, "quote": "A 10 mg"},
                {"regimen": "combination", "partner": "B", "partner_moiety_id": 2, "quote": "A with C"},
                {"regimen": "combination", "partner": "B", "partner_moiety_id": 2, "quote": "A 10 mg ... C 5 mg"},
                {"regimen": "combination", "partner": "B", "partner_moiety_id": 2, "quote": "..."}):
        with pytest.raises(ValueError):
            validate_regimen(REGIMEN_RECORD, bad)


def trial(**kw):
    return {"relation": "parallel", "result": "met_primary", "stopped_for_safety": False, **kw}


def test_a_winning_two_pathway_trial_safe_to_use_beats_single():
    assert combination_beats_single([trial(result="missed_primary"), trial()])
    assert combination_beats_single([trial(relation="independent")])

def test_no_trials_or_only_losing_trials_do_not_beat_single():
    assert not combination_beats_single([])
    assert not combination_beats_single([trial(result="missed_primary")])

def test_a_win_stopped_or_abandoned_for_safety_does_not_count():
    assert not combination_beats_single([trial(stopped_for_safety=True)])

def test_more_of_one_pathway_is_not_two_pathways():
    assert not combination_beats_single([trial(relation="same_pathway")])


def combo_output(**kw):
    t = {"trial_name": "BE RADIANT", "nct_id": "NCT03536884", "pmid": "33891380", "year": 2021, "phase": "3",
         "n_randomised": 743, "two_pathway_arm": "bimekizumab", "one_pathway_arm": "secukinumab",
         "comparator_pathways": ["IL-17"], "added_pathway": "IL-17", "design": "head_to_head_multi_pathway",
         "relation": "same_pathway", "primary_endpoint": "PASI 100 wk 16", "result": "met_primary",
         "effect_measure": "risk_difference", "effect": 12.7, "ci_low": 5.8, "ci_high": 19.6, "effect_text": "",
         "limited_by": "none", "stopped_for_safety": False, "sources": ["https://pubmed.ncbi.nlm.nih.gov/33891380/"],
         "quote": "", **kw}
    return {"trials": [t], "retrieved_urls": ["https://pubmed.ncbi.nlm.nih.gov/33891380"]}

def test_a_trial_read_from_retrieved_pages_is_valid():
    validate_combos({}, combo_output())
    validate_combos({}, combo_output(nct_id=None))

def test_a_source_cut_short_stands_for_the_retrieved_url_it_begins():
    long = "https://www.researchgate.net/publication/371368790_Plain_language_summary_of_results_from_ORION-11"
    assert retrieved_source(long[:80], [long]) == long
    assert retrieved_source("https://pubmed.ncbi.nlm.nih.gov/33891380/", [long]) is None
    assert retrieved_source("https://www.r", [long]) is None


@pytest.mark.parametrize("bad", [
    {"sources": ["https://example.org/not-retrieved"]},
    {"sources": []},
    {"nct_id": None, "pmid": None},
    {"nct_id": "NCT123"},
    {"relation": "parallel"},  # the added pathway is already the comparator's
    {"ci_low": 20.0, "ci_high": 5.0},
])

def test_a_trial_without_retrieved_sources_or_with_inconsistent_fields_is_rejected(bad):
    with pytest.raises(ValueError):
        validate_combos({}, combo_output(**bad))

def test_a_trial_listed_twice_is_rejected():
    out = combo_output()
    out["trials"] *= 2
    with pytest.raises(ValueError):
        validate_combos({}, out)


NAMES = {"il-17": "IL-17", "tnf": "TNF", "jak-stat": "JAK-STAT"}
PUBMED = "https://pubmed.ncbi.nlm.nih.gov/27028914"


def est(**kw):
    e = {"regimen": "baricitinib", "drugs": ["baricitinib"], "pathways": ["JAK-STAT"], "one_drug": True,
         "endpoint": "ACR50 wk 12", "measure": "share", "population": "naive", "failed_pathway": None,
         "background_pathways": [], "stack_position": None, "pair_key": None, "estimate": 20.9, "ci_low": None,
         "ci_high": None, "trial_weeks": 12, "per_unit": None, "source_kind": "trial", "source_name": "RA-BUILD",
         "pmid": "27028914", "sources": [PUBMED + "/"], "quote": "", "derivation": ""}
    return {**e, **kw}


def answer(*estimates):
    return {"estimates": list(estimates), "retrieved_urls": [PUBMED]}


def test_a_crossover_comparison_is_one_prior_failure_and_one_naive_row_on_one_endpoint():
    prior = est(population="prior_failure", failed_pathway="TNF", pair_key="bari", estimate=12.1)
    check_estimates("crossover", answer(prior, est(pair_key="bari")), NAMES)
    with pytest.raises(ValueError):
        check_estimates("crossover", answer(prior), NAMES)
    with pytest.raises(ValueError):
        check_estimates("crossover", answer(prior, est(pair_key="bari", endpoint="ACR20 wk 12")), NAMES)


def test_pathway_names_must_be_canonical_in_any_case():
    check_estimates("response", answer(est(pathways=["jak-stat"])), NAMES)
    with pytest.raises(ValueError):
        check_estimates("response", answer(est(pathways=["JAK1"])), NAMES)


def test_an_event_stack_numbers_its_positions_from_one():
    hr = {"measure": "hazard_ratio", "estimate": 0.75}
    check_estimates("events", answer(est(**hr, stack_position=1), est(**hr, stack_position=2)), NAMES)
    with pytest.raises(ValueError):
        check_estimates("events", answer(est(**hr, stack_position=2)), NAMES)


@pytest.mark.parametrize("question, bad", [
    ("response", {"sources": ["https://example.org/not-retrieved"]}),
    ("response", {"measure": "hazard_ratio", "estimate": 0.8}),  # a responder question takes shares
    ("response", {"population": "prior_failure", "failed_pathway": "TNF"}),
    ("response", {"one_drug": True, "pathways": ["IL-17", "TNF", "JAK-STAT", "IL-17 "]}),
    ("events", {"measure": "hazard_ratio", "estimate": -0.2}),
    ("pair", {"measure": "odds_ratio", "estimate": 0.5, "population": "lifelong_genetic"}),  # not from an MR study
])
def test_an_estimate_breaking_its_question_rules_is_rejected(question, bad):
    with pytest.raises(ValueError):
        check_estimates(question, answer(est(**bad)), NAMES)


def test_a_mendelian_randomisation_estimate_needs_no_drug():
    mr = est(regimen="genetically lower LDL cholesterol", drugs=[], pathways=[], measure="odds_ratio", estimate=0.5,
             population="lifelong_genetic", source_kind="mendelian_randomisation")
    check_estimates("pair", answer(mr), NAMES)
    with pytest.raises(ValueError):
        check_estimates("pair", answer({**mr, "population": "naive", "source_kind": "trial"}), NAMES)


def test_a_rate_stack_numbers_its_positions_from_one_and_takes_rate_ratios_only():
    rr = {"measure": "rate_ratio", "estimate": 0.5}
    check_estimates("rates", answer(est(**rr, stack_position=1), est(**rr, stack_position=2)), NAMES)
    with pytest.raises(ValueError):
        check_estimates("rates", answer(est(measure="hazard_ratio", estimate=0.5)), NAMES)
    with pytest.raises(ValueError):
        check_estimates("response", answer(est(**rr)), NAMES)


ENDPOINT_PAYLOAD = {"others": ["MONDO:0005083: psoriasis", "MONDO:0001134: essential hypertension"]}


def endpoint(**kw):
    return {"endpoint_type": "rate", "endpoint": "annualised exacerbation rate", "weeks": "trial length",
            "same_patients_as": None, "reason": "", "sources": [PUBMED + "/"], "retrieved_urls": [PUBMED], **kw}


def test_an_endpoint_is_named_unless_the_disease_is_not_comparable():
    validate_endpoint(ENDPOINT_PAYLOAD, endpoint())
    validate_endpoint(ENDPOINT_PAYLOAD, endpoint(endpoint_type="not_comparable", endpoint=None, weeks=None))
    for bad in ({"endpoint_type": "not_comparable"}, {"endpoint": None}, {"weeks": " "},
                {"sources": ["https://example.org/not-retrieved"]}, {"sources": []},
                {"same_patients_as": "MONDO:0000001"}):
        with pytest.raises(ValueError):
            validate_endpoint(ENDPOINT_PAYLOAD, endpoint(**bad))
    validate_endpoint(ENDPOINT_PAYLOAD, endpoint(same_patients_as="MONDO:0001134"))


def test_diseases_naming_the_same_patients_are_counted_under_the_original_else_the_highest_ranked():
    edges = {"hypertensive": "essential", "resistant": None, "chf": "systolic", "systolic": "chf", "dkd": None}
    kept = same_patient_groups(edges, original={"essential"}, rank={"chf": (5, 10), "systolic": (4, 99)})
    assert kept == {"hypertensive": "essential", "systolic": "chf"}


def test_a_disease_tier_follows_its_approved_pathways():
    assert [tier(n) for n in (None, 0, 2, 3, 7)] == ["no_approved_drug", "fewer_than_three", "fewer_than_three",
                                                     "three_or_more", "three_or_more"]


def test_mean_changes_without_estimated_shares_cannot_be_compared_and_axis_two_is_not_assessed():
    assert how_solved("mean_change", [], stack=None) == "cant_compare"
    assert how_solved("mean_change", [0.55], stack=None) == "solved_by_one_drug"
    assert how_solved("mean_change", [0.2], stack=None) == "unsolved"
    assert why_not_one_drug("mean_change", "three_or_more", [0.9], combination_beats_single=False) == "not_assessed"


def test_fewer_than_three_pathways_reads_axis_one_only():
    assert how_solved("responder", [0.6], stack=None) == "solved_by_one_drug"
    assert why_not_one_drug("responder", "fewer_than_three", [0.9, 0.9], combination_beats_single=True) == \
        "not_assessed"


def test_crossover_is_asked_only_with_three_or_more_pathways():
    def e(kind, t):
        return Endpoint("d", kind, "x", "12", False, t)
    assert questions(e("responder", "three_or_more")) == ("response", "crossover")
    assert questions(e("responder", "fewer_than_three")) == ("response",)
    assert questions(e("rate", "fewer_than_three")) == ("rates",)
    assert questions(e("mean_change", "three_or_more")) == ("smd", "mcid")


def test_a_standardised_mean_difference_may_be_negative_but_not_implausible():
    smd = {"measure": "smd", "estimate": -0.1}
    check_estimates("smd", answer(est(**smd)), NAMES)
    for bad in ({"measure": "smd", "estimate": 7.0}, {"measure": "share", "estimate": 20.0}):
        with pytest.raises(ValueError):
            check_estimates("smd", answer(est(**bad)), NAMES)
    with pytest.raises(ValueError):
        check_estimates("response", answer(est(**smd)), NAMES)


def conversion(**kw):
    return {"endpoint_type": "responder", "endpoint": "MADRS response (50% or greater reduction)", "weeks": "6-8",
            "reason": "converted", "sources": [PUBMED + "/"], "retrieved_urls": [PUBMED], **kw}


def test_a_conversion_names_its_endpoint_unless_neither_is_reported():
    validate_conversion({}, conversion())
    validate_conversion({}, conversion(endpoint_type="mean_change", endpoint="change in MADRS total"))
    validate_conversion({}, conversion(endpoint_type="not_comparable", endpoint=None, weeks=None, sources=[]))
    for bad in ({"endpoint": None}, {"endpoint_type": "not_comparable"}, {"sources": ["https://example.org/x"]},
                {"sources": []}):
        with pytest.raises(ValueError):
            validate_conversion({}, conversion(**bad))


def resolution(**kw):
    return {"resolution": "main_goal", "endpoint_type": "responder", "endpoint": "serum urate below 6 mg/dL",
            "weeks": "24-52", "parts": [], "reason": "resolved", "sources": [PUBMED + "/"],
            "retrieved_urls": [PUBMED], **kw}


def test_the_last_decision_settles_a_disease_and_gives_its_reason():
    nc = (7, endpoint(endpoint_type="not_comparable", endpoint=None, weeks=None, reason="mean changes only"))
    row = endpoint_row("M:1", "depression", "three_or_more", nc, None, (9, conversion()))
    assert row[3:8] == ("labelled", "three_or_more", "responder", "MADRS response (50% or greater reduction)", "6-8")
    assert (row[8], row[11], row[12], row[13], row[14]) == ("converted", 7, 9, None, None)
    neither = (9, conversion(endpoint_type="not_comparable", endpoint=None, weeks=None, reason="x", sources=[]))
    goal = endpoint_row("M:1", "gout", "three_or_more", nc, None, neither, (11, resolution()))
    assert (goal[3], goal[5], goal[6], goal[8], goal[12], goal[14]) == (
        "labelled", "responder", "serum urate below 6 mg/dL", "resolved", 9, 11)
    hae = endpoint_row("M:1", "angioedema", "fewer_than_three", nc, None, neither,
                       (11, resolution(endpoint_type="rate", endpoint="attack rate")))
    assert (hae[5], hae[7]) == ("rate", "trial length")
    scale = endpoint_row("M:1", "x", "fewer_than_three", nc, None, neither,
                         (11, resolution(resolution="mean_change", endpoint_type=None, endpoint="change in IgE")))
    assert (scale[3], scale[5], scale[6]) == ("labelled", "mean_change", "change in IgE")
    umbrella = endpoint_row("M:1", "eye disorder", "fewer_than_three", nc, None, neither,
                            (11, resolution(resolution="umbrella", endpoint_type=None, endpoint=None, weeks=None,
                                            parts=["M:9", "M:8"], sources=[])))
    assert (umbrella[3], umbrella[5], umbrella[10], umbrella[13]) == ("umbrella", None, [PUBMED], ["M:8", "M:9"])
    none = endpoint_row("M:1", "pemphigus", "fewer_than_three", nc, None, neither,
                        (11, resolution(resolution="no_controlled_evidence", endpoint_type=None, endpoint=None,
                                        weeks=None)))
    assert (none[3], none[5], none[13]) == ("no_controlled_evidence", None, None)
    kept = endpoint_row("M:1", "x", "fewer_than_three", nc, None, neither,
                        (11, resolution(resolution="not_comparable", endpoint_type=None, endpoint=None, weeks=None,
                                        reason="still not")))
    assert (kept[3], kept[5], kept[8]) == ("not_comparable", None, "still not")
    rate = endpoint_row("M:2", "asthma", "fewer_than_three", (3, endpoint()), None, None)
    assert (rate[3], rate[5], rate[7], rate[12]) == ("labelled", "rate", "trial length", None)
    same = endpoint_row("M:3", "hypertensive disorder", "fewer_than_three", (3, endpoint()), "M:4", None)
    assert (same[3], same[5], same[9]) == ("same_patients", None, "M:4")


def test_an_empty_answer_needs_a_search_unless_no_labelled_drug_has_a_pathway():
    empty = {"estimates": [], "retrieved_urls": []}
    with pytest.raises(ValueError):
        check_estimates("response", empty, NAMES, targetless(["moxifloxacin (pathway not resolved)", "a (TNF)"]))
    check_estimates("response", empty, NAMES, targetless(["moxifloxacin (pathway not resolved)"]))
    with pytest.raises(ValueError):
        check_estimates("response", {**answer(est()), "retrieved_urls": []}, NAMES, may_be_empty=True)


RESOLUTION_PAYLOAD = {"mondo_id": "M:1", "atlas": ["M:1: eye disorder", "M:2: uveitis", "M:3: glaucoma"]}


def test_a_resolution_names_what_its_kind_needs():
    validate_resolution(RESOLUTION_PAYLOAD, resolution())
    validate_resolution(RESOLUTION_PAYLOAD, resolution(resolution="mean_change", endpoint_type=None))
    validate_resolution(RESOLUTION_PAYLOAD, resolution(resolution="umbrella", endpoint_type=None, endpoint=None,
                                                       weeks=None, parts=["M:2", "M:3"], sources=[]))
    validate_resolution(RESOLUTION_PAYLOAD, resolution(resolution="no_controlled_evidence", endpoint_type=None,
                                                       endpoint=None, weeks=None))
    validate_resolution(RESOLUTION_PAYLOAD, resolution(resolution="not_comparable", endpoint_type=None,
                                                       endpoint=None, weeks=None, sources=[]))
    for bad in ({"endpoint_type": None}, {"weeks": None}, {"sources": []}, {"parts": ["M:2"]},
                {"sources": ["https://example.org/x"]},
                {"resolution": "umbrella", "endpoint_type": None, "endpoint": None, "weeks": None, "parts": ["M:1"]},
                {"resolution": "umbrella", "endpoint_type": None, "endpoint": None, "weeks": None, "parts": ["M:7"]},
                {"resolution": "no_controlled_evidence", "endpoint_type": None, "endpoint": None, "weeks": None,
                 "sources": []},
                {"resolution": "mean_change", "endpoint_type": "responder"}):
        with pytest.raises(ValueError):
            validate_resolution(RESOLUTION_PAYLOAD, resolution(**bad))


def test_an_arm_sd_comes_from_the_sd_else_the_standard_error_else_the_confidence_interval():
    assert arm_sd(100, 6.0, 0.1, 1.0, 2.0) == 6.0
    assert arm_sd(100, None, 0.5, 1.0, 2.0) == pytest.approx(5.0)
    # Cochrane handbook 6.5.2.2: sqrt(n) x width / (2 t), t on n - 1 degrees of freedom (1.984 for n = 100)
    assert arm_sd(100, None, None, -8.0, -4.0) == pytest.approx(10 * 4 / (2 * 1.9842), rel=1e-3)
    assert arm_sd(100, None, None, None, None) is None


def test_the_share_reaching_the_mcid_is_the_normal_tail_beyond_it():
    assert responder_share(5.0, 4.0, 5.0) == pytest.approx(0.5)
    assert responder_share(9.0, 4.0, 5.0) == pytest.approx(0.8413, abs=1e-4)
    # drug arm improves 9 (SD 4), placebo 3 (SD 4), MCID 5: 84.1% vs 30.9%, 53.2 points
    assert estimated_share((9.0, 4.0), (3.0, 4.0), 5.0) == pytest.approx(84.134 - 30.854, abs=1e-2)


def mcid_answer(**kw):
    e = {"regimen": "dupilumab", "drugs": ["dupilumab"], "pathways": ["TNF"], "one_drug": True,
         "endpoint": "TNSS wk 12", "population": "naive", "background_pathways": [], "trial_weeks": 12,
         "source_kind": "trial", "source_name": "T", "pmid": None, "sources": [PUBMED], "quote": "", "derivation": "",
         "arm_mean_change": -9.0, "arm_n": 100, "arm_sd": 4.0, "arm_se": None, "arm_ci_low": None, "arm_ci_high": None,
         "placebo_mean_change": -3.0, "placebo_n": 100, "placebo_sd": None, "placebo_se": 0.4,
         "placebo_ci_low": None, "placebo_ci_high": None}
    out = {"mcid": 5.0, "improvement_is": "decrease", "mcid_source_name": "Barnes 2010", "mcid_quote": "MCID 5",
           "mcid_sources": [PUBMED], "estimates": [e], "retrieved_urls": [PUBMED]}
    out["estimates"] = [{**e, **{k: v for k, v in kw.items() if k not in out}}]
    return {**out, **{k: v for k, v in kw.items() if k in out}}


def test_an_mcid_decision_becomes_a_placebo_adjusted_estimated_share():
    out = mcid_answer()
    check_mcid(out, NAMES)
    [e] = estimated_estimates(out)
    assert (e["measure"], e["population"], e["mcid"]) == ("share", "naive", 5.0)
    assert e["arms"] == {"arm": (9.0, 4.0, 100), "placebo": (3.0, pytest.approx(4.0), 100)}
    assert e["estimate"] == pytest.approx(53.28, abs=0.01)
    up = estimated_estimates(mcid_answer(improvement_is="increase", arm_mean_change=9.0, placebo_mean_change=3.0))
    assert up[0]["estimate"] == pytest.approx(e["estimate"])


def test_an_mcid_decision_needs_a_sourced_mcid_and_usable_arms():
    check_mcid(mcid_answer(mcid=None, mcid_source_name=None, mcid_quote=None, mcid_sources=[], estimates=[]), NAMES)
    for bad in ({"mcid": None}, {"mcid": -1.0}, {"mcid_sources": ["https://example.org/x"]}, {"mcid_sources": []},
                {"placebo_se": None}, {"arm_n": 0}, {"arm_sd": 0.0}, {"pathways": ["Not a pathway"]},
                {"sources": []}):
        with pytest.raises(ValueError):
            check_mcid(mcid_answer(**bad), NAMES)
    assert math.isfinite(estimated_estimates(mcid_answer())[0]["estimate"])
