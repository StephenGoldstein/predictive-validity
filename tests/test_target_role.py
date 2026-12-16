import pandas as pd

from report import disease_landscape


def test_programs_take_recorded_kinds_then_the_reading_then_unknown(monkeypatch):
    programs = pd.DataFrame([
        {"program_id": 1, "mondo_id": "M:1", "moiety_id": 10, "modality": "small_molecule", "target_kind": "human_protein",
         "approved": True},
        {"program_id": 2, "mondo_id": "M:1", "moiety_id": 11, "modality": "vaccine", "target_kind": "pathogen",
         "approved": None},
        {"program_id": 3, "mondo_id": "M:1", "moiety_id": 12, "modality": "small_molecule",
         "target_kind": "no_single_target", "approved": False},
        {"program_id": 4, "mondo_id": "M:1", "moiety_id": 13, "modality": "monoclonal_antibody",
         "target_kind": "human_protein", "approved": False},
        {"program_id": 5, "mondo_id": "M:1", "moiety_id": 14, "modality": "small_molecule", "target_kind": "unknown",
         "approved": False},
        {"program_id": 6, "mondo_id": "M:2", "moiety_id": 10, "modality": "small_molecule", "target_kind": "human_protein",
         "approved": False},
    ])
    read = pd.DataFrame([{"moiety_id": 10, "mondo_id": "M:1", "role": "disease_target"},
                         {"moiety_id": 13, "mondo_id": "M:1", "role": "general_target"},
                         {"moiety_id": 10, "mondo_id": "M:2", "role": "general_target"}])
    monkeypatch.setattr(disease_landscape.frame, "query", lambda *_: programs)
    monkeypatch.setattr(disease_landscape.target_role, "roles", lambda: read)
    t = pd.DataFrame({"mondo_id": ["M:1", "M:2"], "genetics": ["cancer", "complex"]})

    p = disease_landscape.drugs(t).set_index("program_id")

    assert p.target_role.to_dict() == {1: "disease target", 2: "pathogen", 3: "no single target",
                                       4: "general target", 5: "unknown", 6: "general target"}
    assert p.approved.tolist() == [True, False, False, False, False, False]


def test_burden_counts_each_cause_once_shared_among_its_programs():
    from report.disease_burden import weighted
    c = pd.DataFrame({"code": [1, 2], "dalys": [300.0, 100.0]})
    p = pd.DataFrame({"genetics": ["complex", "complex", "complex", "monogenic", "complex"],
                      "target_role": ["disease target", "general target", "general target", "disease target",
                                      "general target"],
                      "code": [1, 1, 1, 2, 0]})

    r = weighted(p, c).set_index("genetics")

    assert r.loc["complex", "dalys"] == 300.0 and r.loc["monogenic", "dalys"] == 100.0
    assert r.loc["complex", "programs"] == 3  # the program on no GHE cause carries no weight
    assert abs(r.loc["complex", "disease target"] - 1 / 3) < 1e-9
    assert r.loc["monogenic", "disease target"] == 1.0


def test_map_burden_gives_each_disease_its_share_of_its_cause():
    from report.disease_burden import by_status
    c = pd.DataFrame({"code": [1], "dalys": [100.0]})
    t = pd.DataFrame({"mondo_id": ["A", "B", "C", "D"], "genetics": ["monogenic", "monogenic", "complex", "complex"],
                      "family_status": ["never_tried", "approved", "approved", "approved"], "code": [1, 1, 1, 0],
                      "share": [0.05, 0.05, 0.9, None]})

    s = by_status(t, c).set_index(["genetics", "family_status"])

    assert s.dalys.round(6).to_dict() == {("complex", "approved"): 90.0, ("monogenic", "approved"): 5.0,
                                          ("monogenic", "never_tried"): 5.0}


def test_named_diseases_take_their_share_and_the_rest_is_spread_evenly(monkeypatch):
    from pipeline import disease_burden
    monkeypatch.setattr(disease_burden, "causes", lambda: pd.DataFrame({"code": [1, 2], "dalys": [100, 10]}))
    monkeypatch.setattr(disease_burden, "distinct_under", lambda _c: pd.DataFrame(
        {"mondo_id": ["common", "rare1", "rare2", "alone"], "label": ["", "", "", ""], "code": [1, 1, 1, 2]}))
    decided = pd.DataFrame({"key": ["1", "2"], "parsed_output": [
        {"shares": [{"mondo_id": "common", "percent": 90}], "rest_percent": 10, "unlisted_percent": 0, "reason": ""},
        {"shares": [], "rest_percent": 100, "unlisted_percent": 0, "reason": ""}]})
    monkeypatch.setattr(disease_burden.llm, "latest_decisions", lambda *_: decided)

    s = disease_burden.shares().set_index("mondo_id").share

    assert s.round(6).to_dict() == {"common": 0.9, "rare1": 0.05, "rare2": 0.05, "alone": 1.0}


def test_each_disease_counts_once_per_origin_and_approved_diseases_apart():
    from report.disease_burden import by_origin, distinct_of
    descendants = pd.DataFrame({"mondo_id": ["P", "P", "G"], "descendant": ["S", "P", "P"]})
    to_distinct = distinct_of({"S", "P", "X"}, {"P"}, descendants)
    assert to_distinct == {"S": "P", "P": "P"}
    targets = pd.DataFrame({"origin": ["genetics", "genetics", "genetics", "tissue"],
                            "disease": ["P", "P", "Q", None], "approved": [True, False, False, True]})

    r = by_origin(targets, pd.Series({"P": 10.0, "Q": 5.0})).set_index("origin")

    assert r.loc["genetics", ["targets", "diseases", "dalys", "diseases_approved", "dalys_approved"]].tolist() == \
        [3, 2, 15.0, 1, 10.0]
    assert "tissue" not in r.index
