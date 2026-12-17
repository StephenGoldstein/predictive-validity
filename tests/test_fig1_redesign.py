"""Reproducibility, idempotency, and dual-loader tests for the redesigned Fig. 1 (panels a–c)."""
from __future__ import annotations

import json
import os
import shutil

import pandas as pd

from report import paper_figures as pf


def test_fig1_offline_reproducibility_and_idempotency(tmp_path, monkeypatch):
    """fig1() reproduces deterministically offline from committed fig1.values.csv and is idempotent."""
    src_csv = os.path.join(pf.PAPER, "fig1.values.csv")
    shutil.copyfile(src_csv, tmp_path / "fig1.values.csv")
    monkeypatch.setattr(pf, "PAPER", str(tmp_path))
    monkeypatch.setattr(pf, "OUT", str(tmp_path / "no_step_outputs"))

    pf.fig1()
    assert sorted(p.name for p in tmp_path.iterdir()) == ["fig1.pdf", "fig1.png", "fig1.svg", "fig1.values.csv"]

    out = pd.read_csv(tmp_path / "fig1.values.csv")

    # Panel a: 9 categories summing exactly to 5,303 Phase 2-3 stops
    pa = out[out["panel"].eq("a")].set_index("key")
    assert len(pa) == 9
    assert int(pa["stops"].sum()) == 5303
    assert int(pa.loc["Target never validated in the disease", "stops"]) == 846
    assert int(pa.loc["Drug never reached its target or fell short", "stops"]) == 354
    assert int(pa.loc["Safety", "stops"]) == 215
    assert int(pa.loc["Wrong patients or wrong time", "stops"]) == 91

    # Panel b: engagement cascade (1,425 -> 1,148 -> 846 / 168 / 134)
    pb = out[out["panel"].eq("b")].set_index("key")
    assert int(pb.loc["engaged_no_benefit", "stops"]) == 1148
    assert int(pb.loc["not_engaged", "stops"]) == 277
    assert int(pb.loc["not_causal", "stops"]) == 846
    assert int(pb.loc["causal_exec", "stops"]) == 168
    assert int(pb.loc["inconclusive", "stops"]) == 134

    # Panel c: All classes + 7 disease classes
    pc = out[out["panel"].eq("c")].set_index("class")
    assert len(pc) == 8
    assert int(pc.loc["All classes", "total_stops"]) == 5303
    assert int(pc.loc["Cancer", "target_stops"]) == 178
    assert int(pc.loc["Monogenic", "drug_stops"]) == 20
    assert int(pc.loc["Infectious disease", "target_stops"]) == 17

    # Second run must be byte-identical (idempotent offline reload)
    png_first = (tmp_path / "fig1.png").read_bytes()
    csv_first = (tmp_path / "fig1.values.csv").read_bytes()
    pf.fig1()
    assert (tmp_path / "fig1.png").read_bytes() == png_first
    assert (tmp_path / "fig1.values.csv").read_bytes() == csv_first


def test_fig1_live_stop_causes_loader(tmp_path, monkeypatch):
    """When report/output/stop_causes/ exists, _load_fig1_data reads live step outputs rather than fig1.values.csv."""
    sc_dir = tmp_path / "stop_causes"
    sc_dir.mkdir()
    numbers = {
        "drilldown": {
            "stops": 100,
            "shown": {
                "efficacy": {"n": 50},
                "safety": {"n": 5},
                "sponsor_decision": {"n": 20},
                "positive_not_advanced": {"n": 15},
                "operational": {"n": 7},
                "unknown": {"n": 3},
            },
            "efficacy": {
                "engaged_no_benefit": {"n": 30},
                "not_engaged": {"n": 8},
                "trial_design": {"n": 2},
                "no_engagement_data": {"n": 10},
                "not_examined": {"n": 0},
            },
            "engaged": {
                "not_causal": {"n": 20},
                "drug_fell_short": {"n": 4},
                "wrong_patients": {"n": 2},
                "wrong_time": {"n": 1},
                "trial_could_not_answer": {"n": 2},
                "unresolved": {"n": 1},
            },
        }
    }
    (sc_dir / "numbers.json").write_text(json.dumps(numbers))
    rows = []
    for cls_key in pf.figures.CLASS_ROWS:
        for bar, levels in (
            ("cause", {"efficacy": 50, "safety": 5, "sponsor_decision": 20,
                       "positive_not_advanced": 15, "operational": 7, "unknown": 3}),
            ("engagement", {"engaged_no_benefit": 30, "not_engaged": 8}),
            ("mode", {"not_causal": 20, "drug_fell_short": 4, "wrong_patients": 2, "wrong_time": 1}),
        ):
            for lvl, n in levels.items():
                rows.append({"class": cls_key, "stops": 100, "bar": bar, "level": lvl, "n": n})
    pd.DataFrame(rows).to_csv(sc_dir / "by_class.csv", index=False)

    monkeypatch.setattr(pf, "OUT", str(tmp_path))
    overall, drill, cls_df = pf._load_fig1_data()
    assert sum(overall.values()) == 100
    assert overall["Target never validated in the disease"] == 20
    assert overall["Drug never reached its target or fell short"] == 12
    assert drill == {"engaged_no_benefit": 30, "not_engaged": 8, "not_causal": 20, "causal_exec": 7, "inconclusive": 3}
    assert len(cls_df) == len(pf.figures.CLASS_ROWS) + 1
