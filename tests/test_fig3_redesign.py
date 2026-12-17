"""Reproducibility and numerical-invariance tests for Fig. 3 redesign candidates (Option A and Option B)."""
from __future__ import annotations

import os

import numpy as np
import pandas as pd

from report import paper_figures as pf


def test_fig3_option_a_reproduces_deterministically_without_db(tmp_path, monkeypatch):
    """fig3() (Option A: hierarchical forest) reproduces offline, byte-deterministically, with exact group counts."""
    monkeypatch.setattr(pf, "PAPER", str(tmp_path))

    pf.fig3()
    expected_files = ["fig3.pdf", "fig3.png", "fig3.svg", "fig3.values.csv"]
    assert sorted(p.name for p in tmp_path.iterdir()) == expected_files

    out = pd.read_csv(tmp_path / "fig3.values.csv")
    # 2 top-level groups + 2 causal subgroups + 12 model families = 16 rows
    assert len(out) == 16
    groups = out[out["level"].eq("group")].set_index("disease_content")
    assert (int(groups.loc["patients_disease+engineered_cause", "held"]),
            int(groups.loc["patients_disease+engineered_cause", "predictions"])) == (80, 178)
    assert (int(groups.loc["provoked_disease+healthy_system_symptom", "held"]),
            int(groups.loc["provoked_disease+healthy_system_symptom", "predictions"])) == (27, 137)

    subgroups = out[out["level"].eq("subgroup")].set_index("disease_content")
    assert (int(subgroups.loc["patients_disease", "held"]),
            int(subgroups.loc["patients_disease", "predictions"])) == (34, 67)
    assert (int(subgroups.loc["engineered_cause", "held"]),
            int(subgroups.loc["engineered_cause", "predictions"])) == (46, 111)

    fams = out[out["level"].eq("family")].set_index("family")
    assert len(fams) == 12
    assert (int(fams.loc["target_lof_genetics", "held"]), int(fams.loc["target_lof_genetics", "predictions"])) == (8, 10)
    assert (int(fams.loc["metabolic_disease_model", "held"]),
            int(fams.loc["metabolic_disease_model", "predictions"])) == (11, 22)
    assert (int(fams.loc["genetic_disease_model", "held"]),
            int(fams.loc["genetic_disease_model", "predictions"])) == (0, 11)

    png_first = (tmp_path / "fig3.png").read_bytes()
    csv_first = (tmp_path / "fig3.values.csv").read_bytes()
    pf.fig3()
    assert (tmp_path / "fig3.png").read_bytes() == png_first
    assert (tmp_path / "fig3.values.csv").read_bytes() == csv_first


def test_fig3_option_b_reproduces_deterministically_without_db(tmp_path, monkeypatch):
    """fig3_option_b() (Option B: 0-centred Δ-CI markers + ranked bars with CIs) reproduces offline and matches #276."""
    src_markers = os.path.join(pf.PAPER, "extended_model_markers.values.csv")
    monkeypatch.setattr(pf, "PAPER", str(tmp_path))
    monkeypatch.setattr(pf, "MARKERS_VALUES", src_markers)

    pf.fig3_option_b()
    expected_files = [
        "fig3_option_b.pdf",
        "fig3_option_b.png",
        "fig3_option_b.svg",
        "fig3_option_b.values.csv",
    ]
    assert sorted(p.name for p in tmp_path.iterdir()) == expected_files

    out = pd.read_csv(tmp_path / "fig3_option_b.values.csv")
    ref_markers = pd.read_csv(src_markers).set_index("column")

    pa = out[out["panel"].eq("a")]
    assert len(pa) == 7
    for _, row in pa.iterrows():
        ref = ref_markers.loc[row["column"]]
        assert int(row["held_with"]) == int(ref["held_with"])
        assert int(row["n_with"]) == int(ref["n_with"])
        assert int(row["held_without"]) == int(ref["held_without"])
        assert int(row["n_without"]) == int(ref["n_without"])
        assert np.isclose(row["difference"], ref["difference"], atol=1e-12)

    pb = out[out["panel"].eq("b")].reset_index(drop=True)
    assert len(pb) == 12
    assert pb["share"].is_monotonic_decreasing
    assert int(pb.loc[pb["family"].eq("target_lof_genetics"), "held"].iloc[0]) == 8
    assert int(pb.loc[pb["family"].eq("target_lof_genetics"), "predictions"].iloc[0]) == 10
    assert int(pb.loc[pb["family"].eq("inflammatory_disease_model"), "held"].iloc[0]) == 9
    assert int(pb.loc[pb["family"].eq("inflammatory_disease_model"), "predictions"].iloc[0]) == 57
    assert int(pb.loc[pb["family"].eq("genetic_disease_model"), "held"].iloc[0]) == 0
    assert int(pb.loc[pb["family"].eq("genetic_disease_model"), "predictions"].iloc[0]) == 11
    assert int(pb.loc[pb["family"].eq("metabolic_disease_model"), "held"].iloc[0]) == 11
    assert int(pb.loc[pb["family"].eq("metabolic_disease_model"), "predictions"].iloc[0]) == 22

    png_first = (tmp_path / "fig3_option_b.png").read_bytes()
    csv_first = (tmp_path / "fig3_option_b.values.csv").read_bytes()
    pf.fig3_option_b()
    assert (tmp_path / "fig3_option_b.png").read_bytes() == png_first
    assert (tmp_path / "fig3_option_b.values.csv").read_bytes() == csv_first
