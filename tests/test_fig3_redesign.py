"""Reproducibility and numerical-invariance tests for the redesigned Fig. 3 (panels a–b)."""
from __future__ import annotations

import os

import numpy as np
import pandas as pd

from report import paper_figures as pf


def test_fig3_reproduces_deterministically_without_db(tmp_path, monkeypatch):
    """fig3() renders all four artifacts offline without database access and matches upstream values."""
    src_markers = os.path.join(pf.PAPER, "extended_model_markers.values.csv")
    monkeypatch.setattr(pf, "PAPER", str(tmp_path))
    monkeypatch.setattr(pf, "MARKERS_VALUES", src_markers)

    pf.fig3()
    expected_files = ["fig3.pdf", "fig3.png", "fig3.svg", "fig3.values.csv"]
    assert sorted(p.name for p in tmp_path.iterdir()) == expected_files

    out = pd.read_csv(tmp_path / "fig3.values.csv")
    ref_markers = pd.read_csv(src_markers).set_index("column")

    # Panel a: 7 rows match #276 extended_model_markers.values.csv identically
    pa = out[out["panel"].eq("a")]
    assert len(pa) == 7
    for _, row in pa.iterrows():
        ref = ref_markers.loc[row["column"]]
        assert int(row["held_with"]) == int(ref["held_with"])
        assert int(row["n_with"]) == int(ref["n_with"])
        assert int(row["held_without"]) == int(ref["held_without"])
        assert int(row["n_without"]) == int(ref["n_without"])
        assert np.isclose(row["difference"], ref["difference"], atol=1e-12)

    # Panel b: all 12 model families (n >= 8) sorted descending by share, exact totals preserved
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

    # Determinism check: second run yields byte-identical PNG and values CSV
    png_first = (tmp_path / "fig3.png").read_bytes()
    csv_first = (tmp_path / "fig3.values.csv").read_bytes()
    pf.fig3()
    assert (tmp_path / "fig3.png").read_bytes() == png_first
    assert (tmp_path / "fig3.values.csv").read_bytes() == csv_first
