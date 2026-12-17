"""Reproducibility and numerical-invariance tests for Fig. 4 redesign candidates (Option A & Option B)."""
from __future__ import annotations

import shutil

import numpy as np
import pandas as pd

from report import paper_figures as pf


def _seed_offline_fig4(tmp_path, monkeypatch):
    src_ed7 = tmp_path / "extended_data_fig7.values.csv"
    shutil.copyfile(f"{pf.PAPER}/extended_data_fig7.values.csv", src_ed7)
    monkeypatch.setattr(pf, "PAPER", str(tmp_path))


def test_fig4_option_a_reproduces_deterministically_without_db(tmp_path, monkeypatch):
    """fig4() (Option A, minimal 2-panel a-b) reproduces offline, byte-deterministically, and matches ED Fig. 7."""
    _seed_offline_fig4(tmp_path, monkeypatch)
    ed7 = pd.read_csv(tmp_path / "extended_data_fig7.values.csv")

    pf.fig4()
    for name in ("fig4.pdf", "fig4.png", "fig4.svg", "fig4.values.csv"):
        assert (tmp_path / name).exists()

    out = pd.read_csv(tmp_path / "fig4.values.csv")
    pa = out[out["panel"].eq("a")].set_index(["axis", "level"])
    pb = out[out["panel"].eq("b")].set_index(["axis", "level"])
    assert len(pa) == 17
    assert len(pb) == 17

    ref_a = ed7[ed7["panel"].eq("a")].set_index(["axis", "level"])
    ref_b = ed7[ed7["panel"].eq("b") & ed7["group"].eq("approved")].set_index(["axis", "level"])
    for key in pa.index:
        assert np.isclose(pa.loc[key, "ratio"], ref_a.loc[key, "ratio"], atol=1e-12)
        assert int(pb.loc[key, "programs"]) == int(ref_b.loc[key, "programs"])
        assert int(pb.loc[key, "approved"]) == int(ref_b.loc[key, "n"])
        assert np.isclose(pb.loc[key, "share"], ref_b.loc[key, "share"], atol=1e-12)

    png_first = (tmp_path / "fig4.png").read_bytes()
    csv_first = (tmp_path / "fig4.values.csv").read_bytes()
    pf.fig4()
    assert (tmp_path / "fig4.png").read_bytes() == png_first
    assert (tmp_path / "fig4.values.csv").read_bytes() == csv_first


def test_fig4_option_b_reproduces_deterministically_without_db(tmp_path, monkeypatch):
    """fig4_option_b() (Option B, balanced 3-panel a-c) reproduces offline and byte-deterministically."""
    _seed_offline_fig4(tmp_path, monkeypatch)

    pf.fig4_option_b()
    for name in ("fig4_option_b.pdf", "fig4_option_b.png", "fig4_option_b.svg", "fig4_option_b.values.csv"):
        assert (tmp_path / name).exists()

    out = pd.read_csv(tmp_path / "fig4_option_b.values.csv")
    assert len(out[out["panel"].eq("a")]) == 17
    assert len(out[out["panel"].eq("b")]) == 10  # 5 DALY bands x 2 high-income share strata
    assert len(out[out["panel"].eq("c")]) == 4   # 2 therapeutic actions + 2 Orphanet prevalence extremes

    png_first = (tmp_path / "fig4_option_b.png").read_bytes()
    csv_first = (tmp_path / "fig4_option_b.values.csv").read_bytes()
    pf.fig4_option_b()
    assert (tmp_path / "fig4_option_b.png").read_bytes() == png_first
    assert (tmp_path / "fig4_option_b.values.csv").read_bytes() == csv_first
