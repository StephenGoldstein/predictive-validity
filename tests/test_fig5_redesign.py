"""Reproducibility and numerical-invariance tests for Fig. 5 redesign candidates (Option A, Option B & Option C)."""
from __future__ import annotations

import shutil

import numpy as np
import pandas as pd

from report import paper_figures as pf


def _seed_offline_fig5(tmp_path, monkeypatch):
    shutil.copyfile(f"{pf.PAPER}/fig5.values.csv", tmp_path / "fig5.values.csv")
    monkeypatch.setattr(pf, "PAPER", str(tmp_path))
    monkeypatch.setattr(pf, "OUT", str(tmp_path / "no_live_out"))


def test_fig5_option_a_reproduces_deterministically_without_db(tmp_path, monkeypatch):
    """fig5() (Option A, 13-area beeswarm) reproduces offline, byte-deterministically, preserving all 96 diseases."""
    _seed_offline_fig5(tmp_path, monkeypatch)

    pf.fig5()
    assert sorted(p.name for p in tmp_path.iterdir()) == ["fig5.pdf", "fig5.png", "fig5.svg", "fig5.values.csv"]

    out = pd.read_csv(tmp_path / "fig5.values.csv")
    pa = out[out["panel"].eq("a")]
    pb = out[out["panel"].eq("b")]
    assert int(round(pa[pa["measure"].eq("diseases")]["value"].sum())) == 14850
    assert np.isclose(pa[pa["measure"].eq("dalys")]["value"].sum(), 2177.812166, atol=1e-3)
    assert len(pb) == 96
    assert int(pb["outcome_50"].eq("solved_by_one_drug").sum()) == 35
    assert int(pb["outcome_50"].eq("solved_by_stacking").sum()) == 5
    assert int(pb["outcome_50"].eq("unsolved_with_drugs").sum()) == 56

    png_first = (tmp_path / "fig5.png").read_bytes()
    csv_first = (tmp_path / "fig5.values.csv").read_bytes()
    pf.fig5()
    assert (tmp_path / "fig5.png").read_bytes() == png_first
    assert (tmp_path / "fig5.values.csv").read_bytes() == csv_first


def test_fig5_option_b_reproduces_deterministically_without_db(tmp_path, monkeypatch):
    """fig5_option_b() (Option B, area summary + 13 flagship diseases) reproduces offline and byte-deterministically."""
    _seed_offline_fig5(tmp_path, monkeypatch)

    pf.fig5_option_b()
    for name in ("fig5_option_b.pdf", "fig5_option_b.png", "fig5_option_b.svg", "fig5_option_b.values.csv"):
        assert (tmp_path / name).exists()

    out = pd.read_csv(tmp_path / "fig5_option_b.values.csv")
    assert len(out[out["panel"].eq("b")]) == 13  # 13 therapeutic areas
    assert int(out[out["panel"].eq("b")]["total"].sum()) == 96
    assert len(out[out["panel"].eq("c")]) == 13  # 13 flagship diseases

    png_first = (tmp_path / "fig5_option_b.png").read_bytes()
    csv_first = (tmp_path / "fig5_option_b.values.csv").read_bytes()
    pf.fig5_option_b()
    assert (tmp_path / "fig5_option_b.png").read_bytes() == png_first
    assert (tmp_path / "fig5_option_b.values.csv").read_bytes() == csv_first


def test_fig5_option_c_reproduces_deterministically_without_db(tmp_path, monkeypatch):
    """fig5_option_c() (PR #291 5-way table-bar + 49 diseases >=10 P2-3 targets) reproduces offline & deterministically."""
    shutil.copyfile(f"{pf.PAPER}/fig5.values.csv", tmp_path / "fig5.values.csv")
    shutil.copyfile(f"{pf.PAPER}/fig5_option_c.values.csv", tmp_path / "fig5_option_c.values.csv")
    shutil.copyfile(f"{pf.PAPER}/supplementary_data1.csv", tmp_path / "supplementary_data1.csv")
    monkeypatch.setattr(pf, "PAPER", str(tmp_path))
    monkeypatch.setattr(pf, "OUT", str(tmp_path / "no_live_out"))

    pf.fig5_option_c()
    for name in ("fig5_option_c.pdf", "fig5_option_c.png", "fig5_option_c.svg", "fig5_option_c.values.csv"):
        assert (tmp_path / name).exists()

    out = pd.read_csv(tmp_path / "fig5_option_c.values.csv")
    pa = out[out["panel"].eq("a")]
    pa_all_d = pa[pa["class"].eq("all") & pa["measure"].eq("diseases")].set_index("status")["value"]
    assert int(round(pa_all_d.sum())) == 14850
    assert int(round(pa_all_d["Approved, not judged"])) == 512
    assert int(round(pa_all_d["Approved, not solved"])) == 174
    pa_all_y = pa[pa["class"].eq("all") & pa["measure"].eq("dalys")]["value"].sum()
    assert np.isclose(pa_all_y, 2177.812166, atol=1e-3)

    pb = out[out["panel"].eq("b")]
    assert len(pb) == 49
    assert int(pb["p23_entries"].min()) >= 10
    assert int(pb["outcome_50"].eq("solved_by_one_drug").sum()) == 16
    assert int(pb["outcome_50"].eq("solved_by_stacking").sum()) == 4
    assert int(pb["outcome_50"].eq("unsolved_with_drugs").sum()) == 29

    png_first = (tmp_path / "fig5_option_c.png").read_bytes()
    csv_first = (tmp_path / "fig5_option_c.values.csv").read_bytes()
    pf.fig5_option_c()
    assert (tmp_path / "fig5_option_c.png").read_bytes() == png_first
    assert (tmp_path / "fig5_option_c.values.csv").read_bytes() == csv_first
