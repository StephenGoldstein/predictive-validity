"""Reproducibility, numerical-invariance, and live-loader tests for Fig. 2 redesign candidates (Option A & Option B)."""
from __future__ import annotations

import json
import shutil

import numpy as np
import pandas as pd

from report import paper_figures as pf


def _seed_offline_fig2(tmp_path, monkeypatch):
    src_csv = tmp_path / "fig2.values.csv"
    shutil.copyfile(f"{pf.PAPER}/fig2.values.csv", src_csv)
    monkeypatch.setattr(pf, "PAPER", str(tmp_path))
    monkeypatch.setattr(pf, "OUT", str(tmp_path / "no_live_out"))


def test_fig2_option_a_reproduces_deterministically_without_db(tmp_path, monkeypatch):
    """fig2() (Option A, 4-panel a-d) reproduces offline, byte-deterministically, and preserves exact origin & Table 1 values."""
    _seed_offline_fig2(tmp_path, monkeypatch)

    pf.fig2()
    expected = ["fig2.pdf", "fig2.png", "fig2.svg", "fig2.values.csv"]
    assert sorted(p.name for p in tmp_path.iterdir()) == expected

    out = pd.read_csv(tmp_path / "fig2.values.csv")
    ab = out[out["panel"].eq("a-b")].set_index("origin")
    assert len(ab) == 11
    assert int(ab["targets"].sum()) == 2724  # 2,729 settled minus 5 curated-pathway excluded from Fig. 2a-b
    assert int(ab.loc["human_genetics", "targets"]) == 158
    assert np.isclose(ab.loc["human_genetics", "origin_rr"], 2.1831283275197535, atol=1e-9)
    assert int(ab.loc["animal_model_pharmacology", "targets"]) == 615
    assert np.isclose(ab.loc["animal_model_pharmacology", "origin_rr"], 0.5507044082321587, atol=1e-9)

    cd = out[out["panel"].eq("c-d")].set_index("method")
    assert len(cd) == 6
    assert int(cd.loc["pqtl", "total_2020_25"]) == 29
    assert bool(cd.loc["pqtl", "too_few"]) is True
    assert int(cd.loc["gene_burden", "total_2020_25"]) == 62
    assert bool(cd.loc["gene_burden", "too_few"]) is True
    assert int(cd.loc["knockout_screen", "total_2020_25"]) == 312
    assert np.isclose(cd.loc["knockout_screen", "share_with"], 0.26, atol=1e-9)
    assert int(cd.loc["primary_cells", "total_2020_25"]) == 852
    assert np.isclose(cd.loc["primary_cells", "share_with"], 0.24, atol=1e-9)
    assert int(cd.loc["human_genetics", "total_2020_25"]) == 1301
    assert np.isclose(cd.loc["human_genetics", "share_with"], 0.30, atol=1e-9)
    assert int(cd.loc["animal_pharmacology", "total_2020_25"]) == 1421
    assert np.isclose(cd.loc["animal_pharmacology", "share_with"], 0.14, atol=1e-9)

    # Idempotency & byte-determinism across repeated offline runs
    png_first = (tmp_path / "fig2.png").read_bytes()
    csv_first = (tmp_path / "fig2.values.csv").read_bytes()
    pf.fig2()
    assert (tmp_path / "fig2.png").read_bytes() == png_first
    assert (tmp_path / "fig2.values.csv").read_bytes() == csv_first


def test_fig2_option_b_reproduces_deterministically_without_db(tmp_path, monkeypatch):
    """fig2_option_b() (Option B, 3-panel a-c) reproduces offline and byte-deterministically."""
    _seed_offline_fig2(tmp_path, monkeypatch)

    pf.fig2_option_b()
    for name in ("fig2_option_b.pdf", "fig2_option_b.png", "fig2_option_b.svg", "fig2_option_b.values.csv"):
        assert (tmp_path / name).exists()

    out = pd.read_csv(tmp_path / "fig2_option_b.values.csv")
    assert len(out[out["panel"].eq("a-b")]) == 11
    assert len(out[out["panel"].eq("c_new_tools")]) == 6

    png_first = (tmp_path / "fig2_option_b.png").read_bytes()
    csv_first = (tmp_path / "fig2_option_b.values.csv").read_bytes()
    pf.fig2_option_b()
    assert (tmp_path / "fig2_option_b.png").read_bytes() == png_first
    assert (tmp_path / "fig2_option_b.values.csv").read_bytes() == csv_first


def test_fig2_live_loader_reads_target_origin_and_new_tools_outputs(tmp_path, monkeypatch):
    """_load_fig2_data() consumes live report/output/{target_origin,new_tools}/ CSVs when present."""
    to_dir = tmp_path / "out" / "target_origin"
    nt_dir = tmp_path / "out" / "new_tools"
    to_dir.mkdir(parents=True)
    nt_dir.mkdir(parents=True)

    origins = [k for _, _, items in pf.FIG2_ORIGIN_SECTIONS for k, _ in items]
    pd.DataFrame({"origin": origins, "targets": [100] * len(origins)}).to_csv(to_dir / "origin_counts.csv", index=False)
    json.dump({"origins": {"settled": 1100}}, open(to_dir / "numbers.json", "w"))
    rr_rows = [{"outcome": "approved", "route": k, "rr": 1.5, "lo": 1.1, "hi": 2.0}
               for k in origins if k != "phenotypic_screen"]
    pd.DataFrame(rr_rows).to_csv(to_dir / f"route_contrasts{pf.target_origin.ALL_PROGRAMS}.csv", index=False)

    cnt_rows, p2_rows = [], []
    for _, items in pf.FIG2_NEW_TOOLS_SECTIONS:
        for key, _, _ in items:
            for ph, n in (("1", 10), ("2", 20), ("3", 15), ("approved", 5)):
                cnt_rows.append({"method": key, "period": "2020-2025", "reached": ph, "programs": n})
            too_few = key in ("pqtl", "gene_burden")
            p2_rows.append({"method": key, "has_evidence": True, "entries": 5 if too_few else 80,
                            "advanced": 1 if too_few else 24, "share": 0.2 if too_few else 0.30,
                            "lo": 0.05 if too_few else 0.21, "hi": 0.6 if too_few else 0.41, "too_few": too_few})
            p2_rows.append({"method": key, "has_evidence": False, "entries": 400,
                            "advanced": 60, "share": 0.15, "lo": 0.12, "hi": 0.19, "too_few": too_few})
    pd.DataFrame(cnt_rows).to_csv(nt_dir / "counts.csv", index=False)
    pd.DataFrame(p2_rows).to_csv(nt_dir / "phase2.csv", index=False)

    monkeypatch.setattr(pf, "OUT", str(tmp_path / "out"))
    monkeypatch.setattr(pf, "PAPER", str(tmp_path / "paper"))
    origins_df, nt_df = pf._load_fig2_data()
    assert int(origins_df.loc["human_genetics", "targets"]) == 100
    assert np.isclose(origins_df.loc["human_genetics", "origin_rr"], 1.5)
    assert int(nt_df.loc["knockout_screen", "p3"]) == 15
    assert np.isclose(nt_df.loc["knockout_screen", "share_with"], 0.30)
    assert bool(nt_df.loc["pqtl", "too_few"]) is True
