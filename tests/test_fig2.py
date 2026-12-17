"""Fig. 2 drawn from the outputs of report.target_origin and report.new_tools."""
from __future__ import annotations

import json

import pandas as pd
import pytest

from report import paper_figures as pf

ORIGINS = [o for _, origins in pf.ORIGIN_ROWS for o in origins]
METHODS = [key for _, rows in pf.NEW_TOOL_ROWS for key, _, _ in rows]
TOO_FEW = ("pqtl", "gene_burden")


def write_outputs(out, new_tools: bool = True) -> None:
    origin, tools = out / "target_origin", out / "new_tools"
    origin.mkdir(parents=True)
    pd.DataFrame({"origin": ORIGINS, "targets": [100] * len(ORIGINS)}).to_csv(origin / "origin_counts.csv", index=False)
    (origin / "numbers.json").write_text(json.dumps({"origins": {"settled": 100 * len(ORIGINS)}}))
    pd.DataFrame([{"outcome": "approved", "route": o, "rr": 1.5, "lo": 1.1, "hi": 2.0}
                  for o in ORIGINS if o != "phenotypic_screen"]).to_csv(pf.route_file("route_contrasts"), index=False)
    if not new_tools:
        return
    tools.mkdir()
    pd.DataFrame([{"method": m, "period": period, "reached": phase, "programs": n}
                  for m in METHODS for period, scale in (("2008-2019", 3), ("2020-2025", 1))
                  for phase, n in (("1", 10 * scale), ("2", 20 * scale), ("3", 15 * scale), ("approved", 5 * scale))]
                 ).to_csv(tools / "counts.csv", index=False)
    pd.DataFrame([{"method": m, "has_evidence": has, "entries": n, "advanced": k, "share": k / n, "lo": k / n - 0.1,
                   "hi": k / n + 0.1, "too_few": m in TOO_FEW}
                  for m in METHODS for has, n, k in ((True, 5 if m in TOO_FEW else 80, 2 if m in TOO_FEW else 24),
                                                     (False, 400, 60))]).to_csv(tools / "phase2.csv", index=False)


@pytest.fixture
def paths(tmp_path, monkeypatch):
    monkeypatch.setattr(pf, "OUT", str(tmp_path / "out"))
    monkeypatch.setattr(pf, "PAPER", str(tmp_path / "paper"))
    return tmp_path


def test_fig2_is_written_with_the_values_of_the_outputs_it_reads(paths):
    write_outputs(paths / "out")
    pf.fig2()
    assert sorted(p.name for p in (paths / "paper").iterdir()) == ["fig2.pdf", "fig2.png", "fig2.svg",
                                                                  "fig2.values.csv"]
    v = pd.read_csv(paths / "paper" / "fig2.values.csv")
    ab = v[v.panel.eq("a-b")].set_index("origin")
    assert list(ab.index) == ORIGINS
    assert ab.targets.eq(100).all()
    assert ab.origin_rr.drop("phenotypic_screen").eq(1.5).all() and pd.isna(ab.origin_rr["phenotypic_screen"])
    c = v[v.panel.eq("c")].set_index("method")
    assert list(c.index) == METHODS
    assert c.programs_2020_2025.eq(50).all()  # the 2020-2025 programs only, over every phase reached
    assert c.share_with["human_genetics"] == pytest.approx(0.30)
    assert c.share_without["human_genetics"] == pytest.approx(0.15)
    assert c.too_few[list(TOO_FEW)].all() and c.share_with[list(TOO_FEW)].isna().all()
    assert c.entries_with["pqtl"] == 5


def test_fig2_is_not_drawn_without_the_new_tools_outputs(paths):
    write_outputs(paths / "out", new_tools=False)
    with pytest.raises(FileNotFoundError):
        pf.fig2()
    assert not (paths / "paper").exists() or not list((paths / "paper").iterdir())
