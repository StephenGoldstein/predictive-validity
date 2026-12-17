"""Fig. 2 drawn from the outputs of report.target_origin."""
from __future__ import annotations

import json

import pandas as pd
import pytest

from report import paper_figures as pf

ORIGINS = [o for _, origins in pf.ORIGIN_ROWS for o in origins]


def write_outputs(out, contrasts: bool = True) -> None:
    origin = out / "target_origin"
    origin.mkdir(parents=True)
    pd.DataFrame({"origin": ORIGINS, "targets": [100] * len(ORIGINS)}).to_csv(origin / "origin_counts.csv", index=False)
    (origin / "numbers.json").write_text(json.dumps({"origins": {"settled": 100 * len(ORIGINS)}}))
    if not contrasts:
        return
    fitted = [o for o in ORIGINS if o != "phenotypic_screen"]
    pd.DataFrame([{"outcome": outcome, "route": o, "rr": rr, "lo": rr - 0.2, "hi": rr + 0.2}
                  for outcome, rr in (("approved", 1.5), ("mode_not_causal", 0.5)) for o in fitted]
                 ).to_csv(pf.route_file("route_contrasts"), index=False)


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
    v = pd.read_csv(paths / "paper" / "fig2.values.csv").set_index("origin")
    assert list(v.index) == ORIGINS
    assert v.targets.eq(100).all()
    assert v.origin_rr.drop("phenotypic_screen").eq(1.5).all() and pd.isna(v.origin_rr["phenotypic_screen"])
    assert v.origin_lo.drop("phenotypic_screen").eq(1.3).all()  # the approval ratio, not the other outcome's


def test_fig2_is_not_drawn_without_the_route_contrasts(paths):
    write_outputs(paths / "out", contrasts=False)
    with pytest.raises(FileNotFoundError):
        pf.fig2()
    assert not (paths / "paper").exists() or not list((paths / "paper").iterdir())


def test_supplementary_table8_gives_each_period_its_counts_and_shares(paths):
    out = paths / "out" / "target_origin"
    out.mkdir(parents=True)
    (paths / "paper").mkdir()
    pd.DataFrame([{"period": period, "origin": origin, "targets": n}
                  for period in ("2008-11", "2012-15", "2016-19", "all")
                  for origin, n in (("human_genetics", 10), ("tumour_genetics", 30), ("diseased_tissue", 60))]
                 ).to_csv(out / "origin_trend.csv", index=False)
    pf.supplementary_table8()
    v = pd.read_csv(paths / "paper" / "supplementary_table8.csv")
    assert set(v.period) == {"2008-11", "2012-15", "2016-19"}  # the pooled period is left out
    causal = pf.ORIGIN_ROWS[0][0]
    v = v.set_index(["group", "evidence", "period"]).sort_index()
    assert v.loc[(causal, "Human genetics", "2008-11"), "targets"] == 10
    assert v.loc[(causal, "Human genetics", "2008-11"), "share"] == pytest.approx(0.10)
    assert v.loc[(causal, "All in the group", "2016-19"), "targets"] == 40
    assert v.loc[(causal, "All in the group", "2016-19"), "share"] == pytest.approx(0.40)
    assert "| Human genetics | 10 (10.0%) |" in (paths / "paper" / "supplementary_table8.md").read_text()
