"""Fig. 2 drawn from the outputs of report.target_origin."""
from __future__ import annotations

import json

import pandas as pd
import pytest

from report import paper_figures as pf

ORIGINS = [o for _, origins in pf.ORIGIN_ROWS for o in origins]
CIRCULAR = "earlier_drug_other_disease"


def write_outputs(out, contrasts: bool = True) -> None:
    origin = out / "target_origin"
    origin.mkdir(parents=True)
    pd.DataFrame({"origin": ORIGINS, "targets": [100] * len(ORIGINS)}).to_csv(origin / "origin_counts.csv", index=False)
    (origin / "numbers.json").write_text(json.dumps({"origins": {"settled": 100 * len(ORIGINS)}}))
    if not contrasts:
        return
    fitted = [o for o in ORIGINS if o != "phenotypic_screen"]
    pd.DataFrame([{"outcome": "approved", "route": o, "rr": 1.5, "lo": 1.1, "hi": 2.0} for o in fitted]
                 + [{"outcome": "mode_not_causal", "route": o, "rr": None if o == CIRCULAR else 0.5,
                     "lo": None if o == CIRCULAR else 0.3, "hi": None if o == CIRCULAR else 0.8} for o in fitted]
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
    # the stop ratio is blank for the origin it is not fitted for and for the origin with no contrast at all
    assert v.not_causal_rr.drop([CIRCULAR, "phenotypic_screen"]).eq(0.5).all()
    assert v.not_causal_rr[[CIRCULAR, "phenotypic_screen"]].isna().all()


def test_fig2_is_not_drawn_without_the_route_contrasts(paths):
    write_outputs(paths / "out", contrasts=False)
    with pytest.raises(FileNotFoundError):
        pf.fig2()
    assert not (paths / "paper").exists() or not list((paths / "paper").iterdir())
