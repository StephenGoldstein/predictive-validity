"""report.model_markers: the multiplicity correction, the clustered difference and the clustered Wald test."""
import numpy as np
import pandas as pd

from report import model_markers as mm


def test_benjamini_hochberg_orders_and_skips_missing():
    q = mm.benjamini_hochberg(pd.Series([0.01, 0.04, None, 0.03], index=list("abcd")))
    assert np.isnan(q["c"])
    assert q["a"] == 0.03
    assert q["d"] == q["b"] == 0.04


def test_difference_is_share_with_minus_share_without():
    d = pd.DataFrame({"slug": ["p", "p", "q", "q", "r", "r"], "c": [True, True, True, False, False, False],
                      "held": [True, True, False, False, False, True]})
    diff, lo, hi = mm.difference(d, np.random.default_rng(0))
    assert abs(diff - (2 / 3 - 1 / 3)) < 1e-9
    assert lo <= diff <= hi


def test_wald_needs_variation_in_every_level():
    rows = [("p%d" % i, "a" if i % 2 else "b", i % 3 == 0) for i in range(60)]
    d = pd.DataFrame(rows, columns=["slug", "x", "held"]).assign(y=lambda t: t.held.astype(int))
    assert 0 <= mm.wald(d, None) <= 1
    never = d.assign(y=np.where(d.x.eq("a"), 0, d.y))
    assert mm.wald(never, None) is None
