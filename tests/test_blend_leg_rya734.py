"""RYA-734: the ORCH-wide blends leg turns per-line blender responses into a product term."""
import math

import numpy as np
import pandas as pd
import pytest

from pipeline import blend_leg


def _table(rows):
    return pd.DataFrame(rows, columns=list(blend_leg.TABLE_COLS))


def _row(w, blender, dA, sig=0.04):
    return ["solar", "K", "red-optical", "kpno_solar_atlas", "h", "500000", f"{w:.3f}",
            "5.0", blender, sig, dA, blend_leg.METHOD]


@pytest.fixture
def table(monkeypatch):
    t = _table([_row(7000.0, "N", -0.10), _row(7000.0, "C", -0.05),
                _row(7100.0, "N", -0.02), _row(7100.0, "Fe", 0.01),
                _row(7200.0, "Fe", 0.0)])
    monkeypatch.setattr(blend_leg, "load_table", lambda *a, **k: t)
    return t


def test_agss21_sigma_matches_table2_prose():
    s = blend_leg.agss21_sigma()
    assert (s["C"], s["N"], s["O"]) == (0.04, 0.07, 0.04)


def test_single_line_product_is_quadrature_of_its_responses(table):
    comp, miss = blend_leg.product_component("K", "red-optical", "h", [[(7000.0, 6.3)]],
                                             np.median, "x")
    assert miss == []
    assert comp["state"] == "MEASURED"
    assert math.isclose(comp["sigma_dex"], math.hypot(0.10, 0.05))


def test_median_product_moves_by_paired_shift_not_by_line_shift(table):
    feats = [[(7000.0, 6.3)], [(7100.0, 5.1)], [(7200.0, 5.0)]]
    comp, _ = blend_leg.product_component("K", "red-optical", "h", feats, np.median, "x")
    # the median line (7100) carries the product: N -0.02, Fe +0.01
    assert math.isclose(comp["sigma_dex"], math.hypot(0.02, 0.01), abs_tol=1e-12)


def test_missing_line_is_reported_not_priced(table):
    comp, miss = blend_leg.product_component("K", "red-optical", "h",
                                             [[(7000.0, 6.3)], [(7300.0, 5.0)]], np.median, "x")
    assert comp is None and miss == [7300.0]
