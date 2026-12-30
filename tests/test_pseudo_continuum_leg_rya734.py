"""RYA-734 -- the pseudo-continuum leg and the violet gap-band policy."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from pipeline import band_policy, pseudo_continuum_leg as pcl  # noqa: E402


def test_violet_gap_band_is_a_pseudo_continuum_regime_only_for_its_elements():
    for el in ("Mn", "K", "Li"):
        p = band_policy.resolve_window(el, 3780.0, 4200.0)
        assert p.name == "violet"
        assert "pseudo" in p.continuum_treatment.lower()
        assert p.permitted_methods == ("synthesis",)
    # an element outside the gap band keeps its contiguous regime
    assert band_policy.resolve_window("Ni", 3780.0, 4200.0).name == "VIS"
    # and `resolve` never returns a gap policy
    assert band_policy.resolve(3990.0).name == "VIS"


def test_violet_continuum_matches_the_near_uv_it_was_measured_against():
    v = next(p for p in band_policy.GAP_POLICIES if p.name == "violet")
    nuv = band_policy.resolve(3500.0)
    assert abs(v.continuum_median - nuv.continuum_median) < 0.02
    vis = band_policy.resolve(5000.0)
    assert v.continuum_median < vis.continuum_median - 0.1


def test_p90_ratio_reads_the_normalisation_difference_and_nothing_else():
    lam = np.linspace(4000.0, 4010.0, 2001)
    f = 0.9 - 0.3 * np.exp(-0.5 * ((lam - 4005.0) / 0.05) ** 2)
    r, n = pcl.p90_ratio(lam, f, lam, f)
    assert r == pytest.approx(1.0) and n > 1000
    r, _ = pcl.p90_ratio(lam, 0.95 * f, lam, f)          # holding placed 5% low
    assert r == pytest.approx(1 / 0.95, rel=1e-9)


@pytest.fixture
def tables(tmp_path, monkeypatch):
    monkeypatch.setattr(pcl, "TABLE_DIR", tmp_path)
    monkeypatch.setattr(pcl, "INTERNAL_FILE", tmp_path / "wallace_internal.csv")
    monkeypatch.setattr(pcl, "ROOT", tmp_path)
    pd.DataFrame([dict(band="violet", regions="4/5", lo_A=3818.0, hi_A=4106.0, n_bins=28,
                       rms_dev_from_unity=0.03, source="test")]).to_csv(
        tmp_path / "wallace_internal.csv", index=False)
    return tmp_path


def _write(kind, rows, cols):
    pcl._append(kind, "Mn", "solar", cols, rows)


def test_component_is_lever_times_net_two_reduction_sigma(tables):
    lines = [(4000.0, 5.40), (4010.0, 5.42), (4020.0, 5.38)]
    ratios = (1.05, 0.96, 1.02)
    _write("delta", [["solar", "Mn", "violet", "harps", "H", f"{w:.3f}", f"{r:.6f}", 900, "4",
                      "m"] for (w, _), r in zip(lines, ratios)], pcl.DELTA_COLS)
    _write("lever", [["solar", "Mn", "violet", "harps", "115000", f"{w:.3f}", f"{a:.3f}", "0.46",
                      f"{lv:.5f}", "m"] for (w, a), lv in zip(lines, (2.0, 3.0, 2.5))],
           pcl.LEVER_COLS)
    comp, owed = pcl.product_component("Mn", "violet", "harps", "H", lines, "d")
    assert owed == {}
    raw = np.sqrt(np.mean([(r - 1) ** 2 for r in ratios]))
    net = np.sqrt(raw ** 2 - 0.03 ** 2)
    assert comp["state"] == "MEASURED"
    assert comp["sigma_dex"] == pytest.approx(2.5 * net)
    assert comp["evidence"]["raw_rms_dev"] == pytest.approx(raw)


def test_comparison_noise_larger_than_the_difference_nets_to_zero(tables):
    lines = [(4000.0, 5.40)]
    _write("delta", [["solar", "Mn", "violet", "harps", "H", "4000.000", "1.010000", 900, "4",
                      "m"]], pcl.DELTA_COLS)
    _write("lever", [["solar", "Mn", "violet", "harps", "115000", "4000.000", "5.400", "0.46",
                      "2.00000", "m"]], pcl.LEVER_COLS)
    comp, _ = pcl.product_component("Mn", "violet", "harps", "H", lines, "d")
    assert comp["sigma_dex"] == 0.0


def test_unmeasured_or_uncovered_lines_are_owed_not_generalised(tables):
    lines = [(4000.0, 5.40), (4010.0, 5.42)]
    comp, owed = pcl.product_component("Mn", "violet", "harps", "H", lines, "d")
    assert comp is None and owed["delta"] == [4000.0, 4010.0] and len(owed["lever"]) == 2
    _write("delta", [["solar", "Mn", "violet", "harps", "H", "4000.000", "1.020000", 900, "4", "m"],
                     ["solar", "Mn", "violet", "harps", "H", "4010.000", "", 0, "", "m"]],
           pcl.DELTA_COLS)
    _write("lever", [["solar", "Mn", "violet", "harps", "115000", f"{w:.3f}", f"{a:.3f}", "0.46",
                      "2.00000", "m"] for w, a in lines], pcl.LEVER_COLS)
    comp, owed = pcl.product_component("Mn", "violet", "harps", "H", lines, "d")
    assert comp is None and "outside the Wallace comparison" in owed["why"]
