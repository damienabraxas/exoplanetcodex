"""RYA-740 -- the detection test: a line the window does not hold is a limit, never a value.

Pins relationships, not examples: a chi2 that gains nothing from the line is NOT DETECTED,
one that gains a lot is detected, the limit sits above the best fit at the gate's own level,
and the measurer carries no cut (the RYA-847 firewall).
"""
from __future__ import annotations

import numpy as np

from pipeline import constraint_gate as cg
from pipeline.fit_constraint import (ABSENT_OFFSET_DEX, measure_detection,
                                     pixels_per_resel)


def _weak_line_chi2(depth_per_dex: float, noise_chi2: float = 100.0):
    """chi2(A) for a weak line: the model depth goes as 10**A, so the chi2 gain over the
    absent line scales with (10**A_true - 10**A)**2. depth_per_dex sets the signal."""
    a_true = 1.0

    def chi2(a):
        d = depth_per_dex * (10 ** a_true - 10 ** a)
        return noise_chi2 + d * d
    return chi2, a_true


def test_strong_line_is_detected_and_weak_line_is_not():
    for k, detected in ((5.0, True), (0.01, False)):
        f, a = _weak_line_chi2(k)
        m = measure_detection(f, a_best=a, chi2_min=f(a), red_chi2=1.0, a_hi=a + 5.0,
                              pix_per_resel=1.0, level=cg.DETECTION_Z)
        v = cg.detection_verdict({"detection_z": m.z, "a_upper": m.a_upper})
        assert v.ok is detected, (k, m)
        if not detected:
            assert v.reason.startswith("NOT-DETECTED")


def test_upper_limit_lies_above_the_best_fit_at_the_gate_level():
    f, a = _weak_line_chi2(0.3)
    m = measure_detection(f, a_best=a, chi2_min=f(a), red_chi2=1.0, a_hi=a + 5.0,
                          pix_per_resel=1.0, level=cg.DETECTION_Z)
    assert np.isfinite(m.a_upper) and m.a_upper > a
    assert abs((f(m.a_upper) - f(a)) - cg.DETECTION_Z ** 2) < 0.05


def test_correlated_pixels_lower_the_significance():
    f, a = _weak_line_chi2(1.0)
    z1 = measure_detection(f, a_best=a, chi2_min=f(a), red_chi2=1.0, a_hi=a + 5,
                           pix_per_resel=1.0, level=3.0).z
    z4 = measure_detection(f, a_best=a, chi2_min=f(a), red_chi2=1.0, a_hi=a + 5,
                           pix_per_resel=4.0, level=3.0).z
    assert abs(z4 - z1 / 2.0) < 1e-9


def test_absent_is_far_below_the_fit():
    f, a = _weak_line_chi2(1.0)
    m = measure_detection(f, a_best=a, chi2_min=f(a), red_chi2=1.0, a_hi=a + 5,
                          pix_per_resel=1.0, level=3.0)
    assert m.a_absent == a - ABSENT_OFFSET_DEX


def test_pixels_per_resel_is_fwhm_over_step():
    w = np.arange(670.0, 671.0, 0.001)
    assert abs(pixels_per_resel(w, 670.5, 100000.0) - 670.5 / 100000.0 / 0.001) < 1e-6
    assert pixels_per_resel(w, 670.5, 1e9) == 1.0


def test_unmeasured_detection_is_not_judged():
    assert cg.detection_verdict({}).ok
    assert cg.detection_verdict({"detection_z": float("nan")}).ok


def test_the_measurer_holds_no_cut():
    import inspect
    from pipeline import fit_constraint
    src = inspect.getsource(fit_constraint)
    assert "DETECTION_Z" not in src.replace("constraint_gate.DETECTION_Z", "")
