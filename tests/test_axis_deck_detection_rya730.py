"""RYA-730: an NLTE fit on a deck with an abundance axis is judged by the same detection test as
the LTE fit of the same line. The probe used to be skipped there, so a line LTE rejected as
NOT-DETECTED still entered the NLTE product (Mn I 3776.53: z = 0.1, in aggregate)."""
import types

import numpy as np
import pytest

import pipeline.abundances_derive as AD
import pipeline.gerber_nlte as gn
from pipeline import synth_cache as sc
from pipeline.constraint_gate import detection_verdict

AXIS = [4.0, 5.0, 6.1]
W = np.arange(601.28, 601.42, 0.0005)


def _line(w, a, depth):
    return 1.0 - depth * 10 ** (a - 5.4) * np.exp(-((np.asarray(w) - 601.35) / 0.008) ** 2)


@pytest.fixture
def fit(monkeypatch):
    asked, passed = [], []

    def for_node(key, teff, logg, feh, abundance=None):
        assert AXIS[0] <= abundance <= AXIS[-1], "the deck has no departures there"
        asked.append(abundance)
        return abundance

    monkeypatch.setattr(gn, "assert_linelist_supports_nlte", lambda *a, **k: None)
    monkeypatch.setattr(gn, "has_abundance_axis", lambda k: True)
    monkeypatch.setattr(gn, "abundance_axis", lambda k: AXIS)
    monkeypatch.setattr(gn, "for_node", for_node)
    monkeypatch.setattr(gn, "as_ispec_tuple", lambda dep, a: (dep, a))
    monkeypatch.setattr(sc, "_CHUNKS", {})
    monkeypatch.setattr(sc, "_DEPARTURES", {})

    def run(true_depth, noise):
        def synth(w, trial_A, nlte_departures=None, **k):
            passed.append((float(trial_A), nlte_departures))
            return _line(w, trial_A, 0.2)
        monkeypatch.setattr(AD, "_synth_flux_at_abund", synth)
        rng = np.random.default_rng(3)
        obs = _line(W, 5.4, true_depth) + rng.normal(0, noise, W.size)
        return AD._fit_synth_flux(
            W, obs, None, 5772.0, 4.44, 0.0, 1.0, np.zeros(1), None, None, "Mn", 25,
            601.29, 601.41, 0.5, 10.5, 200000.0, 0.0, 0.0, nlte_deck="gerber", ion="I")
    return types.SimpleNamespace(run=run, asked=asked, passed=passed)


def test_a_real_line_is_detected(fit):
    r = fit.run(0.2, 0.002)
    assert r["status"] == "ok" and abs(r["A_X"] - 5.4) < 0.02
    assert r["detection_z"] > 3 and detection_verdict(r).ok


def test_noise_is_not_a_detection(fit):
    r = fit.run(0.02, 0.05)
    assert r["status"] == "ok"
    assert np.isfinite(r["detection_z"]) and r["detection_z"] < 3
    assert not detection_verdict(r).ok


def test_only_the_line_absent_probe_goes_without_departures(fit):
    fit.run(0.2, 0.002)
    bare = [a for a, nd in fit.passed if nd is None]
    assert len(bare) == 1 and bare[0] < AXIS[0]
    assert all(nd is not None for a, nd in fit.passed if a >= AXIS[0])
