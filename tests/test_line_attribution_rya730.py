"""RYA-730: a fit is credited to a line only when that line makes the absorption."""
import numpy as np
import pandas as pd
import pytest

from pipeline import line_attribution as la

DT = [("element", "U8"), ("wave_A", "f8"), ("lower_state_eV", "f8"), ("loggf", "f8")]


def _ctx(rows):
    return {"linelist": np.array(rows, dtype=DT), "atmosphere": None, "teff": 0, "logg": 0,
            "feh": 0, "vturb": 0, "isotopes": None, "solar_abund": None, "atom_code": 25,
            "solar_A": 5.4, "resolving_power": 1e5, "macroturbulence": 0, "vsini": 0}


def _canon(rows):
    return pd.DataFrame(rows, columns=["species", "wavelength_air_A", "excitation_potential_eV",
                                       "gf_tier", "gf_sigma_dex", "nist_grade"])


@pytest.fixture
def synth(monkeypatch):
    """Optically thin: each line absorbs 10**loggf in one pixel, whatever its ion."""
    from pipeline import abundances_derive as ad

    def fake(x, *a, **k):
        ll, f = a[5], np.ones(len(x))
        for r in ll:
            i = int(np.argmin(np.abs(np.asarray(x) * 10 - r["wave_A"])))
            f[i] -= 10 ** r["loggf"]
        return f
    monkeypatch.setattr(ad, "_synth_flux_at_abund", fake)


CANON = _canon([("Mn I", 5000.0, 2.0, "LAB", 0.02, ""), ("Mn I", 5000.3, 3.0, "K07", None, ""),
                ("Mn III", 5000.2, 24.0, "K07", None, "")])
ROWS = [("Mn 1", 5000.0, 2.0, -1.0), ("Mn 1", 5000.3, 3.0, -2.0), ("Mn 3", 5000.2, 24.0, -9.0),
        ("Fe 1", 5000.1, 2.0, -0.5)]


def test_an_invisible_ion_beside_a_real_line_is_not_measured(synth):
    c = _ctx(ROWS)
    at = la.Attribution(c, "Mn", la.row_classes(c["linelist"], "Mn", CANON))
    assert list(at.cls) == ["I|graded", "I|theoretical", "III|theoretical", ""]
    assert at.share(5000.0, 2.0, 0.5, "I", "/tmp") == pytest.approx(0.1 / 0.11, abs=1e-6)
    s = at.share(5000.2, 24.0, 0.5, "III", "/tmp")
    assert s < 1e-6 and la.rejection(s, "Mn").startswith("NOT-THIS-LINE")
    assert la.rejection(at.share(5000.3, 3.0, 0.5, "I", "/tmp"), "Mn")     # 9%
    assert not la.rejection(0.5, "Mn") and not la.rejection(None, "Mn")


def test_a_line_alone_needs_no_synthesis():
    c = _ctx([("Mn 1", 5000.0, 2.0, -1.0), ("Fe 1", 5000.1, 2.0, -0.5)])
    at = la.Attribution(c, "Mn", la.row_classes(c["linelist"], "Mn", CANON))
    assert at.share(5000.0, 2.0, 0.5, "I", "/tmp") == 1.0


def test_two_graded_lines_of_one_ion_share_the_credit(synth):
    can = _canon([("Mn I", 5000.0, 2.0, "LAB", 0.02, ""), ("Mn I", 5000.3, 3.0, "LAB", 0.02, "")])
    c = _ctx(ROWS[:2])
    at = la.Attribution(c, "Mn", la.row_classes(c["linelist"], "Mn", can))
    assert at.share(5000.3, 3.0, 0.5, "I", "/tmp") == 1.0


def test_a_reused_fit_keeps_its_detection_result():
    from pipeline.constraint_gate import detection_verdict
    from pipeline.line_patch import res_from_row
    row = {"abundance": "5.4", "detection_z": "0.4", "a_upper": "5.9", "excluded_reason": "",
           "continuum_method": "x; applied; FREE CONTINUUM scale 1.01 (RYA-470)"}
    r = res_from_row(row, "s")
    assert not detection_verdict(r).ok and r["continuum_scale"] == "1.01"


def test_a_free_continuum_note_is_not_a_continuum_change():
    from pipeline.line_patch import continuum_drift
    row = {"continuum_level": "1.0012",
           "continuum_method": "deg 1; applied; FREE CONTINUUM scale 1.01023 (RYA-470)"}
    assert not continuum_drift(row, 1.0012, "deg 1; applied")
    assert continuum_drift(row, 1.0012, "deg 1; CONTINUUM_UNCONSTRAINED: 9 selected pixels")


def test_a_stored_fit_survives_another_machine_but_not_a_moved_continuum():
    """The two real cases that set the tolerance: arithmetic noise, and Mn I 3800.546."""
    from pipeline.line_patch import continuum_drift
    row = {"continuum_level": "0.8417328153666873", "continuum_method": "x; applied"}
    assert continuum_drift(row, 0.8417328644520581, "x; applied") == ""
    assert continuum_drift(row, 0.8417328153666873 * (1 + 8.5e-4), "x; applied")
    assert continuum_drift(row, 0.8417328153666873, "x; not applied")


@pytest.mark.parametrize("accepted,want", [("False", "CHECKED"), ("True", "OWED")])
def test_a_merged_lines_undetected_feature_owes_no_correction(monkeypatch, accepted, want):
    """Mn I 6827.162 sits in the feature fitted at 6827.502, which ENGINE-A's file lacks."""
    from pipeline import line_coverage as lc
    monkeypatch.setattr(lc.merged_lines, "components", lambda sp, w, ep=None: [6827.4])
    monkeypatch.setattr(lc, "_ion_not_in_grid", lambda *a: "")
    monkeypatch.setattr(lc, "_in_named_set", lambda *a: True)
    pool = "SET-MN_THEORETICAL"
    sel = [{"species": "Mn I", "wavelength_air_A": "6827.162", "fate": "not in this pool", "detail": ""},
           {"species": "Mn I", "wavelength_air_A": "6827.502", "fate": "fitted", "detail": ""}]
    lte = {"wavelength_air_A": "6827.502", "abundance": "5.7", "in_aggregate": accepted,
           "excluded_reason": "" if accepted == "True" else "NOT-DETECTED: z = 0.8"}
    other = {"wavelength_air_A": "5000.0", "abundance": "5.4", "in_aggregate": "True",
             "nlte_delta_dex": "0.05"}
    st, why = lc._line_in_treatment("Mn", "I", "VIS", "ENGINE-A", 6827.162, [(pool, sel[0])],
                                    [(pool, [other])], [], {"I": {}}, [], ep=5.0,
                                    fits_1d=[(pool, [lte])], sels=[(pool, sel)])
    assert st == want, why
