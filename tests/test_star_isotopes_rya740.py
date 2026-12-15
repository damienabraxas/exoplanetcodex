"""RYA-740: a star's declared isotope mix reaches the synthesis and the run ledger, for the
element it names and no other."""
import numpy as np
import pytest

from pipeline import star_isotopes as si


def _tables():
    iso = np.array([(1., 1, 1.0078, 0.999885), (3., 6, 6.0151, 0.0759), (3., 7, 7.0160, 0.9241),
                    (6., 12, 12.0, 0.9893), (6., 13, 13.0034, 0.0107)],
                   dtype=[("atomic_code", "f8"), ("mass_number", "i8"),
                          ("molecular_weight", "f8"),
                          ("relative_abundance_in_the_solar_system", "f8")])
    chem = np.array([(1, "H"), (3, "Li"), (6, "C")],
                    dtype=[("atomic_num", "i8"), ("symbol", "U2")])
    return iso, chem


def test_sun_li_is_7li_only_and_nothing_else_moves():
    iso, chem = _tables()
    out = si.apply(iso, chem, "solar")
    f = out["relative_abundance_in_the_solar_system"]
    li = out["atomic_code"] == 3
    assert f[li & (out["mass_number"] == 6)][0] == 0.0
    assert f[li & (out["mass_number"] == 7)][0] == 1.0
    assert np.array_equal(f[~li], iso["relative_abundance_in_the_solar_system"][~li])
    assert iso["relative_abundance_in_the_solar_system"][1] == 0.0759   # input untouched


def test_ledger_row_only_for_the_named_element():
    assert si.fingerprint("solar", "Li") is not None
    assert si.fingerprint("solar", "Fe") is None
    assert si.fingerprint("solar", "C") is None


def test_star_without_a_declaration_keeps_the_table():
    iso, chem = _tables()
    assert si.apply(iso, chem, "procyon") is iso


def test_incomplete_mix_refuses(monkeypatch):
    iso, chem = _tables()
    monkeypatch.setattr(si, "overrides", lambda star: {"Li": {7: 1.0}})
    with pytest.raises(ValueError):
        si.apply(iso, chem, "solar")
