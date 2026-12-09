"""RYA-740 -- the Li I 670.8 nm doublet reaches the synthesis with the NIST/Yan gf.

The invariant (not the example): after `gf_resolver.apply_to_synth_array`, each of the four
isotope-coded components of the GES v6 Li I 6707 feature carries exactly its NIST ASD
(Yan+1998, AAA) log gf. Before RYA-740 the canonical rows held the multiplet total on D2, and
the synthesis ran 7Li D2 at +0.177 and 7Li D1 at -0.600 (total +0.07 dex, branching 6:1).
"""
from __future__ import annotations

import csv
from pathlib import Path

import numpy as np
import pytest

from pipeline import gf_resolver as gr

ROOT = Path(__file__).resolve().parents[1]

# NIST ASD / Wiese & Fuhr 2009 Table 19 (Yan, Tambasco & Drake 1998), AAA.
D2 = -0.0018
D1 = -0.3028

# The GES v6 HFS/ISO delivery's four rows (wave_A, loggf, isotope), as shipped.
GES_LI = [(6707.764, -0.002, 7), (6707.914, -0.303, 7),
          (6707.922, -0.002, 6), (6708.073, -0.303, 6)]


def _synth_array():
    dt = [("element", "<U8"), ("ion", "<i4"), ("molecule", "<U2"), ("wave_A", "<f8"),
          ("lower_state_eV", "<f8"), ("loggf", "<f8"), ("spectrum_synthe_isotope", "<i4")]
    return np.array([("Li 1", 1, "F", w, 0.0, g, iso) for w, g, iso in GES_LI], dtype=dt)


@pytest.fixture(autouse=True)
def _fresh_index():
    gr._index.cache_clear() if hasattr(gr._index, "cache_clear") else None
    yield


def test_synthesis_components_equal_nist():
    arr = gr.apply_to_synth_array(_synth_array())
    got = {(round(float(w), 3), int(i)): float(g)
           for w, g, i in zip(arr["wave_A"], arr["loggf"], arr["spectrum_synthe_isotope"])}
    assert got[(6707.764, 7)] == pytest.approx(D2, abs=0.002)   # 7Li D2
    assert got[(6707.914, 7)] == pytest.approx(D1, abs=0.002)   # 7Li D1
    assert got[(6707.922, 6)] == pytest.approx(D2, abs=0.002)   # 6Li D2
    assert got[(6708.073, 6)] == pytest.approx(D1, abs=0.002)   # 6Li D1


def test_7li_branching_is_two_to_one():
    arr = gr.apply_to_synth_array(_synth_array())
    li7 = arr[arr["spectrum_synthe_isotope"] == 7]
    d2, d1 = (float(li7["loggf"][li7["wave_A"] < 6707.8][0]),
              float(li7["loggf"][li7["wave_A"] > 6707.8][0]))
    assert 10 ** (d2 - d1) == pytest.approx(2.0, rel=0.01)


def test_nist_reference_rows_are_the_component_values():
    rows = [r for r in csv.DictReader(
        (l for l in open(ROOT / "data/linelists/nist_reference.csv", newline="")
         if not l.startswith("#"))) if r["element"] == "Li"]
    by_wl = {round(float(r["wavelength_air_A"]), 2): r for r in rows}
    assert float(by_wl[6707.76]["log_gf"]) == pytest.approx(D2, abs=0.002)
    assert float(by_wl[6707.91]["log_gf"]) == pytest.approx(D1, abs=0.002)
    assert {by_wl[6707.76]["nist_grade"], by_wl[6707.91]["nist_grade"]} == {"AAA"}
    # the multiplet total must never sit on a component again
    total = np.log10(10 ** D2 + 10 ** D1)
    for r in rows:
        assert abs(float(r["log_gf"]) - total) > 0.1
