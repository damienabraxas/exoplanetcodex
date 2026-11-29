"""RYA-717: an element with no registered Engine-A grid but a CITED solar 1D table (P: AK26)
gets its model axis from that table -- otherwise _emit_departure raises after the 1D-LTE
product is written and the cell FAILS."""
import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))

from pipeline import solar_nlte_tables, treatment_axes as T  # noqa: E402


def _declared(element):
    return {t["model"] for t in yaml.safe_load(solar_nlte_tables.REGISTRY.read_text())["tables"]
            if t["element"] == element and "1D" in t["legs"]}


def test_cited_only_element_takes_the_tables_model_axis():
    import derive_band_products as d
    from config.constants import NLTE_CORRECTION_ELEMENTS
    assert "P" not in NLTE_CORRECTION_ELEMENTS or not NLTE_CORRECTION_ELEMENTS["P"]
    assert d.engine_a_model("P") == _declared("P").pop()
    assert d.engine_a_model("P") in T.MODELS
    assert T.DISPLAY_MODEL[d.engine_a_model("P")] in T.axes_for("ENGINE-A", model="korotin").display


def test_an_element_with_neither_grid_nor_table_still_has_no_axis():
    import derive_band_products as d
    assert not _declared("Ni")
    assert d.engine_a_model("Ni") is None


def test_the_p_table_reproduces_the_authors_grid_at_the_sun():
    sys.path.insert(0, str(ROOT / "scripts"))
    import rya717_p_ak26_nlte as m
    from config.constants import get_star_params
    sp = get_star_params("solar")
    g = m.read_grid()
    want = m.correction(g, m.REPRESENTATIVE[10581.57], float(sp["teff"]), float(sp["logg"]))
    got = solar_nlte_tables.deltas("P", "I", [10581.577], "1D", star="solar")
    assert abs(got[10581.577] - round(want, 4)) < 1e-9
    # bracketing: the solar value lies between the grid's own log g 4 and 5 nodes
    lo, hi = sorted([g[(0.0, 10529.5, 5750)][4], g[(0.0, 10529.5, 5750)][5]])
    assert lo - 0.05 <= got[10581.577] <= hi + 0.05


def test_a_1d_only_cited_table_does_not_owe_a_3d_product():
    from pipeline import coverage_report as c
    n, why = c.correction_reach("P", "I", "ENGINE-A-3DNLTE", [10581.577])
    assert n == 0 and "no cited 3D" in why
    # a table that declares a 3D leg still serves it
    n_na, _ = c.correction_reach("Na", "I", "ENGINE-A-3DNLTE", [5682.633])
    assert n_na == 1
