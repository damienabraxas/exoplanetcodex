"""RYA-740: the Asplund atmosphere term for a species with no Scott+2015 / Asplund Table 3 row
comes from its cited solar 3D table -- half the cited effect -- and never displaces Scott."""
import pandas as pd

from pipeline import asplund_atmosphere as aa
from pipeline import solar_nlte_tables as snt


def test_li_takes_the_larger_of_half_its_effect_and_half_the_model_spread():
    got = aa.scott_atmosphere("Li", "I", [6707.764])
    cited = snt.deltas("Li", "I", [6707.764], "3D", star="solar")[6707.764]
    alt = [d for d, _, _ in snt.competing_3d("Li", "I", [6707.764], star="solar")[6707.764]]
    assert alt, "the CO5BOLD correction (Harutyunyan+2018) is declared beside Wang+2021"
    want = max(abs(cited) / 2, abs(sum(alt) / len(alt) - cited) / 2)
    assert got is not None and abs(got["temperature_structure_dex"] - want) < 1e-12
    assert got["temperature_structure_dex"] >= abs(cited) / 2
    assert got["inhomogeneity_dex"] == 0.0


def test_a_competing_model_is_never_applied_as_the_correction():
    # the applied leg is still the adopted table's; competing_3d only prices the spread
    assert snt.deltas("Li", "I", [6707.764], "3D", star="solar")[6707.764] == -0.02


def test_no_other_table_declares_a_competing_model_silently():
    import yaml
    for t in yaml.safe_load(snt.REGISTRY.read_text())["tables"]:
        for c in t.get("competing_3d", []) or []:
            assert c.get("citation") and c.get("bibliography_key"), t["element"]


def test_a_scott_species_is_never_priced_from_its_cited_table():
    t = pd.read_csv(aa.SCOTT2015)
    for el, ion in {(r.element, r.ion) for r in t.itertuples()}:
        got = aa.scott_atmosphere(el, ion, [])
        assert got is not None and "cited_3d_nlte_minus_1d_lte_dex" not in got, (el, ion)


def test_no_cited_line_in_the_pool_means_no_term():
    assert aa.cited_3d_atmosphere("Li", "I", [6103.6]) is None
