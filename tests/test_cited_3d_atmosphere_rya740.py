"""RYA-740: the Asplund atmosphere term for a species with no Scott+2015 / Asplund Table 3 row
comes from its cited solar 3D table -- half the cited effect -- and never displaces Scott."""
import pandas as pd

from pipeline import asplund_atmosphere as aa
from pipeline import solar_nlte_tables as snt


def test_li_takes_half_its_cited_3d_effect():
    got = aa.scott_atmosphere("Li", "I", [6707.764])
    cited = snt.deltas("Li", "I", [6707.764], "3D", star="solar")[6707.764]
    assert got is not None and abs(got["temperature_structure_dex"] - abs(cited) / 2) < 1e-12
    assert got["inhomogeneity_dex"] == 0.0


def test_a_scott_species_is_never_priced_from_its_cited_table():
    t = pd.read_csv(aa.SCOTT2015)
    for el, ion in {(r.element, r.ion) for r in t.itertuples()}:
        got = aa.scott_atmosphere(el, ion, [])
        assert got is not None and "cited_3d_nlte_minus_1d_lte_dex" not in got, (el, ion)


def test_no_cited_line_in_the_pool_means_no_term():
    assert aa.cited_3d_atmosphere("Li", "I", [6103.6]) is None
