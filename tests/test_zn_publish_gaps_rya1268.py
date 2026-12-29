"""RYA-1268: gaps the first Zn publish exposed."""
from pipeline import element_publish as ep
from pipeline import line_coverage as lc

NOTE = "model_atmosphere: marcs leg missing and no ATLAS9/MARCS.GES pair for this pool"


def test_only_valued_products_without_an_atmosphere_term_get_the_leg():
    r = {"products": [{"unit": 3, "A": 4.5, "notes": [NOTE]}, {"unit": 3, "A": 4.5, "notes": [NOTE]},
                      {"unit": 1, "A": None, "notes": [NOTE]}, {"unit": 2, "A": 4.4, "notes": []},
                      {"unit": None, "A": 4.4, "notes": [NOTE]}, {"unit": 0, "skip": "x"}]}
    assert ep.atmosphere_leg_units(r) == [3]


def test_a_line_outside_the_cited_table_is_not_owed_and_one_inside_is():
    got = lc._no_cited_1d("Zn", "I", "solar", [4680.134, 4722.153])
    assert got == {"I": {4680.134: lc.NO_CITED_1D}}


def test_an_element_with_its_own_grid_still_owes_a_missing_line():
    assert lc._no_cited_1d("Mn", "I", "solar", [4680.134]) == {}
