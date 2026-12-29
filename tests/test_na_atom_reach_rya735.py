"""Na: the Gerber atom forms Na I and Na II lines in NLTE, and holds Na III only as a reservoir."""
import pytest

from pipeline import gerber_nlte as G
from scripts import rya1055_atom_ion_reach as R


@pytest.mark.parametrize("deck", ["Na", "Na@mean3D"])
def test_na_iii_is_refused_and_na_i_and_ii_are_not(deck):
    assert G.nlte_ion_capability(deck, "I") == (True, "")
    assert G.nlte_ion_capability(deck, "II") == (True, "")
    ok, why = G.nlte_ion_capability(deck, "III")
    assert ok is False and "III NLTE unavailable on atom.na_qmh" in why


def _atom(tmp_path, second):
    f = tmp_path / "atom.x"
    f.write_text("NA\n* c\n  6.22   22.99\n2 1 1 0\n"
                 "      0.0000    2 '2p6.3s 2S           ' 1   1\n"
                 f"  16956.1702    2 '2p6.3p 2P*          ' 1   {second}\n"
                 "* RADIATIVE B-B TRANSITIONS\n"
                 "   2   1 3.199e-01 30  50 2.0 0  7.71e+08  407.273 0.00e+00  VOIGT 5897.5581 1\n")
    return f


def test_levels_that_carry_their_own_number_parse(tmp_path):
    got = R.measure(_atom(tmp_path, 2))
    assert got["n_bb_parsed"] == 1 and got["stages"][0]["nlte_capable"] is True


def test_a_misnumbered_level_is_refused(tmp_path):
    with pytest.raises(R.AtomParseError):
        R.measure(_atom(tmp_path, 5))
