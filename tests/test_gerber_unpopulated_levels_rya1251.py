"""RYA-1251: a departure grid's 0/0 levels must not turn a synthesis block into zero flux."""
import numpy as np
import pytest

from pipeline import gerber_nlte as gn


def _deck(dep):
    dep = np.asarray(dep, float)
    return dict(departures=dep, tau=np.arange(dep.shape[0], dtype=float), ndep=dep.shape[0],
                nk=dep.shape[1], Z=11, atom_path="atom.na_qmh")


def test_gap_from_the_surface_becomes_no_departure_and_nothing_else_moves():
    d = _deck([[1.1, np.nan, np.inf], [1.2, np.nan, 280.0], [1.0, 8.0, 40.0]])
    out = gn.fill_unpopulated(d, "Na")
    assert out["departures"].tolist() == [[1.1, 1, 1], [1.2, 1, 280.0], [1.0, 8.0, 40.0]]
    assert out["n_unpopulated"] == 3
    assert np.isnan(d["departures"]).any()        # the caller's own array is not edited


def test_a_whole_grid_is_returned_untouched():
    d = _deck([[1.0, 2.0], [1.0, 1.0]])
    assert gn.fill_unpopulated(d, "Mg") is d


@pytest.mark.parametrize("dep", [
    [[1.0, 1.0], [1.0, np.nan], [1.0, 1.0]],                      # a hole below good layers
    [[1.0, np.nan], [1.0, 1.0], [1.0, np.nan]],                   # surface gap plus a deep hole
    [[1.0, np.nan], [1.0, np.nan], [1.0, np.nan]],                # a level with no value at all
])
def test_any_other_gap_is_a_damaged_grid(dep):
    with pytest.raises(gn.GerberDeckError, match="damaged"):
        gn.fill_unpopulated(_deck(dep), "Na")


def test_bsyn_is_never_handed_a_nan():
    with pytest.raises(gn.GerberDeckError, match="zero flux"):
        gn.as_ispec_tuple(_deck([[1.0, np.nan], [1.0, 1.0]]), 6.2)
