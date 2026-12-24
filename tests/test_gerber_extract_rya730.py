"""RYA-730: departures from a checksummed extract, on a host without the deck binary."""
import json

import pytest

from pipeline import gerber_nlte as g


@pytest.fixture()
def extract(tmp_path, monkeypatch):
    atm = tmp_path / "sun.mod"
    atm.write_text("model")
    monkeypatch.setattr(g, "GT", str(tmp_path / "no_deck_here"))
    monkeypatch.setattr(g, "deck_atmosphere", lambda e: str(atm))
    (tmp_path / "Mn_5.40.dat").write_text("departures")
    man = {"grid": g.DECKS["Mn"]["grid"], "atmosphere_sha256": g._sha256(atm),
           "nodes": {"5772/+4.44/+0.00/5.40": {"file": "Mn_5.40.dat",
                                               "sha256": g._sha256(tmp_path / "Mn_5.40.dat")}}}
    (tmp_path / "Mn.json").write_text(json.dumps(man))
    monkeypatch.setenv(g.EXTRACT_ENV, str(tmp_path))
    monkeypatch.setenv("CODEX_SYNTH_CACHE", "1")
    return tmp_path


def _get(A, teff=5772.0):
    return g._interpolate_once("Mn", "solar", teff, 4.44, 0.0, A, "/nonexistent")


def test_a_listed_node_is_served(extract):
    assert _get(5.40) == str(extract / "Mn_5.40.dat")


@pytest.mark.parametrize("A,teff", [(5.45, 5772.0), (5.40, 5000.0)])
def test_an_unlisted_node_is_refused(extract, A, teff):
    with pytest.raises(g.GerberDeckError, match="holds no departures"):
        _get(A, teff)


def test_a_changed_file_is_refused(extract):
    (extract / "Mn_5.40.dat").write_text("other")
    with pytest.raises(g.GerberDeckError, match="checksum"):
        _get(5.40)


def test_another_atmosphere_is_refused(extract):
    (extract / "sun.mod").write_text("other model")
    with pytest.raises(g.GerberDeckError, match="atmosphere"):
        _get(5.40)


def test_another_grid_is_refused(extract):
    m = json.loads((extract / "Mn.json").read_text())
    (extract / "Mn.json").write_text(json.dumps({**m, "grid": "old.bin"}))
    with pytest.raises(g.GerberDeckError, match="extract is of"):
        _get(5.40)
