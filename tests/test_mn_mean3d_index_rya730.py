"""RYA-730: the Mn <3D> aux names all seven of its Teff 5777 models solar. The record's own
name decides which one is; no match, or two, is refused."""
import struct

import numpy as np
import pytest

from pipeline import gerber_nlte as G

KEY = "FakeIndex@mean3D"


def _deck(tmp_path, monkeypatch, names):
    recs, rows, ptr = b"", [], 1001
    for i, name in enumerate(names):
        rec = (name.encode().ljust(G._DECK_ID_BYTES, b" ") + struct.pack("<ii", 2, 1)
               + struct.pack("<dd", 0.1, 1.0) + struct.pack("<dd", i + 1.0, i + 1.0))
        rows.append(dict(id="p5777_alias", teff=5777.0, logg=4.44, feh=0.0, abundance=5.2,
                         pointer=ptr, feh_aux=0.0, feh_from_name=False))
        ptr += len(rec)
        recs += rec
    (tmp_path / "deck.bin").write_bytes(b"\0" * 1000 + recs)
    monkeypatch.setitem(G.DECKS, KEY, dict(Z=25, atom="a", aux="x", grid="deck.bin",
                                           read_via="direct"))
    monkeypatch.setitem(G._AUX_ROW_CACHE, KEY, rows)
    monkeypatch.setattr(G, "GT", str(tmp_path))


def _read():
    return G.read_deck_node(KEY, 5777.0, 4.44, 0.0, 5.2)


def test_the_record_that_is_the_sun_is_served(tmp_path, monkeypatch):
    _deck(tmp_path, monkeypatch, ["t5777g44m10", "t5777g44p05", "t5777g44m00", "t5777g44m05"])
    d = _read()
    assert np.all(d["departures"] == 3.0) and d["corners"][0].startswith("t5777g44m00")


@pytest.mark.parametrize("names", [["t5777g44m10", "t5777g44m20"],
                                   ["t5777g44m00", "t5777g44m00"]])
def test_no_match_or_two_is_refused(tmp_path, monkeypatch, names):
    _deck(tmp_path, monkeypatch, names)
    with pytest.raises(G.GerberDeckError, match="Refusing to choose"):
        _read()


def test_a_single_wrong_record_is_still_refused(tmp_path, monkeypatch):
    _deck(tmp_path, monkeypatch, ["t5777g44m10"])
    with pytest.raises(G.GerberDeckError, match="pointer is wrong"):
        _read()
