"""RYA-730: finished cells move between hosts byte for byte, or not at all."""
import hashlib
import json

import pytest

from scripts import transfer_run_cells as t

KEY = "solar|Mn|I|VIS|inst|hold|{}|SYNTH|GRADED"


def _put(root, deck, text, at="2026-12-23T10:00:00Z", h="h1", products=()):
    rel = f"data/results/band_products/{deck}/x_lines.csv"
    f = root / rel
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_text(text)
    led = t._load(root / t.LEDGER)
    led[KEY.format(deck)] = {
        "inputs_hash": h, "recorded_at": at, "products": list(products),
        "artifacts": [{"path": rel, "sha256": hashlib.sha256(text.encode()).hexdigest()}]}
    t._dump(root / t.LEDGER, led)
    return f


def _pack(root, out):
    return t.pack(root, out, "solar", "Mn", [])


def test_a_cell_arrives_with_its_files_and_empty_pools(tmp_path):
    a, b = tmp_path / "a", tmp_path / "b"
    _put(a, "om", "1")
    _put(a, "pub", "2", products=["p"]).unlink()           # a clone holds no band_products
    t._dump(a / t.EMPTY, {KEY.format("e"): {"inputs_hash": "h", "at": "1"},
                          "solar|Fe|I|VIS|i|h|e|SYNTH|GRADED": {"inputs_hash": "h", "at": "1"}})
    assert _pack(a, tmp_path / "p")["cells"] == 1          # the published one travels by git
    r = t.merge(b, [tmp_path / "p"], apply=False)
    assert len(r["taken"]) == 1 and not (b / t.LEDGER).exists()
    t.merge(b, [tmp_path / "p"], apply=True)
    entry = t._load(b / t.LEDGER)[KEY.format("om")]
    assert entry == t._load(a / t.LEDGER)[KEY.format("om")] and t.intact(b, entry)
    assert list(t._load(b / t.EMPTY)) == [KEY.format("e")]
    assert t.merge(b, [tmp_path / "p"], apply=True)["kept"] == [KEY.format("om")]


def test_changed_bytes_are_refused_and_nothing_is_written(tmp_path):
    a, b = tmp_path / "a", tmp_path / "b"
    f = _put(a, "om", "1")
    _pack(a, tmp_path / "p")
    (tmp_path / "p" / "files" / f.relative_to(a)).write_text("tampered")
    with pytest.raises(SystemExit, match="ledger digest"):
        t.merge(b, [tmp_path / "p"], apply=True)
    assert not (b / t.LEDGER).exists()
    f.write_text("changed after the run")
    assert _pack(a, tmp_path / "p2")["not_intact"] == [KEY.format("om")]


@pytest.mark.parametrize("at,taken", [("2026-12-23T09:00:00Z", 0), ("2026-12-23T11:00:00Z", 1)])
def test_only_a_later_build_replaces_one_at_other_inputs(tmp_path, at, taken):
    a, b = tmp_path / "a", tmp_path / "b"
    _put(a, "om", "new", at=at, h="h2")
    mine = _put(b, "om", "mine")
    _pack(a, tmp_path / "p")
    assert len(t.merge(b, [tmp_path / "p"], apply=True)["taken"]) == taken
    assert mine.read_text() == ("new" if taken else "mine")


def test_a_file_of_a_kept_cell_is_never_overwritten(tmp_path):
    a, b = tmp_path / "a", tmp_path / "b"
    _put(a, "om", "incoming")
    _put(b, "om", "mine")
    led = json.loads((b / t.LEDGER).read_text())
    led[KEY.format("other")] = led.pop(KEY.format("om"))   # another cell here owns that path
    t._dump(b / t.LEDGER, led)
    _pack(a, tmp_path / "p")
    with pytest.raises(SystemExit, match="would overwrite"):
        t.merge(b, [tmp_path / "p"], apply=True)


def test_a_path_outside_the_worktree_is_refused(tmp_path):
    with pytest.raises(SystemExit, match="leaves the worktree"):
        t.intact(tmp_path, {"artifacts": [{"path": "../x", "sha256": "0"}]})


def test_a_rebuild_at_the_same_inputs_is_taken_only_when_asked_and_later(tmp_path):
    a, b = tmp_path / "a", tmp_path / "b"
    _put(a, "ts", "fixed", at="2026-12-23T12:00:00Z")
    f = _put(b, "ts", "before the fix", at="2026-12-23T10:00:00Z")
    _pack(a, tmp_path / "p")
    assert t.merge(b, [tmp_path / "p"], apply=True)["taken"] == []
    assert t.merge(b, [tmp_path / "p"], apply=True, rebuilt=True)["taken"] == [KEY.format("ts")]
    assert f.read_text() == "fixed"
    assert t.merge(b, [tmp_path / "p"], apply=True, rebuilt=True)["taken"] == []


def test_a_published_cell_measured_again_is_carried(tmp_path):
    """RYA-735: it keeps its `products` record, and the other host still holds the old build."""
    a, b = tmp_path / "a", tmp_path / "b"
    _put(b, "pub", "october", at="2026-10-27T10:00:00Z", h="h0", products=["p"]).unlink()
    f = _put(a, "pub", "december", at="2026-12-30T08:00:00Z", products=["p"])
    r = _pack(a, tmp_path / "p")
    assert r["cells"] == 1 and r["not_intact"] == []
    assert t.merge(b, [tmp_path / "p"], apply=True)["taken"] == [KEY.format("pub")]
    assert (b / f.relative_to(a)).read_text() == "december"
