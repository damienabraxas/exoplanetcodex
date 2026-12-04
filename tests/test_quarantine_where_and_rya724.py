"""RYA-724: `--quarantine-where` repeated is an AND, so a band's cells can be named alone.

S VIS needed SET-S_AMARSI2025 withdrawn in VIS only; the same selector is live in NIR.
One FIELD=VALUE could not say that without taking the NIR products too.
"""
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import publish_product as pp  # noqa: E402


def _row(band, selector, treatment):
    return {"element": "X", "ion": "I", "band": band, "holding": "h", "tier": "ALL",
            "selector": selector, "treatment": treatment, "route": "SYNTH", "A": 7.0}


def _run(monkeypatch, tmp_path, *conds, reason="r"):
    doc = {"schema": pp.SCHEMA, "element": "X", "star": "solar", "version": "1.0",
           "products": [_row("VIS", "SET-A", "ENGINE-A"), _row("VIS", "SET-B", "ENGINE-A"),
                        _row("NIR", "SET-A", "ENGINE-A")],
           "archive": [], "quarantine": []}
    written = {}
    monkeypatch.setattr(pp, "load", lambda e, s: json.loads(json.dumps(doc)))
    monkeypatch.setattr(pp, "write_feed", lambda out, d: written.update(d))
    argv = ["publish_product.py", "--element", "X", "--reason", reason]
    for c in conds:
        argv += ["--quarantine-where", c]
    monkeypatch.setattr(sys, "argv", argv)
    return pp.main(), written


def test_repeated_conditions_must_all_hold(monkeypatch, tmp_path):
    rc, doc = _run(monkeypatch, tmp_path, "band=VIS", "selector=SET-A")
    assert rc == 0
    assert [(q["band"], q["selector"]) for q in doc["quarantine"]] == [("VIS", "SET-A")]
    assert {(p["band"], p["selector"]) for p in doc["products"]} == {("VIS", "SET-B"),
                                                                     ("NIR", "SET-A")}


def test_a_single_condition_behaves_as_before(monkeypatch, tmp_path):
    rc, doc = _run(monkeypatch, tmp_path, "selector=SET-A")
    assert rc == 0 and len(doc["quarantine"]) == 2 and len(doc["products"]) == 1


def test_a_condition_without_a_field_is_refused(monkeypatch, tmp_path):
    rc, doc = _run(monkeypatch, tmp_path, "=VIS")
    assert rc == 5 and not doc
