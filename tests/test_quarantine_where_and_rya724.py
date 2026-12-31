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


def _republish(monkeypatch, tmp_path, *, withdrawn_sha, codes=None):
    """Publish one product whose key is already in quarantine; return (rc, written feed)."""
    import hashlib
    src = tmp_path / "XI_VIS_h_SYNTH_products.csv"
    src.write_text("element,ion,band,instrument,treatment,A,sigma_stat,sigma_syst,n_lines,"
                   "n_excluded,route\nX,I,VIS,inst,1D-LTE,7.0,0.05,0.05,3,0,SYNTH\n")
    sha = hashlib.sha256(src.read_bytes()).hexdigest()
    monkeypatch.setattr(pp, "write_feed", lambda out, d: written.update(d))
    written = {}
    empty = {"schema": pp.SCHEMA, "element": "X", "star": "solar", "version": "1.0",
             "products": [], "archive": [], "quarantine": []}
    state = {"doc": empty}
    monkeypatch.setattr(pp, "load", lambda e, s: json.loads(json.dumps(state["doc"])))
    monkeypatch.setattr(pp.pe, "evaluate", lambda *a, **k: [])
    argv = ["publish_product.py", "--from", str(src), "--holding", "h", "--tier", "ALL",
            "--reason", "rerun"]
    monkeypatch.setattr(sys, "argv", argv)
    rc = pp.main()
    assert rc == 0 and len(written["products"]) == 1, "the fixture must publish on its own"
    row = dict(written["products"][0], quarantine_reason="by hand", quarantined_at="t")
    assert row["provenance"]["sha256"] == sha
    if codes:
        row["quarantine_codes"] = codes
    row["provenance"] = dict(row["provenance"],
                             sha256=sha if withdrawn_sha == "same" else "0" * 64)
    state["doc"] = dict(empty, quarantine=[row])
    written.clear()
    return pp.main(), written


def test_a_hand_withdrawal_stands_when_the_artifact_is_the_same(monkeypatch, tmp_path):
    rc, doc = _republish(monkeypatch, tmp_path, withdrawn_sha="same")
    assert rc == 0 and not doc            # nothing written: still withdrawn, not live


def test_a_new_measurement_replaces_a_hand_withdrawal(monkeypatch, tmp_path):
    rc, doc = _republish(monkeypatch, tmp_path, withdrawn_sha="other")
    assert rc == 0 and len(doc["products"]) == 1 and not doc["quarantine"]


def test_a_gate_quarantine_is_judged_again(monkeypatch, tmp_path):
    rc, doc = _republish(monkeypatch, tmp_path, withdrawn_sha="same", codes=["X"])
    assert rc == 0 and len(doc["products"]) == 1 and not doc["quarantine"]
