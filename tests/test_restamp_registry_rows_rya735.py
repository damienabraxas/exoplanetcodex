"""RYA-735: new problem-line rows re-stamp only the cells they cannot have changed."""
import json

import pytest

from pipeline import run_matrix as rm
from scripts import rya735_restamp_registry_rows as rs

HEAD = ("species,lambda_or_scope,problem_class,required_treatment,observed_in,amplifies_with,"
        "severity,governing_tickets,status,population_source,notes\n")
ROW = "{},{},ATOMIC_BLEND,{},Sun,all,high,735,active,curated,n\n"
KEY = "solar|Na|I|VIS|inst|hold|eng|SYNTH|{}"


@pytest.fixture
def setup(tmp_path, monkeypatch):
    old, new = tmp_path / "old.csv", tmp_path / "new.csv"
    old.write_text(HEAD + ROW.format("Fe I", "5000.0", "exclude"))
    new.write_text(old.read_text() + ROW.format("Na I", "5100.000", "exclude"))
    monkeypatch.setattr(rm, "PROBLEM_CHILDREN", new)
    monkeypatch.setattr(rm, "LEDGER", tmp_path / "ledger.json")
    monkeypatch.setattr(rm, "EMPTY_POOLS", tmp_path / "empty.json")
    monkeypatch.setattr(rs, "ROOT", tmp_path)

    def rows(reg, extra="x"):
        return [{"kind": "other", "name": "o", "digest": extra},
                {"kind": "registry_scoped", "name": "reg[4000-6000]",
                 "digest": rm.registry_fingerprint(4000.0, 6000.0, reg)}]

    def cell(name, wave, inputs):
        (tmp_path / f"{name}_lines.csv").write_text(f"ion,wavelength_air_A\nI,{wave}\n")
        return {"inputs": inputs, "inputs_hash": rs.digest(inputs),
                "artifacts": [{"path": f"{name}_lines.csv"}]}
    ledger = {KEY.format("clean"): cell("clean", 5200.0, rows(old)),
              KEY.format("hit"): cell("hit", 5100.0, rows(old)),
              KEY.format("moved"): cell("moved", 5200.0, rows(old, "another spectrum"))}
    rm.LEDGER.write_text(json.dumps(ledger))
    rm.EMPTY_POOLS.write_text(json.dumps({KEY.format("empty"): {"inputs_hash": rs.digest(rows(old))}}))
    today = {KEY.format(n): rows(new) for n in ("clean", "hit", "moved", "empty")}
    monkeypatch.setattr(rs, "current_inputs", lambda *a: today)
    return old, new, rs.digest(rows(new)), ledger


def _run(monkeypatch, old, *more):
    monkeypatch.setattr("sys.argv", ["x", "--element", "Na", "--old-registry", str(old), *more])
    return rs.main()


def test_only_the_untouched_cell_and_the_empty_pool_become_current(setup, monkeypatch, tmp_path):
    old, _, want, before = setup
    _run(monkeypatch, old, "--apply", "--affected", str(tmp_path / "a.csv"))
    after = json.loads(rm.LEDGER.read_text())
    assert after[KEY.format("clean")]["inputs_hash"] == want
    for n in ("hit", "moved"):
        assert after[KEY.format(n)] == before[KEY.format(n)]
    assert json.loads(rm.EMPTY_POOLS.read_text())[KEY.format("empty")]["inputs_hash"] == want
    assert (tmp_path / "a.csv").read_text().split() == ["species,wavelength_air_A", "Na", "I,5100.0"]


def test_a_report_writes_nothing(setup, monkeypatch):
    before = rm.LEDGER.read_text()
    _run(monkeypatch, setup[0])
    assert rm.LEDGER.read_text() == before


def test_a_removed_row_refuses(setup, monkeypatch):
    old, new, *_ = setup
    old.write_text(old.read_text() + ROW.format("Na I", "5300.000", "exclude"))
    with pytest.raises(SystemExit, match="removed"):
        _run(monkeypatch, old, "--apply")
