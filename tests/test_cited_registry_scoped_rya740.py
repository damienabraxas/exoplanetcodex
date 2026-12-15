"""RYA-740: the cited-NLTE registry is one file holding every element's declaration. Adding Li's
table (and its competing CO5BOLD row) must not make Mg/Ca/Na/P/S/Si cells STALE; changing an
element's OWN declaration must; and the loader module is code (CODE_DRIFT), never data."""
import hashlib
import subprocess

from pipeline import coverage_report as cr
from pipeline import run_matrix as rm

REG = cr._CITED_REGISTRY
#: the commit this branch started from (main d4b8cf9e): no Li table in the registry yet
BASE = "d4b8cf9e"


def _digest(commit):
    return hashlib.sha256(cr._git_text(commit, REG).encode("utf-8")).hexdigest()


def _rec(commit, extra=()):
    return {"code_commit": commit,
            "inputs": [{"kind": "cited_nlte", "name": REG, "digest": _digest(commit)},
                       {"kind": "cited_nlte", "name": "pipeline/solar_nlte_tables.py", "digest": "old"},
                       *extra]}


def _now():
    return [{"kind": "cited_nlte", "name": REG, "digest": rm._file_fingerprint(rm.ROOT / REG)},
            {"kind": "cited_nlte", "name": "pipeline/solar_nlte_tables.py", "digest": "new"}]


def test_another_elements_table_does_not_restale_mg():
    assert cr._git_text(BASE, REG) != cr._git_text(None, REG), "the registry changed on this branch"
    assert cr._cited_declarations_moved("Mg", BASE, _digest(BASE)) is False
    state, why = cr._staleness(_rec(BASE), _now(), "Mg", (5000.0, 6000.0))
    assert state == "CODE_DRIFT" and "solar_nlte_tables.py" in why, (state, why)


def test_the_elements_own_declaration_does_restale():
    assert cr._cited_declarations_moved("Li", BASE, _digest(BASE)) is True
    state, why = cr._staleness(_rec(BASE), _now(), "Li", (6000.0, 7000.0))
    assert state == "STALE" and REG in why


def test_an_unproven_build_registry_is_stale():
    assert cr._cited_declarations_moved("Mg", BASE, "not-the-recorded-digest") is None
    assert cr._cited_declarations_moved("Mg", None, _digest(BASE)) is None
