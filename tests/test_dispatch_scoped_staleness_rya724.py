"""RYA-724: the dispatcher re-runs a cell only when an input the cell can SEE has moved.

An S I quarantine row at 4695 A moved the window-scoped registry digest of every element's
VIS cell. Coverage (`coverage_report._staleness`) already knew that a cull reaches only its
own species; the dispatcher compared the raw hash and would have re-run finished Ti/Fe/...
cells. `run_matrix._moved_out_of_reach` now asks the coverage test.
"""
from types import SimpleNamespace

from pipeline import coverage_report as cr
from pipeline import run_matrix as rm

D = SimpleNamespace(ion="I", lo_A=4200.0, hi_A=6910.0)
PUB = [{"treatment": "1D-LTE", "uncertainty_indicator_ids": []}]
REC = {"inputs_hash": "old", "inputs": [{"kind": "registry_scoped", "name": "x", "digest": "a"}]}


def _run(monkeypatch, verdict):
    monkeypatch.setattr(rm, "input_fingerprints", lambda *a, **k: [])
    monkeypatch.setattr(cr, "_staleness", lambda *a, **k: verdict)
    monkeypatch.setattr(cr, "_pool_waves", lambda p: [])
    return rm._moved_out_of_reach(D, None, REC, PUB, "Ti", None, "recorded inputs_hash x != y")


def test_another_species_row_leaves_the_cell_current(monkeypatch):
    ok, why = _run(monkeypatch, ("", ""))
    assert ok and "Ledger unchanged" in why


def test_a_visible_input_change_still_reruns(monkeypatch):
    ok, why = _run(monkeypatch, ("STALE", "inputs changed since the build: problem_children"))
    assert not ok and "STALE" in why


def test_a_code_change_still_reruns(monkeypatch):
    ok, why = _run(monkeypatch, ("CODE_DRIFT", "code changed since the build"))
    assert not ok and "CODE_DRIFT" in why


def test_an_unavailable_check_never_skips(monkeypatch):
    def boom(*a, **k):
        raise RuntimeError("no git")
    monkeypatch.setattr(rm, "input_fingerprints", boom)
    ok, why = rm._moved_out_of_reach(D, None, REC, PUB, "Ti", None, "recorded inputs_hash x != y")
    assert not ok and "unavailable" in why
