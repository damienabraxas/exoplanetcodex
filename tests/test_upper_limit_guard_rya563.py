"""
tests/test_upper_limit_guard_rya563.py
======================================
RYA-563 — Lithium (Li I) UPPER_LIMIT disposition guard (durable helper).

Li I 6707.84 carries the registry disposition `required_treatment=upper_limit`
(data/registry/problem_children.csv; RYA-103/458: "CN-blended; a clean low value
is a RED FLAG. Carried as UPPER_LIMIT, never a point value."). The reference-blind
two-engine floor may NOT emit a synthesis point value for such an element.

These pin the LAW of the registry-sourced `is_upper_limit_disposition` helper —
single source of truth = problem_children.csv, no hardcoded element list. The
consumer-side enforcement in the RYA-527 re-emit ladder is exercised separately on
the RYA-527 stack (where that script lives).
"""
import pytest

from pipeline import engine_selection as es


@pytest.fixture
def july_registry(tmp_path, monkeypatch):
    """The registry as RYA-563 ratified it: Li I 6707.84 at required_treatment=upper_limit.

    RYA-740 re-evaluated Li to a detection in the live registry, so the live file can no
    longer serve as the example of an upper-limit element. These tests pin the LAW (a
    registry-sourced veto), so they run against a fixture registry that holds the
    disposition, never against whichever element happens to carry it today.
    """
    import csv
    from pipeline import engine_selection as es
    rows = list(csv.reader(es._REGISTRY_CSV.open(encoding="utf-8")))
    for r in rows[1:]:
        if r and r[0] == "Li I":
            r[3] = "upper_limit"
    p = tmp_path / "problem_children.csv"
    with p.open("w", newline="", encoding="utf-8") as fh:
        csv.writer(fh).writerows(rows)
    monkeypatch.setattr(es, "_REGISTRY_CSV", p)
    return p


def test_an_upper_limit_row_is_an_upper_limit_disposition(july_registry):
    # an element whose registry row says upper_limit is reported as one
    assert es.is_upper_limit_disposition('Li') is True


def test_disposition_follows_the_registry_not_the_element(july_registry):
    # RYA-740: the same element with the row changed is no longer an upper limit
    import csv
    rows = list(csv.reader(july_registry.open(encoding="utf-8")))
    for r in rows[1:]:
        if r and r[0] == "Li I":
            r[3] = "synthesis"
    with july_registry.open("w", newline="", encoding="utf-8") as fh:
        csv.writer(fh).writerows(rows)
    assert es.is_upper_limit_disposition('Li') is False


def test_non_upper_limit_element_is_false():
    # Fe has no upper_limit disposition — the helper must not over-match.
    assert es.is_upper_limit_disposition('Fe') is False
