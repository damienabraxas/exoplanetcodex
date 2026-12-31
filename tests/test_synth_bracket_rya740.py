"""RYA-740: the synthesis-fit abundance bracket is relative to the element, with no absolute floor.

`max(a_solar - 3, 1.0)` pinned every solar Li 6707 fit at exactly A = 1.000 (A_sun 1.05) and put the
whole search above the Sun for any element with A_sun < 1. These pin the invariant, not a value.
"""
import re
from pathlib import Path

import pytest

from pipeline.abundances_derive import synth_abundance_bracket

ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize("a_solar", [12.0, 7.5, 3.93, 1.05, 0.52, -0.1])
def test_bracket_contains_the_sun_with_room_below(a_solar):
    lo, hi = synth_abundance_bracket(a_solar)
    assert lo < a_solar - 1.0 < a_solar + 1.0 < hi


def test_bracket_is_translation_invariant():
    widths = {round(hi - lo, 9) for lo, hi in map(synth_abundance_bracket, [0.5, 1.05, 7.5])}
    below = {round(a - synth_abundance_bracket(a)[0], 9) for a in [0.5, 1.05, 7.5]}
    assert len(widths) == 1 and len(below) == 1


def test_no_caller_reintroduces_an_absolute_floor():
    pat = re.compile(r"max\(\s*[\w\[\]'\".]*a_solar[\w\[\]'\".]*\s*-\s*3(\.0)?\s*,\s*1(\.0)?\s*\)")
    hits = [f"{p.relative_to(ROOT)}" for d in ("pipeline", "scripts")
            for p in (ROOT / d).rglob("*.py") if pat.search(p.read_text(errors="ignore"))]
    assert hits == []


def test_a_full_element_verdict_replaces_that_elements_problem_rows(tmp_path):
    """RYA-740: Li's pre-fix edge_pinned rows survived the runs that no longer had them."""
    import csv
    from pipeline.element_verdict import _append_problem_csv, _PROBLEM_COLS
    p = tmp_path / "solar_problem_lines.csv"
    old = [{"element": "Li", "wavelength_air_A": "6707.764", "reason_code": "FIT_INVALID", "engine": "1D-LTE"},
           {"element": "Fe", "wavelength_air_A": "5000.0", "reason_code": "FIT_INVALID", "engine": "1D-LTE"}]
    _append_problem_csv(p, "solar", old)
    _append_problem_csv(p, "solar", [], element="Li")
    rows = list(csv.DictReader(p.open()))
    assert [r["element"] for r in rows] == ["Fe"] and list(rows[0]) == list(_PROBLEM_COLS)
