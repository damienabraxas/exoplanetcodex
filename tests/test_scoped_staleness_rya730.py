"""RYA-730: 20 Mn I lines gained a laboratory gf with their log gf unchanged. The cells whose pool
they join are stale; every other band, ion and element is not."""
import pytest

from pipeline import coverage_report as cr
from pipeline import run_matrix as rm

BASE = "6456375e"          # the build the 20 lines are compared with
GF = "data/linelists/canonical_gf.csv"
SETS = "data/reference/line_sets/"


@pytest.fixture
def table(tmp_path):
    text = cr._git_text(BASE, GF)
    if text is None:
        pytest.skip("build commit not in this clone")
    f = tmp_path / "canonical_gf.csv"
    f.write_text(text, encoding="utf-8")
    return f


def _state(table, symbol, ion, lo, hi, set_file=None):
    win = (lo - 10.0, hi + 10.0)
    name = f"{GF}[{win[0]:.0f}-{win[1]:.0f}]"

    def rec(path, set_digest):
        rows = [{"kind": "ledger_scoped", "name": name, "digest": rm._rows_fingerprint(
            path, "wavelength_air_A", *win, overlay_element=symbol)}]
        return rows + ([{"kind": "line_set", "name": set_file, "digest": set_digest}]
                       if set_file else [])
    import hashlib
    old = hashlib.sha256(cr._git_text(BASE, set_file).encode()).hexdigest() if set_file else None
    new = rm._file_fingerprint(rm.ROOT / set_file) if set_file else None
    return cr._staleness({"code_commit": BASE + "-dirty", "inputs": rec(table, old)},
                         rec(rm.ROOT / GF, new), symbol, win, [], (), ion)[0]


def test_a_line_that_joins_the_graded_pool_restales_its_cell(table):
    assert _state(table, "Mn", "I", 3000, 3780) == "STALE"


def test_another_ion_is_not_restaled(table):
    assert _state(table, "Mn", "II", 3000, 3780) == ""


def test_a_set_is_compared_inside_the_cells_band(table):
    graded = SETS + "mn_graded_all_MnI_graded.csv"
    theory = SETS + "mn_theoretical_MnI.csv"
    assert _state(table, "Mn", "I", 3000, 3780, graded) == "STALE"
    assert _state(table, "Mn", "I", 3000, 3780, theory) == "STALE"
    assert _state(table, "Mn", "I", 13000, 13490, graded) == ""
    import hashlib
    digest = hashlib.sha256(cr._git_text(BASE, theory).encode()).hexdigest()
    assert cr._set_moved(theory, BASE, digest, (19442, 24856)) is False
    assert cr._set_moved(theory, BASE, digest, (2990, 3790)) is True


def test_an_unproven_set_file_stays_stale():
    assert cr._set_moved(SETS + "mn_theoretical_MnI.csv", BASE, "0" * 64, (13000, 13490)) is None
