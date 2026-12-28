"""RYA-730: 20 Mn I lines gained a laboratory gf with their log gf unchanged. The cells whose pool
they join are stale; every other band, ion and element is not."""
import hashlib
import subprocess

import pytest

from pipeline import coverage_report as cr
from pipeline import run_matrix as rm

BASE = "6456375e"          # the build the 20 lines are compared with
GF = "data/linelists/canonical_gf.csv"
SETS = "data/reference/line_sets/"
#: the digests the Mn ledger recorded for these files (CRLF on disk)
BUILT = {SETS + "mn_graded_all_MnI_graded.csv": "05df5259ad0f",
         SETS + "mn_theoretical_MnI.csv": "109faafbe62c"}


def _built_digest(set_file):
    blob = subprocess.run(["git", "show", f"{BASE}:{set_file}"], cwd=rm.ROOT, capture_output=True)
    got = hashlib.sha256(blob.stdout).hexdigest()
    assert got.startswith(BUILT[set_file])
    return got


@pytest.fixture
def table(tmp_path):
    text = cr._git_text(BASE, GF)
    if text is None:
        pytest.skip("build commit not in this clone")
    f = tmp_path / "canonical_gf.csv"
    f.write_text(text, encoding="utf-8")
    return f


def _state(table, symbol, ion, lo, hi, set_file=None, waves=()):
    win = (lo - 10.0, hi + 10.0)
    name = f"{GF}[{win[0]:.0f}-{win[1]:.0f}]"

    def rec(path, set_digest):
        rows = [{"kind": "ledger_scoped", "name": name, "digest": rm._rows_fingerprint(
            path, "wavelength_air_A", *win, overlay_element=symbol)}]
        return rows + ([{"kind": "line_set", "name": set_file, "digest": set_digest}]
                       if set_file else [])
    old = _built_digest(set_file) if set_file else None
    new = rm._file_fingerprint(rm.ROOT / set_file) if set_file else None
    return cr._staleness({"code_commit": BASE + "-dirty", "inputs": rec(table, old)},
                         rec(rm.ROOT / GF, new), symbol, win, list(waves), (), ion)[0]


def test_a_line_that_joins_the_graded_pool_restales_its_cell(table):
    assert _state(table, "Mn", "I", 3000, 3780) == "STALE"


def test_another_ion_is_not_restaled(table):
    # the pool's own lines, as the ORCH passes them: another element's gf edit elsewhere in the
    # near-UV (Zn I 3282-3346, RYA-1268) is not an input of these fits
    assert _state(table, "Mn", "II", 3000, 3780, waves=(3441.985, 3460.312, 3488.675)) == ""


def test_a_set_is_compared_inside_the_cells_band(table):
    graded = SETS + "mn_graded_all_MnI_graded.csv"
    theory = SETS + "mn_theoretical_MnI.csv"
    assert _state(table, "Mn", "I", 3000, 3780, graded) == "STALE"
    assert _state(table, "Mn", "I", 3000, 3780, theory) == "STALE"
    assert _state(table, "Mn", "I", 13000, 13490, graded) == ""
    digest = _built_digest(theory)
    assert cr._set_moved(theory, BASE, digest, (19442, 24856)) is False
    assert cr._set_moved(theory, BASE, digest, (2990, 3790)) is True


def test_an_unproven_set_file_stays_stale():
    assert cr._set_moved(SETS + "mn_theoretical_MnI.csv", BASE, "0" * 64, (13000, 13490)) is None


def test_a_graded_set_never_changes_its_fitting_mode_with_its_size():
    from pipeline.run_descriptor import _set_lines_in, line_set, synth_chunks
    graded, theory = (line_set(n, "Mn", "I") for n in ("MN_GRADED_ALL", "MN_THEORETICAL"))
    assert _set_lines_in(graded["graded_csv"], 3780, 6910) == 106
    assert not synth_chunks(graded, "solar", 3780, 6910)
    assert synth_chunks(theory, "solar", 3780, 6910)
    assert not synth_chunks(theory, "solar", 15007, 17494)


def test_a_line_in_another_elements_overlay_restales_nobody_else(table):
    """RYA-1251: Na II 3631-3711 (EP 33 eV, overlay-only) sit among the near-UV Mn II lines."""
    import pandas as pd
    d = pd.read_csv(rm.ROOT / GF, dtype=str, keep_default_na=False)
    w = d.wavelength_air_A.astype(float)
    na = w[(d.species == "Na II") & (w > 3010) & (w < 3770)
           & d.adjudication_status.str.startswith("element_overlay")]
    zn = w[(d.species == "Zn I") & (w > 3000) & (w < 3780)]
    far = [x for x in na if (abs(zn - x) > 60).all()]
    assert far
    assert _state(table, "Mn", "II", 3000, 3780, waves=far[-1:]) == ""
