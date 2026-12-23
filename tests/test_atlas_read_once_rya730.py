"""RYA-730: an atlas file is parsed once per process, and re-read when it changes."""
import os

import numpy as np

from pipeline import kp_atlas_integrity as k


def test_kurucz2005_table_is_parsed_once_and_follows_the_file(tmp_path, monkeypatch):
    monkeypatch.setattr(k, "_KURUCZ2005", {})
    p = tmp_path / "irradrelwl.dat"
    p.write_text("a header line\n" + "".join(f"{300 + i * 0.01:.4f} 0.{i % 9 + 1}\n" for i in range(500)))
    w, f = k.read_kurucz2005_residual(p, 3010.0, 3012.0)
    assert w.size == f.size > 50 and 3004 < w.min() and w.max() < 3018
    f[:] = 9.0                                   # a caller's edit never reaches the next one
    table = next(iter(k._KURUCZ2005.values()))
    again = k.read_kurucz2005_residual(p, 3010.0, 3012.0)[1]
    assert again.max() < 1 and next(iter(k._KURUCZ2005.values())) is table
    p.write_text("301.0 0.5\n")
    os.utime(p, ns=(1, 1))
    assert np.array_equal(k.read_kurucz2005_residual(p, 3010.0, 3012.0)[1], [0.5])


def test_segment_report_follows_the_file(tmp_path, monkeypatch):
    monkeypatch.setattr(k, "_SEGMENTS", {})
    p = tmp_path / "lm0300"
    p.write_text("300.0 0.9 1.0\n300.1 0.8 1.0\n")
    assert k.inspect_segment(p).ok and k.inspect_segment(p) is k.inspect_segment(p)
    p.write_text("<html>error 500</html>")
    assert not k.inspect_segment(p).ok
    assert not k.inspect_segment(tmp_path / "lm0999").ok


def test_a_failed_list_build_leaves_nothing_behind(tmp_path, monkeypatch):
    """A build that dies after writing its list must not be found "present" by the next run."""
    from pipeline import run_matrix as rm
    monkeypatch.setattr(rm, "__file__", str(tmp_path / "pipeline" / "run_matrix.py"))
    monkeypatch.delenv("CODEX_SYNTH_PYTHON", raising=False)
    lst = tmp_path / "data" / "linelists" / "ispec_x" / "atomic_lines.tsv"
    lst.parent.mkdir(parents=True)
    code = f"open({str(lst)!r}, 'w').write('half'); raise SystemExit(3)"
    monkeypatch.setattr(rm, "GENERATED_LINELISTS", {"ispec_x": ["-c", code]})
    for _ in range(2):
        assert rm.ensure_generated_linelists(dry_run=False, echo=False)["ispec_x"].startswith("BUILD FAILED rc=3")
        assert not lst.exists()
