"""RYA-734: a section is DONE only when every line was checked (pipeline/line_coverage).

Ryan 2026-12-22: "The ORCH should only say a section is done ... only if everything has been
checked for that band and engine, that means every line." K reached `coverage DONE` with 14
graded lines and every theoretical-gf line never fitted; these tests pin the per-line gate.
"""
import csv
import json
import sys
from pathlib import Path
from types import SimpleNamespace

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))

from pipeline import line_coverage as lc  # noqa: E402


def _line(w, band, grade="graded", sp="K I"):
    return {"species": sp, "ion": sp.split()[1], "wavelength_air_A": w, "log_gf": -1.0,
            "gf_tier": "NIST", "grade_class": grade, "band": band}


def _csv(path, rows):
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    return str(path)


def _setup(tmp_path, monkeypatch, lines, artifacts):
    """A ledger with one red-optical cell writing the given artifacts."""
    rep = tmp_path / "orch"
    rep.mkdir()
    (rep / "inputs_hashes.json").write_text(json.dumps({
        "solar|K|I|red-optical|kpno|solar_kpno|ts-lte|SYNTH|GRADED":
            {"inputs_hash": "x", "artifacts": [{"path": p, "sha256": "0"} for p in artifacts]}}))
    monkeypatch.setattr(lc.rm, "REPORT_DIR", rep)
    monkeypatch.setattr(lc, "expected_lines", lambda symbol: lines)
    monkeypatch.setattr(lc, "_not_derivable", lambda symbol, ion: {})
    monkeypatch.setattr(lc, "_cited_3d_waves", lambda *a: [])


def _rows(*treatments, held=""):
    return [{"ion": "I", "band": "red-optical", "treatment": t,
             "outcome": "HELD" if held else "PUBLISHED", "reason": held} for t in treatments]


def _sel(tmp_path, rows):
    return _csv(tmp_path / "KI_x_SYNTH_GRADED_selection.csv",
                [{"species": "K I", "wavelength_air_A": w, "log_gf": -1, "gf_tier": "NIST",
                  "gf_graded": True, "fate": f, "detail": d} for w, f, d in rows])


def _fit(tmp_path, treatment, rows):
    return _csv(tmp_path / f"KI_x_SYNTH_GRADED_{treatment}_lines.csv",
                [{"wavelength_air_A": w, "abundance": 5.1, "in_aggregate": agg,
                  "excluded_reason": why, "nlte_delta_dex": dv, "nlte_source": "grid"}
                 for w, agg, why, dv in rows])


def test_a_line_no_cell_selected_is_owed_and_the_section_is_not_done(tmp_path, monkeypatch):
    lines = [_line(6938.763, "red-optical"), _line(8763.940, "red-optical")]
    arts = [_sel(tmp_path, [(6938.763, "fitted", ""), (8763.940, "not in this pool", "")]),
            _fit(tmp_path, "1D-LTE", [(6938.763, "True", "", "")])]
    _setup(tmp_path, monkeypatch, lines, arts)
    cov = lc.line_coverage("solar", "K", coverage_rows=_rows("1D-LTE"))
    by = {r["wavelength_air_A"]: r for r in cov["rows"]}
    assert by[6938.763]["status"] == lc.CHECKED
    assert by[8763.940]["status"] == lc.OWED
    assert not cov["done"]
    assert cov["sections"][0]["status"] == "OWED"


def test_every_line_checked_makes_the_section_done(tmp_path, monkeypatch):
    lines = [_line(6938.763, "red-optical"), _line(7664.899, "red-optical"),
             _line(8505.0, "red-optical")]
    arts = [_sel(tmp_path, [(6938.763, "fitted", ""),
                            (7664.899, "dropped", "telluric quarantine: O2 A band"),
                            (8505.0, "fitted", "")]),
            _fit(tmp_path, "1D-LTE", [(6938.763, "True", "", ""),
                                      (8505.0, "False", "NOT-DETECTED: z = 0.4 < 3", "")])]
    _setup(tmp_path, monkeypatch, lines, arts)
    cov = lc.line_coverage("solar", "K", coverage_rows=_rows("1D-LTE"))
    assert cov["done"], [r for r in cov["rows"] if r["status"] != lc.CHECKED]
    assert cov["sections"][0]["status"] == "DONE"


def test_not_in_the_synthesis_list_is_owed_not_checked(tmp_path, monkeypatch):
    lines = [_line(6938.763, "red-optical")]
    arts = [_sel(tmp_path, [(6938.763, "dropped", "not in the synthesis list")]),
            _fit(tmp_path, "1D-LTE", [(7000.0, "True", "", "")])]
    _setup(tmp_path, monkeypatch, lines, arts)
    cov = lc.line_coverage("solar", "K", coverage_rows=_rows("1D-LTE"))
    assert cov["rows"][0]["status"] == lc.OWED
    assert "synthesis list" in cov["rows"][0]["evidence"]


def test_engine_with_no_deck_is_held_but_a_missing_engine_a_value_is_owed(tmp_path, monkeypatch):
    lines = [_line(6938.763, "red-optical")]
    arts = [_sel(tmp_path, [(6938.763, "fitted", "")]),
            _fit(tmp_path, "1D-LTE", [(6938.763, "True", "", "")])]
    _setup(tmp_path, monkeypatch, lines, arts)
    rows = _rows("1D-LTE", "ENGINE-A") + _rows("ENGINE-B-NLTE", held="ENGINE: no Gerber deck for K")
    cov = lc.line_coverage("solar", "K", coverage_rows=rows)
    st = {r["treatment"]: r["status"] for r in cov["rows"]}
    assert st["ENGINE-B-NLTE"] == lc.HELD
    assert st["ENGINE-A"] == lc.OWED            # grid lacks the line and says nothing why


def test_engine_a_line_the_grid_records_as_not_derivable_is_held(tmp_path, monkeypatch):
    lines = [_line(15982.222, "red-optical")]
    arts = [_sel(tmp_path, [(15982.222, "fitted", "")]),
            _fit(tmp_path, "1D-LTE", [(15982.222, "True", "", "")])]
    _setup(tmp_path, monkeypatch, lines, arts)
    monkeypatch.setattr(lc, "_not_derivable", lambda s, i: {15982.222: "upper level outside the atom"})
    cov = lc.line_coverage("solar", "K", coverage_rows=_rows("1D-LTE", "ENGINE-A"))
    st = {r["treatment"]: r for r in cov["rows"]}
    assert st["ENGINE-A"]["status"] == lc.HELD
    assert "not derivable" in st["ENGINE-A"]["evidence"]


def test_a_line_in_a_band_gap_is_owed(tmp_path, monkeypatch):
    _setup(tmp_path, monkeypatch, [_line(14190.105, None)], [])
    monkeypatch.setattr(lc, "_no_spectrum", lambda star, w: "")   # a holding reaches it
    cov = lc.line_coverage("solar", "K", coverage_rows=[])
    assert cov["rows"][0]["status"] == lc.OWED and "band gap" in cov["rows"][0]["evidence"]
    assert not cov["done"]


def test_band_of_follows_the_synthesis_bands():
    assert lc.band_of(6938.763) == "red-optical"
    assert lc.band_of(14190.0) is None              # J-H gap
    assert lc.band_of(18624.787) is None            # H-K gap


def test_selection_file_records_every_canonical_line_with_its_fate(tmp_path):
    import derive_band_products as dbp
    dbp._SEL_NOTES.clear()
    dbp._note_dropped([8419.157], "telluric quarantine: test")
    a = SimpleNamespace(element="K", ion="I", lo=8410.0, hi=8430.0)
    out = tmp_path / "sel.csv"
    dbp.write_selection(out, a, [8417.52])
    rows = {round(float(r["wavelength_air_A"]), 3): r for r in csv.DictReader(out.open())}
    assert rows[8417.521]["fate"] == "fitted"
    assert rows[8419.157]["fate"] == "dropped"
    assert rows[8419.157]["detail"].startswith("telluric")
    dbp._SEL_NOTES.clear()


def test_the_ungraded_template_expands_to_a_theoretical_codex_set_per_element():
    from pipeline import line_sets as ls
    names = {s["name"] for s in ls.load_sources()}
    assert {"K_THEORETICAL", "LI_THEORETICAL"} <= names
    assert ls.theoretical_codex("K_THEORETICAL") is not None
