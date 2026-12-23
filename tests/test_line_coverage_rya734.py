"""RYA-734: a section is DONE only when every line was checked (pipeline/line_coverage).

Ryan 2026-12-22: "The ORCH should only say a section is done ... only if everything has been
checked for that band and engine, that means every line." K reached `coverage DONE` with 14
graded lines and every theoretical-gf line never fitted; these tests pin the per-line gate.
"""
import csv
import numpy as np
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


def test_engine_a_inherits_the_1d_exclusion_but_an_aggregated_line_still_owes(tmp_path, monkeypatch):
    """ENGINE-A is emitted only for aggregated 1D lines (RYA-871): a 1D-excluded line was
    checked and can never carry a delta; an aggregated one without a delta is still owed."""
    lines = [_line(4744.34, "red-optical"), _line(5801.749, "red-optical")]
    arts = [_sel(tmp_path, [(4744.34, "fitted", ""), (5801.749, "fitted", "")]),
            _fit(tmp_path, "1D-LTE", [(4744.34, "False", "FIT-NOT-PHYSICAL: 3.1 dex", ""),
                                      (5801.749, "True", "", "")])]
    _setup(tmp_path, monkeypatch, lines, arts)
    cov = lc.line_coverage("solar", "K", coverage_rows=_rows("1D-LTE", "ENGINE-A"))
    a = {r["wavelength_air_A"]: r for r in cov["rows"] if r["treatment"] == "ENGINE-A"}
    assert a[4744.34]["status"] == lc.CHECKED
    assert "FIT-NOT-PHYSICAL" in a[4744.34]["evidence"]
    assert a[5801.749]["status"] == lc.OWED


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
    _setup(tmp_path, monkeypatch, [_line(13397.06, None)], [])   # on CRIRES+ J pixels
    cov = lc.line_coverage("solar", "K", coverage_rows=[])
    assert cov["rows"][0]["status"] == lc.OWED and "band gap" in cov["rows"][0]["evidence"]
    assert not cov["done"]


def test_band_of_follows_the_synthesis_bands():
    assert lc.band_of(6938.763) == "red-optical"
    assert lc.band_of(13381.93) == "J-edge"         # CRIRES+ J pixels past NIR (RYA-734)
    assert lc.band_of(12999.0) == "NIR"             # NIR itself is unchanged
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


# ── element overlays (pipeline/element_overlay.py) ────────────────────────────────────────

def _ispec():
    import os
    p = os.environ.get("ISPEC_DIR")
    if p and p not in sys.path:
        sys.path.insert(0, p)
    import pytest
    return pytest.importorskip("ispec")


def test_overlay_merges_only_for_its_own_element(tmp_path, monkeypatch):
    ispec = _ispec()
    from pipeline import element_overlay as eo
    base = ROOT / "data/linelists/ispec_ir_9200_13000/atomic_lines.tsv"
    ll = ispec.read_atomic_linelist(str(base))
    monkeypatch.setattr(eo, "OVERLAY_ROOT", tmp_path)
    one = ll[[str(e).strip() == "K 1" for e in ll["element"]]][:1].copy()
    one["wave_A"] = 11019.847
    eo.write(one, eo.overlay_for(base))                      # a ONE-line overlay round-trips
    same, n = eo.merge(ll, base, "Fe")
    assert n == 0 and same is ll                             # another element: untouched
    merged, n = eo.merge(ll, base, "K")
    assert n == 1 and len(merged) == len(ll) + 1
    assert np.all(np.diff(merged["wave_A"]) >= 0)
    assert eo.fingerprints("Fe", 9200, 13000) == []          # no row -> no identity row
    assert len(eo.fingerprints("K", 9200, 13000)) == 1


def test_another_elements_overlay_rows_leave_canonical_identity_alone(tmp_path):
    from pipeline import run_matrix as rm
    from pipeline.element_overlay import OVERLAY_STATUS
    f = tmp_path / "canon.csv"
    hdr = "line_id,species,wavelength_air_A,adjudication_status\n"
    f.write_text(hdr + "gf_1,Fe I,11000.0,lab\n")
    fe_before = rm._rows_fingerprint(f, "wavelength_air_A", 10000, 12000, overlay_element="Fe")
    k_before = rm._rows_fingerprint(f, "wavelength_air_A", 10000, 12000, overlay_element="K")
    f.write_text(hdr + "gf_1,Fe I,11000.0,lab\n" + f"gf_2,K I,11019.847,{OVERLAY_STATUS}_nist_rya734\n")
    assert rm._rows_fingerprint(f, "wavelength_air_A", 10000, 12000, overlay_element="Fe") == fe_before
    assert rm._rows_fingerprint(f, "wavelength_air_A", 10000, 12000, overlay_element="K") != k_before


def test_nist_set_routes_every_new_line_to_an_overlay_and_skips_band_gaps():
    from pipeline import nist_line_set as nls
    rep = nls.build("K", "I", write=False, echo=False)
    # Either still to add or already added: K I 11019.85 (NIST AA, never in canonical_gf
    # before RYA-734) must be reachable through the set.
    reach = [p["wavelength_A"] for p in rep["plans"]] + [r["cen"] for r in rep["in_canonical"]]
    assert any(abs(w - 11019.85) < 0.05 for w in reach)
    assert all("element_overlays" in p["synthesis_list"] for p in rep["plans"])
    assert all(not (13000 <= r["cen"] < 15007 or 17494 <= r["cen"] < 19452) for r in
               rep["plans"] for r in [{"cen": r["wavelength_A"]}])
    assert all(13000 <= r["cen"] < 15007 or 17494 <= r["cen"] < 19452
               for r in rep["not_synthesisable"])
    owned = {round(w) for w in nls.agss21_waves("K")}
    assert not owned & {round(p["wavelength_A"]) for p in rep["plans"]}


def test_a_gap_no_holding_observes_is_held_but_an_observed_gap_is_owed(tmp_path, monkeypatch):
    # 14152 A: between the J arm (ends 13494.8) and H (starts 15007.11) -> HELD, cited.
    # 13377.79: outside every synthesis band, but on CRIRES+ J1226/J1228 pixels -> OWED.
    _setup(tmp_path, monkeypatch, [_line(14152.4, None), _line(13377.79, None)], [])
    cov = lc.line_coverage("solar", "K", coverage_rows=[])
    st = {r["wavelength_air_A"]: r for r in cov["rows"]}
    assert st[14152.4]["status"] == lc.HELD and "J arm ends" in st[14152.4]["evidence"]
    assert st[13377.79]["status"] == lc.OWED


def test_the_j_edge_list_stays_out_of_every_nir_cells_identity():
    """RYA-734 (Ryan: "don't touch finished elements"): NIR cells fingerprint every list whose
    name range overlaps their +GF_SCOPE_PAD_A scope; the J-edge list must not be one of them."""
    from pipeline import run_matrix as rm
    from config.synth_bands import SYNTH_BANDS
    nir = SYNTH_BANDS["NIR"]
    lists = rm.synthesis_lists_for(nir.lo_A - rm.GF_SCOPE_PAD_A, nir.hi_A + rm.GF_SCOPE_PAD_A)
    assert all("ispec_j_" not in str(p) for p in lists)
    assert SYNTH_BANDS["J-edge"].lo_A - SYNTH_BANDS["J-edge"].half_width_A >= 13011.0


def test_a_fine_structure_pair_matches_as_the_canonical_physical_line():
    """K I 7541.397 is canonical's centroid of GES 7541.336 + 7541.411 (different upper
    levels); the selection must match it the way cluster_physical_lines built it."""
    from derive_band_products import _match_hfs_centroids
    dt = [("element", "U8"), ("wave_A", "f8"), ("loggf", "f8"), ("lower_state_eV", "f8"),
          ("lower_state_cm1", "f8"), ("upper_state_cm1", "f8")]
    ll = np.array([("K 1", 7541.336, -3.780, 2.607, 21026.6, 34282.0),
                   ("K 1", 7541.411, -3.153, 2.607, 21026.6, 34281.0),
                   ("K 1", 7541.552, -4.080, 2.607, 21534.7, 34790.0)], dtype=dt)
    keep, missing = _match_hfs_centroids([7541.3967], [2.607], ll, "K 1", 0.01)
    assert keep == [1] and missing == []
    # a neighbouring transition at another EP never joins
    keep, missing = _match_hfs_centroids([7541.3967], [3.5], ll, "K 1", 0.01)
    assert keep == [] and missing == [7541.3967]


def test_violet_takes_the_strip_vis_never_reached_without_moving_vis_or_near_uv():
    # Ryan 2026-12-22: the 3780-4200 strip had no synthesis list (GES starts at 4200), so
    # K I 4044/4047 could never be fitted. violet is nested in VIS: its lines resolve there,
    # and neither VIS nor near-UV cells (padded identity windows) take its list as an input.
    from config.synth_bands import SYNTH_BANDS
    from pipeline import band_policy
    from pipeline.line_coverage import band_of
    from pipeline.run_matrix import GF_SCOPE_PAD_A as P, synthesis_lists_for
    v = SYNTH_BANDS["violet"]
    assert v.nested_in == "VIS" and SYNTH_BANDS["VIS"].lo_A < v.lo_A < v.hi_A <= 4200.0
    for w in (4044.14, 4047.21, 3795.06):
        assert band_of(w) == "violet" and band_policy.resolve(w).name == "violet"
    assert band_policy.resolve(4200.0).name == "VIS" and band_of(4300.0) == "VIS"
    vio = v.linelist.resolve()
    for name in ("near-UV", "VIS"):
        b = SYNTH_BANDS[name]
        assert vio not in [p.resolve() for p in synthesis_lists_for(b.lo_A - P, b.hi_A + P)]
    assert vio in [p.resolve() for p in synthesis_lists_for(3782.6 - P, v.hi_A + P)]


def test_a_violet_window_is_declared_violet_not_vis():
    # the band-edge check picks the NARROWEST containing band, so a nested window agrees
    # with band_policy instead of tripping BAND-EDGE DISAGREEMENT
    from types import SimpleNamespace
    from pipeline.run_matrix import _band_of
    d = SimpleNamespace(lo_A=3782.6, hi_A=4200.0)
    b = _band_of(d, "solar"); assert b.name_declared == "violet" and not b.disagreement
    assert _band_of(SimpleNamespace(lo_A=3782.6, hi_A=6910.0), "solar").name_declared == "VIS"


def test_a_tier_pool_finds_a_canonical_centroid_line_through_its_components():
    # Li I 3795.057 (canonical) = 3795.025 + 3795.074 x2 in the violet overlay: no row within
    # 0.005 A, so the graded/deep/reference selectors dropped it; the RYA-1251 centroid rule
    # (already on the set route) now runs there too
    import sys
    import numpy as np
    import pandas as pd
    from pipeline import nearuv_linelist as nl
    from pipeline.element_overlay import OVERLAY_ROOT, read
    sys.path.insert(0, str(ROOT / "scripts"))
    import derive_band_products as dbp
    nl._ensure_ispec_on_path()
    import ispec
    base = ispec.read_atomic_linelist(str(ROOT / "data/linelists/ispec_nearuv_3000_3780/atomic_lines.tsv"))
    ll = read(OVERLAY_ROOT / "ispec_violet_3781_4201" / "atomic_lines.tsv", base.dtype)
    df = pd.DataFrame({"wavelength_air_A": [3795.057, 4132.594], "excitation_potential_eV": [1.848, 1.848]})
    w = np.asarray(ll["wave_A"], dtype=float)
    idx = np.argsort(w)
    keep, missing = dbp._match_into_list(df.wavelength_air_A.values, w[idx], idx,
                                         want_ep=df.excitation_potential_eV.values,
                                         ep_all=np.asarray(ll["lower_state_eV"], dtype=float))
    assert len(missing) == 2 and not keep
    keep, missing = dbp._centroid_fallback(df, keep, missing, ll, "Li 1", "graded")
    assert len(keep) == 2 and not missing
