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


def test_the_grid_file_named_in_the_registry_is_read():
    """RYA-730: the registry entry is a dict; read as a path it found nothing for any element."""
    nd = lc._not_derivable("Mn", "I")
    assert len(nd) > 258 and any("too weak" in v for v in nd.values())
    assert "Mn III" in lc._ion_not_in_grid("Mn", "III") and not lc._ion_not_in_grid("Mn", "II")


def _set_cell(tmp_path, monkeypatch, sel, fits, lines, in_set):
    """One cell of the named set MY_SET, with its selection and per-treatment line files."""
    arts = [_csv(tmp_path / "KI_x_SYNTH_SET-MY_SET_selection.csv",
                 [{"species": "K I", "wavelength_air_A": w, "log_gf": -1, "gf_tier": "K",
                   "gf_graded": False, "fate": f, "detail": d} for w, f, d in sel])]
    for t, rows in fits.items():
        arts.append(_csv(tmp_path / f"KI_x_SYNTH_SET-MY_SET_{t}_lines.csv",
                         [{"wavelength_air_A": w, "abundance": 5.1, "in_aggregate": "True",
                           "excluded_reason": "", "nlte_delta_dex": ""} for w in rows]))
    _setup(tmp_path, monkeypatch, lines, arts)
    rep = lc.rm.REPORT_DIR / "inputs_hashes.json"
    d = json.loads(rep.read_text())
    rep.write_text(json.dumps({k.replace("|GRADED", "|SET-MY_SET"): v for k, v in d.items()}))
    monkeypatch.setattr(lc, "_SETS", {"MY_SET": {("K I", w) for w in in_set}})
    monkeypatch.setattr(lc.merged_lines, "components", lambda *a: [])


def test_a_blend_is_checked_only_in_the_treatments_that_fitted_it(tmp_path, monkeypatch):
    """RYA-730: 8000.30 was fitted inside the feature at 8000.00 in LTE. It is checked there, and
    owed in the treatment that has no row for that feature (it used to be checked everywhere)."""
    lines = [_line(8000.0, "red-optical"), _line(8000.3, "red-optical")]
    _set_cell(tmp_path, monkeypatch,
              [(8000.0, "fitted", ""), (8000.3, "component", "component of the feature fitted at 8000.000")],
              {"1D-LTE": [8000.0], "ENGINE-B-NLTE": [8100.0]}, lines, [8000.0, 8000.3])
    cov = lc.line_coverage("solar", "K", coverage_rows=_rows("1D-LTE", "ENGINE-B-NLTE"))
    st = {(r["wavelength_air_A"], r["treatment"]): r for r in cov["rows"]}
    assert st[8000.3, "1D-LTE"]["status"] == lc.CHECKED
    assert "feature fitted at 8000.000" in st[8000.3, "1D-LTE"]["evidence"]
    assert st[8000.3, "ENGINE-B-NLTE"]["status"] == lc.OWED


def test_a_pool_with_no_nlte_level_pair_holds_its_own_lines_only(tmp_path, monkeypatch):
    lines = [_line(8000.0, "red-optical"), _line(8010.0, "red-optical")]
    _set_cell(tmp_path, monkeypatch, [(8000.0, "fitted", ""), (8010.0, "fitted", "")],
              {"1D-LTE": [8000.0, 8010.0], "ENGINE-B-NLTE": [8100.0]}, lines, [8000.0])
    (lc.rm.REPORT_DIR / "empty_pools.json").write_text(json.dumps({
        "solar|K|I|red-optical|kpno|solar_kpno|gerber-nlte|SYNTH|SET-MY_SET": {
            "why": "NLTE was requested for K I but NOT ONE of the 1 pooled lines carries an "
                   "NLTE label, so ..."}}))
    cov = lc.line_coverage("solar", "K", coverage_rows=_rows("ENGINE-B-NLTE"))
    st = {r["wavelength_air_A"]: r["status"] for r in cov["rows"]}
    assert st == {8000.0: lc.HELD, 8010.0: lc.OWED}


def test_a_line_grouped_by_its_strongest_component_belongs_to_that_feature(tmp_path, monkeypatch):
    """8000.00's strongest component is 8000.10, grouped with 8000.50; the record says "not in this
    pool" of its centroid. 8005.00 has no fitted neighbour and stays owed."""
    lines = [_line(w, "red-optical") for w in (8000.0, 8000.5, 8005.0)]
    _set_cell(tmp_path, monkeypatch, [(8000.0, "not in this pool", ""), (8000.5, "fitted", ""),
                                      (8005.0, "not in this pool", "")],
              {"1D-LTE": [8000.5]}, lines, [8000.0, 8000.5, 8005.0])
    monkeypatch.setattr(lc.merged_lines, "components", lambda s, w, ep: [w + .1, w - .1])
    st = {r["wavelength_air_A"]: r["status"]
          for r in lc.line_coverage("solar", "K", coverage_rows=_rows("1D-LTE"))["rows"]}
    assert st == {8000.0: lc.CHECKED, 8000.5: lc.CHECKED, 8005.0: lc.OWED}


def test_a_correction_needs_an_accepted_lte_abundance(tmp_path, monkeypatch):
    lines = [_line(8000.0, "red-optical"), _line(8010.0, "red-optical")]
    arts = [_sel(tmp_path, [(8000.0, "fitted", ""), (8010.0, "fitted", "")]),
            _fit(tmp_path, "1D-LTE", [(8000.0, "False", "SYNTHESIS: edge_pinned", ""),
                                      (8010.0, "True", "", "")])]
    _setup(tmp_path, monkeypatch, lines, arts)
    cov = lc.line_coverage("solar", "K", coverage_rows=_rows("ENGINE-A"))
    st = {r["wavelength_air_A"]: r["status"] for r in cov["rows"]}
    assert st == {8000.0: lc.CHECKED, 8010.0: lc.OWED}


def test_a_close_neighbour_is_credited_only_if_it_was_in_the_pool(tmp_path, monkeypatch):
    lines = [_line(8000.0, "red-optical"), _line(8000.03, "red-optical")]
    for n, (in_set, want) in enumerate((([8000.0, 8000.03], lc.CHECKED), ([8000.0], lc.OWED))):
        d = tmp_path / str(n)
        d.mkdir()
        with monkeypatch.context() as mp:
            _set_cell(d, mp, [(8000.0, "fitted", ""), (8000.03, "fitted", "")],
                      {"1D-LTE": [8000.0]}, lines, in_set)
            cov = lc.line_coverage("solar", "K", coverage_rows=_rows("1D-LTE"))
        st = {r["wavelength_air_A"]: r["status"] for r in cov["rows"]}
        assert st == {8000.0: lc.CHECKED, 8000.03: want}


def test_a_merged_line_is_found_at_its_own_component_and_no_other(tmp_path, monkeypatch):
    """The J-band lab line 13281.490 is fitted at its strongest component, 13281.621."""
    lst = ROOT / "data/linelists/gap_bands/j_13000_13490/atomic_lines.tsv"
    if not lst.exists():
        import pytest
        pytest.skip("J list not on this host")
    comps = lc.merged_lines.components("Mn I", 13281.48998275273, 2.9197)
    assert any(abs(x - 13281.621) < 2e-3 for x in comps)
    assert lc.merged_lines.components("Mn I", 13281.48998275273, 3.5) == []      # another lower level


def test_the_indexed_nearest_row_equals_a_full_scan():
    import random
    rnd = random.Random(1)
    rows = [{"wavelength_air_A": str(round(5000 + rnd.random() * 3, 2))} for _ in range(400)]
    rows += [{"wavelength_air_A": ""}, {}]

    def scan(w, tol):
        best, hit = tol, None
        for r in rows:
            try:
                d = abs(float(r["wavelength_air_A"]) - w)
            except (KeyError, TypeError, ValueError):
                continue
            if d <= best:
                best, hit = d, r
        return hit
    for _ in range(3000):
        w, tol = 5000 + rnd.random() * 3, rnd.choice((0.0011, 0.005, 0.05))
        assert lc._nearest(rows, w, tol) is scan(w, tol)
    assert lc._nearest(rows, float(rows[7]["wavelength_air_A"]), 0.01) is scan(
        float(rows[7]["wavelength_air_A"]), 0.01)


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



def test_k_and_li_are_synthesised_in_the_violet_gap_band_and_finished_elements_are_not():
    # Ryan 2026-12-22: 3780-4200 had no synthesis list (GES starts at 4200), so K I 4044/4047
    # and Li I 3795-4133 could never be fitted. RYA-730's element-scoped violet gap band takes
    # the strip; K and Li are named in it, finished elements are not (their re-audit is owed).
    from config.synth_bands import GAP_BANDS, bands_for_element, gap_band_for
    v = GAP_BANDS["violet"]
    for el, w in (("K", 4044.142), ("K", 4047.213), ("Li", 3795.057), ("Li", 4132.594)):
        assert "violet" in bands_for_element(el)
        assert gap_band_for(el, w - v.half_width_A, w + v.half_width_A) == "violet"
    for el in ("Fe", "Mg", "Ca"):         # Na and Zn joined it for their own campaign (RYA-1251/1268)
        assert "violet" not in bands_for_element(el)
        assert gap_band_for(el, 4044.0, 4045.0) is None


def test_a_tier_pool_finds_a_canonical_centroid_line_through_its_components():
    # Li I 3795.057 (canonical) = 3795.025 + 3795.074 x2 in the violet overlay: no row within
    # 0.005 A, so the graded/deep/reference selectors would drop it; RYA-730's physical-line
    # match (the gf step's clustering) finds both Li lines through their components.
    import sys
    import numpy as np
    from pipeline import nearuv_linelist as nl
    from pipeline.element_overlay import OVERLAY_ROOT, read
    sys.path.insert(0, str(ROOT / "scripts"))
    import derive_band_products as dbp
    nl._ensure_ispec_on_path()
    import ispec
    base = ispec.read_atomic_linelist(str(ROOT / "data/linelists/ispec_nearuv_3000_3780/atomic_lines.tsv"))
    ll = read(OVERLAY_ROOT / "violet_3780_4200" / "atomic_lines.tsv", base.dtype)
    ll = ll[np.asarray([str(e).strip() for e in ll["element"]]) == "Li 1"]
    w = np.asarray(ll["wave_A"], dtype=float)
    want = [3795.057, 4132.594]
    assert all(np.min(np.abs(w - x)) > 0.005 for x in want)
    found, still = dbp._match_physical_lines([(x, None) for x in want],
                                             {x: 1.848 for x in want}, [], ll, "Li 1")
    assert len(found) == 2 and not still
