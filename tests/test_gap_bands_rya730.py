"""RYA-730: gap bands (config/synth_bands.yaml) and chunk-mode synthesis sharing."""
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from config import synth_bands as sb  # noqa: E402
from pipeline import band_policy, line_coverage as lc, run_matrix as rm, synth_cache as sc  # noqa: E402


def test_an_element_not_named_sees_exactly_the_global_bands():
    assert sb.bands_for_element("Ni") == sb.SYNTH_BANDS
    # Mn's own J band covers the pixels of the global J-edge band: one line, one band
    assert "J-edge" in sb.bands_for_element("Ni") and "J-edge" not in sb.bands_for_element("Mn")
    assert not any(d.band in sb.GAP_BANDS for d in rm.expand("solar", "Ni"))
    assert band_policy.resolve_window("Ni", 3780.0, 4200.0).name == "VIS"


def test_gap_bands_do_not_overlap_the_wavelengths_another_list_serves():
    # violet sits inside the VIS EDGES, below the start of the VIS list (GES, 4200 A).
    for n, g in sb.GAP_BANDS.items():
        for m, b in sb.SYNTH_BANDS.items():
            if m == sb.GAP_SPECS[n].get("replaces"):    # not a band of this element
                continue
            lo = 4200.0 if m == "VIS" else b.lo_A
            assert g.hi_A <= lo + 1e-6 or g.lo_A >= b.hi_A - 1e-6, (n, m)


def test_half_widths_follow_the_invariant():
    for n, g in sb.GAP_BANDS.items():
        assert abs(g.half_width_A - sb.derive_half_width_A(g.anchor_A)) < 0.01, n


def test_a_gap_cell_is_synthesis_only_and_named_by_its_band():
    cells = [d for d in rm.expand("solar", "Mn") if d.band in sb.GAP_BANDS]
    assert {d.band for d in cells} == set(sb.GAP_BANDS)
    assert not any(d.band == "J-edge" for d in rm.expand("solar", "Mn"))
    assert {d.method for d in cells} == {"synthesis"}
    vis = [d for d in rm.expand("solar", "Mn") if d.band == "VIS"]
    assert vis and all(rm._band_of(d, "solar") == "VIS" or d.band == "VIS" for d in vis)


def test_finished_elements_never_fingerprint_a_gap_list():
    assert not any("gap_bands" in str(p) for p in rm.synthesis_lists_for(3780, 6910, "Fe"))
    assert not any("gap_bands" in str(p) for p in rm.synthesis_lists_for(4200, 6910, "Mn"))
    assert [p.parent.name for p in rm.synthesis_lists_for(3782.6, 4200, "Mn")] == ["violet_3780_4200"]


def test_every_mn_line_lies_in_a_band_or_where_we_hold_no_spectrum():
    assert lc.band_of(4082.945, "Mn") == "violet" and lc.band_of(4082.945, "Fe") == "VIS"  # K, Li joined violet (RYA-734)
    assert lc.band_of(13281.49, "Mn") == "J" and lc.band_of(13281.49) == "J-edge"


def test_chunk_nodes_bracket_the_trial_and_stay_on_a_deck_axis():
    n = sc.chunk_nodes(5.33)
    assert n == [5.0, 5.2, 5.4, 5.6]
    n = sc.chunk_nodes(4.31, 4.3, 6.1)
    assert n[0] == 4.3 and all(4.3 <= x <= 6.1 for x in n) and len(n) == 4
    assert sc.chunk_nodes(6.1, 4.3, 6.1)[-1] == 6.1


def test_chunk_interpolation_reproduces_a_curve_of_growth_to_a_milli_unit():
    # A line of centre opacity 10**(A - A0): flux = exp(-tau) at both weak and saturated A.
    f = lambda a: np.array([np.exp(-10 ** (a - a0)) for a0 in (4.0, 5.0, 6.0, 7.0)])  # noqa: E731
    for a in np.arange(4.03, 6.9, 0.07):
        nodes = sc.chunk_nodes(a)
        assert np.max(np.abs(sc._lagrange(a, nodes, [f(x) for x in nodes]) - f(a))) < 2e-3


def test_a_window_is_served_by_one_block_only_when_it_fits():
    lo, hi = sc.chunk_bounds(500.40, 500.55)
    assert lo < 500.38 and hi > 500.57
    assert sc.chunk_bounds(500.0, 510.0) is None


def test_a_line_is_never_credited_with_its_neighbours_result():
    lines = [{"species": "Mn I", "wavelength_air_A": w} for w in (5000.000, 5000.030, 5010.0)]
    tol = lc._match_tolerances(lines)
    assert tol[2] == lc.MATCH_A
    fitted = [{"wavelength_air_A": 5000.030}]          # only the second line was fitted
    assert lc._nearest(fitted, 5000.000, tol[0]) is None
    assert lc._nearest(fitted, 5000.030, tol[1]) is not None


def test_no_mn_line_is_absent_from_the_catalogue():
    assert [x for x in lc.expected_lines("Mn") if x["grade_class"] == "not-in-canonical"] == []


def test_overlay_labels_reach_only_their_own_element(tmp_path):
    import pandas as pd
    from pipeline import nlte_label_sidecar as nls
    d = tmp_path / "element_overlays" / "ispec_ir_9200_13000"
    d.mkdir(parents=True)
    pd.DataFrame([{**dict(zip(nls.KEY, ["Mn 1", 9243.214, 4.3318, 4.5, 3.5])), **{f: "1" for f in nls.FIELDS},
                   "route": "energy"}]).to_csv(d / "nlte_labels.tsv", sep="\t", index=False)
    ll = np.zeros(1, dtype=[("element", "U4"), ("wave_A", float)])
    ll["element"], ll["wave_A"] = "Fe 1", 9500.0
    # another element's list: the Mn row matches nothing there and must not raise
    assert nls.apply_sidecar(ll, d / "atomic_lines.tsv", element="Fe")[1] == 0


def test_a_wide_hyperfine_pattern_is_one_line():
    w = [x["wavelength_air_A"] for x in lc.expected_lines("Mn") if 17495 < x["wavelength_air_A"] < 17498]
    assert len(w) == 1                                   # 17496.09, eight catalogue rows


def test_every_dispatched_cell_gets_one_blas_thread(monkeypatch):
    """Set by the dispatcher, because a stage script imports numpy before `_runtime` can pin it."""
    import subprocess
    from pipeline import run_matrix as rm
    seen = {}

    def fake(cmd, **kw):
        seen.update(kw["env"])
        return subprocess.CompletedProcess(cmd, 0, "", "")
    monkeypatch.setenv("OMP_NUM_THREADS", "8")
    monkeypatch.setattr(rm.subprocess, "run", fake)
    rm._run_step({"name": "x", "script": "scripts/derive_band_products.py", "args": []}, "solar", timeout=5)
    assert seen["OMP_NUM_THREADS"] == seen["OPENBLAS_NUM_THREADS"] == "1"


def test_the_mn_sets_hold_every_expected_line():
    """Graded + theoretical sets = the coverage gate's inventory: no line is selected by nothing."""
    import pandas as pd
    from pipeline import line_sets as ls
    canon = pd.read_csv(ls.CANONICAL, low_memory=False)
    mn = canon.species.astype(str).str.match(r"^Mn [IVX]+$")
    g, u = (ls._auto_mask(canon, k) & mn for k in (ls.AUTO_GRADED, ls.AUTO_UNGRADED))
    assert not (g & u).any()
    live = mn & canon.wavelength_air_A.between(*ls.AUTO_WINDOW_A) & ~canon.adjudication_status.astype(
        str).str.contains("hfs_fragment_of_|duplicate_of_")
    assert ((g | u) == live).all()
    reg = pd.read_csv(ls.REGISTRY)
    n = reg[reg.set_name.isin(["MN_GRADED_ALL", "MN_THEORETICAL"])].n_lines.sum()
    assert n == live.sum()
    # only the named element gains the graded set
    assert {s["element"] for s in ls.load_sources() if s.get("_auto") == ls.AUTO_GRADED} == {"Mn"}


def test_line_gf_is_the_sum_of_the_whole_hyperfine_cluster():
    """Components beyond 0.02 A count, for an element in the hyperfine overlay only."""
    import numpy as np
    import pandas as pd
    from pipeline import gf_rung
    w = np.array([6013.45, 6013.48, 6013.51, 6013.53, 6014.30])
    ll = pd.DataFrame({"element": ["Mn 1"] * 5, "wave_A": w, "lower_state_eV": [3.072] * 5,
                       "loggf": np.log10([0.1, 0.1, 0.2, 0.04, 9.0])})
    got = gf_rung.resolve_lines("Mn", "I", [6013.51], ll, [3.072]).iloc[0]
    assert got.resolved and abs(10 ** got.log_gf - 0.44) < 1e-9
    ll["element"] = "V 1"
    assert abs(10 ** gf_rung.resolve_lines("V", "I", [6013.51], ll, [3.072]).iloc[0].log_gf - 0.24) < 1e-9


def test_a_call_without_departures_stays_lte_during_an_nlte_fit(monkeypatch, tmp_path):
    import numpy as np
    from pipeline import synth_cache as sc
    seen = []

    def orig(grid, trial_A, R, nlte_departures=None, **k):
        seen.append(nlte_departures)
        return np.ones(grid.size)
    monkeypatch.setattr(sc, "cache_dir", lambda: tmp_path)
    monkeypatch.setattr(sc, "_CHUNKS", {"a_floor": -2.0})
    monkeypatch.setattr(sc, "_MEM", {})
    monkeypatch.setattr(sc, "_DEPARTURES", {"Mn": ("deck", lambda a: ("dep", a), 4.3, 6.1)})
    w = np.linspace(475.0, 475.1, 20)
    sc._chunk_flux(orig, w, 5.4, {"element": "Mn", "nlte_departures": None}, {})
    assert seen and all(x is None for x in seen)
    seen.clear()
    sc._chunk_flux(orig, w, 5.4, {"element": "Mn", "nlte_departures": {"Mn": ("dep", 5.4)}}, {})
    assert seen and all(x is not None for x in seen)


def test_every_gap_cell_has_a_readiness_answer():
    """A gap band without a readiness row is NOT_READY for ever: never fitted, and never an error."""
    from pipeline import run_matrix as rm
    ix, why = rm._readiness_index("solar", "Mn", "I")
    assert ix is not None, why
    bands = {b for _, b in ix}
    assert {"violet", "J", "H-blue", "H-red"} <= bands
    assert ix[("solar_crires_plus_j_rya1219", "J")].reader_wired
    assert ix[("solar_crires_plus_h_rya1232", "H-red")].reader_wired
    assert not {"violet", "J", "H-blue", "H-red"} & {b for b, _, _ in rm.preflight().bands_for("crires_plus", "Ni")}


def test_no_new_deep_product_is_planned():
    """Mn has no live Deep product, so its Deep cells are held; Fe's are still corrected."""
    from types import SimpleNamespace as N
    from pipeline import coverage_report as cr, run_matrix as rm
    assert rm.deep_policy_hold(N(pool="deep", star="solar", element="Mn")) == cr.DEEP_POLICY
    assert rm.deep_policy_hold(N(pool="deep", star="solar", element="Fe")) == ""
    assert rm.deep_policy_hold(N(pool="codex", star="solar", element="Mn")) == ""


def test_openmulti3d_is_held_on_the_profile_route_not_failed():
    from pipeline import run_matrix as rm
    from pipeline.run_descriptor import RunDescriptor
    import types
    d = types.SimpleNamespace(element="Mn", ion="I", star="solar", engine_deck="openmulti3d-1d-lte",
                              method="profile-fit")
    rt = rm.route_of(d)
    assert rt == "PROFILEFIT"
    assert "synthesis route only" in rm._openmulti3d_hold(d)
    d.method = next(k for k, v in rm.ROUTE_TOKEN.items() if v == "SYNTH")
    assert rm._openmulti3d_hold(d) == ""
