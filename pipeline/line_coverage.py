"""Per-line coverage: a section (ion x band x treatment) is DONE only when EVERY line was checked.

🔴 RYA-734 (Ryan, 2026-12-22): "The ORCH should only say a section is done ... only if
everything has been checked for that band and engine, that means every line including our
reference grade and theoretical grade products. This cant keep happening."

`coverage_report` counted CELLS (band x holding x pool x treatment). A cell is "done" when it
ran, however many of its lines it fitted, so K reached `coverage DONE` with 14 NIST-graded
lines never fitted (the graded selector dropped every line with no catalogued depth, with a
print), ~60 theoretical-gf lines never tried, K II never dispatched, and two band gaps
nobody looked at. Li reached it first with only 6707 fitted. A cell count cannot see that.

This module answers the question per LINE. The expected population is every canonical_gf
line of the element (every ion, every gf tier) in SCIENCE_WINDOW_A. Each line is placed in its
ORCH band and, for every treatment the band's cells emit, given ONE outcome from the cells'
own artifacts:

  CHECKED   fitted (aggregated, not detected with a limit, or excluded with the fit's own
            reason), fitted as a component of a resolved feature, or dropped before fitting
            for a stated physical cause (telluric quarantine, curated blend)
  HELD      this treatment cannot exist for this line, with the source's stated reason:
            the engine has no deck/model atom for the element, the NLTE grid records the line
            as not derivable, or no cited 3D NLTE correction exists for it
  OWED      never looked at: no cell's pool selected it, it is not in the synthesis list, its
            ion is never dispatched, its wavelength lies in no ORCH band, or the cell's
            artifacts are not on this host (cannot be verified here)

A section is DONE when it has no OWED line; HELD when every line is HELD (the treatment cannot
run); otherwise OWED. The element is DONE only when no section is OWED and no line lies outside
a section (band gap / undispatched ion).

Evidence: each synthesis cell writes `<stem>_selection.csv` (scripts/derive_band_products.py,
`write_selection`) -- the fate of every canonical line of its species in its band -- and its
`<stem>_<treatment>_lines.csv`. Both are recorded in the ledger
(data/results/orchestrator/inputs_hashes.json). The result is persisted to
`budget/<star>_<El>/line_coverage.csv` + `.json`, so a host without the artifacts can still
read it, but only while the ledger's artifact digests match the ones it was built from.
"""
from __future__ import annotations

import csv
import json
import math
import re
from functools import lru_cache
from pathlib import Path

from pipeline import merged_lines
from pipeline import run_matrix as rm

ROOT = Path(__file__).resolve().parents[1]
#: The pinned science window (CODEX_STATE_REGISTER: canonical_gf to ~24985 A; "do NOT pursue
#: beyond ~25k"). The near-UV floor is the ORCH's first band.
SCIENCE_WINDOW_A = (3000.0, 25000.0)
#: canonical wavelength <-> artifact wavelength: same tolerance as write_selection.
MATCH_A = 0.05
FEATURE_A = 0.5      # derive_band_products.FEATURE_A: lines closer than this are fitted once
#: "Does canonical_gf hold this NIST transition at all?" NIST prints some wavelengths to
#: 0.1 A (Li I 19535.0 vs canonical 19535.37) and canonical holds unresolved components as one
#: centroid row (Li multiplets, the RYA-734 J-pair totals), both well inside 0.5 A.
POPULATION_MATCH_A = 0.5

CHECKED, HELD, OWED = "CHECKED", "HELD", "OWED"


def _bands(symbol: str | None = None) -> list[tuple[str, float, float]]:
    from config.synth_bands import bands_for_element
    return [(n, float(b.lo_A), float(b.hi_A)) for n, b in bands_for_element(symbol).items()]


def band_of(w: float, symbol: str | None = None) -> str | None:
    for n, lo, hi in _bands(symbol):
        if lo <= w < hi:
            return n
    return None


def expected_lines(symbol: str) -> list[dict]:
    """Every canonical_gf line of the element, every ion and gf tier, in the science window."""
    from pipeline.gf_grades import is_gf_graded
    import pandas as pd
    cg = pd.read_csv(ROOT / "data" / "linelists" / "canonical_gf.csv", low_memory=False)
    sp = cg.species.astype(str)
    sel = cg[sp.str.match(rf"^{symbol} [IVX]+$") &
             cg.wavelength_air_A.between(*SCIENCE_WINDOW_A) &
             # RYA-730: rows of one wide hyperfine pattern are one line, counted at its strongest
             ~cg.adjudication_status.astype(str).str.contains("hfs_fragment_of_|duplicate_of_")]
    graded = is_gf_graded(cg)
    out = []
    for i, r in sel.sort_values(["species", "wavelength_air_A"]).iterrows():
        tier = str(r.get("gf_tier") or "")
        out.append({"species": r.species, "ion": r.species.split()[1],
                    "wavelength_air_A": float(r.wavelength_air_A),
                    "ep_eV": float(r.excitation_potential_eV),
                    "log_gf": float(r.log_gf), "gf_tier": tier,
                    "grade_class": ("graded" if bool(graded.loc[i]) else "theoretical"),
                    "band": band_of(float(r.wavelength_air_A), symbol)})
    out += _nist_not_ingested(symbol, sel)
    return out


def _nist_not_ingested(symbol: str, canon_sel) -> list[dict]:
    """NIST ASD lines (with a gf) that canonical_gf does not hold: the population canonical_gf
    itself is missing (Li I 3232.66 and 3671-3746 were never ingested, so a canonical-only
    census could not see them). Read from the local caches the RYA-1268 adoption pulled."""
    import pandas as pd
    out = []
    for f in sorted((ROOT / "data" / "linelists" / "primary_gf").glob(
            f"nist_asd_{symbol}_*_3000_25000.tsv")):
        ion = f.name.split("_")[3]
        sp = f"{symbol} {ion}"
        n = pd.read_csv(f, sep="\t")
        n = n[pd.to_numeric(n.log_gf, errors="coerce").notna()]
        have = canon_sel[canon_sel.species == sp].wavelength_air_A.astype(float).values
        seen = set()
        for _, r in n.iterrows():
            # The cache is AIR above 2000 A (its prov.json), but `wavelength_A` takes the
            # OBSERVED wavelength where NIST has one, and NIST's observed column above 2 um is
            # vacuum (K I 24467.0 obs vs 24463.1 Ritz). The Ritz wavelength is the air one.
            rz = pd.to_numeric(r.get("wavelength_ritz_A"), errors="coerce")
            w = float(rz) if pd.notna(rz) else float(r.wavelength_A)
            key = round(w, 1)
            if key in seen or not (SCIENCE_WINDOW_A[0] <= w <= SCIENCE_WINDOW_A[1]):
                continue
            seen.add(key)
            if len(have) and min(abs(have - w)) <= POPULATION_MATCH_A:
                continue
            out.append({"species": sp, "ion": ion, "wavelength_air_A": round(w, 3),
                        "log_gf": float(r.log_gf), "gf_tier": f"NIST {r.nist_grade}",
                        "grade_class": "not-in-canonical", "band": band_of(w, symbol)})
    return out


def _ledger(star: str, symbol: str) -> dict:
    led = json.loads((rm.REPORT_DIR / "inputs_hashes.json").read_text())
    return {k: v for k, v in led.items() if k.startswith(f"{star}|{symbol}|")}


def _read_csv(path: Path) -> list[dict] | None:
    if not path.exists():
        return None
    with path.open(newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def _match_tolerances(lines: list[dict]) -> list[float]:
    """MATCH_A, but never past half way to the next line of the same species (RYA-730). Mn has
    thousands of theoretical lines closer than 0.05 A to a neighbour, and a line that was never
    fitted must not be credited with its neighbour's result."""
    out = []
    by: dict = {}
    for ln in lines:
        by.setdefault(ln["species"], set()).add(float(ln["wavelength_air_A"]))
    srt = {k: sorted(v) for k, v in by.items()}
    from bisect import bisect_left
    for ln in lines:
        ws, w = srt[ln["species"]], float(ln["wavelength_air_A"])
        i = bisect_left(ws, w)
        near = min([abs(ws[j] - w) for j in (i - 1, i + 1) if 0 <= j < len(ws)], default=9.9)
        out.append(max(1.1e-3, min(MATCH_A, 0.5 * near)))   # floor: line sets carry 0.001 A
    return out


_INDEX: dict[int, tuple] = {}


def _nearest(rows: list[dict], w: float, tol: float = MATCH_A) -> dict | None:
    """The row nearest `w` within `tol` (the later one on a tie)."""
    from bisect import bisect_left, bisect_right
    hit = _INDEX.get(id(rows))
    if hit is None or hit[0] is not rows or hit[3] != len(rows):
        pairs = []
        for i, r in enumerate(rows):
            try:
                x = float(r["wavelength_air_A"])
            except (KeyError, TypeError, ValueError):
                continue
            if x == x:
                pairs.append((x, i))
        pairs.sort()
        hit = _INDEX[id(rows)] = (rows, [x for x, _ in pairs], [i for _, i in pairs], len(rows))
    _, xs, idx, _n = hit
    a, b = bisect_left(xs, w - tol - 1e-9), bisect_right(xs, w + tol + 1e-9)
    near = [(abs(xs[k] - w), -idx[k]) for k in range(a, b) if abs(xs[k] - w) <= tol]
    return rows[-min(near)[1]] if near else None


def _fit_outcome(row: dict, treatment: str) -> tuple[str, str]:
    """A fitted line's outcome in one treatment's lines file."""
    reason = str(row.get("excluded_reason") or "").strip()
    if treatment.startswith("ENGINE-A"):
        try:
            dv = float(row.get("nlte_delta_dex"))
        except (TypeError, ValueError):
            dv = math.nan
        if not math.isfinite(dv):
            return "", str(row.get("nlte_source") or "no correction for this line")
    if str(row.get("in_aggregate")).strip().lower() == "true":
        return CHECKED, f"aggregated, A={row.get('abundance')}"
    if reason.startswith("NOT-DETECTED"):
        return CHECKED, "not detected: " + reason[:90]
    if reason.startswith("NO-NLTE-LABEL"):      # recorded, never fitted (RYA-730)
        return HELD, "the model atom has no level pair for this line, so no NLTE fit exists"
    return CHECKED, "fitted, excluded: " + (reason[:110] or "not aggregated")


def _not_derivable(symbol: str, ion: str) -> dict[float, str]:
    """Lines the element's ENGINE-A grid records as not derivable, with the grid's reason."""
    from config.constants import NLTE_CORRECTION_ELEMENTS
    src = NLTE_CORRECTION_ELEMENTS.get(symbol)
    # the registry entry is a dict naming its table; reading it as a path found no file and
    # every recorded reason was lost, silently (RYA-730)
    src = src.get("grid") if isinstance(src, dict) else src
    if not src:
        return {}
    prov = ROOT / "data" / "nlte_grids" / (Path(str(src)).stem + ".prov.json")
    if not prov.exists():
        return {}
    rec = json.loads(prov.read_text())
    nd = rec.get("not_derivable_by_ion") or {}
    key = {"I": "1", "II": "2", "III": "3"}.get(ion, ion)
    out = {float(w): why for w, why in (nd.get(key) or {}).items()}
    floor = (rec.get("theoretical_min_strength_by_ion") or {}).get(key)
    if floor is not None:
        # RYA-730: the ungraded lines the grid was not extended to, because at the Sun's
        # temperature they are too weak to show (scripts/extend_nlte_grid.py `strength`)
        import numpy as np
        import pandas as pd
        cg = pd.read_csv(ROOT / "data" / "linelists" / "canonical_gf.csv", low_memory=False)
        cg = cg[(cg.species == f"{symbol} {ion}") & cg.gf_sigma_dex.isna()]
        w = cg.wavelength_air_A.astype(float)
        s = (cg.log_gf.astype(float) - 5040.0 / 5777.0 * cg.excitation_potential_eV.astype(float)
             + np.log10(w / 5000.0))
        for x, v in zip(w[s < floor], s[s < floor]):
            out.setdefault(float(x), f"too weak in the Sun for a correction (predicted strength {v:.1f}, "
                                     f"table goes to {floor:g})")
    return out


def line_coverage(star: str, symbol: str, *, coverage_rows: list[dict]) -> dict:
    """Per-line, per-section coverage for one element (see module doc)."""
    lines = expected_lines(symbol)
    ledger = _ledger(star, symbol)
    # cells per (ion, band): their selection rows and per-treatment line rows
    sel_by: dict[tuple, list[tuple[str, list[dict]]]] = {}
    fit_by: dict[tuple, list[tuple[str, list[dict]]]] = {}
    missing_art: dict[tuple, list[str]] = {}
    for key, rec in ledger.items():
        parts = key.split("|")
        ion, band, pool = parts[2], parts[3], parts[-1]
        for art in rec.get("artifacts") or []:
            p = ROOT / art["path"]
            name = p.name
            if name.endswith("_selection.csv"):
                rows = _read_csv(p)
                if rows is None:
                    missing_art.setdefault((ion, band), []).append(art["path"])
                else:
                    sel_by.setdefault((ion, band), []).append((pool, rows))
            elif name.endswith("_lines.csv"):
                t = name[:-len("_lines.csv")].rsplit("_", 1)[-1]
                rows = _read_csv(p)
                if rows is None:
                    missing_art.setdefault((ion, band), []).append(art["path"])
                else:
                    fit_by.setdefault((ion, band, t), []).append((pool, rows))
    # RYA-730: cells derive refused because not one line of their pool has a level pair in the
    # deck's model atom. That names the outcome of every line of the pool in that treatment.
    unlabelled_pool: dict[tuple, set[str]] = {}
    _ep = rm.REPORT_DIR / "empty_pools.json"
    for key, rec in (json.loads(_ep.read_text()) if _ep.exists() else {}).items():
        parts = key.split("|")
        if parts[:2] == [star, symbol] and "NOT ONE of the" in str(rec.get("why")) \
                and "NLTE label" in str(rec.get("why")):
            for t in rm.DECK_EMITS.get(parts[6], ()):
                unlabelled_pool.setdefault((parts[2], parts[3], t), set()).add(parts[-1])
    # treatments per (ion, band), and the ones held for the whole engine
    treat: dict[tuple, dict[str, list[str]]] = {}
    for r in coverage_rows:
        k = (r["ion"], r["band"])
        treat.setdefault(k, {}).setdefault(r["treatment"], []).append(
            r["reason"] if r["outcome"] == "HELD" else "")
    nd_cache: dict[str, dict[float, str]] = {}
    cited_3d = {ion: _cited_3d_waves(symbol, ion, star,
                                     [l["wavelength_air_A"] for l in lines if l["ion"] == ion])
                for ion in {l["ion"] for l in lines}}
    for ion in {l["ion"] for l in lines}:
        nd_cache.update(_no_cited_1d(symbol, ion, star,
                                     [l["wavelength_air_A"] for l in lines if l["ion"] == ion]))

    out_rows, sections = [], {}
    for ln, tol in zip(lines, _match_tolerances(lines)):
        w, ion, band = ln["wavelength_air_A"], ln["ion"], ln["band"]
        base = {k: ln[k] for k in ("species", "wavelength_air_A", "log_gf", "gf_tier",
                                   "grade_class")}
        if band is None and (gap := _unobserved(star, float(ln["wavelength_air_A"]))):
            out_rows.append({**base, "band": "", "treatment": "", "status": HELD,
                             "evidence": f"no solar holding observes it: {gap}"})
            continue
        if ln["grade_class"] == "not-in-canonical":
            out_rows.append({**base, "band": band or "", "treatment": "", "status": OWED,
                             "evidence": f"NIST ASD line ({ln['gf_tier']}) absent from "
                                         f"canonical_gf: ingest it, then measure it"})
            continue
        if band is None:
            out_rows.append({**base, "band": "", "treatment": "", "status": OWED,
                             "evidence": "no ORCH band covers this wavelength (band gap)"})
            continue
        ts = treat.get((ion, band))
        if not ts:
            out_rows.append({**base, "band": band, "treatment": "", "status": OWED,
                             "evidence": f"{symbol} {ion} {band} has no ORCH cell "
                                         f"(ion not dispatched, or no holding serves the band)"})
            continue
        sels = sel_by.get((ion, band), [])
        sel_hits = [(pool, _nearest(rows, w, tol)) for pool, rows in sels]
        sel_hits = [(pool, h) for pool, h in sel_hits if h]
        for t, reasons in ts.items():
            # Evidence first: a held PRODUCT (quarantined, unpublished, empty aggregate) does
            # not mean its lines went unchecked -- the cell may have fitted every one.
            st, ev = _line_in_treatment(symbol, ion, band, t, w, sel_hits,
                                        fit_by.get((ion, band, t), []),
                                        missing_art.get((ion, band)),
                                        nd_cache, cited_3d.get(ion, []), tol, ln.get("ep_eV"),
                                        fit_by.get((ion, band, "1D-LTE"), []), sels)
            if st == OWED and ev.startswith(("fitted in 1D LTE", "part of the feature")) and any(
                    _in_named_set(p, f"{symbol} {ion}", w)
                    for p in unlabelled_pool.get((ion, band, t), ())):
                st, ev = HELD, ("the model atom has no level pair for any line of this pool, "
                                "so no NLTE fit exists")
            if st == OWED and reasons and all(reasons) and not fit_by.get((ion, band, t)):
                # no cell of this treatment produced anything, and every one is held with
                # a reason (no deck / no model atom for the element, a process hold)
                st, ev = HELD, reasons[0][:140]
            if st == OWED and ev == NO_SELECTION and (
                    weak := _too_weak(star, f"{symbol} {ion}", float(w))):
                st, ev = HELD, f"too weak to measure: {weak}"
            out_rows.append({**base, "band": band, "treatment": t, "status": st,
                             "evidence": ev})
    for r in out_rows:
        k = (r["species"], r["band"] or "(none)", r["treatment"] or "(none)")
        s = sections.setdefault(k, {CHECKED: 0, HELD: 0, OWED: 0})
        s[r["status"]] += 1
    sec_list = []
    for (sp, band, t), c in sorted(sections.items()):
        status = ("OWED" if c[OWED] else "HELD" if c[CHECKED] == 0 else "DONE")
        sec_list.append({"species": sp, "band": band, "treatment": t, "status": status,
                         "checked": c[CHECKED], "held": c[HELD], "owed": c[OWED]})
    n_owed = sum(r["status"] == OWED for r in out_rows)
    return {"star": star, "element": symbol, "n_lines": len(lines),
            "n_owed_line_rows": n_owed, "done": n_owed == 0,
            "sections": sec_list, "rows": out_rows,
            "artifacts_digest": _digest(ledger)}


@lru_cache(maxsize=None)
def _ion_not_in_grid(symbol: str, ion: str) -> str:
    """The table's own statement that its model atom has no transition of this ion, or ''."""
    from config.constants import NLTE_CORRECTION_ELEMENTS
    src = NLTE_CORRECTION_ELEMENTS.get(symbol)
    src = src.get("grid") if isinstance(src, dict) else src
    prov = ROOT / "data" / "nlte_grids" / (Path(str(src)).stem + ".prov.json")
    if not src or not prov.exists():
        return ""
    key = {"I": "1", "II": "2", "III": "3", "IV": "4"}.get(ion, ion)
    return str((json.loads(prov.read_text()).get("ions_without_transitions") or {}).get(key, ""))


_SETS: dict[str, set] = {}


def _in_named_set(pool: str, species: str, w: float) -> bool:
    """Was this line in the pool's named set, by the set's own file?"""
    if not pool.startswith("SET-"):
        return False
    name = pool[len("SET-"):].removesuffix("-FREECONT")
    if name not in _SETS:
        _SETS[name] = {(r.get("species"), round(float(r["wavelength_air_A"]), 3))
                       for f in sorted((ROOT / "data/reference/line_sets").glob("*.csv"))
                       for r in (_read_csv(f) or []) if r.get("line_set") == name}
    return any((species, round(w + d, 3)) in _SETS[name] for d in (0.0, -0.001, 0.001))


def _feature_waves(sel_hits, species: str, w: float, fits, sels=(), comps=()) -> list[tuple[str, float]]:
    """(pool, wavelength) of each fit that measured this line as part of a blended feature.

    Lines closer than 0.5 A are fitted once, at the strongest, in a window covering all of them.
    The selection record names that wavelength, except for a line within 0.05 A of it, which it
    calls "fitted"; there the line must have been in the pool's own set to be credited.

    `sels` + `comps` (RYA-730): derive groups lines by their STRONGEST component. When that lies
    more than 0.05 A from the centroid, the record says "not in this pool" of a line whose feature
    was fitted (Mn I 6827.162 with 6827.502). It belongs to the feature of the nearest recorded
    line within the 0.5 A grouping distance of that component."""
    out = []
    for pool, h in sel_hits:
        m = re.search(r"feature fitted at ([0-9.]+)", str(h.get("detail") or ""))
        if h.get("fate") == "component" and m:
            out.append((pool, float(m.group(1))))
        elif h.get("fate") == "fitted" and _in_named_set(pool, species, w):
            for p, rows in fits:
                if p == pool and (near := _nearest(rows, w, MATCH_A)):
                    out.append((pool, float(near["wavelength_air_A"])))
        elif h.get("fate") == "not in this pool" and comps and _in_named_set(pool, species, w):
            near = [(abs(float(r["wavelength_air_A"]) - comps[0]), i, r)
                    for p, rows in sels if p == pool for i, r in enumerate(rows)
                    if r.get("fate") in ("fitted", "component") and r.get("species") == species
                    and abs(float(r["wavelength_air_A"]) - comps[0]) <= FEATURE_A]
            if near:
                r = min(near)[2]
                m = re.search(r"feature fitted at ([0-9.]+)", str(r.get("detail") or ""))
                x = float(m.group(1)) if m else float(r["wavelength_air_A"])
                for p, rows in fits:            # the fit's own wavelength, not the centroid
                    if p == pool and (hit := _nearest(rows, x, 0.25)):
                        out.append((pool, float(hit["wavelength_air_A"])))
    return out


def _line_in_treatment(symbol, ion, band, t, w, sel_hits, fits, missing, nd_cache, cited_3d,
                       tol: float = MATCH_A, ep: float | None = None, fits_1d=(), sels=()):
    species = f"{symbol} {ion}"
    fit_rows = [(pool, _nearest(rows, w, tol)) for pool, rows in fits]
    fit_rows = [(pool, h) for pool, h in fit_rows if h]
    via, rep_w, fitted_as_other = "", w, False
    if not fit_rows:
        # canonical holds a merged line at its centroid; it was fitted at its strongest component
        comps = merged_lines.components(species, w, ep)
        for x in comps:
            fit_rows += [(p, h) for p, rows in fits if (h := _nearest(rows, x, 1.1e-3))]
            fitted_as_other |= any(_nearest(rows, x, 1.1e-3) for _, rows in fits_1d)
        if fit_rows:
            via = f"fitted at its component {float(fit_rows[0][1]['wavelength_air_A']):.3f}: "
    if not fit_rows:
        feats = _feature_waves(sel_hits, species, w, fits or fits_1d, sels, comps)
        if not feats and t.startswith("ENGINE-A"):
            # a correction file holds only corrected lines; a feature that was fitted and not
            # detected is found in the 1D LTE fits (Mn I 6827.162, 7014.107)
            feats = _feature_waves(sel_hits, species, w, fits_1d, sels, comps)
        for p, x in feats:
            fit_rows += [(p, h) for q, rows in fits if q == p and (h := _nearest(rows, x, 1.1e-3))]
        if feats:
            rep_w, fitted_as_other = feats[0][1], True
            via = f"part of the feature fitted at {rep_w:.3f}: "
    best: tuple[str, str] | None = None
    unlabelled = None
    for pool, row in fit_rows:
        st, ev = _fit_outcome(row, t)
        if st == HELD:
            unlabelled = (st, ev)
        if st == CHECKED:
            # prefer an aggregated outcome over an exclusion, for the evidence shown
            if best is None or ev.startswith("aggregated"):
                best = (CHECKED, f"{pool}: {via}{ev}")
    if best:
        return best
    if unlabelled:
        return unlabelled
    fitted_1d = fitted_as_other or any(h.get("fate") == "fitted" for _, h in sel_hits)
    if t.startswith("ENGINE-A") and fitted_1d:
        if why := _ion_not_in_grid(symbol, ion):
            return HELD, why
        if t == "ENGINE-A-3DNLTE" and not any(abs(c - w) <= 1.1e-3 for c in cited_3d):
            return HELD, "no cited 3D NLTE correction exists for this line"
        if t == "ENGINE-A":
            if ion not in nd_cache:              # once per ion: it reads the whole gf table
                nd_cache[ion] = _not_derivable(symbol, ion)
            nd = nd_cache[ion]
            hit = [why for x, why in nd.items()
                   if min(abs(x - w), abs(x - rep_w)) <= MATCH_A]
            if hit:
                return HELD, (hit[0] if hit[0] == NO_CITED_1D
                              else "ENGINE-A grid: not derivable: " + hit[0][:110])
        # the correction is applied to an accepted LTE abundance; a line whose LTE fit was
        # excluded in every cell has none (RYA-730)
        want = [w, rep_w] + merged_lines.components(species, w, ep)
        lte = [h for _, rows in fits_1d for x in want if (h := _nearest(rows, x, max(tol, 1.1e-3)
                                                                       if x == w else 1.1e-3))]
        if lte and not any(str(h.get("in_aggregate")).strip().lower() == "true" for h in lte) \
                and _fit_outcome(lte[0], "1D-LTE")[0] == CHECKED:
            why = str(lte[0].get("excluded_reason") or "not aggregated")
            return CHECKED, "no accepted LTE abundance to correct: " + why[:90]
        return OWED, f"fitted in 1D LTE but no {t} value (correction source lacks the line)"
    if via.startswith("part of"):
        return OWED, f"{via}no {t} row for that feature"
    terminal = [h for _, h in sel_hits if h.get("fate") == "dropped" and
                str(h.get("detail", "")).startswith(("telluric quarantine", "curated out"))]
    if terminal:
        return CHECKED, "dropped before fitting: " + terminal[0]["detail"][:110]
    if fitted_1d:
        return OWED, f"fitted in 1D LTE but no {t} row in this treatment's artifacts"
    notes = sorted({str(h.get("detail") or h.get("fate")) for _, h in sel_hits})
    if missing and not sel_hits:
        return OWED, f"cannot verify on this host: {len(missing)} artifact(s) absent"
    if not sel_hits:
        return OWED, NO_SELECTION
    return OWED, "never fitted: " + "; ".join(notes)[:140]


UNOBSERVED = ROOT / "data" / "catalog" / "solar_observed_extent_rya734.csv"


def _unobserved(star: str, w: float) -> str | None:
    """The measured reason no holding of `star` observes `w`, or None (data/catalog file)."""
    import pandas as pd
    if not UNOBSERVED.exists():
        return None
    d = pd.read_csv(UNOBSERVED, comment="#")
    hit = d[(d.star == star) & (d.lo_A <= w) & (w < d.hi_A)]
    return str(hit.evidence.iloc[0]) if len(hit) else None


NO_SELECTION = "no selection record for this band's cells (re-run the band)"
TOO_WEAK = ROOT / "data" / "catalog" / "solar_too_weak_lines_rya735.csv"
#: a listed line must add less than this fraction of the absorption observed at its wavelength
TOO_WEAK_MAX_SHARE = 0.05


def _too_weak(star: str, species: str, w: float) -> str | None:
    """The measured reason a never-fitted line cannot be seen, or None (data/catalog file).

    Named lines only, and only where no cell of the band selected the line: a line that was
    fitted, or that is strong enough to see, keeps its own outcome."""
    import pandas as pd
    if not TOO_WEAK.exists():
        return None
    d = pd.read_csv(TOO_WEAK, comment="#")
    hit = d[(d.star == star) & (d.species == species) & ((d.wavelength_air_A - w).abs() <= 1.1e-3)]
    if not len(hit):
        return None
    r = hit.iloc[0]
    if not float(r.depth_added) < TOO_WEAK_MAX_SHARE * float(r.observed_depth_min):
        raise ValueError(f"{TOO_WEAK.name}: {species} {w} is not too weak to see; measure it")
    return str(r.evidence)


def _cited_3d_waves(symbol: str, ion: str, star: str, waves: list[float]) -> list[float]:
    """Lines with a cited 3D NLTE correction (data/reference/solar_nlte_tables.yaml)."""
    from pipeline import solar_nlte_tables as snt
    try:
        return [float(w) for w in snt.deltas(symbol, ion, waves, "3D", star=star)]
    except Exception:
        return []


NO_CITED_1D = "no cited 1D NLTE correction exists for this line"


def _no_cited_1d(symbol: str, ion: str, star: str, waves: list[float]) -> dict[str, dict]:
    """{ion: {line: reason}} when the element's only 1D NLTE source is a published table.

    RYA-1268: Zn has no departure grid; its corrections are Grevesse+2015's, for the five lines
    they used. A line outside a paper's table has no value to look up, as for the cited 3D ones.
    An element with its own grid returns nothing here: there a missing line is owed."""
    from config.constants import NLTE_CORRECTION_ELEMENTS
    from pipeline import solar_nlte_tables as snt
    if NLTE_CORRECTION_ELEMENTS.get(symbol) or not any(
            "1D" in d["legs"] for d in snt.declarations(symbol, ion, star)):
        return {}
    have = [float(w) for w in snt.deltas(symbol, ion, waves, "1D", star=star)]
    return {ion: {float(w): NO_CITED_1D for w in waves
                  if not any(abs(w - h) <= MATCH_A for h in have)}}


def _digest(ledger: dict) -> str:
    import hashlib
    arts = sorted((a["path"], a.get("sha256", "")) for rec in ledger.values()
                  for a in rec.get("artifacts") or [])
    return hashlib.sha256(json.dumps(arts).encode()).hexdigest()


def persist(cov: dict, star: str, symbol: str) -> Path:
    d = rm.REPORT_DIR / "budget" / f"{star}_{symbol}"
    d.mkdir(parents=True, exist_ok=True)
    with (d / "line_coverage.csv").open("w", newline="", encoding="utf-8") as fh:
        cols = ["species", "wavelength_air_A", "log_gf", "gf_tier", "grade_class", "band",
                "treatment", "status", "evidence"]
        w = csv.DictWriter(fh, fieldnames=cols, lineterminator="\n")
        w.writeheader()
        for r in cov["rows"]:
            w.writerow({k: r.get(k, "") for k in cols})
    (d / "line_coverage.json").write_text(json.dumps(
        {k: cov[k] for k in ("star", "element", "n_lines", "n_owed_line_rows", "done",
                             "sections", "artifacts_digest")}, indent=1) + "\n")
    return d / "line_coverage.csv"


def render(cov: dict) -> str:
    out = [f"  LINE COVERAGE  {cov['n_lines']} canonical lines {SCIENCE_WINDOW_A[0]:.0f}-"
           f"{SCIENCE_WINDOW_A[1]:.0f} A, every ion and gf tier -> "
           + ("every line checked" if cov["done"] else
              f"NOT DONE: {cov['n_owed_line_rows']} line x treatment rows owed")]
    out.append("    [x] section DONE (every line checked)   [-] HELD (treatment cannot run)   [ ] OWED")
    for s in cov["sections"]:
        mark = {"DONE": "x", "HELD": "-", "OWED": " "}[s["status"]]
        out.append(f"    [{mark}] {s['species']:6} {s['band']:11} {s['treatment'][:30]:30} "
                   f"checked {s['checked']:3}  held {s['held']:3}  owed {s['owed']:3}")
    owed = [r for r in cov["rows"] if r["status"] == OWED]
    if owed:
        out.append(f"    OWED LINES ({len(owed)} rows; first 60):")
        for r in owed[:60]:
            out.append(f"      {r['species']:6} {r['wavelength_air_A']:10.3f} {r['grade_class'][:5]:5} "
                       f"{(r['band'] or '-'):11} {(r['treatment'] or '-')[:16]:16} {r['evidence'][:100]}")
    return "\n".join(out)
