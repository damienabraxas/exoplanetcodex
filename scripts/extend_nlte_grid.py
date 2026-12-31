#!/usr/bin/env python3
"""Extend an element's ENGINE-A (Amarsi 2020 / PySME) table to the lines prepare says it lacks.
SIRIUS ONLY (PySME: /mnt/codex-data/venv_pysme).

    python scripts/extend_nlte_grid.py --element Al --ion I --solar-only   # non-regression + new deltas
    python scripts/extend_nlte_grid.py --element Al --write [--jobs 3]

RYA-1233. The Si extension (scripts/rya1233_extend_si_nlte.py) hard-coded Si and its three
line-set files, so Al would have needed a copy. The line list here is the prepare report's
own `nlte_missing` (data/results/orchestrator/prepare/<star>_<El>.json, check D): every
gf-graded line in the selected ion of the element, not culled for the star, with no row in the table.
Run `run_pipeline.py --prepare` first; re-run it after --write and check D reads 0.

Atomic data exactly as the Si extension (RYA-410 rule): log gf + EP from canonical_gf -- the
values the measurement uses -- vdW from the covering synthesis list, level labels by LS
selection rules (pysme_nlte.labels_by_selection_rules). Existing rows are never touched;
--solar-only re-derives the banked lines at the solar node and prints the difference.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from pipeline.species import parse_ion, _INT2ROMAN
from pipeline import pysme_nlte as pn                     # noqa: E402
from pipeline.element_overlay import overlay_for           # noqa: E402
from pipeline.element_prepare import (SYNTH_LISTS, OUT, engine_a_table,  # noqa: E402
                                      engine_a_provenance)

GES = Path(os.environ.get("ISPEC_DIR", "/mnt/codex-data/engines/ispec_src")) / \
    "input/linelists/transitions/GESv6_atom_hfs_iso.420_920nm/atomic_lines.tsv"
#: The near-UV band's list (RYA-759; generated, not tracked). GES starts at 4200 A, so without
#: this every near-UV line looked unidentified and was held (RYA-1315: 211 Ti II lines).
NEARUV = (3000.0, 3780.0, ROOT / "data/linelists/ispec_nearuv_3000_3780/atomic_lines.tsv")
#: The node set the Si extension used (solar, Teff/logg/[Fe/H] steps, the benchmark stars).
NODES = [(5772, 4.44, 0.0), (5100, 4.44, 0.0), (6200, 4.44, 0.0), (5772, 4.0, 0.0),
         (5772, 4.7, 0.0), (5772, 4.44, -0.3), (5172, 4.43, 0.31), (5100, 4.5, 0.5),
         (6000, 4.3, -0.2), (5772, 4.44, 0.6), (5400, 4.5, 0.5)]
SOLAR = {"teff": 5772, "logg": 4.44, "feh": 0.0, "vmic": 1.0}
_LL: dict = {}
ELEMENT = ""
ION = 1


def _gap_list(wl: float):
    """The list of the element's gap band holding this line (RYA-730), else None."""
    from config.synth_bands import GAP_BANDS, gap_band_for
    g = gap_band_for(ELEMENT, wl, wl)
    return GAP_BANDS[g].linelist if g else None


def _synth_rows(wl: float) -> pd.DataFrame:
    path = NEARUV[2] if NEARUV[0] <= wl < NEARUV[1] else GES
    for lo, f in SYNTH_LISTS:
        if wl >= lo:
            path = f
    path = _gap_list(wl) or path
    key = (path, ELEMENT, ION)
    if key not in _LL:
        cols = ["element", "wave_A", "lower_state_eV", "waals", "rad", "stark", "upper_state_eV", "lower_j", "upper_j", "loggf"]
        d = pd.read_csv(path, sep="\t", low_memory=False, usecols=cols)
        ov = overlay_for(path)                   # RYA-734: the element's own added lines
        if ov.exists():
            d = pd.concat([d, pd.read_csv(ov, sep="\t", low_memory=False, usecols=cols)], ignore_index=True)
        _LL[key] = d[d.element == f"{ELEMENT} {ION}"]
    return _LL[key]


def _canonical() -> pd.DataFrame:
    """This element's canonical_gf rows, read once per process."""
    if ("canonical", ELEMENT) not in _LL:
        cg = pd.read_csv(ROOT / "data/linelists/canonical_gf.csv", low_memory=False,
                         usecols=["species", "wavelength_air_A", "excitation_potential_eV", "log_gf",
                                  "gf_sigma_dex", "line_id", "adjudication_status"])
        _LL["canonical", ELEMENT] = cg[cg.species.astype(str).str.startswith(ELEMENT + " ")]
    return _LL["canonical", ELEMENT]


def strength(loggf, ep, wl):
    """Predicted weak-line strength at the solar temperature: log gf - 5040/5777 EP + log(wl/5000)."""
    return loggf - 5040.0 / 5777.0 * ep + np.log10(wl / 5000.0)


def theoretical_lines(smin: float) -> list:
    """RYA-730: the ungraded lines of this ion strong enough to show in the Sun, by `strength`.
    Weaker ones give no measurement for a departure term to correct (docs/audit/rya730)."""
    c = _canonical()
    c = c[(c.species == f"{ELEMENT} {_INT2ROMAN[ION]}") & c.gf_sigma_dex.isna()
          & c.wavelength_air_A.between(3000, 24846)
          & ~c.adjudication_status.astype(str).str.contains("hfs_fragment_of_|duplicate_of_")]
    s = strength(c.log_gf.astype(float), c.excitation_potential_eV.astype(float), c.wavelength_air_A.astype(float))
    return sorted(round(float(w), 3) for w in c.wavelength_air_A[s >= smin])


def atomic(wl: float):
    """(log gf, EP, E_up, vdW) -- gf/EP from canonical_gf, vdW from the synthesis list."""
    cg = _canonical()
    frag = cg.adjudication_status.astype(str).str.extract(r"hfs_fragment_of_([^;,\s]+)")[0]
    m = cg[frag.isna() & (cg.species == f"{ELEMENT} {_INT2ROMAN[ION]}") & ((cg.wavelength_air_A - wl).abs() < 0.01)]
    if len(m) > 1 and m.gf_sigma_dex.notna().sum() == 1:
        m = m[m.gf_sigma_dex.notna()]            # the graded line; prepare only asks for those
    if len(m) != 1:
        raise ValueError(f"{ELEMENT} {_INT2ROMAN[ION]} {wl}: {len(m)} canonical rows within 0.01 A")
    # RYA-730: a wide IR hyperfine pattern is several canonical rows; the line's gf is their sum
    loggf = float(m.log_gf.iloc[0])
    parts = cg.log_gf[frag == str(m.line_id.iloc[0])].astype(float)
    if len(parts):
        loggf = float(np.log10(10 ** loggf + (10 ** parts).sum()))
    ep = float(m.excitation_potential_eV.iloc[0])
    ll = _synth_rows(wl)
    s = ll[((ll.wave_A - wl).abs() < 0.05) & ((ll.lower_state_eV - ep).abs() < 0.03)]
    if ION != 1:
        # RYA-730: the hyperfine components of ONE transition are one identified line
        if len(s) > 1 and len(s[["lower_j", "upper_j"]].drop_duplicates()) == 1 \
                and not s.duplicated().any() \
                and s.upper_state_eV.max() - s.upper_state_eV.min() < 0.0015:
            s = s.sort_values("loggf", ascending=False).head(1)
        if len(s) != 1:
            raise ValueError(f"{ELEMENT} {ION} {wl}: need one identified synthesis component, got {len(s)}")
        row = s.iloc[0]
        values = [row.rad, row.stark, row.waals, row.upper_state_eV, row.lower_j, row.upper_j]
        if not np.all(np.isfinite(values)):
            raise ValueError(f"{ELEMENT} {ION} {wl}: incomplete synthesis atomic data")
        return loggf, ep, float(row.upper_state_eV), float(row.waals), {
            'gamrad': float(row.rad), 'gamqst': float(row.stark)}, float(row.lower_j), float(row.upper_j)
    vw = float(s.waals.iloc[0]) if len(s) else 0.0
    return loggf, ep, ep + 12398.42 / wl, (vw if vw > 0 else 0.0)


def hfs_components(wl: float, ep: float, loggf: float, jl: float, ju: float):
    """[(wave, log gf)] the synthesis uses for this line, scaled to its canonical total; None
    when it is one component. Only for an element in the hyperfine overlay (RYA-730), so other
    elements' tables are derived as they were."""
    from pipeline import hfs_overlay
    d = hfs_overlay.read(ELEMENT)
    if d.empty:
        return None
    d = d[(d.element == f"{ELEMENT} {ION}") & ((d.parent_wave_A - wl).abs() <= 0.02)
          & ((d.lower_state_eV - ep).abs() <= 0.01)]
    if len(d):
        w, f = d.wave_A.to_numpy(float), d.gf_fraction.to_numpy(float)
    else:
        path = NEARUV[2] if NEARUV[0] <= wl < NEARUV[1] else GES
        for lo, f_ in SYNTH_LISTS:
            if wl >= lo:
                path = f_
        ll = _synth_rows(wl)
        s = ll[(ll.element == f"{ELEMENT} {ION}") & ((ll.wave_A - wl).abs() < (0.5 if wl < 9200 else 2.6))
               & ((ll.lower_state_eV - ep).abs() <= 0.005) & (ll.lower_j == jl) & (ll.upper_j == ju)]
        if len(s) < 2:
            return None
        g = 10 ** s.loggf.to_numpy(float)
        w, f = s.wave_A.to_numpy(float), g / g.sum()
    return [(float(a), loggf + float(np.log10(b))) for a, b in zip(w, f)]


#: wavelength -> why its levels could not be resolved (RYA-1315). One unlabelled line used
#: to abort every other line in the batch; it is now held, printed, and written to provenance.
UNLABELLED: dict = {}


#: RYA-730: how far a grid level may sit from the line list's own level energy, J being equal
STRICT_TOL_EV = 0.01


def strict_labels(wl: float, ep: float):
    """(term_lo, term_up, J_lo, J_up, E_up) of the line's OWN two levels, or ValueError.

    `labels_by_selection_rules` takes the nearest allowed level within 0.06 eV and never compares
    its J with the line's. Among thousands of ungraded lines that picks a neighbour: Mn I 3100.28
    (a4P 1/2 - 7.3805 eV, J 3/2) got a collapsed 6P level at J "0". The list gives both levels'
    energy and J, so the grid level must agree with them; a level the grid holds only in a
    J-averaged group is not this level, and the line is held."""
    ll = _synth_rows(wl)
    s = ll[((ll.wave_A - wl).abs() < 0.12) & ((ll.lower_state_eV - ep).abs() < 0.01)]
    if not len(s):
        raise ValueError(f"{ELEMENT} {ION} {wl}: no synthesis row")
    # the transition that carries the line: most gf, components of one J pair summed
    s = s.assign(gf=10 ** s.loggf.astype(float), e=s.upper_state_eV.round(3))
    jl, ju, _ = s.groupby(["lower_j", "upper_j", "e"]).gf.sum().idxmax()
    eup = float(s[(s.lower_j == jl) & (s.upper_j == ju)].upper_state_eV.iloc[0])
    if ELEMENT in pn._LABEL_TABLE:
        g = pn._label_levels(ELEMENT)
    else:
        from pipeline.nlte_bfactor_synth import read_amarsi_grid
        g = read_amarsi_grid(ELEMENT)
    E, J = np.asarray(g.get("energy"), float), np.asarray(g.get("J"), float)
    conf, term = g.get("conf"), g.get("term")
    idx = np.asarray(pn._ion_level_indices(g, ELEMENT, ION))

    def level(e, j, end):
        c = [i for i in idx if abs(E[i] - e) <= STRICT_TOL_EV and abs(J[i] - j) < 0.01]
        if not c:
            raise ValueError(f"{ELEMENT}: the grid has no {end} level at {e:.3f} eV with J={j:g}")
        i = min(c, key=lambda k: abs(E[k] - e))
        return i, f"{pn.decode_grid_label(conf[i])} {pn.decode_grid_label(term[i])}"

    il, tl = level(ep, jl, "lower")
    iu, tu = level(eup, ju, "upper")
    if ("*" in tl.split()[-1]) == ("*" in tu.split()[-1]):
        raise ValueError(f"{ELEMENT}: {tl} and {tu} have the same parity")
    return tl, tu, float(jl), float(ju), eup


def build_lines(waves, strict: bool = False):
    out = []
    for wl in waves:
        try:
            data = atomic(wl)
            loggf, ep, eup, vw = data[:4]
            if strict:
                tl, tu, jl, ju, eup = strict_labels(wl, ep)
                note = ""
            else:
                tl, tu, jl, ju, note = pn.labels_by_selection_rules(ELEMENT, ep, eup, ion=ION)
        except ValueError as exc:
            UNLABELLED[wl] = str(exc)
            print(f"  {wl:10.3f} HELD: {exc}", flush=True)
            continue
        if ION != 1 and (jl != data[5] or ju != data[6]):
            UNLABELLED[wl] = f"{ELEMENT} {ION} {wl}: grid J values disagree with identified component"
            print(f"  {wl:10.3f} HELD: {UNLABELLED[wl]}", flush=True)
            continue
        line = (wl, loggf, ep, jl, eup, ju, tl, tu, vw)
        # RYA-730: a hyperfine-split line is derived component by component, as it is measured.
        comps = hfs_components(wl, ep, loggf, jl, ju)
        out.append(line + (comps, data[4]) if ION != 1 else line + (comps,) if comps else line)
        if comps:
            print(f"  {'':10s} {len(comps)} hyperfine components", flush=True)
        print(f"  {wl:10.3f} loggf={loggf:+.3f} EP={ep:.3f} {tl} -> {tu} "
              f"(J{jl:.1f}->{ju:.1f}) vdW={vw:.1f}" + (f"  [{note}]" if note else ""), flush=True)
    return out


def derive(star: dict, lines) -> dict:
    """delta per line at one node, derived in groups <= 30 A wide (RYA-773)."""
    out = {}
    lines = sorted(lines, key=lambda l: l[0])
    if not lines:
        return out
    grp = [lines[0]]
    for l in lines[1:]:
        if l[0] - grp[0][0] > 30.0:
            out.update(pn.nlte_delta(ELEMENT, star=star, lines=grp, ion=ION)["per_line"])
            grp = [l]
        else:
            grp.append(l)
    out.update(pn.nlte_delta(ELEMENT, star=star, lines=grp, ion=ION)["per_line"])
    return out


def _node(args):
    (te, lg, fe), lines, el, stage = args
    global ELEMENT, ION
    ELEMENT, ION = el, stage
    from config.constants import SOLAR_ASPLUND2021
    pn._A_SUN.setdefault(el, SOLAR_ASPLUND2021[el])
    pn.NLTE_LINES[el] = list(lines)
    d = derive({"teff": te, "logg": lg, "feh": fe, "vmic": 1.0}, lines)
    print(f"  node {te}/{lg}/{fe:+.2f} done", flush=True)
    return d


def main(argv=None) -> int:
    global ELEMENT, ION
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--element", required=True)
    ap.add_argument("--ion", type=parse_ion, default=1, choices=range(1, 9))
    ap.add_argument("--star", default="solar")
    ap.add_argument("--solar-only", action="store_true")
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--jobs", type=int, default=3)
    ap.add_argument("--theoretical-min-strength", type=float, metavar="S",
                    help="RYA-730: extend to the ungraded lines whose predicted strength is at least S, "
                         "instead of the graded lines prepare lists")
    ap.add_argument("--rederive", default="", metavar="W,W,...",
                    help="RYA-730: replace these banked lines' rows, labels by strict_labels")
    ap.add_argument("--from-line-coverage", action="store_true",
                    help="RYA-734: take the lines from the per-line gate (ENGINE-A rows owed "
                         "because an AGGREGATED line has no delta), every grade, not only the "
                         "graded lines prepare check D lists")
    a = ap.parse_args(argv)
    ELEMENT, ION = a.element, a.ion
    csv_path = engine_a_table(ELEMENT, root=ROOT)
    prov_path = engine_a_provenance(csv_path)
    rep = json.loads((OUT / f"{a.star}_{ELEMENT}.json").read_text())
    from config.constants import SOLAR_ASPLUND2021
    pn._A_SUN.setdefault(ELEMENT, SOLAR_ASPLUND2021[ELEMENT])
    # RYA-1311: an element with no ENGINE-A table yet (Ca) starts one; the non-regression
    # check then has nothing banked, so verify the solar node against the literature instead.
    created = not csv_path.exists()
    old = (pd.DataFrame(columns=["element", "ion", "wave_A", "teff_K", "logg", "feh", "delta_nlte"])
           if created else pd.read_csv(csv_path))
    banked = sorted(old.loc[old.ion.map(parse_ion) == ION, "wave_A"].unique())
    if a.from_line_coverage:
        lc = pd.read_csv(ROOT / "data/results/orchestrator/budget" / f"{a.star}_{ELEMENT}"
                         / "line_coverage.csv")
        lc = lc[(lc.status == "OWED") & (lc.treatment == "ENGINE-A")
                & (lc.species == f"{ELEMENT} {_INT2ROMAN[ION]}")
                & lc.evidence.astype(str).str.startswith("fitted in 1D LTE but no ENGINE-A")]
        new = sorted({round(float(w), 3) for w in lc.wavelength_air_A})
        what = f"line coverage: {len(new)} aggregated {ELEMENT} {_INT2ROMAN[ION]} lines had no ENGINE-A row"
    else:
        new = sorted({round(m["wavelength_A"], 3) for m in rep["nlte_missing"]
                      if m["species"] == f"{ELEMENT} {_INT2ROMAN[ION]}"})
        what = f"prepare check D: {len(new)} gf-graded {ELEMENT} {_INT2ROMAN[ION]} lines had no ENGINE-A row"
    if a.theoretical_min_strength is not None:
        new = [w for w in theoretical_lines(a.theoretical_min_strength)
               if not any(abs(w - b) < 0.01 for b in banked)]
        what = (f"RYA-730: {len(new)} ungraded {ELEMENT} {_INT2ROMAN[ION]} lines with predicted "
                f"strength >= {a.theoretical_min_strength}")
    redo = sorted(float(x) for x in a.rederive.split(",") if x)
    if redo:
        lost = [w for w in redo if w not in banked]
        if lost:
            raise SystemExit(f"--rederive names lines the table does not hold: {lost}")
        old = old[~((old.ion.map(parse_ion) == ION) & old.wave_A.isin(redo))]
        new = sorted({*new, *redo})
        what += f"; {len(redo)} banked lines re-derived with their own upper/lower J: {redo}"
    strict = bool(redo) or a.theoretical_min_strength is not None
    print(f"{len(banked)} banked lines, {len(new)} lines the table lacks")
    if not new:
        return 0
    new_lines = build_lines(new, strict=True) if strict else build_lines(new)

    if a.solar_only:
        print("\nNON-REGRESSION -- the banked lines, re-derived by this atomic-data path:")
        bl = build_lines(banked)
        pn.NLTE_LINES[ELEMENT] = list(bl)
        d = derive(SOLAR, bl)
        sol = old[(old.teff_K == 5772) & (old.logg == 4.44) & (old.feh == 0.0) & (old.ion.map(parse_ion) == ION)]
        for w in banked:
            ref = sol[sol.wave_A == w].delta_nlte
            print(f"  {w:9.3f} banked {float(ref.iloc[0]) if len(ref) else float('nan'):+.4f} "
                  f"re-derived {d[w]:+.4f}")
        print("\nNEW (solar node):")
        pn.NLTE_LINES[ELEMENT] = list(new_lines)
        for w, v in sorted(derive(SOLAR, new_lines).items()):
            print(f"  {w:9.3f} delta {v:+.4f}")
        return 0

    if not a.write:
        raise SystemExit("pass --solar-only or --write")
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(a.jobs) as ex:
        results = list(ex.map(_node, [(n, new_lines, ELEMENT, ION) for n in NODES]))
    # A line with no finite delta at any node is not written (pysme_nlte returns NaN when the
    # NLTE EW is unbracketed or the LTE curve is non-monotonic); provenance records the hold.
    # The synthesis now confirms departure application explicitly. An exactly zero
    # delta is not evidence that the levels are absent. Preserve the existing no-zero
    # admission policy (RYA-413), recording the observed result without inventing a cause.
    # RYA-734: judge the zero on the STORED value. K I 15982/16961/20685 came back ~1e-6 at every
    # node, passed `== 0.0`, were written as round(.., 4) = 0.0 and tripped RYA-413's
    # PLACEHOLDER_ZERO guard at measurement time on every ENGINE-A cell.
    zero = sorted(w for w in results[0]
                  if all(np.isfinite(dd.get(w, np.nan)) and round(float(dd[w]), 4) == 0.0
                         for dd in results))
    rows = [dict(element=ELEMENT, ion=ION, wave_A=round(w, 3), teff_K=te, logg=lg, feh=fe,
                 delta_nlte=round(float(d[w]), 4))
            for (te, lg, fe), d in zip(NODES, results) for w in sorted(d)
            if w not in zero and all(np.isfinite(dd.get(w, np.nan)) for dd in results)]
    out = pd.concat([old, pd.DataFrame(rows)], ignore_index=True)
    out.to_csv(csv_path, index=False)
    print(f"wrote {csv_path.name}: {len(old)} kept + {len(rows)} new = {len(out)} rows")
    prov = json.loads(prov_path.read_text()) if prov_path.exists() else {}
    if created:
        prov.setdefault("created", {"ticket": "RYA-1311", "date": str(date.today()),
                                    "grid": "Amarsi 2020 GALAH PySME departure grid (pysme_nlte)",
                                    "note": "new table; no banked rows to regress against"})
    if a.theoretical_min_strength is not None:
        # the coverage gate reads this: weaker ungraded lines are HELD with that reason, not owed
        prov.setdefault("theoretical_min_strength_by_ion", {})[str(ION)] = a.theoretical_min_strength
    prov.setdefault("extensions", []).append({
        "ticket": os.environ.get("CODEX_TICKET", "RYA-1233"), "date": str(date.today()),
        "ion": ION, "added_waves": sorted({r["wave_A"] for r in rows}),
        "why": what,
        "atomic_data": ("log gf + EP from canonical_gf (the values the measurement used); vdW "
                        "from the covering synthesis list (RYA-410 rule); labels by "
                        + ("pysme_nlte.labels_by_selection_rules" if not strict
                           else "strict_labels (both levels' energy and J)")),
        "existing_rows": f"re-derived: {redo}" if redo else "untouched", "script": "scripts/extend_nlte_grid.py"})
    nd = {round(w, 3) for w in zero} | {round(w, 3) for w in new
                                        if not any(abs(r["wave_A"] - w) < 0.01 for r in rows)}
    if nd:
        bucket = prov.setdefault("not_derivable_by_ion", {}).setdefault(str(ION), {})
        for w in sorted(nd):
            bucket[f"{w:.3f}"] = (
                "identically 0 at every node despite confirmed departure application; "
                "held under the no-placeholder-zero admission policy; cause unestablished" if w in {round(z, 3) for z in zero} else
                held if (held := next((v for k, v in UNLABELLED.items() if abs(k - w) < 5e-4), None)) else
                "Unbracketed NLTE EW or non-monotonic LTE curve at one or more nodes (no value)")
    prov_path.write_text(json.dumps(prov, indent=2) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
