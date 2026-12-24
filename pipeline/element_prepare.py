"""Governing-process steps 1-8 as ONE orchestrator stage, BEFORE any measurement (RYA-1233).

    python run_pipeline.py --star solar --element Al --prepare           # report only
    python run_pipeline.py --star solar --element Al --prepare --apply   # write the approved plan

Every check that RYA-1233 did by hand on Si -- and that, done late, cost a measurement rerun
each time -- run up front, into one report Ryan reviews once:

  A  published sets   every solar-literature line: in canonical_gf? the authors' gf vs the
                      canonical gf, the authors' sigma -> an ADOPTION plan (Ryan's rule: the
                      published set, with the gf the authors used)
  B  gf sources       the gf source of every graded line classified in gf_error_model.csv?
  C  cull candidates  reduced EW on a reference spectrum (RYA-458 ceiling -4.90) x membership
                      in a solar-literature set -> PROPOSED culls (saturated + unused)
  D  NLTE coverage    graded lines the element's ENGINE-A table does not serve
  E  holdings         each corrected holding serves the graded lines in its window, at rest
                      (line core within REST_TOL_KMS of the line)
  F  literature       litscan present; every declared bibliography key resolves
  F3 literature sweep every ion x band has a recorded search (RYA-728): sources named, result
                      stated; a band with lines but no graded gf also carries a measured
                      diagnostic. Owed cells are held; the other bands go on.
  I  line inventory   every ion x band: set, reference, codex, ungraded lines; lab-table lines
                      not adopted or absent from the line list (RYA-728, reported)

Written to data/results/orchestrator/prepare/<star>_<El>.json (+ .md). `--apply` writes ONLY
the adoption plan (authors' gf + sigma into canonical_gf, the old value kept in the audit) and
the proposed culls (problem_children, exclude/active, observed_in the star) and rebuilds the
element's line sets.

RYA-1251 (Ryan 2026-10-24: the orchestrator runs A to Z with little agent work; uncertainty
is computed AFTER the runs; "I didnt say cull anything"). The plan is a RULE, so `resolve()`
applies it before a measurement run instead of waiting on a human:
  adopt       the published set's gf + sigma on an open row (gf moves)
  sigma_only  the authors' gf already IS the canonical gf: attach their sigma, change nothing
              else -- a budget input, never a reason to hold a measurement
  add         an Asplund line missing from canonical_gf, from our VALD extract
A row another ticket adjudicated is never rewritten: a gf conflict there is
`adopt_conflicts`, reported and not blocking (the run measures with the canonical gf).
Cull candidates (C) are REPORTED, never culled and never a hold: the lines are measured and the
list goes on the appendix. Culling one is a human act (`--apply --cull`). An element that
already has a published feed keeps the human checkpoint -- finished work is not re-planned.
"""
from __future__ import annotations

import csv
import io
import json
import math
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "results" / "orchestrator" / "prepare"
CANONICAL = ROOT / "data" / "linelists" / "canonical_gf.csv"
REGISTRY_PC = ROOT / "data" / "registry" / "problem_children.csv"
REW_CEILING = -4.90          # RYA-458 linear ceiling (pipeline.problem_children.REW_LINEAR_CEILING)
SAT_MIN_DEPTH = 0.30         # below this a line is on the linear part of the curve of growth
REST_TOL_KMS = 3.0
LAB_MATCH_A = 0.10           # a 2-decimal lab wavelength against VALD's: Sobeck 9667.2 is VALD 9667.286
ADOPT_TIER = "PUBLISHED-SET"  # graded through its stated sigma (pipeline.gf_grades.is_gf_graded)
STAR_NAME = {"solar": "Sun"}
#: adjudication_status values a published-set adoption may overwrite; any other value is a
#: prior ticket's decision (nist, isotope_rya1075, adjudicated_kr1968_rya466, ...)
OPEN_STATUS = {"", "nan", "single_source", "pending", "agreed"}
SIGMA_ONLY_DEX = 0.0005      # |authors - canonical| below this: the gf is the authors' already
#: the plan kinds `resolve()` applies by rule before a run
RULE_KINDS = ("adopt", "sigma_only", "missing_lines")


def engine_a_table(element: str, root: Path | None = None) -> Path:
    """The element's ENGINE-A PySME table: the registered production grid when it is a PySME
    table (RYA-1315: Ti is Mallinson 2024, not Amarsi 2020), else `<El>_Amarsi2020_PySME.csv`.
    A hardcoded Amarsi name read Ti's table as absent and reported 637 lines "not in None"."""
    from config.constants import NLTE_CORRECTION_ELEMENTS
    grid = str(NLTE_CORRECTION_ELEMENTS.get(element, {}).get("grid", ""))
    name = grid if grid.endswith("_PySME.csv") else f"{element}_Amarsi2020_PySME.csv"
    return (root or ROOT) / "data" / "nlte_grids" / name


def engine_a_provenance(table: Path) -> Path:
    """`X.prov.json` beside the table; Ti's RYA-545 file is named `X.csv.prov.json`."""
    for p in (table.with_suffix(".prov.json"), table.with_name(table.name + ".prov.json")):
        if p.exists():
            return p
    return table.with_suffix(".prov.json")


def is_protected(status) -> bool:
    """A row whose adjudication another ticket owns (never rewritten by an adoption)."""
    s = "" if status is None else str(status).strip()
    return s not in OPEN_STATUS and not s.startswith("adopted_")


def nlte_has_line(table, provenance, species: str, w: float) -> bool:
    """Coverage accounting for one ion; unavailable is not a usable correction."""
    from pipeline.species import parse_ion
    stage = parse_ion(species.split()[-1])
    served = table.loc[table.ion.map(parse_ion) == stage, "wave_A"].to_numpy(float)
    # Historical wavelength-only provenance came from the neutral-only writer.
    unavailable = dict(provenance.get("not_derivable", {})) if stage == 1 else {}
    unavailable.update(provenance.get("not_derivable_by_ion", {}).get(str(stage), {}))
    accounted = np.array([float(k) for k in unavailable])
    return any(len(a) and float(np.min(np.abs(a - w))) < 0.01
               for a in (served, accounted))


def _spec_rows(element: str, *, whole_selection: bool = False) -> list[tuple[dict, dict]]:
    """The declared sets' rows. `whole_selection` drops the build-time wavelength cut: a
    set's line SELECTION is literature membership even where its gf is not adopted
    (Deshmukh's optical lines are used, only their gf differs from Asplund's)."""
    from pipeline import line_sets as ls
    out = []
    for spec in ls.load_sources():
        if spec["element"] != element:
            continue
        s = {k: v for k, v in spec.items() if not (whole_selection and k == "min_wavelength_A")}
        for r in ls._source_rows(s):
            out.append((spec, r))
    return out


def _measure_rew(element: str, ion: str, w: float) -> dict:
    """Depth + reduced EW of the line itself on a reference spectrum (KP molecfit to 13000 A,
    CRIRES+ H beyond): the cull protocol's saturation test."""
    import sys
    sys.path.insert(0, str(ROOT / "scripts"))
    from measure_band_ew import load_window_ex
    hold = (("kpno_solar_atlas", "solar_kpno_molecfit_corrected") if w < 13000
            else ("crires_plus", "solar_crires_plus_h_rya1094"))
    try:
        x = load_window_ex(hold[0], w, 3.0, holding=hold[1])
    except Exception as exc:                                   # noqa: BLE001
        return {"holding": hold[1], "error": f"{type(exc).__name__}: {str(exc)[:80]}"}
    wl, f = np.asarray(x[0], float), np.asarray(x[1], float)
    g = np.isfinite(f)
    wl, f = wl[g], f[g]
    i = int(np.argmin(np.abs(wl - w)))
    depth = float(1 - f[max(0, i - 3):i + 4].min())
    hw = 0.35 * w / 6000 + 0.15
    s = np.abs(wl - w) <= hw
    ew = float(np.trapezoid(np.clip(1 - f[s], 0, None), wl[s])) * 1000
    rew = math.log10(ew / 1000 / w) if ew > 0 else float("nan")
    core = float(wl[max(0, i - 3) + int(np.argmin(f[max(0, i - 3):i + 4]))])
    # Saturated = past the RYA-458 REW ceiling AND deep enough to be on the flat part of the
    # curve of growth. A shallow line cannot be saturated: its window-integrated EW is
    # neighbours' absorption (Si 8435, depth 0.03, read rew -4.76 in a crowded window).
    return {"holding": hold[1], "depth": round(depth, 3), "ew_mA": round(ew, 1),
            "rew": round(rew, 3), "saturated": bool(rew > REW_CEILING and depth >= SAT_MIN_DEPTH),
            "core_dv_kms": round((core - w) / w * 299792.458, 2)}


#: The synthesis line lists by wavelength range (the files derive synthesises with).
SYNTH_LISTS = ((9200.0, ROOT / "data/linelists/ispec_ir_9200_13000/atomic_lines.tsv"),
               (13011.0, ROOT / "data/linelists/ispec_j_13011_13495/atomic_lines.tsv"),   # RYA-734
               (13494.8, ROOT / "data/linelists/ispec_h_15007_17494/atomic_lines.tsv"),
               (19000.0, ROOT / "data/linelists/ispec_k_19452_24846/atomic_lines.tsv"))
_SYN: dict = {}


def _in_synthesis_list(species: str, w: float) -> str | None:
    """Which synthesis list carries this line (None: the synthesis cannot see it either)."""
    path = None
    for lo, f in SYNTH_LISTS:
        if w >= lo:
            path = f
    from config.synth_bands import GAP_BANDS, gap_band_for
    _gap = gap_band_for(species.split()[0], w, w)
    if _gap is not None:
        path = GAP_BANDS[_gap].linelist
    if path is None:
        from config.constants import ISPEC_DIR
        path = ISPEC_DIR / \
            "input/linelists/transitions/GESv6_atom_hfs_iso.420_920nm/atomic_lines.tsv"
    from pipeline.element_overlay import holds as _overlay_holds
    _ov = _overlay_holds(species, w)
    if _ov:
        return _ov
    if not path.exists():
        return None
    if path not in _SYN:
        _SYN[path] = pd.read_csv(path, sep="\t", usecols=["element", "wave_A"], low_memory=False)
    el, ion = species.split()
    tag = f"{el} { {'I': 1, 'II': 2, 'III': 3, 'IV': 4}.get(ion, 0)}"
    if (path, tag) not in _SYN:                  # one species' rows: a set can hold thousands of lines
        _SYN[(path, tag)] = _SYN[path][_SYN[path].element == tag]
    d = _SYN[(path, tag)]
    hit = d[(d.wave_A - w).abs() < 0.02]
    return str(path.relative_to(ROOT)) if len(hit) and path.is_relative_to(ROOT) else (
        str(path) if len(hit) else None)


_FRAME: dict = {}


def _frame_dv(instrument, holding, lo, hi, load_window_ex, canon) -> tuple:
    key = (holding, round(lo), round(hi))
    if key in _FRAME:
        return _FRAME[key]
    fe = canon[(canon.species == "Fe I") & canon.gf_tier.astype(str).str.contains("LAB", na=False)
               & canon.wavelength_air_A.between(lo + 1, hi - 1)].sort_values("log_gf", ascending=False)
    dvs = []
    for w in fe.wavelength_air_A.head(60):
        if len(dvs) >= 20:
            break
        try:
            x = load_window_ex(instrument, float(w), 0.3, holding=holding)
        except Exception:                                      # noqa: BLE001
            continue
        wl, f = np.asarray(x[0], float), np.asarray(x[1], float)
        near = np.isfinite(f) & (np.abs(wl - w) < 0.08)
        if near.sum() < 3 or 1 - np.nanmin(f[near]) < 0.3:
            continue
        dvs.append((wl[near][int(np.nanargmin(f[near]))] - w) / w * 299792.458)
    _FRAME[key] = ((round(float(np.median(dvs)), 2), len(dvs)) if len(dvs) >= 5 else (None, len(dvs)))
    return _FRAME[key]


def literature_sweep_status(litscan: dict | None, ion_bands: list, needs: list) -> dict:
    """RYA-728 (Ryan 2026-11-08: "all lines all grades ... all the literature? For IR? UV? ...
    every element no question"). A litscan's anchor values say nothing about which bands were
    searched, so the sweep is recorded band by band and checked here: every (ion, band) the
    matrix can run needs an entry naming what was searched and what it found, and a band with
    lines but no graded gf also needs a diagnostic (a band is not a gap until it is measured)."""
    entries = {(str(e.get("ion")), str(e.get("band"))): e
               for e in ((litscan or {}).get("literature_sweep") or {}).get("bands") or []}
    no_gf = {(n["species"].split()[-1], n["band"]) for n in needs}
    owed = []
    for ion, band in sorted(ion_bands):
        e = entries.get((ion, band))
        if not e or not e.get("searched") or not e.get("result"):
            owed.append({"ion": ion, "band": band, "why": "no recorded search"})
        elif (ion, band) in no_gf and not e.get("diagnostic"):
            owed.append({"ion": ion, "band": band, "why": "lines but no graded gf: no measured diagnostic"})
    return {"recorded": len(ion_bands) - len(owed), "owed": owed}


def line_inventory(element: str, star_bands: dict, sets: list) -> list:
    """RYA-728: every ion x band, by grade, from the same masks the cells use. Lab-table lines are
    counted too: `lab_unadopted` sits in the list without its lab gf (held or unmatched), and
    `lab_absent` is not in the list at all, so no cell can reach it."""
    from pipeline import run_matrix as rm
    canon = pd.read_csv(ROOT / "data" / "linelists" / "canonical_gf.csv", low_memory=False,
                        usecols=["species", "wavelength_air_A", "excitation_potential_eV", "gf_tier"])
    lab = pd.read_csv(ROOT / "data" / "reference" / "lab_gf_tables" / "lab_gf_lines.csv", low_memory=False)
    out = []
    for (ion, band), ds in sorted(star_bands.items()):
        species = f"{element} {ion}"
        w, masks = rm._canonical_species(element, ion)
        inwin = np.zeros(len(w), dtype=bool)
        lab_w = lab[lab.species == species]
        lab_in = np.zeros(len(lab_w), dtype=bool)
        for d in ds:
            inwin |= np.asarray((w >= d.lo_A) & (w <= d.hi_A))
            lab_in |= lab_w.wavelength_air_A.between(d.lo_A, d.hi_A).values
        n_set = sum(1 for r in sets if r["species"] == species
                    and any(d.lo_A <= float(r["wavelength_A"]) <= d.hi_A for d in ds))
        c = canon[canon.species == species]
        absent, unadopted = [], []
        for r in lab_w[lab_in].itertuples():
            near = c[((c.wavelength_air_A - r.wavelength_air_A).abs() <= LAB_MATCH_A)
                     & ((c.excitation_potential_eV - r.ep_eV).abs() <= 0.02)]
            if near.empty:
                absent.append(float(r.wavelength_air_A))
            elif not near.gf_tier.astype(str).str.contains(f"LAB|{ADOPT_TIER}").any():
                unadopted.append(float(r.wavelength_air_A))
        graded, reference = np.asarray(masks["graded"]), np.asarray(masks["reference"])
        out.append({"ion": ion, "band": band, "in_list": int(inwin.sum()), "set": n_set,
                    "reference": int((inwin & reference).sum()), "codex": int((inwin & graded).sum()),
                    "ungraded": int((inwin & ~graded).sum()), "lab_table": int(lab_in.sum()),
                    "lab_unadopted": sorted(unadopted), "lab_absent": sorted(absent),
                    "holdings": sorted({d.holding for d in ds})})
    return out


def prepare(star: str, element: str) -> dict:
    from pipeline import gf_error_model, line_sets as ls, problem_children as pc
    from pipeline import run_matrix as rm
    from pipeline.gf_grades import is_gf_graded
    canon = pd.read_csv(CANONICAL, low_memory=False)
    sp_all = canon[canon.species.astype(str).str.split().str[0] == element]
    graded = sp_all[is_gf_graded(sp_all)]
    table = pc.line_dispositions()
    _cull = ls.culled_by_star().get(star, {})

    def is_culled(sp: str, w: float) -> bool:
        return any(s == sp and abs(cw - w) < 0.01 for (s, cw) in _cull)
    rep: dict = {"star": star, "element": element, "generated": str(date.today()),
                 "sets": [], "adopt": [], "sigma_only": [], "adopt_conflicts": [],
                 "missing_lines": [], "gf_sources": [],
                 "scoped_readiness": True, "route_requirements": [],
                 "cull_candidates": [], "nlte_missing": [], "holdings": [], "literature": {}}

    # A -- published sets, the authors' gf, the adoption plan
    lit_waves = set()
    for spec, r in _spec_rows(element):
        c = spec["columns"]
        sp = ls._species(spec, r)
        w = float(r[c["wavelength"]])
        mt = spec.get("match") or {}
        if "canonical_id_col" in mt and str(r.get(mt["canonical_id_col"], "")).strip():
            # the set's OWN join (RYA-1169 / RYA-1058), not a wavelength window
            hit = sp_all[sp_all.line_id.astype(str) == str(r[mt["canonical_id_col"]]).strip()]
        else:
            tol = float(mt.get("canonical_tol_A", 0.012))
            hit = sp_all[(sp_all.species == sp) & ((sp_all.wavelength_air_A - w).abs() <= tol)]
        a_gf = float(r[c["loggf"]]) if str(r.get(c["loggf"], "")).strip() not in ("", "nan") else None
        a_sig = (float(r[c["loggf_sigma"]]) if "loggf_sigma" in c
                 and str(r.get(c["loggf_sigma"], "")).strip() not in ("", "nan") else None)
        ep = (float(r[c["ep"]]) if "ep" in c else float(r[c["elow_cm"]]) * ls.EV_PER_CM)
        row = {"set": spec["name"], "species": sp, "wavelength_A": w, "ep_eV": round(ep, 4),
               "solar_literature": bool(spec.get("solar_literature")),
               "authors_loggf": a_gf, "authors_sigma_dex": a_sig,
               "authors_gf_source": (str(r.get(c["gf_source"], "")).strip() or None
                                     if "gf_source" in c else None)}
        if spec.get("solar_literature"):
            lit_waves.add((sp, round(w, 1)))
        if len(hit) != 1:
            row["canonical"] = "MISSING" if len(hit) == 0 else f"AMBIGUOUS ({len(hit)})"
            row["in_synthesis_list"] = _in_synthesis_list(sp, w)
            # RYA-1250: a row the synthesis would RESOLVE to (gf_resolver's own tolerance) is the
            # same physical line. Adding a second row beside it is never read -- the resolver
            # takes the nearest -- so the authors' gf silently never reaches the synthesis.
            from pipeline.gf_resolver import WTOL, EPTOL
            near = sp_all[(sp_all.species == sp) & ((sp_all.wavelength_air_A - w).abs() <= WTOL)
                         & ((sp_all.excitation_potential_eV - ep).abs() <= EPTOL)]
            if len(hit) == 0 and len(near):
                row["canonical"] = f"NEAR {','.join(near.line_id.astype(str))} -- join explicitly"
                row["add_refused"] = ("canonical row within the resolver tolerance; set "
                                      "canonical_line_id instead of adding a duplicate")
            elif len(hit) == 0 and a_gf is not None:
                # Step 6 the orchestrator can take itself: the transition from our solar VALD
                # extract + the authors' gf (pipeline.published_line_add). --apply writes it.
                from pipeline import published_line_add as pla
                try:
                    # A literature line may be measured before its gf uncertainty
                    # is resolved.  Keep the uncertainty gate for grading, but do
                    # not prevent the transition from entering the synthesis list.
                    pl = pla.plan(row, allow_ungraded=True)
                    row["add_plan"] = {k: v for k, v in pl.items() if not k.startswith("_")}
                except pla.LineAddError as exc:
                    row["add_refused"] = str(exc)
            rep["missing_lines"].append(row)
        else:
            h = hit.iloc[0]
            row.update(canonical_wavelength_A=float(h.wavelength_air_A),
                       canonical_loggf=float(h.log_gf), canonical_tier=str(h.gf_tier),
                       canonical_sigma=(None if pd.isna(h.gf_sigma_dex) else float(h.gf_sigma_dex)),
                       d_loggf=(None if a_gf is None else round(a_gf - float(h.log_gf), 3)))
            status = "" if pd.isna(h.get("adjudication_status")) else str(h.adjudication_status)
            moves = a_gf is not None and abs(a_gf - float(h.log_gf)) > SIGMA_ONLY_DEX
            if (spec.get("solar_literature") and a_gf is not None and a_sig is not None
                    and (moves or row["canonical_sigma"] != a_sig)):
                entry = {**row, "line_id": str(h.line_id), "adjudication_status": status}
                rep["adopt" if moves and not is_protected(status) else
                    "adopt_conflicts" if moves else "sigma_only"].append(entry)
        rep["sets"].append(row)

    for spec, r in _spec_rows(element, whole_selection=True):
        if spec.get("solar_literature"):
            lit_waves.add((ls._species(spec, r), round(float(r[spec["columns"]["wavelength"]]), 1)))

    # B -- gf sources of graded lines, classified?
    model = gf_error_model.load()
    tags = pd.Series([gf_error_model.source_key(t, s, g) for t, s, g in zip(
        graded.lab_source_tag.fillna("").astype(str), graded.loggf_reference.fillna("").astype(str),
        graded.nist_grade.fillna("").astype(str))], dtype=str)
    for t, n in tags.value_counts().items():
        rep["gf_sources"].append({"lab_source_tag": t or "(none: NIST grade / stored sigma)",
                                  "n_graded_lines": int(n), "classified": t in model})
    for sname in sorted({a["set"] for a in rep["adopt"]}):
        rep["gf_sources"].append({"lab_source_tag": f"{sname} (to be adopted)",
                                  "n_graded_lines": sum(a["set"] == sname for a in rep["adopt"]),
                                  "classified": sname in model})

    # C -- cull candidates: graded, not yet culled, saturated on the reference spectrum, and
    #      not a line the solar literature measured the Sun on
    for _, g in graded.iterrows():
        sp, w = str(g.species), float(g.wavelength_air_A)
        if is_culled(sp, w):
            continue
        disposition = pc.disposition_for_line(element, sp.split()[1], w, table=table)
        if disposition and disposition['required_treatment'] == 'synthesis':
            rep['route_requirements'].append({'species': sp, 'wavelength_A': w,
                                               'required_treatment': 'synthesis'})
            continue
        m = _measure_rew(element, sp.split()[1], w)
        if m.get("saturated") and (sp, round(w, 1)) not in lit_waves:
            rep["cull_candidates"].append({"species": sp, "wavelength_A": w,
                                           "problem_class": "SATURATION_COG", **m})

    # D -- NLTE coverage of the graded, un-culled lines
    nlte = engine_a_table(element)
    # matched within 0.01 A, never by rounded-key equality: 15431.6502 -> 15431.7 while the
    # table's 15431.65 -> 15431.6, so a present line read as missing
    table = pd.read_csv(nlte) if nlte.exists() else pd.DataFrame(columns=["ion", "wave_A"])
    provenance_path = engine_a_provenance(nlte)
    provenance = json.loads(provenance_path.read_text()) if provenance_path.exists() else {}

    # Only lines some cell can measure: a line between the instruments' bands (Si has ~100 at
    # 13000-15000 and 17500-19400 A) has no cell, and an NLTE row for it is wasted compute.
    windows = sorted({(d.lo_A, d.hi_A) for d in rm.expand(star, element, engines=["ts-lte"],
                                                          methods=["synthesis"], pools=["codex"])})
    from pipeline import solar_nlte_tables           # one read per species, not one per line
    _cited = {sp: solar_nlte_tables.deltas(element, sp.split()[1], sorted(set(map(float, q))), "1D", star=star)
              for sp, q in graded.groupby(graded.species.astype(str)).wavelength_air_A}
    for _, g in graded.iterrows():
        sp, w = str(g.species), float(g.wavelength_air_A)
        if not any(lo <= w <= hi for lo, hi in windows):
            continue
        cited = w in _cited[sp]
        if not is_culled(sp, w) and not cited and not nlte_has_line(table, provenance, sp, w):
            rep["nlte_missing"].append({"species": sp, "wavelength_A": w})
    rep["nlte_table"] = str(nlte.relative_to(ROOT)) if nlte.exists() else None
    try:
        from pipeline.gerber_nlte import staged_unregistered
        rep["gerber_unregistered"] = staged_unregistered(element)
    except Exception:                                                   # noqa: BLE001
        rep["gerber_unregistered"] = []

    # E -- every corrected holding serves its window's graded lines, at rest
    import sys
    sys.path.insert(0, str(ROOT / "scripts"))
    from measure_band_ew import load_window_ex
    seen = set()
    for d in rm.expand(star, element, engines=["ts-lte"], methods=["synthesis"], pools=["codex"]):
        key = (d.holding, d.instrument, d.lo_A, d.hi_A)
        if key in seen:
            continue
        seen.add(key)
        inwin = graded[(graded.wavelength_air_A >= d.lo_A) & (graded.wavelength_air_A <= d.hi_A)]
        res = {"holding": d.holding, "band": d.band, "lo_A": d.lo_A, "hi_A": d.hi_A,
               "graded_lines": len(inwin), "served": 0, "tested": 0, "off_rest": [],
               "not_served": []}
        for _, g in inwin.head(5).iterrows():
            w = float(g.wavelength_air_A)
            res["tested"] += 1
            try:
                x = load_window_ex(d.instrument, w, 0.6, holding=d.holding)
            except Exception as exc:                           # noqa: BLE001
                res["not_served"].append({"wavelength_A": w,
                                          "why": f"{type(exc).__name__}: {str(exc)[:90]}"})
                continue
            wl, f = np.asarray(x[0], float), np.asarray(x[1], float)
            ok = np.isfinite(f)
            if ok.sum() < 10:
                res["not_served"].append({"wavelength_A": w, "why": "fewer than 10 finite pixels"})
                continue
            res["served"] += 1
            # The line's OWN core: within 3x the rest tolerance of the line, never the deepest
            # pixel of the whole window (that is a neighbour's -- 6696.185 sits beside the much
            # stronger 6696.023). A line too weak to locate is not tested for frame.
            near = ok & (np.abs(wl - w) <= w * REST_TOL_KMS / 299792.458 + 0.02)
            if near.sum() < 3 or (1 - np.nanmin(f[near])) < 0.03:
                continue
            core = float(wl[near][int(np.nanargmin(f[near]))])
            dv = (core - w) / w * 299792.458
            res.setdefault("dv_kms", []).append(round(dv, 2))
            if abs(dv) > REST_TOL_KMS:
                res["off_rest"].append({"wavelength_A": w, "dv_kms": round(dv, 1)})
        # The FRAME is the spectrum's, not the element's: measured on the holding's strongest
        # Fe I laboratory lines in the window (up to 20, depth >= 0.3). On 3 weak Si lines IAG
        # Reiners 2016 read -3.2 km/s; on 60 strong Fe I lines it reads +0.46, the same as
        # Kurucz 2005 (+0.38). Fewer than 5 measurable lines -> frame undetermined (a note).
        fdv = _frame_dv(d.instrument, d.holding, d.lo_A, d.hi_A, load_window_ex, canon)
        res["frame_median_dv_kms"], res["frame_n_lines"] = fdv
        res["frame_ok"] = fdv[0] is None or abs(fdv[0]) <= REST_TOL_KMS
        # A holding is broken when it serves NOTHING it should, or serves lines off rest. A
        # single line in a coverage gap (KP 1984 has none at 11253 A) is a coverage note.
        # Blocking = the holding serves lines OFF its frame. A graded line that falls in a
        # coverage gap (11253.189 A in KP 1984 and CRIRES+ J alike) is a coverage note: that
        # cell simply has nothing to measure, which the coverage report records.
        res["ok"] = res["frame_ok"]
        rep["holdings"].append(res)

    # F -- literature
    lit = ROOT / "data" / "reference" / "litscan" / f"{element}.yaml"
    bib = {r["key"] for r in csv.DictReader((ROOT / "data/refs/bibliography.csv").open())}
    keys = {spec["bib"] for spec in ls.load_sources() if spec["element"] == element}
    rep["literature"] = {"litscan": lit.exists(), "set_bib_keys": sorted(keys),
                         "missing_bib_keys": sorted(keys - bib)}
    # F2 -- literature NEEDS (RYA-1237's input, not its register): a band some holding serves
    # where the element has lines but none carries a published gf uncertainty, so no Codex
    # pool can exist until a source is found. Non-blocking: the band is HELD at step 7.
    # Judged over the UNION of the band's holding windows: one narrow holding without graded
    # lines is not a need when another holding's window in the same band has them.
    bands: dict = {}
    for d in rm.expand(star, element, engines=["ts-lte"], methods=["synthesis"], pools=["codex"]):
        bands.setdefault((d.ion, d.band), []).append(d)
    need = {}
    for (ion, band), ds in bands.items():
        w, masks = rm._canonical_species(element, ion)
        inwin = np.zeros(len(w), dtype=bool)
        for d in ds:
            inwin |= np.asarray((w >= d.lo_A) & (w <= d.hi_A))
        if inwin.any() and not (inwin & np.asarray(masks["graded"])).any():
            need[(ion, band)] = {"species": f"{element} {ion}", "band": band,
                                 "n_lines": int(inwin.sum()),
                                 "holdings": [d.holding for d in ds]}
    rep["literature_needs"] = [
        {**v, "holdings": sorted(set(v["holdings"])), "scientific_role": "lab_gf",
         "why_needed": (f"{v['n_lines']} {v['species']} lines in the {v['band']} band, none with a "
                        f"published gf uncertainty: no Codex/Deep pool until a lab or "
                        f"error-stated gf source is found (RYA-1237 register input)")}
        for v in need.values()]

    # F3 + I -- RYA-728: the per-band literature sweep (owed cells are held) and the inventory
    _litscan = yaml.safe_load(lit.read_text()) if lit.exists() else None
    rep["literature_sweep"] = literature_sweep_status(_litscan, list(bands), rep["literature_needs"])
    rep["line_inventory"] = line_inventory(element, bands, rep["sets"])

    # READY blocks on what would make a measurement WRONG -- an un-adopted published gf, a
    # solar-literature line missing from canonical_gf, a holding
    # whose frame is off, missing literature -- and on what would make it STALE the moment it
    # finished: an NLTE table missing graded lines. NLTE coverage is per-line, however, and
    # must not suppress the initial reference/LTE measurements for every other line. Missing
    # entries remain visible in the report and the product engine marks those 3D-NLTE values
    # unavailable until a cited Bergemann/Amarsi grid is extended. Unclassified gf sources
    # (budget says UNREVIEWED) stay a NOTE.
    rep["blocking"] = {
        "nlte_missing": 0,
        "adopt": len(rep["adopt"]),
        # RYA-1251: saturated non-literature lines are measured and reported, never a hold
        "cull_candidates": 0,
        "missing_solar_literature_lines": sum(1 for m in rep["missing_lines"] if m["solar_literature"]),
        "holdings_frame": sum(1 for h in rep["holdings"] if not h["ok"]),
        "literature": int(not rep["literature"]["litscan"]) + len(rep["literature"]["missing_bib_keys"]),
        "literature_sweep": len(rep["literature_sweep"]["owed"])}
    # The rule-applied plan (RULE_KINDS) is pending work for `resolve()`, not a human
    # decision; `ready` stays strict -- nothing pending at all -- so a caller that measures
    # without resolving first is still held per cell (run_matrix.preparation_hold_for_cell).
    rep["pending_rule_plan"] = {
        "adopt": len(rep["adopt"]), "sigma_only": len(rep["sigma_only"]),
        "add_lines": sum(1 for m in rep["missing_lines"]
                         if m.get("add_plan") and not m["add_plan"]["clashes"])}
    rep["ready"] = not any(rep["blocking"].values()) and not rep["sigma_only"]
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / f"{star}_{element}.json").write_text(json.dumps(rep, indent=1, default=str) + "\n")
    (OUT / f"{star}_{element}.md").write_text(render(rep) + "\n")
    return rep


def render(rep: dict) -> str:
    L = [f"PREPARE {rep['star']} {rep['element']}  -> "
         + ("READY to measure" if rep["ready"] else
            "NOT READY -- blocking: " + ", ".join(f"{k} {v}" for k, v in rep["blocking"].items() if v))]
    lit = rep["literature"]
    L.append(f"  F literature: litscan {'yes' if lit['litscan'] else 'MISSING'}; "
             f"set bibliography keys {lit['set_bib_keys']}"
             + (f"; MISSING {lit['missing_bib_keys']}" if lit["missing_bib_keys"] else ""))
    _sw = rep.get("literature_sweep") or {"recorded": 0, "owed": []}
    L.append(f"  F3 literature sweep: {_sw['recorded']} ion x band recorded, {len(_sw['owed'])} owed "
             f"(owed cells are HELD until the search is recorded in the litscan)")
    for o in _sw["owed"]:
        L.append(f"      OWED {rep['element']} {o['ion']} {o['band']}: {o['why']}")
    L.append("  I line inventory (in list / set / reference / codex / ungraded / lab table):")
    for r in rep.get("line_inventory") or []:
        L.append(f"      {rep['element']} {r['ion']:<3} {r['band']:<12} {r['in_list']:>5} / {r['set']:>3} / "
                 f"{r['reference']:>4} / {r['codex']:>4} / {r['ungraded']:>5} / {r['lab_table']:>4}"
                 + (f"  lab not adopted {r['lab_unadopted']}" if r["lab_unadopted"] else "")
                 + (f"  lab ABSENT from list {r['lab_absent']}" if r["lab_absent"] else ""))
    L.append(f"  A published sets: {len(rep['sets'])} lines; adopt authors' gf on "
             f"{len(rep['adopt'])}; sigma only {len(rep.get('sigma_only', []))}; prior-adjudication "
             f"conflicts {len(rep.get('adopt_conflicts', []))}; missing from canonical_gf: "
             f"{len(rep['missing_lines'])}")
    for a in rep["adopt"]:
        L.append(f"      adopt {a['set']} {a['species']} {a['wavelength_A']}: canonical "
                 f"{a['canonical_loggf']} -> authors {a['authors_loggf']} +/- {a['authors_sigma_dex']}"
                 f"  (d {a['d_loggf']:+.3f})")
    for a in rep["sigma_only"]:
        L.append(f"      sigma {a['set']} {a['species']} {a['wavelength_A']}: gf {a['canonical_loggf']} "
                 f"is the authors'; attach their +/- {a['authors_sigma_dex']} (sigma only)")
    for a in rep["adopt_conflicts"]:
        L.append(f"      CONFLICT {a['set']} {a['species']} {a['wavelength_A']}: canonical "
                 f"{a['canonical_loggf']} ({a['adjudication_status']}) vs authors {a['authors_loggf']} "
                 f"(d {a['d_loggf']:+.3f}) -- prior adjudication kept; review item, not blocking")
    for m in rep["missing_lines"]:
        pl = m.get("add_plan")
        L.append(f"      MISSING {m['set']} {m['species']} {m['wavelength_A']}: {m['canonical']} in "
                 f"canonical_gf; "
                 + (f"in {m['in_synthesis_list']} -> add its canonical_gf row (gf provenance)"
                    if m.get("in_synthesis_list") else
                    f"--apply ADDS it: {pl['n_components']} components from {pl['extract']} "
                    f"(centroid {pl['centroid_A']}, VALD total {pl['vald_total_loggf']}) into "
                    f"{pl['synthesis_list']}, canonical row at the authors' {pl['authors_loggf']} "
                    f"+/- {pl['authors_sigma_dex']}" if pl and not pl["clashes"] else
                    f"CANNOT be added automatically: "
                    f"{m.get('add_refused') or 'would move ' + ', '.join((pl or {}).get('clashes', [])[:5])}"))
    for s in rep["gf_sources"]:
        L.append(f"  B gf source {s['lab_source_tag']}: {s['n_graded_lines']} graded lines, "
                 f"{'classified' if s['classified'] else 'NOT in gf_error_model (UNREVIEWED)'}")
    for n in rep.get("literature_needs", []):
        L.append(f"  F2 literature need: {n['why_needed']} [{', '.join(n['holdings'])}]")
    L.append(f"  C saturated, not a solar-literature line (measured, reported, NOT culled): {len(rep['cull_candidates'])}")
    for c in rep["cull_candidates"]:
        L.append(f"      {c['species']} {c['wavelength_A']}: rew {c.get('rew')} depth {c.get('depth')}")
    _table = rep["nlte_table"] or f"a PySME table (none exists for {rep['element']})"
    L.append(f"  D NLTE: {len(rep['nlte_missing'])} graded line(s) not in {_table}"
             + (f" -> on Sirius: scripts/extend_nlte_grid.py --element {rep['element']} --write"
                if rep["nlte_missing"] and rep.get("nlte_table") else ""))
    if rep.get("gerber_unregistered"):
        L.append(f"  G WIRING GAP: Gerber deck(s) {', '.join(rep['gerber_unregistered'])} STAGED on this "
                 f"host but NOT in gerber_nlte.DECKS: every such cell will be HELD. Register, label, gate.")
    bad = [h for h in rep["holdings"] if not h["ok"]]
    L.append(f"  E holdings: {len(rep['holdings'])} windows; {len(bad)} not serving / frame off rest")
    for h in bad:
        L.append(f"      {h['holding']} {h['band']}: served {h['served']}/{h['tested']}, "
                 f"frame {h.get('frame_median_dv_kms')} km/s on {h.get('frame_n_lines')} Fe I lines"
                 + (f"; lines off rest {h['off_rest']}" if h["off_rest"] else "")
                 + (f"; NOT served {h['not_served']}" if h["not_served"] else ""))
    return "\n".join(L)


def adopted_reference(row: dict, cite: dict) -> str:
    """'<set citation> (gf: <the per-line source the authors name>)'."""
    base = cite.get(row["set"], {}).get("citation", row["set"])
    return base + (f" (gf: {row['authors_gf_source']})" if row.get("authors_gf_source") else "")


def apply(star: str, element: str, rep: dict, *, cull: bool = False) -> dict:
    """Write the reviewed plan: adoptions into canonical_gf, missing published lines added
    (synthesis list + canonical row, pipeline.published_line_add). Culls into problem_children
    ONLY with `cull=True` (a human's `--cull`); the run never culls (RYA-1251)."""
    from pipeline import line_sets as ls
    done = {"adopted": 0, "sigma_only": 0, "culled": 0, "added": 0}
    if rep["adopt"] or rep.get("sigma_only"):
        # Preserve untouched atomic inputs byte-for-byte at field level. Numeric
        # inference rounds unrelated high-precision wavelengths on a full rewrite.
        cg = pd.read_csv(CANONICAL, dtype=str, keep_default_na=False)
        audit = []
        cite = {s["name"]: s for s in ls.load_sources()}
        for a in rep.get("sigma_only", []):
            i = cg.index[cg.line_id.astype(str) == a["line_id"]]
            if len(i) != 1:
                continue
            i = i[0]
            audit.append({"line_id": a["line_id"], "species": a["species"],
                          "wavelength_A": a["canonical_wavelength_A"], "old_loggf": cg.at[i, "log_gf"],
                          "old_tier": cg.at[i, "gf_tier"],
                          "old_reference": cg.at[i, "loggf_reference"], "new_loggf": cg.at[i, "log_gf"],
                          "new_sigma_dex": a["authors_sigma_dex"], "set": a["set"],
                          "action": "sigma_only"})
            # gf, tier, reference and adjudication_status stay exactly as they are
            cg.at[i, "gf_sigma_dex"] = str(a["authors_sigma_dex"])
            done["sigma_only"] += 1
        for a in rep["adopt"]:
            i = cg.index[cg.line_id.astype(str) == a["line_id"]]
            if len(i) != 1 or is_protected(cg.at[i[0], "adjudication_status"]
                                           if "adjudication_status" in cg else ""):
                continue
            i = i[0]
            audit.append({"line_id": a["line_id"], "species": a["species"],
                          "wavelength_A": a["canonical_wavelength_A"], "old_loggf": cg.at[i, "log_gf"],
                          "old_tier": cg.at[i, "gf_tier"],
                          "old_reference": cg.at[i, "loggf_reference"], "new_loggf": a["authors_loggf"],
                          "new_sigma_dex": a["authors_sigma_dex"], "set": a["set"],
                          "action": "adopt"})
            cg.at[i, "log_gf"] = str(a["authors_loggf"])
            cg.at[i, "gf_sigma_dex"] = str(a["authors_sigma_dex"])
            # The row now carries the AUTHORS' gf: its reference must say so (the old
            # value's reference stays in the adoption audit CSV).
            cg.at[i, "loggf_reference"] = adopted_reference(a, cite)
            cg.at[i, "gf_source_doi"] = cite.get(a["set"], {}).get("doi")
            cg.at[i, "gf_tier"] = ADOPT_TIER
            cg.at[i, "lab_source_tag"] = a["set"]
            cg.at[i, "adjudication_status"] = f"adopted_rya1233_{a['set'].lower()}"
            done["adopted"] += 1
        cg.to_csv(CANONICAL, index=False)
        ad = ROOT / "data" / "audit" / "orchestrator_prepare" / f"{star}_{element}_adoption.csv"
        ad.parent.mkdir(parents=True, exist_ok=True)
        old = pd.read_csv(ad, dtype=str) if ad.exists() else pd.DataFrame()
        pd.concat([old, pd.DataFrame(audit).astype(str)]).to_csv(ad, index=False)
    plans = [m for m in rep["missing_lines"] if m.get("add_plan") and not m["add_plan"]["clashes"]]
    if plans:
        from pipeline import published_line_add as pla
        cite = {s["name"]: s for s in ls.load_sources()}
        # Re-plan from the extract (the report is JSON; the components are not stored in it).
        # Preparation may add a literature transition to the synthesis list before
        # its gf uncertainty has been resolved.  Grading remains gated downstream.
        written = pla.apply([pla.plan(m, allow_ungraded=True) for m in plans], citation=cite)
        ad = ROOT / "data" / "audit" / "orchestrator_prepare" / f"{star}_{element}_added_lines.json"
        ad.parent.mkdir(parents=True, exist_ok=True)
        ad.write_text(json.dumps(written, indent=1, default=str) + "\n")
        done["added"] = len(written)
    if cull and rep["cull_candidates"]:
        b = REGISTRY_PC.read_bytes()
        s = io.StringIO()
        w = csv.writer(s, lineterminator="\r\n")
        for c in rep["cull_candidates"]:
            w.writerow([c["species"], f"{c['wavelength_A']:.3f}", c["problem_class"], "exclude",
                        STAR_NAME.get(star, star), "Teff↓ logg↑", "high", "1233,458", "active",
                        "curated",
                        f"Saturated: reduced EW log(W/lambda) = {c.get('rew')} > the RYA-458 ceiling "
                        f"{REW_CEILING} ({c.get('holding')}, depth {c.get('depth')}); not a line any "
                        f"declared solar-literature set measured the Sun on. Culled for this star by "
                        f"a human decision (element_prepare --apply --cull); kept in every line list."])
            done["culled"] += 1
        REGISTRY_PC.write_bytes(b + s.getvalue().encode())
        # The appendix's list of lines a human culled (one row per line, per decision).
        cl = ROOT / "data" / "audit" / "orchestrator_prepare" / f"{star}_{element}_culls.csv"
        cl.parent.mkdir(parents=True, exist_ok=True)
        new = pd.DataFrame([{"species": c["species"], "wavelength_A": c["wavelength_A"],
                             "rew": c.get("rew"), "depth": c.get("depth"),
                             "holding": c.get("holding"), "reason": "saturated, not a solar-literature line",
                             "culled_on": rep.get("generated")} for c in rep["cull_candidates"]])
        old = pd.read_csv(cl) if cl.exists() else pd.DataFrame()
        pd.concat([old, new]).to_csv(cl, index=False)
    ls.build(element, quiet=True)
    return done


def has_published_feed(star: str, element: str) -> bool:
    """True once the element has a published feed: its plan is then a human decision."""
    return (ROOT / "data" / "products" / star / f"{element}.json").exists()


def resolve(star: str, element: str, *, apply_plan: bool = True) -> tuple[dict, dict]:
    """Prepare, apply the rule plan when anything is pending, prepare again.

    The run's front step (RYA-1251): it replaces the `--prepare` -> read -> `--apply` hand
    loop for an element that has not been published. Returns (report, what was applied).
    What still blocks afterwards (a literature line with no add plan, a holding off its
    frame, missing literature) is a real hold and stays one.
    """
    rep = prepare(star, element)
    pending = any(rep.get("pending_rule_plan", {}).values())
    if not (apply_plan and pending) or has_published_feed(star, element):
        return rep, {}
    done = apply(star, element, rep)
    return prepare(star, element), done
