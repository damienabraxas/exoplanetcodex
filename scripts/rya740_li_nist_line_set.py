#!/usr/bin/env python3
"""RYA-740 -- every graded NIST Li I line becomes a measurable cell: the LI_NIST_ALL line set.

WHY. Li had one measured line (6707). Every other band was HELD on "canonical_gf holds no Li I
line in this window" (near-UV, NIR, H, K) or on an empty graded pool (6103, 8126: the graded
selector takes only lines that appear as FEATURES in the measured solar catalogue, so a line
too weak to be a feature can never be measured, and never be shown to be absent). A line that
was never put to the spectrum has not been shown undetectable; it has been assumed so
(feedback: an absence is a hypothesis). This script puts every graded NIST Li I transition the
ORCH can synthesise into a registered line set, so the set pools run on every holding that
covers them, and the detection gate (constraint_gate.detection_verdict, RYA-740) decides,
on the real pixels, detection or a 3-sigma upper limit.

SOURCE. data/linelists/primary_gf/nist_asd_Li_I_3000_25000.tsv (NIST ASD pull, RYA-1268).
Our solar VALD3 Extract Stellar deliveries carry ONLY the 6707 doublet for Li (every other
Li I line is under VALD's own central-depth cutoff for the Sun -- itself recorded as evidence),
so the transitions come from NIST, not VALD:
  * wavelength: the Ritz value from NIST's level energies (vacuum, 1e8/dE), converted to air
    (pipeline.wavelength_util.vac_to_air). The tabulated IR wavelengths are printed to
    0.1-1 A (12782.0, 17552.0, 18697.0), too coarse to centre a fit window.
  * J: lower from g_i; upper from A_ki = 6.670e15 g_i f_ik / (g_k lambda^2).
  * log gf, NIST accuracy grade -> sigma_dex = log10(1 + acc%/100).
  * damping: none in NIST -> radiative 0 (Turbospectrum default), Unsold vdW x 2.5
    (published_line_add.apply, the GESv6 factor). Adequate for lines predicted <= 0.1 mA.
One canonical row per synthesis cluster (components within gf_resolver.HFS_GAP), the
cluster's total gf, as published_line_add requires.

WHERE THE LINES GO.
  >= 9200 A   the IR/H/K synthesis lists (element_prepare.SYNTH_LISTS), ELEMENT-SCOPED
              (RYA-728) so no other element's cell identity moves; canonical rows appended.
  3780-9200   iSpec's GES list (outside the repo). Lines GES already carries (4602, 6103,
              6873, 8126, ...) join the set through their existing canonical rows; lines it
              lacks are reported, not silently skipped.
  < 3780      the near-UV list is a BUILD artifact (not in the repo): reported.
Clashes with another element's pool line are ACCEPTED and recorded: a Li line predicted at
<= 0.02 mA (data/audit/rya740/li_line_strengths.csv) cannot move another element's fit.

Usage:  python scripts/rya740_li_nist_line_set.py            # plan only
        python scripts/rya740_li_nist_line_set.py --write    # write lists, canonical, set
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

NIST = ROOT / "data/linelists/primary_gf/nist_asd_Li_I_3000_25000.tsv"
SET = "LI_NIST_ALL"
SET_CSV = ROOT / "data/reference/line_sets/li_nist_all_LiI.csv"
SET_GRADED = ROOT / "data/reference/line_sets/li_nist_all_LiI_graded.csv"
REGISTRY = ROOT / "data/reference/line_sets/REGISTRY.csv"
AUDIT = ROOT / "data/audit/orchestrator_prepare/solar_Li_added_lines.json"
EXTRACT = "NIST ASD Li I (data/linelists/primary_gf/nist_asd_Li_I_3000_25000.tsv)"
SOURCE = ("NIST ASD Li I, every graded transition 3000-25000 A; set selected by the Codex "
          "(RYA-740) to put every Li line to the spectrum")
CITE = {SET: {"doi": "10.18434/T4W30F", "citation": "NIST ASD (Kramida et al.), Li I"}}
EV_PER_CM = 1.0 / 8065.543937
GES_LO, IR_LO = 3780.0, 9200.0
RESONANCE_EXCLUDED = (6707.0, 6709.0)    # LI_AGSS21 owns the resonance doublet


def nist_components() -> list[dict]:
    from pipeline.wavelength_util import vac_to_air
    out = []
    with open(NIST, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if not r["log_gf"] or not r["nist_grade"]:
                continue
            lo_ev, hi_ev = [float(x) for x in r["ei_ek_raw"].replace("-", " ").split()[:2]]
            sig_vac = (hi_ev - lo_ev) / EV_PER_CM                # cm^-1
            w_vac = 1e8 / sig_vac
            w_air = float(vac_to_air(np.array([w_vac]))[0])
            gi, fik, aki = float(r["gi"]), float(r["fik"]), float(r["aki_s-1"])
            gk = 6.670e15 * gi * fik / (w_vac ** 2 * aki)
            acc = float(r["nist_acc_pct"]) if r["nist_acc_pct"] else np.nan
            out.append(dict(w=w_air, w_tab=float(r["wavelength_A"]), gf=float(r["log_gf"]),
                            ep=lo_ev, eu=hi_ev, j_low=(gi - 1) / 2, j_up=round((gk - 1) / 2 * 2) / 2,
                            grade=r["nist_grade"], acc=acc, ref=r["ref_transition_probability"]))
    return sorted(out, key=lambda c: c["w"])


def clusters(comps: list[dict]) -> list[list[dict]]:
    """Components of one multiplet (same lower and upper energy, to 0.01 eV) within HFS_GAP."""
    from pipeline.gf_resolver import HFS_GAP
    by_mult: dict = {}
    for c in comps:
        by_mult.setdefault((round(c["ep"], 2), round(c["eu"], 2)), []).append(c)
    out = []
    for mult in by_mult.values():
        mult = sorted(mult, key=lambda c: c["w"])
        cur = [mult[0]]
        for c in mult[1:]:
            if c["w"] - cur[-1]["w"] <= HFS_GAP:
                cur.append(c)
            else:
                out.append(cur)
                cur = [c]
        out.append(cur)
    return sorted(out, key=lambda g: g[0]["w"])


def vald_record(c: dict) -> dict:
    """The record shape nearuv_linelist.to_ispec_array reads."""
    return {"element": "Li", "ion": "I", "wavelength": c["w"], "log_gf": c["gf"],
            "e_low_eV": c["ep"], "e_up_eV": c["eu"], "j_low": c["j_low"], "j_up": c["j_up"],
            "lande_lower": 99.0, "lande_upper": 99.0, "damping_rad": 0.0,
            "damping_stark": 0.0, "damping_vdW": 0.0, "central_depth": 0.0}


def main() -> int:
    from pipeline import published_line_add as pla
    from pipeline.element_prepare import SYNTH_LISTS
    canon = pd.read_csv(pla.CANONICAL, low_memory=False)
    li = canon[canon.species == "Li I"]
    plans, set_rows, report = [], [], {"in_ges_existing": [], "not_synthesisable": [],
                                       "added": [], "accepted_clash": []}
    for g in clusters(nist_components()):
        wl = np.array([c["w"] for c in g])
        gf = np.array([c["gf"] for c in g])
        tot = float(np.log10(np.sum(10 ** gf)))
        cen = float(np.sum(wl * 10 ** gf) / np.sum(10 ** gf))
        if RESONANCE_EXCLUDED[0] <= cen <= RESONANCE_EXCLUDED[1]:
            continue
        acc = np.nanmax([c["acc"] for c in g])
        sig = round(float(np.log10(1 + acc / 100.0)), 4) if np.isfinite(acc) else None
        grade = "/".join(sorted({c["grade"] for c in g}))
        hit = li[(li.wavelength_air_A - cen).abs() <= 0.15]
        base = dict(cen=round(cen, 3), ep=round(g[0]["ep"], 4), loggf=round(tot, 3),
                    grade=grade, sigma_dex=sig, n=len(g))
        if len(hit):
            h = hit.iloc[(hit.wavelength_air_A - cen).abs().argsort()[:1]].iloc[0]
            set_rows.append(dict(w=float(h.wavelength_air_A), ep=float(h.excitation_potential_eV),
                                 gf=float(h.log_gf), grade=grade))
            report["in_ges_existing"].append({**base, "canonical": str(h.line_id),
                                              "canonical_wavelength_A": float(h.wavelength_air_A)})
            continue
        if cen < IR_LO:
            report["not_synthesisable"].append({**base, "why": (
                "near-UV list is a build artifact outside the repo" if cen < GES_LO else
                "iSpec GES list (outside the repo) lacks it")})
            continue
        if pla._band_of(cen) is None:
            report["not_synthesisable"].append({**base, "why": (
                "between declared synthesis bands (telluric gap: 13000-15007, 17494-19452 A); "
                "no holding has a cell there")})
            continue
        lst = None
        for lo, f in SYNTH_LISTS:
            if cen >= lo:
                lst = f
        comps = [vald_record(c) for c in g]
        plan = {"species": "Li I", "wavelength_A": round(cen, 3), "ep_eV": g[0]["ep"],
                "set": SET, "authors_loggf": round(tot, 3), "authors_sigma_dex": sig,
                "authors_gf_source": f"NIST ASD {grade}", "extract": EXTRACT,
                "n_components": len(g), "centroid_A": round(cen, 4),
                "vald_total_loggf": round(tot, 3),
                "synthesis_list": str(Path(lst).relative_to(ROOT)), "synthesis_existing": False,
                "clashes": pla.clashes("Li", list(wl)), "_components": comps}
        plans.append(plan)
        set_rows.append(dict(w=round(cen, 3), ep=round(g[0]["ep"], 4), gf=round(tot, 3),
                             grade=grade))
        if plan["clashes"]:
            report["accepted_clash"].append({"wavelength_A": plan["wavelength_A"],
                                             "clashes": plan["clashes"]})
    for p in plans:
        print(f"  ADD {p['wavelength_A']:10.3f}  EP {p['ep_eV']:.3f}  gf {p['authors_loggf']:+.3f}"
              f"  n={p['n_components']}  {Path(p['synthesis_list']).parent.name}"
              f"  clashes {len(p['clashes'])}")
    for r in report["in_ges_existing"]:
        print(f"  HAVE {r['cen']:10.3f}  -> {r['canonical']} {r['canonical_wavelength_A']}")
    for r in report["not_synthesisable"]:
        print(f"  SKIP {r['cen']:10.3f}  {r['why']}")
    if "--write" not in sys.argv:
        return 0

    written = pla.apply(plans, citation=CITE, tier="NIST-C+", status="nist_rya740_set",
                        element_scoped=True, at_centroid=True,
                        accept_clash=tuple(p["wavelength_A"] for p in plans))
    report["added"] = written
    cols = ["line_set", "species", "wavelength_air_A", "wavelength_published_A", "ep_eV",
            "loggf_published", "band_published", "match_tol_A", "source", "doi", "gf_graded",
            "culled_in"]
    from config.synth_bands import SYNTH_BANDS
    rows = []
    for r in sorted(set_rows, key=lambda x: x["w"]):
        b = next((k for k, v in SYNTH_BANDS.items() if v.lo_A <= r["w"] < v.hi_A), "")
        rows.append([SET, "Li I", r["w"], r["w"], r["ep"], r["gf"], b,
                     0.01, SOURCE, CITE[SET]["doi"], True, ""])
    pd.DataFrame(rows, columns=cols).to_csv(SET_CSV, index=False)
    pd.DataFrame(rows, columns=cols).to_csv(SET_GRADED, index=False)
    reg = REGISTRY.read_text().splitlines()
    reg = [l for l in reg if not l.startswith(f"Li,I,{SET},")]
    lo, hi = min(r["w"] for r in set_rows), max(r["w"] for r in set_rows)
    reg.append(",".join([
        "Li", "I", SET, str(SET_CSV.relative_to(ROOT)), str(len(rows)),
        str(SET_GRADED.relative_to(ROOT)), str(len(rows)), "0", f"{lo:.3f}", f"{hi:.3f}",
        "nist_asd", CITE[SET]["doi"], f'"{SOURCE}"',
        '"NIST ASD log gf and accuracy grade (Ritz wavelengths from level energies)"',
        "False", "RYA-740"]))
    REGISTRY.write_text("\n".join(reg) + "\n")
    AUDIT.parent.mkdir(parents=True, exist_ok=True)
    AUDIT.write_text(json.dumps(report, indent=1, default=str) + "\n")
    print(f"written: {len(written)} added, set {len(rows)} lines -> {SET_CSV.name}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
