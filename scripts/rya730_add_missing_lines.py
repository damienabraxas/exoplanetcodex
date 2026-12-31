#!/usr/bin/env python3
"""RYA-730: the Mn lines no list of ours carried, so that "every line" is every line.

  python scripts/rya730_add_missing_lines.py [--apply]

1  VALD, 9199-13000 A. Our NIR list holds 3 Mn transitions; the VALD extracts it was cut from
   hold 83 (the list was built from a depth-limited subset). Every other Mn transition is added
   with ALL its hyperfine components.
2  NIST ASD lines with a gf that canonical_gf does not hold (matched on energy as well as
   wavelength), one component: NIST gives no hyperfine constants.

3  Lines Blackwell-Whitehead & Bergemann 2007 measured that VALD does not hold (5409.78, 10488.50),
   one component with the lab gf.

All go to the element overlay of their synthesis list (pipeline/element_overlay.py), so no other
element's synthesis or cell identity moves. One canonical row per list cluster (gf_resolver's
rule); scripts/rya730_mn_gf_corrections.py then marks the pieces of one wide pattern as one line
and puts lab values on it. Run that script after this one.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from config.constants import codex_path  # noqa: E402
from config.synth_bands import bands_for_element  # noqa: E402
from pipeline import nearuv_linelist as nl, nist_line_set as nis, published_line_add as pla  # noqa: E402
from pipeline.element_overlay import OVERLAY_STATUS, overlay_for  # noqa: E402

RAW = {"vald_solar_redopt_6910_9500_hfson_raw.txt": (9199.0, 9500.0),
       "vald_solar_ir_9500_17000_hfson_raw.txt": (9500.0, 13000.0)}


def base_list(w: float) -> Path | None:
    b = next((b for b in bands_for_element("Mn").values() if b.lo_A <= w < b.hi_A), None)
    return None if b is None else b.linelist


def clusters(comps: list[dict]) -> list[list[dict]]:
    """The resolver's own grouping (one species): it hands ONE canonical total to every component
    sharing a lower level within 0.10 A, whatever upper level each reaches. Wavelengths as the
    list file stores them (0.001 A): 12306.25 has a gap of exactly 0.100 that rounding opens."""
    from pipeline.gf_resolver import cluster_physical_lines
    idx = cluster_physical_lines(np.zeros(len(comps), dtype=int),
                                 np.array([round(float(r["wavelength"]), 3) for r in comps]),
                                 np.array([float(r["e_low_eV"]) for r in comps]))
    return [[comps[i] for i in c] for c in idx]


def plan_for(species, comps, name, src, sigma=None, ref=None) -> dict:
    wl = np.array([float(r["wavelength"]) for r in comps])
    gf = np.array([float(r["log_gf"]) for r in comps])
    cen = float(np.sum(wl * 10 ** gf) / np.sum(10 ** gf))
    tot = round(float(np.log10(np.sum(10 ** gf))), 4)
    return {"species": species, "wavelength_A": round(cen, 3), "ep_eV": float(comps[0]["e_low_eV"]),
            "set": name, "authors_loggf": tot, "authors_sigma_dex": sigma, "authors_gf_source": ref,
            "extract": src, "n_components": len(comps), "centroid_A": round(cen, 4),
            "vald_total_loggf": tot, "synthesis_list": str(overlay_for(base_list(cen)).relative_to(ROOT)),
            "synthesis_existing": False, "clashes": [], "_components": comps}


def main() -> int:
    canon = pd.read_csv(pla.CANONICAL, low_memory=False)
    mn = canon[canon.species.isin(["Mn I", "Mn II"])]

    def have(sp, lo, hi, ep):
        return ((mn.species == sp) & mn.wavelength_air_A.between(lo, hi)
                & ((mn.excitation_potential_eV - ep).abs() < 0.01)).any()

    vald, seen, new = [], [], {}
    for raw, (lo, hi) in RAW.items():
        recs, _ = nl.read_band(Path(str(codex_path("data.vald_raw"))) / raw, lo, hi)
        groups: dict = {}
        for r in recs:
            if str(r["element"]).strip() == "Mn":
                k = (str(r["ion"]).strip(), round(float(r["e_low_eV"]), 3), float(r["j_low"]),
                     round(float(r["e_up_eV"]), 3), float(r["j_up"]))
                groups.setdefault(k, []).append(r)
        for (ion, ep, *_), g in groups.items():
            w = [float(r["wavelength"]) for r in g]
            sp = f"Mn {ion if not ion.isdigit() else {1: 'I', 2: 'II'}[int(ion)]}"
            seen.append((sp, min(w), max(w), ep))
            if have(sp, min(w) - .06, max(w) + .06, ep):
                continue
            new.setdefault((sp, raw), []).extend(g)
    for (sp, raw), g in new.items():
        vald += [plan_for(sp, c, "VALD3_MN_NIR", raw) for c in clusters(g)]
    nist, dropped = {}, []
    for ion in ("I", "II"):
        sp = f"Mn {ion}"
        src = str(nis.nist_path("Mn", ion).relative_to(ROOT))
        for g in nis.clusters(nis.nist_components("Mn", ion)):
            w = [c["w"] for c in g]
            if have(sp, min(w) - .15, max(w) + .15, g[0]["ep"]) or any(
                    s == sp and a - .15 <= w[0] <= b + .15 and abs(e - g[0]["ep"]) < .01 for s, a, b, e in seen):
                continue
            if base_list(w[0]) is None:
                dropped.append((sp, round(w[0], 3)))
                continue
            acc = np.nanmax([c["acc"] for c in g])
            sig = round(float(np.log10(1 + acc / 100.0)), 4) if np.isfinite(acc) else None
            grade = "/".join(sorted({c["grade"] for c in g}))
            nist.setdefault("NIST-C+" if grade in ("A", "B+", "B", "C+", "C") else "OTHER", []).append(
                plan_for(sp, [nis.vald_record("Mn", ion, c) for c in g], "NIST_ASD", src, sig,
                         f"accuracy {grade}"))
    lab = pd.read_csv(ROOT / "data/reference/lab_gf_tables/lab_gf_lines.csv", low_memory=False)
    lab = lab[(lab.paper == "bwb2007_mn") & lab.wavelength_air_A.isin([5409.7823, 10488.504])]
    lab_plans = []
    for r in lab.itertuples():
        # g_up from gf = 1.4992e-16 lambda^2 g_up A
        g_up = 10 ** r.loggf / (1.4992e-16 * r.wavelength_air_A ** 2 * r.A_1e6_s * 1e6)
        ju = round((g_up - 1) / 2 * 2) / 2
        assert abs(ju - r.j_lower) <= 1, (r.wavelength_air_A, g_up)
        c = dict(w=r.wavelength_air_A, gf=r.loggf, ep=r.ep_eV, eu=r.ep_upper_eV, j_low=r.j_lower, j_up=ju)
        lab_plans.append(plan_for("Mn I", [nis.vald_record("Mn", "I", c)], "bwb2007_mn",
                                  "Blackwell-Whitehead & Bergemann 2007 Table 1", r.loggf_sigma_dex))
    assert len(lab_plans) == 2
    n_n = sum(map(len, nist.values()))
    print(f"VALD NIR: {len(vald)} clusters; NIST only: {n_n}; NIST in no band: {dropped}")
    for p in vald + sum(nist.values(), []) + lab_plans:
        print(f"  {p['species']:5s} {p['wavelength_A']:10.3f} EP {p['ep_eV']:.3f} gf {p['authors_loggf']:+.3f} "
              f"n={p['n_components']:2d} {p['set']} {p['authors_gf_source'] or ''}")
    if "--apply" not in sys.argv:
        return 0
    cite = {"VALD3_MN_NIR": {"citation": "VALD3 hfs-on extract, 9199-13000 A"},
            "NIST_ASD": {"citation": "NIST ASD", "doi": "10.18434/T4W30F"}}
    done = pla.apply(vald, citation=cite, tier="VALD3", status=f"{OVERLAY_STATUS}_vald_rya730",
                     at_centroid=True)
    for tier, ps in nist.items():
        done += pla.apply(ps, citation=cite, tier=tier, status=f"{OVERLAY_STATUS}_nist_rya730",
                          at_centroid=True)
    done += pla.apply(lab_plans, tier="LAB", status=f"{OVERLAY_STATUS}_bw07_rya730", at_centroid=True,
                      citation={"bwb2007_mn": {"citation": "Blackwell-Whitehead & Bergemann 2007 (A&A 472, L43), Table 1",
                                               "doi": "10.1051/0004-6361:20078165"}})
    out = ROOT / "data/audit/rya730/mn_added_lines.json"
    out.write_text(json.dumps(done, indent=1, default=str) + "\n")
    print(f"added {len(done)} rows -> {out.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
