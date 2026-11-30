"""RYA-717: solar P I 1D NLTE - 1D LTE corrections from Andrievsky & Korotin (2026).

AK26 (A&A 708, A296; Zenodo 10.5281/zenodo.18860904, CC BY 4.0) publish dNLTE_P.dat: 1D NLTE
corrections for 12 representative P I lines on ATLAS9 models (Teff 4000-6750 K step 250,
log g 1-5 step 1, [Fe/H] -3..+0.5 step 0.5, Vt = 2 km/s, [P/Fe] = -0.4/0/+0.4), computed with
their MULTI P I atom (the solar LTE abundance of the grid is 5.43). Sect. 7 groups the other
lines with a representative of similar correction ("lines with similar non-LTE corrections"):
    9750 (9976), 9903 (9790, 10204), 10529* (10581, 10596), 10813 (10511, 10681, 10769),
    16482 (15711)            * printed "10539 A" in Sect. 7; the grid line is 10529.5.
This script evaluates the correction at the Sun (STAR_PARAMS 5772 / 4.438 / 0.00, [P/Fe] = 0):
bilinear in Teff and log g at [Fe/H] = 0, and writes one row per line of the declared solar
P sets with baseline A_1d_lte = 5.43 and A_1d_nlte = 5.43 + delta.

Limitations carried into the row and the README: the grid is ATLAS9 at Vt = 2 km/s (the Sun's
xi is 1.0); a grouped line takes its representative's correction. AK26's own direct solar
profile synthesis gives about -0.08 dex overall; AG26 estimate -0.07 for the five Caffau lines.

Usage:  python scripts/rya717_p_ak26_nlte.py [--check]
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
GRID = ROOT / "data/reference/p_ak26/dNLTE_P.dat"
OUT = ROOT / "data/reference/p_ak26/p_ak26_nlte_solar.csv"
A_LTE_GRID = 5.43            # AK26 Sect. 7: "The LTE solar phosphorus abundance is (P/H) = 5.43 dex"
# representative grid line for every solar set line (AK26 Sect. 7)
REPRESENTATIVE = {
    9525.74: 9525.7, 9750.74: 9750.7, 9976.68: 9750.7, 9796.82: 9796.8,
    9903.67: 9903.7, 9790.19: 9903.7, 10204.71: 9903.7,
    10529.52: 10529.5, 10581.57: 10529.5, 10596.90: 10529.5,
    10813.14: 10813.1, 10511.58: 10813.1, 10681.40: 10813.1, 10769.51: 10813.1,
    # P_BERZINSH1997 (RYA-717 all-band): 11183.2 and 16482.9 are grid lines themselves;
    # 10084.28 (4s 2P3/2 - 4p 2P3/2) is the fourth line of the 2P-2P multiplet AK26 map to 9903.7.
    10084.28: 9903.7, 11183.24: 11183.2, 16482.93: 16482.9,
}
#: fields: [Fe/H], lambda, Teff, then log g 1..5 for [P/Fe] = -0.4 (3-7), 0.0 (8-12), +0.4 (13-17)
LOGG_COLS = {1: 8, 2: 9, 3: 10, 4: 11, 5: 12}   # the [P/Fe] = 0.0 block


def read_grid() -> dict:
    """(feh, line, teff) -> {logg: delta} for [P/Fe] = 0 (-9.99 = absent)."""
    g = {}
    for ln in GRID.read_text().splitlines():
        f = ln.split()
        if len(f) != 18:
            continue
        try:
            feh, lam, teff = float(f[0]), float(f[1]), int(f[2])
        except ValueError:
            continue
        g[(feh, lam, teff)] = {lg: float(f[i]) for lg, i in LOGG_COLS.items()}
    return g


def correction(g: dict, lam: float, teff: float, logg: float, feh: float = 0.0) -> float:
    t0 = int(teff // 250 * 250); t1 = t0 + 250
    l0 = int(logg); l1 = l0 + 1
    vals = {}
    for t in (t0, t1):
        row = g[(feh, lam, t)]
        for lg in (l0, l1):
            v = row[lg]
            if v <= -9.9:
                raise ValueError(f"no correction at {lam} {t} logg {lg}")
            vals[(t, lg)] = v
    ft, fl = (teff - t0) / 250.0, logg - l0
    lo = vals[(t0, l0)] * (1 - fl) + vals[(t0, l1)] * fl
    hi = vals[(t1, l0)] * (1 - fl) + vals[(t1, l1)] * fl
    return lo * (1 - ft) + hi * ft


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(); ap.add_argument("--check", action="store_true")
    a = ap.parse_args(argv)
    from config.constants import get_star_params
    sp = get_star_params("solar")
    teff, logg, feh = float(sp["teff"]), float(sp["logg"]), float(sp["feh_ref"])
    g = read_grid()
    canon = {}
    with open(ROOT / "data/linelists/canonical_gf.csv", newline="") as fh:
        for r in csv.DictReader(fh):
            if r["species"] == "P I":
                canon[float(r["wavelength_air_A"])] = r["line_id"]
    rows = []
    for w, rep in sorted(REPRESENTATIVE.items()):
        d = correction(g, rep, teff, logg, feh)
        cid = min(canon, key=lambda x: abs(x - w))
        assert abs(cid - w) < 0.02, (w, cid)
        rows.append({"species": "P I", "wavelength_air_A": f"{cid:.3f}", "canonical_line_id": canon[cid],
                     "grid_line": rep, "A_1d_lte": A_LTE_GRID, "A_1d_nlte": round(A_LTE_GRID + d, 4),
                     "delta_1d_nlte_minus_1d_lte": round(d, 4),
                     "d_logg4": g[(feh, rep, 5750)][4], "d_logg5": g[(feh, rep, 5750)][5]})
    if a.check:
        for r in rows:
            print(r)
        return 0
    with OUT.open("w", newline="") as fh:
        # no comment header: pipeline.solar_nlte_tables and coverage_report read it as plain CSV
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    print(f"wrote {OUT.relative_to(ROOT)} ({len(rows)} lines)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
