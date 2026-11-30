"""Per-line telluric verification for any element's IR lines (RYA-724; parameterised from
scripts/rya717_p_telluric_verify.py, which stays as P's record).

Telluric absorbers sit at fixed wavelengths, so the molecfit transmission stored with the frozen
KP1984 product (Kitt Peak) and the Paranal CRIRES+ `min_mtrans` column give the absorption at each
line. T_min over +-0.25 A (line core) and +-1.0 A (fit window). Verdicts (unchanged from RYA-717):
CLEAN (core >= 0.99 and window >= 0.98), WEAK_TELLURIC_CORRECTED (core >= 0.95),
TELLURIC_BLEND (deeper), NO_TELLURIC_MODEL (no transmission model covers the line).

Example:
  python scripts/telluric_verify_lines.py --element S --species "S I" \
      --set data/reference/line_sets/s_agss21_SI.csv --set data/reference/line_sets/s_amarsi2025_SI.csv \
      --canonical-lo 9000 --out data/audit/orchestrator_prepare/solar_S_telluric_verification.csv
"""
import argparse
import csv
import glob
import sys
from pathlib import Path

import numpy as np
import pandas as pd

R = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(R))
KP_GLOB = "data/processed/kp1984_telluric_corrected/kp1984_corrected_*.txt"
CRIRES = ["data/results/rya1214_crires_jk/solar_crires_plus_h_rya1232_rest.csv",
          "data/results/rya1214_crires_jk/solar_crires_plus_j_rya1219_rest.csv",
          "data/results/rya1214_crires_jk/solar_crires_plus_k_rya1219_rest.csv"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--element", required=True)
    ap.add_argument("--species", required=True, help='e.g. "S I"')
    ap.add_argument("--set", action="append", default=[], help="line-set CSV (wavelength_air_A column)")
    ap.add_argument("--canonical-lo", type=float, default=None,
                    help="also verify every graded canonical_gf line of the species above this wavelength")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    lines = {}
    for f in a.set:
        for r in csv.DictReader(l for l in open(R / f) if not l.startswith("#")):
            if r.get("species", a.species) != a.species:
                continue
            w = float(r.get("wavelength_air_A") or r.get("wavelength"))
            lines.setdefault(round(w, 2), []).append(Path(f).stem)
    if a.canonical_lo is not None:
        from pipeline.gf_grades import is_gf_graded
        cg = pd.read_csv(R / "data/linelists/canonical_gf.csv", low_memory=False)
        cg = cg[(cg.species == a.species) & (cg.wavelength_air_A >= a.canonical_lo)]
        for w in cg[is_gf_graded(cg)].wavelength_air_A:
            lines.setdefault(round(float(w), 2), []).append("canonical graded")

    kp = np.vstack([np.loadtxt(f, comments="#", usecols=(0, 2)) for f in sorted(glob.glob(str(R / KP_GLOB)))])
    cr = pd.concat([pd.read_csv(R / f) for f in CRIRES])
    wcol = [c for c in cr.columns if c.startswith("wave")][0]
    out = []
    for w in sorted(lines):
        row = {"species": a.species, "wavelength_air_A": w, "sets": ";".join(sorted(set(lines[w])))}
        for tag, x, t in (("kp1984_molecfit", kp[:, 0], kp[:, 1]),
                          ("crires_paranal", cr[wcol].values, cr["min_mtrans"].values)):
            for hw in (0.25, 1.0):
                m = (x >= w - hw) & (x <= w + hw)
                ok = m.any() and np.isfinite(t[m]).any()
                row[f"{tag}_Tmin_pm{hw}"] = round(float(np.nanmin(t[m])), 4) if ok else ""
                if hw == 0.25:
                    row[f"{tag}_quarantined_px"] = int(np.sum(m & ~np.isfinite(t))) if m.any() else ""
        tc = [row[k] for k in ("kp1984_molecfit_Tmin_pm0.25", "crires_paranal_Tmin_pm0.25") if row[k] != ""]
        tw = [row[k] for k in ("kp1984_molecfit_Tmin_pm1.0", "crires_paranal_Tmin_pm1.0") if row[k] != ""]
        if not tc:
            row["verdict"] = "NO_TELLURIC_MODEL"
        elif min(tc) >= 0.99 and min(tw) >= 0.98:
            row["verdict"] = "CLEAN"
        elif min(tc) >= 0.95:
            row["verdict"] = "WEAK_TELLURIC_CORRECTED"
        else:
            row["verdict"] = "TELLURIC_BLEND"
        out.append(row)
    df = pd.DataFrame(out)
    (R / a.out).parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(R / a.out, index=False)
    print(df.to_string())


if __name__ == "__main__":
    main()
