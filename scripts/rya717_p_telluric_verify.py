"""RYA-717: per-line telluric verification for every P I line in the declared solar sets + the
H-band diagnostics. Telluric absorbers sit at fixed wavelengths; the molecfit transmission
stored with the frozen KP1984 product (Kitt Peak) and the Paranal CRIRES+ min_mtrans column
give the absorption at each P line. T_min over +-0.25 A (line core) and +-1.0 A (fit window)."""
import argparse, csv, glob, sys
from pathlib import Path
import numpy as np, pandas as pd
R = Path(__file__).resolve().parents[1]
ap = argparse.ArgumentParser()
ap.add_argument("--extra", default=None,
                help="CSV with wavelength_air_A + set columns: further lines to verify (RYA-717 all-band pass)")
ap.add_argument("--out", default="data/audit/orchestrator_prepare/solar_P_telluric_verification.csv")
ap.add_argument("--only-extra", action="store_true", help="verify only the --extra lines")
args = ap.parse_args()
sets = {}
for f in ["data/reference/line_sets/p_agss21_PI.csv", "data/reference/line_sets/p_ak26_PI.csv"]:
    for r in csv.DictReader(open(R / f)):
        w = float(r.get("wavelength_air_A") or r.get("wavelength"))
        sets.setdefault(round(w, 2), []).append(Path(f).stem)
for w in (15711.52, 16482.93):
    sets.setdefault(w, []).append("H-band diagnostic (Berzinsh a.i. gf)")
if args.only_extra:
    sets = {}
if args.extra:
    for r in csv.DictReader(open(R / args.extra)):
        sets.setdefault(round(float(r["wavelength_air_A"]), 2), []).append(r.get("set") or "extra")
kp = []
for f in sorted(glob.glob(str(R / "data/processed/kp1984_telluric_corrected/kp1984_corrected_*.txt"))):
    kp.append(np.loadtxt(f, comments="#", usecols=(0, 2)))
kp = np.vstack(kp)
cr = pd.concat([pd.read_csv(R / f) for f in ["data/results/rya1214_crires_jk/solar_crires_plus_h_rya1232_rest.csv",
                                              "data/results/rya1214_crires_jk/solar_crires_plus_j_rya1219_rest.csv",
                                              "data/results/rya1214_crires_jk/solar_crires_plus_k_rya1219_rest.csv"]])
wcol = [c for c in cr.columns if c.startswith("wave")][0]
out = []
for w in sorted(sets):
    row = {"species": "P I", "wavelength_air_A": w, "sets": ";".join(sorted(set(sets[w])))}
    for tag, x, t in (("kp1984_molecfit", kp[:, 0], kp[:, 1]), ("crires_paranal", cr[wcol].values, cr["min_mtrans"].values)):
        for hw in (0.25, 1.0):
            m = (x >= w - hw) & (x <= w + hw)
            row[f"{tag}_Tmin_pm{hw}"] = round(float(np.nanmin(t[m])), 4) if m.any() and np.isfinite(t[m]).any() else ""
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
o = R / args.out
pd.DataFrame(out).to_csv(o, index=False)
print(pd.DataFrame(out).to_string())
