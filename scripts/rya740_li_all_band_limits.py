#!/usr/bin/env python3
"""RYA-740 -- every Li I line on every holding: detection z, value or 3-sigma upper limit.

Reads the ORCH's own per-line outputs for the LI_NIST_ALL and LI_AGSS21 set pools
(data/results/band_products/LiI_*_SYNTH_SET-LI_*_lines.csv, 1D-LTE treatment) and writes one
row per (line, holding, continuum treatment) to data/audit/rya740/li_all_band_limits.csv.
Nothing is re-fitted here: the table is a projection of what the production route measured,
so it cannot disagree with the products (RYA-845).

    python scripts/rya740_li_all_band_limits.py
"""
from __future__ import annotations

import glob
import re
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data/audit/rya740/li_all_band_limits.csv"
STRENGTH = ROOT / "data/audit/rya740/li_line_strengths.csv"


def main() -> int:
    from pipeline.constraint_gate import DETECTION_Z
    pred = pd.read_csv(STRENGTH)
    rows = []
    for f in sorted(glob.glob(str(ROOT / "data/results/band_products/LiI_*_SYNTH_SET-LI_*_lines.csv"))):
        name = Path(f).name
        m = re.match(r"LiI_(\d+)_(\d+)_(.+?)_(solar_[a-z0-9_]+?)_SYNTH_SET-(LI_[A-Z0-9_]+?)"
                     r"(-FREECONT)?_(.+)_lines\.csv$", name)
        if not m or m.group(7) != "1D-LTE":
            continue
        d = pd.read_csv(f)
        for r in d.itertuples():
            w = float(r.wavelength_air_A)
            p = pred.iloc[(pred.wavelength_air_A - w).abs().argsort()[:1]].iloc[0]
            z = getattr(r, "detection_z", np.nan)
            up = getattr(r, "a_upper", np.nan)
            reason = str(getattr(r, "excluded_reason", "") or "")
            detected = bool(np.isfinite(z) and z >= DETECTION_Z)
            rows.append({
                "wavelength_air_A": round(w, 3), "set": m.group(5),
                "holding": m.group(4), "instrument": m.group(3),
                "continuum": "free" if m.group(6) else "frozen",
                "detection_z": None if not np.isfinite(z) else round(float(z), 2),
                "outcome": ("DETECTED" if detected and r.in_aggregate else
                            "NOT_DETECTED" if reason.startswith("NOT-DETECTED") else
                            "EXCLUDED" if not r.in_aggregate else "NO_DETECTION_MEASURE"),
                "A_fit": None if pd.isna(r.abundance) else round(float(r.abundance), 3),
                "A_upper_3sigma": None if not np.isfinite(up) else round(float(up), 2),
                "in_aggregate": bool(r.in_aggregate),
                "predicted_ew_mA_at_0p96": float(p.ew_mA_at_0p96),
                "excluded_reason": reason[:200]})
    out = pd.DataFrame(rows).sort_values(["wavelength_air_A", "holding", "continuum"])
    OUT.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(OUT, index=False)
    print(out.groupby(["outcome"]).size().to_string())
    print(f"wrote {OUT.relative_to(ROOT)} ({len(out)} rows)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
