#!/usr/bin/env python3
"""RYA-724 -- repair the statistical weights in the NIST ASD S I pull.

DEFECT (found 2026-11-30): NIST ASD currently DISPLAYS g = 2J (not 2J+1) for most S I lines
(e.g. 10455.44 A: J_i=1, J_k=2, shown g_i=2, g_k=4). NIST's own f_ik was computed with the
correct weights: log10(1.499e-16 lam^2 (g_k/g_i) A / f) closes to 0.000 dex (p95 0.002) with
g = 2J+1 and to 0.176 dex with the displayed g. `rya822_pull_nist_nearuv.tidy` takes log gf =
log10(g_i f) from the displayed g_i, so the committed S I pull was low by log10((2J+1)/2J):
0.176 dex at J=1 (the 1045 nm triplet), 0.097 at J=2, 0.067 at J=3. No other committed NIST
pull shows the parity fault (checked: every species' g_i parity matches its electron count).

This script re-reads NIST's own J_i from the CSV export of the same database (stored under
data/audit/rya724/nist_s_i_raw/), sets g_i = 2J_i + 1, recomputes log_gf = log10(g_i f), and
rewrites ONLY the `gi` and `log_gf` fields of the committed TSV, row by row. Every other byte of
each row is kept. A row whose wavelength cannot be matched to exactly one NIST CSV row, or whose
f/A do not close with 2J+1, is left untouched and reported.
"""
from __future__ import annotations

import json
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
TSV = ROOT / "data/linelists/primary_gf/nist_asd_S_I_3000_25000.tsv"
PROV = TSV.with_suffix(".prov.json")
RAW = ROOT / "data/audit/rya724/nist_s_i_raw"
LOG = ROOT / "data/audit/rya724/nist_s_i_gweight_repair.csv"
WTOL = 0.002
# above 2 um the TSV (astroquery) air values differ from a Morton vac->air conversion by up to
# ~0.08 A; f_ik must also match, and the match must be unique, so the wider window is safe.
WTOL_IR = 0.10
AF_TOL = 0.02


def _j(s):
    try:
        return float(Fraction(str(s)))
    except (ValueError, ZeroDivisionError):
        return np.nan


def load_nist_csv() -> pd.DataFrame:
    parts = []
    for f in sorted(RAW.glob("s_[0-9]*.csv")):
        d = pd.read_csv(f, dtype=str)
        d = d.loc[:, ~d.columns.str.startswith("Unnamed")]
        for c in d.columns:
            d[c] = d[c].astype(str).str.replace("=", "").str.replace('"', "").str.strip()
        parts.append(d)
    d = pd.concat(parts, ignore_index=True)
    for c in ["obs_wl_air(A)", "ritz_wl_air(A)", "fik", "Aki(s^-1)", "g_i", "g_k"]:
        d[c] = pd.to_numeric(d[c], errors="coerce")
    d["Ji"], d["Jk"] = d.J_i.map(_j), d.J_k.map(_j)
    d["gi_true"], d["gk_true"] = 2 * d.Ji + 1, 2 * d.Jk + 1
    # NIST's CSV export labels every column "air", but its air range stops at 20000 A:
    # above that the values are VACUUM (20338.34 here vs 20332.79 air in the TSV).
    # Convert those to air (Morton 2000) so the matcher works in one frame.
    w = d["ritz_wl_air(A)"]
    s2 = (1e4 / w) ** 2
    n = 1 + 8.34254e-5 + 2.406147e-2 / (130 - s2) + 1.5998e-4 / (38.9 - s2)
    d["w_air"] = np.where(w > 20000, w / n, w)
    lam = d["w_air"] * 1.000273
    d["af_resid"] = np.log10(1.4992e-16 * lam**2 * (d.gk_true / d.gi_true) * d["Aki(s^-1)"] / d.fik)
    return d


def main() -> int:
    nist = load_nist_csv()
    lines = TSV.read_text().splitlines()
    head = lines[0].split("\t")
    ig, il, ir, io = head.index("gi"), head.index("log_gf"), head.index("wavelength_ritz_A"), head.index("wavelength_obs_A")
    ifik = head.index("fik")
    out, log = [lines[0]], []
    for ln in lines[1:]:
        f = ln.split("\t")
        w = pd.to_numeric(f[ir] or f[io], errors="coerce")
        fik = pd.to_numeric(f[ifik], errors="coerce")
        if not np.isfinite(fik) or not np.isfinite(w):
            out.append(ln)
            continue
        c = nist[((nist["w_air"] - w).abs() <= (WTOL if w < 20000 else WTOL_IR)) & ((nist.fik - fik).abs() <= 1e-12 + 1e-6 * fik)]
        if len(c) != 1 or not np.isfinite(c.gi_true.iloc[0]):
            log.append(dict(wavelength_A=w, action="UNMATCHED_KEPT", old_gi=f[ig], new_gi="", old_log_gf=f[il], new_log_gf="", af_resid=""))
            out.append(ln)
            continue
        r = c.iloc[0]
        if np.isfinite(r.af_resid) and abs(r.af_resid) > AF_TOL:
            log.append(dict(wavelength_A=w, action="AF_NOT_CLOSED_KEPT", old_gi=f[ig], new_gi=r.gi_true, old_log_gf=f[il], new_log_gf="", af_resid=round(r.af_resid, 4)))
            out.append(ln)
            continue
        new_gi = float(r.gi_true)
        new_lg = float(np.log10(new_gi * fik))
        if float(f[ig]) != new_gi:
            log.append(dict(wavelength_A=w, action="REPAIRED", old_gi=f[ig], new_gi=new_gi, old_log_gf=f[il], new_log_gf=repr(new_lg), af_resid=round(float(r.af_resid), 4) if np.isfinite(r.af_resid) else ""))
            f[ig], f[il] = repr(new_gi), repr(new_lg)
        out.append("\t".join(f))
    TSV.write_text("\n".join(out) + "\n")
    lg = pd.DataFrame(log)
    LOG.parent.mkdir(parents=True, exist_ok=True)
    lg.to_csv(LOG, index=False)
    prov = json.loads(PROV.read_text())
    prov["gweight_repair_rya724"] = {
        "date": "2026-11-30",
        "defect": "NIST ASD displays g=2J for S I; log_gf recomputed with g_i=2J_i+1 from NIST's own J_i (CSV export, data/audit/rya724/nist_s_i_raw). NIST f-values unchanged.",
        "script": "scripts/rya724_fix_nist_s_i_gweights.py",
        "log": "data/audit/rya724/nist_s_i_gweight_repair.csv",
        "counts": lg.action.value_counts().to_dict() if len(lg) else {},
    }
    PROV.write_text(json.dumps(prov, indent=2) + "\n")
    print(lg.action.value_counts().to_string() if len(lg) else "nothing to repair")
    return 0


if __name__ == "__main__":
    sys.exit(main())
