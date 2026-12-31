#!/usr/bin/env python3
"""Repair log gf in the NIST ASD Zn I pull (found 2026-12-28).

DEFECT. NIST ASD displays f_ik values for Zn I that do not follow from its own A_ki (3302.58 A: f = 10.7,
where A = 1.2e8 s-1 gives 0.327). `rya822_pull_nist_nearuv.tidy` takes log gf = log10(g_i f), so all nine Zn I
rows with a gf were 1.0 to 1.8 dex too strong, the adoption guards refused every one of them, and Zn was left
with no graded line. NIST's own log_gf column is right: it closes with A_ki and g_k = 2J_k + 1.

This script re-reads NIST's log_gf, A_ki and J_k (raw pull in data/audit/zn/), checks that they close to
0.02 dex, and rewrites ONLY the log_gf field of the matching TSV rows. Every other byte is kept.
"""
from __future__ import annotations

import csv
import math
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TSV = ROOT / "data/linelists/primary_gf/nist_asd_Zn_I_3000_25000.tsv"
RAW = ROOT / "data/audit/zn/nist_asd_Zn_I_raw_20261228.tsv"
WTOL_A = 0.01
CLOSE_DEX = 0.02


def nist_rows() -> list[tuple[float, float, float]]:
    out = []
    for r in csv.DictReader(RAW.open(), delimiter="\t"):
        v = {k: (x or "").strip('="') for k, x in r.items() if k}
        w, a, gf = float(v["ritz_wl_air(nm)"]) * 10, float(v["Aki(s^-1)"]), float(v["log_gf"])
        gk = 2 * float(Fraction(v["J_k"])) + 1
        if abs(math.log10(1.4992e-16 * w * w * gk * a) - gf) > CLOSE_DEX:
            raise SystemExit(f"NIST row {w} does not close: nothing written")
        out.append((w, a, gf))
    return out


def main() -> None:
    lines = TSV.read_bytes().decode().split("\n")
    head = lines[0].rstrip("\r").split("\t")
    iw, igf, ia = head.index("wavelength_A"), head.index("log_gf"), head.index("aki_s-1")
    todo = nist_rows()
    for i, line in enumerate(lines[1:], 1):
        f = line.split("\t")
        if len(f) <= igf or not f[igf]:
            continue
        hit = [t for t in todo if abs(t[0] - float(f[iw].strip())) <= WTOL_A and abs(t[1] / float(f[ia]) - 1) < 0.02]
        if len(hit) != 1:
            raise SystemExit(f"row {f[iw]}: {len(hit)} NIST matches, nothing written")
        print(f"{f[iw]:>12}  {float(f[igf]):7.3f} -> {hit[0][2]:7.3f}")
        f[igf] = repr(hit[0][2])
        lines[i] = "\t".join(f)
    TSV.write_bytes("\n".join(lines).encode())


if __name__ == "__main__":
    main()
