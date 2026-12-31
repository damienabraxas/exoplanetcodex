#!/usr/bin/env python3
"""NIST ASD tab export -> the project's `nist_asd_{El}_{ion}_3000_25000.tsv` layout.

For ions the October pull never fetched (Na II, Zn II). gi comes from NIST's own J_i (2J+1), and f_ik is
recomputed from A_ki because NIST's displayed f_ik is wrong for zinc (see rya1268_fix_nist_zn_i_fik.py).
Every graded row must close: log10(1.4992e-16 lambda^2 g_k A) = log gf to the export's printed precision.

    python -I scripts/rya1268_tidy_nist_export.py <raw export.tsv> <El> <ion>
"""
from __future__ import annotations

import csv
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
ACC = {"AAA": 0.3, "AA": 1, "A+": 2, "A": 3, "B+": 7, "B": 10, "C+": 18, "C": 25, "D+": 40, "D": 50, "E": 100}
COLS = ["wavelength_obs_A", "wavelength_ritz_A", "fik", "gi", "aki_s-1", "nist_grade",
        "ref_transition_probability", "ref_line", "ei_ek_raw", "ei_eV", "log_gf", "nist_acc_pct", "wavelength_A"]
CLOSE_DEX = 0.08     # NIST prints log gf and A to two figures on the weak lines


def main(raw: str, el: str, ion: str) -> None:
    from pipeline.gf_grades import GRADED_NIST_CLASSES
    out, bad, dropped = [], [], []
    for r in csv.DictReader(open(raw), delimiter="\t"):
        v = {k: (x or "").strip('="') for k, x in r.items() if k}
        if not v["log_gf"] or not v["Aki(s^-1)"]:
            continue
        rz = float(v["ritz_wl_air(nm)"].rstrip("+*?")) * 10 if v["ritz_wl_air(nm)"] else None
        w = float(v["obs_wl_air(nm)"].rstrip("+*?")) * 10 if v["obs_wl_air(nm)"] else rz
        if not 3000.0 <= w <= 25000.0:
            continue
        a, gf = float(v["Aki(s^-1)"]), float(v["log_gf"])
        gi, gk = (2 * float(Fraction(v[j])) + 1 for j in ("J_i", "J_k"))
        gfa = 1.4992e-16 * w * w * gk * a
        if abs(math.log10(gfa) - gf) > CLOSE_DEX:
            # a graded row that does not close is a corrupt pull: stop. An ungraded (D/E) row
            # carries no sigma and grades nothing: it is left out and listed (RYA-729, Cu II).
            (bad if v["Acc"] in GRADED_NIST_CLASSES else dropped).append(
                (w, v["Acc"], gf, round(math.log10(gfa), 3)))
            continue
        ei, ek = (float(v[k].strip("[]()?")) for k in ("Ei(eV)", "Ek(eV)"))
        out.append([f"{w:.4f}", f"{rz or w:.4f}", f"{gfa / gi:.4e}", gi, a, v["Acc"], v["tp_ref"], v["line_ref"],
                    f"{ei:.7f} - {ek:.7f}", ei, gf, ACC[v["Acc"]], f"{w:.4f}"])
    if bad:
        raise SystemExit(f"rows that do not close, nothing written: {bad}")
    p = ROOT / f"data/linelists/primary_gf/nist_asd_{el}_{ion}_3000_25000.tsv"
    with p.open("w", newline="") as fh:
        w_ = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w_.writerow(COLS)
        w_.writerows(out)
    p.with_suffix("").with_suffix(".prov.json").write_text(json.dumps({
        "ticket": "RYA-1268", "source": "NIST Atomic Spectra Database (ASD), lines", "species": f"{el} {ion}",
        "access": "ASD lines form, tab-delimited export, 2026-12-28", "raw": str(Path(raw)), "band_A": [3000.0, 25000.0],
        "fik": "recomputed from A_ki; gi = 2 J_i + 1", "n_graded": len(out),
        "dropped_ungraded_not_closing": dropped}, indent=2) + "\n")
    print(f"{el} {ion}: {len(out)} rows -> {p.name}; ungraded rows that do not close, left out: {dropped}")


if __name__ == "__main__":
    main(*sys.argv[1:4])
