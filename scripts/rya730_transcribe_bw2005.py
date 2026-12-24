#!/usr/bin/env python3
"""RYA-730 -- transcribe Blackwell-Whitehead+2005 (MNRAS 361, 1281) Table 3 from the PDF's text.

  pdftotext -layout <pdf> bw05.txt && python -I scripts/rya730_transcribe_bw2005.py bw05.txt

Wavelengths are printed in vacuum (nm) and written here in air (A, Morton 2000); the lower level is
the Table 2 upper level minus the printed wavenumber. The transition probabilities are in 1e6 s-1:
the table heading says 1e7, but with it no row matches its own log gf or the Table 2 lifetimes.

Each printed log gf is checked against the printed A. The six rows from w6P 7/2 and w6P 5/2 fail by
0.35 and 0.22 dex (every other row agrees to 0.03), so they are reported and not written.
"""
import csv
import math
import re
import sys
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "data/reference/lab_gf_tables/transcribed/bw2005_mn1.csv"
E_UP = {"z6D7/2": 41932.64, "z6D5/2": 42053.73, "z6D3/2": 42143.57, "x6P7/2": 44993.92,
        "x6P5/2": 45156.11, "x6P3/2": 45259.17, "w6P7/2": 47387.62, "w6P5/2": 47659.52, "w6P3/2": 47782.43}
DOI, EV, TOL = "10.1111/j.1365-2966.2005.09264.x", 8065.544, 0.05


def air(vac: float) -> float:
    s = (1e4 / vac) ** 2
    return vac / (1 + 8.34254e-5 + 2.406147e-2 / (130 - s) + 1.5998e-4 / (38.9 - s))


def main(path: str) -> None:
    t = Path(path).read_text().replace("\u2212", "-")
    t = t[t.index("Table 3. Exp"):t.index("Transition probability.")]
    up, rows, bad = None, [], []
    for ln in t.splitlines():
        if m := re.match(r"\s*([zxw]) 6 ([DP]) (\d/2)", ln):
            up = f"{m[1]}6{m[2]}{m[3]}"
        m = re.search(r"([ae]) (\d) ([DS]) (\d)/2\s+(\d{3,4}\.\d{4})\s+(\d[\d ]*\.\d+)\s+0\.\d+\s+\d+ per cent"
                      r"\s+(\d+\.\d+)\s+(-?\d\.\d\d)\s+(\d+) per cent", ln)
        if not m:
            continue
        vac, wn, a, gf, unc = float(m[5]) * 10, float(m[6].replace(" ", "")), float(m[7]), float(m[8]), int(m[9])
        assert abs(1e8 / vac - wn) < 0.02, ln
        g = int(up[3]) + 1
        diff = gf - math.log10(1.4992e-16 * vac * vac * g * a * 1e6)
        # A is printed to 0.01, which is coarse for the faintest rows
        ok = abs(diff) <= TOL + math.log10(1 + 0.005 / a)
        (rows if ok else bad).append(dict(
            paper="bw2005_mn1", species="Mn I", wavelength_air_A=round(air(vac), 4), ep_eV=round(abs(E_UP[up] - wn) / EV, 4),
            j_lower=int(m[4]) / 2, ep_upper_eV=round(E_UP[up] / EV, 4), A_1e6_s=a, dA_1e6_s=round(a * unc / 100, 4),
            loggf=gf, loggf_sigma_dex=round(math.log10(1 + unc / 100), 4), doi=DOI, vizier="", _d=round(diff, 2), _u=up))
    assert len(rows) + len(bad) == 44, (len(rows), len(bad))
    for r in bad:
        print("NOT WRITTEN", r["_u"], r["wavelength_air_A"], r["loggf"], "log gf minus own A:", r["_d"])
    print("largest accepted |log gf - own A|:", max(abs(r["_d"]) for r in rows))
    with OUT.open("w", newline="") as fh:
        w = csv.DictWriter(fh, [k for k in rows[0] if k[0] != "_"], extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(len(rows), "rows ->", OUT.name)


if __name__ == "__main__":
    main(sys.argv[1])
