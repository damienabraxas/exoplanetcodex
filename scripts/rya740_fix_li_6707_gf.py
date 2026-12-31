#!/usr/bin/env python3
"""RYA-740 (resolves RYA-1199 for Li) -- repair the Li I 670.8 nm resonance-doublet gf.

DEFECT (found 2026-12-08; first tabulated by RYA-853, never applied).
Wiese & Fuhr 2009 (JPCRD 38, 565, Table 19), Yan, Tambasco & Drake 1998 (the NIST ASD
source, accuracy AAA <= 0.3 %):

    2s 2S - 2p 2P multiplet   log gf = +0.1743   (gi-gk 2-6)
    6707.76  D2 (2P3/2)       log gf = -0.0018   (2-4)
    6707.91  D1 (2P1/2)       log gf = -0.3028   (2-2)

The stores held the MULTIPLET total on the D2 component (0.177, "NIST ASD v5.11 grade A+")
and -0.123 on D1, in both `nist_reference.csv` and `canonical_gf.csv`. The doublet's gf was
counted twice on D2.

How the synthesis saw it. The GES v6 HFS/ISO list carries the four components correctly
(7Li D2 6707.764 -0.002, 7Li D1 6707.914 -0.303, 6Li D2 6707.922 -0.002, 6Li D1 6708.073
-0.303; isotope-coded, full gf on each isotope). `gf_resolver.cluster_physical_lines`
groups 7Li D1 + 6Li D2 (0.008 A apart) into ONE cluster, centroid 6707.9193 = canonical
gf_087098. Its per-isotope totals differ by 0.301, so `physical_total` returns the naive
sum (+0.174) and the resolver shifts the components to the canonical value. With the old
rows the synthesis ran 7Li D2 at +0.177 and 7Li D1 at -0.600: total 7Li gf +0.070 dex
high and the D2:D1 branching 6:1 instead of 2:1. Every Li synthesis was biased low.

The repair (line surgery, every other byte kept):
  canonical_gf gf_087097 (6707.764, pure 7Li D2 cluster)  0.177  -> -0.002, AAA
  canonical_gf gf_087098 (6707.9193, 7Li D1 + 6Li D2)    -0.123  -> +0.174, AAA
      = log10(10**-0.3028 + 10**-0.0018), the CLUSTER total the resolver compares
        against, so the GES components pass through unshifted. It is not a single
        transition's gf; the reference string says so.
  canonical_gf gf_087099 (6708.073, pure 6Li D1)          unchanged (-0.303 is correct)
  nist_reference.csv  6707.761: 0.177 A+ -> -0.002 AAA;  6707.914: -0.123 A+ -> -0.303 AAA
  nist_crosscheck.csv 6707.760: grade A -> AAA (value already -0.002)

Both rows carry a PROTECTED adjudication_status (`nist_rya740`, `isotope_cluster_rya740`;
see element_prepare.is_protected): a published-set adoption matches LI_AGSS21's 6707.91
(-0.303, the 7Li D1 component) to the cluster row within 0.02 A and would otherwise write
a single transition's gf onto the cluster (shift -0.477).

The invariant this protects is pinned in tests/test_li_6707_gf_rya740.py: after
`apply_to_synth_array`, the four Li components equal NIST/Yan exactly.

No log gf is moved to improve agreement with any abundance: every value is the NIST/Yan
record. Re-running is a no-op (each target row is matched by its OLD bytes and refused
if neither the old nor the new form is found).
"""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

NIST_REF = "NIST ASD (accuracy AAA; TP ref T6505LS)"
CLUSTER_REF = ("cluster total, 7Li D1 6707.914 (NIST AAA -0.303) + 6Li D2 6707.922 "
               "(-0.002 full gf; isotope-coded); RYA-740")

EDITS = {
    "data/linelists/canonical_gf.csv": [
        ("gf_087097,pk_1eb01ff8488d,3,1.0,Li I,6707.764,0.0,1,0.177,NIST ASD v5.11 grade A+,A+,"
         "NIST,nist,-0.002,-0.036,-0.0359,True,True,True,0.034,,,,False,NIST-C+,False",
         f"gf_087097,pk_1eb01ff8488d,3,1.0,Li I,6707.764,0.0,1,-0.002,{NIST_REF},AAA,"
         "NIST,nist_rya740,-0.002,-0.036,-0.0359,True,True,True,0.034,NIST_ASD,0.0013,,"
         "False,NIST-C+,False"),
        ("gf_087098,pk_2a550daf36bd,3,1.0,Li I,6707.9193,0.0,2,-0.123,NIST ASD v5.11 grade A+,A+,"
         "NIST,nist,0.1741,,-0.3369,True,False,True,,,,,False,NIST-C+,False",
         f"gf_087098,pk_2a550daf36bd,3,1.0,Li I,6707.9193,0.0,2,0.174,\"{CLUSTER_REF}\",AAA,"
         "NIST,isotope_cluster_rya740,0.1741,,-0.3369,True,False,True,,NIST_ASD,0.0013,,"
         "False,NIST-C+,False"),
    ],
    "data/linelists/nist_reference.csv": [
        ("Li,I,6707.761,0.000,0.177,A+,3.69e+07,Tier 1; Li I doublet D2 (2P3/2); NLTE corrections 0.1-0.3 dex",
         "Li,I,6707.761,0.000,-0.002,AAA,3.69e+07,Tier 1; Li I doublet D2 (2P3/2); Yan+1998 via NIST ASD AAA (RYA-740: was the multiplet total 0.177)"),
        ("Li,I,6707.914,0.000,-0.123,A+,3.69e+07,Tier 1; Li I doublet D1 (2P1/2); NLTE corrections 0.1-0.3 dex",
         "Li,I,6707.914,0.000,-0.303,AAA,3.69e+07,Tier 1; Li I doublet D1 (2P1/2); Yan+1998 via NIST ASD AAA (RYA-740: was -0.123)"),
    ],
    "data/linelists/nist_crosscheck.csv": [
        ('Li,I,6707.760,0.000,-0.002,A,1,"Resonance line — strong NLTE effects, use LTE as lower bound"',
         'Li,I,6707.760,0.000,-0.002,AAA,1,"Resonance line — strong NLTE effects, use LTE as lower bound"'),
    ],
}


def patch(rel: str, edits) -> int:
    path = ROOT / rel
    with open(path, newline="", encoding="utf-8") as fh:
        lines = fh.readlines()
    changed = 0
    for old, new in edits:
        hits_old = [i for i, l in enumerate(lines) if l.rstrip("\r\n") == old]
        hits_new = [i for i, l in enumerate(lines) if l.rstrip("\r\n") == new]
        if len(hits_old) == 1:
            i = hits_old[0]
            term = lines[i][len(lines[i].rstrip("\r\n")):]
            lines[i] = new + term
            changed += 1
        elif len(hits_new) == 1 and not hits_old:
            continue                                  # already applied
        else:
            raise SystemExit(f"{rel}: target row not found exactly once "
                             f"(old={len(hits_old)}, new={len(hits_new)}): {old[:60]}")
    if changed:
        with open(path, "w", newline="", encoding="utf-8") as fh:
            fh.writelines(lines)
    print(f"{rel}: {changed} row(s) changed")
    return changed


def main() -> int:
    total = sum(patch(rel, ed) for rel, ed in EDITS.items())
    print(f"total rows changed: {total}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
