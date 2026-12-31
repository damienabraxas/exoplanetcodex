#!/usr/bin/env python3
"""RYA-730 -- build data/linelists/ges_v6_hfs_overlay/components.tsv for one element.

    python scripts/rya730_build_hfs_overlay.py --element Mn            # report only
    python scripts/rya730_build_hfs_overlay.py --element Mn --write

Every line the GES v6 list carries as ONE component while the hfs-on VALD extract resolves the
same transition (species, lower energy, both J, wavelength) into several. A line GES already
splits is left alone. gf fractions are VALD's; the total stays the list's / canonical_gf's.
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
EXTRACTS = ("vald_solar_raw.txt", "vald_solar_redopt_6910_9500_hfson_raw.txt")
CENTROID_TOL_A = 0.02
REC = re.compile(r"^'(\w+ \d)',\s*([-\d.]+),\s*([-\d.]+),\s*([-\d.]+),\s*([-\d.]+),\s*([-\d.]+),\s*([-\d.]+),")


def read_vald(raw: Path, element: str) -> pd.DataFrame:
    out = []
    for name in EXTRACTS:
        with open(raw / name, encoding="utf-8", errors="replace") as fh:
            for ln in fh:
                m = REC.match(ln)
                if m and m.group(1).split()[0] == element:
                    out.append((m.group(1), *map(float, m.groups()[1:]), name))
    return pd.DataFrame(out, columns=["element", "wave_A", "loggf", "ep", "jl", "eup", "ju", "source"])


def build(ges: pd.DataFrame, vald: pd.DataFrame) -> pd.DataFrame:
    from pipeline.gf_resolver import HFS_GAP
    rows = []
    for r in ges.itertuples():
        near = ges[(ges.element == r.element) & ((ges.wave_A - r.wave_A).abs() < 0.3)
                   & ((ges.lower_state_eV - r.lower_state_eV).abs() < 0.003)
                   & (ges.lower_j == r.lower_j) & (ges.upper_j == r.upper_j)]
        if len(near) != 1:
            continue
        v = vald[(vald.element == r.element) & ((vald.wave_A - r.wave_A).abs() < 0.3)
                 & ((vald.ep - r.lower_state_eV).abs() < 0.003)
                 & ((vald.eup - r.upper_state_eV).abs() < 0.003)
                 & (vald.jl == r.lower_j) & (vald.ju == r.upper_j)].sort_values("wave_A")
        if len(v) < 2 or v.wave_A.diff().max() > HFS_GAP:
            continue
        g = 10 ** v.loggf.to_numpy()
        if abs(float((v.wave_A * g).sum() / g.sum()) - r.wave_A) > CENTROID_TOL_A:
            continue
        f = np.round(g / g.sum(), 8)
        f[np.argmax(f)] += 1.0 - f.sum()
        rows += [(r.element, r.wave_A, r.lower_state_eV, r.lower_j, r.upper_j, w, round(x, 8), s)
                 for w, x, s in zip(v.wave_A, f, v.source)]
    from pipeline.hfs_overlay import COLUMNS
    return pd.DataFrame(rows, columns=COLUMNS)


def main(argv=None) -> int:
    from config.constants import ISPEC_DIR, codex_path
    from pipeline.hfs_overlay import OVERLAY
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--element", required=True)
    ap.add_argument("--vald-raw", type=Path, default=None)
    ap.add_argument("--ges", type=Path, default=None)
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args(argv)
    ges = pd.read_csv(a.ges or ISPEC_DIR / "input/linelists/transitions/GESv6_atom_hfs_iso.420_920nm/atomic_lines.tsv",
                      sep="\t", low_memory=False)
    ges = ges[ges.element.isin([f"{a.element} 1", f"{a.element} 2"])]
    vald = read_vald(a.vald_raw or Path(str(codex_path("data.vald_raw"))), a.element)
    new = build(ges, vald)
    n = new.groupby(["element", "parent_wave_A", "lower_state_eV"]).ngroups
    print(f"{a.element}: {len(ges)} GES rows, {len(vald)} VALD rows -> {n} lines split into {len(new)} components")
    if a.write:
        old = pd.read_csv(OVERLAY, sep="\t") if OVERLAY.exists() else new.iloc[0:0]
        old = old[old.element.str.split().str[0] != a.element]
        OVERLAY.parent.mkdir(parents=True, exist_ok=True)
        pd.concat([x for x in (old, new) if len(x)]).to_csv(OVERLAY, sep="\t", index=False, lineterminator="\n")
        print("wrote", OVERLAY.relative_to(ROOT))
    return 0


if __name__ == "__main__":
    sys.exit(main())
