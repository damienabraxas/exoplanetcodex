#!/usr/bin/env python3
"""RYA-730: does the plan reach EVERY line, in every band, with every engine?

  python scripts/rya730_trace_lines.py <dry-run report.json> [out.csv.gz]

A dry run counts cells, and a cell can be planned while a line sits outside its window or set (how
K and Li were called done with lines never fitted). This asks per line: is there a runnable cell
whose window holds the line and whose line set names it? Verdicts: PLANNED, HELD (every cell that
would hold it is held, with the reason), MISSING (no cell holds it).
"""
from __future__ import annotations

import collections
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from pipeline import line_coverage as lc  # noqa: E402
from pipeline.run_descriptor import line_set, set_derivation_csv  # noqa: E402

RUN = {"WOULD_RUN", "SKIP", "DONE"}


def main() -> int:
    cells = json.load(open(sys.argv[1]))["cells"]
    lines = lc.expected_lines("Mn")
    waves: dict = {}

    def members(pool: str, ion: str) -> np.ndarray:
        if (pool, ion) not in waves:
            name = pool[len("SET-"):].removesuffix("-FREECONT")
            row = line_set(name, "Mn", ion)
            waves[pool, ion] = (np.sort(pd.read_csv(ROOT / set_derivation_csv(row, "solar"))
                                        .wavelength_air_A.to_numpy(float)) if row else np.array([]))
        return waves[pool, ion]

    by: dict = collections.defaultdict(list)
    for c in cells:
        if c["pool"].startswith("SET-") and not c["pool"].endswith("-FREECONT"):
            by[c["ion"], c["band"], c["engine"]].append(c)
    engines = sorted({k[2] for k in by})
    out = []
    for ln in lines:
        w, ion, band = ln["wavelength_air_A"], ln["ion"], ln["band"]
        for e in engines:
            st, why = "MISSING", "no cell"
            if band is None:
                gap = lc._unobserved("solar", w)
                st, why = ("HELD", f"no spectrum: {gap}") if gap else ("MISSING", "no band")
            for c in by.get((ion, band, e), []):
                if not float(c["lo_A"]) <= w <= float(c["hi_A"]):
                    why = "outside every cell's window" if st == "MISSING" else why
                    continue
                m = members(c["pool"], ion)
                if not len(m) or np.abs(m - w).min() > 0.011:
                    continue
                if c["status"] in RUN:
                    st, why = "PLANNED", ""
                    break
                st, why = "HELD", f"{c['status']}: {c['reason']}"
            out.append((ln["species"], w, ln["gf_tier"], band or "none", e, st, why[:160]))
    d = pd.DataFrame(out, columns="species wave_A gf_tier band engine status why".split())
    print(len(lines), "lines")
    print(d.groupby(["band", "engine", "status"]).size().unstack(fill_value=0).to_string())
    bad = d[d.status == "MISSING"]
    print("MISSING:", len(bad), "line x engine;", bad.wave_A.nunique(), "wavelengths")
    print(bad.drop_duplicates(["species", "wave_A"]).head(25).to_string())
    print(d[d.status == "HELD"].groupby(["engine", "why"]).size().sort_values(ascending=False).head(25).to_string())
    if len(sys.argv) > 2:
        d.to_csv(sys.argv[2], index=False, compression={"method": "gzip", "mtime": 0})
    return 1 if len(bad) else 0


if __name__ == "__main__":
    raise SystemExit(main())
