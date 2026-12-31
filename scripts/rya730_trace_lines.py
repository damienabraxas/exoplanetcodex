#!/usr/bin/env python3
"""RYA-730: does the plan reach EVERY line, in every band, with every engine?

  python scripts/rya730_trace_lines.py <dry-run report.json> [out.csv.gz]

A dry run counts cells, and a cell can be planned while a line sits outside its window or set (how
K and Li were called done with lines never fitted). This asks per line: is there a runnable cell
whose window holds the line and whose line set names it? Verdicts: PLANNED, HELD (every cell that
would hold it is held, with the reason), MISSING (no cell holds it), NOT IN LIST (a cell names it, but
the fitter's own matching cannot find it in the band's synthesis list: it would be dropped in silence).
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


def not_in_list(lines: list[dict]) -> set:
    """(species, wavelength) of every line the fitter would fail to find in its band's list, by the
    fitter's own three steps: nearest row, hfs centroid, merged physical line."""
    import contextlib
    import io
    import os

    from config.synth_bands import GAP_BANDS, SYNTH_BANDS
    from pipeline import abundances_derive as ad
    from scripts import derive_band_products as dbp
    os.environ["CODEX_ELEMENT"] = "Mn"
    bands, bad = {**SYNTH_BANDS, **GAP_BANDS}, set()
    by: dict = collections.defaultdict(list)
    for ln in lines:
        if ln["band"] is not None and ln["ion"] in ("I", "II"):
            by[str(bands[ln["band"]].linelist), ln["ion"]].append(ln)
    cg = pd.read_csv(ROOT / "data/linelists/canonical_gf.csv", low_memory=False,
                     usecols=["species", "wavelength_air_A", "excitation_potential_eV"])
    ep = {(r.species, r.wavelength_air_A): r.excitation_potential_eV
          for r in cg[cg.species.isin(["Mn I", "Mn II"])].itertuples()}
    lists: dict = {}
    for (path, ion), want in by.items():
        if path not in lists:
            with contextlib.redirect_stdout(io.StringIO()):
                lists[path] = ad._load_synth_resources(
                    path if Path(path).suffix else None, nlte_label_element="Mn")[0]
        ll, sp = lists[path], f"Mn {len(ion)}"
        idx = np.flatnonzero(np.char.strip(np.asarray(ll["element"]).astype(str)) == sp)
        w = np.asarray(ll["wave_A"], float)
        idx = idx[np.argsort(w[idx])]
        eps = {ln["wavelength_air_A"]: ep.get((ln["species"], ln["wavelength_air_A"]), np.nan) for ln in want}
        if not len(idx):
            bad |= {(ln["species"], ln["wavelength_air_A"]) for ln in want}
            continue
        keep, miss = dbp._match_into_list(np.array(sorted(eps)), w[idx], idx, tol_A=0.005)
        got, still = dbp._match_hfs_centroids([x for x, _ in miss], [eps[x] for x, _ in miss], ll, sp, 0.005)
        _, miss = dbp._match_physical_lines([m for m in miss if m[0] in still], eps, keep + got, ll, sp)
        bad |= {(f"Mn {ion}", x) for x, _ in miss}
    return bad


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
    lost = not_in_list(lines)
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
                if (ln["species"], w) in lost:
                    st, why = "NOT IN LIST", "the fitter cannot match it to a synthesis row"
                    break
                if c["status"] in RUN:
                    st, why = "PLANNED", ""
                    break
                st, why = "HELD", f"{c['status']}: {c['reason']}"
            out.append((ln["species"], w, ln["gf_tier"], band or "none", e, st, why[:160]))
    d = pd.DataFrame(out, columns="species wave_A gf_tier band engine status why".split())
    print(len(lines), "lines")
    print(d.groupby(["band", "engine", "status"]).size().unstack(fill_value=0).to_string())
    bad = d[d.status.isin(["MISSING", "NOT IN LIST"])]
    print("MISSING or NOT IN LIST:", len(bad), "line x engine;", bad.wave_A.nunique(), "wavelengths")
    print(bad.drop_duplicates(["species", "wave_A"]).head(25).to_string())
    print(d[d.status == "HELD"].groupby(["engine", "why"]).size().sort_values(ascending=False).head(25).to_string())
    if len(sys.argv) > 2:
        d.to_csv(sys.argv[2], index=False, compression={"method": "gzip", "mtime": 0})
    return 1 if len(bad) else 0


if __name__ == "__main__":
    raise SystemExit(main())
