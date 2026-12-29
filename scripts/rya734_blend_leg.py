#!/usr/bin/env python3
"""RYA-734 -- run the ORCH-wide blends leg (pipeline/blend_leg.py) on the accepted lines of
one element's published products, as a PATCH: one response per (band, holding, line), no
cell is re-run.

    python3 scripts/rya734_blend_leg.py --element K --lines-dir DIR --out OUT.json [--only 8505.107]

DIR holds the products' stored `<stem>_lines.csv` (the band_products archive). Each line is
measured at its own fitted 1D-LTE abundance in that holding.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "scripts")]


def accepted_lines(element: str, lines_dir: Path) -> dict:
    d = json.loads((ROOT / f"data/products/solar/{element}.json").read_text())
    out = {}
    for p in d["products"]:
        stem = os.path.basename(p["provenance"]["copied_to"]).replace("_products.csv", "")
        lf = lines_dir / f"{stem}_lines.csv"
        if not lf.exists():                     # a 1D-LTE product's stem omits its treatment
            lf = lines_dir / f"{stem}_{p['treatment']}_lines.csv"
        lte = lines_dir / f"{stem.split('_ENGINE')[0]}_1D-LTE_lines.csv"
        src = lte if lte.exists() else lf
        if not lf.exists() or not src.exists():
            continue
        acc = pd.read_csv(lf)
        acc = acc[acc.in_aggregate == True]                      # noqa: E712
        lte_df = pd.read_csv(src).set_index(pd.read_csv(src).wavelength_air_A.round(3))
        for w in acc.wavelength_air_A.round(3):
            key = (p["band"], p["instrument"], p["holding"], float(w))
            a = float(lte_df.loc[w, "abundance"]) if w in lte_df.index else float("nan")
            out.setdefault(key, {"own_A_1dlte": a, "products": []})["products"].append(
                {"selector": p["selector"], "treatment": p["treatment"], "A": p["A"]})
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--element", required=True)
    ap.add_argument("--lines-dir", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--tmp", default=None)
    ap.add_argument("--only", type=float, nargs="*")
    a = ap.parse_args()
    from config.synth_bands import bands_for_element
    from pipeline.blend_leg import line_blend_response
    from pipeline.nearuv_synth import build_solar_context
    cat = pd.read_csv(ROOT / "data/catalog/instrument_catalog.csv")
    Rof = {r.iloc[0]: float(r["resolving_power_max"]) for _, r in cat.iterrows()}
    bands = bands_for_element(a.element)
    lines = accepted_lines(a.element, a.lines_dir)
    done = json.loads(a.out.read_text()) if a.out.exists() else []
    have = {(r["band"], r["holding"], r["wavelength_air_A"]) for r in done}
    ctxs = {}
    for (band, inst, hold, w), info in sorted(lines.items(), key=lambda kv: (kv[0][0], kv[0][3])):
        if a.only and not any(abs(w - o) < 0.01 for o in a.only):
            continue
        if (band, hold, w) in have:
            continue
        cfg = bands[band]
        R = Rof[inst]
        if (band, R) not in ctxs:
            ctxs[(band, R)] = build_solar_context(a.element, R, linelist_file=str(cfg.linelist),
                                                  apply_canonical_gf=True, tmp_dir=a.tmp)
        own = info["own_A_1dlte"]
        if own != own:
            print(f"  skip {band} {hold} {w}: no 1D-LTE abundance", flush=True)
            continue
        t0 = time.time()
        r = line_blend_response(ctxs[(band, R)], a.element, w, float(cfg.half_width_A), own,
                                bool(cfg.use_molecules), a.tmp)
        r.update(band=band, instrument=inst, holding=hold, R=R, products=info["products"])
        done.append(r)
        a.out.write_text(json.dumps(done, indent=1))
        top = sorted(r["blenders"].items(), key=lambda kv: -abs(kv[1]["dA_dex"]))[:3]
        print(f"{band:12s} {hold:34s} {w:10.3f} A={own:.3f} sigma_blend={r['sigma_blend_dex']:.3f} "
              + " ".join(f"{s}:{v['dA_dex']:+.3f}" for s, v in top) + f"  ({time.time()-t0:.0f}s)",
              flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
