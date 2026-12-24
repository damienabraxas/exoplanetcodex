#!/usr/bin/env python3
"""Extract one star's departures from a Gerber deck for a host without room for it (RYA-730).

    python scripts/extract_gerber_departures.py --element Mn --teff 5772 --logg 4.44 --feh 0.0 --out DIR

Run where the deck is. Writes the vendor interpolator's own output for every A(X) from the deck's
first to its last value in the synthesis cache's 0.05 dex steps, and `<El>.json` naming the grid,
the atmosphere and each file's sha256. Read back by `gerber_nlte._from_extract`
(CODEX_GERBER_EXTRACT=DIR), which refuses any node not listed.
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--element", required=True)
    ap.add_argument("--teff", type=float, required=True)
    ap.add_argument("--logg", type=float, required=True)
    ap.add_argument("--feh", type=float, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    from pipeline import gerber_nlte as g
    from pipeline.synth_cache import STEP_A
    grid = f"{g.GT}/{g.DECKS[a.element]['grid']}"
    if not os.path.exists(grid):
        raise SystemExit(f"{grid} is not on this host: run where the deck is")
    axis = g.abundance_axis(a.element)
    a.out.mkdir(parents=True, exist_ok=True)
    nodes = {}
    for i in range(int(round((axis[-1] - axis[0]) / STEP_A)) + 1):
        A = round(axis[0] + i * STEP_A, 2)
        src = g._interpolate_once(a.element, "solar", a.teff, a.logg, a.feh, A, g.default_workdir())
        name = f"{a.element}_{A:.2f}.dat"
        shutil.copyfile(src, a.out / name)
        nodes[f"{a.teff:.0f}/{a.logg:+.2f}/{a.feh:+.2f}/{A:.2f}"] = {
            "file": name, "sha256": g._sha256(a.out / name)}
    atm = g.deck_atmosphere(a.element)
    (a.out / f"{a.element}.json").write_text(json.dumps({
        "element": a.element, "grid": g.DECKS[a.element]["grid"],
        "grid_bytes": os.path.getsize(grid), "atmosphere": os.path.basename(atm),
        "atmosphere_sha256": g._sha256(atm), "script": "scripts/extract_gerber_departures.py",
        "nodes": nodes}, indent=1) + "\n", encoding="utf-8")
    print(f"{len(nodes)} departure files in {a.out}")


if __name__ == "__main__":
    main()
