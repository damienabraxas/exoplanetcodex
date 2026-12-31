#!/usr/bin/env python3
"""RYA-730: the synthesis line lists of the gap bands (config/synth_bands.yaml, gap_bands).

Same builder and same inputs as every VALD-built band list (`pipeline.nearuv_linelist.build` on
our solar hfs-ON extracts), so nothing about the physics is new; only the wavelengths are.
The violet list is large and regenerable, so it is git-ignored like the near-UV one and the
ORCH builds it when missing (`run_matrix.GENERATED_LINELISTS`); the IR ones are committed.

`--molecules` also writes the CH/CN/NH/OH lists of the gaps: iSpec's shipped molecular lists
start at 400 nm and ours (RYA-1207) stopped at 378, so 378-400 nm -- the CN 3883 band -- had no
molecular opacity, and CN stops at 1320 nm in the J band. They go into iSpec's molecules directory, beside the RYA-1207 ones.

    python scripts/rya730_build_gap_lists.py [--band violet] [--molecules]
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from config.constants import codex_path, ISPEC_DIR  # noqa: E402
from config.synth_bands import GAP_BANDS, GAP_SPECS  # noqa: E402
from pipeline import nearuv_linelist as nl  # noqa: E402

#: (extract, lo, hi): stretches the installed molecular lists leave empty. Each stops short of the
#: neighbouring band's windows (iSpec picks files by the range in their name), so a finished
#: element's synthesis reads exactly the files it read before.
MOLECULES = [("vald_solar_raw.txt", 3780.0, 4000.0),
             ("vald_solar_ir_9500_17000_hfson_raw.txt", 13200.0, 13490.0),
             ("vald_solar_ir_9500_17000_hfson_raw.txt", 14940.0, 15000.0),
             ("vald_solar_ir_17000_25000_hfson_raw.txt", 17500.0, 17590.0)]


def raw_path(name: str) -> Path:
    for d in (ROOT / "data" / "linelists", Path(str(codex_path("data.vald_raw")))):
        if (d / name).exists():
            return d / name
    raise SystemExit(f"VALD extract {name} not found")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--band", action="append", choices=sorted(GAP_BANDS))
    ap.add_argument("--molecules", action="store_true")
    a = ap.parse_args()
    for n in a.band or ([] if a.molecules else sorted(GAP_BANDS)):
        b = GAP_BANDS[n]
        out = b.linelist
        out.parent.mkdir(parents=True, exist_ok=True)
        # Lines just outside the band still absorb in its edge windows: keep 5 A each side.
        path, rep = nl.build(raw_path(GAP_SPECS[n]["raw"]), b.lo_A - 5.0, b.hi_A + 5.0, out_path=out)
        print(f"{n}: {rep['n_lines']} lines / {rep['n_species']} species "
              f"{rep['lo_A']:.2f}-{rep['hi_A']:.2f} A, {rep['n_failures']} malformed -> {path}")
    if a.molecules:
        for raw, lo, hi in MOLECULES:
            recs, _ = nl.read_band(raw_path(raw), lo, hi)
            rep = nl.write_molecular_bsyn(
                recs, Path(str(ISPEC_DIR)) / "input/linelists/turbospectrum/molecules", lo_A=lo, hi_A=hi)
            print(f"molecules {lo:.0f}-{hi:.0f} A:",
                  {k: (v["n_lines"], v["file"]) for k, v in rep["per_species"].items()})
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
