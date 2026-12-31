#!/usr/bin/env python3
"""RYA-735: after new problem-line rows, re-stamp the cells those rows cannot have changed.

`run_matrix.registry_fingerprint` hashes every registry row in a cell's wavelength window, for
every element, so 41 Na rows (and the Zn, K, Mn rows merged with them) made every finished Na
cell stale. The registry acts after the fit: `derive_band_products` looks each fitted line up and
sets its in/out flag. A cell whose every line gets the same registry verdict from the old file
and the new one is therefore the same cell.

Two proofs per cell, or it is left stale and re-runs:
  1. today's inputs, with only the registry digest taken from the OLD file, reproduce the
     recorded hash -- so nothing but the registry moved;
  2. every line in the cell's own `*_lines.csv` has the same registry row in both files.
A pool recorded empty stays empty: rows only take lines out (a removed row refuses the run).

    python scripts/rya735_restamp_registry_rows.py --element Na --old-registry FILE [--apply]
      --affected OUT.csv   the lines whose verdict changed (the refit list for `--lines --patch`)
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from pipeline import problem_children as pc  # noqa: E402
from pipeline import run_matrix as rm  # noqa: E402

FIELDS = ("problem_class", "required_treatment", "status", "governing_tickets")


def digest(rows: list[dict]) -> str:
    return hashlib.sha256(json.dumps(rows, sort_keys=True).encode()).hexdigest()


def with_registry(rows: list[dict], registry: Path) -> list[dict]:
    """The same inputs, the registry row re-read from another file."""
    out, n = [], 0
    for r in rows:
        if r["kind"] == "registry_scoped":
            lo, hi = (float(x) for x in r["name"].rsplit("[", 1)[1].rstrip("]").split("-"))
            r, n = {**r, "digest": rm.registry_fingerprint(lo, hi, registry)}, n + 1
        out.append(r)
    if n != 1:
        raise SystemExit(f"expected one registry input, found {n}")
    return out


def table(path: Path):
    return pc.line_dispositions(registry=pd.read_csv(path, dtype=str, keep_default_na=False))


def verdict(tab, element: str, ion: str, wave: float) -> tuple | None:
    d = pc.disposition_for_line(element, ion, wave, table=tab)
    return None if d is None else tuple(str(d.get(f, "")) for f in FIELDS)


def cell_lines(root: Path, entry: dict) -> set[tuple[str, float]]:
    got = set()
    for a in entry.get("artifacts") or []:
        if a["path"].endswith("_lines.csv"):
            with (root / a["path"]).open(newline="", encoding="utf-8") as fh:
                got |= {(r["ion"], float(r["wavelength_air_A"])) for r in csv.DictReader(fh)}
    return got


def current_inputs(star: str, element: str) -> dict[str, list[dict]]:
    """cell key -> today's input rows, as the orchestrator itself computes them (a dry run)."""
    seen, real = {}, rm.input_fingerprints

    def spy(*a, **k):
        rows = real(*a, **k)
        seen[digest(rows)] = rows
        return rows
    rm.input_fingerprints = spy
    try:
        report = rm.run(star, element, dry_run=True)
    finally:
        rm.input_fingerprints = real
    out = {}
    for c in report["cells"]:
        k = "|".join([star, element, c["ion"], c["band"], c["instrument"], c["holding"],
                      c["engine"], c["route"], c["pool"]])
        if c.get("inputs_hash") in seen:
            out[k] = seen[c["inputs_hash"]]
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--star", default="solar")
    ap.add_argument("--element", required=True)
    ap.add_argument("--old-registry", type=Path, required=True)
    ap.add_argument("--affected", type=Path)
    ap.add_argument("--apply", action="store_true")
    a = ap.parse_args()
    old_t, new_t = table(a.old_registry), table(rm.PROBLEM_CHILDREN)
    mine = lambda t: {(r.ion, float(r.wavelength_air_A)) for r in t[t.element == a.element].itertuples()}
    gone = mine(old_t) - mine(new_t)
    if gone:
        raise SystemExit(f"refused: registry rows removed for {a.element}: {sorted(gone)}")
    ledger, empty = json.loads(rm.LEDGER.read_text()), rm.load_empty_pools()
    n = {"re-stamped": 0, "empty pools re-stamped": 0, "current": 0, "changed line": 0, "other input moved": 0}
    lines: set = set()
    for k, rows in current_inputs(a.star, a.element).items():
        want, was = digest(rows), digest(with_registry(rows, a.old_registry))
        if k in ledger:
            e = ledger[k]
            if e["inputs_hash"] == want:
                n["current"] += 1
            elif e["inputs_hash"] != was:
                n["other input moved"] += 1
                print(f"  left stale, another input moved: {k}")
            else:
                moved = {(i, w) for i, w in cell_lines(ROOT, e)
                         if verdict(old_t, a.element, i, w) != verdict(new_t, a.element, i, w)}
                lines |= moved
                n["changed line" if moved else "re-stamped"] += 1
                if not moved:
                    e["inputs"], e["inputs_hash"] = rows, want
        elif k in empty and empty[k]["inputs_hash"] == was != want:
            empty[k]["inputs_hash"] = want
            n["empty pools re-stamped"] += 1
    print(json.dumps(n, indent=1))
    print(f"{len(lines)} line(s) with a new verdict")
    if a.affected:
        with a.affected.open("w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["species", "wavelength_air_A"])
            w.writerows([f"{a.element} {i}", x] for i, x in sorted(lines))
    if a.apply:
        rm.LEDGER.write_text(json.dumps(ledger, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        rm._empty_pools_path().write_text(json.dumps(empty, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    else:
        print("(report only; --apply writes)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
