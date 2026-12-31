#!/usr/bin/env python3
"""Carry finished, unpublished orchestrator cells from one host to another (RYA-730).

A cell's identity (`run_matrix.input_fingerprints`) is made of content digests, so a cell built
on the Mac is the same cell on Sirius. What the other host needs is the cell's ledger entry, the
files it wrote, and the record of pools found empty. Nothing is recomputed or judged here: the
receiving host's own run decides whether each cell is current (SKIP) or owed.

    pack   --element Mn --out DIR            (in the worktree that ran the cells)
    merge  --from DIR [--from DIR ...]       (in the worktree that publishes); --apply writes

Merge rules:
  * every incoming file must match the digest its ledger entry recorded, or nothing is written;
  * a cell already here at the same inputs hash with its files intact is KEPT;
    (a re-run after a fix in code the hash does not cover has that same hash: --rebuilt takes
    it when it is the later build);
  * a cell here at another inputs hash is replaced only by a later build;
  * an incoming file never overwrites different bytes that a kept cell owns.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ORCH = Path("data/results/orchestrator")
LEDGER, EMPTY = ORCH / "inputs_hashes.json", ORCH / "empty_pools.json"


def _sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def _load(p: Path) -> dict:
    return json.loads(p.read_text(encoding="utf-8")) if p.exists() else {}


def _dump(p: Path, d: dict) -> None:
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(d, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def _safe(rel: str) -> str:
    p = Path(rel)
    if p.is_absolute() or ".." in p.parts:
        raise SystemExit(f"refused: artifact path {rel!r} leaves the worktree")
    return rel


def intact(root: Path, entry: dict) -> bool:
    arts = entry.get("artifacts") or []
    return bool(arts) and all((root / _safe(a["path"])).is_file()
                              and _sha(root / a["path"]) == a["sha256"] for a in arts)


def pack(root: Path, out: Path, star: str, element: str, engines: list[str]) -> dict:
    want = lambda k: (k.split("|")[:2] == [star, element]
                      and (not engines or k.split("|")[6] in engines))
    # Published cells travel by git (feed + ledger). A published cell measured again keeps its
    # `products` record, so its files say whether this host holds a build to carry (RYA-735: the
    # Na re-run's VIS cells were left behind and October's values would have stayed).
    cells = {k: e for k, e in _load(root / LEDGER).items()
             if want(k) and (not e.get("products") or intact(root, e))}
    stale = sorted(k for k, e in cells.items() if not intact(root, e))
    for k in stale:
        del cells[k]
    out.mkdir(parents=True, exist_ok=False)
    files = {_safe(a["path"]) for e in cells.values() for a in e["artifacts"]}
    for rel in sorted(files):
        dst = out / "files" / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(root / rel, dst)
    _dump(out / "cells.json", cells)
    _dump(out / "empty_pools.json", {k: e for k, e in _load(root / EMPTY).items() if want(k)})
    return {"cells": len(cells), "files": len(files), "not_intact": stale}


def merge(root: Path, sources: list[Path], apply: bool, rebuilt: bool = False) -> dict:
    ledger, empty = _load(root / LEDGER), _load(root / EMPTY)
    here = {k: (e["inputs_hash"], intact(root, e)) for k, e in ledger.items()}
    take: dict[str, tuple[Path, dict]] = {}
    kept, older, new_empty = [], [], {}
    for src in sources:
        for k, e in _load(src / "cells.json").items():
            for a in e["artifacts"]:
                f = src / "files" / _safe(a["path"])
                if not f.is_file() or _sha(f) != a["sha256"]:
                    raise SystemExit(f"refused: {src}: {a['path']} does not match its ledger digest")
            cur = take[k][1] if k in take else ledger.get(k)
            if k not in take and k in here and here[k] == (e["inputs_hash"], True) \
                    and not (rebuilt and e["recorded_at"] > ledger[k]["recorded_at"]):
                kept.append(k)
            elif cur is not None and (k in take or here[k][1]) \
                    and cur["recorded_at"] >= e["recorded_at"]:
                older.append(k)
            else:
                take[k] = (src, e)
        for k, e in _load(src / "empty_pools.json").items():
            if k not in empty or empty[k]["at"] < e["at"]:
                new_empty[k] = e
    # digests that must survive: every file of every intact cell we do not replace
    owned = {a["path"]: (a["sha256"], k) for k, e in ledger.items()
             if k not in take and here[k][1] for a in e.get("artifacts") or []}
    incoming: dict[str, str] = {}
    for k, (src, e) in take.items():
        for a in e["artifacts"]:
            if owned.get(a["path"], (a["sha256"],))[0] != a["sha256"]:
                raise SystemExit(f"refused: {a['path']} of {k} would overwrite a file of "
                                 f"{owned[a['path']][1]}")
            if incoming.setdefault(a["path"], a["sha256"]) != a["sha256"]:
                raise SystemExit(f"refused: two incoming cells disagree on {a['path']}")
    if apply:
        for src, e in take.values():
            for a in e["artifacts"]:
                dst = root / a["path"]
                dst.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(src / "files" / a["path"], dst)
        ledger.update({k: e for k, (_, e) in take.items()})
        empty.update(new_empty)
        _dump(root / LEDGER, ledger)
        _dump(root / EMPTY, empty)
    return {"taken": sorted(take), "kept": sorted(kept), "older": sorted(older),
            "empty_pools": len(new_empty), "files": len(incoming), "applied": apply}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("--root", type=Path, default=ROOT, help="worktree to read or write (default: this one)")
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("pack")
    p.add_argument("--star", default="solar")
    p.add_argument("--element", required=True)
    p.add_argument("--engine", action="append", default=[])
    p.add_argument("--out", type=Path, required=True)
    m = sub.add_parser("merge")
    m.add_argument("--from", dest="src", type=Path, action="append", required=True)
    m.add_argument("--rebuilt", action="store_true",
                   help="also replace a cell at the same inputs hash by a later build of it")
    m.add_argument("--apply", action="store_true")
    a = ap.parse_args(argv)
    if a.cmd == "pack":
        r = pack(a.root, a.out, a.star, a.element, a.engine)
        print(f"packed {r['cells']} cells, {r['files']} files -> {a.out}")
        for k in r["not_intact"]:
            print(f"  NOT PACKED (its files changed or are gone): {k}")
        return 3 if r["not_intact"] else 0
    r = merge(a.root, a.src, a.apply, a.rebuilt)
    print(f"{'merged' if a.apply else 'would merge'} {len(r['taken'])} cells, {r['files']} files, "
          f"{r['empty_pools']} empty pools; kept {len(r['kept'])} already here, "
          f"{len(r['older'])} incoming older than the build here")
    return 0


if __name__ == "__main__":
    sys.exit(main())
