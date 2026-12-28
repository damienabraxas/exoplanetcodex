#!/usr/bin/env python3
"""RYA-734 -- put the measured `blends` component on every live product of an element.

Ryan 2026-12-28: "extend the blends leg ORCH-wide and rerun K and Li, but only the lines that
need it, this is a patch not a full run". The budget generator (`rya1230_cno_budget.build`)
now measures the blends leg itself (`pipeline/blend_leg.py`); this applies it to the products
already published, without re-running a cell: each product's own per-line file supplies its
pool (accepted only if it REPRODUCES the product's A), the per-line responses come from
`data/reference/blend_leg/<star>_<El>.csv` (measured where missing), the `blends` component
replaces the N/A one, the document is re-assembled through the contract, and
`publish_product.write_feed` restamps and gates the feed. No abundance changes.

    python scripts/rya734_restamp_blends.py --element K --lines-dir DIR [--dry-run]
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "scripts")]

import publish_product as pp  # noqa: E402
import rya1230_cno_budget as bud  # noqa: E402
from pipeline import blend_leg  # noqa: E402
from pipeline.uncertainty_contract import assemble  # noqa: E402

REASON = ("RYA-734 (Ryan 2026-12-28, 'extend the blends leg ORCH-wide'): blends measured -- each "
          "blending element offset by its Asplund+2021 sigma, per pool line; no line re-measured")


def _lines_file(p: dict, lines_dir: Path) -> Path | None:
    stem = Path((p.get("provenance") or {}).get("copied_to") or "").name
    if not stem.endswith("_products.csv"):
        return None
    for f in (lines_dir / stem.replace("_products.csv", "_lines.csv"),
              lines_dir / stem.replace("_products.csv", f"_{p['treatment']}_lines.csv")):
        if f.exists():                          # a 1D-LTE product's stem omits its treatment
            return f
    return None


def _lte_of(f: Path) -> pd.Series:
    import re
    lte = f.parent / re.sub(r"_(ENGINE-A-3DNLTE|ENGINE-A|ENGINE-B[^_]*)_lines\.csv$",
                            "_1D-LTE_lines.csv", f.name)
    d = pd.read_csv(lte if lte.exists() else f)
    return d.set_index(d.wavelength_air_A.round(3))["abundance"].astype(float)


def blends_for(p: dict, lines_dir: Path) -> tuple[dict | None, str]:
    f = _lines_file(p, lines_dir)
    if f is None:
        return None, "no per-line file"
    df = pd.read_csv(f)
    acc = df[df["in_aggregate"] == True]                       # noqa: E712
    feats = bud._features(acc)
    statistic = np.median
    fv = [float(np.mean([v for _, v in g])) for g in feats]
    if not fv or abs(float(statistic(fv)) - float(p["A"])) > 6e-4:
        statistic = np.mean
        if not fv or abs(float(statistic(fv)) - float(p["A"])) > 6e-4:
            return None, f"{f.name}: features do not reproduce A={p['A']}"
    digest = p["uncertainty"]["scope"]["pool_sha256"]
    comp, miss = blend_leg.product_component(p["element"], p["band"], p["holding"], feats,
                                             statistic, digest)
    if miss:
        lte = _lte_of(f)
        blend_leg.measure_lines(p["element"], p["band"], p["instrument"], p["holding"],
                                [(w, float(lte.get(round(w, 3), np.nan))) for w in miss])
        comp, miss = blend_leg.product_component(p["element"], p["band"], p["holding"], feats,
                                                 statistic, digest)
    if comp is None:
        return None, f"responses missing for {miss}"
    comp["evidence"]["lines_file"] = f.name
    return comp, f.name


def rebuild(p: dict, comp: dict) -> dict:
    """Swap the N/A blends component for the measured one; it enters the covariance as a new
    independent diagonal term (blending elements are independent of every other term)."""
    u = p["uncertainty"]
    comps = [comp if c["name"] == "blends" else c for c in u["components"]]
    order = [c["name"] for c in comps if c["state"] in {"MEASURED", "DEFINED"}]
    old = dict(zip(u["covariance_order"], range(len(u["covariance_order"]))))
    cov = [[(u["covariance"][old[a]][old[b]] if a in old and b in old else 0.0) for b in order]
           for a in order]
    i = order.index("blends")
    cov[i][i] = comp["sigma_dex"] ** 2
    return assemble(u["scope"], comps, covariance=cov, covariance_source=u["covariance_source"],
                    assumptions=u["assumptions"], required_extra=u.get("required_extra", ()))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--element", action="append", required=True)
    ap.add_argument("--lines-dir", type=Path, required=True)
    ap.add_argument("--star", default="solar")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    rc = 0
    for el in a.element:
        doc = pp.load(el, a.star)
        done, left = [], []
        for p in doc["products"]:
            u = p.get("uncertainty") or {}
            b = next((c for c in u.get("components", []) if c["name"] == "blends"), None)
            if b is None or b["state"] != "N/A":
                continue
            comp, why = blends_for(p, a.lines_dir)
            if comp is None:
                left.append((pp.key_of(p), why))
                continue
            old = (p.get("sigma_reported"), p.get("sigma_asplund"))
            p["uncertainty"] = rebuild(p, comp)
            p["sigma_reported"] = p["uncertainty"]["sigma_reported"]
            p["restamped_at"] = pp._now()
            p["restamp_reason"] = REASON
            done.append((pp.key_of(p), p["A"], old, comp["sigma_dex"], p["sigma_reported"]))
        print(f"== {el}: {len(done)} restamped, {len(left)} left")
        for k, A, (s0, a0), s1, s2 in done:
            print(f"   A={A:.3f}  blends {s1:.3f}  587 total {s0} -> {s2}  asplund {a0}  {k}")
        for k, why in left:
            print(f"   LEFT {k}: {why}")
        if left:
            rc = 1
        if done and not a.dry_run:
            doc["version"] = pp.bump(doc["version"])
            doc["updated_at"] = pp._now()
            out = pp.STORE / a.star / f"{el}.json"
            pp.write_feed(out, doc)
            print(f"   wrote {out.relative_to(ROOT)} v{json.loads(out.read_text())['version']}")
    return rc


if __name__ == "__main__":
    sys.exit(main())
