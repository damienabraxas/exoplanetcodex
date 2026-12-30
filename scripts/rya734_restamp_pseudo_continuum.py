#!/usr/bin/env python3
"""RYA-734 -- put the measured `pseudo_continuum` component on live products in a
pseudo-continuum regime (near-UV; the violet gap band), without re-running a cell.

Ryan 2026-12-28 ("yes on 1 of course"): the violet strip was priced under the VIS policy, so
its products carried no pseudo-continuum term; the budget generator also wrote N/A on every
near-UV product. The generator now measures it (pipeline/pseudo_continuum_leg.py); this
applies it to the products already published. Each product's own per-line file supplies its
pool (accepted only if it REPRODUCES the product's A, as rya734_restamp_blends), the term is
measured at those lines, the N/A component is replaced, the document is re-assembled through
the contract and `publish_product.write_feed` restamps and gates the feed. No abundance
changes, and the published (Asplund) sigma does not carry this term.

    # 1. Sirius (Wallace atlas + holdings):  deltas
    python scripts/rya734_restamp_pseudo_continuum.py deltas  --element Mn --lines-dir DIR
    # 2. Mac or Sirius iSpec:                levers
    python scripts/rya734_restamp_pseudo_continuum.py levers  --element Mn --lines-dir DIR
    # 3. restamp
    python scripts/rya734_restamp_pseudo_continuum.py restamp --element Mn --lines-dir DIR [--dry-run]
"""
from __future__ import annotations

import argparse
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "scripts")]

import publish_product as pp  # noqa: E402
import rya1230_cno_budget as bud  # noqa: E402
from rya734_restamp_blends import _lines_file, _lte_of  # noqa: E402
from pipeline import pseudo_continuum_leg as pcl  # noqa: E402
from pipeline.band_policy import resolve_window  # noqa: E402
from pipeline.uncertainty_contract import assemble  # noqa: E402

REASON = ("RYA-734 (Ryan 2026-12-28, violet fix): pseudo_continuum measured -- RYA-846's "
          "two-reduction term (Wallace+2011 vs this holding) at the pool's own lines x the "
          "per-line lever; no line re-measured")


def _span(p: dict) -> tuple[float, float]:
    from config.synth_bands import GAP_BANDS, SYNTH_BANDS
    b = {**SYNTH_BANDS, **GAP_BANDS}[p["band"]]
    return float(b.lo_A), float(b.hi_A)


def targets(el: str, star: str):
    doc = pp.load(el, star)
    for p in doc["products"]:
        u = p.get("uncertainty") or {}
        c = next((c for c in u.get("components", []) if c["name"] == "pseudo_continuum"), None)
        if c is None or c["state"] != "N/A":
            continue
        if "pseudo" not in resolve_window(el, *_span(p)).continuum_treatment.lower():
            continue
        yield doc, p


def pool(p: dict, lines_dir: Path) -> tuple[list | None, str]:
    f = _lines_file(p, lines_dir)
    if f is None:
        return None, "no per-line file"
    df = pd.read_csv(f)
    acc = df[df["in_aggregate"] == True]                       # noqa: E712
    feats = bud._features(acc)
    fv = [float(np.mean([v for _, v in g])) for g in feats]
    if not fv or min(abs(float(s(fv)) - float(p["A"])) for s in (np.median, np.mean)) > 6e-4:
        return None, f"{f.name}: features do not reproduce A={p['A']}"
    #: the lever is the line's 1D synthesis response, evaluated at the line's 1D-LTE fit of the
    #: same set and holding (the blends leg's convention); a deck engine's file maps to it too,
    #: and a line that file lacks keeps this product's own fitted A
    import re
    lte_f = f.parent / re.sub(r"_(ENGINE-A-3DNLTE|ENGINE-A|ENGINE-B[^_]*|synth-[^_]+)_lines\.csv$",
                              "_1D-LTE_lines.csv", f.name)
    lte = _lte_of(lte_f if lte_f.exists() else f)
    own = acc.set_index(acc.wavelength_air_A.round(3))["abundance"].astype(float)
    out = []
    for w in acc["wavelength_air_A"]:
        k = round(float(w), 3)
        a = lte.get(k, np.nan)
        a = float(own[k] if (a is None or not np.isfinite(a)) else a)
        out.append((float(w), a))
    return out, f.name


def rebuild(p: dict, comp: dict) -> dict:
    """Swap the N/A component for the measured one; a new independent diagonal term."""
    u = p["uncertainty"]
    comps = [comp if c["name"] == "pseudo_continuum" else c for c in u["components"]]
    order = [c["name"] for c in comps if c["state"] in {"MEASURED", "DEFINED"}]
    old = dict(zip(u["covariance_order"], range(len(u["covariance_order"]))))
    cov = [[(u["covariance"][old[a]][old[b]] if a in old and b in old else 0.0) for b in order]
           for a in order]
    i = order.index("pseudo_continuum")
    cov[i][i] = comp["sigma_dex"] ** 2
    return assemble(u["scope"], comps, covariance=cov, covariance_source=u["covariance_source"],
                    assumptions=u["assumptions"], required_extra=u.get("required_extra", ()))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("step", choices=("deltas", "levers", "restamp"))
    ap.add_argument("--element", action="append", required=True)
    ap.add_argument("--lines-dir", type=Path, required=True)
    ap.add_argument("--star", default="solar")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    rc = 0
    for el in a.element:
        work, left, doc = [], [], None
        for doc, p in targets(el, a.star):
            lines, why = pool(p, a.lines_dir)
            (work if lines else left).append((p, lines if lines else why))
        print(f"== {el}: {len(work)} products to price, {len(left)} without a usable pool")
        for p, why in left:
            print(f"   LEFT {pp.key_of(p)}: {why}")
            rc = 1
        if a.step == "deltas":
            by = defaultdict(set)
            for p, lines in work:
                by[(p["band"], p["instrument"], p["holding"])] |= {w for w, _ in lines}
            for (band, inst, hold), ws in sorted(by.items()):
                n = pcl.measure_deltas(el, band, inst, hold, sorted(ws), star=a.star)
                print(f"   deltas {band} {hold}: {n} new of {len(ws)}")
        elif a.step == "levers":
            by = defaultdict(set)
            for p, lines in work:
                by[(p["band"], p["instrument"])] |= {(round(w, 3), round(A, 3)) for w, A in lines}
            for (band, inst), wa in sorted(by.items()):
                n = pcl.measure_levers(el, band, inst, sorted(wa), star=a.star)
                print(f"   levers {band} {inst}: {n} new of {len(wa)}", flush=True)
        else:
            done = []
            for p, lines in work:
                digest = p["uncertainty"]["scope"]["pool_sha256"]
                comp, owed = pcl.product_component(el, p["band"], p["instrument"], p["holding"],
                                                   lines, digest, star=a.star)
                if comp is None:
                    print(f"   LEFT {pp.key_of(p)}: {owed}")
                    rc = 1
                    continue
                old = (p.get("sigma_reported"), p.get("sigma_asplund"))
                p["uncertainty"] = rebuild(p, comp)
                p["sigma_reported"] = p["uncertainty"]["sigma_reported"]
                p["restamped_at"] = pp._now()
                p["restamp_reason"] = REASON
                done.append((pp.key_of(p), p["A"], old, comp["sigma_dex"], p["sigma_reported"]))
            for k, A, (s0, a0), s1, s2 in done:
                print(f"   A={A:.3f}  pseudo_continuum {s1:.3f}  587 total {s0} -> {s2}  "
                      f"asplund {a0}  {k}")
            if done and not a.dry_run:
                doc["version"] = pp.bump(doc["version"])
                doc["updated_at"] = pp._now()
                out = pp.STORE / a.star / f"{el}.json"
                pp.write_feed(out, doc)
                print(f"   wrote {out.relative_to(ROOT)} v{json.loads(out.read_text())['version']}")
    return rc


if __name__ == "__main__":
    sys.exit(main())
