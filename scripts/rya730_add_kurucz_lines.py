#!/usr/bin/env python3
"""RYA-730: check every Kurucz Mn I / Mn II transition, and add the ones the Sun could show.

  python scripts/rya730_add_kurucz_lines.py [--apply]

Our lists were cut from VALD "Extract Stellar" output, which leaves out lines below a depth
threshold, so agreement with VALD cannot show that a theoretical line is missing. Kurucz's own
files (data/reference/kurucz/gf2500, gf2501: every line between known levels) have no such cut.

A transition is HELD BY US when a synthesis list (base or Mn overlay) has a row with the same lower
AND upper energy. Every other one gets a predicted central depth,
    log d = c - theta * EP + log gf + log(lambda / 5000 A),
fitted per ion to the depths VALD computed for the solar model on weak Mn lines (1501 Mn I, 470
Mn II; scatter 0.26 and 0.38 dex; valid for weak lines only). Above DEPTH_MIN and inside a band it is
added to the Mn overlay with Kurucz's gf and damping, one component (hyperfine structure does not
change the strength of a line this weak). The cut is ten times below a 0.3% line, so the scatter
cannot hide a usable one. All the others are written to data/audit/rya730/mn_kurucz_not_added.csv.gz
with the predicted depth and the reason.
"""
from __future__ import annotations

import gzip
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "scripts")]

from config.synth_bands import bands_for_element  # noqa: E402
from pipeline import nist_line_set as nis, published_line_add as pla  # noqa: E402
from pipeline.element_overlay import OVERLAY_STATUS, overlay_for  # noqa: E402
from rya730_add_missing_lines import base_list, clusters, plan_for  # noqa: E402

DEPTH_MIN = 3e-4
FIT = {"Mn I": (5.21, 1.233), "Mn II": (5.34, 0.895)}        # c, theta
FILES = {"Mn I": "gf2500", "Mn II": "gf2501"}
AUDIT = ROOT / "data/audit/rya730"


def read_kurucz(sp: str) -> pd.DataFrame:
    rows = []
    for t in gzip.open(ROOT / f"data/reference/kurucz/{FILES[sp]}.pos.gz", "rt"):
        lo, up = sorted([(float(t[24:36]), float(t[36:41])), (float(t[52:64]), float(t[64:69]))])
        w = float(t[0:11]) * 10
        if 3000.0 <= w <= 25000.0:
            rows.append((sp, w, float(t[11:18]), lo[0] / 8065.544, lo[1], up[0] / 8065.544, up[1],
                         float(t[80:86]), float(t[86:92]), float(t[92:98]), t[98:102].strip()))
    return pd.DataFrame(rows, columns="species w gf ep jl eu ju rad stark vdw ref".split())


def our_lines() -> pd.DataFrame:
    out = []
    for b in bands_for_element("Mn").values():
        for p in (Path(b.linelist), overlay_for(b.linelist)):
            if not p.exists() and p == Path(b.linelist):
                raise SystemExit(f"{p} is missing: build it first, or its lines would look absent")
            if p.exists():
                d = pd.read_csv(p, sep="\t", low_memory=False,
                                usecols=["element", "wave_A", "lower_state_eV", "upper_state_eV"])
                out.append(d[d.element.isin(["Mn 1", "Mn 2"])])
    return pd.concat(out).sort_values("wave_A")


def main() -> int:
    k = pd.concat([read_kurucz(s) for s in FILES], ignore_index=True)
    ours = our_lines()
    held = np.zeros(len(k), bool)
    near = np.full(len(k), np.inf)
    for sp, code in (("Mn I", "Mn 1"), ("Mn II", "Mn 2")):
        q = ours[ours.element == code]
        W, E, U = (q[c].to_numpy(float) for c in ("wave_A", "lower_state_eV", "upper_state_eV"))
        for r in k[k.species == sp].itertuples():
            h = 0.08 if r.w < 9000 else 1.2                  # wide IR hyperfine patterns
            a, b = np.searchsorted(W, [r.w - max(h, .15), r.w + max(h, .15)])
            e = np.abs(E[a:b] - r.ep) <= .005
            dw = np.abs(W[a:b] - r.w)
            held[r.Index] = (e & (np.abs(U[a:b] - r.eu) < .0025) & (dw <= h)).any()
            if e.any():
                near[r.Index] = dw[e].min()
    k["depth"] = [10 ** (FIT[r.species][0] - FIT[r.species][1] * r.ep + r.gf + np.log10(r.w / 5000))
                  for r in k.itertuples()]
    k["why"] = ""
    k.loc[k.depth < DEPTH_MIN, "why"] = f"predicted solar depth below {DEPTH_MIN}"
    k.loc[[base_list(w) is None for w in k.w], "why"] = "in no band: no solar spectrum we hold covers it"
    k.loc[(k.why == "") & (near <= .101), "why"] = ("same lower level within 0.10 A of a line we carry: "
                                                    "one canonical feature, not separable")
    k.loc[held, "why"] = "in our lists"
    add = k[k.why == ""]
    print(k.groupby("why").size().to_string())
    if "--apply" not in sys.argv:
        return 0
    plans = []
    for sp, g in add.groupby("species"):
        ion = sp.split()[1]
        recs = []
        for r in g.itertuples():
            c = nis.vald_record("Mn", ion, dict(w=r.w, gf=r.gf, ep=r.ep, eu=r.eu, j_low=r.jl, j_up=r.ju))
            c.update(damping_rad=r.rad, damping_stark=r.stark, damping_vdW=r.vdw)
            recs.append((r.w, c))
        # a cluster must not straddle two lists
        by: dict = {}
        for w, c in recs:
            by.setdefault(base_list(w), []).append(c)
        for cs in by.values():
            plans += [plan_for(sp, c, "KURUCZ_MN", f"data/reference/kurucz/{FILES[sp]}.pos.gz") for c in clusters(cs)]
    done = pla.apply(plans, citation={"KURUCZ_MN": {"citation": "Kurucz K07/K16 calculation (kurucz.harvard.edu)"}},
                     tier="KURUCZ", status=f"{OVERLAY_STATUS}_kurucz_rya730", at_centroid=True)
    (AUDIT / "mn_kurucz_added.json").write_text(json.dumps(
        [{x: v for x, v in p.items() if x != "_components"} for p in done], indent=0, default=str) + "\n")
    rest = k[~k.why.isin(["", "in our lists"])].drop(columns=["rad", "stark", "vdw"]).round(
        {"w": 3, "ep": 4, "eu": 4, "depth": 7})
    rest.to_csv(AUDIT / "mn_kurucz_not_added.csv.gz", index=False,
                compression={"method": "gzip", "mtime": 0})
    print(f"added {len(done)} canonical rows from {len(add)} transitions; {len(rest)} listed as not added")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
