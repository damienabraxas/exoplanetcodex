#!/usr/bin/env python3
"""RYA-1282: Bride O41f grid vs corrected MULTI 2.3 O41f grid, node by node.

Both grids use the same O41f atom and the same MARCS atmospheres, so this
separates engine differences from atom differences in the GALAH comparison.
Only nodes converged in BOTH grids are compared, at identical A(O) values.

Metric per node: max |log10 b_bride - log10 b_multi| over the four 777 triplet
levels (3s 5S2, 3p 5P1,2,3) on log tau500 -3..0 (same window as the GALAH
comparison), plus the same over all 41 levels.
"""
import argparse
import glob
import json
import os

import numpy as np

TRIPLET = [5, 7, 8, 9]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bride", required=True, help="Bride npz dir")
    ap.add_argument("--multi", required=True, help="MULTI 2.3 npz dir")
    ap.add_argument("--galah-csv", help="optional amarsi_triplet_compare.csv to join")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    rows = []
    missing = 0
    for f in sorted(glob.glob(os.path.join(a.bride, "*.npz"))):
        mid = os.path.basename(f)[:-4]
        g = os.path.join(a.multi, mid + ".npz")
        if not os.path.exists(g):
            missing += 1
            continue
        B = np.load(f, allow_pickle=True)
        M = np.load(g, allow_pickle=True)
        assert np.allclose(B["logtau"], M["logtau"]), mid
        lt = B["logtau"]
        w = (lt >= -3.0) & (lt <= 0.0)
        mA = list(np.round(M["abundances"], 3))
        for i, A in enumerate(np.round(B["abundances"], 3)):
            if A not in mA:
                continue
            j = mA.index(A)
            if not (B["ok"][i] and M["ok"][j]):
                continue
            bb, bm = B["b"][i], M["b"][j]
            if np.any(bb <= 0) or np.any(bm <= 0) or not (np.all(np.isfinite(bb)) and np.all(np.isfinite(bm))):
                continue
            d = np.abs(np.log10(bb) - np.log10(bm))
            dt = d[TRIPLET][:, w]
            k = np.unravel_index(np.argmax(dt), dt.shape)
            rows.append(dict(model=mid, geom=mid[0], teff=float(B["teff"]), logg=float(B["logg"]),
                             feh=float(B["feh"]), A=float(A), trip_max=float(dt.max()),
                             trip_at_logtau=float(lt[w][k[1]]), all_max_phot=float(d[:, w].max()),
                             all_max=float(d.max())))
    out = dict(n_nodes=len(rows), bride_models_without_multi=missing)
    for geom in ("p", "s"):
        x = np.array([r["trip_max"] for r in rows if r["geom"] == geom])
        if len(x):
            out[geom] = dict(n=int(len(x)), median=float(np.median(x)), p90=float(np.percentile(x, 90)),
                             p99=float(np.percentile(x, 99)), max=float(x.max()))
    # by gravity class, spherical only (where GALAH disagrees most)
    out["s_by_logg"] = {}
    for lg in sorted({r["logg"] for r in rows if r["geom"] == "s"}):
        x = np.array([r["trip_max"] for r in rows if r["geom"] == "s" and r["logg"] == lg])
        out["s_by_logg"][str(lg)] = dict(n=int(len(x)), median=float(np.median(x)), max=float(x.max()))
    rows.sort(key=lambda r: -r["trip_max"])
    out["worst20"] = rows[:20]
    hot = [r for r in rows if r["teff"] == 6750 and r["logg"] == 1.0 and r["feh"] == 0.5]
    out["galah_worst_atmosphere_6750_1.0_+0.5"] = hot
    with open(a.out, "w") as fh:
        json.dump(out, fh, indent=1)
    with open(a.out.replace(".json", ".csv"), "w") as fh:
        keys = list(rows[0].keys())
        fh.write(",".join(keys) + "\n")
        for r in rows:
            fh.write(",".join(str(r[k]) for k in keys) + "\n")
    print(json.dumps({k: v for k, v in out.items() if k not in ("worst20", "galah_worst_atmosphere_6750_1.0_+0.5")}, indent=1))


if __name__ == "__main__":
    main()
