#!/usr/bin/env python
"""RYA-1420 G6 step 2a: how much light crosses between columns in the O I 777 triplet?

On the stride-2 STAGGER cube (rya1420_trace_cube.load, A(O) 8.7, the 1.5D NLTE populations),
J-bar of each triplet line at every grid point, profile-weighted by the line opacity in the
point's rest frame, from 24 rays (3 Gauss mu x 4 azimuths x up/down), computed twice with the
same solver: through the 3D cube, and column by column (plane-parallel, vertical velocity only).
The ratio J3D / J1.5D is the horizontal-transfer effect that the 1.5D statistical equilibrium
leaves out.

usage: [TRACE_STRIDE=2] rya1420_jbar.py EXTRACT_DIR OUT_DIR
"""
from __future__ import annotations

import json
import os
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / 'scripts'))

from rya1420_trace_cube import WIN, Scaled, load  # noqa: E402

BINS = np.arange(-4.0, 1.01, 0.5)


def main():
    extract, out = Path(sys.argv[1]), Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    from pipeline.bride_3d_synthesis import mean_line_intensity
    stride = int(os.environ.get('TRACE_STRIDE', 2))
    d = load(extract, stride=stride)
    n = d['chil'].shape[0]
    ny, nx = d['chil'].shape[1:3]
    lt = np.empty((n, ny, nx))
    for j, iy in enumerate(range(0, 80, stride)):
        for i, ix in enumerate(range(0, 80, stride)):
            lt[:, j, i] = np.load(extract / f'x{ix:02d}_y{iy:02d}.npz')['logtau500'][:n]
    chi = Scaled(d['chil'], d['chic'], d['wave'], d['wc'], 1.)
    eta = Scaled(d['etal'], d['etac'], d['wave'], d['wc'], 1.)
    kw = dict(windows=WIN, wave_air_A=d['wave'], dx=d['dx'], dy=d['dy'], vx=d['vx'], vy=d['vy'], vz=d['vz'])
    res = {}
    for name, pp in (('pp', True), ('3d', False)):
        t0 = time.perf_counter()
        res[name] = mean_line_intensity(chi, eta, d['z'], lambda k: d['chil'][k], plane_parallel=pp, **kw)
        print(json.dumps(dict(mode=name, seconds=round(time.perf_counter() - t0, 1))), flush=True)
    np.savez(out / 'jbar.npz', j3d=res['3d'], jpp=res['pp'], logtau500=lt, z=d['z'])
    r = res['3d'] / res['pp']
    rows = []
    for lo, hi in zip(BINS[:-1], BINS[1:]):
        m = (lt >= lo) & (lt < hi)
        if not m.any():
            continue
        row = dict(logtau500=[float(lo), float(hi)], npts=int(m.sum()))
        for i, (a, b) in enumerate(WIN):
            ri = r[..., i][m]
            row[f'{a:.1f}'] = dict(mean_ratio=round(float(res['3d'][..., i][m].mean() / res['pp'][..., i][m].mean()), 4),
                                   p10=round(float(np.percentile(ri, 10)), 4), p50=round(float(np.median(ri)), 4),
                                   p90=round(float(np.percentile(ri, 90)), 4))
        rows.append(row)
    summary = dict(meta={k: d[k] for k in ('dx', 'dy', 'trim_layer', 'trim_depth_km', 'ncol')}, rays=24,
                   bins=rows)
    (out / 'summary.json').write_text(json.dumps(summary, indent=1) + '\n')
    print(json.dumps(rows))


if __name__ == '__main__':
    main()
