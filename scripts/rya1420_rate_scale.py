#!/usr/bin/env python
"""RYA-1420 G6 coupling, between rounds: per-column rate scale files from a J-bar run.

From rya1420_jbar.py's jbar.npz (J-bar 3D and plane-parallel, same solver, for the three 777
lines at every grid point of the trimmed cube), r = J3D / J1.5D is moved onto each column's
80-point log tau500 SE grid (-6..+2; linear in log tau, held at the nearest value outside the
cube's range) and written as OUT/xNN_yNN.npz with i, j (the lines' level indices in the Bride
O atom, checked against lambda0 when the round was set up, 12-14) and r (3, 80).

usage: rya1420_rate_scale.py JBAR_DIR OUT_DIR [--stride 2]
       rya1420_rate_scale.py compare OLD_DIR NEW_DIR      (max |r_new - r_old| over columns)
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

#: window order of rya1420_trace_cube.WIN -> (lower, upper) level of the line; vacuum lambda0 nm
TRIPLET = ((5, 9, 777.408), (5, 8, 777.630), (5, 7, 777.753))
SE_GRID = np.linspace(-6., 2., 80)


def build(jbar_dir: Path, out: Path, stride: int):
    z = np.load(jbar_dir / 'jbar.npz')
    r, lt = z['j3d'] / z['jpp'], z['logtau500']
    if not np.all(np.isfinite(r)) or r.min() <= 0:
        raise ValueError('Non-positive or non-finite J-bar ratio')
    out.mkdir(parents=True, exist_ok=True)
    ny, nx = r.shape[1:3]
    for j in range(ny):
        for i in range(nx):
            l = lt[:, j, i]
            if not np.all(np.diff(l) > 0):
                raise ValueError(f'log tau not increasing in column {i},{j}')
            rr = np.array([np.interp(SE_GRID, l, r[:, j, i, w]) for w in range(len(TRIPLET))])
            np.savez(out / f'x{i * stride:02d}_y{j * stride:02d}.npz', i=[t[0] for t in TRIPLET],
                     j=[t[1] for t in TRIPLET], lambda0_nm=[t[2] for t in TRIPLET], r=rr, logtau500=SE_GRID)
    print(json.dumps(dict(columns=ny * nx, r_min=float(r.min()), r_max=float(r.max()))))


def compare(old: Path, new: Path):
    d = [float(np.max(abs(np.load(f)['r'] - np.load(old / f.name)['r']))) for f in sorted(new.glob('x*_y*.npz'))]
    print(json.dumps(dict(columns=len(d), max_abs_change=max(d), p90=float(np.percentile(d, 90)))))


def main():
    if len(__import__('sys').argv) > 1 and __import__('sys').argv[1] == 'compare':
        p = argparse.ArgumentParser(); p.add_argument('cmd'); p.add_argument('old', type=Path); p.add_argument('new', type=Path)
        a = p.parse_args(); compare(a.old, a.new); return
    p = argparse.ArgumentParser()
    p.add_argument('jbar', type=Path); p.add_argument('out', type=Path); p.add_argument('--stride', type=int, default=2)
    a = p.parse_args()
    build(a.jbar, a.out, a.stride)


if __name__ == '__main__':
    main()
