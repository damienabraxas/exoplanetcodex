#!/usr/bin/env python
"""RYA-1420 stage 2: rest-frame O I 777 opacity and emissivity per STAGGER column, native layers.

For each column of the stride-2 (40 x 40) grid: the 1.5D NLTE departure coefficients at
A(O) = 8.7 (80-point log tau500 grid, rya1282_stagger_disc_centre.py) are interpolated onto the
column's native layers by its own log tau500 (measured: +0.0013 dex at disk centre, 19 columns),
and bride_3d_synthesis.column_opacity extracts chi, eta (line grid, 7770.0-7777.5 A air at
0.01 A) and the continuum (6 wavelengths). Other A(O) are made in stage 3 by scaling the line
part with b fixed (measured: 0.003 dex at A +- 0.1).

usage: rya1420_extract_opacity.py POPS_DIR OUT_DIR WORKER NWORKERS [--stride 2] [--offset 0]
       [--direct-abundance A]   (validation only: extract at A with the b(8.7) populations)
"""
from __future__ import annotations

import argparse
from dataclasses import replace
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(Path.home() / 'bride_rya1118'))

MARCS_SUN = 'p5750_g+4.5_m0.0_t01_st_z+0.00_a+0.00_c+0.00_n+0.00_o+0.00_r+0.00_s+0.00'
WAVE = np.round(np.arange(7770.0, 7777.5 + 1e-9, 0.01), 3)
CONT = np.array([7769.5, 7771.2, 7773.0, 7774.8, 7776.5, 7778.0])
A_POPS = 8.7


def main():
    p = argparse.ArgumentParser()
    p.add_argument('pops', type=Path)
    p.add_argument('out', type=Path)
    p.add_argument('worker', type=int)
    p.add_argument('nworkers', type=int)
    p.add_argument('--stride', type=int, default=2)
    p.add_argument('--offset', type=int, default=0)
    p.add_argument('--columns', nargs='*', default=[])
    p.add_argument('--direct-abundance', type=float)
    a = p.parse_args()
    from multi3d_read import read_atmos_multi3d
    from config.constants import require_codex_path
    from pipeline.bride_3d_synthesis import column_opacity, interpolate_departures
    from pipeline.bride_columns import column_context, continuum_logtau, extend_collisions, stagger_column
    from pipeline.o_departure_grid import _atom, _load_model
    sys.path.insert(0, str(ROOT / 'scripts'))
    from run_bride_stagger_columns import SNAPSHOT, SNAPSHOT_LOGG
    base = Path(require_codex_path('engines.bride_eval'))
    cube = read_atmos_multi3d(str(base / f'mesh.{SNAPSHOT}'), str(base / f'atm3d.{SNAPSHOT}'))
    ny, nx = cube['temperature'].shape[1:]
    cols = [tuple(int(v) for v in c.split(',')) for c in a.columns] or \
        [(ix, iy) for iy in range(a.offset, ny, a.stride) for ix in range(a.offset, nx, a.stride)]
    A = A_POPS if a.direct_abundance is None else a.direct_abundance
    ab = np.array(_load_model(MARCS_SUN)['abundances_dex'], float); ab[7] = A
    a.out.mkdir(parents=True, exist_ok=True)
    tag = '' if a.direct_abundance is None else f'_A{A:.2f}'
    log = a.out / f'worker{a.worker}{tag}.jsonl'
    for ix, iy in cols[a.worker::a.nworkers]:
        name = a.out / f'x{ix:02d}_y{iy:02d}{tag}.npz'
        if name.exists():
            continue
        t0 = time.perf_counter()
        rec = dict(ix=ix, iy=iy, A=A)
        try:
            src = a.pops / f'x{ix:02d}_y{iy:02d}_A{A_POPS:.2f}.npz'
            b80 = np.load(src)['b']
            col = stagger_column(cube, ix, iy)
            atom = replace(_atom(), abundance=A)
            if col['temperature_K'].max() > 1e4:
                atom = extend_collisions(atom, col['temperature_K'].max() * 1.0001, 'loglin')
            lt = continuum_logtau(col, atom, abundances_dex=ab, logg_cgs=SNAPSHOT_LOGG)
            b = interpolate_departures(b80, np.linspace(-6., 2., 80), lt)
            nstar = np.array(column_context(col, atom, ng=False, abundances_dex=ab, logg_cgs=SNAPSHOT_LOGG,
                                            vturb_m_s=0., rays=3).activeAtoms[0].nStar)
            chi, eta, chic, etac = column_opacity(col, atom, b * nstar, abundances_dex=ab, logg_cgs=SNAPSHOT_LOGG,
                                                  wave_air_A=WAVE, cont_air_A=CONT)
            np.savez(name, chi=chi.T.astype(np.float32), eta=eta.T.astype(np.float32),
                     chic=chic.T.astype(np.float32), etac=etac.T.astype(np.float32),
                     logtau500=np.asarray(lt, np.float32), wave_air_A=WAVE, cont_air_A=CONT)
            rec['status'] = 'OK'
        except Exception as e:   # keep every failure
            rec.update(status='FAILED', error=f'{type(e).__name__}: {e}')
        rec['seconds'] = round(time.perf_counter() - t0, 1)
        with log.open('a') as f:
            f.write(json.dumps(rec) + '\n')
        print(json.dumps(rec), flush=True)


if __name__ == '__main__':
    main()
