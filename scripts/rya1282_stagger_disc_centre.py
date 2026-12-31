#!/usr/bin/env python
"""RYA-1282 (12-03): Bride G5 1.5D, solar O I 777 triplet at disk centre on the held STAGGER snapshot.

Each selected column of t5777g44m0005_00091 is solved as an independent plane-parallel NLTE
atmosphere (O41f atom, the same atom and solar mix as the 1D centre-to-limb test) at several
A(O), resampled to the speedtest's fixed log tau500 grid (80 points, -6..+2), collision tables
above 10000 K extended by the declared 'loglin' rule. Vertical velocity kept (mu = 1 needs no
horizontal velocity). Per column and A(O): the mu = 1 line and continuum intensity, NLTE and
LTE (populations = nStar). The analysis averages the intensities over columns (equal area)
before the EW, and inverts Pereira+2009b's mu = 0.999 EWs.

This is disk centre only (1.5D: no horizontal transfer); the limb needs G6.

usage: rya1282_stagger_disc_centre.py OUT_DIR WORKER NWORKERS [--stride 8] [--offset N] [--columns ix,iy ...]
       [--abundances 8.6 8.7 8.8] [--npts 80 | 0 (native)] [--extension loglin|clamp] [--native-fallback]

--native-fallback (RYA-1420): a column that does not span the grid, its base above the grid's bottom
(log tau500 < +2, e.g. (78,18) at 1.842) or its top below the grid's top (> -6, e.g. (21,8) at -5.85),
is solved on its native layers and its b moved to the grid (linear in log b, held beyond the column's
ends: b ~ 1 at the base; the top 0.15 dex lies far above where the 777 lines form); the spectra are
the native solve's. Recorded as 'native' in
the jsonl and as a provenance string in the npz.
"""
from __future__ import annotations

import argparse
import json
from dataclasses import replace
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

MARCS_SUN = 'p5750_g+4.5_m0.0_t01_st_z+0.00_a+0.00_c+0.00_n+0.00_o+0.00_r+0.00_s+0.00'


def lte_spectrum(col, atom, ab, logg, vac):
    from pipeline.bride_columns import column_context, converge_continuum, converge_radiation
    kw = dict(abundances_dex=ab, logg_cgs=logg, vturb_m_s=0., rays=3)
    probe = column_context(col, atom, ng=False, **kw)
    nstar = np.array(probe.activeAtoms[0].nStar)
    ctx = column_context(col, atom, ng=False, fixed_populations=nstar, **kw)
    converge_radiation(ctx)
    line = np.asarray(ctx.compute_rays(wavelengths=vac, mus=1.0)).ravel()
    cc = column_context(col, atom, ng=False, fixed_populations=nstar, continuum_only=True, **kw)
    converge_continuum(cc)
    return line, np.asarray(cc.compute_rays(wavelengths=vac, mus=1.0)).ravel()


def main():
    p = argparse.ArgumentParser()
    p.add_argument('out', type=Path)
    p.add_argument('worker', type=int)
    p.add_argument('nworkers', type=int)
    p.add_argument('--stride', type=int, default=8)
    p.add_argument('--abundances', type=float, nargs='+', default=[8.6, 8.7, 8.8])
    p.add_argument('--npts', type=int, default=80, help='0 = the native snapshot layers, no resampling')
    p.add_argument('--offset', type=int, help='first column index (default stride // 2)')
    p.add_argument('--columns', nargs='*', default=[], help='explicit ix,iy pairs (replace the stride set)')
    p.add_argument('--extension', choices=['loglin', 'clamp'], default='loglin')
    p.add_argument('--warm-start', type=Path, help='RYA-1420: start from b in DIR/xNN_yNN_A<A>.npz (same grid)')
    p.add_argument('--rate-scale', type=Path,
                   help='RYA-1420: DIR/xNN_yNN.npz with i, j, r (ntrans, ndepth): J-bar(3D)/J-bar(1.5D) per line')
    p.add_argument('--native-fallback', action='store_true',
                   help='RYA-1420: solve a column that does not reach the grid bottom on its native layers')
    a = p.parse_args()
    from multi3d_read import read_atmos_multi3d
    from config.constants import require_codex_path
    from pipeline.bride_columns import (continuum_logtau, extend_collisions, mu1_spectrum, resample_logtau,
                                        stagger_column)
    from pipeline.bride_3d_synthesis import interpolate_departures
    from pipeline.o_departure_grid import _atom, _load_model
    from pipeline.wavelength_util import air_to_vac
    sys.path.insert(0, str(ROOT / 'scripts'))
    from run_bride_stagger_columns import SNAPSHOT, SNAPSHOT_LOGG, STEP_A, WINDOW_AIR_A

    base = Path(require_codex_path('engines.bride_eval'))
    cube = read_atmos_multi3d(str(base / f'mesh.{SNAPSHOT}'), str(base / f'atm3d.{SNAPSHOT}'))
    ab0 = np.array(_load_model(MARCS_SUN)['abundances_dex'], float)
    wave = np.arange(WINDOW_AIR_A[0], WINDOW_AIR_A[1] + STEP_A / 2, STEP_A)
    vac = air_to_vac(wave) * .1
    grid = np.linspace(-6., 2., a.npts) if a.npts else None
    ny, nx = cube['temperature'].shape[1:]
    s = a.stride
    o = s // 2 if a.offset is None else a.offset
    cols = [tuple(int(v) for v in c.split(',')) for c in a.columns] or \
        [(ix, iy) for iy in range(o, ny, s) for ix in range(o, nx, s)]
    mine = cols[a.worker::a.nworkers]
    a.out.mkdir(parents=True, exist_ok=True)
    log = a.out / f'worker{a.worker}.jsonl'
    for ix, iy in mine:
        col = stagger_column(cube, ix, iy)
        for A in a.abundances:
            name = a.out / f'x{ix:02d}_y{iy:02d}_A{A:.2f}.npz'
            if name.exists():
                continue
            t0 = time.perf_counter()
            ab = ab0.copy(); ab[7] = A
            atom = replace(_atom(), abundance=A)
            rec = dict(ix=ix, iy=iy, A=A)
            try:
                lt = continuum_logtau(col, atom, abundances_dex=ab, logg_cgs=SNAPSHOT_LOGG)
                native = bool(a.npts) and a.native_fallback and (lt[-1] < grid[-1] or lt[0] > grid[0])
                rc = resample_logtau(col, lt, grid) if a.npts and not native else col
                use = extend_collisions(atom, rc['temperature_K'].max() * 1.0001, a.extension) \
                    if rc['temperature_K'].max() > 1e4 else atom
                extra = {}
                if a.warm_start is not None:
                    extra['departures'] = np.load(a.warm_start / name.name)['b']
                if a.rate_scale is not None:
                    rs = np.load(a.rate_scale / f'x{ix:02d}_y{iy:02d}.npz')
                    if rs['r'].shape[1] != rc['temperature_K'].size:
                        raise ValueError('rate_scale depth grid differs from the column grid')
                    extra['rate_scale'] = {(int(i), int(j)): r for i, j, r in zip(rs['i'], rs['j'], rs['r'])}
                r = mu1_spectrum(rc, use, abundances_dex=ab, logg_cgs=SNAPSHOT_LOGG, wave_vac_nm=vac,
                                 maxiter=6000, seconds=3600., **extra)
                l_lte, c_lte = lte_spectrum(rc, use, ab, SNAPSHOT_LOGG, vac)
                b = r['populations'] / r['nstar']
                prov = {}
                if native:
                    b = interpolate_departures(b, lt, grid)
                    prov['provenance'] = (f'RYA-1420 --native-fallback: column log tau500 {lt[0]:.3f}..{lt[-1]:.3f} '
                                          f'does not span the grid {grid[0]:g}..{grid[-1]:g}; solved on {lt.size} '
                                          f'native layers, b moved to the {grid.size}-pt grid linear in log b, held '
                                          'beyond the column ends; spectra arrays are the native solve')
                    rec['native'] = [round(float(lt[0]), 3), round(float(lt[-1]), 3)]
                np.savez_compressed(name, wavelength_air_A=wave, line=r['line'], continuum=r['continuum'],
                                    line_lte=l_lte, continuum_lte=c_lte, b=b,
                                    temperature_K=rc['temperature_K'], **prov)
                rec.update(status='CONVERGED', iterations=r['iterations'], final=r['history'][-1])
            except Exception as e:  # keep every failure
                rec.update(status='FAILED', error=f'{type(e).__name__}: {e}')
            rec['seconds'] = round(time.perf_counter() - t0, 1)
            with log.open('a') as f:
                f.write(json.dumps(rec) + '\n')
            print(json.dumps({k: rec[k] for k in ('ix', 'iy', 'A', 'status', 'seconds')}), flush=True)


if __name__ == '__main__':
    main()
