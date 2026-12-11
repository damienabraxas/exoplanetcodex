#!/usr/bin/env python
"""RYA-1420 (12-08): validate the 3D tracer's inputs and its 1D limit against Lightweaver.

  homog   MARCS solar column, O in LTE (fixed populations = nStar), static: Lightweaver
          compute_rays at Pereira's five mu vs bride_3d_synthesis.emergent on the extracted rest
          opacities (a horizontally uniform 1 x 1 cube). EWs per line and mu.
  interp  on the 19 paired STAGGER columns (rya1282-stagger-native20 vs the 80-point run):
          departure coefficients from the 80-point log tau grid interpolated onto the native
          layers, vs the native solve; mu = 1 EWs of the column-averaged intensity.
  fixedb  same columns, native: A(O) 8.6 and 8.8 synthesised with b(8.7) vs their own b.

usage: rya1420_validate_tracer.py {homog|interp|fixedb} OUT_DIR
"""
from __future__ import annotations

from dataclasses import replace
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(Path.home() / 'bride_rya1118'))

MARCS_SUN = 'p5750_g+4.5_m0.0_t01_st_z+0.00_a+0.00_c+0.00_n+0.00_o+0.00_r+0.00_s+0.00'
MU = [0.999, 0.793, 0.608, 0.424, 0.197]
WAVE = np.round(np.arange(7770.0, 7777.5 + 1e-9, 0.01), 3)
CONT = np.array([7769.5, 7771.2, 7773.0, 7774.8, 7776.5, 7778.0])
WIN = ((7771.2, 7773.0), (7773.0, 7774.8), (7774.8, 7776.5))
B = Path.home() / 'codex/bride_mac_checks'
PAIRS = B / 'rya1282-stagger-native20'
EIGHTY = B / 'rya1282-stagger-disc-centre'


def ew(w, line, cont):
    out = []
    for lo, hi in WIN:
        m = (w >= lo) & (w < hi)
        out.append(float(np.trapezoid(1 - line[m] / cont[m], w[m]) * 1e3))
    return out


def stagger(ix, iy, cube):
    from pipeline.bride_columns import stagger_column
    return stagger_column(cube, ix, iy)


def main():
    mode, out = sys.argv[1], Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    from pipeline.bride_3d_synthesis import column_opacity, emergent, interpolate_departures
    from pipeline.bride_columns import column_context, continuum_logtau, extend_collisions, marcs_column
    from pipeline.o_departure_grid import _atom, _load_model
    from pipeline.wavelength_util import air_to_vac
    ab0 = np.array(_load_model(MARCS_SUN)['abundances_dex'], float)
    res = dict(mode=mode)
    if mode == 'homog':
        S = _load_model(MARCS_SUN)
        col = marcs_column(S)
        ab = ab0.copy(); ab[7] = 8.7
        atom = replace(_atom(), abundance=8.7)
        kw = dict(abundances_dex=ab, logg_cgs=S['logg_cgs'], vturb_m_s=S['vturb_m_s'], rays=3)
        nstar = np.array(column_context(col, atom, ng=False, **kw).activeAtoms[0].nStar)
        # Lightweaver reference, same rest column (MARCS is static)
        ref = []
        for cont in (False, True):
            ctx = column_context(col, atom, ng=False, fixed_populations=nstar, continuum_only=cont, **kw)
            from pipeline.bride_columns import converge_radiation
            converge_radiation(ctx)
            ref.append(np.asarray(ctx.compute_rays(wavelengths=np.asarray(air_to_vac(WAVE)) * .1, mus=MU)))
        chi, eta, chic, etac = column_opacity(col, atom, nstar, abundances_dex=ab, logg_cgs=S['logg_cgs'], vturb_m_s=S['vturb_m_s'],
                                              wave_air_A=WAVE, cont_air_A=CONT, rays=3)
        z = col['height_m']
        rows = []
        for j, mu in enumerate(MU):
            I = emergent(chi.T[:, None, None, :], eta.T[:, None, None, :], z, mu=mu, dx=1., dy=1.)[0, 0]
            Ic = np.interp(WAVE, CONT, emergent(chic.T[:, None, None, :], etac.T[:, None, None, :], z, mu=mu,
                                                dx=1., dy=1.)[0, 0])
            lw_l, lw_c = ref[0][:, j], ref[1][:, j]
            rows.append(dict(mu=mu, ew_tracer=ew(WAVE, I, Ic), ew_lightweaver=ew(WAVE, lw_l, lw_c),
                             max_rel_line=float(np.max(np.abs(I / lw_l - 1))),
                             cont_rel=float(np.median(Ic / lw_c - 1))))
            print(json.dumps(rows[-1]), flush=True)
        res['rows'] = rows
    else:
        from multi3d_read import read_atmos_multi3d
        from config.constants import require_codex_path
        sys.path.insert(0, str(ROOT / 'scripts'))
        from run_bride_stagger_columns import SNAPSHOT, SNAPSHOT_LOGG
        base = Path(require_codex_path('engines.bride_eval'))
        cube = read_atmos_multi3d(str(base / f'mesh.{SNAPSHOT}'), str(base / f'atm3d.{SNAPSHOT}'))
        names = sorted({f.name[:7] for f in PAIRS.glob('x*_A8.80.npz')})   # columns complete at all three A
        arms = {'interp': [('native', 8.7, 8.7), ('interp80', 8.7, 8.7)],
                'fixedb': [('own', 8.6, 8.6), ('b87', 8.6, 8.7), ('own', 8.8, 8.8), ('b87', 8.8, 8.7)]}[mode]
        acc = {f'{a}_{A}': [np.zeros(WAVE.size), np.zeros(WAVE.size)] for a, A, _ in arms}
        for nm in names:
            ix, iy = int(nm[1:3]), int(nm[5:7])
            col = stagger(ix, iy, cube)
            for arm, A, Ab in arms:
                ab = ab0.copy(); ab[7] = A
                atom = replace(_atom(), abundance=A)
                atom = extend_collisions(atom, col['temperature_K'].max() * 1.0001, 'loglin') \
                    if col['temperature_K'].max() > 1e4 else atom
                kw = dict(abundances_dex=ab, logg_cgs=SNAPSHOT_LOGG, vturb_m_s=0., rays=3)
                nstar = np.array(column_context(col, atom, ng=False, **kw).activeAtoms[0].nStar)
                if arm == 'interp80':
                    b80 = np.load(EIGHTY / f'{nm}_A{Ab:.2f}.npz')['b']
                    lt = continuum_logtau(col, atom, abundances_dex=ab, logg_cgs=SNAPSHOT_LOGG)
                    b = interpolate_departures(b80, np.linspace(-6., 2., 80), lt)
                else:
                    b = np.load(PAIRS / f'{nm}_A{Ab:.2f}.npz')['b']
                chi, eta, chic, etac = column_opacity(col, atom, b * nstar, abundances_dex=ab,
                                                      logg_cgs=SNAPSHOT_LOGG, wave_air_A=WAVE, cont_air_A=CONT)
                z = col['height_m']
                v = col['vlos_m_s'][:, None, None]
                I = emergent(chi.T[:, None, None, :], eta.T[:, None, None, :], z, mu=1., vx=0 * v, vy=0 * v,
                             vz=v, wave_air_A=WAVE)[0, 0]
                Ic = np.interp(WAVE, CONT, emergent(chic.T[:, None, None, :], etac.T[:, None, None, :], z,
                                                    mu=1.)[0, 0])
                acc[f'{arm}_{A}'][0] += I; acc[f'{arm}_{A}'][1] += Ic
            print(nm, flush=True)
        res['columns'] = names
        res['ew_mA'] = {k: ew(WAVE, l, c) for k, (l, c) in acc.items()}
        print(json.dumps(res['ew_mA']))
    (out / f'{mode}.json').write_text(json.dumps(res, indent=1) + '\n')


if __name__ == '__main__':
    main()
