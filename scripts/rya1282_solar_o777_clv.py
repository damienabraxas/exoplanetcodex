#!/usr/bin/env python
"""RYA-1282 (12-02): the Bride O I 777 triplet against the Sun's centre-to-limb variation.

Observations: Pereira, Asplund & Kiselman (2009b, A&A 508, 1403; local copy
Reference documents/Pereira_2009b_AA_508_1403_O_CLV_0909.2310.pdf), Table 1: SST/TRIPPEL
quiet-Sun equivalent widths of the three triplet lines at five mu.

For one 1D solar model and one physics arm, the Bride solves O at several A(O), then computes
emergent intensities at the observed mu from those populations (O lines + continuum only, no
background metal lines: the haze is a UV term that acts through the populations; leaving it
out of the 777 synthesis keeps line and continuum on identical opacities), and integrates the
equivalent widths. Per (line, mu) the observed EW is turned into A(O); the test of the NLTE
physics is how flat A(O) is across the disk (Pereira's diagnostic, with their xi = 1.0 km/s
for 1D models).

Models: 'hm74' (Holweger & Mueller 1974 via Cowley & Castelli 2002 Table A.1, held in
data/reference/hm74; Pereira: reproduces the observed EWs), 'marcs' (MARCS 5750/4.5/0.0, the
grid's own solar-type model; Pereira: no S_H fits it). Arms: lte | nohaze (the v1 physics) |
abs (haze grid physics) | scat (haze with MULTI's van Regemorter split).

H-collision sensitivity: env CLV_H_SCALE multiplies every tabulated O+H rate (CH, CH0: the
atom's Barklem + Kaulakys co-added data) by that factor; 0 = no H collisions. Output name
gets _H<factor>.

usage: rya1282_solar_o777_clv.py MODEL ARM OUT_DIR [A_O ...]
"""
from dataclasses import replace
import json
import os
from pathlib import Path
import sys
import time

import numpy as np

from pipeline.bride_columns import (EW_WINDOWS_AIR_A, column_context, converge_radiation, marcs_column,
                                    solve_column)
from pipeline.o_departure_grid import _atom, _load_model, load_haze_lines

ROOT = Path(__file__).resolve().parents[1]
HAZE = Path.home() / 'codex/bride_inputs/rya1282/vald_haze_union_v1.npz'
MARCS_SUN = 'p5750_g+4.5_m0.0_t01_st_z+0.00_a+0.00_c+0.00_n+0.00_o+0.00_r+0.00_s+0.00'
MU = np.array([0.999, 0.793, 0.608, 0.424, 0.197])
#: Pereira+2009b Table 1, W [pm] -> mA, (line air A): (values, errors) at MU
OBS = {7771.941: ([84.8, 80.0, 72.1, 63.8, 50.9], [0.9, 1.4, 0.9, 1.0, 1.0]),
       7774.166: ([74.4, 69.6, 62.1, 54.4, 42.2], [0.9, 1.5, 0.9, 1.0, 3.3]),
       7775.390: ([59.0, 54.7, 48.3, 41.7, 30.8], [0.9, 1.1, 0.9, 1.0, 2.8])}


def hm74_structure(template):
    """HM74 as a MARCS-format structure dict (SI), composition and log g from `template`."""
    import lightweaver.constants as c
    t = np.genfromtxt(ROOT / 'data/reference/hm74/hm74_cowley_castelli2002.csv', delimiter=',', names=True)
    rho = t['rho_g_cm3'].copy()
    # README: the printed rho at log tau -5.31 breaks the monotone run (likely a source typo);
    # the column needs rho for heights, so that one point takes its neighbours' geometric mean.
    k = int(np.argmin(abs(t['logtau5000'] + 5.31)))
    rho[k] = np.sqrt(rho[k - 1] * rho[k + 1])
    # (the deepest rows, log tau >= 0.5, carry a small real density inversion; heights need only
    # rho > 0 and a monotone column mass)
    if not (np.all(rho > 0) and np.all(np.diff(t['rhox_g_cm2']) > 0)):
        raise ValueError('HM74 density/column mass invalid')
    rho_si = rho * 1e3
    m = t['rhox_g_cm2'] * 10.                                       # kg m^-2
    dh = np.diff(m) / (0.5 * (rho_si[1:] + rho_si[:-1]))
    h = np.concatenate([[0.], -np.cumsum(dh)])
    h -= h[np.argmin(abs(t['logtau5000']))]                         # 0 at tau500 = 1
    S = dict(template)
    S.update(model_id='hm74_cowley_castelli2002', ndep=len(h), height_m=h, temperature_K=t['T_K'].copy(),
             electron_pressure_Pa=t['Ne_cm3'] * 1e6 * c.KBoltzmann * t['T_K'], rho_kg_m3=rho_si,
             logtau_500=t['logtau5000'].copy(), logtau_ross=t['logtau5000'].copy(), column_mass_kg_m2=m,
             logg_cgs=4.438, vturb_m_s=1000.)
    return S


def synthesize(S, atom, n, ab):
    """mu-resolved line and continuum intensity around the triplet from populations n."""
    from lightweaver.utils import air_to_vac
    from pipeline.bride_top_cap import emergent_rays
    air = np.arange(7770.8, 7776.8, 0.01)
    vac = np.asarray(air_to_vac(air / 10.))
    kw = dict(abundances_dex=ab, logg_cgs=S['logg_cgs'], vturb_m_s=S['vturb_m_s'], rays=3, ng=False,
              fixed_populations=n)
    out = []
    for cont in (False, True):
        ctx = column_context(marcs_column(S), atom, continuum_only=cont, **kw)
        converge_radiation(ctx)
        _, I = emergent_rays(ctx, vac, MU, np.full(MU.size, 1. / MU.size))
        out.append(I)
    return air, out[0], out[1]


def equivalent_widths(air, line, cont):
    """mA, (line, mu), in EW_WINDOWS_AIR_A."""
    r = 1 - line / cont
    return np.array([[np.trapezoid(r[(air >= lo) & (air < hi), j], air[(air >= lo) & (air < hi)]) * 1e3
                      for j in range(MU.size)] for lo, hi in EW_WINDOWS_AIR_A])


def main():
    model, arm, out = sys.argv[1], sys.argv[2], Path(sys.argv[3])
    grid = [float(x) for x in sys.argv[4:]] or [8.5, 8.6, 8.7, 8.8, 8.9, 9.0]
    template = _load_model(MARCS_SUN)
    S = hm74_structure(template) if model == 'hm74' else template
    haze = None if arm in ('lte', 'nohaze') else load_haze_lines(HAZE)
    hscale = float(os.environ.get('CLV_H_SCALE', '1'))
    tag = f'{model}_{arm}' + ('' if hscale == 1 else f'_H{hscale:g}')
    rows = []
    for A in grid:
        t0 = time.monotonic()
        ab = np.array(S['abundances_dex'], float); ab[7] = A
        atom = replace(_atom(), abundance=A)
        if hscale != 1:
            atom = replace(atom, collisions=[replace(c, rates=np.asarray(c.rates) * hscale)
                                             if c.kind in ('CH', 'CH0') else c for c in atom.collisions])
        lh = None if haze is None else dict(lines=haze, abundances_dex=ab, absorption_only=arm == 'abs', eosmet=0.5)
        ctx = column_context(marcs_column(S), atom, ng=True, abundances_dex=ab, logg_cgs=S['logg_cgs'],
                             vturb_m_s=S['vturb_m_s'], rays=3, line_haze=lh, lte=arm == 'lte',
                             scattering_operator='full' if arm == 'scat' else 'diagonal')
        if arm == 'lte':
            from lightweaver.atomic_table import PeriodicTable
            n, steps = np.array(ctx.eqPops.atomicPops[PeriodicTable['O']].nStar), 0
        else:
            n, hist, _, _ = solve_column(ctx, maxiter=6000, seconds=5400., radiation_maxiter=3000)
            steps = len(hist)
        air, line, cont = synthesize(S, atom, np.array(n), ab)
        ew = equivalent_widths(air, line, cont)
        rows.append(dict(A=A, steps=steps, seconds=round(time.monotonic() - t0, 1), ew_mA=ew.round(3).tolist()))
        print(json.dumps(rows[-1]), flush=True)
    # observed EW -> A(O) per (line, mu), log-linear in EW
    As = np.array([r['A'] for r in rows]); EW = np.array([r['ew_mA'] for r in rows])     # (A, line, mu)
    fit = {}
    for i, (lam, (w, e)) in enumerate(OBS.items()):
        per_mu = []
        for j in range(MU.size):
            x = np.log10(EW[:, i, j])
            per_mu.append(float(np.interp(np.log10(w[j]), x, As, left=np.nan, right=np.nan))
                          if np.all(np.diff(x) > 0) else float('nan'))
        fit[f'{lam:.3f}'] = per_mu
    allA = np.array(list(fit.values()))
    res = dict(model=S['model_id'], arm=arm, h_scale=hscale, mu=MU.tolist(), grid=rows, A_per_line_mu=fit,
               A_mean=float(np.nanmean(allA)), A_limb_minus_centre=float(np.nanmean(allA[:, -1] - allA[:, 0])),
               A_spread_over_mu=float(np.nanmean(np.nanmax(allA, 1) - np.nanmin(allA, 1))),
               source='Pereira, Asplund & Kiselman 2009b, Table 1')
    out.mkdir(parents=True, exist_ok=True)
    (out / f'{tag}.json').write_text(json.dumps(res, indent=1) + '\n')
    print(json.dumps({k: res[k] for k in ('model', 'arm', 'h_scale', 'A_mean', 'A_limb_minus_centre', 'A_spread_over_mu')}))


if __name__ == '__main__':
    main()
