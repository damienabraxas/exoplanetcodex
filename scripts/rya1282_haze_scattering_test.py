#!/usr/bin/env python
"""RYA-1282 (12-02): background-line haze as pure absorption vs MULTI's absorption+scattering split.

Lind & Amarsi (2024, Sect. 2.3.5) recommend background lines in true absorption (eps = 1);
MULTI 2.3 (so Gerber+2023) splits them with the van Regemorter eps (EOSMET 0.5); Amarsi+2020
Sect. 2.4 measured the choice at <= 0.01 dex for O I lines in Balder. This measures it in the
Bride: one node, same haze line set and settings as the haze grid, `absorption_only` True vs
False. The scattering arm needs the full scattering operator (bride_columns
.scattering_operator_inverse); the absorption arm is also run with it to prove the operator
does not move the fixed point (compared with the grid record, diagonal ALI).

usage: rya1282_haze_scattering_test.py MODEL_ID A_O ARM OUT_DIR
  ARM: abs-diag | abs-full | scat-full
"""
from dataclasses import replace
import json
from pathlib import Path
import sys
import time

import numpy as np

from pipeline.bride_columns import column_context, marcs_column, solve_column
from pipeline.o_departure_grid import _atom, _load_model, load_haze_lines

HAZE = Path.home() / 'codex/bride_inputs/rya1282/vald_haze_union_v1.npz'
GRID = Path.home() / 'codex/bride_mac_checks/rya1282-o-grid-bride-haze-final3/npz'


def main():
    mid, A, arm, out = sys.argv[1], float(sys.argv[2]), sys.argv[3], Path(sys.argv[4])
    absorb, op = {'abs-diag': (True, 'diagonal'), 'abs-full': (True, 'full'),
                  'scat-full': (False, 'full')}[arm]
    S = _load_model(mid)
    ab = np.array(S['abundances_dex'], float); ab[7] = A
    lh = dict(lines=load_haze_lines(HAZE), abundances_dex=ab, absorption_only=absorb, eosmet=0.5)
    t0 = time.monotonic()
    ctx = column_context(marcs_column(S), replace(_atom(), abundance=A), ng=True, abundances_dex=ab,
                         logg_cgs=S['logg_cgs'], vturb_m_s=S['vturb_m_s'], rays=3, line_haze=lh,
                         scattering_operator=op)
    n, hist, _, _ = solve_column(ctx, maxiter=6000, seconds=5400., radiation_maxiter=3000)
    b = n / ctx.activeAtoms[0].nStar
    G = np.load(GRID / f'{mid}.npz')
    gi = list(np.round(G['abundances'], 3)).index(round(A, 3))
    res = dict(model=mid, A=A, arm=arm, steps=len(hist), seconds=round(time.monotonic() - t0, 1),
               inner_formal_solutions=int(getattr(ctx, '_bride_inner_calls', 0)),
               grid_ok=bool(G['ok'][gi]),
               max_dex_vs_grid_all=float(np.nanmax(np.abs(np.log10(b) - np.log10(G['b'][gi])))))
    out.mkdir(parents=True, exist_ok=True)
    np.savez(out / f'{mid}_A{A:.2f}_{arm}.npz', b=b, logtau=np.asarray(S['logtau_500'], float))
    (out / f'{mid}_A{A:.2f}_{arm}.json').write_text(json.dumps(res, indent=1) + '\n')
    print(json.dumps(res), flush=True)


if __name__ == '__main__':
    main()
