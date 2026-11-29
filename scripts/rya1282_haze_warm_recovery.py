#!/usr/bin/env python
"""RYA-1282: warm-start the haze grid's last unresolved nodes (the v1 warm_recovery recipe, with the haze).

For one model: every node still failed in the merged set (MERGED/<mid>.npz) is re-solved with the
same haze line set, Ng off (population and radiation), 3000 J iterations, starting from the
converged populations of the same atmosphere, log-interpolated in A(O) between the bracketing
converged nodes (nearest one at the grid edge). Writes OUT/<mid>.npz in the grid's retry format
(only the attempted abundances), so `rya1282_o_departure_grid.py merge --retry OUT` can take it.

usage: rya1282_haze_warm_recovery.py MERGED_NPZ_DIR OUT_DIR HAZE_NPZ MODEL_ID
"""
from dataclasses import replace
import hashlib
import json
from pathlib import Path
import sys
import time

import numpy as np

from pipeline.bride_columns import column_context, marcs_column, solve_column
from pipeline.o_departure_grid import _atom, _load_model, load_haze_lines

STRATEGY = dict(warm_start=True, population_ng=False, radiation_ng=False, radiation_maxiter=3000,
                maxiter=1200, seconds=1200.)


def seed(z, target):
    good = {float(a): b for a, b, ok in zip(z['abundances'], z['b'], z['ok']) if ok}
    if not good:
        raise ValueError('no converged node for this atmosphere')
    below = [a for a in good if a < target]; above = [a for a in good if a > target]
    if not below or not above:
        a = min(good, key=lambda x: abs(x - target))
        return [a], good[a]
    lo, hi = max(below), min(above)
    w = (target - lo) / (hi - lo)
    return [lo, hi], np.exp((1 - w) * np.log(good[lo]) + w * np.log(good[hi]))


def solve(S, A, b0, haze):
    ab = np.array(S['abundances_dex'], float); ab[7] = A
    ctx = column_context(marcs_column(S), replace(_atom(), abundance=A), ng=False, abundances_dex=ab,
                         logg_cgs=S['logg_cgs'], vturb_m_s=S['vturb_m_s'], rays=3,
                         line_haze=dict(lines=haze, abundances_dex=ab, absorption_only=True))
    act = ctx.activeAtoms[0]
    start = b0 * act.nStar
    act.n[:] = start * (act.nTotal / start.sum(axis=0))[None, :]
    n, hist, _, _ = solve_column(ctx, maxiter=STRATEGY['maxiter'], seconds=STRATEGY['seconds'],
                                 radiation_ng=False, radiation_maxiter=STRATEGY['radiation_maxiter'])
    b = n / act.nStar
    if b.shape != b0.shape or not np.all(np.isfinite(b) & (b > 0)):
        raise ValueError('invalid warm-start solution')
    return b, len(hist)


def main():
    merged, out, haze_path, mid = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), sys.argv[4]
    z = dict(np.load(merged / f'{mid}.npz'))
    sha = hashlib.sha256(haze_path.read_bytes()).hexdigest()
    if str(z['haze_sha256']) != sha:
        raise ValueError('haze line set differs from the grid')
    S = _load_model(mid)
    if not np.array_equal(np.asarray(S['logtau_500'], float), z['logtau']):
        raise ValueError('depth scale differs from the grid')
    haze = load_haze_lines(haze_path)
    todo = [j for j, ok in enumerate(z['ok']) if not ok]
    res = dict(b=[], ok=[], steps=[], seconds=[], error=[], seeds=[])
    for j in todo:
        A = float(z['abundances'][j]); t0 = time.monotonic()
        ref, b0 = seed(z, A)
        try:
            b, steps = solve(S, A, b0, haze); err = ''
        except Exception as e:  # recorded per node, as the grid does
            b, steps, err = np.full_like(b0, np.nan), 0, f'{type(e).__name__}: {e}'[:300]
        dt = time.monotonic() - t0
        for k, v in zip(('b', 'ok', 'steps', 'seconds', 'error', 'seeds'), (b, not err, steps, dt, err, ref)):
            res[k].append(v)
        print(json.dumps(dict(model=mid, A=A, seeded_from=ref, ok=not err, steps=steps, seconds=round(dt, 1),
                              error=err)), flush=True)
    out.mkdir(parents=True, exist_ok=True)
    keep = {k: z[k] for k in ('model_id', 'engine', 'teff', 'logg', 'feh', 'alpha', 'vturb', 'logtau', 'haze_sha256')}
    tmp = out / f'{mid}.tmp.npz'
    np.savez_compressed(tmp, **keep, abundances=z['abundances'][todo], b=np.array(res['b']),
                        ok=np.array(res['ok']), steps=np.array(res['steps']),
                        seconds=np.array(res['seconds'], float), error=np.array(res['error']),
                        solve_kwargs=json.dumps(STRATEGY), warm_seeds=json.dumps(res['seeds']))
    tmp.replace(out / f'{mid}.npz')


if __name__ == '__main__':
    main()
