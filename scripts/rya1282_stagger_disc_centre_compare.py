#!/usr/bin/env python
"""RYA-1282 (12-03): A(O) from the solar O I 777 triplet at disk centre, Bride 1.5D on STAGGER.

Reads rya1282_stagger_disc_centre.py output: per column and A(O), the mu = 1 line and continuum
intensity (NLTE and LTE). Intensities are averaged over the columns (equal area: the columns are
a regular stride of the snapshot) BEFORE the equivalent width; Pereira+2009b's mu = 0.999 EWs
are inverted log-linearly in EW. Subset sensitivity: the same inversion on the four interleaved
quarter subsets and on 200 bootstrap resamples of the columns.

usage: rya1282_stagger_disc_centre_compare.py OUT_DIR
"""
import json
from pathlib import Path
import re
import sys

import numpy as np

WIN = ((7771.2, 7773.0), (7773.0, 7774.8), (7774.8, 7776.5))
OBS = {'7771.941': 84.8, '7774.166': 74.4, '7775.390': 59.0}   # Pereira+2009b Table 1, mu = 0.999, mA


def ew(w, line, cont):
    r = 1 - line / cont
    return np.array([np.trapezoid(r[(w >= lo) & (w < hi)], w[(w >= lo) & (w < hi)]) * 1e3 for lo, hi in WIN])


def invert(As, EW):
    """A(O) per line from the observed EWs; EW (A, line)."""
    out = []
    for i, w in enumerate(OBS.values()):
        x = np.log10(EW[:, i])
        out.append(float(np.interp(np.log10(w), x, As, left=np.nan, right=np.nan)) if np.all(np.diff(x) > 0) else np.nan)
    return np.array(out)


def main():
    d = Path(sys.argv[1])
    files = sorted(d.glob('x*_y*_A*.npz'))
    key = lambda f: re.match(r'x(\d+)_y(\d+)_A([\d.]+)\.npz', f.name).groups()
    As = sorted({float(key(f)[2]) for f in files})
    cols = sorted({key(f)[:2] for f in files})
    complete = [c for c in cols if all((d / f'x{c[0]}_y{c[1]}_A{A:.2f}.npz').exists() for A in As)]
    data = {}
    for c in complete:
        for A in As:
            z = np.load(d / f'x{c[0]}_y{c[1]}_A{A:.2f}.npz')
            data[c, A] = {k: z[k] for k in ('wavelength_air_A', 'line', 'continuum', 'line_lte', 'continuum_lte')}
    w = data[complete[0], As[0]]['wavelength_air_A']

    def solve(sub, tag=''):
        EW = np.array([ew(w, np.mean([data[c, A]['line' + tag] for c in sub], 0),
                          np.mean([data[c, A]['continuum' + tag] for c in sub], 0)) for A in As])
        return EW, invert(np.array(As), EW)

    res = dict(columns=len(complete), abundances=As, observed_mu0999_mA=OBS, source='Pereira+2009b Table 1')
    for tag, name in (('', 'nlte'), ('_lte', 'lte')):
        EW, A = solve(complete, tag)
        quarters = [float(np.nanmean(solve(complete[k::4], tag)[1])) for k in range(4)]
        rng = np.random.default_rng(1282)
        boot = [float(np.nanmean(solve([complete[i] for i in rng.integers(0, len(complete), len(complete))], tag)[1]))
                for _ in range(200)]
        res[name] = dict(ew_mA=EW.round(2).tolist(), A_per_line=dict(zip(OBS, np.round(A, 3).tolist())),
                         A_mean=round(float(np.nanmean(A)), 3), quarter_subsets=np.round(quarters, 3).tolist(),
                         bootstrap_sigma=round(float(np.std(boot)), 3))
    res['nlte_minus_lte'] = round(res['nlte']['A_mean'] - res['lte']['A_mean'], 3)
    (d / 'summary.json').write_text(json.dumps(res, indent=1) + '\n')
    print(json.dumps(res, indent=1))


if __name__ == '__main__':
    main()
