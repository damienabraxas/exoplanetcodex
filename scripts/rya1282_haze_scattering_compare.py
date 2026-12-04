#!/usr/bin/env python
"""RYA-1282 (12-02): scat-full minus abs (grid record) per node, 777 triplet levels, log tau500 -3..0.
usage: rya1282_haze_scattering_compare.py OUT_DIR  (writes OUT_DIR/summary.json)"""
import json, sys
from pathlib import Path
import numpy as np
TR = [5, 7, 8, 9]          # 3s 5S, 3p 5P (as rya1282_giant_haze_control)
out = Path(sys.argv[1]); rows = []
for f in sorted(out.glob('*_scat-full.npz')):
    a = f.with_name(f.name.replace('scat-full', 'abs-full'))
    if not a.exists():
        a = f.with_name(f.name.replace('scat-full', 'abs-diag'))
    if not a.exists():
        stem = f.name.rsplit('_A', 1); mid, A = stem[0], float(stem[1].split('_')[0])
        G = np.load(Path.home() / f'codex/bride_mac_checks/rya1282-o-grid-bride-haze-final3/npz/{mid}.npz')
        babs = G['b'][list(np.round(G['abundances'], 3)).index(round(A, 3))]
    else:
        babs = np.load(a)['b']
    z = np.load(f); lt = z['logtau']; w = (lt >= -3) & (lt <= 0)
    d = np.log10(z['b'][TR]) - np.log10(babs[TR])
    k = np.unravel_index(np.argmax(np.abs(d[:, w])), d[:, w].shape)
    rows.append(dict(node=f.name[:-len('_scat-full.npz')], triplet_max_abs_dex=round(float(np.abs(d[:, w]).max()), 4),
                     triplet_max_signed=round(float(d[:, w][k]), 4), at_logtau=round(float(lt[w][k[1]]), 2),
                     level=TR[k[0]], b3s5S_logtau_m1_abs_scat=[round(float(babs[5][np.argmin(abs(lt+1))]), 4),
                                                              round(float(z['b'][5][np.argmin(abs(lt+1))]), 4)]))
(out / 'summary.json').write_text(json.dumps(rows, indent=1) + '\n')
for r in rows: print(json.dumps(r))
