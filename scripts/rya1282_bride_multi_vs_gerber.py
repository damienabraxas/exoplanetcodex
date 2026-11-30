"""RYA-1282: Bride O41f vs Gerber+2023 records (and corrected MULTI vs Gerber), grid-wide; run on Sirius from a checkout.

usage: python scripts/rya1282_bride_multi_vs_gerber.py [BRIDE_NPZ_DIR [OUT_JSON]]
"""
import sys, json, glob, os, numpy as np
sys.path.insert(0, '.')
from pathlib import Path
from pipeline.o_departure_grid import read_record
base = Path('/mnt/codex-data/grids/nlte/gerber_ts')
binary = base/'NLTEgrid4TS_O_MARCS_May-21-2021.bin'
ptr = {}
for line in (base/'auxData_O_MARCS_May-21-2021.txt').open():
    if not line.startswith("'"): continue
    f = line.split(); ptr[(f[0].strip("'"), round(float(f[7]), 2))] = int(f[8])
TR = [5, 7, 8, 9]; rows = []; BAD = []
MD = '/mnt/codex-data/grids/nlte/rya1282_o_multi23_corrected/npz'
BRIDE = sys.argv[1] if len(sys.argv) > 1 else '/home/damienabraxas/scratch/rya1282_bride_final_npz'
OUT = sys.argv[2] if len(sys.argv) > 2 else '/home/damienabraxas/scratch/rya1282_bride_vs_gerber.json'
for fn in sorted(glob.glob(f'{BRIDE}/*.npz')):
    mid = os.path.basename(fn)[:-4]; B = np.load(fn)
    M = np.load(f'{MD}/{mid}.npz') if os.path.exists(f'{MD}/{mid}.npz') else None
    lt = B['logtau']; w = (lt >= -3) & (lt <= 0)
    for i, A in enumerate(np.round(B['abundances'], 2)):
        p = ptr.get((mid, float(A)))
        if p is None or not B['ok'][i]: continue
        rec, depth, G = read_record(binary, p)
        if rec != mid or len(depth) != len(lt) or np.abs(depth - lt).max() > 1e-4:
            BAD.append((mid, rec, len(depth), len(lt))); continue
        if np.any(G[TR] <= 0): continue
        d = np.abs(np.log10(B['b'][i][TR][:, w]) - np.log10(G[TR][:, w])).max()
        dm = None
        if M is not None:
            ma = list(np.round(M['abundances'], 2))
            if A in ma and M['ok'][ma.index(A)]:
                dm = float(np.abs(np.log10(M['b'][ma.index(A)][TR][:, w]) - np.log10(G[TR][:, w])).max())
        rows.append(dict(model=mid, geom=mid[0], teff=float(B['teff']), logg=float(B['logg']), feh=float(B['feh']),
                         A=float(A), bride_vs_gerber=float(d), multi_vs_gerber=dm))
def st(x):
    x = np.array(x); return dict(n=len(x), median=float(np.median(x)), p90=float(np.percentile(x, 90)),
                                p99=float(np.percentile(x, 99)), max=float(x.max()))
out = {'depth_or_id_mismatch': len(BAD), 'mismatch_models': sorted({b[0] for b in BAD})[:20]}
for g in 'ps':
    for fe in ('solar', 'all'):
        sel = [r for r in rows if r['geom'] == g and (fe == 'all' or r['feh'] == 0)]
        out[f'{g}_{fe}_bride_vs_gerber'] = st([r['bride_vs_gerber'] for r in sel])
        out[f'{g}_{fe}_multi_vs_gerber'] = st([r['multi_vs_gerber'] for r in sel if r['multi_vs_gerber'] is not None])
out['s_solar_logg_le_1.5_bride'] = st([r['bride_vs_gerber'] for r in rows if r['geom']=='s' and r['feh']==0 and r['logg']<=1.5])
out['s_solar_logg_le_1.5_multi'] = st([r['multi_vs_gerber'] for r in rows if r['geom']=='s' and r['feh']==0 and r['logg']<=1.5 and r['multi_vs_gerber'] is not None])
rows.sort(key=lambda r: -r['bride_vs_gerber']); out['bride_worst10'] = rows[:10]
json.dump(dict(summary=out, rows=rows), open(OUT, 'w'))
print(json.dumps(out, indent=0))
