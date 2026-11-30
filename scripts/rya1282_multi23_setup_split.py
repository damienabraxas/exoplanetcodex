"""RYA-1282: separate the two MULTI 2.3 corrections (model ABUND, OSSCALE) at one node vs the Bride grid; run on Sirius."""
import sys, json, numpy as np
sys.path.insert(0, '.')
from pipeline import o_departure_grid as g
mid, A = sys.argv[1], float(sys.argv[2])
S = g._load_model(mid)
S['model_id'] = mid
feh = float(mid.split('_z')[1][:5]); S['feh'] = feh
B = np.load(f'/home/damienabraxas/scratch/rya1282_bride_final_npz/{mid}.npz')
i = list(np.round(B['abundances'], 3)).index(A); bb = B['b'][i]
lt = np.asarray(S['logtau_500']); w = (lt >= -3) & (lt <= 0)
TR = [5, 7, 8, 9]
out = {}
for name, kw in [('gerber_repro', dict(scale_lines=False, solar_abund=True)),
                 ('abund_only', dict(scale_lines=False, solar_abund=False)),
                 ('lines_only', dict(scale_lines=True, solar_abund=True)),
                 ('corrected', dict(scale_lines=True, solar_abund=False))]:
    try:
        b, it = g.solve_multi23(S, A, workdir='/tmp', **kw)
        d = np.abs(np.log10(b[TR][:, w]) - np.log10(bb[TR][:, w])).max()
        out[name] = dict(iters=it, trip_max_vs_bride=float(d), b5_top=float(b[5, w][0]), b9_top=float(b[9, w][0]))
    except Exception as e:
        out[name] = dict(error=str(e)[:200])
    print(name, out[name], flush=True)
out['bride'] = dict(b5_top=float(bb[5, w][0]), b9_top=float(bb[9, w][0]))
print(json.dumps(out))
