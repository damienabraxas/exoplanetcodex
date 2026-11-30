"""RYA-1282: does UV metal-line background (Bride line_haze) move hot-giant O departures?
Same node, same Bride settings as the grid (solve_bride), line_haze off vs on (all held VALD lists)."""
import sys, json, time
from dataclasses import replace
import numpy as np
from pipeline import o_departure_grid as g
from pipeline.bride_columns import column_context, marcs_column, solve_column
import os
from pipeline.bride_line_haze import read_vald_stellar, default_vald_paths, target_vald_groups, union_vald

mid, A = sys.argv[1], float(sys.argv[2])
RNG = sys.argv[3] == 'ng' if len(sys.argv) > 3 else True
RMAX = int(sys.argv[4]) if len(sys.argv) > 4 else 500
ONLY = sys.argv[5] if len(sys.argv) > 5 else None
S = g._load_model(mid)
VSET = os.environ.get("BRIDE_HAZE_VALD", "solar")
paths = default_vald_paths()
lines = read_vald_stellar(paths) if VSET == "solar" else union_vald(target_vald_groups())
TR = [5, 7, 8, 9]
res = {"model": mid, "A": A, "vald": VSET}
B = {}
for name, haze in [x for x in [('off', None), ('on', 'x')] if ONLY in (None, x[0])]:
    atom = replace(g._atom(), abundance=A)
    ab = np.array(S['abundances_dex'], float); ab[7] = A
    lh = None if haze is None else dict(lines=lines, abundances_dex=ab, absorption_only=True)
    t = time.time()
    ctx = column_context(marcs_column(S), atom, ng=True, abundances_dex=ab, logg_cgs=S['logg_cgs'],
                         vturb_m_s=S['vturb_m_s'], rays=3, line_haze=lh)
    n, hist, _, _ = solve_column(ctx, maxiter=6000, seconds=3000., radiation_ng=RNG, radiation_maxiter=RMAX)
    B[name] = n / ctx.activeAtoms[0].nStar
    res[name] = dict(steps=len(hist), seconds=round(time.time() - t, 1))
    print(name, res[name], flush=True)
lt = np.asarray(S['logtau_500']); w = (lt >= -3) & (lt <= 0)
if 'off' not in B:   # the off arm reproduces the grid npz to 5e-10 dex (11-26), so take it from there
    _G = np.load(os.path.expanduser(f'~/codex/bride_mac_checks/rya1282-grid-completion/final-recovery/npz/{mid}.npz'))
    B['off'] = _G['b'][list(np.round(_G['abundances'], 3)).index(round(A, 3))]
d = np.log10(B['on'][TR]) - np.log10(B['off'][TR])
res['trip_max_on_minus_off'] = float(np.abs(d[:, w]).max())
res['profile'] = {f'{lt[k]:.2f}': [round(float(B['off'][5, k]), 4), round(float(B['on'][5, k]), 4),
                                    round(float(B['off'][9, k]), 4), round(float(B['on'][9, k]), 4)]
                  for k in range(0, 56, 4) if lt[k] < 0.3}
import os
gp = os.path.expanduser(f'~/codex/bride_mac_checks/rya1282-grid-completion/final-recovery/npz/{mid}.npz')
G = np.load(gp); gi = list(np.round(G['abundances'], 3)).index(round(A, 3))
res['off_vs_grid_max_dex_all'] = float(np.abs(np.log10(B['off']) - np.log10(G['b'][gi])).max())
np.savez(f"{mid}_A{A:.2f}.npz", off=B['off'], on=B['on'], logtau=lt)
json.dump(res, open(f"{mid}_A{A:.2f}.json", 'w'), indent=1)
print(json.dumps(res, indent=1))
