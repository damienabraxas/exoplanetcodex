"""RYA-717: root cause of the RYA-460/695 railed P I 10581 fit (A=6.61 = Asplund+1.2).
Same fit function (cno_synthesis._fit_element), same KP segment and windows as
scripts/wire_reference_atlases_rya460.py. Three legs:
  A  legacy reproduction: default (GES v6, 420-920 nm) list           -> expect the bound
  B  injection-recovery: synthetic spectrum at A=5.41 (IR list), noise -> must recover 5.41
  C  real KP spectrum, IR list (data/linelists/ispec_ir_9200_13000)     -> the measurement
Plus a flat-chi2 check: chi2 at A=4.4/5.4/6.4 for legs A and C."""
import json, sys, time
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT))
import os; os.chdir(ROOT)
from pipeline.cno_synthesis import (_load_atmosphere, _load_synth_resources, _atom_codes,
                                    _fit_element, _synth_window, _fixed_ab, _ISPEC_SOLAR_ABUND_FILE)
from config.constants import SOLAR_ASPLUND2021, get_star_params
import ispec
OUT = ROOT / "data/audit/rya717"
rec = get_star_params("solar")
p = {"teff_K": float(rec["teff"]), "logg": float(rec["logg"]), "feh": float(rec["feh_ref"]), "vturb_kms": float(rec.get("xi", 1.0))}
atm = _load_atmosphere(p["teff_K"], p["logg"], p["feh"], p["vturb_kms"])
sab = ispec.read_solar_abundances(_ISPEC_SOLAR_ABUND_FILE)
br = (360000.0, float(rec.get("vmac", 3.8) or 3.8), float(rec.get("vsini", 1.8) or 1.8))
df = pd.read_csv(ROOT / "data/solar_reference/kpno_flux_atlas/kpno_PI_10581_10596.csv")
w, f = df["wavelength_air_A"].values / 10.0, df["residual_flux"].values
windows = [(10580.8, 10582.4), (10596.1, 10597.7)]
asp = float(SOLAR_ASPLUND2021["P"])
res = {"asplund": asp, "bounds": [asp - 1.2, asp + 1.2], "windows_A": windows, "kp_rows": int(len(w))}
def setup(ll_file):
    ll, iso, chem = _load_synth_resources(ll_file) if ll_file else _load_synth_resources()
    codes = _atom_codes(tuple(sorted({"C","N","O","Ni","P"})), chem, sab)
    state = {e: float(SOLAR_ASPLUND2021[e]) for e in ("C","N","O")}; state["Ni"] = 6.20; state["P"] = asp
    return ll, iso, codes, state
def chi2_at(ll, iso, codes, state, A, ww, ff):
    loc = dict(state); loc["P"] = A; fa = _fixed_ab(loc, codes); tot = 0.0
    for lo, hi in windows:
        m = (ww >= lo/10) & (ww <= hi/10); sw = np.arange(lo/10, hi/10 + 1e-4, 2e-4)
        sf = _synth_window(sw, atm, p, ll, iso, sab, fa, br, False, "/tmp/ispec_rya717")
        tot += float(np.sum(((ff[m] - np.interp(ww[m], sw, sf)) / 0.01) ** 2))
    return tot
IR = str(ROOT / "data/linelists/ispec_ir_9200_13000/atomic_lines.tsv")
for leg, llf in (("A_legacy_GES", None), ("C_real_IR", IR)):
    ll, iso, codes, state = setup(llf)
    nP = int(np.sum([str(e).strip() == "P 1" and 10575 < float(x) < 10600 for e, x in zip(ll["element"], ll["wave_A"])]))
    t = time.time()
    r = _fit_element(w, f, atm, p, "P", state, codes, windows, False, br, asp-1.2, asp+1.2, ll, iso, sab, "/tmp/ispec_rya717")
    res[leg] = {"P_lines_in_list_10575_10600": nP, "A": r["A_X"], "status": r["status"], "red_chi2": r["red_chi2"],
                "sigma_fit": r.get("sigma_fit"), "chi2_at": {str(a): chi2_at(ll, iso, codes, state, a, w, f) for a in (4.41, 5.41, 6.41)},
                "secs": round(time.time() - t)}
    print(leg, res[leg], flush=True)
# B: injection-recovery on a synthetic spectrum built on the KP pixel grid with the IR list
ll, iso, codes, state = setup(IR)
rng = np.random.default_rng(717)
res["B_injection"] = []
for A_true in (5.21, 5.41, 5.61):
    loc = dict(state); loc["P"] = A_true; fa = _fixed_ab(loc, codes)
    ws, fs = [], []
    for lo, hi in windows:
        m = (w >= lo/10) & (w <= hi/10); sw = np.arange(lo/10, hi/10 + 1e-4, 2e-4)
        sf = _synth_window(sw, atm, p, ll, iso, sab, fa, br, False, "/tmp/ispec_rya717")
        ws.append(w[m]); fs.append(np.interp(w[m], sw, sf))
    wsyn = np.concatenate(ws); fsyn = np.concatenate(fs) + rng.normal(0, 1/2000., size=sum(len(x) for x in fs))
    r = _fit_element(wsyn, fsyn, atm, p, "P", state, codes, windows, False, br, asp-1.2, asp+1.2, ll, iso, sab, "/tmp/ispec_rya717")
    res["B_injection"].append({"A_true": A_true, "A_rec": r["A_X"], "status": r["status"], "red_chi2": r["red_chi2"]})
    print("B", res["B_injection"][-1], flush=True)
(OUT / "p10581_rca.json").write_text(json.dumps(res, indent=1, default=float) + "\n")
