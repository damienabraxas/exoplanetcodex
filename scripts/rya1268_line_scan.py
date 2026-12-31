#!/usr/bin/env python3
"""RYA-1268 -- what absorbs at every line of an element, before any abundance is fitted.

    python3 scripts/rya1268_line_scan.py --element Zn --lo 3000 --hi 25000 --part 0/3 --out DIR

One row per canonical line inside a synthesis band. All fluxes are 1D-LTE Turbospectrum at the
literature solar abundance, on the band's own line list and holding-independent broadening:
  depth_alone     depth at line centre with every other atom removed (molecules follow the band rule)
                  -- hydrogen stays in, so a Balmer wing counts here; depth_model - depth_blend is what
                  the line itself adds
  depth_blend     depth at line centre with the element removed: what is there without the line
  own_share_win   the element's part of the absorption in the fit window
  wing_dex_equiv  change of the blend flux at centre when 30 A each side is synthesised (Fe I 3581
                  trap, RYA-730), as a fraction of depth_alone
  obs_<holding>   observed depth at line centre (deepest point within 0.05 A) 
Broadening is not a column: measured 2026-12-28, Turbospectrum derives the collision broadening of
every p-s and p-d line itself, and the fallback on the two IR Asplund Zn lines is worth < 0.01 dex.
It ranks and flags. It drops nothing.
"""
from __future__ import annotations
import argparse, sys, tempfile
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "scripts")]

def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--element", required=True); ap.add_argument("--lo", type=float, default=3000)
    ap.add_argument("--hi", type=float, default=25000); ap.add_argument("--part", default="0/1")
    ap.add_argument("--out", required=True); ap.add_argument("--ref", type=float, required=True)
    a = ap.parse_args()
    from config.synth_bands import SYNTH_BANDS, GAP_BANDS, GAP_SPECS
    from pipeline.nearuv_synth import build_solar_context
    from pipeline import abundances_derive as ad
    import measure_band_ew as mbe
    c = pd.read_csv(ROOT / "data/linelists/canonical_gf.csv", low_memory=False)
    c = c[c.species.isin([f"{a.element} I", f"{a.element} II"]) & c.wavelength_air_A.between(a.lo, a.hi)]
    c = c.sort_values("wavelength_air_A"); k, n = map(int, a.part.split("/"))
    c = c.iloc[k::n]
    hold = [(i, h.holding_id) for i in mbe._INSTRUMENT_HOLDINGS if not any(t in i for t in ('procyon', 'alpha', 'cnc'))
            for h in mbe.holdings_for(i) if 'solar' in h.holding_id]
    ctxs, rows, tmp = {}, [], tempfile.mkdtemp(prefix="scan_")
    def band(w):
        for nm, g in GAP_BANDS.items():
            if a.element in GAP_SPECS[nm]["elements"] and g.lo_A <= w < g.hi_A: return nm, g
        for nm, b in SYNTH_BANDS.items():
            if b.lo_A <= w < b.hi_A: return nm, b
        return None, None
    for r in c.itertuples():
        w0 = float(r.wavelength_air_A); nm, b = band(w0)
        d = dict(species=r.species, wavelength_air_A=w0, ep=r.excitation_potential_eV, log_gf=r.log_gf,
                 gf_tier=r.gf_tier, band=nm)
        if b is None:
            d["note"] = "no synthesis band covers it"; rows.append(d); continue
        if nm not in ctxs:
            ctxs[nm] = build_solar_context(a.element, 300000.0, linelist_file=str(b.linelist), star="solar")
        x = ctxs[nm]; ll = x["linelist"]; el = np.char.strip(ll["element"].astype(str))
        mine = np.char.startswith(el, a.element + " "); mol = bool(getattr(b, "use_molecules", False))
        def fl(grid, lst, A):
            return np.asarray(ad._synth_flux_at_abund(grid / 10, x["atmosphere"], x["teff"], x["logg"], x["feh"],
                x["vturb"], lst, x["isotopes"], x["solar_abund"], a.element, int(x["atom_code"]), A, R=300000.0,
                macroturbulence=float(x["macroturbulence"]), vsini=float(x["vsini"]), tmp_dir=tmp,
                **({"use_molecules": True} if mol else {})), float)
        W = ll["wave_A"].astype(float); hw = float(b.half_width_A)
        near = np.abs(W - w0) <= 40; L = ll[near]; M = mine[near]
        g = np.arange(w0 - hw - .5, w0 + hw + .505, .01); i0 = len(g) // 2; k_ = slice(50, -50)
        try:
            alone, noel, full = fl(g, L[M], a.ref), fl(g, L[~M], a.ref), fl(g, L, a.ref)
            G = np.arange(w0 - 30, w0 + 30, .02); wide = fl(G, L[~M], a.ref)
            nar = np.abs(L["wave_A"].astype(float) - w0) <= hw + 1.0
            noel_n = fl(g, L[~M & nar], a.ref) if (~M & nar).any() else np.ones_like(g)
            own = max(float(np.sum((noel - full)[k_])), 0); d["own_share_win"] = own / max(float(np.sum((1 - full)[k_])), 1e-9)
            d["depth_alone"] = 1 - alone[i0]; d["depth_blend"] = 1 - noel[i0]; d["depth_model"] = 1 - full[i0]
            d["ew_alone_mA"] = float(np.sum((1 - alone)[k_])) * 10
            d["blend_far_wing"] = noel_n[i0] - np.interp(w0, G, wide)
        except Exception as e:
            d["note"] = f"{type(e).__name__}: {e}"[:200]
        o = ll[(np.abs(W - w0) <= .3) & ~mine]
        o = o[np.argsort(-o["theoretical_depth"])][:4] if "theoretical_depth" in ll.dtype.names else o[:4]
        d["neighbours"] = "; ".join(f"{str(q['element']).strip()} {float(q['wave_A']):.3f} d={float(q['theoretical_depth']):.2f}" for q in o)
        for inst, hid in hold:
            try:
                win = mbe.load_window_ex(inst, w0, 1.5, holding=hid)
                s = np.abs(win.wave - w0) <= .05
                if s.any(): d["obs_" + hid] = 1 - float(np.min(win.flux[s]))
            except (LookupError, ValueError, OSError, SystemExit): pass
        rows.append(d); print(nm, w0, {q: (round(v, 3) if isinstance(v, float) else v) for q, v in d.items() if q not in ("band",)}, flush=True)
    Path(a.out).mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(Path(a.out) / f"part{k}.csv", index=False); return 0


if __name__ == "__main__":
    raise SystemExit(main())
