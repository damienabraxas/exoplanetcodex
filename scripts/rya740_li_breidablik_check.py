"""RYA-740: reproduce Wang+2021's solar 3D NLTE minus 1D LTE for Li I 6707 with their public grid.

Wang, Nordlander, Asplund et al. 2021 (MNRAS 500, 2159) fit the KPNO/Hamburg flux atlas in 1D LTE
(MARCS): EW 0.30 pm, A = 0.98, which their 3D NLTE grid (Balder on Stagger, 7Li) maps to 0.96. That
cited difference is what data/reference/li_wang2021/ carries into the ORCH. This script checks it
the same-EW way, from OUR curves of growth, with the authors' published interpolator Breidablik:

  step 1 (pipeline venv):    python scripts/rya740_li_breidablik_check.py --cog
     Li-only syntheses of the four NIST/GES Li components from the route's own context
     (pipeline.nearuv_synth.build_solar_context: ATLAS9.Castelli) and on MARCS.GES, terrestrial
     isotopes as the route runs them -> data/audit/rya740/li_cog.json
  step 2 (Breidablik venv):  python -I scripts/rya740_li_breidablik_check.py --invert
     pip install breidablik==1.5.1 in a SEPARATE venv (it pins its own numpy/scipy). For each 1D LTE
     A, the EW it predicts -> REW -> Breidablik 3D NLTE A at the Sun (5772/4.438/0.0, inside the
     Stagger grid, A(Li) inside -0.5..4: no extrapolation) -> data/audit/rya740/li_breidablik_validation.json

Measured 2026-12-09: delta = -0.023 dex on the MARCS curve of growth (Wang's own -0.02), -0.010 on
the ATLAS9 one, both flat over A = 0.8-1.1. The baseline difference is our atmosphere's, not the grid's.
"""
from __future__ import annotations

import argparse
import json
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
COG = ROOT / "data/audit/rya740/li_cog.json"
OUT = ROOT / "data/audit/rya740/li_breidablik_validation.json"
SUN = (5772.0, 4.438, 0.0)
A_GRID = (0.8, 0.9, 0.95, 0.98, 1.0, 1.05, 1.1)
LI_CENTRE_A = 6707.8


def cog() -> None:
    import numpy as np
    sys.path.insert(0, str(ROOT))
    from pipeline import abundances_derive as ad
    from pipeline.nearuv_synth import build_solar_context
    ctx = build_solar_context("Li", 115000.0, apply_canonical_gf=True)
    ll = ctx["linelist"]
    li = ll[(ll["element"] == "Li 1") & (ll["wave_A"] > 6707) & (ll["wave_A"] < 6709)]
    assert len(li) == 4, f"expected the 4 Li 6707 components, found {len(li)}"
    w = np.arange(6705.5, 6710.0, 0.004) / 10.0
    td = tempfile.mkdtemp()
    atm = {"ATLAS9.Castelli": ctx["atmosphere"],
           "MARCS.GES": ad._load_atmosphere(ctx["teff"], ctx["logg"], ctx["feh"], ctx["vturb"],
                                            model_grid="MARCS.GES")}
    out = {"components": [(float(r["wave_A"]), float(r["loggf"]),
                           int(r["spectrum_synthe_isotope"])) for r in li],
           "params": {k: float(ctx[k]) for k in ("teff", "logg", "feh", "vturb")}, "ew_mA": {}}
    for name, at in atm.items():
        def f(a):
            return ad._synth_flux_at_abund(w, at, ctx["teff"], ctx["logg"], ctx["feh"],
                                           ctx["vturb"], li, ctx["isotopes"],
                                           ctx["solar_abund"], "Li", 3, a, tmp_dir=td)
        base = f(-3.0)
        out["ew_mA"][name] = {str(a): float(np.trapezoid(np.clip(base - f(a), 0, None), w) * 1e4)
                              for a in A_GRID}
        print(name, out["ew_mA"][name], flush=True)
    COG.parent.mkdir(parents=True, exist_ok=True)
    COG.write_text(json.dumps(out, indent=1) + "\n")


def invert() -> None:
    import warnings
    import numpy as np
    import breidablik
    from breidablik.interpolate.rew import Rew
    warnings.simplefilter("ignore")
    d = json.loads(COG.read_text())
    r3 = Rew(dim=3)
    r1 = Rew(dim=1)   # Breidablik's 1D NLTE (MARCS) inversion, 670.8 nm only (Wang+2021 Sect. 6)
    res = {"breidablik_version": getattr(breidablik, "__version__", "1.5.1"), "sun": SUN,
           "cited": {"source": "Wang+2021 Fig. 12", "ew_pm": 0.30, "A_1d_lte_marcs": 0.98,
                     "A_3d_nlte": 0.96, "delta": -0.02}, "rows": {}}
    for name, tab in d["ew_mA"].items():
        rows = []
        for a_s, ew in tab.items():
            rew = float(np.log10(ew * 1e-3 / LI_CENTRE_A))
            a3 = float(np.squeeze(r3.find_abund(*SUN, rew)))
            a1 = float(np.squeeze(r1.find_abund(*SUN, rew)))
            rows.append({"A_1d_lte": float(a_s), "ew_mA": ew, "rew": rew, "A_3d_nlte": a3,
                         "delta": round(a3 - float(a_s), 4), "A_1d_nlte": a1,
                         "delta_1d_nlte": round(a1 - float(a_s), 4)})
        res["rows"][name] = rows
        print(name, "3D NLTE", [r["delta"] for r in rows], "1D NLTE",
              [r["delta_1d_nlte"] for r in rows])
    OUT.write_text(json.dumps(res, indent=1) + "\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--cog", action="store_true")
    g.add_argument("--invert", action="store_true")
    a = ap.parse_args()
    cog() if a.cog else invert()
