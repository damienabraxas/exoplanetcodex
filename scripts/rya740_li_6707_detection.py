"""RYA-740 Phase 6: is solar Li I 6707 a DETECTION, and does the route recover what is injected?

Runs the production route (`scripts/derive_band_products.py`, the ORCH's VIS ts-lte SYNTH GRADED
argv from rya740_li_6707_sensitivity.route_argv) with `pipeline.abundances_derive._fit_synth_flux`
wrapped -- the route's own fitter, on the route's own pixels after its own continuum rule. The
wrapper acts only on the window holding Li 6707.76; every other call passes through untouched.

Per holding it records, to data/audit/rya740/detection/<holding>.json:

  zero_li     chi2 at A(Li) = -5 (no line) vs the best fit, on the same pixels. The fitter's sigma
              is a fixed 0.01 placeholder, so the raw delta-chi2 is NOT a significance. It is
              rescaled to the measured residual RMS of the best fit (red chi2 -> 1, which also
              absorbs model mismatch: conservative) and divided by the pixels per resolution
              element (correlated pixels are not independent). z = sqrt(delta-chi2_eff).
  inject      residual-preserving injection: obs' = obs - model(A_best) + model(A_inj), refit.
              Keeps the real noise AND the real model mismatch. A_inj spans an undetectable
              -1.0 to 1.5. RYA-563 regression: a value the data cannot support must come back
              unconstrained (frac_rise ~ 0 / large sigma), never as a confident number.
  noise       model(0.96) + Gaussian noise at the measured residual RMS, 20 realisations: the
              statistical scatter of the route at the solar value.

Usage: python scripts/rya740_li_6707_detection.py [--holding H ...] [--realisations 20]
"""
from __future__ import annotations

import argparse
import inspect
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))
from rya740_li_6707_sensitivity import HOLDINGS, route_argv  # noqa: E402

OUT = ROOT / "data/audit/rya740/detection"
LI_A = 6707.764
A_INJ = (-1.0, 0.0, 0.5, 0.8, 0.96, 1.2, 1.5)
A_ZERO = -5.0


def _model_on_pixels(ad, b: dict, a_x: float, ow: np.ndarray) -> np.ndarray:
    """model(A) on the observed pixels, built from the fitter's own arguments and grid."""
    wstep = ad.SYNTH_FIT_WSTEP_NM
    sw = np.arange(b["wave_base"], b["wave_top"] + wstep * 0.5, wstep)
    kw = dict(atmosphere=b["atmosphere"], teff=b["teff"], logg=b["logg"], feh=b["feh"],
              vturb=b["vturb"], linelist=b["linelist"], isotopes=b["isotopes"],
              solar_abund=b["solar_abund"], element=b["element"], atom_code=b["atom_code"],
              R=b["R"], macroturbulence=b["vmac"], vsini=b["vsini"], tmp_dir=b["tmp_dir"])
    if b.get("use_molecules"):
        kw["use_molecules"] = True
    if b.get("atmosphere_layers_file") is not None:
        kw["atmosphere_layers_file"] = b["atmosphere_layers_file"]
    sf = ad._synth_flux_at_abund(sw, trial_A=float(a_x), **kw)
    return np.interp(ow, sw, sf, left=1.0, right=1.0)


def install(record: dict, realisations: int) -> None:
    import pipeline.abundances_derive as ad
    orig = ad._fit_synth_flux
    sig = inspect.signature(orig)

    def wrapped(*a, **k):
        res = orig(*a, **k)
        b = sig.bind(*a, **k)
        b.apply_defaults()
        b = dict(b.arguments)
        if not (b["wave_base"] * 10 < LI_A < b["wave_top"] * 10) or b.get("nlte_deck"):
            return res
        if "base" in record:          # a second leg over the same window: measured once
            record.setdefault("repeat_calls", []).append(res.get("A_X"))
            return res
        if res.get("status") != "ok":
            record["base"] = {"status": res.get("status"), "A": res.get("A_X")}
            return res
        ow_all, of_all = np.asarray(b["obs_wave_nm"], float), np.asarray(b["obs_flux"], float)
        m = (ow_all >= b["wave_base"]) & (ow_all <= b["wave_top"]) & np.isfinite(of_all)
        ow, of = ow_all[m], of_all[m]
        a_best = float(res["A_X"])
        mb = _model_on_pixels(ad, b, a_best, ow)
        resid = of - mb
        rms = float(np.sqrt(np.mean(resid ** 2)))
        fwhm_nm = (LI_A / 10.0) / float(b["R"])
        pix_nm = float(np.median(np.diff(ow)))
        ppr = max(fwhm_nm / pix_nm, 1.0)
        m0 = _model_on_pixels(ad, b, A_ZERO, ow)
        chi_best = float(np.sum(resid ** 2) / rms ** 2)
        chi_zero = float(np.sum((of - m0) ** 2) / rms ** 2)
        dchi_eff = (chi_zero - chi_best) / ppr
        ew_mA = float(np.trapezoid(m0 - mb, ow) * 1e4)
        record["base"] = {"A": a_best, "red_chi2_route": res.get("red_chi2"),
                          "n_pix": int(ow.size), "resid_rms": rms,
                          "pix_per_resel": ppr, "model_li_ew_mA": ew_mA,
                          "frac_rise_weaker": res.get("frac_rise_weaker"),
                          "edge_distance_dex": res.get("edge_distance_dex")}
        record["zero_li"] = {"A_zero": A_ZERO, "delta_chi2_rescaled": chi_zero - chi_best,
                             "delta_chi2_eff": dchi_eff,
                             "z": float(np.sqrt(max(dchi_eff, 0.0))),
                             "li_depth_max": float(np.max(m0 - mb)),
                             "depth_over_rms": float(np.max(m0 - mb) / rms)}

        def refit(flux):
            a2 = dict(b)
            a2["obs_wave_nm"], a2["obs_flux"] = ow, flux
            r = orig(**a2)
            return {"A_rec": r.get("A_X"), "status": r.get("status"),
                    "frac_rise_weaker": r.get("frac_rise_weaker"),
                    "sigma_A": r.get("sigma_A"),
                    "edge_distance_dex": r.get("edge_distance_dex")}

        record["inject"] = []
        for ai in A_INJ:
            r = refit(resid + _model_on_pixels(ad, b, ai, ow))
            record["inject"].append({"A_inj": ai, **r})
            print(f"[inject] {ai:+.2f} -> {r}", flush=True)
        rng = np.random.default_rng(740)
        m96 = _model_on_pixels(ad, b, 0.96, ow)
        recs = []
        for _ in range(realisations):
            recs.append(refit(m96 + rng.normal(0.0, rms, size=ow.size)))
        vals = np.array([r["A_rec"] for r in recs if r["status"] == "ok"], float)
        record["noise"] = {"A_true": 0.96, "n": realisations, "n_ok": int(vals.size),
                           "mean": float(vals.mean()) if vals.size else None,
                           "std": float(vals.std(ddof=1)) if vals.size > 1 else None,
                           "values": vals.tolist()}
        return res

    ad._fit_synth_flux = wrapped


def child(instrument: str, holding: str, realisations: int) -> None:
    record: dict = {"holding": holding, "instrument": instrument}
    install(record, realisations)
    import derive_band_products as dbp
    out = OUT / holding
    out.mkdir(parents=True, exist_ok=True)
    sys.argv = ["derive_band_products.py"] + route_argv(instrument, holding, out)
    dbp.main()
    (OUT / f"{holding}.json").write_text(json.dumps(record, indent=1, default=float) + "\n")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--holding", action="append")
    ap.add_argument("--instrument")
    ap.add_argument("--realisations", type=int, default=20)
    ap.add_argument("--child", action="store_true")
    a = ap.parse_args()
    if a.child:
        child(a.instrument, a.holding[0], a.realisations)
        return
    OUT.mkdir(parents=True, exist_ok=True)
    want = set(a.holding or [h for _, h in HOLDINGS])
    for inst, h in HOLDINGS:
        if h not in want:
            continue
        with open(OUT / f"{h}.log", "w") as fh:
            rc = subprocess.call([sys.executable, __file__, "--child", "--instrument", inst,
                                  "--holding", h, "--realisations", str(a.realisations)],
                                 stdout=fh, stderr=subprocess.STDOUT, cwd=ROOT)
        print(f"[{'ok' if rc == 0 else f'rc={rc}'}] {h}", flush=True)


if __name__ == "__main__":
    main()
