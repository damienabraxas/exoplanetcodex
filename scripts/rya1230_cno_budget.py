#!/usr/bin/env python3
"""RYA-1230 -- assemble the RYA-587 budget for every re-run C/N/O band product.

    python3 scripts/rya1230_cno_budget.py --legs DIR --nominal N_DIR CO_DIR --stage DIR

Ryan, 2026-09-26: a re-run owes its uncertainty, not just its value. Template: RYA-1226's
`rya1226_migrate_nearuv_budget.build`, the one path that has carried products through the
contract. Every term below is MEASURED on the product's OWN pool by a paired leg
(`scripts/rya1230_cno_budget_legs.py`), or is the sourced value RYA-1226 already carried,
with its evidence and its flag. Anything the evidence cannot price is left out and the
CONTRACT holds it -- `validate()` issues the verdict, not this script.

  measurement         std(ddof=1)/sqrt(N) of the accepted pool (line_scatter)
  transition_data     canonical_gf per-line sigma (NIST class for C/N/O), joined on lambda
                      AND EP (RYA-1037); lines sharing one source are fully correlated
  stellar.xi          central paired dA/dxi at 0.90/1.10 km/s, stamped legs (RYA-1178 A),
                      x RYA-1089's delta_xi = 0.2912 km/s
  stellar.teff/logg/  DEFINED zero, the RYA-1226 solar convention (pinned; Teff 1 K)
  metallicity
  continuum           |paired median(A[q97] - A[q80])| / 2 -- the model-guided rule's
                      pixel-selection quantile either side of the nominal q90
  profile_ew          |paired median(A[+/-0.25 A core] - A[nominal window])|
  model_atmosphere    |paired median(A[MARCS.GES] - A[ATLAS9.Castelli])|
  telluric            per line: measured sky depth (raw / independent-correction pair) ->
                      measured residual of THIS holding against an independent correction
                      on the telluric pixels -> dex through the line's own dA/df (the
                      +0.1% continuum leg). 0 where the sky has no pixel above its clean edge.
  blends              N I only: the CN inside the profile follows A(C); central paired
                      response to A(C) +/- 0.10 scaled to AGSS21's sigma(C) = 0.04
  nlte                N/A on a 1D-LTE leg; on a departure leg ASPLUND+2021's rule: half the
                      pool's own non-LTE correction, floor 0.03 (RYA-1232; was RYA-1032's
                      cross-element 0.043)
  model_atmosphere    (+) on a 3D leg, half the pool's own 3D effect (Asplund+2021's
                      inhomogeneity term), in quadrature
  pseudo_continuum    N/A: the continuum is observed in these bands and placed per line
  hfs_isotopes        N/A where every pool line has hfs_n_components == 1; DEFINED 0 where every
                      split line's components are in its band's synthesis list (RYA-1251)
  molecular_coupling  N/A: atomic selector
  holding_instrument  MEASURED 0: SynthesisHandler harness residual (RYA-869)
"""
from __future__ import annotations

import argparse
import glob
import json
import math
import re
import shlex
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))

from pipeline.uncertainty_contract import (  # noqa: E402
    UncertaintyError, assemble, pool_digest, product_scope, transition_data, validate)
from pipeline.paired_differential import UnpairableProducts, paired_differential  # noqa: E402

GF = ROOT / "data/linelists/canonical_gf.csv"
from pipeline.asplund_atmosphere import scott_atmosphere  # noqa: E402,F401
DELTA_XI = 0.2912
XI_STEP = 0.10
C_STEP, SIGMA_C = 0.10, 0.04
SIGMA_C_SOURCE = "Asplund, Amarsi & Grevesse 2021 (A&A 653, A141) Table 2: A(C) = 8.46 +/- 0.04"
CSCALE = 0.001
SPECIES = {"C": "C I", "N": "N I", "O": "O I", "Fe": "Fe I"}
#: RYA-1232: Fe II units carry --ion II; the canonical_gf species is ion-specific.
SPECIES_ION = {("Fe", "II"): "Fe II"}


def _selector(args: list[str]) -> str | None:
    """The product's selector, from the pool the unit measured, suffixed for the RYA-470 IR
    hyperfine special case so it publishes BESIDE the standard product, never over it."""
    from pipeline import free_continuum as _fc
    return _fc.selector(_pool_selector(args), _fc.FLAG in args)


def _pool_selector(args: list[str]) -> str | None:
    """The product's selector, from the pool the unit measured (RYA-1233: Codex and Deep pools
    published with NO selector, so the two grades shared one identity and coverage could not
    see either -- Fe's convention is selector = tier = GRADED / DEEPGRADED)."""
    if "--lines-from-set" in args:
        return "SET-" + args[args.index("--lines-from-set") + 1].split("=")[0]
    if "--lines-deep-graded" in args:
        return "DEEPGRADED"
    if "--lines-tier" in args and args[args.index("--lines-tier") + 1] == "graded":
        return "GRADED"
    #: RYA-1232: the Reference pool is its own identity (Fe: selector = tier = REFERENCE);
    #: mapping it to ALL published 60 Reference products beside, not in place of, the
    #: legacy Reference rows
    if "--lines-tier" in args and args[args.index("--lines-tier") + 1] == "reference":
        return "REFERENCE"
    return None


def _tier(args: list[str]) -> str:
    sel = _pool_selector(args)
    return sel if sel in ("GRADED", "DEEPGRADED", "REFERENCE") else "ALL"


def _arg(args, flag, default=None):
    return args[args.index(flag) + 1] if flag in args else default


def _acc(df: pd.DataFrame) -> pd.DataFrame:
    return df[df["in_aggregate"] == True]  # noqa: E712


def _paired(leg: pd.DataFrame, nom: pd.DataFrame, n_product: int, aggregation="median") -> dict:
    # RYA-1251: no line in-aggregate in both legs is a pool that moved ALL the way -- the
    # component is not measured and the product holds, like any moved pool. Raised, it
    # killed the whole element's budget assembly after 603 legs (Na, one unit).
    try:
        r = paired_differential(leg, nom, aggregator=aggregation)
    except UnpairableProducts:
        return {"median": float("nan"), "effect": float("nan"), "aggregation": aggregation,
                "n_paired": 0, "moved": True}
    return {"median": float(r.median), "effect": float(getattr(r, aggregation)),
            "aggregation": aggregation, "n_paired": int(r.n_paired),
            "moved": int(r.n_paired) != n_product}


def _leg_lines(legdir: Path, stem: str) -> pd.DataFrame | None:
    """The leg's per-line file for this product. The stem carries the EFFECTIVE range
    (`lo_hi`), which a leg can clip differently (the +/-0.25 A core leg reads 4200_6909
    where the nominal reads 4200_6908), so the match ignores those two numbers and must be
    unique."""
    f = legdir / stem
    if f.exists():
        return pd.read_csv(f)
    pat = re.sub(r"^([A-Z][a-z]?I+)_\d+_\d+_", r"\1_*_*_", stem)
    hits = [h for h in glob.glob(str(legdir / pat))
            if re.sub(r"^([A-Z][a-z]?I+)_\d+_\d+_", "", Path(h).name)
            == re.sub(r"^([A-Z][a-z]?I+)_\d+_\d+_", "", stem)]
    return pd.read_csv(hits[0]) if len(hits) == 1 else None


# ── telluric ────────────────────────────────────────────────────────────────────
_SKY = {"kpno_solar_atlas": ("kpno_solar_atlas", "solar_kpno", "solar_kpno_kurucz2005_corrected"),
        "iag_fts_solar_atlas": ("kpno_solar_atlas", "solar_kpno", "solar_kpno_kurucz2005_corrected"),
        #: HARPS raw cannot set a clean edge (continuum S/N ~31 < the 200 science floor,
        #: telluric_observability refuses a verdict), so its sky MAP is Kitt Peak's too --
        #: line positions are the atmosphere's; the residual is still HARPS's own.
        "harps": ("kpno_solar_atlas", "solar_kpno", "solar_kpno_kurucz2005_corrected"),
        "crires_plus": ("kpno_solar_atlas", "solar_kpno", "solar_kpno_kurucz2005_corrected")}
#: INDEPENDENT corrections to difference each holding against on the telluric pixels, in
#: order. A candidate byte-identical to raw in THIS window is not a correction there (KP
#: molecfit leaves the 9000-9300 A H2O band untouched, RYA-1190) and is skipped -- using it
#: measured the whole sky as kurucz2005's "residual" on C I 9061 (0.33 flux, 5 dex).
_INDEPENDENT = {"solar_kpno_molecfit_corrected": [("kpno_solar_atlas", "solar_kpno_kurucz2005_corrected"),
                                                  ("iag_fts_solar_atlas", "solar_iag"),
                                                  #: RYA-1232: IAG capped at 10000 A left
                                                  #: 10000-11160 A uncovered (C I 10683,
                                                  #: Fe I 10142 held); CRIRES+ Y is another
                                                  #: site's correction over 9802-10794 A.
                                                  ("crires_plus", "solar_crires_plus_y_wide_rya1054"),
                                                  ("crires_plus", "solar_crires_plus_j_rya1219")],
                "solar_crires_plus_j_rya1219": [("kpno_solar_atlas", "solar_kpno_molecfit_corrected"),
                                                ("iag_fts_solar_atlas", "solar_iag")],
                "solar_kpno_kurucz2005_corrected": [("kpno_solar_atlas", "solar_kpno_molecfit_corrected"),
                                                    ("iag_fts_solar_atlas", "solar_iag")],
                "solar_iag": [("kpno_solar_atlas", "solar_kpno_kurucz2005_corrected"),
                              ("kpno_solar_atlas", "solar_kpno_molecfit_corrected"),
                              ("crires_plus", "solar_crires_plus_j_rya1219")],
                #: RYA-1251: the IAG Reiners 2016 blue-arm holding was missing here (KeyError
                #: held every Reiners product); KP's two reductions are independent of it.
                "solar_iag_reiners2016": [("kpno_solar_atlas", "solar_kpno_kurucz2005_corrected"),
                                          ("kpno_solar_atlas", "solar_kpno_molecfit_corrected")],
                "solar_harps_molecfit_corrected": [("kpno_solar_atlas", "solar_kpno_kurucz2005_corrected"),
                                                   ("iag_fts_solar_atlas", "solar_iag")],
                #: RYA-1233: the Elgueta CRIRES+ Y products (9800-10796 A). Independent
                #: corrections there: KP molecfit (full coverage), IAG (to 10650 A), Kurucz
                #: 2005 (to 10010 A). The two Y holdings are ONE source (sp/Sun_Y_rv.dat), so
                #: neither is the other's independent check.
                "solar_crires_plus_y_wide_rya1054": [("kpno_solar_atlas", "solar_kpno_molecfit_corrected"),
                                                     ("iag_fts_solar_atlas", "solar_iag"),
                                                     ("kpno_solar_atlas", "solar_kpno_kurucz2005_corrected")],
                "solar_crires_plus_y_rya794": [("kpno_solar_atlas", "solar_kpno_molecfit_corrected"),
                                               ("iag_fts_solar_atlas", "solar_iag"),
                                               ("kpno_solar_atlas", "solar_kpno_kurucz2005_corrected")],
                #: CRIRES+ H has NO independent correction on the Mac (KP/IAG stop short of H);
                #: its residual needs the raw/corrected CRIRES+ pair on Sirius (RYA-1192).
                "solar_crires_plus_h_rya1094": [],
                #: RYA-1232: our full-arm corrected H. Independent correction = Elgueta+2026's
                #: own reduction of the same night (a different telluric removal).
                "solar_crires_plus_h_rya1232": [("crires_plus", "solar_crires_plus_h_rya1094")],
                "solar_crires_plus_k_rya1219": []}
#: RYA-1232 -- holdings that carry their OWN molecfit transmission per pixel (`min_mtrans`
#: in the rest-frame CSV). KP's raw/corrected sky pair stops at 13000 A, so no H-band product
#: ever had its telluric component resolved; for these the sky is the model the correction
#: divided by. No reduction-difference null applies (it is a model, not a ratio of two
#: reductions); a pixel is telluric where the model absorbs more than OWN_SKY_EDGE.
_OWN_SKY = {"solar_crires_plus_h_rya1232":
            "data/results/rya1214_crires_jk/solar_crires_plus_h_rya1232_rest.csv",
            #: K: no other K-band correction exists anywhere in our holdings, so its residual
            #: is BOUNDED by the caller from a measured ratio (cn_budget: the J arm's)
            "solar_crires_plus_k_rya1219":
            "data/results/rya1214_crires_jk/solar_crires_plus_k_rya1219_rest.csv"}
OWN_SKY_EDGE = 0.01
#: RYA-1251 -- a holding no independent correction covers ANYWHERE (K) is bounded as the CN
#: route bounds it (RYA-1232): its own molecfit sky absorption x the residual/absorption ratio
#: MEASURED on the J arm (same instrument, night and RYA-1219 molecfit pipeline). The value is
#: the one data/results/rya1232/cno_publish records ("BOUNDED by j_cn_crires's measured
#: residual/absorption ratio 0.1632").
_RATIO_FROM = {"solar_crires_plus_k_rya1219":
               ("the J arm's measured residual/absorption ratio (RYA-1232 CN budget)", 0.1632)}
_EDGE: dict = {}
_SPAN: dict = {}


def _full_span(H, inst, hold):
    if (inst, hold) not in _SPAN:
        #: a holding can be registered more than once (solar_crires_plus_j_rya1219 has a
        #: RYA-1219 molecfit reader and an Elgueta reader); use the first span that loads
        last = None
        for spec in (sp for specs in H._INSTRUMENT_HOLDINGS.values() for sp in specs
                     if sp.holding_id == hold and sp.span_A):
            lo, hi = spec.span_A
            try:
                _SPAN[(inst, hold)] = H.load_window_ex(inst, 0.5 * (lo + hi), 0.5 * (hi - lo),
                                                       holding=hold, allow_uncorrected=True)
                break
            except LookupError as exc:
                last = exc
        else:
            raise last
    return _SPAN[(inst, hold)]


def _telluric_own_sky(instrument, holding, w0, hw, sky_of=None, independent=None) -> dict:
    import measure_band_ew as H
    sky_of = sky_of or holding
    if sky_of not in _OWN_SKY_CACHE:
        _OWN_SKY_CACHE[sky_of] = pd.read_csv(ROOT / _OWN_SKY[sky_of])
    d = _OWN_SKY_CACHE[sky_of]
    g = np.linspace(w0 - hw, w0 + hw, 400)
    t = np.interp(g, d["wavelength_air_A"], d["min_mtrans"])
    P = (1.0 - t) > OWN_SKY_EDGE
    ev = {"sky_pair": f"{sky_of} min_mtrans (molecfit model)", "clean_edge": OWN_SKY_EDGE,
          "clean_window_null": 0.0, "sky_baseline": 1.0, "n_px": int(g.size),
          "n_telluric_px": int(P.sum()), "max_depth": float(max(0.0, 1.0 - t.min()))}
    if not P.any():
        ev["residual_flux"] = 0.0
        ev["sky_absorption"] = 0.0
        return ev
    ev["sky_absorption"] = float(np.mean(np.clip(1.0 - t[P], 0, None)) * P.mean())
    if sky_of == holding:
        own = np.interp(g, d["wavelength_air_A"], d["flux_normalized"])
    else:
        x = _full_span(H, instrument, holding)
        own = np.interp(g, x.wave, x.flux)
    for ind_inst, ind in (independent if independent is not None else _INDEPENDENT.get(holding, [])):
        try:
            x = H.load_window_ex(ind_inst, w0, hw + 0.5, holding=ind, allow_uncorrected=True)
        except LookupError:
            continue
        ref = np.interp(g, x.wave, x.flux)
        ratio = own / ref
        rbase = float(np.median(ratio[~P])) if (~P).sum() >= 3 else float(np.median(ratio))
        ev["residual_basis"] = f"{holding} vs independent correction {ind}, baseline-removed"
        ev["residual_flux"] = float(np.mean(np.abs(ratio[P] - rbase)) * P.mean())
        return ev
    ev["residual_flux"] = None
    ev["residual_basis"] = f"NO independent correction covers {w0:.3f} A for {holding}"
    return ev


_OWN_SKY_CACHE: dict = {}

def telluric_line(instrument, holding, w0, hw, band_lo, band_hi) -> dict:
    if holding == "solar_crires_plus_h_rya1094":
        # RYA-1233: Kitt Peak stops at 13000 A; the H-arm sky is CRIRES+'s own (molecfit
        # mtrans of our Vesta IDPs) and the independent correction is our molecfit.
        from pipeline.crires_h_sky import telluric_line as _h
        ev = _h(w0, hw)
        if ev.get("residual_flux") is None and ev.get("sky_absorption") is None:
            #: RYA-1251: past the Vesta IDP segments (Na I 17038), the sky is our full-arm H
            #: molecfit model (rya1232, 14943-17585 A) and the same night's rya1232 reduction
            #: is the independent correction -- the pairing rya1232 already uses the other way.
            ev = _telluric_own_sky(instrument, holding, w0, hw,
                                   sky_of="solar_crires_plus_h_rya1232",
                                   independent=[("crires_plus", "solar_crires_plus_h_rya1232")])
            ev["residual_basis"] = ev.get("residual_basis", "") + \
                " (sky = rya1232 molecfit model: no Vesta IDP segment covers this line)"
        return ev
    import measure_band_ew as H
    from pipeline import telluric_observability as T
    if holding in _OWN_SKY:
        return _telluric_own_sky(instrument, holding, w0, hw)
    sky_inst, raw, cor = _SKY.get(instrument, _SKY["kpno_solar_atlas"])
    if w0 > 10000.0:
        #: Kurucz 2005 stops at 10000 A; beyond it the sky is raw KP over the RYA-1230
        #: full-coverage molecfit holding (0 A raw, 505bdf0f).
        cor = "solar_kpno_molecfit_corrected"
    key = (raw, cor, band_lo, band_hi)
    if key not in _EDGE:
        snr, _ = T.band_continuum_snr(H, sky_inst, raw, band_lo, band_hi, max(hw, 2.0))
        _EDGE[key] = T.thresholds(snr).clean_max_depth
    if ("null", raw, cor) not in _EDGE:
        #: 🔴 THE CLEAN-WINDOW NULL. raw / corrected differs by REDUCTION everywhere, not
        #: only where the sky absorbs (C I 4269 read "telluric" pixels in the blue). Measure
        #: that pair's own dip statistic where no molecular telluric line exists --
        #: 4300-4900 A, blueward of every O2/H2O band -- and require a telluric pixel to
        #: clear it (RYA-1192: "a template needs a clean-window null").
        dips = []
        for c0 in (4300.0, 4450.0, 4600.0, 4750.0, 4900.0):  # null measured on THIS pair
            gg = np.linspace(c0 - 1.0, c0 + 1.0, 400)
            a_ = H.load_window_ex(sky_inst, c0, 1.5, holding=raw, allow_uncorrected=True)
            b_ = H.load_window_ex(sky_inst, c0, 1.5, holding=cor, allow_uncorrected=True)
            tt = np.interp(gg, a_.wave, a_.flux) / np.interp(gg, b_.wave, b_.flux)
            dips.append(float(np.percentile(np.median(tt) - tt, 99.5)))
        _EDGE[("null", raw, cor)] = max(dips)
    edge = max(_EDGE[key], _EDGE[("null", raw, cor)])
    g = np.linspace(w0 - hw, w0 + hw, 400)

    def flux(inst, hold):
        try:
            x = H.load_window_ex(inst, w0, hw + 0.5, holding=hold, allow_uncorrected=True)
        except LookupError:
            #: CRIRES+ readers validate frame-control lines that only exist across the full
            #: arm, so a few-A window cannot pass; read the holding's full span once (the
            #: SAME flux its own fit read) and slice it
            x = _full_span(H, inst, hold)
            if not (x.wave.min() <= g.min() and g.max() <= x.wave.max()):
                raise
        return np.interp(g, x.wave, x.flux)

    t = flux(sky_inst, raw) / flux(sky_inst, cor)
    base = float(np.median(t))
    P = (base - t) > edge
    ev = {"sky_pair": f"{raw}/{cor}", "clean_edge": edge,
          "clean_window_null": _EDGE[("null", raw, cor)], "sky_baseline": base,
          "n_px": int(g.size), "n_telluric_px": int(P.sum()),
          "max_depth": float(max(0.0, base - t.min()))}
    if not P.any():
        ev["residual_flux"] = 0.0
        ev["sky_absorption"] = 0.0
        return ev
    #: the window's mean sky absorption (fraction-weighted), so a residual-to-absorption
    #: ratio measured on covered windows can bound an uncovered one (RYA-1230 CN)
    ev["sky_absorption"] = float(np.mean(np.clip(base - t[P], 0, None)) * P.mean())
    try:
        own = flux(instrument, holding)
    except LookupError as exc:
        #: the sky is measured (KP pair) but this holding's window loader has a gap here
        ev["residual_flux"] = None
        ev["residual_basis"] = f"holding loader cannot serve this window: {str(exc)[:100]}"
        return ev
    if np.array_equal(own, flux(sky_inst, raw)) if instrument == sky_inst else False:
        #: this holding is the raw flux here: nothing was corrected, the residual IS the sky
        ev["residual_basis"] = "holding byte-identical to raw in this window: full depth"
        ev["residual_flux"] = float(np.mean(np.clip(base - t[P], 0, None)) * P.mean())
        return ev
    raw_f = flux(sky_inst, raw)
    ref = None
    for ind_inst, ind in _INDEPENDENT.get(holding, []):
        try:
            cand = flux(ind_inst, ind)
        except Exception:                                    # noqa: BLE001 -- not staged / no coverage
            continue
        if ind_inst == sky_inst and np.array_equal(cand, raw_f):
            continue
        ref = cand
        break
    if ref is None:
        ev["residual_flux"] = None
        ev["residual_basis"] = f"NO independent correction covers {w0:.3f} A for {holding}"
        return ev
    ratio = own / ref
    rbase = float(np.median(ratio[~P])) if (~P).sum() >= 3 else float(np.median(ratio))
    ev["residual_basis"] = f"{holding} vs independent correction {ind}, baseline-removed"
    ev["residual_flux"] = float(np.mean(np.abs(ratio[P] - rbase)) * P.mean())
    return ev


# ── one product ────────────────────────────────────────────────────────────────
FEATURE_A = 0.5
#: a +0.1% continuum change moves a physical line by ~0.001-0.01 dex; above this it is a flip
LEG_FLIP_DEX = 0.05


def _near(waves, pool, tol: float = 1e-3):
    """Boolean mask: which of `waves` lie within `tol` A of ANY wavelength in `pool`.
    Tolerance membership, never a rounded join key (RYA-1033: 3-dp rounding splits a line
    that sits on a rounding boundary)."""
    w = np.asarray(waves, float)
    p = np.sort(np.asarray(list(pool), float))
    if p.size == 0:
        return np.zeros(w.shape, bool)
    i = np.clip(np.searchsorted(p, w), 1, p.size - 1) if p.size > 1 else np.zeros(w.shape, int)
    d = np.minimum(np.abs(w - p[i]), np.abs(w - p[np.maximum(i - 1, 0)]))
    return d <= tol


#: Asplund+2021 Sect. 2.1: one or two lines are priced from the fit, three or more from the
#: (weighted) standard error of the mean. Ryan 2026-11-19: "We do all uncertainty the Asplund way."
MAX_FIT_PRICED_FEATURES = 2


def fit_stat(feature_sigmas) -> float:
    """Statistical sigma of a 1-2 feature product from its fits: the sigma of the mean of the
    features (the median of two IS their mean). Refuses a pool Asplund prices by scatter."""
    sig = [float(x) for x in feature_sigmas]
    if not 1 <= len(sig) <= MAX_FIT_PRICED_FEATURES:
        raise ValueError(f"{len(sig)} features: Asplund prices 1-2 lines from the fit only")
    return math.sqrt(sum(x * x for x in sig)) / len(sig)


def _features(acc: pd.DataFrame) -> list:
    """Accepted lines grouped into resolved features: consecutive components closer than
    FEATURE_A A form one feature. Returns [[(wavelength, abundance), ...], ...]."""
    pts = sorted(zip(acc["wavelength_air_A"].astype(float), acc["abundance"].astype(float)))
    out = []
    for w, v in pts:
        if out and w - out[-1][-1][0] < FEATURE_A:
            out[-1].append((w, v))
        else:
            out.append([(w, v)])
    return out


def _synthesis_list_for(w: float, element: str | None = None) -> Path | None:
    """The line list the synthesis of a line at `w` reads: the element's gap band there
    (RYA-730), else the band's own list in config/synth_bands.yaml, else iSpec's GESv6 HFS/ISO
    list (VIS and red-optical)."""
    import yaml
    from config.constants import ISPEC_DIR
    from config.synth_bands import GAP_BANDS, ISPEC_GES_V6, gap_band_for
    if gap := gap_band_for(element, w, w):
        return ROOT / str(GAP_BANDS[gap].linelist)
    ges = ISPEC_DIR / "input/linelists/transitions/GESv6_atom_hfs_iso.420_920nm/atomic_lines.tsv"
    for b in yaml.safe_load((ROOT / "config/synth_bands.yaml").read_text())["bands"].values():
        if b.get("linelist") and float(b["lo_A"]) <= w <= float(b["hi_A"]):
            return ges if b["linelist"] == ISPEC_GES_V6 else ROOT / b["linelist"]
    return ges


def _hfs_modelled_evidence(rows: pd.DataFrame) -> dict | None:
    """RYA-1251: {wavelength: components in the synthesis list} when EVERY hyperfine-split pool
    line is synthesised component by component, else None. Then the splitting is modelled,
    not an error source (RYA-466 Cu/V, RYA-473 Mn, RYA-1217 Al; Asplund+2021 carries no HFS
    term), at any depth. A split line the synthesis sees as fewer components than
    canonical_gf records is NOT modelled, and the component holds."""
    out, lists = {}, {}
    for _, r in rows.iterrows():
        w = float(r.wavelength_air_A)
        path = _synthesis_list_for(w, r.species.split()[0])
        if path is None or not path.exists():
            return None
        if path not in lists:
            lists[path] = pd.read_csv(path, sep="\t", usecols=["element", "wave_A", "lower_state_eV",
                                                               "theoretical_depth"], low_memory=False)
        ll = lists[path]
        tag = f"{r.species.split()[0]} {('I', 'II', 'III', 'IV').index(r.species.split()[1]) + 1}"
        c = ll[(ll.element == tag) & ((ll.wave_A - w).abs() <= 0.1)
               & ((ll.lower_state_eV - float(r.excitation_potential_eV)).abs() <= 0.01)]
        # RYA-730: GES carries some lines unsplit; the element's cells synthesise the overlay's
        # components instead (pipeline.hfs_overlay), so those are what this counts.
        from pipeline import hfs_overlay
        n_over = (hfs_overlay.n_components(r.species, w, float(r.excitation_potential_eV))
                  if path == _synthesis_list_for(5000.0) else None)
        from pipeline import merged_lines
        n_merged = len(merged_lines.components(r.species, w, float(r.excitation_potential_eV)))
        if len(c) < 2 and not n_over and n_merged < 2:
            return None
        out[f"{w:.3f}"] = {"n_components_canonical": int(r.hfs_n_components),
                           "n_components_in_synthesis": int(n_over or max(len(c), n_merged)),
                           "max_component_depth": float(c.theoretical_depth.max()) if len(c) else None,
                           "synthesis_list": str(path.relative_to(ROOT)) if path.is_relative_to(ROOT)
                           else path.name}
    return {"lines": out} if out else None


HFS_COLLAPSE = ROOT / "data/results/rya1250/mg_hfs_collapse.csv"


def _hfs_collapse_bound(rows: pd.DataFrame) -> dict | None:
    """{sigma_dex, lines} when every split line has a measured collapse bound, else None."""
    if rows.empty or not HFS_COLLAPSE.exists():
        return None
    m = pd.read_csv(HFS_COLLAPSE).set_index("physical_id")["dA_collapse_dex"]
    out = {}
    for pid, w in zip(rows.physical_id, rows.wavelength_air_A):
        d = m.get(pid)
        if d is None or not np.isfinite(d):
            return None
        out[f"{float(w):.3f}"] = float(d)
    return {"sigma_dex": max(abs(v) for v in out.values()), "lines": out}


def _gf_covariance(sig, src, tags):
    """RYA-1233: the registry-driven gf covariance (pipeline.gf_error_model)."""
    from pipeline.gf_error_model import covariance
    cov, note, _unreviewed = covariance(sig, src, tags)
    return cov, note


#: RYA-731 -- the `marcs` leg already exists for a species Scott+2015 does not tabulate
#: (Ni II): the deck LTE comparands are the 1D-LTE route's SAME lines, fitter and window on
#: MARCS.GES with departures withheld (derive_band_products, RYA-1045), while the 1D-LTE
#: route and ENGINE-B run on ATLAS9.Castelli. Only the atmosphere grid differs, so the pair
#: IS `|paired median(A[MARCS.GES] - A[ATLAS9.Castelli])|`. A <3D> product has no 1D grid
#: to vary and is not paired here.
ATLAS9_TOKENS = ("1D-LTE", "ENGINE-B")
MARCS_LTE_TOKENS = ("synth-1D-LTE-gerber", "synth-1D-LTE-openmulti3d")


#: an NLTE product -> the LTE product of the same model it is a correction to
NLTE_LTE_PARTNER = {"ENGINE-A-3DNLTE": "1D-LTE", "ENGINE-A": "1D-LTE",
                    "ENGINE-B-NLTE": "synth-1D-LTE-gerber",
                    "synth-1D-NLTE-openmulti3d": "synth-1D-LTE-openmulti3d",
                    "synth-mean3D-NLTE-gerber-stagger": "synth-mean3D-LTE-gerber-stagger"}


def _stem_with(stem: str, token: str) -> str:
    return re.sub(r"_(1D-LTE|ENGINE-B|synth-1D-LTE-gerber|synth-1D-LTE-openmulti3d)_lines\.csv$",
                  f"_{token}_lines.csv", stem)


def _grid_pair_atmosphere(lines_stem, nominal_dir: Path, acc, n, aggregation, digest, comps, notes):
    """model_atmosphere from the unit's own ATLAS9 / MARCS.GES deck-LTE pair. The comparand
    may sit in a peer unit of the same stem (the 1D-LTE product is emitted by every deck's
    unit); it is used only if that unit's ATLAS9 pool is the same lines at the same values."""
    for nlte, lte in NLTE_LTE_PARTNER.items():
        # RYA-730: the atmosphere term is an LTE model comparison (Asplund+2021 Sect. 2.1), so an
        # NLTE product takes its own LTE partner's, on the lines the two share.
        if not lines_stem.endswith(f"_{nlte}_lines.csv"):
            continue
        partner = lines_stem.replace(f"_{nlte}_lines.csv", f"_{lte}_lines.csv")
        for d in [nominal_dir] + sorted(p for p in nominal_dir.parent.parent.glob(f"*/{nominal_dir.name}")
                                        if p != nominal_dir):
            if not (d / partner).exists():
                continue
            one = _acc(pd.read_csv(d / partner))
            one = one[_near(one["wavelength_air_A"], list(acc["wavelength_air_A"]))]
            if one.empty:
                continue
            got = []
            _grid_pair_atmosphere(partner, d, one, len(one), aggregation, digest, got, notes)
            if got:
                got[0]["source"] += f"; taken from this product's own LTE partner ({lte})"
                got[0]["evidence"]["pool_sha256"] = digest
                comps.append(got[0])
                return
        notes.append(f"model_atmosphere: no atmosphere comparison for the LTE partner {lte}")
        return
    m = re.search(r"_(1D-LTE|ENGINE-B|synth-1D-LTE-gerber|synth-1D-LTE-openmulti3d)_lines\.csv$", lines_stem)
    if m is None and lines_stem.endswith(f"_{MEAN3D_LTE_TOKEN}_lines.csv"):
        _mean3d_atmosphere(lines_stem, nominal_dir, acc, n, aggregation, digest, comps, notes)
        return
    if m is None:
        notes.append("model_atmosphere: marcs leg missing; no 1D atmosphere grid on this product")
        return
    own = m.group(1)
    mine = {round(float(w), 3): float(v) for w, v in zip(acc["wavelength_air_A"], acc["abundance"])}
    peers = [nominal_dir] + sorted(p for p in nominal_dir.parent.parent.glob(f"*/{nominal_dir.name}")
                                   if p != nominal_dir)
    for d in peers:
        for tok in (MARCS_LTE_TOKENS if own in ATLAS9_TOKENS else ATLAS9_TOKENS[:1]):
            other = d / _stem_with(lines_stem, tok)
            if not other.exists():
                continue
            if own in ATLAS9_TOKENS:
                a9 = d / _stem_with(lines_stem, "1D-LTE")
                if not a9.exists():
                    continue
                a9acc = _acc(pd.read_csv(a9))
                same = {round(float(w), 3): float(v) for w, v in zip(a9acc["wavelength_air_A"], a9acc["abundance"])}
                if any(same.get(w) != v for w, v in mine.items()):   # mine may be a subset
                    continue
                marcs_l, atlas_l = _acc(pd.read_csv(other)), acc
            else:
                marcs_l, atlas_l = acc, _acc(pd.read_csv(other))
            p = _paired(marcs_l, atlas_l, n, aggregation)
            # a model comparison, not a perturbation leg: read on the lines both models accept,
            # as `_mean3d_atmosphere` does; refused only when they share none (RYA-730)
            if p["n_paired"] < 1:
                notes.append(f"model_atmosphere: ATLAS9/MARCS.GES pool moved ({p['n_paired']} vs {n})")
                return
            comps.append(dict(
                name="model_atmosphere", sigma_dex=abs(p["effect"]), state="MEASURED",
                source=("|paired median(A[MARCS.GES] - A[ATLAS9.Castelli])| on this pool: the 1D-LTE "
                        "route against its deck LTE comparand (same lines, fitter and window, "
                        "departures withheld), only the atmosphere grid varied (RYA-731)"),
                evidence={"pool_sha256": digest, f"paired_{aggregation}_marcs_minus_atlas9_dex": p["effect"],
                          "n_paired": p["n_paired"], "varied": "atmosphere grid",
                          "comparand": f"{d.parent.name}/{other.name}"}))
            return
    notes.append("model_atmosphere: marcs leg missing and no ATLAS9/MARCS.GES pair for this pool")


MEAN3D_LTE_TOKEN = "synth-mean3D-LTE-gerber-stagger"


def _mean3d_atmosphere(lines_stem, nominal_dir: Path, acc, n, aggregation, digest, comps, notes):
    """model_atmosphere for a <3D> product with no Scott+2015 row (e.g. Ni II), the Asplund+2021
    Sect. 2.1 way: half the pool's own <3D> effect, |paired median(A[<3D> Stagger] - A[1D MARCS.GES])|
    / 2 from the same deck, lines, fitter and window, (+) the 1D grid term that pool's 1D-LTE
    comparand carries (MARCS.GES vs ATLAS9). Peer unit of the same stem allowed."""
    one_stem = lines_stem.replace(f"_{MEAN3D_LTE_TOKEN}_lines.csv", "_synth-1D-LTE-gerber_lines.csv")
    peers = [nominal_dir] + sorted(p for p in nominal_dir.parent.parent.glob(f"*/{nominal_dir.name}")
                                   if p != nominal_dir)
    for d in peers:
        f = d / one_stem
        if not f.exists():
            continue
        one = _acc(pd.read_csv(f))
        p = _paired(acc, one, n, aggregation)
        # a model comparison, not a perturbation leg: the effect is read on the lines both
        # models accept (Asplund+2021 per-line 3D effect); refused only with no shared line
        if p["n_paired"] < 1:
            notes.append(f"model_atmosphere: <3D>/1D share {p['n_paired']} line(s) of {n}")
            return
        grid = []
        _grid_pair_atmosphere(one_stem, d, one, len(one), aggregation, digest, grid, [])
        g = float(grid[0]["sigma_dex"]) if grid else 0.0
        half = abs(p["effect"]) / 2.0
        comps.append(dict(
            name="model_atmosphere", sigma_dex=float(np.hypot(g, half)), state="MEASURED",
            source=("Asplund+2021 Sect. 2.1 without a Scott+2015 row: half the pool's own <3D> effect, "
                    "|paired median(A[<3D> Stagger] - A[1D MARCS.GES])| / 2 (same deck, lines, fitter "
                    "and window), (+) the 1D grid term |MARCS.GES - ATLAS9| of the 1D comparand (RYA-731)"),
            evidence={"pool_sha256": digest, f"paired_{aggregation}_mean3d_minus_1d_dex": p["effect"],
                      "half_mean3d_effect_dex": half, "one_d_grid_dex": g if grid else None,
                      "n_paired": p["n_paired"], "n_pool": n, "comparand": f"{d.parent.name}/{f.name}"}))
        return
    notes.append("model_atmosphere: no Scott row and no 1D MARCS.GES comparand for this <3D> pool")


def build(unit_args, stem, nominal_dir: Path, unit_dir: Path, gf: pd.DataFrame):
    from config.synth_bands import GAP_BANDS, SYNTH_BANDS
    bands = {**SYNTH_BANDS, **GAP_BANDS}                     # RYA-730: gap bands too
    from pipeline.band_policy import resolve as band_of
    from publish_product import normalise

    from pipeline.line_sets import aggregation_for
    aggregation = aggregation_for(_arg(unit_args, "--lines-from-set"))
    statistic = getattr(np, aggregation)
    lines_stem = stem
    prod_stem = stem.replace("_1D-LTE_lines.csv", "_products.csv").replace(
        "_lines.csv", "_products.csv")
    nom = pd.read_csv(nominal_dir / lines_stem)
    prod = pd.read_csv(nominal_dir / prod_stem)
    acc = _acc(nom)
    n = len(acc)
    # 🔴 RYA-1232 -- LEG-UNSTABLE LINES. A line the nominal fit accepts but a budget leg's
    # fit REJECTS (NON-MINIMUM at frac_rise ~1e-5, edge_pinned, FIT-NOT-PHYSICAL) is not
    # robustly measured in the nominal either: its acceptance hinges on a trivial
    # perturbation. One such line out of 176 held 16 Fe products ("pool moved"). It is
    # excluded from the pool as LEG-UNSTABLE -- recorded with the leg and the reason -- and
    # the product re-aggregated the way the product is formed (median of the accepted
    # lines' `abundance`, stat = std/sqrt(n)). Bounded: at most 5% of the pool and >= 2
    # lines left, otherwise the moved pool still HOLDS (it is then not a marginal line).
    unstable = {}
    for _lg in ("xi_minus", "xi_plus", "core", "q80", "q97", "contref", "marcs", "cscale",
                "c_minus", "c_plus"):
        _L = _leg_lines(unit_dir / _lg, lines_stem)
        if _L is None:
            continue
        _ok = set(_acc(_L)["wavelength_air_A"].round(3))
        _all = {round(float(w), 3): r for w, r in zip(_L["wavelength_air_A"],
                                                      _L.get("excluded_reason", pd.Series([""] * len(_L))))}
        for _w in set(acc["wavelength_air_A"].round(3)) - _ok:
            unstable.setdefault(float(_w), []).append(f"{_lg}: {str(_all.get(_w, ''))[:90]}")
    #: 🔴 RYA-1232 -- TELLURIC-CONTAMINATED Fe LINES ARE NOT USED (Asplund+2021 practice:
    #: a line is excluded "due to telluric contamination"). A line whose fit JUMPS under the
    #: +0.1% continuum leg (|dA| > LEG_FLIP_DEX, where a stable line moves 0.005-0.02) AND sits
    #: on a nonzero telluric residual cannot be priced: its dA/df is a jump, not a derivative,
    #: and multiplied by the residual it gave Fe I 7664.16 (O2 A band) a 21 dex per-line sigma
    #: and 0.61 dex products. Fe only -- Fe has hundreds of lines; scarce-line elements (C/N/O,
    #: Al) are judged line by line on their goodness of fit instead (Elgueta+2026). Recorded,
    #: and outside the 5% leg-rejection cap below: this is line selection, not a moving pool.
    tell_excluded = {}
    _cs = _leg_lines(unit_dir / "cscale", lines_stem)
    if _cs is not None and str(prod["element"].iloc[0]) == "Fe":
        _csv = {round(float(w), 3): float(v) for w, v in zip(_cs["wavelength_air_A"], _cs["abundance"])
                if pd.notna(v)}
        _band = str(prod["band"].iloc[0])
        _hw = float(_arg(unit_args, "--half-width-A", bands[_band].half_width_A))
        for w, v in zip(acc["wavelength_air_A"], acc["abundance"].astype(float)):
            dv = _csv.get(round(float(w), 3))
            if dv is None or abs(dv - v) <= LEG_FLIP_DEX:
                continue
            try:
                ev = telluric_line(_arg(unit_args, "--instrument"), _arg(unit_args, "--holding"), float(w),
                                   _hw, float(_arg(unit_args, "--lo")), float(_arg(unit_args, "--hi")))
            except Exception:                                            # noqa: BLE001
                continue
            if (ev.get("residual_flux") or 0) > 0:
                tell_excluded[float(round(float(w), 3))] = (
                    f"telluric-contaminated: residual {ev['residual_flux']:.4f} under the line and "
                    f"the fit jumps {dv - v:+.3f} dex under a +0.1% continuum change")
    if tell_excluded and n - len(tell_excluded) >= 2:
        acc = acc[~_near(acc["wavelength_air_A"], list(tell_excluded))]
        n = len(acc)
        for _w in list(unstable):
            if _w in tell_excluded:
                unstable.pop(_w)
    else:
        tell_excluded = {}
    #: RYA-1232 (Ryan): Fe has hundreds of lines -- a leg-unstable Fe line is simply dropped,
    #: whatever the count. RYA-1315 (Ryan, 11-02): the same for every element -- a line the
    #: engine cannot resolve under a perturbation is dropped, not a reason to hold a product
    #: with good values (Na HARPS Graded held on 2 of 16). Still held: more than half the pool
    #: unstable (a broken leg, not marginal lines), or fewer than 2 lines left.
    if unstable and 2 * len(unstable) <= n and n - len(unstable) >= 2:
        acc = acc[~_near(acc["wavelength_air_A"], list(unstable))]
        n = len(acc)
        _ab = acc["abundance"].astype(float)
        restat = {"A": round(float(statistic(_ab)), 3),
                  "stat_dex": round(float(_ab.std(ddof=1) / math.sqrt(n)), 4),
                  "n_lines": n, "leg_unstable": {f"{k:.3f}": v for k, v in unstable.items()}}
    elif tell_excluded:
        _ab = acc["abundance"].astype(float)
        restat = {"A": round(float(_ab.median()), 3),
                  "stat_dex": round(float(_ab.std(ddof=1) / math.sqrt(n)), 4), "n_lines": n,
                  "leg_unstable": {}}
    else:
        restat = None
    if restat is not None and tell_excluded:
        restat["leg_unstable"] = {**restat.get("leg_unstable", {}),
                                  **{f"{k:.3f}": [v] for k, v in tell_excluded.items()}}
    # 🔴 RYA-1232 -- RESOLVED FEATURES. Fine-structure components closer than FEATURE_A are
    # fitted in overlapping windows that all see the same blend, so they are ONE measurement
    # (O I 844.6: 8.544/8.544/8.545 entered as three lines, faked n=6 and set the median
    # halfway between 777 and 844.6). Each feature = mean of its components; the product is
    # the median over features, stat = std/sqrt(n_features) -- lines counted as AGSS21 prints them.
    feats = _features(acc)
    if any(len(f) > 1 for f in feats):
        _fv = pd.Series([float(np.mean([v for _, v in f])) for f in feats])
        nf = len(_fv)
        restat = dict(restat or {"leg_unstable": {}})
        restat.update({"A": round(float(statistic(_fv)), 3),
                       "stat_dex": (round(float(_fv.std(ddof=1) / math.sqrt(nf)), 4) if nf > 1 else None),
                       "n_lines": nf, "n_components": len(acc),
                       "features": [[round(w, 3) for w, _ in f] for f in feats if len(f) > 1]})
    _pool_w = set(acc["wavelength_air_A"].round(3))

    def _accp(df):
        a_ = _acc(df)
        return a_[_near(a_["wavelength_air_A"], _pool_w)]
    element = str(prod["element"].iloc[0])
    holding = _arg(unit_args, "--holding")
    instrument = _arg(unit_args, "--instrument")
    selector = _selector(unit_args)
    _rows = normalise(prod, holding=holding, tier=_tier(unit_args), route="SYNTH", selector=selector)
    from pipeline.line_sets import reference_lineset_for_selector
    _ls = reference_lineset_for_selector(selector)
    if _ls:
        for _r in _rows:
            _r["line_set"] = _ls     # RYA-1232: a replication of a published analysis
    if not _rows:
        # RYA-1233: a cell can be BUILT with an empty product (no line survived into the
        # aggregate: A = NaN, n = 0 -- Si II on CRIRES+ H). There is nothing to budget; it is
        # recorded as skipped, never allowed to take the whole assembly down.
        return {"row": {"A": None, "treatment": str(prod.get("treatment", pd.Series([""])).iloc[0]),
                        "holding": holding, "selector": selector,
                        "element": str(prod["element"].iloc[0]), "band": str(prod["band"].iloc[0])},
                "skip": "product has no value (no line in the aggregate)"}
    row = _rows[0]
    row["star"] = "solar"
    if restat:
        row["A"], row["n_lines"] = restat["A"], restat["n_lines"]
        if "sigma_stat" in row and restat.get("stat_dex") is not None:
            row["sigma_stat"] = restat["stat_dex"]
    band = row["band"]
    hw = float(_arg(unit_args, "--half-width-A", bands[band].half_width_A))
    lo, hi = float(_arg(unit_args, "--lo")), float(_arg(unit_args, "--hi"))
    notes, comps = [], []
    # RYA-1232 (Ryan: "we do what other scientists do") -- a SINGLE-line pool is priced the
    # way Asplund+2021 Sect. 2.1 prices one or two lines: from the goodness of the profile
    # fit. That is the line's own chi2-curvature sigma (fit_constraint.curvature_sigma,
    # rescaled to red_chi2 = 1, worse side), recorded on the 1D-LTE fit; a departure leg
    # adds a per-line delta to that SAME fit, so it carries the same sigma.
    # Ryan 2026-11-19 (RYA-470): "We do all uncertainty the Asplund way." Asplund+2021 Sect.
    # 2.1: "In cases when only one or two lines can be used, we estimated the statistical
    # error from the goodness of the profile fitting". So ONE OR TWO resolved features are
    # priced from their fits, never from the scatter of two numbers. Two features: the
    # product is their median = mean, so sigma = sqrt(s1^2 + s2^2) / 2.
    if n < 1:
        return {"row": row, "skip": "no accepted line"}
    single_sigma = None
    _feats = _features(acc)
    if len(_feats) <= MAX_FIT_PRICED_FEATURES:
        _lte_l1 = None

        def _line_sigma(w0, sa):
            nonlocal _lte_l1
            if np.isfinite(sa):
                return float(sa)
            if _lte_l1 is None:
                lte = nominal_dir / re.sub(r"_(ENGINE-A-3DNLTE|ENGINE-A|ENGINE-B[^_]*)_lines\.csv$",
                                           "_1D-LTE_lines.csv", lines_stem)
                _lte_l1 = pd.read_csv(lte) if lte.exists() else pd.DataFrame()
            if len(_lte_l1):
                m = _lte_l1[(_lte_l1.wavelength_air_A - w0).abs() < 1e-3]
                if len(m):
                    return float(pd.to_numeric(m["sigma_A"], errors="coerce").iloc[0])
            return float("nan")
        _sa = (pd.to_numeric(acc["sigma_A"], errors="coerce") if "sigma_A" in acc
               else pd.Series(np.nan, index=acc.index))
        _by_w = {round(float(w), 3): _line_sigma(float(w), float(v))
                 for w, v in zip(acc["wavelength_air_A"], _sa)}
        # A feature's components are one measurement of one blend: its sigma is theirs.
        _fsig = [float(np.mean([_by_w[round(w, 3)] for w, _ in f])) for f in _feats]
        if not all(np.isfinite(_fsig)):
            return {"row": row, "skip": (f"{len(_feats)} resolved feature(s) and a fit records "
                                         "no curvature sigma -- Asplund prices 1-2 lines from "
                                         "the fit, so there is nothing to price it from; HOLD")}
        single_sigma = fit_stat(_fsig)
        if len(_feats) == 2:
            if "sigma_stat" in row:
                row["sigma_stat"] = round(single_sigma, 4)
            if restat is not None:
                restat["stat_dex"] = round(single_sigma, 4)

    # transition data: lambda AND EP join
    # RYA-1233: the species is the PRODUCT's own (element + ion), not a C/N/O-only map --
    # Si I and Si II run through this same assembler.
    _ion = str(prod["ion"].iloc[0]).strip() if "ion" in prod.columns else ""
    species = SPECIES.get(element) if not _ion else f"{element} {_ion}"
    g = gf[gf["species"] == species]
    # RYA-730: a row recorded as a duplicate of another carries no sigma of its own; the line's
    # record is the row it duplicates (Mn I 12976.000 -> the lab row at 12975.91).
    g = g[~g.adjudication_status.astype(str).str.startswith("duplicate_of_")]
    ids, sig, src, tags = [], [], [], []
    from pipeline.gf_resolver import EPTOL, WTOL
    for _, l in acc.iterrows():
        # RYA-1250: the row the SYNTHESIS used -- gf_resolver.resolve's own window and
        # nearest-wavelength pick. A tighter join (0.01 A / 0.005 eV) refused 4 Mg lines whose
        # row sits 0.012-0.018 A from the list position, though the synthesis priced them.
        m = g[((g.wavelength_air_A - l.wavelength_air_A).abs() <= WTOL)
              & ((g.excitation_potential_eV - l.ep_eV).abs() <= EPTOL)]
        if m.empty:
            # RYA-470: a hyperfine line is reported at the list row the fit keyed on (V I
            # 5737.031, the first of 4 GES components) while canonical stores the physical
            # line at its gf-weighted centroid (5737.062), which is what the synthesis
            # priced (gf_resolver.apply_to_synth_array). Join it the way the synthesis
            # clustered it: same lower level (EP_CLUSTER_TOL), within HFS_GAP, onto a
            # canonical row that IS a multi-component line -- and only when exactly one
            # such row qualifies.
            from pipeline.gf_resolver import EP_CLUSTER_TOL, HFS_GAP
            h = g[((g.wavelength_air_A - l.wavelength_air_A).abs() <= HFS_GAP)
                  & ((g.excitation_potential_eV - l.ep_eV).abs() <= EP_CLUSTER_TOL)
                  & (pd.to_numeric(g.hfs_n_components, errors="coerce") > 1)]
            if len(h) == 1:
                m = h
        if m.empty:
            # RYA-730: the line's own merged centroid, from the list it was synthesised with. It
            # can lie further off than HFS_GAP (Mn I 4018.129 from its strongest component).
            from pipeline.merged_lines import centroid_of
            c0 = centroid_of(species, float(l.wavelength_air_A), float(l.ep_eV))
            if c0 is not None:
                m = g[((g.wavelength_air_A - c0).abs() <= WTOL)
                      & ((g.excitation_potential_eV - l.ep_eV).abs() <= EPTOL)]
        if m.empty:
            return {"row": row, "skip": f"{l.wavelength_air_A}: 0 canonical_gf rows "
                                        f"on lambda+EP -- refusing a lambda-only join (RYA-1037)"}
        m = m.loc[(m.wavelength_air_A - l.wavelength_air_A).abs().idxmin()]
        ids.append(str(m.physical_id))
        s = float(m.gf_sigma_dex)
        ref = str(m.gf_source_doi if pd.notna(m.gf_source_doi) and str(m.gf_source_doi).strip()
                  else m.loggf_reference)
        if math.isnan(s):
            #: No stored sigma: the row's NIST accuracy class through the SSOT bridge
            #: (gf_grades.nist_sigma_dex). Where `nist_grade` and `gf_tier` name DIFFERENT
            #: classes (C I 5380.325: B vs NIST-C+), charge the WORSE one and say so.
            from pipeline.gf_grades import nist_sigma_dex
            classes = {str(m.nist_grade).strip()} | (
                {str(m.gf_tier).replace("NIST-", "").strip()}
                if str(m.gf_tier).startswith("NIST-") else set())
            classes = {c for c in classes if not math.isnan(nist_sigma_dex(c))}
            if classes:
                worst = max(classes, key=nist_sigma_dex)
                s = nist_sigma_dex(worst)
                ref = (f"{ref}; sigma from NIST class {worst} via gf_grades.nist_sigma_dex"
                       + (f" (row names classes {sorted(classes)}; the worse is charged)"
                          if len(classes) > 1 else ""))
        sig.append(s)
        src.append(ref)
        # The gf source's registry key (gf_error_model.source_key): lab tag, else NIST_ASD for a
        # NIST-graded row, so the correlation is classified rather than UNREVIEWED.
        from pipeline.gf_error_model import source_key
        tags.append(source_key(str(m.lab_source_tag) if pd.notna(m.lab_source_tag) else "",
                               str(m.loggf_reference),
                               str(m.nist_grade) if pd.notna(m.nist_grade) else ""))
    #: RYA-1315 (Ryan, 11-03): Asplund+2021 Sect. 2.1 does not include atomic data in the
    #: abundance uncertainty, so a line with no published gf sigma no longer holds the product;
    #: transition_data is then recorded N/A (asplund_budget), naming the unpriced lines.
    unpriced = [x for x, s_ in zip(ids, sig) if math.isnan(s_)]
    digest = pool_digest(ids)
    if single_sigma is not None:
        sys.path.insert(0, str(ROOT / "scripts"))
        from measure_band_ew import load_window_ex
        npx = sum(int(np.isfinite(np.asarray(load_window_ex(
            instrument, float(f[0][0]), hw, holding=holding).flux)).sum()) for f in _feats)
        from pipeline.uncertainty_contract import fit_measurement
        comps.append(fit_measurement(
            single_sigma,
            source=("Asplund+2021 Sect. 2.1: one or two lines -> statistical error from the "
                    "goodness of the profile fit; each line's chi2-curvature sigma, rescaled to "
                    "red_chi2 = 1" + ("" if len(_feats) == 1 else
                                      "; two lines -> sqrt(s1^2 + s2^2) / 2, the sigma of "
                                      "their mean (= the median the product reports)")),
            likelihood="synthesis chi2 over the fit window, curvature at the best abundance",
            correlation_treatment=("red_chi2 rescaling absorbs pixel correlation and model "
                                   "inadequacy; the worse-constrained side is taken"),
            n_pixels=npx))
    else:
        _fv = [float(np.mean([v for _, v in f])) for f in _features(acc)]
        nf = len(_fv)
        if nf > MAX_FIT_PRICED_FEATURES:
            raw = float(np.std(_fv, ddof=1))
            comps.append(dict(name="measurement", sigma_dex=raw / math.sqrt(nf), state="MEASURED",
                              source=("per-feature scatter of the accepted pool (components within "
                                      f"{FEATURE_A} A merged, RYA-1232)"),
                              evidence={"method": "line_scatter", "independent": True, "n_lines": nf,
                                        "n_components": n, "raw_sigma": raw, "pool_sha256": digest}))
        else:
            notes.append("measurement: the pool is ONE resolved feature; single-line pricing owed")
    w = [1.0 / n] * n
    if unpriced:
        comps.append(dict(name="transition_data", sigma_dex=None, state="N/A",
                          source=("not in the Asplund+2021 Sect. 2.1 budget (atomic data not "
                                  "included); a pool line carries no published gf sigma"),
                          evidence={"asplund_budget": True, "indicator_ids": ids,
                                    "line_sources": src, "unpriced_ids": unpriced,
                                    "pool_sha256": digest}))
    else:
        cov, cov_note = _gf_covariance(sig, src, tags)
        comps.append(transition_data(ids, sig, w, covariance=cov, sources=src,
                                     covariance_source=cov_note))
    for name, why in (("stellar.logg", "solar log g is pinned; delta_logg is definitionally zero (RYA-1089)"),
                      ("stellar.metallicity", "solar [Fe/H] is pinned; delta_feh is definitionally zero (RYA-1089)")):
        comps.append(dict(name=name, sigma_dex=0.0, state="DEFINED", source=why,
                          evidence={"delta": 0.0, "parameter_exists": True}))
    comps.append(dict(name="stellar.teff", sigma_dex=0.0, state="DEFINED",
                      source=("sourced DEFINED zero (RYA-1226 convention): the solar Teff "
                              "allowance is 1 K"),
                      evidence={"parameter_exists": True, "delta_K": 1.0,
                                "owed_measurement": "a Teff perturbation on this pool"}))

    # xi
    from rya1120_xi_campaign import dA_dxi
    lo_d, hi_d = unit_dir / "xi_minus", unit_dir / "xi_plus"
    L, Hh = _leg_lines(lo_d, lines_stem), _leg_lines(hi_d, lines_stem)

    def _restrict(df):
        #: the xi legs are paired leg-vs-leg, so they must see the SAME stable pool as
        #: every other term (a leg-unstable line both xi legs accept still moved it)
        if df is None:
            return None
        df = df.copy()
        df.loc[~_near(df["wavelength_air_A"], _pool_w), "in_aggregate"] = False
        return df
    L, Hh = _restrict(L), _restrict(Hh)
    if L is not None and Hh is not None:
        d = dA_dxi(Hh, L, step_kms=XI_STEP, minus_dir=lo_d, plus_dir=hi_d, xi_nominal=1.0)
        pl = paired_differential(Hh, L, aggregator=aggregation)
        if int(pl.n_paired) == n:
            slope = float(getattr(pl, aggregation)) / float(d["span_kms"])
            signed = slope * DELTA_XI
            comps.append(dict(name="stellar.xi", sigma_dex=abs(signed), state="MEASURED",
                              source=("per-line paired differential at xi 0.90/1.10 on this "
                                      "product's OWN pool, stamped legs (RYA-1178 A)"),
                              evidence={"pool_sha256": digest,
                                        "parameter_source": "RYA-1089 sourced solar delta_xi = 0.2912 km/s",
                                        "response_assessment": (
                                            f"central paired {aggregation} over {pl.n_paired} lines; "
                                            f"difference of aggregates {pl.difference_of_aggregates / d['span_kms']:.4f}/km/s"),
                                        "signed_response_dex": signed, "delta_plus_dex": signed,
                                        "delta_minus_dex": -signed, "delta_parameter": DELTA_XI,
                                        "dA_dxi": slope, "parameter_exists": True}))
        else:
            notes.append(f"xi pool moved: {pl.n_paired} paired vs n={n}")

    def lever(name, legname, source, extra=None):
        leg = _leg_lines(unit_dir / legname, lines_stem)
        if leg is None:
            notes.append(f"{name}: leg {legname} missing")
            return
        p = _paired(_accp(leg), acc, n, aggregation)
        if p["moved"]:
            notes.append(f"{name}: pool moved ({p['n_paired']} vs {n})")
            return
        comps.append(dict(name=name, sigma_dex=abs(p["effect"]), state="MEASURED",
                          source=source, evidence={"pool_sha256": digest,
                                                   f"paired_{aggregation}_dex": p["effect"],
                                                   "n_paired": p["n_paired"], **(extra or {})}))

    # continuum: central difference of the envelope estimator, p99 vs p90 around the
    # nominal p95 -- bins and window unchanged, so the envelope stays constrained
    lo_l, hi_l = _leg_lines(unit_dir / "q80", lines_stem), _leg_lines(unit_dir / "q97", lines_stem)
    if lo_l is None or hi_l is None:
        notes.append("continuum: q80/q97 legs missing")
    else:
        pc = _paired(_accp(hi_l), _accp(lo_l), n, aggregation)
        if pc["moved"]:
            notes.append(f"continuum: pool moved ({pc['n_paired']} vs {n})")
        else:
            # RYA-1232: + the REFERENCE spread (IAG atlas vs synthesis), in quadrature --
            # Amarsi+2021's two-atlas spread. Outside 5001-11086 A the leg equals nominal.
            ref_l = _leg_lines(unit_dir / "contref", lines_stem)
            pr = _paired(_accp(ref_l), acc, n, aggregation) if ref_l is not None else None
            if ref_l is None:
                notes.append("continuum: contref leg missing")
            elif pr["moved"]:
                notes.append(f"continuum: contref pool moved ({pr['n_paired']} vs {n})")
            else:
                comps.append(dict(
                    name="continuum", sigma_dex=float(np.hypot(pc["effect"] / 2.0, pr["effect"])),
                    state="MEASURED",
                    source=("standing continuum rule (synthesis reference, 3-MAD clipped): "
                            "placement = q97 vs q80 central half-difference, REFERENCE = "
                            "IAG-atlas leg minus nominal, in quadrature, paired on this pool"),
                    evidence={"pool_sha256": digest, f"paired_{aggregation}_q97_minus_q80": pc["effect"],
                              f"paired_{aggregation}_iag_minus_synthesis": pr["effect"],
                              "n_paired": pc["n_paired"]}))
    lever("profile_ew", "core", "fit window +/-0.25 A core vs the band's fixed window, paired on this pool",
          {"varied": "fit half-width", "nominal_A": hw, "alternate_A": 0.25})
    #: RYA-1315 (Ryan, 11-03): Asplund+2021's atmosphere terms, from Scott+2015's per-line
    #: 3D / <3D> / HM74 abundances -- not a MARCS-vs-ATLAS9 leg. A species Scott does not
    #: tabulate (C/N/O) keeps its own route below.
    scott = scott_atmosphere(element, _ion, _pool_w) if _ion else None
    if scott is not None:
        comps.append(dict(
            name="model_atmosphere",
            sigma_dex=float(np.hypot(scott["temperature_structure_dex"], scott["inhomogeneity_dex"])),
            state="MEASURED",
            source=("Asplund+2021 Sect. 2.1: half the mean (<3D> - Holweger & Mueller 1974) (+) half "
                    "the mean (3D - <3D>), per-line LTE abundances of Scott+2015 I/II "
                    f"({scott['basis']}, n={scott['n_scott_lines']})"),
            evidence={"pool_sha256": digest, **scott}))
    elif (unit_dir / "marcs").is_dir():
        lever("model_atmosphere", "marcs", "MARCS.GES vs ATLAS9.Castelli, one axis varied, paired on this pool",
              {"varied": "atmosphere grid"})
    else:
        _grid_pair_atmosphere(lines_stem, nominal_dir, acc, n, aggregation, digest, comps, notes)

    # telluric: per line, through the line's own dA/df
    cs = _leg_lines(unit_dir / "cscale", lines_stem)
    if band == "near-UV":
        #: RYA-1232: as RYA-1226's accepted near-UV budgets -- no molecular telluric band is
        #: registered below 3780 A, so there is nothing to price (and the KP near-UV
        #: continuum S/N, 75, is below the observability floor the per-line test needs)
        comps.append(dict(name="telluric", sigma_dex=None, state="N/A",
                          source="3000-3780 A contains no registered telluric band (pipeline.telluric_policy)",
                          evidence={"band": band}))
    elif cs is None:
        notes.append("telluric: cscale leg missing")
    else:
        m = acc.merge(cs[["wavelength_air_A", "abundance"]], on="wavelength_air_A",
                      suffixes=("", "_cs"))
        if len(m) != n or m["abundance_cs"].isna().any():
            notes.append("telluric: cscale pool moved")
        else:
            per, tot, evs = [], 0.0, []
            for _, l in m.iterrows():
                dadf = (float(l.abundance_cs) - float(l.abundance)) / (-CSCALE)
                try:
                    ev = telluric_line(instrument, holding, float(l.wavelength_air_A), hw, lo, hi)
                    if ev.get("residual_flux") is None and ev.get("sky_absorption") is None:
                        raise RuntimeError(ev["residual_basis"])
                except Exception as exc:                                  # noqa: BLE001
                    notes.append(f"telluric {l.wavelength_air_A}: {type(exc).__name__}: {str(exc)[:160]}")
                    per = None
                    break
                evs.append((l, dadf, ev))
            if per is not None:
                #: 🔴 RYA-1232 -- a line no independent correction covers (Fe I 10863.518 sits
                #: between CRIRES+ Y and J, past the IAG cap) is BOUNDED, as the CN route does:
                #: its own measured sky absorption x the WORST residual/absorption ratio measured
                #: on this product's covered lines. No covered ratio -> still unresolved.
                ratios = [e["residual_flux"] / e["sky_absorption"] for _, _, e in evs
                          if e.get("residual_flux") is not None and (e.get("sky_absorption") or 0) > 0]
                transferred = None
                if not ratios and holding in _RATIO_FROM:
                    transferred, r_ = _RATIO_FROM[holding]
                    ratios = [r_]
                for l, dadf, ev in evs:
                    if ev.get("residual_flux") is None:
                        if not ratios:
                            notes.append(f"telluric {l.wavelength_air_A}: {ev['residual_basis']} "
                                         "and no covered line in this product to bound it from")
                            per = None
                            break
                        ev = dict(ev, residual_flux=ev["sky_absorption"] * max(ratios),
                                  residual_basis=(ev["residual_basis"] + "; BOUNDED: own sky "
                                                  + (f"absorption x {transferred} {max(ratios):.4f}"
                                                     if transferred else
                                                     f"absorption x worst covered ratio {max(ratios):.3f} "
                                                     f"(n={len(ratios)} covered lines)")))
                    s = abs(dadf) * ev["residual_flux"]
                    per.append({"wavelength_air_A": float(l.wavelength_air_A), "dA_df": dadf,
                                "sigma_line_dex": s, **ev})
                    tot += (s / n) ** 2
            if per is not None:
              #: a BOUNDED line (no independent correction) makes the term DEFINED, as the CN
              #: route labels it (RYA-1232) -- the sigma is a bound, not a measurement
              bounded = any("BOUNDED" in (e.get("residual_basis") or "") for e in per)
              comps.append(dict(name="telluric", sigma_dex=math.sqrt(tot),
                              state="DEFINED" if bounded else "MEASURED",
                              source=("per-line measured sky depth -> measured residual of this "
                                      "holding vs an independent correction on the telluric "
                                      "pixels -> dex via the line's own dA/df (+0.1% leg); "
                                      "lines independent, weight 1/n"),
                              evidence={"pool_sha256": digest, "per_line": per}))

    # blends (N I: CN follows A(C))
    if element == "N":
        cm, cp = _leg_lines(unit_dir / "c_minus", lines_stem), _leg_lines(unit_dir / "c_plus", lines_stem)
        if cm is None or cp is None:
            notes.append("blends: A(C) legs missing")
        else:
            pp = _paired(_accp(cp), _accp(cm), n, aggregation)
            if pp["moved"]:
                notes.append(f"blends: pool moved ({pp['n_paired']} vs {n})")
            else:
                resp = pp["effect"] / (2 * C_STEP)          # dA(N)/dA(C)
                comps.append(dict(name="blends", sigma_dex=abs(resp) * SIGMA_C, state="MEASURED",
                                  source=("CN blended into the N I profiles, full molecular synthesis: "
                                          "paired response to A(C) +/- 0.10 on this pool x sigma(C)"),
                                  evidence={"pool_sha256": digest, "dAN_dAC": resp,
                                            "sigma_C": SIGMA_C, "sigma_C_source": SIGMA_C_SOURCE}))
    elif element == "O" and _leg_lines(unit_dir / "blendgf", lines_stem) is not None:
        #: RYA-1232: O I 844.6's blending Fe I 8446.575 -- adopted VALD3 -1.871 vs Ruffoni+2014
        #: lab -1.44; the product moved by that alternative, paired on this pool
        _bl = _leg_lines(unit_dir / "blendgf", lines_stem)
        _fb = [float(np.mean([v for _, v in f])) for f in _features(_accp(_bl))]
        _fn = [float(np.mean([v for _, v in f])) for f in _features(acc)]
        if len(_fb) != len(_fn):
            notes.append(f"blends: blendgf leg pool moved ({len(_fb)} vs {len(_fn)} features)")
        else:
            d = float(np.median(_fb) - np.median(_fn))
            comps.append(dict(name="blends", sigma_dex=abs(d), state="MEASURED",
                              source=("Fe I 8446.575 blending O I 844.6: adopted VALD3 -1.871 (solar-profile "
                                      "test) vs Ruffoni+2014 lab -1.44; product shift with the lab value"),
                              evidence={"pool_sha256": digest, "shift_dex": d,
                                        "per_feature_shift": [round(b - a, 4) for a, b in zip(_fn, _fb)]}))
    else:
        #: RYA-734 (Ryan 12-28: "extend the blends leg ORCH-wide"): the synthesis models the
        #: blends, but only as well as the blending elements' abundances are known. Each pool
        #: line's response to every blender's Asplund+2021 sigma (pipeline/blend_leg.py) ->
        #: the paired product shift per blender, in quadrature. Lines not yet in the table are
        #: measured here (first order, ~10 s a line) and appended.
        from pipeline import blend_leg as _bl
        _bc, _miss = _bl.product_component(element, band, holding, feats, statistic, digest)
        if _miss:
            _lte = nom.set_index(nom["wavelength_air_A"].round(3))["abundance"]
            try:
                _bl.measure_lines(element, band, instrument, holding,
                                  [(w, float(_lte.get(round(w, 3), np.nan))) for w in _miss])
                _bc, _miss = _bl.product_component(element, band, holding, feats, statistic, digest)
            except Exception as exc:                                    # noqa: BLE001
                notes.append(f"blends: leg not measured ({str(exc)[:120]})")
        if _bc is not None:
            comps.append(_bc)
        else:
            comps.append(dict(name="blends", sigma_dex=None, state="N/A",
                              source=("full atomic + molecular synthesis in-window (RYA-1230 turned "
                                      "molecular opacity on in every band); blends leg not measured"),
                              evidence={"use_molecules": True, "owed_measurement":
                                        f"blend_leg responses for {sorted(_miss)}"}))

    # RYA-1232 -- NLTE and 3D sized by ASPLUND+2021's rules (Sect. 2.1 "Uncertainties"),
    # measured on THIS pool instead of RYA-1032's cross-element 0.043:
    #   nlte = 1/2 x the pool's own non-LTE correction, floor 0.03 dex;
    #   3D   = 1/2 x the pool's own 3D effect (3D-NLTE minus 1D-NLTE), added to
    #          `model_atmosphere` in quadrature (their "atmospheric inhomogeneities").
    nd = set(nom.loc[nom.in_aggregate == True, "nlte_delta_dex"].dropna().round(6))  # noqa: E712
    three_d = None
    if nd <= {0.0}:
        comps.append(dict(name="nlte", sigma_dex=None, state="N/A",
                          source="this leg applies no departures (nlte_delta_dex = 0 on every line)",
                          evidence={"nlte_delta_dex": 0.0}))
    else:
        def _deltas(df):
            a = df[df.in_aggregate == True]                                # noqa: E712
            return dict(zip(a.wavelength_air_A.round(3), a.nlte_delta_dex.astype(float)))
        d_here = _deltas(nom)
        d_1d = d_here
        if "ENGINE-A-3DNLTE" in lines_stem:
            sib = nominal_dir / lines_stem.replace("ENGINE-A-3DNLTE", "ENGINE-A")
            d_1d = _deltas(pd.read_csv(sib)) if sib.exists() else None
        _cited_only = False
        if d_1d is None and "ENGINE-A-3DNLTE" in lines_stem and _ion:
            from pipeline import solar_nlte_tables as _snt
            _cited_only = bool(_snt.deltas(element, _ion, sorted(d_here), "3D", star="solar")) and \
                not _snt.deltas(element, _ion, sorted(d_here), "1D", star="solar")
        if d_1d is None and _cited_only:
            #: RYA-740 -- no 1D-NLTE sibling exists (no ENGINE-A table for the species) and the
            #: departure is a CITED 3D-NLTE minus 1D-LTE correction, which does not separate
            #: NLTE from 3D. Asplund's NLTE term is charged on the whole correction (half,
            #: floor 0.03) -- conservative: the same half-effect is also the atmosphere term.
            corr = float(statistic(list(d_here.values())))
            comps.append(dict(
                name="nlte", sigma_dex=max(abs(corr) / 2.0, 0.03), state="MEASURED",
                source=("Asplund+2021 Sect. 2.1: half the non-LTE correction, minimum 0.03 dex -- "
                        "charged on the CITED 3D-NLTE minus 1D-LTE correction, which does not "
                        "separate NLTE from 3D (no 1D-NLTE sibling for this species)"),
                evidence={"pool_sha256": digest, f"{aggregation}_cited_3d_nlte_minus_1d_lte_dex": corr,
                          "n_lines": len(d_here), "floor_dex": 0.03}))
        elif d_1d is None:
            notes.append("nlte: 1D-NLTE sibling missing, cannot split NLTE from 3D")
        else:
            common = sorted(set(d_here) & set(d_1d))
            corr_nlte = float(statistic([d_1d[w] for w in common])) if common else None
            if corr_nlte is None:
                notes.append("nlte: no line common to the 1D-NLTE sibling")
            else:
                if element == "O":
                    #: 🔴 RYA-1232 -- Asplund+2021 Sect. 2.1 EXEMPTS oxygen from "half the NLTE
                    #: correction": its NLTE is constrained by the O I 777 centre-to-limb
                    #: variation, so half the correction "would significantly overestimate" the
                    #: error (their O I total error is 0.030). Our departures are the Amarsi+2019
                    #: grid, built on the Amarsi+2018a O I model validated on that CLV. The
                    #: Asplund floor (0.03 dex) is carried.
                    comps.append(dict(
                        name="nlte", sigma_dex=0.03, state="DEFINED",
                        source=("Asplund+2021 Sect. 2.1 oxygen exception: NLTE constrained by the O I "
                                "777 centre-to-limb variation (Amarsi+2018a model, adopted by the "
                                "Amarsi+2019 grid applied here); the 0.03 dex floor, not half the "
                                "correction"),
                        evidence={"pool_sha256": digest, f"{aggregation}_nlte_correction_dex": corr_nlte,
                                  "n_lines": len(common), "floor_dex": 0.03,
                                  "half_correction_not_used_dex": abs(corr_nlte) / 2.0}))
                else:
                    comps.append(dict(
                    name="nlte", sigma_dex=max(abs(corr_nlte) / 2.0, 0.03), state="MEASURED",
                    source=("Asplund+2021 Sect. 2.1: half the non-LTE abundance correction, minimum "
                            f"0.03 dex -- the correction measured on this pool ({aggregation} 1D-NLTE "
                            "delta of the accepted lines)"),
                    evidence={"pool_sha256": digest, f"{aggregation}_nlte_correction_dex": corr_nlte,
                              "n_lines": len(common), "floor_dex": 0.03}))
                if "ENGINE-A-3DNLTE" in lines_stem:
                    three_d = float(statistic([d_here[w] - d_1d[w] for w in common]))
    #: RYA-734: the regime decides, not a band name. In a pseudo-continuum regime (near-UV, and
    #: the violet gap band) RYA-846's two-reduction term is measured at this pool's own lines
    #: and holding (pipeline/pseudo_continuum_leg.py). This branch used to write N/A ("outside
    #: the near-UV the continuum is observed") for every product, near-UV ones included.
    from pipeline.band_policy import resolve_window as _rw
    _pol = _rw(element, lo, hi)
    if "pseudo" not in _pol.continuum_treatment.lower():
        comps.append(dict(name="pseudo_continuum", sigma_dex=None, state="N/A",
                          source=(f"{_pol.name}: the continuum is observed; it is placed per line by "
                                  "the standing rule and priced on `continuum`"),
                          evidence={"band": band, "policy": _pol.name, "continuum_levels": sorted(
                              round(float(x), 5) for x in acc["continuum_level"].dropna())}))
    else:
        from pipeline import pseudo_continuum_leg as _pc
        _lte = nom.set_index(nom["wavelength_air_A"].round(3))["abundance"]
        _pl = [(float(w), float(_lte.get(round(float(w), 3), np.nan)))
               for w in acc["wavelength_air_A"]]
        _pcc, _owed = _pc.product_component(element, band, instrument, holding, _pl, digest)
        if _pcc is None and (_owed.get("delta") or _owed.get("lever")):
            try:
                if _owed.get("delta"):
                    _pc.measure_deltas(element, band, instrument, holding, _owed["delta"])
                if _owed.get("lever"):
                    _pc.measure_levers(element, band, instrument, _owed["lever"])
                _pcc, _owed = _pc.product_component(element, band, instrument, holding, _pl, digest)
            except Exception as exc:                                    # noqa: BLE001
                notes.append(f"pseudo_continuum: leg not measured ({str(exc)[:120]})")
        comps.append(_pcc if _pcc is not None else dict(
            name="pseudo_continuum", sigma_dex=None, state="HOLD",
            source=(f"{_pol.name}: pseudo-continuum regime, two-reduction term owed "
                    "(pipeline/pseudo_continuum_leg.py)"),
            evidence={"band": band, "policy": _pol.name, "owed_measurement": _owed}))
    hfs = sorted({int(x) for x in g[g.physical_id.isin(ids)]["hfs_n_components"].dropna()})
    if hfs == [1]:
        comps.append(dict(name="hfs_isotopes", sigma_dex=None, state="N/A",
                          source="every pool line has hfs_n_components == 1 (canonical_gf)",
                          evidence={"hfs_n_components": hfs}))
    else:
        # RYA-1233 (Al) / RYA-1251: the hyperfine components ARE in the synthesis list, so
        # HFS is modelled, not an error source, whatever the line's depth. Only a split line
        # whose components the synthesis does not carry leaves the component to HOLD.
        hm = _hfs_modelled_evidence(g[g.physical_id.isin(ids) & (g.hfs_n_components > 1)])
        if hm is not None:
            comps.append(dict(name="hfs_isotopes", sigma_dex=0.0, state="DEFINED",
                              source=("modelled: every hyperfine-split pool line is synthesised "
                                      "component by component from the band's synthesis list (lab "
                                      "HFS; as RYA-466/473 Cu, V, Mn and RYA-1217 Al); "
                                      "Asplund+2021 carries no HFS term"),
                              evidence=hm))
        else:
            # RYA-1250: a split line the synthesis does NOT carry component by component is
            # bounded by measurement: split vs collapsed synthesis matched in synthetic EW
            # (scripts/rya1250_mg_hfs_term.py); collapse is the extreme of every splitting error.
            bound = _hfs_collapse_bound(g[g.physical_id.isin(ids) & (g.hfs_n_components > 1)])
            if bound is not None:
                comps.append(dict(name="hfs_isotopes", sigma_dex=bound["sigma_dex"],
                                  state="MEASURED",
                                  source=("bound: split vs collapsed synthesis, matched in "
                                          "synthetic EW at A=7.56; the largest |dA| over the "
                                          "pool's split lines (scripts/rya1250_mg_hfs_term.py)"),
                                  evidence=bound))
    comps.append(dict(name="molecular_coupling", sigma_dex=None, state="N/A",
                      source="atomic product; the selector is not a MOL- indicator set",
                      evidence={"selector": selector}))
    comps.append(dict(name="holding_instrument", sigma_dex=0.0, state="MEASURED",
                      source="SynthesisHandler harness residual MEASURED against the known optical answer (RYA-869)",
                      evidence={"harness_residual_dex": 0.0}))

    #: RYA-1315 (Ryan, 11-03): the published sigma is Asplund+2021's; the RYA-587 terms whose
    #: legs are no longer run are NOT PART OF THAT BUDGET -- recorded N/A, never HOLD.
    _have = {c["name"] for c in comps}
    for _name, _legs in (("stellar.xi", ("xi_minus", "xi_plus")), ("continuum", ("q80", "q97", "contref")),
                         ("profile_ew", ("core",)), ("telluric", ("cscale",))):
        if _name not in _have and not any((unit_dir / lg).is_dir() for lg in _legs):
            comps.append(dict(name=_name, sigma_dex=None, state="N/A",
                              source=("not in the Asplund+2021 Sect. 2.1 budget (stat, atmosphere, "
                                      "half the 3D effect, NLTE); RYA-1315 runs only those legs"),
                              evidence={"asplund_budget": True, "legs_not_run": list(_legs)}))
            notes[:] = [x for x in notes if not x.startswith((_name.split(".")[-1], f"{_name}:"))]

    if scott is not None:
        three_d = None                 # the inhomogeneity term is already Scott's 3D - <3D>
    if three_d is not None:
        ma = next((c for c in comps if c["name"] == "model_atmosphere"), None)
        if ma is None:
            notes.append("model_atmosphere: marcs leg missing, 3D term not attached")
        else:
            one_d = float(ma["sigma_dex"])
            ma["sigma_dex"] = float(np.hypot(one_d, three_d / 2.0))
            ma["source"] = (ma["source"] + "; (+) Asplund+2021 Sect. 2.1 atmospheric-inhomogeneity "
                            "term = half the pool's own 3D effect (3D-NLTE minus 1D-NLTE deltas)")
            ma["evidence"] = {**ma["evidence"], "one_d_grid_dex": one_d,
                              f"{aggregation}_3d_effect_dex": three_d}

    scope = product_scope(row, star="solar", indicator_ids=ids)
    numeric = [c for c in comps if c["state"] in {"MEASURED", "DEFINED"}]
    doc = assemble(scope, comps, covariance=np.diag([c["sigma_dex"] ** 2 for c in numeric]).tolist(),
                   covariance_source=("components independent of one another; the shared-source "
                                      "gf correlation lives inside transition_data"),
                   assumptions="solar log g and [Fe/H] pinned; Teff allowance 1 K")
    verdict = None
    try:
        validate(doc, scope=scope)
    except UncertaintyError as exc:
        verdict = str(exc)
    if restat and restat.get("leg_unstable"):
        notes.append("leg-unstable excluded: " + ", ".join(restat["leg_unstable"]))
    return {"row": row, "budget": doc, "ids": ids, "notes": notes, "verdict": verdict,
            "restat": restat, "lines_stem": lines_stem, "pool_w": sorted(float(w) for w in _pool_w),
            "prod_stem": prod_stem, "nominal_dir": str(nominal_dir)}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--legs", type=Path, required=True)
    ap.add_argument("--nominal", type=Path, nargs="*", default=[])
    ap.add_argument("--stage", type=Path, required=True)
    ap.add_argument("--report", type=Path, required=True)
    a = ap.parse_args()
    gf = pd.read_csv(GF, low_memory=False)
    units = [shlex.split(l) for l in (a.legs / "units.txt").read_text().splitlines() if l.strip()]
    a.stage.mkdir(parents=True, exist_ok=True)
    out = []
    for i, args in enumerate(units):
        udir = a.legs / f"unit{i:02d}"
        stems = sorted(Path(f).name for f in glob.glob(str(udir / "nominal" / "*_lines.csv")))
        for stem in stems:
            nd = (udir / "nominal") if (udir / "nominal" / stem).exists() else \
                next((d for d in a.nominal if (d / stem).exists()), None)
            if nd is None:
                out.append({"unit": i, "stem": stem, "skip": "no nominal artifact"})
                continue
            try:
                r = build(args, stem, nd, udir, gf)
            except UnpairableProducts as exc:
                # RYA-1250: a lever leg sharing no accepted line with the nominal (Mg II K Codex:
                # one accepted line, a different two under the +/-0.25 A core window) has no
                # budget. HOLD that product, recorded; never abort the element's other units.
                out.append({"unit": i, "stem": stem, "skip": f"UNPAIRABLE: {exc}"})
                continue
            rec = {"unit": i, "stem": stem, "A": r["row"]["A"], "key_treatment": r["row"]["treatment"],
                   "holding": r["row"]["holding"], "selector": r["row"]["selector"],
                   "element": r["row"]["element"], "band": r["row"]["band"]}
            if "skip" in r:
                rec["skip"] = r["skip"]
                out.append(rec)
                continue
            b = r["budget"]
            rec.update({"holds": b["holds"], "verdict": r["verdict"], "notes": r["notes"],
                        "prod_stem": r["prod_stem"],
                        "sigma_reported": b["sigma_reported"],
                        "components": {c["name"]: (c["state"], c["sigma_dex"]) for c in b["components"]},
                        "telluric_per_line": [
                            {k: v for k, v in pl.items() if k in ("wavelength_air_A", "dA_df", "sigma_line_dex",
                                                                  "n_telluric_px", "max_depth", "residual_flux",
                                                                  "residual_basis")}
                            for c in b["components"] if c["name"] == "telluric"
                            for pl in c["evidence"].get("per_line", [])]})
            out.append(rec)
            if r["verdict"] is None:
                df = pd.read_csv(Path(r["nominal_dir"]) / r["prod_stem"])
                if r.get("restat"):
                    rs = r["restat"]
                    df["n_excluded"] = df["n_excluded"] + len(rs.get("leg_unstable") or {})
                    df["A"], df["n_lines"] = rs["A"], rs["n_lines"]
                    if rs.get("stat_dex") is not None:
                        df["stat_dex"] = rs["stat_dex"]
                    df["leg_unstable_excluded"] = json.dumps(rs.get("leg_unstable") or {})
                    if rs.get("features"):
                        df["features_merged"] = json.dumps(rs["features"])
                #: RYA-1232: the per-line evidence of the PUBLISHED pool, beside the product
                #: -- the nominal table with in_aggregate set to the final pool (leg-unstable
                #: exclusions applied), so its count is the product's own
                _ln = pd.read_csv(Path(r["nominal_dir"]) / r["lines_stem"])
                _was = _ln["in_aggregate"].astype(bool)
                _ln["in_aggregate"] = _near(_ln["wavelength_air_A"], r["pool_w"])
                #: a line the ASSEMBLY dropped says why, or the per-line product reads "nan"
                _why = {round(float(k), 3): "; ".join(v) for k, v in
                        ((r.get("restat") or {}).get("leg_unstable") or {}).items()}
                _drop = _was & ~_ln["in_aggregate"]
                if "excluded_reason" not in _ln:
                    _ln["excluded_reason"] = ""
                _ln["excluded_reason"] = _ln["excluded_reason"].astype(object)
                _ln.loc[_drop, "excluded_reason"] = [
                    "LEG-UNSTABLE (RYA-1232 budget assembly): " + _why.get(round(float(w), 3), "excluded from the budgeted pool")
                    for w in _ln.loc[_drop, "wavelength_air_A"]]
                _ln.to_csv(a.stage / r["lines_stem"], index=False)
                df["uncertainty"] = json.dumps(b)
                df["uncertainty_indicator_ids"] = json.dumps(r["ids"])
                df["sigma_reported"] = b["sigma_reported"]
                df.to_csv(a.stage / r["prod_stem"], index=False)
    a.report.parent.mkdir(parents=True, exist_ok=True)
    a.report.write_text(json.dumps({"ticket": "RYA-1230", "products": out}, indent=1, default=str) + "\n")
    ok = [o for o in out if o.get("verdict") is None and "skip" not in o]
    print(f"{len(out)} products: {len(ok)} complete, "
          f"{sum('skip' in o for o in out)} skipped, "
          f"{sum(bool(o.get('verdict')) for o in out)} held")
    for o in out:
        tag = o.get("skip") or o.get("verdict") or f"sigma_reported={o['sigma_reported']:.4f}"
        print(f"  u{o['unit']:02d} {o.get('element','?')} {o.get('band','?'):11} "
              f"{str(o.get('holding'))[:24]:24} {str(o.get('selector')):11} "
              f"{str(o.get('key_treatment')):16} A={o.get('A')}  {str(tag)[:90]}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
