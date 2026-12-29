"""RYA-734 -- the `pseudo_continuum` leg, ORCH-wide: how well a pseudo-continuum is placed.

In a regime whose true continuum is never observed (band_policy: near-UV, and the violet
gap band 3780-4200 A, whose measured continuum median 0.60 matches the near-UV's 0.607), a
normalisation sets an envelope that stands in for the continuum. The envelope's placement is
a systematic that does not average down with more lines (band_policy near-UV note).

RYA-846 measured it for the near-UV Fe I product (scripts/rya846_nearuv_sigma_delta.py):

    term = lever x sigma_delta,net

  sigma_delta  the rms, over the product's OWN lines, of the 90th-percentile flux ratio of two
               independent reductions of the same spectrum in a 10 A bin at each line
               (Wallace, Hinkle, Livingston & Davis 2011 NSO flux atlas against ours) --
               an empirical lower bound on the placement error
  net          sigma_delta with Wallace's OWN internal disagreement (two of its regions over
               their overlap) removed in quadrature, so this product is not charged for the
               comparison atlas's noise (RYA-1192)
  lever        dA/d(delta), dex per unit fractional continuum change (RYA-841 measured 2.54
               with 200 refits on the Fe I lines)

This module applies the SAME measurement to every product in a pseudo-continuum regime, at
that product's own lines and holding, with the lever measured per line instead of borrowed
from Fe: the first-order response of the fit to a continuum scale (1+delta), projected on
the line's own flux derivative over the fit window (the blends leg's Gauss-Newton step,
pipeline/blend_leg.py, validated against real refits):

    lever_i = |sum(g*f)| / sum(g*g),   g = df/dA,  f = the synthesis at the fitted A

It is valid where the fit does not renormalise the window (gap band `continuum.apply:
false`; the near-UV pseudo-continuum regime), which is where this term is charged.

Two steps, two machines: `measure_deltas` reads the Wallace atlas and the holding spectrum
(Sirius); `measure_levers` synthesises (Mac or Sirius iSpec). Each appends to
data/reference/pseudo_continuum_leg/{star}_{element}.csv; the budget generator reads it.
"""
from __future__ import annotations

import math
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
TABLE_DIR = ROOT / "data/reference/pseudo_continuum_leg"
DELTA_COLS = ("star", "element", "band", "instrument", "holding", "wavelength_air_A",
              "p90_ratio", "n_px", "wallace_regions", "method")
LEVER_COLS = ("star", "element", "band", "instrument", "R", "wavelength_air_A", "own_A",
              "half_width_A", "lever_dex_per_unit", "method")
DELTA_METHOD = ("p90(Wallace+2011)/p90(holding) in a 10 A bin centred on the line "
                "(RYA-846 sigma_at_the_lines)")
LEVER_METHOD = ("first-order chi2 response to a continuum scale (1+delta), projected on "
                "df/dA over the fit window (pipeline/pseudo_continuum_leg.py)")
WALLACE_SOURCE = ("Wallace, Hinkle, Livingston & Davis 2011, NSO/KPNO solar flux atlas "
                  "(sptr.reg4-6), RYA-485")

BIN_HALF_A = 5.0                 # RYA-846
SANE_FLUX = (-0.05, 1.20)        # RYA-846
MIN_PX = 50                      # RYA-846
REG5_CLEAN_ABOVE_A = 3200.0      # RYA-846: region 5 carries overflow markers below this
REG6_MAX_A = 3524.2              # RYA-846
OWN_STEP_DEX = 0.05
SAMPLE_A = 0.01

#: Wallace's own two regions over their overlap: the comparison atlas's internal placement
#: noise in each regime. near-UV: RYA-846's measured reg5/reg6 value over 3200-3524 A.
#: violet: reg4/reg5 over their overlap, measured by `wallace_internal(4, 5)` and recorded
#: in data/reference/pseudo_continuum_leg/wallace_internal.csv.
INTERNAL_FILE = TABLE_DIR / "wallace_internal.csv"


# ── Wallace 2011 ──────────────────────────────────────────────────────────────────────────
def _wallace_path(region: int) -> Path:
    from config.constants import codex_path
    return Path(codex_path("data.solar_wallace2011_kpno")) / f"sptr.reg{region}"


@lru_cache(maxsize=8)
def load_wallace(region: int) -> tuple[np.ndarray, np.ndarray]:
    """Air wavelength and flux, ascending; Fortran overflows (`****`) become NaN (RYA-846)."""
    from pipeline.wavelength_util import vac_to_air
    d = pd.read_csv(_wallace_path(region), sep=r"\s+", header=None, usecols=[0, 1],
                    na_values=["*" * k for k in range(1, 10)])
    lam = vac_to_air(1e8 / d[0].to_numpy(dtype=float))
    flux = d[1].to_numpy(dtype=float)
    o = np.argsort(lam)
    return lam[o], flux[o]


def wallace_window(lo: float, hi: float) -> tuple[np.ndarray, np.ndarray, str]:
    """Wallace flux over [lo, hi]: region 6 below 3524 A, region 5 above 3200 A (clean) and
    below 3818 A, region 4 from its start (3818 A) -- each pixel from one region, none from
    where a region is known to be broken."""
    parts, used = [], []
    for reg, a, b in ((6, 0.0, REG6_MAX_A), (5, max(REG6_MAX_A, REG5_CLEAN_ABOVE_A), None),
                      (4, None, 1e9)):
        try:
            lam, f = load_wallace(reg)
        except FileNotFoundError:
            continue
        a = lam.min() if a is None else a
        parts.append((reg, lam, f, a, b))
    out_l, out_f = [], []
    reg4_lo = next((p[1].min() for p in parts if p[0] == 4), 1e9)
    for reg, lam, f, a, b in parts:
        b = reg4_lo if (reg == 5 and b is None) else b
        m = (lam >= max(lo, a)) & (lam < min(hi, b)) & np.isfinite(f)
        if m.any():
            out_l.append(lam[m]); out_f.append(f[m]); used.append(str(reg))
    if not out_l:
        return np.array([]), np.array([]), ""
    lam, f = np.concatenate(out_l), np.concatenate(out_f)
    o = np.argsort(lam)
    return lam[o], f[o], "+".join(used)


def p90_ratio(lam_h, f_h, lam_w, f_w) -> tuple[float | None, int]:
    """RYA-846's per-bin statistic: p90(Wallace)/p90(holding) on the holding's grid."""
    lam_h, f_h = np.asarray(lam_h, float), np.asarray(f_h, float)
    if len(lam_w) < MIN_PX or len(lam_h) < MIN_PX:
        return None, 0
    keep = np.isfinite(f_h) & (lam_h >= lam_w.min()) & (lam_h <= lam_w.max())
    lam_h, f_h = lam_h[keep], f_h[keep]
    fi = np.interp(lam_h, lam_w, f_w)
    ok = ((fi >= SANE_FLUX[0]) & (fi <= SANE_FLUX[1]) & (f_h >= SANE_FLUX[0])
          & (f_h <= SANE_FLUX[1]) & (f_h > 0.05) & (fi > 0.05))
    if ok.sum() < MIN_PX:
        return None, int(ok.sum())
    return float(np.percentile(fi[ok], 90) / np.percentile(f_h[ok], 90)), int(ok.sum())


def wallace_internal(reg_a: int, reg_b: int, lo: float, hi: float, bin_A: float = 10.0) -> dict:
    """RYA-846 control 3, for any region pair: rms deviation from unity of reg_a/reg_b p90
    ratios in `bin_A` bins over [lo, hi] -- how far Wallace disagrees with itself."""
    la, fa = load_wallace(reg_a)
    lb, fb = load_wallace(reg_b)
    ma, mb = np.isfinite(fa), np.isfinite(fb)
    rows = []
    for c in np.arange(lo + bin_A / 2, hi - bin_A / 2 + 1e-9, bin_A):
        sa = ma & (np.abs(la - c) <= bin_A / 2)
        sb = mb & (np.abs(lb - c) <= bin_A / 2)
        if sa.sum() < MIN_PX or sb.sum() < MIN_PX:
            continue
        r, _ = p90_ratio(lb[sb], fb[sb], la[sa], fa[sa])
        if r is not None:
            rows.append(r)
    r = np.array(rows)
    if r.size == 0:
        return {"available": False}
    return {"available": True, "regions": f"{reg_a}/{reg_b}", "lo_A": lo, "hi_A": hi,
            "n_bins": int(r.size), "median_ratio": float(np.median(r)),
            "rms_dev_from_unity": float(np.sqrt(((r - 1.0) ** 2).mean()))}


def internal_for(band: str) -> dict:
    t = pd.read_csv(INTERNAL_FILE)
    row = t[t.band == band]
    if row.empty:
        raise LookupError(f"no Wallace internal control recorded for band {band!r} "
                          f"({INTERNAL_FILE.relative_to(ROOT)})")
    r = row.iloc[-1]
    return {"band": band, "regions": str(r.regions), "lo_A": float(r.lo_A),
            "hi_A": float(r.hi_A), "n_bins": int(r.n_bins),
            "rms_dev_from_unity": float(r.rms_dev_from_unity), "source": str(r.source)}


# ── per-line tables ───────────────────────────────────────────────────────────────────────
def _path(kind: str, element: str, star: str) -> Path:
    return TABLE_DIR / f"{star}_{element}_{kind}.csv"


def _load(kind: str, element: str, star: str, cols) -> pd.DataFrame:
    p = _path(kind, element, star)
    return pd.read_csv(p) if p.exists() else pd.DataFrame(columns=list(cols))


def _append(kind: str, element: str, star: str, cols, rows: list[list]) -> None:
    import csv
    p = _path(kind, element, star)
    p.parent.mkdir(parents=True, exist_ok=True)
    new = not p.exists()
    with open(p, "a", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        if new:
            w.writerow(cols)
        w.writerows(rows)


def measure_deltas(element: str, band: str, instrument: str, holding: str,
                   waves: list[float], *, star: str = "solar") -> int:
    """Append each line's p90 ratio (Wallace vs this holding). Needs both atlases (Sirius)."""
    from measure_band_ew import load_window_ex
    have = _load("delta", element, star, DELTA_COLS)
    rows = []
    for w in waves:
        w = float(w)
        done = have[(have.band == band) & (have.holding == holding)
                    & ((have.wavelength_air_A.astype(float) - w).abs() < 1e-3)]
        if len(done):
            continue
        x = load_window_ex(instrument, w, BIN_HALF_A, holding=holding)
        lam_h, f_h = np.asarray(x[0], float), np.asarray(x[1], float)
        lam_w, f_w, regs = wallace_window(w - BIN_HALF_A - 0.5, w + BIN_HALF_A + 0.5)
        r, npx = p90_ratio(lam_h, f_h, lam_w, f_w)
        rows.append([star, element, band, instrument, holding, f"{w:.3f}",
                     "" if r is None else f"{r:.6f}", npx, regs, DELTA_METHOD])
    _append("delta", element, star, DELTA_COLS, rows)
    return len(rows)


def line_lever(ctx: dict, element: str, w0: float, hw: float, own_A: float,
               use_molecules: bool, tmp_dir: str | None) -> dict:
    from pipeline.abundances_derive import _synth_flux_at_abund
    wave = np.arange(w0 - hw - 0.5, w0 + hw + 0.5 + 1e-9, SAMPLE_A)
    m = np.abs(wave - w0) <= hw
    kw = dict(atmosphere=ctx["atmosphere"], teff=ctx["teff"], logg=ctx["logg"], feh=ctx["feh"],
              vturb=ctx["vturb"], linelist=ctx["linelist"], isotopes=ctx["isotopes"],
              element=element, atom_code=ctx["atom_code"], R=ctx["resolving_power"],
              macroturbulence=ctx["macroturbulence"], vsini=ctx["vsini"], tmp_dir=tmp_dir,
              solar_abund=ctx["solar_abund"], use_molecules=use_molecules)

    def F(A):
        return np.asarray(_synth_flux_at_abund(wave / 10.0, trial_A=A, **kw), float)[m]

    f = F(own_A)
    g = (F(own_A + OWN_STEP_DEX) - F(own_A - OWN_STEP_DEX)) / (2 * OWN_STEP_DEX)
    gg = float(np.dot(g, g))
    lever = abs(float(np.dot(g, f))) / gg if gg > 0 else float("nan")
    return {"wavelength_air_A": w0, "own_A": own_A, "half_width_A": hw, "lever": lever,
            "own_depth_window": float(1.0 - f.min())}


def measure_levers(element: str, band: str, instrument: str, lines: list[tuple[float, float]],
                   *, star: str = "solar", tmp_dir: str | None = None,
                   linelist_file: str | None = None, half_width_A: float | None = None,
                   use_molecules: bool | None = None) -> int:
    """Append each line's lever [(wavelength, fitted 1D-LTE A)] for one band/instrument."""
    from config.synth_bands import bands_for_element
    from pipeline.nearuv_synth import build_solar_context
    have = _load("lever", element, star, LEVER_COLS)
    cat = pd.read_csv(ROOT / "data/catalog/instrument_catalog.csv")
    R = float(cat[cat.iloc[:, 0] == instrument].iloc[0]["resolving_power_max"])
    todo = [(float(w), float(a)) for w, a in lines
            if have[(have.band == band) & (have.instrument == instrument)
                    & ((have.wavelength_air_A.astype(float) - float(w)).abs() < 1e-3)
                    & ((have.own_A.astype(float) - float(a)).abs() < 5e-4)].empty]
    if not todo:
        return 0
    cfg = bands_for_element(element).get(band)
    ll = linelist_file or str(cfg.linelist)
    hw = float(half_width_A if half_width_A is not None else cfg.half_width_A)
    mol = bool(use_molecules if use_molecules is not None else cfg.use_molecules)
    ctx = build_solar_context(element, R, linelist_file=ll, apply_canonical_gf=True,
                              tmp_dir=tmp_dir, star=star)
    rows = []
    for w, a in todo:
        r = line_lever(ctx, element, w, hw, a, mol, tmp_dir)
        rows.append([star, element, band, instrument, f"{R:.0f}", f"{w:.3f}", f"{a:.3f}",
                     f"{hw:.2f}", f"{r['lever']:.5f}", LEVER_METHOD])
    _append("lever", element, star, LEVER_COLS, rows)
    return len(rows)


# ── the product component ────────────────────────────────────────────────────────────────
def product_component(element: str, band: str, instrument: str, holding: str,
                      lines: list[tuple[float, float]], digest: str,
                      star: str = "solar") -> tuple[dict | None, dict]:
    """(component | None, owed) for one product; lines = [(wavelength, fitted A)] of the pool.

    owed = {"delta": [waves], "lever": [(wave, A)], "why": str} when not measurable yet."""
    dt = _load("delta", element, star, DELTA_COLS)
    lt = _load("lever", element, star, LEVER_COLS)
    ratios, levers, owed_d, owed_l, outside = [], [], [], [], []
    for w, a in lines:
        d = dt[(dt.band == band) & (dt.holding == holding)
               & ((dt.wavelength_air_A.astype(float) - w).abs() < 1e-3)]
        if d.empty:
            owed_d.append(w)
        elif pd.isna(d.iloc[-1].p90_ratio):
            outside.append(w)
        else:
            ratios.append(float(d.iloc[-1].p90_ratio))
        lv = lt[(lt.band == band) & (lt.instrument == instrument)
                & ((lt.wavelength_air_A.astype(float) - w).abs() < 1e-3)
                & ((lt.own_A.astype(float) - a).abs() < 5e-4)]
        if lv.empty:
            owed_l.append((w, a))
        else:
            levers.append(float(lv.iloc[-1].lever_dex_per_unit))
    if owed_d or owed_l:
        return None, {"delta": owed_d, "lever": owed_l, "why": "lines not yet measured"}
    if outside:
        #: RYA-1226's rule: a term measured on a subset is not generalised to the pool
        return None, {"delta": [], "lever": [], "why": f"{len(outside)} pool line(s) outside "
                      f"the Wallace comparison ({outside[:5]})"}
    internal = internal_for(band)
    dev = np.array(ratios) - 1.0
    raw = float(np.sqrt((dev ** 2).mean()))
    net = math.sqrt(max(raw ** 2 - internal["rms_dev_from_unity"] ** 2, 0.0))
    lever = float(np.median(levers))
    sigma = lever * net
    comp = dict(name="pseudo_continuum", sigma_dex=sigma, state="MEASURED",
                source=(f"RYA-846 method at this product's own {len(lines)} lines and holding: "
                        f"two independent reductions ({WALLACE_SOURCE} vs this holding), rms "
                        f"p90-ratio deviation {raw:.4f}, Wallace's own {internal['regions']} "
                        f"disagreement {internal['rms_dev_from_unity']:.4f} removed in "
                        f"quadrature -> {net:.4f}; x the pool's median per-line lever "
                        f"{lever:.2f} dex per unit continuum (first-order fit response). A "
                        f"systematic: it does not average down with more lines."),
                evidence={"pool_sha256": digest, "band": band, "n_lines": len(lines),
                          "raw_rms_dev": raw, "wallace_internal": internal,
                          "net_quadrature": net, "lever_median": lever,
                          "lever_per_line": dict(zip([f"{w:.3f}" for w, _ in lines], levers)),
                          "p90_ratio_per_line": dict(zip([f"{w:.3f}" for w, _ in lines], ratios)),
                          "tables": [str(_path(k, element, star).relative_to(ROOT))
                                     for k in ("delta", "lever")],
                          "lower_bound": ("two-reduction difference: reduction-to-reduction "
                                          "disagreement, not distance from an unobservable "
                                          "true continuum (RYA-846)")})
    return comp, {}
