"""RYA-734 -- the `blends` leg, ORCH-wide: how well the blends in a line's window are known.

RYA-1230 built this leg for one case (the CN inside the solar N I lines): the SAME fit with
ONE other element's abundance offset, so the blend strength moves and nothing else does;
the shift of the fitted abundance is the blend term. Asplund, Amarsi & Grevesse 2021 do the
same thing by hand for [O I] 6300 (weighting the line by how well its Ni I blend can be
modelled). Ryan 2026-12-28: "extend the blends leg ORCH-wide ... only the lines that need it".

For one accepted line this module:
  1. lists the line's blending elements: every other element with a line in the synthesis
     list inside the fit window (iSpec's `theoretical_depth` > 0), plus C, N and O when the
     band synthesises molecules (CH, CN, C2, CO, NH, OH follow those abundances);
  2. synthesises the window with each blender's abundance offset by its Asplund+2021 Table 2
     sigma (data/reference/agss21_table2), at the line's own fitted abundance;
  3. converts the blender's flux change into dex of the fitted element by projecting it on
     the line's own flux derivative over the fit window, dA = -sum(g*df)/sum(g*g) with
     g = df/dA -- the Gauss-Newton (first-order) response of the chi2 fit, so absorption
     away from the line's own profile does not move it;
  4. returns the per-blender shifts and their quadrature sum, the line's blend sigma.

A line whose window holds no blender, or whose blenders move it by less than the fitter's
own abundance resolution, needs no refit: that is the "only the lines that need it" rule,
and it is a measurement, not a threshold. `scripts/rya734_blend_leg.py` checks the linear
response against real paired refits (derive_band_products --refit-lines with
CODEX_ABUND_OFFSET) on the lines where it matters.
"""
from __future__ import annotations

import math
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
AGSS21_TABLE2 = ROOT / "data/reference/agss21_table2/agss21_table2_photosphere.csv"
AGSS21_SOURCE = ("Asplund, Amarsi & Grevesse 2021 (A&A 653, A141) Table 2, photospheric "
                 "sigma (data/reference/agss21_table2)")
#: the elements whose abundance sets the molecular absorption Turbospectrum adds from the
#: iSpec .bsyn lists (CH, CN, C2, CO, NH, OH)
MOLECULE_ELEMENTS = ("C", "N", "O")
#: the fitter's abundance grid resolution (abundances_derive refines to 0.001 dex); a
#: blender that moves the line by less than this cannot move the fit
FIT_RESOLUTION_DEX = 0.001
OWN_STEP_DEX = 0.05
SAMPLE_A = 0.01


@lru_cache(maxsize=1)
def agss21_sigma() -> dict[str, float]:
    t = pd.read_csv(AGSS21_TABLE2)
    return {str(e): float(s) for e, s in zip(t.element, t.sigma_dex)}


def blenders(linelist, element: str, w0: float, hw: float, use_molecules: bool) -> list[str]:
    """Other elements with a line inside [w0-hw, w0+hw] in the synthesis list, + C/N/O."""
    w = np.asarray(linelist["wave_A"], float)
    sel = (np.abs(w - w0) <= hw) & (np.asarray(linelist["theoretical_depth"], float) > 0)
    syms = {str(s).split()[0] for s in np.asarray(linelist["element"])[sel]}
    if use_molecules:
        syms |= set(MOLECULE_ELEMENTS)
    syms.discard(element)
    sig = agss21_sigma()
    return sorted(s for s in syms if s in sig)


def _offset_abund(solar_abund, chem, symbol: str, dex: float):
    from pipeline.cno_synthesis import _atom_codes
    code = int(_atom_codes([symbol], chem, solar_abund)[symbol])
    field = solar_abund.dtype.names[1]
    row = solar_abund["code"] == code
    if int(row.sum()) != 1:
        raise ValueError(f"blend leg: {symbol} (code {code}) not found exactly once")
    out = solar_abund.copy()
    out[field][row] += float(dex)
    return out


def line_blend_response(ctx: dict, element: str, w0: float, hw: float, own_A: float,
                        use_molecules: bool, tmp_dir: str) -> dict:
    """Per-blender first-order shift of the fitted abundance, and their quadrature sum."""
    from pipeline.abundances_derive import _synth_flux_at_abund
    pad = 0.5
    wave = np.arange(w0 - hw - pad, w0 + hw + pad + 1e-9, SAMPLE_A)
    kw = dict(atmosphere=ctx["atmosphere"], teff=ctx["teff"], logg=ctx["logg"], feh=ctx["feh"],
              vturb=ctx["vturb"], linelist=ctx["linelist"], isotopes=ctx["isotopes"],
              element=element, atom_code=ctx["atom_code"], R=ctx["resolving_power"],
              macroturbulence=ctx["macroturbulence"], vsini=ctx["vsini"], tmp_dir=tmp_dir)

    m = np.abs(wave - w0) <= hw

    def F(A, abund):
        f = _synth_flux_at_abund(wave / 10.0, trial_A=A, use_molecules=use_molecules,
                                 solar_abund=abund, **kw)
        return np.asarray(f, float)[m]

    base = ctx["solar_abund"]
    f_nom = F(own_A, base)
    g = (F(own_A + OWN_STEP_DEX, base) - F(own_A - OWN_STEP_DEX, base)) / (2 * OWN_STEP_DEX)
    gg = float(np.dot(g, g))
    sig = agss21_sigma()
    per = {}
    for s in blenders(ctx["linelist"], element, w0, hw, use_molecules):
        fp = F(own_A, _offset_abund(base, ctx["chem_elements"], s, +sig[s]))
        fm = F(own_A, _offset_abund(base, ctx["chem_elements"], s, -sig[s]))
        df = (fp - fm) / 2.0
        per[s] = {"sigma_X_dex": sig[s], "max_abs_dflux": float(np.max(np.abs(df))),
                  "dA_dex": (-float(np.dot(g, df)) / gg) if gg > 0 else float("nan")}
    tot = math.sqrt(sum(v["dA_dex"] ** 2 for v in per.values() if math.isfinite(v["dA_dex"])))
    return {"wavelength_air_A": w0, "half_width_A": hw, "own_A": own_A,
            "own_depth_window": float(1.0 - f_nom.min()), "own_dflux_per_dex_max": float(np.abs(g).max()),
            "blenders": per, "sigma_blend_dex": tot,
            "needs_refit": any(abs(v["dA_dex"]) >= FIT_RESOLUTION_DEX for v in per.values()),
            "source": AGSS21_SOURCE}


# ── the per-line responses, kept as evidence and reused by every product of the line ─────────
TABLE_DIR = ROOT / "data/reference/blend_leg"
TABLE_COLS = ("star", "element", "band", "instrument", "holding", "R", "wavelength_air_A",
              "own_A", "blender", "sigma_X_dex", "dA_dex", "method")
METHOD = "first-order chi2 response (pipeline/blend_leg.py), blender offset by AGSS21 Table 2 sigma"


def table_path(element: str, star: str = "solar") -> Path:
    return TABLE_DIR / f"{star}_{element}.csv"


def load_table(element: str, star: str = "solar") -> pd.DataFrame:
    p = table_path(element, star)
    return pd.read_csv(p) if p.exists() else pd.DataFrame(columns=list(TABLE_COLS))


def append_rows(element: str, result: dict, *, band: str, instrument: str, holding: str,
                star: str = "solar") -> None:
    """Append one line's responses (one row per blender). Append-only: no row is rewritten."""
    import csv
    p = table_path(element, star)
    p.parent.mkdir(parents=True, exist_ok=True)
    new = not p.exists()
    with open(p, "a", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        if new:
            w.writerow(TABLE_COLS)
        for s, v in sorted(result["blenders"].items()):
            w.writerow([star, element, band, instrument, holding, f"{result['R']:.0f}",
                        f"{result['wavelength_air_A']:.3f}", f"{result['own_A']:.3f}", s,
                        f"{v['sigma_X_dex']:.2f}", f"{v['dA_dex']:.5f}", METHOD])


def line_responses(table: pd.DataFrame, band: str, holding: str, w: float) -> dict | None:
    t = table[(table.band == band) & (table.holding == holding)
              & ((table.wavelength_air_A.astype(float) - w).abs() < 1e-3)]
    if t.empty:
        return None
    return {str(b): float(d) for b, d in zip(t.blender, t.dA_dex)}


def product_component(element: str, band: str, holding: str, features: list, statistic,
                      digest: str, star: str = "solar") -> tuple[dict | None, list]:
    """The product's `blends` component: for each blender X, the paired shift of the product
    when every pool line moves by its own response to A(X) +/- sigma(X) (features = mean of
    their components, the product = `statistic` over features, as the product is formed);
    the component is the quadrature sum over blenders. Returns (component | None, lines
    with no measured response)."""
    table = load_table(element, star)
    resp, missing = [], []
    for f in features:
        r = [line_responses(table, band, holding, float(w)) for w, _ in f]
        if any(x is None for x in r):
            missing += [float(w) for (w, _), x in zip(f, r) if x is None]
        resp.append(r)
    if missing:
        return None, missing
    base = [float(np.mean([v for _, v in f])) for f in features]
    a0 = float(statistic(base))
    blenders_all = sorted({b for r in resp for x in r for b in x})
    shifts = {}
    for b in blenders_all:
        moved = [float(np.mean([v + x.get(b, 0.0) for (_, v), x in zip(f, r)]))
                 for f, r in zip(features, resp)]
        shifts[b] = float(statistic(moved)) - a0
    sigma = math.sqrt(sum(s * s for s in shifts.values()))
    top = sorted(shifts.items(), key=lambda kv: -abs(kv[1]))[:3]
    comp = dict(name="blends", sigma_dex=sigma, state="MEASURED",
                source=("blends leg (RYA-1230 method, ORCH-wide RYA-734): each blending element's "
                        "abundance offset by its Asplund+2021 Table 2 sigma, per pool line by the "
                        "fit's first-order response; paired shift of this product per blender, "
                        "summed in quadrature (dominant: "
                        + ", ".join(f"{b} {s:+.3f}" for b, s in top) + ")"),
                evidence={"pool_sha256": digest, "per_blender_shift_dex": shifts,
                          "sigma_source": AGSS21_SOURCE, "method": METHOD,
                          "table": str(table_path(element, star).relative_to(ROOT)),
                          "validated_by": ("paired ORCH refits of K I 7956.824 (KP 2005): "
                                           "N +/-0.07 -> -0.169 refit vs -0.152 first-order; "
                                           "C +/-0.04 -> -0.093 vs -0.087")})
    return comp, []


def measure_lines(element: str, band: str, instrument: str, holding: str,
                  lines: list[tuple[float, float]], *, star: str = "solar",
                  tmp_dir: str | None = None) -> int:
    """Measure and append the responses of `lines` [(wavelength, fitted 1D-LTE A)] in one
    band/holding. The ORCH's budget step calls this for any pool line not yet in the table."""
    from config.synth_bands import bands_for_element
    from pipeline.nearuv_synth import build_solar_context
    cat = pd.read_csv(ROOT / "data/catalog/instrument_catalog.csv")
    R = float(cat[cat.iloc[:, 0] == instrument].iloc[0]["resolving_power_max"])
    cfg = bands_for_element(element)[band]
    ctx = build_solar_context(element, R, linelist_file=str(cfg.linelist),
                              apply_canonical_gf=True, tmp_dir=tmp_dir, star=star)
    n = 0
    for w, a in lines:
        r = line_blend_response(ctx, element, float(w), float(cfg.half_width_A), float(a),
                                bool(cfg.use_molecules), tmp_dir)
        r["R"] = R
        append_rows(element, r, band=band, instrument=instrument, holding=holding, star=star)
        n += 1
    return n
