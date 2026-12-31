"""RYA-740 step 2: the Li I 6707 blend, measured with OUR engine (measurement only, publishes nothing).

Literature (docs/audit/rya740/li_campaign.md section 3a): every solar Li analysis treats the 6707
blends actively -- Harutyunyan+2018 fit Fe and CNO jointly with Li (Case B), then Si and V (Case C);
Ghezzi+2009 vary C, N, Ca, V and Si; Melendez+2012 and Ghezzi adjust blend gf to the Sun. The
production route instead holds every partner at iSpec's built-in Asplund 2009 mixture. This harness
measures what that choice costs, on the route's OWN pixels, continuum and fitter:

  capture      run `derive_band_products.py` (the ORCH's VIS ts-lte GRADED argv, imported from
               rya740_li_6707_sensitivity.route_argv) with `abundances_derive._fit_synth_flux`
               wrapped, and pickle the exact arguments of the Li 6707 call (placed observed flux,
               window, atmosphere, linelist, isotopes, mixture, broadening) plus the context's
               chemical-element table. The refit below must reproduce the route's A(Li) exactly,
               or the harness stops.
  partners     every partner we publish set to our Sun-table headline instead of Asplund 2009.
  caseB        Harutyunyan's protocol on our engine: a grid over d[Fe] x dCNO (C, N, O scaled
               together), A(Li) profile-fitted by the route's fitter at every node; the chi2
               surface's minimum is the joint fit. Abundances are free; NO gf is changed.
  caseC        at the Case-B minimum, d[Si] and d[V] scanned in turn, then Li refit at the joint
               minimum.
  decompose    the fitted 6707 synthesis split into its parts the [O I] 6300 + Ni way
               (cno_synthesis.oi_blend_partition): each partner removed in turn (-6 dex), the
               equivalent width it carries over the Li feature recorded.
  lists        line-list legs on the same pixels: GES (production), Ghezzi+2009 Table 5 and
               Melendez+2012 Table 5 -- atomic rows only, then atomic + their CN/C2 rows (the
               molecular rows replace Turbospectrum's in the span, via a private copy of the
               molecules directory). The spread is an error term, as in Harutyunyan.

The continuum stays the route's placement for the baseline list (captured), so a list leg here
isolates the line list; `rya740_li_6707_sensitivity.py` ran the Ghezzi atomic leg through the full
route (continuum re-placed) and that number is the cross-check for this one.

Usage:
  python scripts/rya740_li_6707_blends.py capture --holding H --instrument I
  python scripts/rya740_li_6707_blends.py analyse --holding H [--legs partners,caseB,...]
Writes data/audit/rya740/blends/<holding>.json; captures go to $CODEX_LI_CAPTURE_DIR
(regenerable, not committed).
"""
from __future__ import annotations

import argparse
import json
import os
import pickle
import re
import shutil
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))
from pipeline._numcompat import trapezoid as _trapz  # noqa: E402

import rya740_li_6707_sensitivity as sens  # noqa: E402  (route argv, Ghezzi atomic rows, _row_like)

OUT = ROOT / "data/audit/rya740/blends"
CAPTURE_DIR = Path(os.environ.get("CODEX_LI_CAPTURE_DIR",
                                  "/private/tmp/claude-501/s/418735144073/scratchpad/li_capture"))
SUN_TABLE = Path(os.environ.get("CODEX_SUN_TABLE",
                                str(Path.home() / "codex/rya740-site/assets/data/solar-report.generated.js")))
LI_D2 = 6707.764
SCALE = 12.036          # A(X) = log(N/Ntot) + 12.036 (abundances_derive._build_fixed_ab)
REMOVED = -6.0          # the oi_blend_partition removal: 6 dex weaker -> ~0

#: partners whose lines sit in the 6707 window (GES + literature lists); CN/C2 enter through C and N
PARTNERS = ("Fe", "C", "N", "O", "Si", "V", "Cr", "Ca", "Ti", "Sc", "Ce", "Sm")

#: Melendez, Bergemann, Cohen et al. 2012, A&A 543, A29, Table 5 (online), transcribed row by row
#: from Melendez_2012.pdf. (species, wave_A, EP_eV, loggf). Li rows are NOT used (ours stay).
MELENDEZ = [
    ("CN", 6706.5476, 3.13, -1.359), ("CN", 6706.5665, 2.19, -1.650), ("CN", 6706.657, 0.860, -2.993),
    ("CN", 6706.658, 0.614, -3.622), ("CN", 6706.728, 0.625, -2.400), ("CN", 6706.7329, 0.870, -1.768),
    ("CN", 6706.8440, 1.96, -2.775), ("CN", 6706.8626, 2.07, -1.882), ("Fe 2", 6706.880, 5.956, -4.103),
    ("Si 1", 6707.00, 5.954, -2.56), ("Fe 1", 6707.172, 5.538, -2.810), ("CN", 6707.2052, 1.97, -1.222),
    ("CN", 6707.272, 2.177, -1.416), ("CN", 6707.2823, 2.055, -1.349), ("C2", 6707.300, 0.933, -1.717),
    ("CN", 6707.3706, 3.05, -0.522), ("Fe 1", 6707.433, 4.608, -2.25), ("CN", 6707.460, 0.788, -3.094),
    ("CN", 6707.461, 0.542, -3.730), ("CN", 6707.4695, 1.88, -1.581), ("Sm 2", 6707.473, 0.933, -1.91),
    ("CN", 6707.548, 0.946, -1.588), ("CN", 6707.5947, 1.89, -1.451), ("Cr 1", 6707.596, 4.208, -2.667),
    ("CN", 6707.6453, 0.946, -3.330), ("C2", 6707.660, 0.926, -1.743), ("CN", 6707.809, 1.221, -1.935),
    ("CN", 6707.8475, 3.60, -2.417), ("CN", 6707.8992, 3.36, -3.110), ("CN", 6707.9300, 1.98, -1.651),
    ("C2", 6707.970, 0.920, -1.771), ("CN", 6707.980, 2.372, -3.527), ("Si 1", 6708.023, 6.00, -2.80),
    ("CN", 6708.0261, 1.98, -2.031), ("V 1", 6708.094, 1.218, -2.922), ("Ce 2", 6708.099, 0.701, -2.120),
    ("CN", 6708.1470, 1.87, -1.884), ("Fe 1", 6708.282, 4.988, -2.70), ("CN", 6708.3146, 2.64, -1.719),
    ("Fe 1", 6708.347, 5.486, -2.58), ("CN", 6708.3700, 2.64, -2.540), ("CN", 6708.420, 0.768, -3.358),
    ("Fe 1", 6708.534, 5.558, -2.936), ("CN", 6708.5407, 2.50, -1.876), ("Fe 1", 6708.577, 5.446, -2.684),
]
MELENDEZ_SPAN = (6706.5, 6708.6)

#: Ghezzi+2009 Table 5 molecular rows (CN only; the list has no C2), transcribed from Ghezzi_2009.pdf.
#: Atomic rows: sens.GHEZZI_ATOMIC (already transcribed there; not copied).
GHEZZI_CN = [
    (6706.548, 3.130, -1.359), (6706.567, 2.190, -1.650), (6706.657, 0.870, -3.001),
    (6706.733, 0.870, -1.807), (6706.844, 1.960, -2.775), (6706.863, 2.070, -1.882),
    (6707.205, 1.970, -1.222), (6707.282, 2.040, -1.333), (6707.371, 3.050, -0.522),
    (6707.457, 0.790, -3.055), (6707.470, 1.880, -1.451), (6707.545, 0.960, -1.548),
    (6707.595, 1.890, -1.851), (6707.645, 0.960, -2.460), (6707.807, 1.210, -1.853),
    (6707.848, 3.600, -2.417), (6707.899, 3.360, -3.110), (6707.930, 1.980, -1.651),
    (6707.980, 2.390, -2.027), (6708.026, 1.980, -2.031), (6708.147, 1.870, -1.434),
    (6708.375, 1.979, -1.097), (6708.499, 1.868, -1.423), (6708.635, 1.870, -1.584),
]
GHEZZI_SPAN = (6706.5, 6708.7)

#: CN Delta-v = ... ; molecular file stems in the Turbospectrum directory iSpec symlinks in
MOL_FILES = {"CN": "12C14N", "C2": "12C12C"}


# ---------------------------------------------------------------------------------------------
# capture
# ---------------------------------------------------------------------------------------------
def capture(instrument: str, holding: str) -> Path:
    """Run the production route once; pickle the Li 6707 `_fit_synth_flux` call verbatim."""
    import pipeline.abundances_derive as ad
    import pipeline.nearuv_synth as ns
    CAPTURE_DIR.mkdir(parents=True, exist_ok=True)
    dest = CAPTURE_DIR / f"{holding}.pkl"
    box: dict = {}
    _ctx_orig, _fit_orig = ns.build_solar_context, ad._fit_synth_flux

    def _ctx(*a, **k):
        c = _ctx_orig(*a, **k)
        box["chem"] = c["chem_elements"]
        return c

    def _fit(*args, **kw):
        res = _fit_orig(*args, **kw)
        names = _fit_orig.__code__.co_varnames[:_fit_orig.__code__.co_argcount]
        call = dict(zip(names, args)); call.update(kw)
        if call.get("element") == "Li" and call["wave_base"] * 10 <= LI_D2 <= call["wave_top"] * 10:
            with open(dest, "wb") as fh:
                pickle.dump({"call": call, "chem": box.get("chem"), "route_result": res,
                             "instrument": instrument, "holding": holding}, fh)
            print(f"  [capture] Li 6707 call -> {dest}  A={res.get('A_X')}", flush=True)
        return res

    ns.build_solar_context, ad._fit_synth_flux = _ctx, _fit
    out = Path(tempfile.mkdtemp(prefix="li_capture_", dir=CAPTURE_DIR))
    import derive_band_products as dbp
    sys.argv = ["derive_band_products.py"] + sens.route_argv(instrument, holding, out)
    dbp.main()
    if not dest.exists():
        raise SystemExit("the route never fitted Li 6707 -- nothing captured")
    return dest


# ---------------------------------------------------------------------------------------------
# analysis helpers
# ---------------------------------------------------------------------------------------------
class Bench:
    """The captured call, re-runnable with a different mixture / line list / molecules dir."""

    def __init__(self, holding: str):
        with open(CAPTURE_DIR / f"{holding}.pkl", "rb") as fh:
            cap = pickle.load(fh)
        self.cap, self.call, self.chem = cap, dict(cap["call"]), cap["chem"]
        # the route's scratch dir is gone once it exits; synthesis scratch only (never in a key)
        self.call["tmp_dir"] = tempfile.mkdtemp(prefix="ispec_li_blends_")
        from pipeline.cno_synthesis import _atom_codes
        self.sab0 = self.call["solar_abund"]
        self.codes = _atom_codes(PARTNERS + ("Li",), self.chem, self.sab0)
        self.field = self.sab0.dtype.names[1]
        self.base = {el: self.A(self.sab0, el) for el in PARTNERS}
        self._check_scale()

    def A(self, sab, el) -> float:
        row = sab["code"] == self.codes[el]
        assert row.sum() == 1, el
        return float(sab[self.field][row][0]) + SCALE

    def _check_scale(self):
        from pipeline.cno_synthesis import _solar_A
        ref = _solar_A(("Fe", "C", "N"), self.chem, self.sab0)
        for el, v in ref.items():
            assert abs(v - self.base[el]) < 1e-6, (el, v, self.base[el])

    def mixture(self, absolute: dict | None = None, offsets: dict | None = None):
        sab = self.sab0.copy()
        for el, a in (absolute or {}).items():
            sab[self.field][sab["code"] == self.codes[el]] = a - SCALE
        for el, d in (offsets or {}).items():
            sab[self.field][sab["code"] == self.codes[el]] += d
        return sab

    def fit(self, sab=None, linelist=None, a_range=(0.0, 2.0)) -> dict:
        from pipeline.abundances_derive import _fit_synth_flux
        kw = dict(self.call)
        if sab is not None:
            kw["solar_abund"] = sab
        if linelist is not None:
            kw["linelist"] = linelist
        r = _fit_synth_flux(**kw)
        n = int(r.get("n_pix") or 0)
        r["chi2"] = float(r["red_chi2"]) * max(n - 1, 1) if np.isfinite(r.get("red_chi2", np.nan)) else np.nan
        return r

    def synth(self, sw_nm, a_li, sab=None, linelist=None):
        from pipeline.abundances_derive import _synth_flux_at_abund
        c = self.call
        return _synth_flux_at_abund(
            sw_nm, c["atmosphere"], c["teff"], c["logg"], c["feh"], c["vturb"],
            linelist if linelist is not None else c["linelist"], c["isotopes"],
            sab if sab is not None else self.sab0, "Li", c["atom_code"], a_li,
            R=c["R"], macroturbulence=c["vmac"], vsini=c["vsini"],
            use_molecules=bool(c.get("use_molecules")), tmp_dir=c["tmp_dir"])


def ew_mA(sw_nm, flux, lo_A, hi_A) -> float:
    m = (sw_nm * 10 >= lo_A) & (sw_nm * 10 <= hi_A)
    return float(_trapz(1.0 - flux[m], sw_nm[m] * 10) * 1000.0)


def sun_table() -> dict:
    """Published Sun-table headlines (the site's generated feed: the published product, read)."""
    txt = SUN_TABLE.read_text()
    data = json.loads(txt[txt.index("{"): txt.rindex("}") + 1])
    out = {}
    for e in data["elements"]:
        p = e.get("primaryValue") or e.get("primary") or {}
        if e.get("status") == "Published" and p.get("value") is not None and e["ion"] == "I":
            out[e["symbol"]] = float(p["value"])
    return out


# --- line lists -------------------------------------------------------------------------------
def atomic_swap(ll, rows, span):
    """Replace every non-Li atomic row in `span` with `rows` [(el, ion, w, ep, gf)]."""
    inwin = (ll["wave_A"] >= span[0]) & (ll["wave_A"] <= span[1])
    drop = inwin & (ll["element"] != "Li 1") & (ll["molecule"] != "T")
    new = [sens._row_like(ll, el, ion, w, ep, g) for el, ion, w, ep, g in rows]
    out = np.concatenate([ll[~drop], np.array(new, dtype=ll.dtype)])
    return out[np.argsort(out["wave_A"], kind="stable")], int(drop.sum())


def melendez_atomic():
    rows = []
    for sp, w, ep, g in MELENDEZ:
        if sp in ("CN", "C2"):
            continue
        el, ion = sp.split()
        rows.append((el, int(ion), w, ep, g))
    return rows


def ghezzi_atomic():
    return [(el, ion, w, ep, g) for el, ion, w, ep, g, _ in sens.GHEZZI_ATOMIC]


def molecules_dir(tag: str, mol_rows: dict, span, drop_only=None) -> Path:
    """A private copy of iSpec's Turbospectrum molecules dir with every molecular row in `span`
    removed and `mol_rows` {stem: [(w, ep, gf)]} inserted (gu copied from the nearest removed or
    kept row of the same file -- not used by bsyn for a line with no damping constants)."""
    import ispec.synth.turbospectrum as ts
    src = Path(ts.__file__).resolve().parents[2] / "input/linelists/turbospectrum/molecules"
    dst = CAPTURE_DIR / f"molecules_{tag}"
    if dst.exists():
        shutil.rmtree(dst)
    dst.mkdir(parents=True)
    rx = re.compile(r"\s*(\d+\.\d+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s")
    nlo, nhi = span
    for f in src.iterdir():
        if not f.name.endswith(".bsyn"):
            continue
        m = re.match(r".*_(\d+)-(\d+)\.bsyn", f.name)
        if not (float(m.group(1)) * 10 <= nhi and float(m.group(2)) * 10 >= nlo):
            os.symlink(f, dst / f.name)
            continue
        stem = f.name.split("_")[0]
        if drop_only is not None and stem not in drop_only:
            os.symlink(f, dst / f.name)
            continue
        lines = f.read_text().splitlines()
        head, rest = lines[:2], lines[2:]
        hm = re.match(r"^('.*')\s+(\d+)\s+(\d+)\s*$", head[0])
        assert hm, head
        keep, gus = [], []
        for ln in rest:
            mm = rx.match(ln)
            w = float(mm.group(1))
            gus.append((w, float(mm.group(5))))
            if not (nlo <= w <= nhi):
                keep.append((w, ln))
        for w, ep, gf in mol_rows.get(stem, []):
            gu = min(gus, key=lambda t: abs(t[0] - w))[1]
            keep.append((w, f"  {w:9.3f} {ep:9.5f} {gf:6.3f}    0.000 {gu:6.1f}  1.00E+00 'X' 'X'   0.0    0.0"
                            f"  'X' 'X'   0.0    0.0  'lit-{tag}'"))
        keep.sort(key=lambda t: t[0])
        spec, ion = hm.group(1), hm.group(2)
        (dst / f.name).write_text("\n".join([f"{spec}    {ion}      {len(keep)}", head[1]]
                                            + [ln for _, ln in keep]) + "\n")
    return dst


class use_molecules_dir:
    """Point iSpec's Turbospectrum wrapper at a private molecules dir (it symlinks the dir into
    each run's tmp dir; we redirect that one symlink)."""

    def __init__(self, path: Path | None):
        self.path = path

    def __enter__(self):
        import ispec.synth.turbospectrum as ts
        self._orig = ts.os.symlink
        target = str(self.path) if self.path else None

        def _sym(src, dst, *a, **k):
            if target and str(src).rstrip("/").endswith("turbospectrum/molecules"):
                src = target
            return self._orig(src, dst, *a, **k)
        ts.os.symlink = _sym
        # pipeline.synth_cache keys on the `use_molecules` FLAG, not on the molecule files'
        # contents: a private molecules dir must get a private cache dir, or it is answered
        # with the production list's spectra (logged as an ORCH defect in li_campaign.md).
        self._cache_env = os.environ.get("CODEX_SYNTH_CACHE_DIR")
        if target:
            os.environ["CODEX_SYNTH_CACHE_DIR"] = str(Path(target).parent / f"cache_{Path(target).name}")
        return self

    def __exit__(self, *exc):
        import ispec.synth.turbospectrum as ts
        ts.os.symlink = self._orig
        if self._cache_env is None:
            os.environ.pop("CODEX_SYNTH_CACHE_DIR", None)
        else:
            os.environ["CODEX_SYNTH_CACHE_DIR"] = self._cache_env


# ---------------------------------------------------------------------------------------------
# legs
# ---------------------------------------------------------------------------------------------
def leg_baseline(b: Bench) -> dict:
    r = b.fit()
    route = b.cap["route_result"]
    assert abs(r["A_X"] - route["A_X"]) < 1e-3, f"refit {r['A_X']} != route {route['A_X']}"
    return {"A_Li": r["A_X"], "red_chi2": r["red_chi2"], "chi2": r["chi2"], "n_pix": r["n_pix"],
            "window_A": [b.call["wave_base"] * 10, b.call["wave_top"] * 10],
            "route_A_Li": route["A_X"], "mixture": "iSpec Asplund 2009",
            "partners_A09": {k: round(v, 3) for k, v in b.base.items()}}


def leg_partners(b: Bench) -> dict:
    pub = sun_table()
    use = {el: pub[el] for el in PARTNERS if el in pub}
    r = b.fit(b.mixture(absolute=use))
    each = {}
    for el, a in use.items():                       # one partner at a time: who moves Li
        r1 = b.fit(b.mixture(absolute={el: a}))
        each[el] = {"A_set": a, "A09": round(b.base[el], 3), "A_Li": r1["A_X"], "chi2": r1["chi2"]}
    return {"A_Li": r["A_X"], "red_chi2": r["red_chi2"], "chi2": r["chi2"], "one_at_a_time": each,
            "partners_set": use, "partners_left_at_A09": [el for el in PARTNERS if el not in use],
            "source": str(SUN_TABLE)}


def _local_quad_min(grid, kx, ky):
    """Minimum of a quadratic surface fitted to the 3x3 grid nodes around the lowest chi2
    (the whole grid would let far, non-quadratic nodes pull the minimum)."""
    xs = sorted({g[kx] for g in grid}); ys = sorted({g[ky] for g in grid})
    g0 = min(grid, key=lambda g: g["chi2"])
    ix, iy = xs.index(g0[kx]), ys.index(g0[ky])
    near = [g for g in grid if abs(xs.index(g[kx]) - ix) <= 1 and abs(ys.index(g[ky]) - iy) <= 1]
    X = np.array([[g[kx], g[ky]] for g in near]); Y = np.array([g["chi2"] for g in near])
    M = np.c_[np.ones(len(X)), X[:, 0], X[:, 1], X[:, 0] ** 2, X[:, 1] ** 2, X[:, 0] * X[:, 1]]
    if len(near) < 6:
        return np.array([g0[kx], g0[ky]])
    a, bx, cy, d, e, f = np.linalg.lstsq(M, Y, rcond=None)[0]
    H = np.array([[2 * d, f], [f, 2 * e]])
    if not np.all(np.linalg.eigvalsh(H) > 0):
        return np.array([g0[kx], g0[ky]])
    xm = np.linalg.solve(H, [-bx, -cy])
    lo, hi = X.min(axis=0), X.max(axis=0)
    return np.clip(xm, lo, hi)


def leg_caseB(b: Bench, step=0.05, fe0=(-0.10, 0.10), cno0=(-0.20, 0.20), max_edge=0.60) -> dict:
    """Harutyunyan Case B on our engine. The grid starts at d[Fe] +-0.10, dCNO +-0.20 (their
    ranges) and EXTENDS one step at a time on any side where the lowest chi2 sits on the edge,
    so the minimum is bracketed, never clipped. Repeated nodes come from the synthesis cache."""
    done = {}

    def node(dfe, dc):
        k = (round(dfe, 3), round(dc, 3))
        if k not in done:
            r = b.fit(b.mixture(offsets={"Fe": k[0], "C": k[1], "N": k[1], "O": k[1]}))
            done[k] = {"dFe": k[0], "dCNO": k[1], "A_Li": r["A_X"], "chi2": r["chi2"],
                       "status": r.get("status")}
            print(f"    caseB dFe={k[0]:+.2f} dCNO={k[1]:+.2f} A={r['A_X']:.3f} chi2={r['chi2']:.2f}", flush=True)
        return done[k]

    fe = list(np.round(np.arange(fe0[0], fe0[1] + 1e-9, step), 3))
    cno = list(np.round(np.arange(cno0[0], cno0[1] + 1e-9, step), 3))
    while True:
        for x in fe:
            for y in cno:
                node(x, y)
        g0 = min(done.values(), key=lambda g: g["chi2"])
        grew = False
        if g0["dFe"] == fe[0] and fe[0] > -max_edge:
            fe.insert(0, round(fe[0] - step, 3)); grew = True
        if g0["dFe"] == fe[-1] and fe[-1] < max_edge:
            fe.append(round(fe[-1] + step, 3)); grew = True
        if g0["dCNO"] == cno[0] and cno[0] > -max_edge:
            cno.insert(0, round(cno[0] - step, 3)); grew = True
        if g0["dCNO"] == cno[-1] and cno[-1] < max_edge:
            cno.append(round(cno[-1] + step, 3)); grew = True
        if not grew:
            break
    grid = sorted(done.values(), key=lambda g: (g["dFe"], g["dCNO"]))
    xmin = _local_quad_min(grid, "dFe", "dCNO")
    r = b.fit(b.mixture(offsets={"Fe": xmin[0], "C": xmin[1], "N": xmin[1], "O": xmin[1]}))

    def slope(key, other, at):
        rows = [g for g in grid if abs(g[other] - at) < 1e-9]
        rows = sorted(rows, key=lambda g: g[key])
        return float(np.polyfit([g[key] for g in rows], [g["A_Li"] for g in rows], 1)[0])
    g0 = min(grid, key=lambda g: g["chi2"])
    return {"best_dFe": round(float(xmin[0]), 3), "best_dCNO": round(float(xmin[1]), 3),
            "A_Li": r["A_X"], "red_chi2": r["red_chi2"], "chi2": r["chi2"],
            "grid_span": {"dFe": [fe[0], fe[-1]], "dCNO": [cno[0], cno[-1]]},
            "bracketed": not (g0["dFe"] in (fe[0], fe[-1]) or g0["dCNO"] in (cno[0], cno[-1])),
            "dA_Li_d_Fe_at_best_CNO_node": round(slope("dFe", "dCNO", g0["dCNO"]), 3),
            "dA_Li_d_CNO_at_best_Fe_node": round(slope("dCNO", "dFe", g0["dFe"]), 3),
            "best_partners_abs": {"Fe": round(b.base["Fe"] + xmin[0], 3),
                                  "C": round(b.base["C"] + xmin[1], 3),
                                  "N": round(b.base["N"] + xmin[1], 3),
                                  "O": round(b.base["O"] + xmin[1], 3)},
            "grid": grid}


def _local_parabola_min(rows):
    """Vertex of the parabola through the lowest node and its two neighbours."""
    rows = sorted(rows, key=lambda r: r["d"])
    k = int(np.argmin([r["chi2"] for r in rows]))
    k = min(max(k, 1), len(rows) - 2)
    xs = [rows[k + o]["d"] for o in (-1, 0, 1)]; ys = [rows[k + o]["chi2"] for o in (-1, 0, 1)]
    c = np.polyfit(xs, ys, 2)
    return float(np.clip(-c[1] / (2 * c[0]), xs[0], xs[-1])) if c[0] > 0 else xs[int(np.argmin(ys))]


def leg_caseC(b: Bench, caseB: dict, step=0.10, span=0.30, max_edge=1.0) -> dict:
    """Harutyunyan Case C: at the Case-B minimum, d[Si] and d[V] scanned (extended past any
    edge minimum), then Li refit with Fe, CNO, Si and V all at their minima."""
    off = {"Fe": caseB["best_dFe"], "C": caseB["best_dCNO"], "N": caseB["best_dCNO"], "O": caseB["best_dCNO"]}
    scans, best = {}, {}
    for el in ("Si", "V"):
        pts = {}

        def node(d):
            d = round(d, 3)
            if d not in pts:
                r = b.fit(b.mixture(offsets={**off, el: d}))
                pts[d] = {"d": d, "A_Li": r["A_X"], "chi2": r["chi2"]}
                print(f"    caseC d{el}={d:+.2f} A={r['A_X']:.3f} chi2={r['chi2']:.2f}", flush=True)
        for d in np.arange(-span, span + 1e-9, step):
            node(d)
        while True:
            lo, hi = min(pts), max(pts)
            dmin = min(pts.values(), key=lambda r: r["chi2"])["d"]
            if dmin == lo and lo > -max_edge:
                node(lo - step)
            elif dmin == hi and hi < max_edge:
                node(hi + step)
            else:
                break
        rows = sorted(pts.values(), key=lambda r: r["d"])
        best[el] = round(_local_parabola_min(rows), 3)
        scans[el] = rows
    r = b.fit(b.mixture(offsets={**off, **best}))
    return {"best_dSi": best["Si"], "best_dV": best["V"], "A_Li": r["A_X"], "red_chi2": r["red_chi2"],
            "chi2": r["chi2"],
            "best_partners_abs": {"Si": round(b.base["Si"] + best["Si"], 3), "V": round(b.base["V"] + best["V"], 3)},
            "scans": scans}


def leg_decompose(b: Bench, a_li: float, sab=None, linelist=None, tag="GES", mol_rows=None, span=None) -> dict:
    """Each partner's share of the fitted synthesis, by REMOVING ITS LINES (not its abundance).

    The [O I] 6300 + Ni partition removed Ni by -6 dex; that is clean for a minor element, but
    Fe and Si are electron donors and dropping them by 6 dex changes the H- continuum and with it
    every line (measured: removing Fe that way made the Li feature DEEPER). So atomic partners
    lose their line-list rows in the window, CN and C2 lose their Turbospectrum rows in the
    window (a private molecules dir), and Li alone is removed by abundance (it donates nothing).
    """
    lo, hi = b.call["wave_base"], b.call["wave_top"]
    sw = np.arange(lo, hi + 0.0001, 0.0002)
    ll = linelist if linelist is not None else b.call["linelist"]
    win = (lo * 10 - 1.0, hi * 10 + 1.0)
    feat = (6707.60, 6708.15)                    # 7Li D2..6Li D1 + wings: the fitted Li feature
    mol_rows = mol_rows or {}
    span = span or (0.0, 0.0)

    def ews(f):
        return ew_mA(sw, f, lo * 10, hi * 10), ew_mA(sw, f, *feat)

    base_dir = molecules_dir(f"{tag}_all", mol_rows, span) if mol_rows else None
    with use_molecules_dir(base_dir):
        full = b.synth(sw, a_li, sab, ll)
        no_li = b.synth(sw, a_li + REMOVED, sab, ll)
    tw, tf = ews(full)
    rows = {"total": {"ew_window_mA": round(tw, 3), "ew_feature_mA": round(tf, 3)},
            "Li": {"ew_window_mA": round(tw - ews(no_li)[0], 3), "ew_feature_mA": round(tf - ews(no_li)[1], 3)}}
    present = sorted({e.split()[0] for e in ll["element"][(ll["wave_A"] >= win[0]) & (ll["wave_A"] <= win[1])
                                                          & (ll["molecule"] != "T")]} - {"Li"})
    for el in present:
        keep = ~((ll["wave_A"] >= win[0]) & (ll["wave_A"] <= win[1]) & np.char.startswith(ll["element"].astype(str), el + " "))
        with use_molecules_dir(base_dir):
            f = b.synth(sw, a_li, sab, ll[keep])
        w_, f_ = ews(f)
        rows[el] = {"ew_window_mA": round(tw - w_, 3), "ew_feature_mA": round(tf - f_, 3)}
    for mol, stems in (("CN", ("12C14N", "13C14N")), ("C2", ("12C12C", "12C13C"))):
        # every row of these files in the window removed; the other molecules' list rows kept
        rows_wo = {k: v for k, v in mol_rows.items() if k not in stems}
        mdir = molecules_dir(f"{tag}_no{mol}", rows_wo, (win[0], win[1]) if not mol_rows else span,
                             drop_only=stems if not mol_rows else None)
        with use_molecules_dir(mdir):
            f = b.synth(sw, a_li, sab, ll)
        w_, f_ = ews(f)
        rows[mol] = {"ew_window_mA": round(tw - w_, 3), "ew_feature_mA": round(tf - f_, 3)}
    return {"list": tag, "A_Li": a_li, "feature_A": feat, "method": "line removal", "parts": rows}


def leg_lists(b: Bench) -> dict:
    ll = b.call["linelist"]
    out = {}
    g_ll, g_drop = atomic_swap(ll, ghezzi_atomic(), sens.GHEZZI_SPAN)
    m_ll, m_drop = atomic_swap(ll, melendez_atomic(), MELENDEZ_SPAN)
    g_mol = {"12C14N": GHEZZI_CN}
    m_mol = {"12C14N": [(w, ep, g) for s_, w, ep, g in MELENDEZ if s_ == "CN"],
             "12C12C": [(w, ep, g) for s_, w, ep, g in MELENDEZ if s_ == "C2"]}
    legs = [("ghezzi_atomic", g_ll, {}, None, g_drop),
            ("melendez_atomic", m_ll, {}, None, m_drop),
            ("ghezzi_full", g_ll, g_mol, GHEZZI_SPAN, g_drop),
            ("melendez_full", m_ll, m_mol, MELENDEZ_SPAN, m_drop)]
    for tag, lst, mol, span, ndrop in legs:
        mdir = molecules_dir(tag, mol, span) if mol else None
        with use_molecules_dir(mdir):
            r = b.fit(linelist=lst)
        dec = leg_decompose(b, r["A_X"], linelist=lst, tag=tag, mol_rows=mol, span=span)
        out[tag] = {"A_Li": r["A_X"], "red_chi2": r["red_chi2"], "chi2": r["chi2"],
                    "atomic_rows_replaced": ndrop,
                    "molecules": (f"every molecular row {span[0]}-{span[1]} A replaced by the list's CN/C2"
                                  if mol else "Turbospectrum (production)"),
                    "decompose": dec}
        print(f"    list {tag}: A={r['A_X']:.3f} chi2={r['chi2']:.2f}", flush=True)
    return out


LEGS = ("baseline", "partners", "caseB", "caseC", "decompose", "lists")


def analyse(holding: str, legs) -> dict:
    from pipeline import synth_cache
    synth_cache.install()          # the route's own cache: the baseline refit must reproduce it
    b = Bench(holding)
    OUT.mkdir(parents=True, exist_ok=True)
    dest = OUT / f"{holding}.json"
    res = json.loads(dest.read_text()) if dest.exists() else {}
    res.update({"holding": holding, "instrument": b.cap["instrument"], "script": Path(__file__).name,
                "measured_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())})
    t0 = time.time()
    runs = {"baseline": lambda: leg_baseline(b), "partners": lambda: leg_partners(b),
            "caseB": lambda: leg_caseB(b), "caseC": lambda: leg_caseC(b, res["caseB"]),
            "decompose": lambda: leg_decompose(b, res["baseline"]["A_Li"]),
            "lists": lambda: leg_lists(b)}
    for leg in LEGS:
        if leg in legs:
            res[leg] = runs[leg]()
            dest.write_text(json.dumps(res, indent=1, default=float))   # checkpoint per leg
    res["seconds"] = round(time.time() - t0, 1)
    dest.write_text(json.dumps(res, indent=1, default=float))
    print(f"  -> {dest}")
    return res


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=("capture", "analyse"))
    ap.add_argument("--holding", required=True)
    ap.add_argument("--instrument")
    ap.add_argument("--legs", default=",".join(LEGS))
    a = ap.parse_args()
    if a.mode == "capture":
        capture(a.instrument, a.holding)
    else:
        analyse(a.holding, a.legs.split(","))


if __name__ == "__main__":
    main()
