"""Per-line synthesis cache under `abundances_derive._synth_flux_at_abund` (RYA-1232).

WHY. A synthesis-route fit calls the synthesis ~20 times per line, and the orchestrator
repeats that fit for every holding and every RYA-587 budget leg -- 9 passes x 13 holdings of
the same physics. What a line looks like at a trial abundance depends on the line, the model
and the broadening, NOT on which spectrum it is compared with. Measured on Asplund's 34 VIS
Fe I lines (HARPS, ts-lte): a warm pass (a continuum leg, or a second holding) needs 16 new
syntheses instead of ~970 and runs in ~55 s instead of ~600 s.

HOW, without changing the fit.
  * Each call is answered from abundance-grid NODES (STEP_A dex apart) synthesised on a fixed
    fine wavelength grid (FINE_NM) covering the caller's window, by 4-node cubic Lagrange
    interpolation in A, then linear interpolation onto the caller's pixels. The fitter, its
    bracket and its RYA-847 constraint metrics are untouched.
  * Nodes are synthesised with R = 0 -- rotation and macroturbulence applied, the
    instrumental Gaussian NOT -- and the caller's R is applied afterwards with iSpec's own
    `convolve_spectrum`, exactly the step `apply_post_fundamental_effects` runs LAST. So one
    node serves every instrument resolution: HARPS, Kitt Peak and IAG share it.
  * The key is a digest of EVERY other argument (atmosphere, model parameters, line list,
    abundances, NLTE departures, molecules, ...) plus the window: a changed input is a new
    key, never a stale answer. tmp_dir is excluded (a scratch path).

Synthesising on the fine grid instead of on the observed pixels is MORE accurate where the
pixels under-sample the line: on HARPS chi2r fell 3-8x on several lines and the per-line
abundances agree to a median 0.003 dex (max 0.05 on an under-resolved line).

CHUNK MODE (RYA-730), off unless `enable_chunks()` is called. An every-line pass fits thousands
of lines (Mn: ~9,000), so neighbours share syntheses too: a node covers a fixed CHUNK_NM block
(4.7 s of CPU for 60 A against 1.5 s for one 1.2 A window, measured), nodes are CHUNK_STEP_A
apart, and every window inside the block is cut from it. Decks whose departures depend on A(X)
are served as well: the fitter registers a provider (`set_departures`) and each node is
synthesised with its own departures. A trial below `a_floor` is the line-ABSENT spectrum
(measure_detection lowers A by 6 dex), one LTE node per block at A_ABSENT: with a millionth of
the opacity left the departures cannot matter.

Cache dir: $CODEX_SYNTH_CACHE_DIR, default data/cache/synth (gitignored). Disable with
CODEX_SYNTH_CACHE=0. Writes are atomic (temp + rename): worker processes share it safely.
"""
from __future__ import annotations

import hashlib
import inspect
import os
import pickle
import tempfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
STEP_A = 0.05            # dex between abundance nodes
FINE_NM = 0.0002         # 0.002 A synthesis grid
PAD_NM = 0.02            # grid margin beyond the caller's window
STATS = {"calls": 0, "synth": 0}
CHUNK_NM = 6.0           # chunk mode: block length
CHUNK_PAD_NM = 0.4       # chunk mode: margin each side, so a window at a block edge is served
CHUNK_STEP_A = 0.2       # chunk mode: dex between abundance nodes
A_ABSENT = -3.0          # chunk mode: the abundance of the line-absent node
_CHUNKS: dict = {}       # {"a_floor": A below which a trial means "absent"} when enabled
_DEPARTURES: dict = {}   # element -> (label, fn(A) -> iSpec tuple, axis_lo, axis_hi)
_MEM: dict = {}          # (key, node) -> flux, the blocks in use (chunk mode)
_MEM_MAX = 400
_KEYS: dict = {}         # the last window's (bounds, argument digest) -> its cache key
_ARR_DIGEST: dict = {}   # id(array) -> (array, digest): the line list is hashed once
#: per-process synthesis scratch dirs seen by the cache; removed at exit (RYA-1232: 2,039 of
#: them, 50 GB, filled the Mac's disk mid-run)
_SCRATCH: set = set()
_INSTALLED = False


def cache_dir() -> Path:
    d = Path(os.environ.get("CODEX_SYNTH_CACHE_DIR") or ROOT / "data" / "cache" / "synth")
    d.mkdir(parents=True, exist_ok=True)
    return d


def _digest(x, h=None):
    top = h is None
    h = h or hashlib.sha1()
    if isinstance(x, np.ndarray):
        if x.dtype.names:                     # structured (line list, atmosphere records)
            h.update(repr(x.dtype.descr).encode())
        else:
            h.update(str(x.dtype).encode())
        h.update(str(x.shape).encode())
        h.update(np.ascontiguousarray(x).tobytes())
    elif isinstance(x, (list, tuple)):
        h.update(b"[")
        for e in x:
            _digest(e, h)
        h.update(b"]")
    elif isinstance(x, dict):
        h.update(b"{")
        for k in sorted(x, key=str):
            h.update(str(k).encode())
            _digest(x[k], h)
        h.update(b"}")
    else:
        h.update(repr(x).encode())
    return h.hexdigest() if top else h


def enable_chunks(a_floor: float) -> None:
    _CHUNKS.clear()
    _CHUNKS["a_floor"] = float(a_floor)


def chunks_on() -> bool:
    return bool(_CHUNKS) and _INSTALLED


def set_departures(element: str, label: str | None = None, fn=None,
                   lo: float | None = None, hi: float | None = None) -> None:
    """The departures of the fit in progress, as a function of A."""
    if fn is None:
        _DEPARTURES.pop(element, None)
    else:
        _DEPARTURES[element] = (str(label), fn, float(lo), float(hi))


class ProviderDepartures(tuple):
    """Stands for "the registered provider's own departures at this trial" (RYA-730).

    The nodes carry their own departures, so the ones at the trial itself are never synthesised
    with; computing them only to compare a digest was 237 of the 380 s of a three-line Mn fit
    (5 s per call of the vendor interpolator). The fitter passes this marker instead, and only
    when `serves` says the cache will answer the call."""
    abundance_dependent = True


def serves(element: str) -> bool:
    """True when a trial of `element` is answered from the registered provider's nodes."""
    return _INSTALLED and element in _DEPARTURES


def departures_label(provider: str, deck_key: str, tup) -> str:
    """Identity of a deck for the cache key: its name plus the digest of one node's content."""
    return f"{provider}:{deck_key}:{_digest(_plain(tup))}"


def _plain(tup) -> tuple:
    return tuple(np.asarray(x) if isinstance(x, np.ndarray) else x for x in tup)


def chunk_bounds(w_lo: float, w_hi: float) -> tuple[float, float] | None:
    """The padded block (nm) that holds a window, or None when no block does."""
    k = int(np.floor(0.5 * (w_lo + w_hi) / CHUNK_NM + 1e-9))
    lo, hi = k * CHUNK_NM - CHUNK_PAD_NM, (k + 1) * CHUNK_NM + CHUNK_PAD_NM
    return (round(lo, 4), round(hi, 4)) if (w_lo - PAD_NM >= lo + 0.05
                                            and w_hi + PAD_NM <= hi - 0.05) else None


def chunk_nodes(trial: float, lo: float | None = None, hi: float | None = None) -> list[float]:
    """The four abundance nodes nearest `trial`; inside a deck axis [lo, hi] when it has one
    (whose ends are nodes themselves, so no departure is ever extrapolated)."""
    i = int(np.floor(trial / CHUNK_STEP_A + 1e-9))
    grid = [round((i + j) * CHUNK_STEP_A, 3) for j in range(-4, 6)]
    if lo is not None:
        grid = sorted({g for g in grid if lo <= g <= hi} | {round(lo, 3), round(hi, 3)})
    grid = sorted(grid)
    j = min(max(int(np.searchsorted(grid, trial, side="right")) - 2, 0), max(len(grid) - 4, 0))
    return grid[j:j + 4]


def _kw_digest(kw: dict) -> str:
    """`_digest(kw)` with the big arrays (line list) hashed once per process, not per call."""
    out = {}
    for k, v in kw.items():
        if isinstance(v, np.ndarray) and v.nbytes > 1_000_000:
            hit = _ARR_DIGEST.get(id(v))
            if hit is None or hit[0] is not v:
                hit = _ARR_DIGEST[id(v)] = (v, _digest(v))
            v = hit[1]
        out[k] = v
    return _digest(out)


def _lagrange(trial: float, nodes: list[float], fluxes: list) -> np.ndarray:
    out = np.zeros(np.asarray(fluxes[0]).size)
    for j, (aj, fj) in enumerate(zip(nodes, fluxes)):
        lj = 1.0
        for m, am in enumerate(nodes):
            if m != j:
                lj *= (trial - am) / (aj - am)
        out += lj * np.asarray(fj, float)
    return out


def _fine_grid(w):
    lo = np.floor((w.min() - PAD_NM) / 0.01) * 0.01
    hi = np.ceil((w.max() + PAD_NM) / 0.01) * 0.01
    return lo, hi, np.arange(lo, hi + FINE_NM / 2, FINE_NM)


def axis_nodes(trial: float, lo: float, hi: float) -> list[float]:
    """The four STEP_A nodes nearest `trial` inside the deck's axis (its ends are nodes)."""
    i = int(np.floor(trial / STEP_A + 1e-9))
    grid = sorted({g for g in (round((i + j) * STEP_A, 3) for j in range(-4, 6)) if lo <= g <= hi}
                  | {round(lo, 3), round(hi, 3)})
    j = min(max(int(np.searchsorted(grid, trial, side="right")) - 2, 0), max(len(grid) - 4, 0))
    return grid[j:j + 4]


def _axis_flux(orig, w, trial, kw, extra):
    """(fine grid, flux before the instrumental Gaussian) for a deck whose departures depend on
    A(X) (RYA-730).

    🔴 These calls used to go to `orig` on the caller's own pixels, with no margin: the first and
    last pixel of every window came back as flux 0 and the broadening smeared them inwards. The
    fake pixels are the same at every trial A, so the fitted value hardly moves, but chi2 rose
    5-80x and the error priced from the fit with it (every element but Fe, whose deck has one
    A(X) and took the padded path).

    With the fitter's provider registered (`set_departures`) each node carries its own departures
    and is shared like an LTE node. Without it, one padded synthesis at the trial itself."""
    kw = dict(kw)
    nd = kw.pop("nlte_departures")
    lo, hi, fine = _fine_grid(w)
    el = next(iter(nd))
    dep = _DEPARTURES.get(el) if len(nd) == 1 else None
    if isinstance(nd[el], ProviderDepartures):
        if dep is None or not dep[2] <= trial <= dep[3]:
            raise RuntimeError(f"no registered departures for {el} at A = {trial:.3f}")
    elif dep is not None and not (dep[2] <= trial <= dep[3]
                                  and _digest(_plain(dep[1](trial))) == _digest(_plain(nd[el]))):
        dep = None                       # not the departures this call passed
    if dep is None:
        STATS["synth"] += 1
        return fine, orig(fine, trial_A=trial, R=0, nlte_departures=nd, **kw, **extra)
    key = _kw_digest(dict(kw, _window=[round(float(lo), 4), round(float(hi), 4), FINE_NM],
                          _departures=dep[0], _mode="axis-1"))

    def node(a_):
        f = cache_dir() / f"{key}_{a_:+.3f}.pkl"
        if f.exists():
            with f.open("rb") as fh:
                return pickle.load(fh)
        flux = orig(fine, trial_A=float(a_), R=0, nlte_departures={el: dep[1](float(a_))},
                    **kw, **extra)
        STATS["synth"] += 1
        if flux is None:
            return None
        fd, tp = tempfile.mkstemp(dir=cache_dir(), suffix=".tmp")
        with os.fdopen(fd, "wb") as fh:
            pickle.dump(flux, fh)
        os.replace(tp, f)
        return flux

    nodes = axis_nodes(trial, dep[2], dep[3])
    fl = [node(a_) for a_ in nodes]
    return fine, (None if any(f is None for f in fl) else _lagrange(trial, nodes, fl))


def _chunk_flux(orig, w, trial, kw, extra):
    """Flux on `w` (before the instrumental Gaussian) from block nodes: (fine grid, flux),
    or None when no block holds the window."""
    b = chunk_bounds(float(w.min()), float(w.max()))
    if b is None:
        return None
    lo, hi = b
    grid = np.arange(lo, hi + FINE_NM / 2, FINE_NM)
    kw = dict(kw)
    # A call that passes no departures is an LTE call even while an NLTE fit is in progress: the
    # continuum reference is synthesised in LTE on its own atmosphere, whose layers the deck's
    # departures do not match (bsyn: ndepth 56, ntau 72).
    nd_passed = kw.pop("nlte_departures", None)
    el = kw["element"]
    dep = _DEPARTURES.get(el) if nd_passed else None
    absent = trial < _CHUNKS["a_floor"]
    label = None if (dep is None or absent) else dep[0]
    key = _kw_digest(dict(kw, _block=[lo, hi, FINE_NM], _departures=label, _mode="chunk-1"))

    def node(a_):
        if (key, a_) in _MEM:
            return _MEM[(key, a_)]
        f = cache_dir() / f"{key}_{a_:+.3f}.npy"
        if f.exists():
            flux = np.load(f)
        else:
            nd = None if label is None else {el: dep[1](float(a_))}
            flux = orig(grid, trial_A=float(a_), R=0, nlte_departures=nd, **kw, **extra)
            STATS["synth"] += 1
            if flux is None:
                return None
            flux = np.asarray(flux, np.float64)
            fd, tp = tempfile.mkstemp(dir=cache_dir(), suffix=".tmp")
            with os.fdopen(fd, "wb") as fh:
                np.save(fh, flux)
            os.replace(tp, f)
        if len(_MEM) >= _MEM_MAX:
            _MEM.pop(next(iter(_MEM)))
        _MEM[(key, a_)] = flux
        return flux

    nodes = [A_ABSENT] if absent else (
        chunk_nodes(trial) if label is None else chunk_nodes(trial, dep[2], dep[3]))
    if round(trial, 3) in nodes and abs(trial - round(trial, 3)) < 1e-9:
        nodes = [round(trial, 3)]       # ON a node the other three carry weight exactly 0
    i0 = max(int((w.min() - PAD_NM - lo) / FINE_NM), 0)
    i1 = min(int((w.max() + PAD_NM - lo) / FINE_NM) + 2, grid.size)
    fl = [node(a_) for a_ in nodes]
    if any(f is None for f in fl):
        return None
    return grid[i0:i1], _lagrange(trial, nodes, [f[i0:i1] for f in fl])


def install() -> bool:
    """Wrap `abundances_derive._synth_flux_at_abund` once per process. Returns True when on."""
    global _INSTALLED
    if _INSTALLED:
        return True
    # the live MPIA query gets its own disk cache + retry (pipeline/mpia_cache.py) -- installed
    # here because this is the one hook the fitter calls at start-up
    try:
        from pipeline import mpia_cache as _mc
        _mc.install()
    except Exception as exc:                                     # noqa: BLE001
        print(f"WARNING: MPIA cache not installed: {type(exc).__name__}: {exc}")
    if os.environ.get("CODEX_SYNTH_CACHE", "1") == "0":
        return False
    import pipeline.abundances_derive as AD
    orig = AD._synth_flux_at_abund
    sig = inspect.signature(orig)
    from ispec.spectrum import convolve_spectrum, create_spectrum_structure

    def cached(*a, **k):
        STATS["calls"] += 1
        b = sig.bind(*a, **k)
        b.apply_defaults()
        kw = dict(b.arguments)
        w = np.asarray(kw.pop("waveobs_nm"), float)
        trial = float(kw.pop("trial_A"))
        R = kw.pop("R")
        tmp = kw.pop("tmp_dir", None)
        if tmp:
            _SCRATCH.add(str(tmp))
        # NLTE departures (Gerber decks): the tuple carries the trial abundance as a STAMP
        # that bsyn checks against the synthesis abundance (gerber_nlte.coefficients). For a
        # deck with ONE A(X) node (Fe) the coefficients are node-fixed, so the stamp is
        # restamped per grid node and the key ignores it. A deck WITH an abundance axis has
        # coefficients that depend on A: `_axis_flux` gives every node its own.
        nd = kw.get("nlte_departures")
        if _CHUNKS and (not nd or set(nd) <= set(_DEPARTURES)):
            hit = _chunk_flux(orig, w, trial, kw, {"tmp_dir": tmp} if tmp is not None else {})
            if hit is not None:
                fine, out = hit
                if R is not None and R > 0:
                    out = convolve_spectrum(create_spectrum_structure(fine, out), R,
                                            from_resolution=None, frame=None)["flux"]
                return np.interp(w, fine, out)
        if nd:
            from pipeline import gerber_nlte as _gn
            # RYA-1371: a provider whose tuple declares abundance dependence (OpenMULTI3D)
            # is answered by the tuple itself -- never by the Gerber registry keyed on the
            # element, which would call an OpenMULTI3D Fe deck node-fixed and raise on O.
            if any(getattr(t, "abundance_dependent", False) or _gn.has_abundance_axis(el)
                   for el, t in nd.items()):
                fine, out = _axis_flux(orig, w, trial, kw, {"tmp_dir": tmp} if tmp is not None else {})
                if out is None:
                    return None
                if R is not None and R > 0:
                    out = convolve_spectrum(create_spectrum_structure(fine, out), R,
                                            from_resolution=None, frame=None)["flux"]
                return np.interp(w, fine, out)
            kw["nlte_departures"] = {el: tuple(t[:5]) + (None,) + tuple(t[6:]) for el, t in nd.items()}
        lo, hi, fine = _fine_grid(w)
        # the key hashes the whole line list; a fit asks for the same window ~25 times
        short = (float(lo), float(hi), _kw_digest(kw))
        key = _KEYS.get(short)
        if key is None:
            _KEYS.clear()
            key = _KEYS[short] = _digest([round(float(lo), 4), round(float(hi), 4), FINE_NM, kw])
        d = cache_dir()

        def node(a_):
            f = d / f"{key}_{a_:+.3f}.pkl"
            if f.exists():
                with f.open("rb") as fh:
                    return pickle.load(fh)
            extra = {"tmp_dir": tmp} if tmp is not None else {}
            kw_ = dict(kw)
            if kw_.get("nlte_departures"):
                kw_["nlte_departures"] = {el: tuple(t[:5]) + (float(a_),) + tuple(t[6:])
                                          for el, t in kw_["nlte_departures"].items()}
            flux = orig(fine, trial_A=float(a_), R=0, **kw_, **extra)
            STATS["synth"] += 1
            fd, tp = tempfile.mkstemp(dir=d, suffix=".tmp")
            with os.fdopen(fd, "wb") as fh:
                pickle.dump(flux, fh)
            os.replace(tp, f)
            return flux

        i = int(np.floor(trial / STEP_A))
        nodes = [round((i + j) * STEP_A, 3) for j in (-1, 0, 1, 2)]
        fl = [node(a_) for a_ in nodes]
        if any(f is None for f in fl):
            return None
        out = _lagrange(trial, nodes, fl)
        if R is not None and R > 0:
            # iSpec's own last broadening step (synth/effects.apply_post_fundamental_effects)
            out = convolve_spectrum(create_spectrum_structure(fine, out), R,
                                    from_resolution=None, frame=None)["flux"]
        return np.interp(w, fine, out)

    AD._synth_flux_at_abund = cached
    import atexit
    import shutil

    def _bye():
        for t in _SCRATCH:
            shutil.rmtree(t, ignore_errors=True)
        print(f"synth_cache: calls={STATS['calls']} new_syntheses={STATS['synth']} "
              f"dir={cache_dir()}", flush=True)
    atexit.register(_bye)
    _INSTALLED = True
    return True
