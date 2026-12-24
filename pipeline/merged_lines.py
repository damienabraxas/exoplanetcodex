"""A merged physical line and its components, from the list the fitter synthesises (RYA-730).

canonical_gf (and every per-line table keyed on it) holds a physical line at the gf-weighted
centroid of its components. The fitter reports the line at its strongest component, up to ~0.2 A
away. Everything that must tie the two together -- the per-line coverage gate, the NLTE
correction lookup -- does it here, by the gf step's own clustering and tolerances
(`gf_resolver.cluster_physical_lines`, WTOL, EPTOL), never by widening a wavelength window: a
fitted row belongs to a line only when it is one of that line's own components.
"""
from __future__ import annotations

import math
from functools import lru_cache
from pathlib import Path

#: a component wavelength as written in an artifact (0.001 A) against the list's
ROW_TOL_A = 1.1e-3
_ION = {"I": 1, "II": 2, "III": 3, "IV": 4}


def _base_list(species: str, w: float) -> Path | None:
    from config import synth_bands as sb
    from pipeline import element_overlay as eo
    try:
        gap = sb.gap_band_for(species.split()[0], w, w)
        base = Path(str(sb.GAP_BANDS[gap].linelist if gap else eo.base_list_for(w)))
    except (ValueError, ImportError):
        return None
    return base if base.exists() else None


@lru_cache(maxsize=None)
def clusters(base: Path, species: str) -> tuple:
    """((centroid_A, lower_eV, component wavelengths), ...) of one species in one list, with the
    element's overlay rows and its hyperfine components in place, as the loader merges them."""
    import numpy as np
    import pandas as pd
    from pipeline import element_overlay as eo, gf_resolver as gr, hfs_overlay
    from pipeline.nlte_label_sidecar import is_ges_list
    el, ion = species.split()
    want = f"{el} {_ION.get(ion, ion)}"
    cols = ["element", "wave_A", "lower_state_eV", "loggf", "lower_j", "upper_j"]
    parts = []
    for f in (base, eo.overlay_for(base)):
        if f.exists():
            d = pd.read_csv(f, sep="\t", low_memory=False, usecols=cols)
            parts.append(d[d.element.astype(str).str.strip() == want])
    d = pd.concat(parts, ignore_index=True)
    if d.empty:
        return ()
    if is_ges_list(base):
        h = hfs_overlay.read(el)
        h = h[h.element == want]
        for (_, w, ep, jl, ju), g in hfs_overlay._groups(h):
            hit = ((d.wave_A - w).abs() < hfs_overlay.WAVE_TOL_A) & \
                  ((d.lower_state_eV - ep).abs() < hfs_overlay.EP_TOL_EV) & \
                  ((d.lower_j - jl).abs() < .01) & ((d.upper_j - ju).abs() < .01)
            if hit.sum() != 1:
                continue
            new = g[["element", "wave_A", "lower_state_eV", "lower_j", "upper_j"]].assign(
                loggf=float(d.loggf[hit].iloc[0]) + np.log10(g.gf_fraction.to_numpy(float)))
            d = pd.concat([d[~hit], new], ignore_index=True)
    x, e = d.wave_A.to_numpy(float), d.lower_state_eV.to_numpy(float)
    f = 10.0 ** d.loggf.to_numpy(float)
    out = []
    for cl in gr.cluster_physical_lines([0] * len(d), x, e):
        cl = np.asarray(cl)
        out.append((float((x[cl] * f[cl]).sum() / f[cl].sum()), float(e[cl].mean()),
                    tuple(float(v) for v in x[cl[np.argsort(-f[cl], kind="stable")]])))
    return tuple(out)


def components(species: str, w: float, ep: float | None) -> list[float]:
    """The component wavelengths of the canonical line at `w` (lower level `ep`), strongest first,
    or []."""
    from pipeline import gf_resolver as gr
    base = _base_list(species, w)
    if base is None or ep is None or not math.isfinite(ep):
        return []
    hits = sorted((abs(c - w), comp) for c, e, comp in clusters(base, species)
                  if abs(c - w) <= gr.WTOL and abs(e - ep) <= gr.EPTOL)
    return list(hits[0][1]) if hits else []


def centroid_of(species: str, w: float, ep: float | None = None) -> float | None:
    """The centroid of the ONE merged line that has a component at `w` (and, when given, the lower
    level `ep`); None when no merged line does, or when more than one does."""
    from pipeline.gf_resolver import EPTOL
    base = _base_list(species, w)
    if base is None:
        return None
    hits = [c for c, e, comp in clusters(base, species)
            if any(abs(x - w) <= ROW_TOL_A for x in comp) and (ep is None or abs(e - ep) <= EPTOL)]
    return hits[0] if len(hits) == 1 else None
