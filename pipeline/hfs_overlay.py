"""Hyperfine components for GES-list lines that GES v6 carries unsplit (RYA-730).

VIS and red-optical cells synthesise from iSpec's GES v6 list, which lives in the engine
install. For Mn it resolves 17 of the graded optical lines into hyperfine components and
leaves the other ~40 as ONE component carrying the whole gf -- nine of the fourteen AGSS21 set
lines among them. An unsplit 55Mn line (I = 5/2) saturates too early, so the fit answers with
too much manganese, while the published budget says the splitting is modelled.

The components come from our own hfs-on VALD extract (measured A and B constants) and are
committed at `OVERLAY`, one row per component: the parent GES row it replaces, its wavelength,
and its fraction of the parent's gf (fractions sum to 1). `apply` swaps each parent for its
components when the list is loaded:

  * after `nlte_label_sidecar.apply_sidecar`, so each component inherits its parent's NLTE
    level labels (splitting moves a level by ~ueV: one level, one departure coefficient);
  * before `gf_resolver.apply_to_synth_array`, so the feature total is canonical_gf's and the
    component branching is untouched.

ELEMENT-SCOPED like the GES label sidecar: only a cell measuring this element sees the split
rows. Every other element's list, cache digest and fingerprint stay byte-identical. The cost is
that Mn blends inside another element's window stay unsplit there, as published.
"""
from __future__ import annotations

import hashlib
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OVERLAY = ROOT / "data" / "linelists" / "ges_v6_hfs_overlay" / "components.tsv"
COLUMNS = ["element", "parent_wave_A", "lower_state_eV", "lower_j", "upper_j",
           "wave_A", "gf_fraction", "source"]
WAVE_TOL_A = 5e-4
EP_TOL_EV = 5e-4


def read(element: str | None) -> pd.DataFrame:
    """The overlay rows of one element; empty when it has none (or no element is named)."""
    if element is None or not OVERLAY.exists():
        return pd.DataFrame(columns=COLUMNS)
    d = pd.read_csv(OVERLAY, sep="\t")
    return d[d.element.str.split().str[0] == element]


def _groups(d: pd.DataFrame):
    return d.groupby(["element", "parent_wave_A", "lower_state_eV", "lower_j", "upper_j"], sort=True)


def apply(linelist: np.ndarray, list_path, element: str | None) -> tuple[np.ndarray, int]:
    """(list with each parent replaced by its components, number of lines split).

    A parent matching no row, or more than one, raises: the overlay describes THIS list."""
    from pipeline.nlte_label_sidecar import is_ges_list
    d = read(element) if is_ges_list(list_path) else read(None)
    if d.empty:
        return linelist, 0
    el = np.char.strip(linelist["element"].astype(str))
    drop, add = [], []
    for (sp, w, ep, jl, ju), g in _groups(d):
        hit = np.flatnonzero((el == sp) & (np.abs(linelist["wave_A"] - w) < WAVE_TOL_A)
                             & (np.abs(linelist["lower_state_eV"] - ep) < EP_TOL_EV)
                             & (np.abs(linelist["lower_j"] - jl) < .01)
                             & (np.abs(linelist["upper_j"] - ju) < .01))
        if len(hit) != 1:
            raise ValueError(f"{OVERLAY.name}: {sp} {w} (EP {ep}) matches {len(hit)} rows of the list")
        frac = g.gf_fraction.to_numpy(float)
        if abs(frac.sum() - 1.0) > 1e-6 or frac.min() <= 0:
            raise ValueError(f"{OVERLAY.name}: {sp} {w}: gf fractions sum to {frac.sum():.8f}, not 1")
        rows = np.repeat(linelist[hit], len(g))
        rows["wave_A"] = g.wave_A.to_numpy(float)
        rows["wave_nm"] = g.wave_A.to_numpy(float) / 10.0
        rows["loggf"] = linelist["loggf"][hit[0]] + np.log10(frac)
        drop.append(hit[0])
        add.append(rows)
    out = np.concatenate([np.delete(linelist, drop)] + add)
    return out[np.argsort(out["wave_A"], kind="stable")], len(add)


def n_components(species: str, wave_A: float, ep_eV: float) -> int | None:
    """Components the overlay gives this line ('Mn I'), None when it does not touch it."""
    el, ion = species.split()
    d = read(el)
    d = d[(d.element == f"{el} {1 if ion == 'I' else 2}") & ((d.parent_wave_A - wave_A).abs() <= 0.02)
          & ((d.lower_state_eV - ep_eV).abs() <= 0.01)]
    return len(d) or None


def fingerprint(element: str, lo_A: float, hi_A: float) -> str | None:
    """Digest of the element's overlay rows in a window; None when it has none there."""
    d = read(element)
    d = d[d.parent_wave_A.between(lo_A, hi_A)]
    if d.empty:
        return None
    return hashlib.sha256(d.to_csv(index=False).encode()).hexdigest()
