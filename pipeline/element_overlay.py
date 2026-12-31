"""Element-scoped overlay lists: lines one element adds to a synthesis list without touching it.

RYA-734 (Ryan 2026-12-22: every line, every band). NIST ASD holds K I and Li I transitions
that no synthesis list carries (K I 11019.85/11022.65 AA, 12579.97/12609.74 AA, 4641.88 AAA;
Li I 3232.66, 4971.66, ...). The VIS/red-optical list is iSpec's GES v6 file, OUTSIDE the
repo, so it cannot be appended to; and appending to a shared repo list (the RYA-728 route)
puts the line in every other element's synthesis too, which is what the clash guard exists
to stop.

An overlay is a repo-owned iSpec atomic list beside each base list,
``data/linelists/element_overlays/<base list dir>/atomic_lines.tsv``, merged at load ONLY
for the element being fitted (`_load_synth_resources(nlte_label_element=...)`). Every other
element's synthesis is bit-identical by construction, so no clash can arise and no finished
cell's identity moves; the overlay rows of THIS element are part of its cells' identity
(`run_matrix.input_fingerprints`, kind "element_overlay").
"""
from __future__ import annotations

import hashlib
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OVERLAY_ROOT = ROOT / "data" / "linelists" / "element_overlays"
GES_DIR = "GESv6_atom_hfs_iso.420_920nm"
#: canonical_gf adjudication_status prefix of a row whose line lives only in an overlay.
OVERLAY_STATUS = "element_overlay"


def overlay_for(base_list) -> Path:
    """The overlay file for a base list (it need not exist)."""
    return OVERLAY_ROOT / Path(str(base_list)).parent.name / "atomic_lines.tsv"


def base_list_for(w: float, element: str | None = None) -> Path:
    """The synthesis list a line at `w` A is synthesised from (same routing as the bands).
    `element`: a gap band this element is declared in owns its wavelengths (RYA-1268: a violet
    Na line added to the GES overlay would never be read, its cells synthesise from the gap list)."""
    from config.synth_bands import GAP_BANDS, GAP_SPECS, SYNTH_BANDS
    for n, g in GAP_BANDS.items():
        if element and element in GAP_SPECS[n]["elements"] and g.lo_A <= w < g.hi_A:
            return g.linelist
    b = next((b for b in SYNTH_BANDS.values() if b.lo_A <= w < b.hi_A), None)
    if b is None:
        raise ValueError(f"{w:.3f} A lies in no synthesis band")
    return b.linelist


def _symbol(e) -> str:
    return str(e).strip().split()[0]


def read(path, dtype) -> np.ndarray:
    """An overlay as a structured array of `dtype` (the base list's own iSpec dtype; the files
    share iSpec's 43 columns). Not `ispec.read_atomic_linelist`: on a ONE-line file numpy's
    genfromtxt returns a 0-d array and iSpec's `len(linelist)` raises -- and an overlay of one
    line is ordinary (K I 3034.92 is the only near-UV addition)."""
    import pandas as pd
    d = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    missing = [n for n in dtype.names if n not in d.columns]
    if missing:
        raise ValueError(f"{path}: overlay lacks iSpec columns {missing[:5]}")
    out = np.zeros(len(d), dtype=dtype)
    for n in dtype.names:
        out[n] = d[n].str.strip().values if dtype[n].kind in "US" else d[n].astype(dtype[n]).values
    return out


def write(arr: np.ndarray, path) -> None:
    """iSpec's own writer, then a read-back through `read` (rows and wavelengths must match)."""
    from pipeline import nearuv_linelist as nl
    nl._ensure_ispec_on_path()
    import ispec
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    ispec.write_atomic_linelist(arr, linelist_filename=str(path))
    back = read(path, arr.dtype)
    if len(back) != len(arr) or not np.allclose(back["wave_A"], arr["wave_A"], atol=1e-3):
        raise RuntimeError(f"{path}: overlay did not round-trip ({len(back)} of {len(arr)} rows)")


def is_overlay(path) -> bool:
    try:
        Path(path).resolve().relative_to(OVERLAY_ROOT.resolve())
        return True
    except ValueError:
        return False


def merge(linelist: np.ndarray, base_list, element: str | None) -> tuple[np.ndarray, int]:
    """`linelist` plus the overlay rows of `element` for this base list (sorted by wavelength).
    No element, no overlay file or no row of this element: the list comes back unchanged."""
    if not element or base_list is None:
        return linelist, 0
    ov = overlay_for(base_list)
    if not ov.exists():
        return linelist, 0
    add = read(ov, linelist.dtype)
    add = add[[_symbol(e) == element for e in add["element"]]]
    if not len(add):
        return linelist, 0
    merged = np.concatenate([linelist, add.astype(linelist.dtype)])
    return merged[np.argsort(merged["wave_A"], kind="stable")], int(len(add))


def rows(element: str, lo: float, hi: float) -> list[tuple[Path, list[str]]]:
    """(overlay file, its text rows of `element` within [lo, hi]) for every overlay with any."""
    import pandas as pd
    out = []
    for f in sorted(OVERLAY_ROOT.glob("*/atomic_lines.tsv")):
        d = pd.read_csv(f, sep="\t", dtype=str, keep_default_na=False)
        w = pd.to_numeric(d.wave_A, errors="coerce")
        sub = d[(d.element.str.strip().str.split().str[0] == element) & (w >= lo) & (w <= hi)]
        if len(sub):
            out.append((f, sorted(sub.to_csv(index=False, header=False).splitlines())))
    return out


def fingerprints(element: str, lo: float, hi: float) -> list[dict]:
    """Identity rows for a cell: only when the element HAS overlay rows in the window, so every
    cell of every other element (and of this one elsewhere) keeps its inputs_hash."""
    return [{"kind": "element_overlay",
             "name": f"data/linelists/element_overlays/{f.parent.name}[{lo:.0f}-{hi:.0f}]",
             "digest": hashlib.sha256("\n".join(r).encode()).hexdigest()}
            for f, r in rows(element, lo, hi)]


_HOLDS: dict = {}


def holds(species: str, w: float, tol_A: float = 0.02) -> str | None:
    """The overlay file carrying `species` at `w`, if any."""
    import pandas as pd
    el, ion = species.split()
    tag = f"{el} { {'I': 1, 'II': 2, 'III': 3, 'IV': 4}.get(ion, 0)}"
    for f in sorted(OVERLAY_ROOT.glob("*/atomic_lines.tsv")):
        key = (str(f), f.stat().st_mtime_ns, tag)
        if key not in _HOLDS:
            d = pd.read_csv(f, sep="\t", usecols=["element", "wave_A"])
            _HOLDS[key] = d.wave_A[d.element.str.strip() == tag].to_numpy(float)
        if (np.abs(_HOLDS[key] - w) < tol_A).any():
            return str(f.relative_to(ROOT))
    return None
