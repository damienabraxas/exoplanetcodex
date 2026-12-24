"""Does the absorption a fit measured belong to the line the product names? (RYA-730)

The synthesis fit scales one abundance A(X) for EVERY line of X in the window, and the detection
test (RYA-740) asks whether X is seen there at all. A line too weak to exist in the Sun therefore
returned the abundance of whichever other X line shared its window: Mn III lines at EP 20-24 eV,
~1e20 times too weak to see, were accepted at A(Mn) ~5.4 because Mn I absorbs beside them. For the
theoretical Mn II pool in VIS that was 118 of 143 accepted fits.

The test, on the fit's own window, line list and 1D-LTE model at the solar abundance:

    share = D(own) / (D(own) + D(others))

D(own) is the absorption of the lines like the one fitted -- same ion, same gf class (graded, or
theoretical) -- synthesised with the element's other lines removed; D(others) the reverse. Both are
measured against the same window with no line of the element. Ion balance, saturation and blending
are the synthesis's own. A graded line blended with another graded line of its ion passes: the
value rests on graded gf values either way.

Below half, most of the signal is someone else's and the value is not this line's. Half is the
meaning of "belongs to", not a cut tuned on a product. The fit is kept in the per-line file with
its share and left out of the aggregate.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OWN_SHARE_MIN = 0.5
STEP_A = 0.01
_ROMAN = {"1": "I", "2": "II", "3": "III", "4": "IV"}


def row_classes(linelist: np.ndarray, element: str, canonical=None) -> np.ndarray:
    """'' for a row of another element, else '<ion>|graded' or '<ion>|theoretical', by the
    canonical line the row is a component of (the gf step's clustering and tolerances)."""
    import pandas as pd
    from pipeline import gf_resolver as gr
    from pipeline.gf_grades import is_gf_graded
    if canonical is None:
        canonical = pd.read_csv(ROOT / "data" / "linelists" / "canonical_gf.csv", low_memory=False)
    el = np.char.strip(np.asarray(linelist["element"]).astype(str))
    out = np.zeros(len(linelist), dtype="U20")
    for sp in sorted({s for s in np.unique(el) if s.split()[0] == element and len(s.split()) == 2}):
        ion = _ROMAN.get(sp.split()[1], sp.split()[1])
        cg = canonical[canonical.species == f"{element} {ion}"]
        cg = cg[is_gf_graded(cg)] if len(cg) else cg
        gw = cg.wavelength_air_A.to_numpy(float)
        ge = cg.excitation_potential_eV.to_numpy(float)
        idx = np.flatnonzero(el == sp)
        w = np.asarray(linelist["wave_A"], float)[idx]
        e = np.asarray(linelist["lower_state_eV"], float)[idx]
        f = 10.0 ** np.asarray(linelist["loggf"], float)[idx]
        for cl in gr.cluster_physical_lines([0] * len(idx), w, e):
            cl = np.asarray(cl)
            c, ep = float((w[cl] * f[cl]).sum() / f[cl].sum()), float(e[cl].mean())
            good = bool(np.any((np.abs(gw - c) <= gr.WTOL) & (np.abs(ge - ep) <= gr.EPTOL)))
            out[idx[cl]] = f"{ion}|{'graded' if good else 'theoretical'}"
    return out


class Attribution:
    """The window test for one derive run: the line lists are split once, the syntheses go
    through `abundances_derive._synth_flux_at_abund` and so through its cache."""

    def __init__(self, ctx: dict, element: str, classes: np.ndarray | None = None):
        self.ctx, self.element = ctx, element
        self.ll = ctx["linelist"]
        self.cls = row_classes(self.ll, element) if classes is None else classes
        self._lists: dict = {}

    def class_of(self, wave_A: float, ep_eV: float) -> str:
        """The class of the list row at a fitted wavelength."""
        w = np.asarray(self.ll["wave_A"], float)
        near = np.flatnonzero((self.cls != "") & (np.abs(w - wave_A) <= 1.5e-3)
                              & (np.abs(np.asarray(self.ll["lower_state_eV"], float) - ep_eV) <= 0.02))
        got = {str(self.cls[i]) for i in near}
        return got.pop() if len(got) == 1 else ""

    def _list(self, kind: str, cls: str) -> np.ndarray:
        key = (kind, "" if kind == "none" else cls)
        if key not in self._lists:
            drop = {"none": self.cls != "", "own": (self.cls != "") & (self.cls != cls),
                    "others": self.cls == cls}[kind]
            self._lists[key] = self.ll[~drop]
        return self._lists[key]

    def share(self, wave_A: float, ep_eV: float, half_A: float, ion: str, tmp_dir: str,
              use_molecules: bool = False) -> float | None:
        """The share in [0, 1]; None when the row is not found or the element absorbs nothing."""
        cls = self.class_of(wave_A, ep_eV)
        if not cls or cls.split("|")[0] != ion:
            return None
        inside = np.abs(np.asarray(self.ll["wave_A"], float) - wave_A) <= half_A + 1.0
        if not np.any(inside & (self.cls != "") & (self.cls != cls)):
            return 1.0                     # no other line of the element near: nothing to share
        from pipeline import abundances_derive as ad
        from pipeline.synth_cache import CHUNK_STEP_A
        c = self.ctx
        x = np.arange(wave_A - half_A, wave_A + half_A + STEP_A / 2, STEP_A) / 10.0
        mol = {"use_molecules": True} if use_molecules else {}
        # the cache's abundance node nearest the solar value: one synthesis, not four
        trial = round(round(float(c["solar_A"]) / CHUNK_STEP_A) * CHUNK_STEP_A, 3)

        def flux(kind):
            return np.asarray(ad._synth_flux_at_abund(
                x, c["atmosphere"], c["teff"], c["logg"], c["feh"], c["vturb"],
                self._list(kind, cls), c["isotopes"], c["solar_abund"], self.element,
                int(c["atom_code"]), trial, R=float(c["resolving_power"]),
                macroturbulence=float(c["macroturbulence"]), vsini=float(c["vsini"]),
                tmp_dir=tmp_dir, **mol), float)
        none = flux("none")
        own = max(float(np.sum(none - flux("own"))), 0.0)
        oth = max(float(np.sum(none - flux("others"))), 0.0)
        return own / (own + oth) if own + oth > 0 else None


def rejection(share: float | None, element: str) -> str:
    """'' when the value may stand; else the reason it is left out of the aggregate."""
    if share is None or share >= OWN_SHARE_MIN:
        return ""
    return (f"NOT-THIS-LINE: this line and its class make {100 * share:.1f}% of the {element} "
            f"absorption in the fit window, so the value is another {element} line's (RYA-730). "
            f"Measured and retained; excluded from the aggregate only")
