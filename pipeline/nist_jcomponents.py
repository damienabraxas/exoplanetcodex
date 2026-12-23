"""RYA-734 -- a NIST-adopted canonical gf must be the TOTAL of every NIST component it stands for.

NIST ASD lists an unresolved fine-structure pair as separate transitions at one wavelength
and one lower level (K I 15163.07: 3d 2D5/2 -> 4f 2F7/2 at +0.630 AND -> 2F5/2 at -0.669).
The synthesis list carries one physical line there, and `gf_resolver.apply_to_synth_array`
shifts its components so their sum equals canonical. RYA-1268's NIST adoption matched each
NIST row to the canonical row on wavelength + lower level, took the FIRST, and marked the row
taken, so the second component was never added: canonical held one component as the total.
Measured 2026-12-16 against the local NIST caches: K I 13 rows (+0.02 to +0.05 dex), Na I 14,
Li I 3. K was corrected in RYA-734; finished elements are not re-run (Ryan,
2026-12-15), so the ORCH holds a REMAINING element's cell until its rows carry the total.

Matching is RYA-1268's own: wavelength within WTOL_A and lower EP within 0.02 eV, against the
same `data/linelists/primary_gf/nist_asd_<El>_<ion>_3000_25000.tsv` caches, graded classes only.
"""
from __future__ import annotations

from functools import lru_cache
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
PRIMARY = ROOT / "data" / "linelists" / "primary_gf"
CANONICAL_GF = ROOT / "data" / "linelists" / "canonical_gf.csv"
WTOL_A = 0.03          # = scripts/rya1268_adopt_lab_gf.py WTOL_A
EP_TOL_EV = 0.02       # = its lower-level tolerance
TOTAL_TOL_DEX = 0.005  # NIST prints 3 decimals; a pair's weaker member moves the total >= 0.02
SAME_LEVEL_EV = 0.0005  # NIST level energies to 1e-4 eV: one level, not a neighbouring one


def total_defects(canon, nist, tol_dex: float = TOTAL_TOL_DEX) -> list[dict]:
    """Rows of `canon` (NIST-adopted) whose log gf is not the log of the summed gf of the >= 2
    NIST components that match it. Pure: both arguments are DataFrames."""
    from pipeline.gf_grades import GRADED_NIST_CLASSES
    n = nist[nist.log_gf.notna() & nist.wavelength_A.notna()
             & nist.nist_grade.isin(GRADED_NIST_CLASSES)]
    out = []
    for r in canon.itertuples():
        if "nist_asd" not in str(r.adjudication_status):
            continue
        m = n[((n.wavelength_A - r.wavelength_air_A).abs() <= WTOL_A)
              & ((n.ei_eV - r.excitation_potential_eV).abs() <= EP_TOL_EV)]
        # J components of one line share the lower LEVEL exactly; two transitions from
        # neighbouring levels inside the EP tolerance (V II 3168.00: 5.4751 / 5.4803 eV) are
        # two lines that happen to coincide, not one line's components.
        if len(m) >= 2:
            e0 = m.ei_eV.iloc[(m.ei_eV - r.excitation_potential_eV).abs().argmin()]
            m = m[(m.ei_eV - e0).abs() <= SAME_LEVEL_EV]
        if len(m) < 2:
            continue
        total = float(np.log10((10.0 ** m.log_gf.astype(float)).sum()))
        if abs(total - float(r.log_gf)) > tol_dex:
            out.append({"wave_A": float(r.wavelength_air_A), "canonical": float(r.log_gf),
                        "nist_total": round(total, 3), "n_components": int(len(m))})
    return out


def _cache_for(symbol: str, ion: str) -> Path | None:
    roman = {"1": "I", "2": "II", "I": "I", "II": "II"}.get(str(ion), str(ion))
    for name in (f"nist_asd_{symbol}_{roman}_3000_25000.tsv", f"nist_asd_{symbol}{roman}_3000_25000.tsv"):
        if (PRIMARY / name).exists():
            return PRIMARY / name
    return None


@lru_cache(maxsize=None)
def _species_defects(symbol: str, ion: str) -> tuple:
    import pandas as pd
    cache = _cache_for(symbol, ion)
    if cache is None:
        return ()
    roman = {"1": "I", "2": "II"}.get(str(ion), str(ion))
    cg = pd.read_csv(CANONICAL_GF, low_memory=False,
                     usecols=["species", "wavelength_air_A", "excitation_potential_eV",
                              "log_gf", "adjudication_status"])
    cg = cg[cg.species.astype(str) == f"{symbol} {roman}"]
    waived = waived_waves(f"{symbol} {roman}")
    return tuple(tuple(sorted(d.items())) for d in total_defects(cg, pd.read_csv(cache, sep="\t"))
                 if not any(abs(d["wave_A"] - w) <= 0.01 for w in waived))


#: Ryan 2026-12-22 (RYA-740 Li): "no touchy elements already ran". A defect whose fix would
#: re-key finished elements' cells may be WAIVED, never silently: a row in
#: data/reference/gf_hold_releases.csv with release_source WAIVE_SOURCE and its reason. The
#: canonical gf stays as it is and the line is listed for the finished-element re-audit.
RELEASES = ROOT / "data" / "reference" / "gf_hold_releases.csv"
WAIVE_SOURCE = "nist_jcomponent_total_waived"


def waived_waves(species: str) -> tuple:
    import pandas as pd
    if not RELEASES.exists():
        return ()
    r = pd.read_csv(RELEASES)
    r = r[(r.release_source == WAIVE_SOURCE) & (r.species.astype(str) == species)]
    return tuple(float(w) for w in r.wavelength_air_A)


def defects_in_window(symbol: str, ion: str, lo_A: float, hi_A: float) -> list[dict]:
    """The species' total defects inside [lo_A, hi_A]."""
    return [dict(d) for d in _species_defects(symbol, ion) if lo_A <= dict(d)["wave_A"] <= hi_A]
