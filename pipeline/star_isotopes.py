"""Per-star isotope mix for the synthesis (RYA-740).

iSpec's isotope table is the TERRESTRIAL mix. That is an assertion about the star, not a
neutral default: for Li it says the Sun has 6Li/7Li = 0.082, while the solar photosphere
has destroyed its 6Li. A star that needs a different mix declares it in config/stars.yaml:

    isotope_fractions:
      Li: {6: 0.0, 7: 1.0}
    isotope_fractions_source: '<why, with a citation>'

Only the elements named there change; every other row stays iSpec's. The override is an
input of the run (run_matrix.input_fingerprints records it per element), so a changed mix
re-runs exactly the cells of the element it touches and nothing else.
"""
from __future__ import annotations

import hashlib
import json

import numpy as np

_FIELD = "relative_abundance_in_the_solar_system"


def overrides(star: str) -> dict:
    """{symbol: {mass_number: fraction}} declared for `star`; {} when none."""
    from config.constants import get_star_params
    p = get_star_params(star)
    raw = p.get("isotope_fractions") or {}
    if raw and not p.get("isotope_fractions_source"):
        raise ValueError(f"isotope_fractions for {star!r} carry no isotope_fractions_source")
    out = {}
    for sym, fr in raw.items():
        fr = {int(m): float(f) for m, f in fr.items()}
        if abs(sum(fr.values()) - 1.0) > 1e-9 or min(fr.values()) < 0.0:
            raise ValueError(f"isotope_fractions[{sym}] for {star!r} must be >= 0 and sum "
                             f"to 1, got {fr}")
        out[str(sym)] = fr
    return out


def apply(isotopes: np.ndarray, chem_elements: np.ndarray, star: str) -> np.ndarray:
    """A copy of iSpec's isotope table with `star`'s declared mixes set. Every isotope of a
    named element must be listed, so no row keeps a terrestrial fraction by omission."""
    ov = overrides(star)
    if not ov:
        return isotopes
    iso = isotopes.copy()
    for sym, fr in ov.items():
        code = _atomic_number(sym, chem_elements)
        rows = np.flatnonzero(iso["atomic_code"] == code)
        have = {int(iso["mass_number"][i]) for i in rows}
        if have != set(fr):
            raise ValueError(f"isotope_fractions[{sym}] for {star!r} names {sorted(fr)}; the "
                             f"isotope table has {sorted(have)}")
        for i in rows:
            iso[_FIELD][i] = fr[int(iso["mass_number"][i])]
        print(f"  [synth] isotope mix for {star}: {sym} "
              + ", ".join(f"{m}{sym} {f:g}" for m, f in sorted(fr.items()))
              + " (config/stars.yaml)")
    return iso


def fingerprint(star: str, element: str) -> str | None:
    """Digest of `star`'s declared mix for `element`; None when it has none."""
    fr = overrides(star).get(element)
    if fr is None:
        return None
    return hashlib.sha256(json.dumps(sorted(fr.items())).encode()).hexdigest()


def _atomic_number(sym: str, chem_elements: np.ndarray) -> int:
    m = chem_elements["symbol"] == sym
    if int(m.sum()) != 1:
        raise ValueError(f"{sym}: not found exactly once in the chemical-elements table")
    return int(chem_elements["atomic_num"][m][0])
