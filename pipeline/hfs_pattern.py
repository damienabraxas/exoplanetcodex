"""Hyperfine pattern of one line from the A and B constants of its two levels (RYA-730).

Casimir's formula for the shifts and the 6-j symbol for the relative strengths. Used to CHECK
component lists against laboratory constants, independently of the list's own source."""
from __future__ import annotations

from fractions import Fraction
from math import factorial, sqrt

import numpy as np

C_MHZ_PER_CM1 = 29979.2458


def _tri(a, b, c):
    return (factorial(int(a + b - c)) * factorial(int(a - b + c)) * factorial(int(-a + b + c))
            / factorial(int(a + b + c + 1)))


def sixj(a, b, c, d, e, f) -> float:
    a, b, c, d, e, f = (Fraction(x).limit_denominator(2) for x in (a, b, c, d, e, f))
    for x, y, z in ((a, b, c), (a, e, f), (d, b, f), (d, e, c)):
        if z < abs(x - y) or z > x + y or (x + y + z).denominator != 1:
            return 0.0
    pre = sqrt(_tri(a, b, c) * _tri(a, e, f) * _tri(d, b, f) * _tri(d, e, c))
    lo = max(a + b + c, a + e + f, d + b + f, d + e + c)
    hi = min(a + b + d + e, b + c + e + f, a + c + d + f)
    s = 0.0
    for t in range(int(lo), int(hi) + 1):
        s += (-1) ** t * factorial(t + 1) / (
            factorial(int(t - a - b - c)) * factorial(int(t - a - e - f)) * factorial(int(t - d - b - f))
            * factorial(int(t - d - e - c)) * factorial(int(a + b + d + e - t))
            * factorial(int(b + c + e + f - t)) * factorial(int(a + c + d + f - t)))
    return pre * s


def level_shift_MHz(F, J, I, A, B=0.0) -> float:
    K = F * (F + 1) - J * (J + 1) - I * (I + 1)
    out = 0.5 * A * K
    if B and J >= 1 and I >= 1:
        out += B * (0.75 * K * (K + 1) - I * (I + 1) * J * (J + 1)) / (2 * I * (2 * I - 1) * J * (2 * J - 1))
    return out


def pattern(wave_A: float, jl, Al, Bl, ju, Au, Bu, I=2.5) -> tuple[np.ndarray, np.ndarray]:
    """(wavelengths, gf fractions) of the components, sorted in wavelength."""
    out = []
    for fl in np.arange(abs(jl - I), jl + I + 1):
        for fu in np.arange(abs(ju - I), ju + I + 1):
            s = (2 * fl + 1) * (2 * fu + 1) * sixj(jl, fl, I, fu, ju, 1) ** 2 / (2 * I + 1)
            if s <= 0:
                continue
            dv = level_shift_MHz(fu, ju, I, Au, Bu) - level_shift_MHz(fl, jl, I, Al, Bl)
            out.append((wave_A - dv / C_MHZ_PER_CM1 * wave_A ** 2 * 1e-8, s))
    w, s = np.array(sorted(out)).T
    return w, s


def width_mA(w, s) -> float:
    """rms width of the pattern in mA: the quantity that sets the desaturation."""
    m = np.sum(w * s) / np.sum(s)
    return float(np.sqrt(np.sum(s * (w - m) ** 2) / np.sum(s)) * 1000)
