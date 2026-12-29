"""Per-band analytical policy, enforced at intake — RYA-713 / RYA-306 (arm axis).

Ryan, 2026-08-09: *"we should have a check on intake maybe. Check instrument and check
band. UV gets treated different than Vis or IR due to crowding. IR has more errors,
telluric lines etc. That way the products are filtered differently. Not tuned, but a
different scientific and analytical approach for each band."*

WHAT THIS IS
------------
A declared policy saying, for each wavelength regime, WHICH analytical approach is
physically valid there and WHY — resolved when a measurement is requested, and fail-loud
when the requested approach is one the regime cannot support.

This is the `arm` axis RYA-306's method matrix was missing. That matrix keys method on
`(star × element × ion)`; the regime is an independent axis, because the failure modes are
local in WAVELENGTH as well as in stellar parameters.

WHY THIS IS NOT TUNING
----------------------
Tuning means choosing a treatment because of the answer it produces. Every field below is
keyed on **observable properties of the regime** — line density, median line separation,
how close the continuum gets to unity, whether the terrestrial atmosphere contributes —
all of which are measurable without knowing any abundance, and all of which were measured
before this file was written (see MEASURED, below).

Two structural guards keep it that way:

* `BandPolicy` has **no field for an abundance, a target, a reference value or a
  tolerance**. It cannot express "use method X to get answer Y" because there is nowhere
  to put Y.
* `assert_not_tuned()` re-checks that at import.

The policy may be revised, but only by re-measuring the regime properties and recording
what changed — never by observing that a different method gives a nicer number.

MEASURED (Kitt Peak solar atlas + our line inventory, 2026-08-09)
-----------------------------------------------------------------
    band           lines/A   median gap   continuum p95   continuum median
    near-UV          4.62       0.146 A       0.916            0.607
    VIS              1.87       0.277 A       0.963            0.811
    red-optical      0.34       1.872 A       0.997            0.991
    NIR              0.14       3.989 A       0.956            0.862

Two facts in that table drive almost everything here:

1. **The near-UV median line gap (0.146 A) is smaller than a strong line's own wings.**
   There is no interval that contains one line's profile and excludes its neighbours.
   Interval-integrated equivalent width is therefore not merely inaccurate in the near-UV,
   it is undefined — the quantity it measures is blended absorption, not a line's EW.

2. **The near-UV continuum median is 0.607.** Line blanketing means the true continuum is
   never observed; only a pseudo-continuum is available. Any abundance derived there
   inherits that as a systematic and must say so.

The red-optical is the opposite regime — 1.87 A median gap, continuum within 0.3% of unity
— which is why a method can look healthy there while being broken. That is the frontier
trap the optical control exists to catch.
"""
from __future__ import annotations

from dataclasses import dataclass, field, fields

from config.synth_bands import SYNTH_BANDS as _SB

#: RYA-1233. The contiguous optical/NIR regime EDGES are config/synth_bands.yaml's --
#: the table every product is named by. This file used to carry its own copies
#: (near-UV|VIS at 3800 vs 3780, red-optical|NIR at 10000 vs 9199), and the two tables
#: disagreeing BLOCKED every IAG / Kurucz-2005 NIR cell: a 9199-10650 A window was "NIR"
#: by name and "red-optical" by policy, so it would have run under the wrong regime's
#: rules. One edge, one home. H and K keep their own entries (they already agree), and
#: NIR keeps 24000 as the fallback ceiling past the named bands.
_E_NUV_VIS = _SB["VIS"].lo_A
_E_VIS_RED = _SB["red-optical"].lo_A
_E_RED_NIR = _SB["NIR"].lo_A


@dataclass(frozen=True)
class BandPolicy:
    """How one wavelength regime must be analysed, and the physics that requires it."""
    name: str
    lo_A: float
    hi_A: float

    # Measured regime properties -- the ONLY basis for the rules below.
    lines_per_A: float
    median_gap_A: float
    continuum_p95: float
    continuum_median: float

    # The rules, each with the property that forces it.
    permitted_methods: tuple[str, ...]
    forbidden_methods: tuple[str, ...]
    continuum_treatment: str
    telluric_required: bool
    justification: str
    systematic_floor_note: str


# Methods this project can apply. Interval integration is listed because it must be
# nameable in order to be forbidden.
METHODS = ("profile-fit", "synthesis", "interval-integration")

# Ground-truth availability. The optical is the only regime with an external answer to
# miss, which is what makes it the control (see SCIENCE_STANDARDS).
CONTROL_BAND = "VIS"


POLICIES: tuple[BandPolicy, ...] = (
    BandPolicy(
        name="near-UV", lo_A=3000.0, hi_A=_E_NUV_VIS,
        lines_per_A=4.62, median_gap_A=0.146,
        continuum_p95=0.916, continuum_median=0.607,
        permitted_methods=("synthesis",),
        forbidden_methods=("interval-integration", "profile-fit"),
        continuum_treatment="pseudo-continuum only; the true continuum is not observed",
        telluric_required=False,
        justification=(
            "Median line separation 0.146 A is SMALLER than a strong line's wings, so no "
            "interval contains one profile and excludes its neighbours — interval EW is "
            "undefined here, not merely imprecise. An isolated profile fit fails for the "
            "same reason: there is no isolated profile. Only synthesis, which models every "
            "contributor in the window simultaneously, is valid."),
        systematic_floor_note=(
            "Continuum median 0.607: blanketing hides the true continuum, so every "
            "abundance carries a pseudo-continuum systematic that does NOT average down "
            "with more lines. It must be stated, not absorbed into the scatter."),
    ),
    BandPolicy(
        name="VIS", lo_A=_E_NUV_VIS, hi_A=_E_VIS_RED,
        lines_per_A=1.87, median_gap_A=0.277,
        continuum_p95=0.963, continuum_median=0.811,
        permitted_methods=("profile-fit", "synthesis"),
        forbidden_methods=("interval-integration",),
        continuum_treatment="fitted continuum; reachable but not free of blanketing",
        telluric_required=False,
        justification=(
            "Median gap 0.277 A leaves many lines resolvable, so a blend-aware profile fit "
            "is valid and synthesis arbitrates where it is not. Interval integration is "
            "forbidden on evidence: run against the HARPS pool over 146 lines it gave a "
            "median EW ratio of 0.773 (-0.112 dex) with a 5x spread, because the window "
            "rule clips wings on crowded strong lines and over-reaches on isolated weak "
            "ones. THIS IS THE CONTROL BAND — a method that cannot reproduce the known "
            "answer here has not earned the right to report an unknown one elsewhere."),
        systematic_floor_note=(
            "Ground truth exists here (Asplund 2021 A(Fe)=7.46; our banked 7.466). The "
            "residual against it MEASURES the harness's own systematic and belongs in the "
            "frontier bands' error budget rather than being assumed zero."),
    ),
    BandPolicy(
        name="red-optical", lo_A=_E_VIS_RED, hi_A=_E_RED_NIR,
        lines_per_A=0.34, median_gap_A=1.872,
        continuum_p95=0.997, continuum_median=0.991,
        permitted_methods=("profile-fit", "synthesis"),
        forbidden_methods=("interval-integration",),
        continuum_treatment="atlas continuum trusted where the source is pre-normalised",
        telluric_required=True,
        justification=(
            "The cleanest regime we have: 1.87 A median gap and a continuum within 0.3% of "
            "unity. That is exactly why it is dangerous — a broken method looks HEALTHIER "
            "here than in the blue while being wrong in the same way, and there is no "
            "reference value to catch it. Telluric masking is mandatory: the O2 A-band "
            "(7600-7640) and H2O (9280-9600) are terrestrial, not solar."),
        systematic_floor_note=(
            "Sparse crowding means uncatalogued neighbours are rarer but not absent — 98 "
            "of 174 Fe I failures here were windows dominated by a real solar line missing "
            "from our list. Line-list completeness is the dominant systematic, not blending."),
    ),
    # 🔴 H PRECEDES NIR DELIBERATELY — RYA-1094. `resolve()` is first-match over this
    # ordered tuple, so this entry claims 15007.11-17493.69 and NIR keeps the rest of
    # 10000-24000 as the fallback. Splitting NIR instead would have orphaned
    # 17493.69-24000, where canonical_gf still holds Fe rows out to 24985 A, and an
    # orphaned regime RAISES at intake rather than degrading quietly.
    #
    # WHY A SEPARATE REGIME AT ALL: the product path takes the band NAME from here and the
    # band CONFIG from config/synth_bands.yaml. While 15007 A resolved to "NIR" it drew
    # NIR's linelist (9203-12976 A), which covers none of this band -- an H run could not
    # be expressed at all, whatever synth_bands.yaml said.
    BandPolicy(
        name="H", lo_A=15007.11, hi_A=17493.69,
        # MEASURED on this band's own material, 2026-08-28: the RYA-1094 linelist
        # (5,244 lines / 2486.6 A) and the Elgueta+2026 solar H spectrum (40,559 pts).
        # ⚠️ NOT comparable to the NIR row below: that one's continuum figures were taken
        # on an UNCORRECTED spectrum (median 0.862 IS the telluric absorption), whereas
        # this arm arrives already normalised, so 0.996 describes a different quantity.
        # Likewise these line counts come from the raw VALD pull, NIR's from a curated
        # 757-line set. Recorded as measured rather than made to look consistent.
        lines_per_A=2.109, median_gap_A=0.164,
        continuum_p95=1.013, continuum_median=0.996,
        permitted_methods=("synthesis",),
        forbidden_methods=("interval-integration", "profile-fit"),
        continuum_treatment="telluric-corrected; continuum only meaningful after correction",
        telluric_required=True,
        justification=(
            "Same route as NIR and for the same reason: telluric. The cleaner continuum "
            "here is a property of the PRODUCT, not the sky -- Elgueta+2026 deliver this "
            "arm already normalised, and 0.45% of points fall below 0.5 against 51.3% for "
            "Kitt Peak's O2 A-band. That is not licence to relax the rule: H is Elgueta's "
            "MOST telluric-contaminated band and they skip regions inside it, so the "
            "per-region judgement belongs downstream and telluric_required stays True "
            "(RYA-787)."),
        systematic_floor_note=(
            "Telluric residuals are epoch- and airmass-dependent, so this systematic varies "
            "between observations of the SAME star and cannot be calibrated once."),
    ),
    # RYA-1214 — K, placed BEFORE NIR for the same reason H is: resolve() is first-match
    # and NIR spans 10000-24000 A, so without this a K run drew NIR's 9203-12976 A list.
    BandPolicy(
        name="K", lo_A=19452.42, hi_A=24845.62,
        # MEASURED 2026-09-13 on this band's own material (scripts/rya1214_build_k_band.py):
        # the hfs-ON VALD list (3,958 lines / 5393.2 A) and the RYA-1214 conditioned CRIRES+
        # K product (72,646 px). ⚠️ The product is RYA-1219's per-segment normalisation after
        # molecfit with MTRANS < 0.5 pixels not written, so these continuum figures describe
        # that product, not the sky — the same caveat H carries.
        lines_per_A=0.734, median_gap_A=0.447,
        continuum_p95=1.018, continuum_median=0.998,
        permitted_methods=("synthesis",),
        forbidden_methods=("interval-integration", "profile-fit"),
        continuum_treatment="telluric-corrected; continuum only meaningful after correction",
        telluric_required=True,
        justification=(
            "Same route as H and NIR: telluric. K is CO2 and H2O dominated, RYA-1219's "
            "K2166 needed a controlled CO-refit retry, and K2148/K2166 place no CO bandhead "
            "on a chip; per-region judgement belongs downstream and telluric_required stays "
            "True."),
        systematic_floor_note=(
            "Telluric residuals are epoch- and airmass-dependent, so this systematic varies "
            "between observations of the SAME star and cannot be calibrated once."),
    ),
    BandPolicy(
        # RYA-734: the CRIRES+ J pixels past NIR's 13000 edge. Edges from synth_bands.yaml;
        # listed before NIR so NIR's 24000 fallback ceiling does not claim it.
        name="J-edge", lo_A=_SB["J-edge"].lo_A, hi_A=_SB["J-edge"].hi_A,
        # MEASURED 2026-12-22: ispec_j_13011_13495 (684 lines / 482.2 A) and the CRIRES+
        # J1226/J1228 molecfit products in-band (median 0.998, p95 1.059-1.068).
        lines_per_A=1.418, median_gap_A=0.227,
        continuum_p95=1.063, continuum_median=0.998,
        permitted_methods=("synthesis",),
        forbidden_methods=("interval-integration", "profile-fit"),
        continuum_treatment="telluric-corrected; continuum only meaningful after correction",
        telluric_required=True,
        justification=(
            "Same route as NIR, H and K: telluric. The J arm edge sits against the 1.35 um "
            "water band; the clean continuum is the molecfit correction's, not the sky's."),
        systematic_floor_note=(
            "Telluric residuals are epoch- and airmass-dependent, so this systematic varies "
            "between observations of the SAME star and cannot be calibrated once."),
    ),
    BandPolicy(
        name="NIR", lo_A=_E_RED_NIR, hi_A=24000.0,
        lines_per_A=0.14, median_gap_A=3.989,
        continuum_p95=0.956, continuum_median=0.862,
        permitted_methods=("synthesis",),
        forbidden_methods=("interval-integration", "profile-fit"),
        continuum_treatment="telluric-corrected; continuum only meaningful after correction",
        telluric_required=True,
        justification=(
            "Lines are sparse (3.99 A median gap) but the band is not clean: continuum p95 "
            "0.956 against a median of 0.862 is telluric absorption, not stellar. Until a "
            "telluric correction is applied the observed flux is not a stellar spectrum, so "
            "neither an interval nor an isolated profile measures a stellar quantity. "
            "Synthesis with a telluric model is the only valid route."),
        systematic_floor_note=(
            "Telluric residuals are epoch- and airmass-dependent, so this systematic varies "
            "between observations of the SAME star and cannot be calibrated once."),
    ),
)


#: RYA-734 -- policies a GAP band (config/synth_bands.yaml `gap_bands`) may name that are not
#: contiguous regimes: `resolve()` never returns them, `resolve_window` does for the gap band's
#: own elements. The violet strip sits inside VIS by wavelength, but its continuum is the
#: near-UV's, not VIS's, so pricing it under VIS charged no pseudo-continuum term.
GAP_POLICIES: tuple[BandPolicy, ...] = (
    BandPolicy(
        name="violet", lo_A=3780.0, hi_A=4200.0,
        # MEASURED 2026-12-28 on the gap band's own list (data/linelists/gap_bands/
        # violet_3780_4200, raw VALD extract): 28,252 lines / 420 A, median gap 0.003 A --
        # the near-UV list built the same way gives 71.5 lines/A and 0.003 A, so the strip is
        # as crowded as the near-UV. Continuum MEASURED 2026-12-22 on the holdings in-band:
        # HARPS median 0.609 / p95 0.889, Kitt Peak 0.600 / 0.942 (near-UV 0.607 / 0.916).
        # ⚠️ Not comparable to the VIS / near-UV rows' line counts (curated sets).
        lines_per_A=67.27, median_gap_A=0.003,
        continuum_p95=0.942, continuum_median=0.600,
        permitted_methods=("synthesis",),
        forbidden_methods=("interval-integration", "profile-fit"),
        continuum_treatment="pseudo-continuum only; the true continuum is not observed",
        telluric_required=False,
        justification=(
            "Ca II H and K wings and the CN 3883 band hold the local envelope below the true "
            "continuum (median 0.60, as the near-UV's 0.607), so only a pseudo-continuum is "
            "reachable and only synthesis models every contributor in the window."),
        systematic_floor_note=(
            "The near-UV's: the envelope stands in for the continuum and its placement does "
            "not average down with more lines (pipeline/pseudo_continuum_leg.py prices it)."),
    ),
)


class BandPolicyError(RuntimeError):
    """Raised at intake when a regime cannot support the requested approach."""


def resolve(wavelength_A: float) -> BandPolicy:
    for p in POLICIES:
        if p.lo_A <= wavelength_A < p.hi_A:
            return p
    raise BandPolicyError(
        f"{wavelength_A:.3f} A falls outside every declared band "
        f"({POLICIES[0].lo_A:.0f}-{POLICIES[-1].hi_A:.0f} A). A regime with no declared "
        f"policy has no validated method — declare it before measuring in it.")


def resolve_window(element: str, lo_A: float, hi_A: float) -> BandPolicy:
    """The policy of an element's window: `resolve` on its midpoint, except in one of the
    element's gap bands (RYA-730), which carries its parent regime's rules under its own name
    and is synthesis-only (the parent's profile-fit cells already cover the wavelengths)."""
    from dataclasses import replace
    from config.synth_bands import GAP_SPECS, gap_band_for
    g = gap_band_for(element, lo_A, hi_A)
    if g is None:
        return resolve(0.5 * (lo_A + hi_A))
    parent = next(p for p in POLICIES + GAP_POLICIES if p.name == GAP_SPECS[g]["policy"])
    return replace(parent, name=g, lo_A=float(GAP_SPECS[g]["lo_A"]), hi_A=float(GAP_SPECS[g]["hi_A"]),
                   permitted_methods=("synthesis",),
                   forbidden_methods=("interval-integration", "profile-fit"))


def check_intake(wavelength_A: float, method: str, *, instrument: str = "") -> BandPolicy:
    """Gate a measurement request. Loud, never silently downgraded.

    A method that is wrong for a regime does not produce a worse number, it produces a
    DIFFERENT QUANTITY -- interval integration in the near-UV measures blended absorption,
    not an equivalent width. Silently allowing it and widening the error bar afterwards
    would misrepresent what was measured.
    """
    if method not in METHODS:
        raise BandPolicyError(f"unknown method {method!r}; expected one of {METHODS}")
    p = resolve(wavelength_A)
    if method in p.forbidden_methods:
        raise BandPolicyError(
            f"{method!r} is FORBIDDEN in the {p.name} band "
            f"({p.lo_A:.0f}-{p.hi_A:.0f} A){' on ' + instrument if instrument else ''}.\n"
            f"  why: {p.justification}\n"
            f"  permitted here: {p.permitted_methods}")
    if method not in p.permitted_methods:
        raise BandPolicyError(
            f"{method!r} is not declared valid in the {p.name} band; "
            f"permitted: {p.permitted_methods}")
    return p


def assert_not_tuned() -> None:
    """A policy field that could hold a target value would make this a tuning surface.

    Checked at import so the guard cannot rot: if someone later adds `expected_abundance`
    or `target_tolerance` to BandPolicy, this fails immediately rather than after the
    field has quietly shaped a result.
    """
    banned = ("abundance", "target", "reference_value", "expected", "tolerance", "anchor")
    names = {f.name.lower() for f in fields(BandPolicy)}
    hits = {n for n in names for b in banned if b in n}
    if hits:
        raise BandPolicyError(
            f"BandPolicy gained field(s) {sorted(hits)}. This file declares how a regime "
            f"must be ANALYSED, from measurable properties of the regime alone. A field "
            f"that can hold a target value turns it into a tuning surface — which is "
            f"exactly what Ryan's 'not tuned' constraint forbids.")


assert_not_tuned()


# ── Per-line escape from a band-level ban ────────────────────────────────────
# Ryan, 2026-08-09: "Engine A for UV it is."
#
# The band rules above are keyed on the MEDIAN line separation, which is the right basis
# for a default and the wrong basis for a verdict on an individual line. The near-UV median
# gap is 0.146 A, so profile fitting is banned there -- correctly, for a typical line. But
# isolation is a PER-LINE property, and measured across near-UV Fe at usable depth:
#
#     nearest-neighbour gap      Fe I   Fe II
#     < 0.10 A  (hopeless)        794      79
#     0.10-0.20 A                 403      30
#     0.20-0.40 A                 219      28
#     > 0.40 A  (isolated)         52       7
#
# ~306 of 1612 near-UV Fe lines are isolated enough to fit. Banning them because their
# neighbours are crowded discards real, measurable lines -- the same "average decides for
# the individual" error as reporting a band median instead of a per-line ledger.
#
# This is NOT a relaxation of the policy. The physical requirement is unchanged: a profile
# fit needs a profile that is actually isolated. What changes is that the test is applied
# to the line rather than inferred from its neighbourhood.

# A profile fit needs the neighbour far enough out that the fitting window can contain this
# line's wings and exclude the neighbour's core. Solar metal lines run sigma ~0.03 A, so
# wings matter to ~0.15 A; 0.30 A of separation gives the window somewhere to sit.
PROFILE_FIT_MIN_GAP_A = 0.30

# TESTED ON near-UV Fe I AND IT YIELDS NOTHING (RYA-713, 2026-08-09).
#
# The escape is sound in principle and was worth testing. It was tested, on all 901
# near-UV Fe I lines at usable depth, and the result is a clean negative:
#
#     845 refused by the gap test itself
#      56 PASSED the isolation test
#         -> their measured EW ran 107-922 mA, REW -4.51 to -3.59, EVERY ONE above the
#            -4.90 saturation ceiling. A single solar Fe line is 10-150 mA; 922 mA is a
#            blended complex, not a line.
#      0  usable lines
#
# WHY the gap test passes lines that are not actually isolated: it measures the distance
# to the nearest CATALOGUED neighbour, and near-UV catalogue completeness is ~77%. Roughly
# a quarter of the features present are not in our list, so a 0.30 A "gap" routinely
# contains an uncatalogued line. Absence of a neighbour in the catalogue is not absence in
# the spectrum -- the same lesson the IR root-cause split produced from the other side.
#
# CONCLUSION: the near-UV band-wide ban was CORRECT. Synthesis really is the only valid
# route there, and it stays blocked on a line list below 4200 A. The escape mechanism is
# retained because it is the right shape for a band whose crowding is genuinely marginal,
# but it must not be read as a near-UV workaround -- it was tried and it does not work.


def permits_profile_fit_for_line(wavelength_A: float, nearest_neighbour_gap_A: float) -> tuple[bool, str]:
    """May THIS line be profile-fitted, even where the band bans it by default?

    Returns (allowed, reason). The reason is recorded on the measurement either way, so a
    per-line escape is always visible as one and never silently widens the policy.
    """
    pol = resolve(wavelength_A)
    if "profile-fit" in pol.permitted_methods:
        return True, f"{pol.name} permits profile fitting by default"
    if nearest_neighbour_gap_A >= PROFILE_FIT_MIN_GAP_A:
        return True, (
            f"PER-LINE ESCAPE: the {pol.name} band bans profile fitting on its median gap "
            f"({pol.median_gap_A:.3f} A), but THIS line's nearest neighbour is "
            f"{nearest_neighbour_gap_A:.3f} A away, at or beyond the "
            f"{PROFILE_FIT_MIN_GAP_A} A a fitting window needs. Isolation is a property of "
            f"the line, not of the band.")
    return False, (
        f"{pol.name} bans profile fitting (median gap {pol.median_gap_A:.3f} A) and this "
        f"line does not escape it: nearest neighbour {nearest_neighbour_gap_A:.3f} A < "
        f"{PROFILE_FIT_MIN_GAP_A} A, so no window contains this profile and excludes the "
        f"neighbour's core.")
