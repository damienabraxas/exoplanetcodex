# Solar phosphorus (RYA-717): campaign record

Phosphorus is measured in the Sun only from high-excitation P I lines in the near infrared.
The 4s-4p transitions run from 9175 to 11183 A, with two 4s-4p 2S lines in the H band. The
resonance and UV lines (2135-2555 A) lie below our 3000 A near-UV edge, and there is no
usable optical line. This file records what was gathered, what was found, and how each
choice was made.

## Literature (verified against the primary sources)

Every entry below was checked against the paper itself (PDF in Reference documents, row in
`data/refs/bibliography.csv`). Author, year, venue and DOI come from the paper or Crossref,
never from the old ticket text.

| Source | What it gives | Value |
|---|---|---|
| Berzinsh, Svanberg & Biemont 1997, A&A 326, 412 | Laser lifetimes of 6 of the 13 4p levels (2-sigma 5-17%) and HFR branching fractions scaled to them; the gf every solar analysis uses | (gf) |
| Biemont et al. 1994, A&A 283, 339 | Disc-centre equivalent widths of the IR lines (ADS scan) | (EWs) |
| Caffau et al. 2007, A&A 473, L9 | 3D LTE (CO5BOLD), 5 lines of multiplet 1, flux and disc-centre | 5.46 +- 0.04 |
| Scott et al. 2015, A&A 573, A25 | 3D LTE, 8 lines, disc-centre; the AGSS21 value (set P_AGSS21) | 5.41 +- 0.03 |
| Takeda 2024, Acta Astron. 74, 43 | 1D NLTE (56-term atom); solar corrections a few hundredths of a dex | (corrections) |
| Andrievsky & Korotin 2026, A&A 708, A296 | 1D NLTE (MULTI, 101+1-level atom), 14 solar lines (set P_AK26); atom and correction grid on Zenodo 10.5281/zenodo.18860904 | 5.35 +- 0.04 |
| Asplund & Grevesse 2026 (AG26) | 3D LTE mean of Scott and Caffau on the common lines, plus the AK26 NLTE correction | 5.35 +- 0.04 |
| Lodders, Bergemann & Palme 2025 | CI chondrites | 5.48 +- 0.04 |

Stellar P papers read for the line list and method (no solar value adopted from them):
Roederer et al. 2014 (UV lines, HST/STIS), Jacobson et al. 2014, Caffau et al. 2016,
Maas et al. 2017, 2019, 2022, Nandakumar et al. 2022 (H band, APOGEE), Brauner et al. 2023
(H band), Gakis et al. 2026, Romano et al. 2026.

Corrections to the bibliography the ticket carried:

- arXiv 1704.08282 is Maas et al. 2017 (ApJ 841, 108), not Roederer et al. 2014.
- The "Sadakane 2019 Hyades" entry (DOI ...ab4a1a) is Maas et al. 2019 (AJ 158, 219).
  Sadakane & Nishimura 2022 (PASJ 74, 298) is a different paper.
- "Caffau 2015, arXiv 1510.06396" is Caffau et al. 2016, A&A 585, A16.
- The "Nandakumar 2024" arXiv number could not be found; the P paper is Nandakumar et al.
  2022, A&A 668, A88.
- The "604.4 / 605.2 / 605.7 nm subordinate P I lines" are P II lines (EP ~10.7 eV), not
  usable in the photosphere. Two canonical rows at 6034.04 and 6043.12 A carried "NIST
  grade C" at EP 1.873 eV; no P I or P II level exists near 1.87 eV, so they are quarantined
  for P in `problem_children.csv` (canonical rows untouched).
- Caffau's fifth line is 10681 A; all five use Berzinsh HFR(corr) gf.

## Oscillator strengths and grades

All solar P gf values trace to Berzinsh et al. 1997. Their branching fractions are
calculated and their lifetimes measured, and the paper gives no per-line gf uncertainty.
NIST lists the same lines at class D/E from Kurucz & Peytremann 1975, which is a different
(Coulomb-approximation) value, not a grade for Berzinsh. Under the Reference Grade rule
(lab-referenced gf with a stated uncertainty) no P line is graded. The two solar sets
(P_AGSS21, 8 lines; P_AK26, 14 lines) are registered as published literature sets with the
authors' gf. Six AK26 lines missing from canonical_gf were added, element-scoped.

Theoretical Codex candidates (need Ryan's adoption, not adopted here): Berzinsh lines
outside both sets -- 9175.81 (red-optical, in canonical as BSB) and 11183.24 (in the AK26
NLTE grid, absent from canonical and from the IR synthesis list), and the H-band
15711.52/16482.93 (Berzinsh ab initio).

## The old Kitt Peak result at 6.61 (RYA-460/695)

The legacy fit (`scripts/wire_reference_atlases_rya460.py`) used `_load_synth_resources()`
with no line list, which loads the GES v6 list (420-920 nm). That list has no P I line near
10581 or 10596 A. The synthetic spectrum therefore did not depend on A(P): chi2 was
15132.18 at A = 4.41, 5.41 and 6.41, and the bounded minimiser stopped at the upper bound,
Asplund + 1.2 = 6.61. Nothing about the Sun was measured.

`scripts/rya717_p10581_rca.py` reran the same fit function, windows and KP segment
(`data/audit/rya717/p10581_rca.json`):

| Leg | Line list | P lines in 10575-10600 | A(P) | Status |
|---|---|---:|---:|---|
| Legacy | GES v6 (420-920 nm) | 0 | 6.61 | edge-pinned, chi2 flat |
| Injection, A = 5.21 | IR 9200-13000 | 2 | 5.213 | ok |
| Injection, A = 5.41 | IR 9200-13000 | 2 | 5.402 | ok |
| Injection, A = 5.61 | IR 9200-13000 | 2 | 5.605 | ok |
| Real KP spectrum | IR 9200-13000 | 2 | 5.61 +- 0.11 | ok, red chi2 41.5 |

The method recovers injected abundances to 0.01 dex once the line is in the list. The
real-spectrum number is the old two-window fit, kept as a diagnostic; the ORCH products
below replace it.

## Telluric verification

Rule: no infrared abundance is reported unless its telluric correction is verified.

Every infrared holding the ORCH dispatches is telluric-corrected
(`holdings_manifest_registry.csv`, `telluric_applied = applied`); raw ground-based
holdings are never dispatched. Inside the measurement, `derive_band_products` masks every
pixel whose measured telluric depth (raw / corrected pair) exceeds 1/S0 of the holding
(RYA-1079) on Kitt Peak and IAG.

`scripts/rya717_p_telluric_verify.py` reads the molecfit transmission stored with the
frozen Kitt Peak product and the CRIRES+ `min_mtrans` column at every P line
(`data/audit/orchestrator_prepare/solar_P_telluric_verification.csv`):

- Clean (T >= 0.99 in the core, >= 0.98 over +-1 A): 9903.67, 10204.71, 10511.59,
  10529.52, 10581.58, 10596.90, 10681.41.
- Weak telluric in the window, core clean: 9750.75, 9796.82, 9976.68, 10769.51, 10813.15.
- Telluric in the core: 9525.74 (T = 0.75), 9790.19 (0.94), 15711.52 (0.51, Paranal),
  16482.93 (0.93). These depend on the correction; the per-pixel mask removes the absorbed
  pixels on Kitt Peak and IAG, and the H-band lines have no CRIRES pixel mask, so an H-band
  value is diagnostic only.

## NLTE and the engines

No P model atom exists in the Gerber grid, the MPG Keeper atoms, the Amarsi GALAH grids or
our OpenMULTI3D atoms, so there are no Gerber or OpenMULTI3D NLTE cells for P.
Andrievsky & Korotin published their atom and an NLTE correction grid on Zenodo. The grid
is wired as a cited solar 1D NLTE - 1D LTE table (`data/reference/p_ak26/`,
`scripts/rya717_p_ak26_nlte.py`, model axis `korotin`): -0.11 to -0.13 dex at the Sun
(ATLAS9, Vt = 2 km/s; grouped lines take their representative's value). AK26's own solar
profile fits give about -0.08 dex and Takeda 2024 a few hundredths, so the NLTE term is
the largest model uncertainty for P. Building an OpenMULTI3D deck from the AK26 atom is
RYA-1415, not part of this release.

## Results

(filled from the ORCH run)
