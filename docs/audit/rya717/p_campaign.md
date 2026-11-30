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

## Results (P v1.20)

The ORCH ran 469 cells on Sirius. Ten ran: the ts-lte engine on the five near-infrared
holdings, once for each published set. The other 459 are held with a stated reason: no
Gerber or OpenMULTI3D P atom (RYA-1415); no graded P line in any band (no lab gf with a
stated uncertainty); and no P line above the 0.15 depth floor of the band diagnostic. The
band diagnostics are in `data/audit/orchestrator_prepare/solar_P_band_diagnostics.csv`.
Every product's uncertainty is the Asplund-style budget from the cell's own products.
Coverage is DONE (STALE 0, NOT_RUN 0).

| Holding | Set | Lines | 1D LTE | 1D NLTE (Korotin) |
|---|---|---:|---:|---:|
| Kitt Peak 1984, molecfit | P_AGSS21 | 6 | 5.591 +- 0.077 | 5.459 +- 0.101 |
| Kitt Peak 1984, molecfit | P_AK26 | 10 | 5.591 +- 0.102 | 5.459 +- 0.117 |
| Kitt Peak, Kurucz 2005 | P_AGSS21 | 2 | 5.537 +- 0.047 | 5.422 +- 0.074 |
| Kitt Peak, Kurucz 2005 | P_AK26 | 5 | 5.474 +- 0.163 | 5.364 (quarantined) |
| IAG | P_AGSS21 | 2 | 5.743 +- 0.059 | 5.628 +- 0.082 |
| IAG | P_AK26 | 5 | 5.623 +- 0.176 | 5.513 +- 0.184 |
| CRIRES+ Y (full arm) | P_AGSS21 | 4 | 5.498 +- 0.058 | 5.367 +- 0.083 |
| CRIRES+ Y (full arm) | P_AK26 | 7 | 5.492 +- 0.160 | 5.360 (quarantined) |
| CRIRES+ Y | P_AGSS21 = P_AK26 | 3 | 5.505 +- 0.024 | 5.373 +- 0.073 |

The headline follows the line-set rule used for Si, Al and Na. AGSS21's value is
one analysis of Scott et al.'s eight lines, so the headline is that set measured on the
spectrum that covers most of it: Kitt Peak 1984 (molecfit), six lines, 1D NLTE,
**5.459 +- 0.101**. That is +0.049 dex from AGSS21 (5.41 +- 0.03) and +0.11 from AG26 /
AK26 (5.35 +- 0.04). The meteoritic value is 5.48 +- 0.04 (Lodders et al. 2025).

What the numbers say:

- The 1D NLTE correction (-0.11 to -0.13 dex, AK26 grid) is the largest model term. AK26's
  own profile fits give -0.08. The NLTE term in the budget is half the correction.
- Flux versus disc centre: our 1D LTE values (5.47-5.74) are 0.05-0.3 dex above AK26's
  1D LTE (5.43, Jungfraujoch disc-centre intensity). The ORCH compares flux to Asplund's
  disc-centre fit and expects an offset of this sign (RYA-1311). `--asplund-mu1` was not run.
- Two very weak lines, 9790.19 and 10769.51 A (AK26 equivalent widths about 1 mA, 0.5%
  deep), read 6.06-6.46 on every spectrum. In flux at this depth the fit is set by the
  continuum, not the line. They stay in the pools (median aggregation; at most about
  0.03 dex on a value). The ORCH's ANOMALOUS_SCATTER gate quarantined the two pools where
  they dominate the scatter (Kurucz 2005 and Y full arm, P_AK26, 1D NLTE). Whether to
  quarantine the two lines for P is Ryan's call; they were not removed after seeing the
  result.
- IAG covers only 9199-10000 A (two to five lines, including 9525.74 in a telluric core
  and 9790.19). Coverage flags the IAG P_AGSS21 products as disagreeing with the other
  holdings (5.743 vs 5.521 in LTE). Flagged, not blocked.
- Two single-line fits failed and were excluded: 10596.90 on CRIRES+ Y (stuck at the
  lower bound) and 9750.75 on Kitt Peak molecfit (no minimum found).

Other elements: the six added P lines move canonical_gf rows inside the read windows of
NIR cells of other elements, so the coverage report marks some of them STALE. They are
reported, not rerun (see the RYA-717 ticket for the measured list).

## All bands, all instruments (P v1.30)

Ryan asked for every band and every instrument to be checked, CRIRES+ included, with
theoretical-grade lines where no graded line exists. P v1.20 used only the Asplund/Scott
and AK26 sets, which all sit in 9200-10820 A.

**Search.** Every P I line in the VALD3 solar extract (and canonical_gf) was listed with its
solar depth. Seventeen lines in 9545-11572 A were missing from canonical_gf and the IR
synthesis list. The detectable floor was measured, not assumed: 9903.67 (VALD depth 0.009)
reads 5.42-5.43 on Kitt Peak and IAG, while 9790.19 and 10769.51 (below 0.005) fail at
6.06-6.46. Candidates are lines at or above about 0.01 depth
(`data/audit/rya717/p_theoretical_candidates.csv`).

**Bands with no usable P line.**

| Band | Why |
|---|---|
| Near-UV, VIS, red optical | Deepest P I line is 9175.81 A; GES equivalent widths are at most 1.2 mA; nothing reaches the floor in HARPS, KP visible or IAG visible holdings |
| K (CRIRES+ K) | Only GUES theoretical gf; deepest line about 0.002 deep |
| 9563.44, 9593.51, 9734.76 | Above the floor, but inside the 9300-9700 A water band (KP window transmission about 0) |
| 11186.75 | CRIRES+ J window transmission 0.50 (fails the RYA-1214 0.80 rule) |
| 15711.52 | CRIRES+ H window transmission 0.51 (fails 0.80) |

Telluric verification for every candidate is in
`data/audit/rya717/p_theoretical_telluric_verification.csv`.

**The P_BERZINSH1997 set.** Three lines pass the floor and the telluric rule:
10084.28, 11183.24 and 16482.93 A, all from 4s-4p (lower level 7.21 eV), gf from Berzinsh
et al. 1997 HFR through VALD3 (BSB). They have no lab gf, so the set is graded
THEORETICAL_CODEX with an adoption block (`data/reference/line_sets/SOURCES.yaml`,
`data/reference/p_berzinsh1997_tc/`). The gf values were not changed. 10084.28 and
11183.24 were added to canonical_gf and the IR synthesis list by `prepare --apply` (no
clashes). Telluric correction: CRIRES+ cells use the RYA-1214 product criterion (window
transmission at least 0.80); Kitt Peak 11183.24 (core 0.87, window 0.60) goes through the
RYA-1079 per-pixel mask. The AK26 grid includes 11183.2 and 16482.9; 10084.28 takes the
9903.7 entry, AK26's representative for that multiplet (`scripts/rya717_p_ak26_nlte.py`).

**Results (1D NLTE, Korotin; theoretical gf).**

| Holding | Lines | 1D LTE | 1D NLTE |
|---|---|---:|---:|
| CRIRES+ J | 11183.24 | 5.185 +- 0.057 | 5.053 +- 0.087 |
| CRIRES+ H (rya1232) | 16482.93 | 5.086 +- 0.240 | 4.991 +- 0.245 |
| CRIRES+ H (rya1094, Elgueta) | 16482.93 | fit pinned at the edge; no product | - |
| Kitt Peak 1984, molecfit | 10084.28, 11183.24 | 5.320 +- 0.039 | 5.199 +- 0.072 |
| CRIRES+ Y (full arm) | 10084.28 | 5.640 +- 0.063 | 5.530 +- 0.084 |

The single-line uncertainties are priced from the fit (Asplund way). 11183.24 agrees between
CRIRES+ J and masked Kitt Peak (5.185 vs 5.202 in LTE). These lines read 0.3-0.5 dex below
the Asplund/Scott lines on the same spectra. The likely cause is the HFR gf (Berzinsh et al.
give no per-line uncertainty); it was not tuned. They are Theoretical Codex products and do
not enter the headline, which stays at **5.459 +- 0.101** (Asplund/Scott set, Kitt Peak
1984 molecfit, 1D NLTE).

All 10 earlier P cells reran because the cited NLTE table file changed, and reproduced
their values exactly. Gerber and OpenMULTI3D cells stay held (no P atom; RYA-1415).
Coverage: PUBLISHED 26, HELD 568, NOT_RUN 0, STALE 0 -> DONE.
