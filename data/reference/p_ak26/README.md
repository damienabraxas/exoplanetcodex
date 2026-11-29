# Andrievsky & Korotin 2026 -- solar P I line set (RYA-717)

Source: S. M. Andrievsky & S. A. Korotin 2026, A&A 708, A296 (doi:10.1051/0004-6361/202658851, arXiv 2603.14513),
Table 1. Local file `Reference documents/Andrievsky_Korotin_2026_PI_NLTE_arXiv2603.14513.pdf` (bib `andrievsky_korotin2026_p`).

- 14 near-IR P I lines with a solar equivalent width and per-line 1D non-LTE abundance (EW, intensity and flux).
  Their mean solar value is (P/H) = 5.35 +/- 0.04; AG26 adopts it (3D LTE of Scott+2015/Caffau+2007 on five
  common lines, 5.422, plus a -0.07 dex 1D NLTE correction estimated from this paper).
- Superset of Scott et al. 2015 (P_AGSS21, 8 lines) plus 9790.19, 9796.82, 9903.67, 9976.68, 10204.71, 10769.51.
- gf: Berzinsh, Svanberg & Biemont 1997 (A&A 326, 412) Table 2. HFR(corr) = theoretical branching fractions
  scaled to laser lifetimes measured for 6 of the 13 4p levels; the 4s 2P - 4p 2P lines (9790, 9903, 10204) have
  no measured lifetime and carry the HFR ab initio value. **No per-line gf uncertainty is published**, so the set
  is ungraded (no gf sigma is invented; the published bar is the Asplund budget, which carries no gf term).
- Values transcribed from the authors' printed columns; Elow is printed to 2 decimals and the match is made on
  the canonical (VALD) row, whose gf equals the printed value for all 14 lines.

## NLTE corrections (dNLTE_P.dat, p_ak26_nlte_solar.csv)

`dNLTE_P.dat` is the authors' grid from Zenodo 10.5281/zenodo.18860904 (CC BY 4.0), copied
unchanged (sha256 df8d09c5...). It holds 1D NLTE corrections for 12 representative P I lines on
ATLAS9 models with Vt = 2 km/s. `p_ak26_nlte_solar.csv` comes from
`scripts/rya717_p_ak26_nlte.py`. The script interpolates the grid bilinearly to the Sun
(5772 K, log g 4.438, [Fe/H] 0, [P/Fe] 0). It maps each solar set line to the representative
line AK26 group it with in Sect. 7, and writes A_1d_nlte = 5.43 + delta. Here 5.43 is the
grid's solar LTE abundance. The table is registered in `data/reference/solar_nlte_tables.yaml`
as a cited 1D NLTE minus 1D LTE correction, not an in-transfer NLTE synthesis. At the Sun the
corrections are -0.11 to -0.13 dex. Two caveats: the grid's microturbulence (2 km/s) differs
from ours (1.0 km/s), and grouped lines borrow their representative's value. AK26's own
direct solar profile fits give about -0.08 dex.

The authors' MULTI model atom (Model_P.zip: atom, photoionisation cross-sections, H-collision
table, collision routine) is filed under Reference documents/Phosphorus_Zenodo_18860904. It
is the input that could build an OpenMULTI3D or Gerber P deck (follow-up ticket).
