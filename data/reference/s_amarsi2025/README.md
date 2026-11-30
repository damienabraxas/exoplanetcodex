# Amarsi et al. 2025 -- solar S I line set (RYA-724)

Source: A. M. Amarsi, W. Li, N. Grevesse & A. J. G. Jurewicz 2025, A&A 703, A35 (arXiv 2509.05225),
"The solar sulphur abundance in view of large-scale atomic structure calculations and 3D non-LTE models".
Local file `Reference documents/Amarsi_2025_Solar_S_3D_NLTE_arXiv2509.05225.pdf` (bib `amarsi2025_s`).
This is the analysis behind the AG26 anchor A(S) = 7.06 +/- 0.04.

- Seven S I diagnostics (Table 1), a subset of Scott et al. 2015 (S_AGSS21) without S I 4694.11.
- Adopted log gf (Table 3): the 1045 nm triplet uses the Zerne et al. (1997) laser-lifetime values (+0.25, -0.45,
  +0.03; printed to 0.01 dex, so 10456.757 is carried at the unrounded Zerne/Scott -0.447, not -0.45); the weak lines use the mean of the CIV3 (Deb & Hibbert 2008) and GRASP (Li et al. 2025/2026) values,
  because those two sets differ systematically by ~0.1 dex and the authors could not tell which is right.
- **S I 675.7 nm triplet is NOT in this file.** Amarsi give it zero weight (Sect. 3.4: no CIV3 value, BSR and GRASP
  differ by 0.07 dex, strong cancellation in the 5d 5D upper level) and list only a single blended-feature gf
  (-0.24), which a per-component synthesis cannot use. It remains in S_AGSS21 (Scott's mean gf) and in the Codex
  sweep as a theory-gf line.
- Per-line gf sigma: only the triplet has one (Zerne = NIST ASD B+, 7%, after the RYA-724 repair of NIST's displayed
  statistical weights). The weak lines carry no per-line uncertainty; Amarsi price them as a group (half the CIV3-GRASP
  offset), which is a collective bound and is not transferred to individual lines.
- EWs: W_I disc-centre intensity (Scott 2015), W_F disc-integrated flux (IAG atlas), Table 2. Kept for reference.
- Table 2 per-line corrections (1N-1L, 3N-3L, 3N-1N, 3N-1L; intensity and flux) are transcribed separately in
  `amarsi2025_table2_corrections.csv` for the cited-correction adapter.

Geometry: Amarsi's headline (7.06) is from disc-centre intensity; the flux analysis gives 7.03 +/- 0.05 (Sect. 3.4).
The Codex fits flux, so the flux value is the like-for-like comparison.

## Cited correction table (s_amarsi2025_solar_abundances.csv)

Amarsi et al. 2025 (A&A 703, A35) Table 3: line-by-line solar A(S) from the SAME equivalent widths in 1D LTE (1L), 1D NLTE (1N),
3D LTE (3L) and 3D NLTE (3N), disc-centre intensity (I) and disc-integrated flux (F, IAG atlas EWs), on the gf of Table 3.
Differences between columns are gf-independent. 1D = ATMO (Magic+2013 appendix), xi_1D = 1 km/s; 3D = Stagger + Scate/Balder.
The 675.71 blended triplet (zero weight, single feature gf) is omitted: it has no single canonical row. Transcribed by RYA-724.

Registered in data/reference/solar_nlte_tables.yaml (S I, baseline A_1d_lte = flux 1L; legs 1D = flux 1N, 3D = flux 3N). The *_I columns are kept for the disc-centre comparison only.
