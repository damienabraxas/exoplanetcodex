# Li, Amarsi & Jonsson 2026 -- GRASP2018 MCDHF/RCI transition data for S I (RYA-724)

Source: W. Li, A. M. Amarsi & P. Jonsson 2026, A&A 707, A141 (doi:10.1051/0004-6361/202557067, arXiv 2602.02122),
CDS catalogue J/A+A/707/A141 (dataset doi:10.26093/cds/vizier/bc-p3/lbeb). Local PDF
`Reference documents/Li_Amarsi_Jonsson_2026_AA_707_A141_SI_MCDHF_arXiv2602.02122.pdf` (bib `li2026_s`).

`li2026_J_A+A_707_A141_vizier.tsv`: VizieR ASU-TSV export of both tables, unchanged, fetched 2026-11-30 from the
vizier.cfa.harvard.edu mirror (CDS Strasbourg returned "page unavailable"). sha256 049d6438af67d6b1...
- tablea1: 107 S I levels, ab initio and fine-tuned energies, NIST energies, lifetimes (Babushkin/Coulomb).
- tablea2: 1730 E1 transitions; log gf, A in Babushkin (B) and Coulomb (C) gauge, ab initio (ab) and fine-tuned (ft),
  each with the authors' ESTIMATED accuracy class (NIST letters, from gauge agreement + cancellation factors).
- `lambda` is in units of 0.1 nm and is a VACUUM wavelength (10458.308 = air 10455.44, the S I 1045 nm 3P2 line).

Status: THEORETICAL gf. Not adopted into canonical_gf. It is the GRASP column of Amarsi 2025 Table 1 and the gf
source for any Theoretical Codex S I candidate (ungraded lines; RYA-1378 register). Check: the 1045 nm triplet
fine-tuned Babushkin values (+0.259, -0.440, +0.04x; class A) agree with Zerne+1997 (+0.255, -0.444, +0.033) to 0.004-0.01 dex.
