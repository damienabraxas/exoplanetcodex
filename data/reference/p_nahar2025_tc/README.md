# P I 17112.45 with Nahar & Shafique 2025 gf -- candidate, NOT adopted (RYA-717)

One P I line, 17112.447 A (4p 4P°5/2 -> 3d 4P5/2, lower level 8.2504 eV), with the
oscillator strength computed by Nahar & Shafique 2025 (Can. J. Phys. 103, 100;
arXiv 2403.01148), Breit-Pauli R-matrix, published on NORAD-Atomic-Data (p1.f.e1.txt,
local copy in Reference documents/NORAD_Nahar2024_PI/).

Why this line:

- VALD lists the H-band P I lines from the 4p levels near 8.2 eV with "GUES" gf (rounded
  estimates such as +0.5). With those, 16590.05, 16803.37 and 17112.45 look about 5% deep.
- Nahar's BPRM gf for the same transitions (matched on air wavelength and lower-level energy
  to 0.0001 eV; one candidate within +-6 A each) are 1.51, 1.45 and 0.62 dex lower. 16590.05
  and 16803.37 drop to about 0.2% depth and are not measurable. 17112.45 stays near 1%,
  at the measured detectability floor (9903.67 at 0.9% gives a sensible value).
- 18007.59 (Nahar -0.09) lies in the 1.8 um water band between the CRIRES+ H and K
  settings; no holding covers it.
- Telluric: CRIRES+ Paranal transmission 0.993 within +-0.25 A, 0.992 within +-1 A (RYA-1214
  criterion met). No solar line deeper than 0.003 within +-1.25 A in the VALD solar list.

Trust in the calculation: on the 15 P I 4s-4p lines that also carry Berzinsh et al. 1997 gf,
Nahar's values are 0.07 dex lower on average with a 0.11 dex scatter
(data/audit/rya717/p_nahar2025_gf_crosscheck.csv; scripts/rya717_p_nahar_match.py).

Status: not adopted as a line set. The ORCH can only put a set's own gf into synthesis
for NI_CLEAR2026 (hard-coded in scripts/derive_band_products.py). Generalising that, or
editing the canonical_gf row, changes inputs that other elements' cells are fingerprinted
on, and the P campaign touches no other element. The line goes to the held-line register
(RYA-1378) with its Nahar gf, telluric and blend checks recorded here, for a later ORCH
change. No abundance was measured from it. No cited NLTE correction exists for this
transition (the AK26 grid has none from the 4p levels).
