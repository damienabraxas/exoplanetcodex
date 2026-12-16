# RYA-734 -- solar potassium (K I) through the ORCH

Worktree `~/codex/rya734`, branch `ryandamienschmitt/rya-734-solar-potassium`, base `main` 6e863aac.
Scope (Ryan 2026-12-15): all bands, all instruments, all engines; literature first.

## 1. Starting state (observed)

- No K ORCH product (`data/products/solar/K.json` absent). The Sun table shows K **Pending**.
- Pre-ORCH value: RYA-460/462 phase_c, Kitt Peak K I 7699 1D LTE 5.411, minus the Amarsi 2020 grid
  delta -0.312, = 5.099 (+0.03 vs AGSS21). One line, the strong resonance line the literature leaves out.
- 1D NLTE: `data/nlte_grids/K_Amarsi2020_PySME.csv` (RYA-402/462), registered in
  `NLTE_CORRECTION_ELEMENTS['K']`, but derived for **7665 and 7699 only** (solar -0.271 / -0.312).
- No Gerber deck for K (`data/nlte_grids/gerber_ts`: Al Ba Ca Co Cr Fe Mg Mn Na Ni O Si Sr Ti).
  No OpenMULTI3D/Bride K atom.
- RYA-929 sweep: the Kurucz-2005 atlas showed 7699 depth 0.04 against 0.81 on KP1984 and IAG
  ("do not accept as a corrected line result"). To be checked on the production holding before any
  KP-K05 K cell is trusted.
- canonical_gf: 157 K I rows, 3035 A - 2.44 um; every row NIST ASD (`adopted_rya1268_nist_asd`).
  The IR lines carry 4-9 HFS components each (11690: 6, 11769: 9, 11772: 9, 12432: 4, 12522: 6):
  the per-line HFS sums must equal the NIST total (the Li D1 lesson, RYA-740 D1) -- checked in Sect. 4.

## 2. Literature (read 2026-12-15)

| Study | Lines used | Model / treatment | gf | A(K) | Notes |
|---|---|---|---|---|---|
| **Asplund+2021** (AGSS21, aa40445-21.pdf Sect. 3 + Table A.1) | 6938.8, 11769.7, 12522.2 (3 weak lines) | **3D NLTE**, Reggiani+2019 atom; EWs in **disc-centre intensity** | NIST (Kramida 2019), "better than 1%" | **5.07 +/- 0.01 (stat) +/- 0.03 (syst)** | Excluded 4044.1 and 5801.8 (blends) and 7699 (strong, NLTE ~0.2 dex; "fully consistent"). 3D NLTE - 3D LTE ~ -0.05 on the three lines |
| Amarsi & Grevesse 2026 | = AGSS21 | = AGSS21 | = AGSS21 | **5.07 +/- 0.03** (recommended) | Notes NLTE effects are larger in disc-integrated flux than at disc centre |
| Scott+2015b (aa24109-14.pdf) | 5 weak lines (after Zhang+2006) | 3D LTE + 1D NLTE corrections (Takeda+1996) | mixed sources | 5.04 +/- 0.05 | Excluded 7699 (NLTE ~0.2; "consistent") |
| Reggiani+2019 (Reggiani_2019_AA_627_A177_K.pdf) | 5801.7, 6938.8, 7698.9 (+12522 shown only) | 1D NLTE, MARCS, EW match | Table 4 (older: 6939 -1.252, 5801 -1.605) | **5.11** (5801 5.10, 6939 5.10, 7699 5.12) | Excluded 4044.1 and 7664 (heavily blended). 3D NLTE test: 7699 strength ~ 1D NLTE, only the shape differs |
| Caffau+2011 (C11) | 6 K I lines, flux | 3D LTE (CO5BOLD) + Zhang+2006 1D NLTE | -- | 5.11 (5.06 on the 3 weak lines) | 7664 "heavily blended" by telluric O2; 4044 blended + uncertain f |
| Zhang+2006 | optical + IR, profile fits | 1D NLTE | -- | 5.12 +/- 0.03 | **NOT HELD** (bibliography row) |
| Lodders+2025 | -- | mean of A21 and C11 | -- | ~5.09 | |
| Canocchi+2024 | 7699 centre-to-limb | 3D NLTE | -- | (no abundance) | 3D NLTE reproduces the observed 7699 CLV |

**AGSS21 Table A.1, per line** (W in mA; abundances):

| Line | W | 3D NLTE | <3D> NLTE | MARCS NLTE | HM NLTE | 3D LTE | <3D> LTE | MARCS LTE | HM LTE |
|---|---|---|---|---|---|---|---|---|---|
| 6938.8 | 4.3 | 5.045 | 5.044 | 5.010 | 5.050 | 5.071 | 5.081 | 5.046 | 5.087 |
| 11769.7 | 35 | 5.082 | 5.070 | 5.029 | 5.079 | 5.135 | 5.144 | 5.102 | 5.153 |
| 12522.2 | 76 | 5.093 | 5.075 | 5.025 | 5.090 | 5.157 | 5.163 | 5.110 | 5.178 |

Our gf on these three are the NIST values AGSS21 used (6938.763 -1.145, 11769.639 -0.481, 12522.134 -0.128).

**What this settles for us**

1. **Headline line set = AGSS21's three weak lines** (the graded set). 7699 is measured on every holding and
   reported, never the headline (both AGSS21 and Scott exclude it; its NLTE is ~0.3 dex).
2. **7664/7665 is the telluric O2 A band**: measured only on telluric-verified holdings; on raw Kitt Peak
   it is saturated. 4044.1 and 5801.8 are blended (AGSS21, Reggiani, Caffau): run, expect quarantine.
3. **NLTE**: ENGINE-A must be extended from 7665/7699 to every graded line through the same Amarsi 2020
   grid and PySME path -- no new physics. Cited 3D NLTE: AGSS21 Table A.1 (3D NLTE minus 1D LTE). It is a
   disc-centre INTENSITY correction; our product is FLUX. The geometry is priced the Asplund way, not
   converted (Sect. 6).
4. **Uncertainty**: AGSS21 gives stat 0.01, syst 0.03. Ours is the Asplund sigma as published elsewhere.

## 3. Reference-line-set census (RYA-1352 gate)

| Line (A) | AGSS21 (3D NLTE) | Scott+2015b (3D+NLTE; gf) | Reggiani+2019 (1D NLTE) | Caffau+2011 (3D NLTE) | Codex canonical | Codex gf (NIST grade) |
|---|---|---|---|---|---|---|
| 4044.142 | excluded (blend) | 4.962 (-1.944) | excluded (blend) | excluded | yes | -1.945 (A) |
| 4047.213 | -- | -- | -- | -- | yes | -2.279 (B+) |
| 5801.749 | excluded (blend) | 5.143 (-1.605) | 5.10 | 5.203 | yes | -1.625 (AA) |
| 5812.149 | -- | -- | -- | -- | yes | -2.237 (A) |
| 6911.082 | -- | -- | -- | -- | yes | -1.446 (AA) |
| 6938.763 | **5.045** | 5.080 (-1.250) | 5.10 | 4.929 | yes | -1.145 (AA) |
| 7664.899 | -- (telluric) | -- | excluded (telluric) | excluded (telluric) | yes | +0.125 (AAA) |
| 7698.964 | excluded (strong, NLTE) | excluded (NLTE ~0.2) | 5.12 | 5.144 | yes | -0.178 (AAA) |
| 11690.220 | -- | -- | -- | -- | yes (HFS 6) | +0.218 (AA) |
| 11769.639 | **5.082** | 4.996 (-0.452) | -- | 5.199 | yes (HFS 9) | -0.481 (AA) |
| 11772.838 | -- | -- | -- | -- | yes (HFS 9) | +0.473 (AA) |
| 12432.273 | -- | -- | -- | 5.129 | yes (HFS 4) | -0.433 (AA) |
| 12522.134 | **5.093** | 5.031 (-0.150) | shown, not used | 5.055 | yes (HFS 6) | -0.128 (AA) |
| 15163.067 / 15168.376 | -- | -- | -- | -- | yes | +0.630 (A) / +0.481 (B+) |

Scott+2015b Table 2 (aa24109-14.pdf p.17): NLTE corrections 4044 -0.04, 5801 -0.03, 6939 -0.03, 11770 -0.06,
12522 -0.08; W 12.3 / 1.75 / 3.8 / 33 / 70 mA. Scott could not reproduce Caffau's low 6939 even with
Caffau's EW and gf. Caffau+2011 Table 1 (p.8) is integrated-disc flux, 3D LTE + Zhang+2006 NLTE.
Every literature line is in canonical_gf; no source line is missing from Codex.
