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
| Zhang+2006 (Zhang_2006_AA_453_723_solar_K_NLTE.pdf) | 5801, 6939, 7699, 11769, 12432, 12522 (+7664 telluric) | 1D NLTE, Kitt Peak FLUX profile fits | Butler 2000 | 5.12 +/- 0.03 | Table 2 = NLTE corrections IN FLUX: 5801 -0.06, 6939 -0.07, 7699 -0.29, 11769 -0.13, 12432 -0.15, 12522 -0.22. Blends named: 5801 terrestrial, 11769 CN, 12522 C2 |
| Takeda+1996 (Takeda_1996_PASJ_48_511_KI_7699_Sun_Procyon.pdf) | 7699 profile | 1D NLTE | -- | ~5.1 | NLTE ~-0.4 (Sun, 7699); the corrections Scott+2015b applied |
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

**Zhang+2006 Table 2 is the flux-geometry NLTE referee** for Sect. 6: AGSS21's Table A.1 is disc-centre
intensity, Zhang's corrections are disc-integrated flux on the same lines (both 1D, different atoms).
Both papers were downloaded 2026-12-16 (bibliography rows zhang2006_k, takeda1996_k).

## 4. Line check: hyperfine, J components, NIST (2026-12-16)

Every K I line in every band's synthesis list was read through the PRODUCTION gf path
(`gf_resolver.apply_to_synth_array`) and compared with NIST ASD (fetched 2026-12-16).

1. **Hyperfine (IR)**: 11690 (6 comps), 11769 (9), 11772 (9), 12432 (4), 12522 (6). The VALD components
   sum to VALD's total, and production shifts them to exactly the NIST total (0.218 / -0.481 / 0.473 /
   -0.433 / -0.128). No double count (the Li D1 failure mode). 7664/7699 carry no HFS (ground-state
   splitting 0.009 A); no line carries 39K/41K isotope components (shift ~0.005 A at 7699, negligible).
   Sansonetti 2008's older A values put the 3d lines ~0.04 dex higher; current NIST (T9168) = AGSS21.
2. **J components (DEFECT, corrected)**: NIST lists an unresolved fine-structure pair as two transitions at
   one wavelength from one lower level. RYA-1268's adoption took the FIRST and marked the row taken, so
   canonical held one component as the total. 12 K I rows corrected to the NIST sum (+0.02 to +0.05 dex):
   4757.376 -2.567, 4804.338 -2.435, 4869.753 -2.208, 4965.027 -2.083, 5112.243 -1.957, 8250.164 -1.089,
   8503.437 -0.920, 8902.180 -0.688, 15163.067 +0.651, 15982.222 -0.859, 16960.843 -0.679,
   18624.787 -0.428. Same defect measured in Na I (14 rows) and Li I (3, incl. 6103.65): finished
   elements, not re-run (Ryan 2026-12-15). **Wired into the ORCH** for the remaining elements:
   `pipeline/nist_jcomponents.py`, a PROCESS step 6 hold in `run_matrix.cell_process_hold` (a published
   cell keeps PUBLISHED in coverage). Every remaining species in the NIST caches is clean.
3. **21942.641 (K band)**: was Kurucz theory (-0.032); NIST holds both components at B+, total -0.097,
   adopted. RYA-1268 missed it because NIST serves VACUUM wavelengths above 2 um (+6 A = n_air-1).
   This is a wavelength-convention fact, not a line-position error: VALD's air positions are right.
4. **Not synthesisable**: 4044.14 / 4047.21 sit in 3780-4200 A, where no synthesis list exists (GES v6
   starts at 4200, `config/synth_bands.yaml` VIS note). Both are blended and excluded by AGSS21, Reggiani
   and Caffau; recorded, not built for. 18624.79 lies between the H and K bands (no instrument).
5. Not changed: 6936.278 (-3.268 vs NIST -3.26) and 8251.735 (-1.252 vs -1.260) differ only by NIST's
   2-decimal print of an A-derived value.


## 5. ORCH publication (2026-12-16)

Feed `data/products/solar/K.json` **v1.57: 51 products** (3 quarantined), coverage **DONE**
(PUBLISHED 51, HELD 606 with reasons, NOT_RUN 0, STALE 0). Treatments: 1D LTE, ENGINE-A (1D NLTE,
PySME on the Amarsi+2020 grid, extended to 67 K I lines, `K_Amarsi2020_PySME.csv`), ENGINE-A-3DNLTE
(cited AGSS21 3D NLTE, `solar_nlte_tables.yaml`). No Gerber / OpenMULTI3D deck exists for K (held).

**Headline (site rule `cno_selection.asplund_line_set`, K added to LINE_SET_SELECTORS)**: the full
K_AGSS21 set (6938.8 + 11769.6 + 12522.1) on the one spectrum that covers all three, Kitt Peak 1984
molecfit, 3D NLTE: red-optical 5.096 +/- 0.071 and NIR 5.271 +/- 0.048, weighted **5.217 +/- 0.048**.
AGSS21: 5.07 +/- 0.03 (+0.147). Site PR #120.

| Set / band | Holding | 1D LTE | 1D NLTE | 3D NLTE |
|---|---|---|---|---|
| AGSS21 6938.8 (red-opt) | IAG | 5.126 | 5.090 | 5.125 |
| | KP Kurucz-2005 | 5.116 | 5.080 | 5.115 |
| | KP molecfit | 5.097 | 5.061 | 5.096 |
| AGSS21 11769+12522 (NIR) | CRIRES+ J | 5.234 | 5.155 | 5.216 |
| | KP molecfit | 5.290 | 5.211 | 5.271 |
| Graded, NIR (5 lines) | CRIRES+ J | 5.254 | 5.141 | -- |
| Graded, H (15163/15168) | CRIRES+ H rya1232 | 5.005 | 5.012 | -- |
| | CRIRES+ H rya1094 | 5.441 | 5.449 | -- |
| Graded, red-opt (5-6 lines) | IAG / KP | 5.41-5.45 | 5.10-5.30 | -- |
| Graded, VIS (5801 only) | KP x2 | 4.94 | 4.91 | -- |

Not published, with the measured reason:
* **near-UV** (KP x2): 5 K I lines measured, every one non-physical (2.8-7.4): no product.
* **K band** (CRIRES+ K): built, not in aggregate (no graded line survives).
* **7699 resonance**: 1D LTE 5.41 on every holding; with its own NLTE correction (-0.317) ~5.10,
  matching Reggiani+2019 (5.12) and Zhang+2006. In the red-optical graded pool.

### 5a. Line decisions (problem_children, 2026-12-16)
* **7664.899 EXCLUDE (TELLURIC_ADJACENT)**: same line, three corrected atlases, 4.097 / 4.826 / 5.193.
  Every literature study drops it.
* **8503.437 / 8505.107 FLAG**: +1 dex on all holdings; the observed features are 0.028-0.044 deep vs
  predicted <= 0.010 and the synthesis list holds nothing else there. Ca II 8498 wing tested and
  REFUTED (local continuum 0.98-1.01). Unidentified blend, cause unproven -> kept, flagged.
* **11690.220 / 11772.838 FLAG**: 5.4-5.9 vs 5.2-5.3 for the multiplet's other lines; the two strongest
  (saturated, VALD vdW only). Cause unproven -> kept, flagged.

### 5b. Open (measured, not acted on)
* **NIR runs +0.10-0.15 above AGSS21's MARCS LTE.** The catalogue holds CN 11769.94 (log gf -0.92,
  0.3 A redward) and CN 12523.33; Zhang+2006 name CN/C2 blends. NIR synthesis runs with molecules on.
  The CRIRES+ J 1D LTE (5.234) and AGSS21 1D LTE (5.09 mean of the two) differ by 0.14: flux vs
  intensity is the expected carrier (5c).
  Checked 2026-12-22: the NIR synthesis DOES carry CN (Turbospectrum `12C14N_1087-1320.bsyn`, incl.
  11769.941 log gf -0.917, and the 12523 CN lines; `use_molecules: true` for NIR), so the CN blend
  Zhang names on 11769 is modelled. There is NO C2 list above 950 nm, so the C2 blend Zhang names on
  12522 is not: a line-list gap (C2 Phillips/Ballik-Ramsay system), logged, not built for.
* **H band 15163/15168**: the two CRIRES+ H holdings disagree by 0.44 (rya1232 5.00, rya1094 5.44,
  stat 0.46 on rya1094 = the two lines disagree there). Holding-level, logged.
* The red-optical graded pool is pulled up by the flagged 8503/8505 pair (median of 5-6 lines).

### 5c. Asplund geometry (`--asplund-mu1`, Sirius, 2026-12-16)
The Liege mu=1 atlas stops at 10000 A, so only 6938.763 of the K_AGSS21 set can be measured at disk
centre. It fits A = 4.86 (A21 MARCS LTE 5.087) but is NOT DETECTED (z = 0.80 < 3, red chi2 59): the
line is ~3% deep and Liege noise carries it. Flux is published as measured (RYA-1350 rule); the
flux-vs-intensity offset for K cannot be priced from Liege. Record:
`data/results/orchestrator/budget/solar_K/asplund_mu1.json`.
