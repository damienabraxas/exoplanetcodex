# RYA-1436 v2: Fe I spectroscopic (s0) orbitals

**Status:** HOLD. This is a report, not a model for adoption. Step 2 of `literature_and_sizing_v1.md` is done.

- **Driver:** `scripts/rya1436_fe1_s0_v2.py`. The final schema is `rya1436.fe1-s0-v2h`.
- **Report:** `scripts/rya1436_fe1_s0_report.py`.
- **Data:** `data/audit/rya1436/fe1_s0_v2h/`. This holds the receipt, the label files of each CI step, and `report/`.
- **Sirius run:** `/mnt/codex-data/codex/rya1436/runs/fe1_s0_v2h`, with evidence in `evidence/fe1_s0_driver_v2h`. The whole sequence takes 35 s.

## What was built

- **Core:** the Ar core.
- **Grid:** the half grid, H = 0.03125 and N = 439, with the first point at exp(−65/16)/Z.
- **Convergence:** the strict criterion (ACCY 6e−8) with the strict rmcdhf build.
- **Nucleus:** a point nucleus.

| step | list | CSFs | varied | result |
|---|---|---|---|---|
| even MR | 3d⁶4s², 3d⁷4s, 3d⁸ (EOL, all 81 levels) | 81 | 1s–3p, 3d, 4s | 4s ε 0.260 Ha (NIST 0.290, −10%) |
| 5s | 3d⁶(⁵D)4s(⁶D)5s series, 10 levels | 118 | 5s, method 1 | 0.0951 (−0.2%) |
| 4d | 3d⁶(⁵D)4s(⁶D)4d series, 42 levels, seeded | 542 | 4d, method 1 | 0.0577 (−5.5%) |
| even CI | all 5 configurations | 759 | none | |
| odd 4p (*shared*) | 3d⁶4s4p, 3d⁷4p (EOL, 470 levels) | 470 | 4p | 0.157 (−22%) |
| odd 4p (*own*) | same list, started from the shared 4p | 470 | 3d, 4s, 4p | 4p 0.143 (−29%); 3d 0.60, 4s 0.35 |
| 5p | 3d⁶(⁵D)4s(⁶D)5p series, 28 levels, seeded | 350 | 5p, method 1 | 0.0614 (−6%); own variant −9% |
| odd CI | 3 configurations | 830 | none | |

Every varied step passed three gates:

- strict convergence;
- the node count NNP = n − l − 1;
- an orbital energy within 30% of the NIST binding of its 3d⁶(⁵D)4s(⁶D)nl series.

E1 was computed between the even CI and each odd CI, in both gauges. That is 278,611 lines per variant.

## Failures along the way, each kept

| run | failure | fix |
|---|---|---|
| v2 | 1s stalled at 1.8e−6. The grid first point exp(−65/16)/8 was copied from O. | Use GRASP's own exp(−65/16)/Z. |
| v2b | A 105-level list overflowed rmcdhf's input line. | Give level lists as ranges, `1-105`. |
| v2c | 4d on all 552 levels of 3d⁶4s4d did not converge. | Optimise a Rydberg orbital on its lowest-parent series only, as in O. |
| v2d | 4d fell into the inner well of the d-electron double-well potential. Method 1 diverged, method 3 gave roots with NNP 2 or 4, and a hydrogenic start was worse (diagnostics in `~/scratch/rya1436/diag_4d_*`). | **Seed stage:** optimise on the pure top-J levels of the series, where 4d converges to 0.0604 Ha. Copy the j = l+½ shape into both j components. The full series then converges, and methods 1 and 3 reach the same root. |
| v2e | In the *own* variant, 4p started from Thomas-Fermi and collapsed to an NNP-9 root, which dragged 3d and 4s off. | *Own* starts from the shared-core 4p. |
| v2f | rtransition with lsj.lbl files stops at the 101st level of a block. Its 3-digit level field fuses with the file tag; the label energies agree to 1e−9 Ha. The shared `transitions()` guard accepted the partial `.t`. | Rerun rtransition on a copy without the label files, and label levels downstream by (Pos, J). |
| v2g | The copy kept the old rtransition records, and `timed()` refused to overwrite them. | Drop those records from the copy. **v2h reproduces v2f byte for byte**: identical gates, labels and E1 tables. |

## Levels against NIST (`report/levels_*.csv`)

Levels are matched within groups of (configuration, J, 2S+1), plus L except in 3d⁶4s4p, where NIST couples 4s4p first. Within each group they are aligned by an order-preserving dynamic program. 459 NIST levels were mapped.

- **Ground:** a ⁵D₄ is the model ground, with the a ⁵D fine structure 506/858/1083/1193 cm⁻¹ (NIST 416/704/888/978).
- **a ⁵F:** 4551 cm⁻¹ against NIST 6928.

| configuration | n | ΔE median (shared) | σ_MAD | ΔE median (own) |
|---|---|---|---|---|
| 3d⁶4s² | 15 | +651 | 830 | same |
| 3d⁷4s | 33 | +2544 | 2881 | same |
| 3d⁸ | 6 | **+64 034** | 6542 | same |
| 3d⁶4s5s | 18 | −2448 | 2718 | same |
| 3d⁶4s4d | 65 | −2169 | 1695 | same |
| 3d⁶4s4p* | 194 | −2978 | 2633 | **−16 315** |
| 3d⁷4p* | 80 | −3877 | 3135 | **+8669** |
| 3d⁶4s5p* | 48 | −1543 | 2768 | −20 135 |

- **3d⁸ is truly misplaced:** the pure 3d⁸ c ³F lies at 92,700 cm⁻¹ against NIST 32,874. Without 3d correlation, Dirac-Fock puts the 3dⁿ⁺² configuration far too high. Correlation (step 3) has to fix this, and it is the largest single error.
- **The shared core wins on the parity balance.** This is the same lesson as O v96.
  - *Shared:* the odd configurations sit within 1500–3900 cm⁻¹ of NIST.
  - *Own:* re-optimising 3d and 4s on the odd list moves the two odd configurations by −16,000 and +9,000 cm⁻¹ in opposite directions.

## E1 against the lab gf (`report/e1_lab_*.csv`)

The lab set has 465 lines: Den Hartog 2014, Ruffoni 2014 and Belmonte 2017. Of these, 352 match model levels (348 in the *own* variant). 113 do not:

- 76 need 3d⁷5s;
- 13 need 3d⁷4d;
- the rest could not be aligned.

Both missing configurations belong in the next layer.

| family (lower – upper) | n | Δlog gf (B), shared | σ_MAD | own | σ_MAD |
|---|---|---|---|---|---|
| 3d⁶4s4p – 3d⁶4s5s | 103 | −0.13 | **0.21** | +0.12 | 0.25 |
| 3d⁶4s4p – 3d⁶4s4d | 106 | −0.18 | 1.03 | +0.10 | 0.78 |
| 3d⁷4s – 3d⁶4s4p | 55 | −1.07 | 1.87 | −1.89 | 1.82 |
| 3d⁷4s – 3d⁷4p | 27 | −0.07 | 0.82 | −0.66 | 1.33 |
| 3d⁷4p – 3d⁶4s5s | 24 | −0.48 | 0.53 | −0.10 | 0.59 |
| 3d⁶4s² – 3d⁶4s4p | 21 | −0.27 | 1.97 | −0.93 | 0.77 |
| 3d⁶4s² – 3d⁷4p | 10 | +0.05 | 0.91 | +0.09 | 0.65 |
| **all** | 352 | **−0.25** | **0.90** | −0.09 | 0.93 |

The median |B − C| gauge difference is 0.15 dex for *shared* and 0.59 dex for *own*.

**Reading.**

- **One clean family:** the single-electron 4p → 5s family, where both levels are well described by one configuration, is already at σ 0.21 dex. That matches Kurucz's 0.20 dex against the same lab set (RYA-1354 calibration), using no observed data at all.
- **The large scatter** is where configuration mixing and 3d correlation matter, as the literature predicts. The worst cases are 3d⁷4s – 3d⁶4s4p (a 3d → 4p jump with 4s change) and lines reaching mixed 3d⁶4s4d levels. Dirac-Fock cannot do these.
- **The shared variant is the base for step 3.** It has the better energies and a 4× smaller gauge spread.

## Next step (needs Ryan's go)

**Step 3:** valence correlation layers, then RCI on the *shared* base.

- Add 3d⁷5s and 3d⁷4d to the even list.
- The sizing is in `literature_and_sizing_v1.md`: Fe I odd n5 is 46k CSFs, and n6 is 179k CSFs with a floor of about 24 h.
- A 3p core-valence layer follows after that.
