# RYA-1282 — background-line haze: absorption vs scattering, and the solar 777 nm centre-to-limb test (2026-12-02)

Experimental. Nothing in the grid, the O41f binary or any product was changed.

## Question

The haze grid (PR #647) adds UV metal-line opacity as pure absorption (S = B). MULTI 2.3, and so
Gerber+2023, splits it into absorption and scattering with the van Regemorter photon-destruction
probability. Which is right, does it matter, and does either beat v1 against the Sun?

## Literature (local copies)

| Source | Background lines | Note |
|---|---|---|
| Amarsi+2016, 3D NLTE O (`stv2608.pdf`, Sect. 2.3) | pure absorption, LTE | "pre-computed, in pure absorption and assuming LTE" |
| Amarsi+2020 GALAH grids (Sect. 2.4) | DR3: pure absorption; published grids: van Regemorter split | measured: O I lines ≤ 0.01 dex |
| Lind & Amarsi 2024 review (Sect. 2.3.5) | recommends ε = 1 | van Regemorter "probably underestimates" ε (no H collisions); coherent scattering a poor approximation for weak lines |
| MULTI 2.3 / Gerber+2023 (Bergemann+2019) | van Regemorter split, ISCAT = 1 | |
| Bergemann+2021 solar O | — | O I statistical equilibrium "not sensitive to line blanketing" (Sun) |

## Solver change: full scattering operator

With the van Regemorter split the UV albedo is ~1 over many decades of depth; the diagonal ALI
did not converge (11-20: dJ 1e-4 after 3000 formal solutions). `bride_columns.scattering_operator_inverse`
builds the full linear short-characteristic operator per wavelength (56 × 56) including the cap;
`column_context(..., scattering_operator='full')` uses it as a Newton step on J, with Ng on top
(the linear operator differs slightly from the Besser formal solution and leaves one slow mode,
rate 0.85, top of the Ly-α wing, albedo 0.997). Convergence is still judged on the actual formal
solution, so the fixed point is unchanged:

* MARCS 5750/3.5/−2 LTE: 35 formal solutions (full + Ng) vs 63 (diagonal + Ng), J equal to 1e-8;
  the operator's diagonal equals `scattering_lambda_star` (test
  `test_full_scattering_operator_matches_the_diagonal_and_keeps_the_fixed_point`).
* Solar 5750/4.5/0, haze as absorption: full vs grid record 1.2e-13 dex.

Default stays `'diagonal'` (grid path unchanged).

Provenance note: Ng was enabled with the full operator at 12:19:40 while the node batch ran; the
first three nodes (p5750 −1.5, p6250 −1.5, s5000 0.0) ran full without Ng, the rest with it.
Same fixed point either way. s6250/1.0/−1.0 failed with Ng (J 2.3e-8, cap stalled at 4.1e-5 after
3000) and was re-run without radiation Ng (converged, 1785 formal solutions).

## 1. Absorption vs scattering (haze grid nodes)

`scripts/rya1282_haze_scattering_test.py` / `_compare.py`; outputs
`~/codex/bride_mac_checks/rya1282-haze-scattering/`. Max |Δ log b| over the 777 levels
(3s ⁵S, 3p ⁵P), log τ500 −3…0, scattering minus absorption:

| Node | A(O) | max |Δ log b| |
|---|---|---|
| p5750/4.5/0.0 (Sun-like) | 8.8 | 0.0001 |
| p5750/4.5/−1.5 | 7.5 | 0.0003 |
| p6250/4.0/−1.5 | 7.5 | 0.0018 |
| s5000/2.5/0.0 | 8.8 | 0.0001 |
| s4500/1.5/−1.5 | 7.5 | 0.0001 |
| s6250/1.0/−1.0 | 8.0 | 0.0105 |
| s6750/1.0/+0.5 | 9.3 | 0.0041 |
| s7000/1.5/+0.5 | 9.1 | 0.0036 |

Confirms Amarsi+2020 (≤ 0.01 dex) in the Bride. Absorption-only (Lind & Amarsi's recommendation)
stays. The split is not the source of the remaining Bride–Gerber gap in hot giants.

## 2. The Sun: O I 777 triplet centre-to-limb (Pereira+2009b Table 1)

`scripts/rya1282_solar_o777_clv.py`; outputs `~/codex/bride_mac_checks/rya1282-solar-clv/`.
Observed EW → A(O) per line and μ; 1D, ξ = 1.0 km/s (Pereira's 1D setting); synthesis from each
arm's own O populations (O lines + continuum; haze acts through the populations). A flat A(O)
across the disk = correct line formation. Mean over the three lines:

| Model | Arm | μ 0.999 | 0.793 | 0.608 | 0.424 | 0.197 | limb − centre | mean |
|---|---|---|---|---|---|---|---|---|
| HM74 | LTE | 8.836 | 8.891 | 8.927 | 9.015 | 9.247 | +0.410 | 8.983 |
| HM74 | Bride, no haze (v1) | 8.725 | 8.749 | 8.744 | 8.760 | 8.797 | +0.072 | 8.755 |
| HM74 | haze, absorption | 8.723 | 8.747 | 8.741 | 8.757 | 8.794 | +0.071 | 8.752 |
| HM74 | haze, scattering | 8.724 | 8.747 | 8.742 | 8.758 | 8.794 | +0.071 | 8.753 |
| MARCS | LTE | 8.787 | 8.872 | 8.950 | > 9.0 | > 9.0 | — | — |
| MARCS | Bride, no haze | 8.710 | 8.770 | 8.810 | 8.880 | 8.971 | +0.261 | 8.828 |
| MARCS | haze, absorption | 8.708 | 8.768 | 8.807 | 8.876 | 8.967 | +0.259 | 8.825 |
| MARCS | haze, scattering | 8.708 | 8.768 | 8.808 | 8.877 | 8.968 | +0.259 | 8.826 |

Findings:

1. The Bride's NLTE removes most of the LTE failure (HM74: 0.41 → 0.07 dex across the disk).
2. In the Sun the haze, either way, moves A(O) by ≤ 0.003 dex: the solar test cannot tell v1 from
   the haze grid. This agrees with Bergemann+2021 for the Sun; the haze matters in hot giants
   (0.18 dex at s6750/1.0/+0.5, 11-20), which the Sun cannot test.
3. MARCS 1D fails the centre-to-limb test (0.26 dex), as Pereira found for every S_H; HM74 is
   the 1D model to use for this referee.
4. Remaining HM74 trend: +0.07 dex, mostly at μ = 0.2 (+0.07 vs μ = 1, per line 0.05–0.09).
   Pereira flatten it in HM74 with Drawin × S_H = 0.85. The Bride atom (O41f) carries its own
   O+H collision data (tabulated: 302 CH + 24 CH0 entries, no Drawin recipe); this residual
   points at the atom (H collisions) and at 1D, not at the haze.

## Next

* The haze can only be judged by stars where it matters (hot/low-g giants, metal-poor): a
  stellar benchmark with 777 measurements, not the Sun.
* The solar residual (+0.07 dex limb) is the target for atom work: an O+H collision comparison
  on HM74 (O41f vs Drawin S_H 0.85 vs Barklem/Belyaev quantum rates), then 1.5D on the held
  STAGGER snapshot (disk centre) for the 3D part.

## 3. O+H collision sensitivity on HM74 (12-02)

Same test, Bride without haze, every tabulated O+H rate (CH, CH0: Barklem + Kaulakys co-added)
scaled by a factor (env `CLV_H_SCALE`; ×0 is refused by the CH0 log interpolation, so ×1e-4
stands for "none"). A(O) per μ, mean of the three lines:

| O+H × | μ 0.999 | 0.793 | 0.608 | 0.424 | 0.197 | limb − centre | σ (15 points) | mean |
|---|---|---|---|---|---|---|---|---|
| 1e-4 | 8.639 | 8.648 | 8.629 | 8.628 | 8.650 | +0.011 | 0.025 | 8.639 |
| 0.1 | 8.656 | 8.668 | 8.651 | 8.653 | 8.675 | +0.019 | 0.017 | 8.661 |
| 0.25 | 8.674 | 8.688 | 8.674 | 8.679 | 8.703 | +0.029 | 0.014 | 8.684 |
| 0.5 | 8.696 | 8.714 | 8.703 | 8.713 | 8.741 | +0.045 | 0.017 | 8.714 |
| **1 (atom as is)** | 8.725 | 8.749 | 8.744 | 8.760 | 8.797 | +0.072 | 0.025 | 8.755 |
| 2 | 8.756 | 8.786 | 8.789 | 8.818 | 8.874 | +0.118 | 0.040 | 8.805 |
| 4 | 8.784 | 8.821 | 8.833 | 8.876 | 8.961 | +0.178 | 0.062 | 8.855 |

* In 1D HM74 the trend shrinks monotonically as H collisions weaken but never reaches zero, even
  with none (+0.011); the tightest scatter is at ×0.25 (σ 0.014, mean 8.684).
* Amarsi+2018a (`Reference documents/1803.10531.pdf`) used these rates unscaled in full 3D NLTE
  and found the same data flat to 0.02 dex (8.69 ± 0.03), with a pronounced difference between
  their ⟨3D⟩ and full-3D trends. So a 1D calibration of the O+H rates would compensate for the
  atmosphere, not correct the atom: **no scaling is proposed**. The atom stays as is.
* To beat the available models on the Sun the Bride needs the 3D test: the G5 1.5D path gives
  disk centre on the held STAGGER snapshot; the limb needs inclined rays through the 3D cube (G6).

## 4. 3D disk centre: Bride G5 1.5D on the STAGGER snapshot (12-03)

`scripts/rya1282_stagger_disc_centre.py` (run from a frozen detached worktree at 1e83087e) and
`_compare.py`; outputs `~/codex/bride_mac_checks/rya1282-stagger-disc-centre/`. 100 columns of
t5777g44m0005_00091 (stride 8, 10 × 10), each solved as a plane-parallel NLTE column (O41f, no
haze, vertical velocity kept, vturb 0, 80-point log τ500 grid −6…+2, collisions above 10 kK by
the declared `loglin` rule) at A(O) 8.6, 8.7, 8.8; mu = 1 intensities averaged over the columns
before the EW; Pereira+2009b mu = 0.999 EWs inverted. 300/300 solves converged (≤ 72 iterations,
~45 s each with 4 workers).

| | 7771.9 | 7774.2 | 7775.4 | mean |
|---|---|---|---|---|
| Bride 1.5D NLTE | 8.673 | 8.678 | 8.678 | **8.676** |
| Bride 1.5D LTE | > 8.8 | 8.797 | 8.777 | ≈ 8.79 |
| Bride 1D HM74 NLTE (Sect. 2) | | | | 8.725 |
| Amarsi+2018a full 3D NLTE, disk centre (trend line) | | | | 8.685 |

* The three lines agree to 0.005 dex (1D HM74: 0.03 spread at disk centre), and the result is
  0.009 dex from Amarsi's full-3D disk-centre value with the same O+H rates.
* Column sampling: bootstrap σ over the 100 columns 0.021 dex; the four interleaved 25-column
  quarters give 8.645–8.730. The 100-column mean is therefore good to about ±0.02; a denser
  sample (stride 4, 400 columns) would halve that.
* Not yet tested: the 80-point grid against the native 240 layers, `clamp` vs `loglin`, and
  1.5D vs full 3D at mu = 1 (horizontal transfer). The limb needs G6 (RYA-1420).

### 4b. Checks (12-07): 400 columns, native depth grid, collision extension

Same runner (frozen worktree at 5af85711, options `--stride/--offset/--columns/--npts 0/--extension`).

| Check | Columns | A(O) mean (7771.9 / 7774.2 / 7775.4) | Compared with |
|---|---|---|---|
| Stride 4 (20 × 20, includes the 100) | 400 | **8.687** (8.683 / 8.688 / 8.689); bootstrap σ 0.011; quarters 8.667–8.698 | 100 columns: 8.676 ± 0.021 |
| Native 240 layers vs 80-point grid, same columns, `loglin` | 19 | 8.727 vs 8.727; mean EWs equal to ≤ 0.02 mA, per column ≤ 0.2 mA | — |
| `clamp` vs `loglin` collision extension, same columns, 80 points | 20 | 8.703 vs 8.703 (17 of 20 columns pass 10 kK, max 11.2 kK) | — |
| LTE, 400 columns | 400 | ≈ 8.79 (7771.9 above the 8.8 grid edge) | NLTE − LTE ≈ −0.10 |

* **Bride 1.5D disk centre: A(O) = 8.687 ± 0.011 (sampling)**, against Amarsi+2018a full 3D NLTE
  8.685 at disk centre with the same O+H rates. The three lines agree to 0.006 dex.
* The 80-point log τ grid and the collision-extension rule each move the answer by < 0.001 dex.
* Native-grid column (52, 28) did not converge at A(O) 8.7 and 8.8 within the 3600 s budget (it
  converged at 8.6 in 76 iterations, and on the 80-point grid at all three); left out of the paired
  comparison (19 columns). A native-grid convergence issue for one hot column, not a result change.
* Still open: horizontal transfer at mu = 1 (1.5D vs full 3D) and the limb, both G6 (RYA-1420).
  The 20-column subsets differ from the 400-column mean by up to 0.04 dex: use ≥ 100 columns.
