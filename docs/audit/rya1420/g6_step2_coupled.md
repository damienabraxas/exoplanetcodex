# RYA-1420 G6, step 2: letting light cross between columns in the oxygen solve

## The question

In step 1 the Bride solved oxygen in non-LTE in each column of the STAGGER solar snapshot on its own
(1.5D), then traced the emergent light through the full 3D cube. Light crossing between columns was in
the emergent spectrum but not in the populations. Step 2 puts it into the populations and asks how much
A(O) from the 777 triplet moves.

How others did it (Amarsi & Grevesse 2026 Sect. 2.5; Amarsi+2016 Sect. 3.3, Amarsi+2018a): full 3D
non-LTE with Balder/MULTI3D, short characteristics for the mean intensity and long characteristics
for the final spectrum, the snapshot downsampled horizontally by 3 and a reduced model atom. Amarsi+2016
found 1.5D vs 3D non-LTE differs by about 0.01 dex for the 777 triplet in the Sun.

## What was done

1. **Measure the 3D radiation field.** With one solver we computed the mean intensity of the three lines
   (J-bar) at every grid point twice: through the full 3D cube, and with every column kept on its own.
   24 ray directions, the same in both. Their ratio r = J-bar(3D) / J-bar(1.5D) is the effect of light
   crossing between columns.
2. **Put it into the solve.** Each column was re-solved with the absorption and stimulated-emission rates
   of the three 777 lines multiplied by r at each depth. Spontaneous emission is unchanged. All other
   transitions keep the column's own radiation field.
3. **Iterate.** New populations give new opacities, so r is measured again and the columns re-solved.
   Three rounds; each round re-traces the centre-to-limb spectrum.

1,600 columns (every second column of the 80 x 80 snapshot), 80-point log tau500 grid from -6 to +2.

## The 3D radiation field (1.5D populations)

J-bar(3D) / J-bar(1.5D), mean over the grid points in each depth range, 7771.9 line:

| log tau500 | -4 to -3.5 | -2.5 to -2 | -2 to -1.5 | -1.5 to 0 | below 0 |
|---|---|---|---|---|---|
| 1,600 columns | 1.045 | 1.032 | 1.022 | 1.013 to 1.016 | about 0.97 |

The 3D field is stronger in the layers where the line forms. With 400 columns the excess was smaller
(+2.8 % at the top), so the effect grows with horizontal resolution.

## Result

A(O) per line and angle after round 3 (Pereira+2009b Table 1 equivalent widths):

| line (air, A) | mu 0.999 | 0.793 | 0.608 | 0.424 | 0.197 |
|---|---|---|---|---|---|
| 7771.94 | 8.682 | 8.708 | 8.705 | 8.700 | 8.689 |
| 7774.17 | 8.687 | 8.708 | 8.702 | 8.698 | 8.687 |
| 7775.39 | 8.688 | 8.705 | 8.700 | 8.698 | 8.682 |
| **mean** | **8.686** | **8.707** | **8.702** | **8.699** | **8.686** |

Against step 1:

| | disc centre | mean | limb minus centre | scatter |
|---|---|---|---|---|
| columns on their own (step 1) | 8.679 | 8.693 | +0.011 | 0.009 |
| coupled, round 1 | 8.687 | 8.696 | -0.002 | 0.009 |
| coupled, round 2 | 8.686 | 8.696 | +0.001 | 0.009 |
| **coupled, round 3** | **8.686** | **8.696** | **0.000** | **0.009** |

Light crossing between columns raises A(O) by 0.007 dex at disc centre and 0.003 dex on average, and
removes the centre-to-limb trend. The size matches Amarsi+2016's 0.01 dex. The disc-centre value now
agrees with the G5 1.5D value (8.687, 400 columns) and with Amarsi (8.685).

## Convergence

| round | change in r from the round before: 90th percentile | largest |
|---|---|---|
| 1 | 0.052 | 0.18 |
| 2 | 0.018 | 0.13 |
| 3 | 0.006 | 0.075 |

The per-angle abundances changed by at most 0.003 dex between rounds 1 and 3 and by 0.001 between
rounds 2 and 3. A few grid points are still settling, but the abundance has converged.

## Checks

- **Same solver both ways:** a uniform cube gives r = 1; the tests also cover the weights, a
  thermalised cube, a uniform flow and horizontal mixing (`tests/test_bride_3d_mean_intensity_rya1420.py`).
- **No-change control:** re-solving a column from its own populations with r = 1 reproduces them to
  5e-8; with r applied it converges in 12 iterations.
- **Every round, every column converged** (1,600 of 1,600, none failed).

## Limits

- Only the 777 lines get the 3D radiation field. They carry the effect the abundance depends on; other
  oxygen lines keep the 1.5D field.
- The populations were solved at A(O) = 8.70 and the lines scaled for 8.6 and 8.8, as in step 1.
- Column (78,18), whose base does not reach log tau500 = +2, keeps its 1.5D populations (1 of 1,600).
- One snapshot. Several snapshots would test how much one moment of the granulation matters.
- Horizontal resolution: tested below, on the columns-on-their-own method; 1,600 columns is enough
  for the mean.

## Horizontal resolution: all 6,400 columns

Going from 400 to 1,600 columns moved the step-1 mean by -0.012 dex, more than the coupling itself.
So the step-1 method (columns on their own, 3D trace) was rerun on all 6,400 columns of the snapshot's
native 80 x 80 grid. The rule set before the run: if the mean moves by 0.003 dex or less, 1,600 columns
is enough and the coupled 1,600-column value stands.

| columns | mu 0.999 | 0.793 | 0.608 | 0.424 | 0.197 | mean | limb minus centre |
|---|---|---|---|---|---|---|---|
| 400 | | | | | | 8.705 | +0.020 |
| 1,600 | 8.679 | 8.702 | 8.699 | 8.698 | 8.690 | 8.693 | +0.011 |
| **6,400** | **8.677** | **8.707** | **8.697** | **8.694** | **8.684** | **8.692** | **+0.007** |

The mean moved by -0.001 dex: converged, so the coupled 1,600-column result stands (mean 8.696).
The single angles moved by up to 0.006 dex (+0.005 at mu 0.793, -0.006 at mu 0.197), so a single angle
carries about 0.006 dex of resolution uncertainty; the mean does not.

How the full grid was run:
- The 1,600 columns already solved are a subset of the 6,400 and were reused; the other 4,800 were solved
  the same way (`scripts/rya1420_native_res.sh`).
- Four columns do not span the -6 to +2 grid: three bases at log tau500 +1.94 to +1.99, and (21,8),
  whose top is at -5.85. They were solved on their native 240 layers and their departure coefficients
  moved to the grid (`--native-fallback`, recorded in each file).
- The 80 x 80 cube does not fit in memory in one piece, so the trace runs in six wavelength pieces, each
  with a margin wider than the largest Doppler shift in the cube. On the 1,600-column cube this
  reproduces the one-piece trace to 1e-5 in equivalent width.

## Where it lives

- Code: `pipeline/bride_3d_synthesis.py` (`mean_line_intensity`), `pipeline/bride_columns.py`
  (`radiative_rate_correction`, `rate_scale`), `scripts/rya1420_jbar.py`, `scripts/rya1420_rate_scale.py`,
  `scripts/rya1420_coupled_rounds.sh`, `scripts/rya1420_lanes.sh`.
- Mac runs: `~/codex/bride_mac_checks/rya1420-jbar-s2`, `rya1420-jbar-s4`, `rya1420-coupled`
  (`rounds.log`; `trace_r3/summary.json` is the result), `rya1420-native-80x80` (6,400 columns,
  `trace/summary.json`), `rya1420-chunk-validation`.

Experimental. No product or grid change.
