# RYA-1420 G6, step 1: the O I 777 triplet traced through the 3D Sun

## What was done

The Bride solved oxygen in non-LTE on every second column of the STAGGER solar snapshot
(`t5777g44m0005_00091_80x80x240`), 1,600 columns in all, each column treated on its own (1.5D).
We then took the oxygen line opacity of every column and traced light through the whole 3D cube
along inclined rays, at the five viewing angles (mu) of Pereira, Asplund & Kiselman 2009b, averaged
over four azimuths. The line-of-sight velocities are projected onto each ray, so the horizontal gas flows
are included. For each line and each angle we found the oxygen abundance that matches the observed
equivalent width.

What this step does NOT yet do: the oxygen populations are still those of separate columns. Light
crossing from one column to its neighbour is included in the emergent spectrum, but not yet in the
statistical equilibrium. That coupling is the next step of G6.

## Result

A(O) from each line at each angle (Pereira+2009b Table 1 equivalent widths):

| line (air, A) | mu 0.999 | 0.793 | 0.608 | 0.424 | 0.197 |
|---|---|---|---|---|---|
| 7771.94 | 8.675 | 8.703 | 8.701 | 8.700 | 8.692 |
| 7774.17 | 8.680 | 8.703 | 8.699 | 8.698 | 8.690 |
| 7775.39 | 8.681 | 8.699 | 8.697 | 8.698 | 8.686 |
| **mean** | **8.679** | **8.702** | **8.699** | **8.698** | **8.690** |

Mean A(O) = 8.693, scatter 0.009 dex; the limb minus disc-centre difference is +0.011 dex.

How flat the abundance is from centre to limb (the test of the model, target 0.02 dex from Amarsi+2018a):

| model | limb minus centre |
|---|---|
| 1D LTE (HM74) | 0.41 dex |
| Bride 1D non-LTE (HM74) | 0.07 dex |
| Bride non-LTE on STAGGER, 400 columns | 0.020 dex |
| **Bride non-LTE on STAGGER, 1,600 columns** | **0.011 dex** |

Amarsi+2018a (full 3D non-LTE) found A(O) = 8.69 +/- 0.03 with the triplet flat to 0.02 dex.

## Checks

- **Homogeneous limit (gate 1):** a horizontally uniform cube built from the MARCS solar model
  reproduces Lightweaver's own 1D emergent spectrum to 0.18 % in equivalent width or better at every mu.
- **Disc centre (gate 2):** 8.679 here against the G5 1.5D disc-centre value 8.687 (400 columns).
- **Resolution:** going from 400 to 1,600 columns moved the mean by -0.012 dex and halved the
  limb-centre difference, so the result is converging.
- **Populations at one abundance:** populations were solved at A(O) = 8.70 and reused for 8.6 and 8.8.
  On 19 test columns this changes the equivalent widths by 0.3 %, far below the fitted range.
- **80-point depth grid vs native layers:** 0.1 % in equivalent width on the same 19 columns.
- **Column (78,18):** its base only reaches log tau500 = +1.84, short of the +2 the 80-point grid
  needs. It was solved on its native 240 layers instead, and its departure coefficients put on the
  standard grid; below +1.84 they are held at the deepest value, which is exactly 1. The file records this.

## Where it lives

- Code: `pipeline/bride_3d_synthesis.py`, `scripts/rya1420_extract_opacity.py`,
  `scripts/rya1420_trace_cube.py`, `scripts/rya1420_validate_tracer.py`.
- Mac runs: `~/codex/bride_mac_checks/rya1420-stagger-40x40-pops` (populations),
  `rya1420-extract` (opacities), `rya1420-trace-s2` (this result, `summary.json`),
  `rya1420-trace-s4` (the 400-column run), `rya1420-tracer-validation` (checks).

Experimental. No product or grid change.
