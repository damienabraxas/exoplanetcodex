# RYA-734 — the blends leg, ORCH-wide (2026-12-28)

Ryan, 12-28: "extend the blends leg ORCH-wide and rerun K and Li, but only the lines that
need it, this is a patch not a full run".

## Method

The RYA-1230 blends leg (N I: the same fit with A(C) offset, so the CN inside the profile
moves and nothing else does), made general in `pipeline/blend_leg.py`:

1. Blenders of a line = every other element with a line in the band's synthesis list inside
   the fit window, plus C, N, O when the band synthesises molecules (CH, CN, C2, CO, NH, OH).
2. Each blender is offset by its Asplund, Amarsi & Grevesse 2021 Table 2 sigma
   (`data/reference/agss21_table2/`, transcribed from the local PDF).
3. The shift of the fitted abundance is the chi2 fit's first-order response:
   dA = −Σ g·Δf / Σ g², g = ∂f/∂A over the fit window, at the line's own fitted abundance.
4. Product term = paired shift of the product per blender (features and median formed as
   the product is), summed in quadrature → `blends` MEASURED in the RYA-587 budget.

Per-line responses: `data/reference/blend_leg/solar_K.csv`, `solar_Li.csv`. The budget step
(`scripts/rya1230_cno_budget.build`) now measures any pool line missing from the table, so
every element's next run carries the term. Finished elements are untouched until the re-audit.

**Positive control** (real paired ORCH refits, K I 7956.824, KP 2005, one-line set):

| offset | refit dA | first-order dA |
|---|---|---|
| A(N) ± 0.07 | −0.169 | −0.152 |
| A(C) ± 0.04 | −0.093 | −0.087 |

Nominal refit reproduces the stored 6.360. Linear response is within ~10% of the refit.

## Patch

`scripts/rya734_restamp_blends.py`: 102 K and 18 Li live products restamped from their own
per-line files (each file must reproduce the product's A). No cell re-run; no A changed; the
published Asplund sigma does not include a blends term and did not change. K v1.259 → 1.260,
Li v1.66 → 1.67.

## Result (per line, KP 2005 unless noted)

| line (Å) | fitted A | blend σ | dominant |
|---|---|---|---|
| 7956.824 | 6.36 | 0.175 | CN (N −0.152, C −0.087) |
| 8078.103 | 5.75 | 0.095 | CN, Fe I |
| 7866.039 | 5.78 | 0.068 | CN |
| 8505.107 | 6.17 | 0.057 (IAG 0.078) | CN |
| 5801.749 | 4.94 | 0.052 | C |
| 8904.010 | 5.49 | 0.039 | CN |
| 7777.672 | 6.46 | 0.042 | CN |
| 4044.143 (violet) | 5.04–5.38 | 0.024–0.035 | Fe I |
| 8503.437 | 6.16 | 0.011 | CN |
| 13397.062 (J-edge) | 6.57 | 0.009 | Si |
| 13377.794 (J-edge) | 6.06 | 0.000 | none modelled |
| 6911 / 6938 / 7699 | 5.0–5.4 | 0.003–0.006 | — |
| NIR / H lines | | ≤ 0.011 | — |
| Li 6707.764 | 0.95–0.97 | 0.013 | CN |

## Finding

The known blends, priced at their abundance uncertainties, move the high lines by
0.01–0.18 dex. Those lines read 1.0–1.5 dex above 5.07. The modelled blends therefore
cannot account for the excess: the extra absorption at 7956, 8503, 8505, 8904 (0.6–0.9% of
the continuum after the full atomic + molecular synthesis) and at 13377 (2.2%, nothing in
any list) is absorption the line lists do not contain. The leg prices what is modelled; it
cannot price what is missing.
