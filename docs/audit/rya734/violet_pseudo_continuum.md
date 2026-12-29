# RYA-734 — the violet strip's pseudo-continuum term (and the near-UV's)

Ryan 2026-12-28: "yes on 1 of course" (the violet budget fix, Mn included).

## The defect

1. The violet gap band (3780–4200 Å; Mn, K, Li) named `policy: VIS`, so its products were
   priced as if the continuum were observed. It is not: the strip's measured envelope sits at
   median 0.600 (Kitt Peak) / 0.609 (HARPS), the near-UV's 0.607, under the Ca II H and K wings
   and the CN 3883 band.
2. Wider: the budget generator (`scripts/rya1230_cno_budget.py`) wrote `pseudo_continuum` N/A
   ("outside the near-UV the continuum is observed") on **every** product, near-UV ones
   included. Only the two RYA-1226 Fe near-UV products carried RYA-846's measured 0.0710.

## The fix (one method, ORCH-wide)

* `pipeline/band_policy.GAP_POLICIES`: a measured `violet` policy (pseudo-continuum,
  synthesis only); `config/synth_bands.yaml` names it. `resolve()` never returns it; only the
  gap band's own elements get it through `resolve_window`.
* The generator decides by regime (`resolve_window`), not band name. In a pseudo-continuum
  regime it measures RYA-846's term at the product's own lines and holding
  (`pipeline/pseudo_continuum_leg.py`):

  term = median per-line lever × sqrt(rms(p90 ratio − 1)² − Wallace internal²)

  * p90 ratio: Wallace+2011 (NSO, an independent reduction) over this holding, 10 Å bin at
    each line — RYA-846's `sigma_at_the_lines`.
  * Wallace internal: its own two regions over their overlap (near-UV 5/6, violet 4/5),
    removed in quadrature so a product is not charged for the comparison atlas's noise.
  * lever: the fit's first-order response to a continuum scale (1+δ), per line, at the line's
    1D-LTE A (the blends leg's projection; the fit does not renormalise in these regimes).
  * It does not average down with more lines (band_policy's near-UV note).
* `scripts/rya734_restamp_pseudo_continuum.py` applies it to the live products without
  re-running a cell (deltas on Sirius, levers on the Mac, restamp).

The term is a RYA-587 component; the published Asplund sigma (measurement ⊕ ½3D ⊕ NLTE) does
not include it, so no published sigma and no abundance moves.

## Controls

| control | this code | reference |
|---|---|---|
| Wallace internal, near-UV (reg5/reg6, 3200–3524 Å) | 0.040711 | RYA-846 0.040714 |
| σ_δ at RYA-846's 40 Fe I product lines (KP 1984 lm atlas) | 0.049380, median ratio 1.029024 | RYA-846 0.049381, 1.029024 |
| first-order lever, same 40 lines | median 2.28, mean 2.43 | RYA-841 refits: 2.42 all lines |
| first-order lever, RYA-841's 28 linear lines | median 2.66 | RYA-841 2.54 (per-line correlation 0.35: refits are noisy) |

Wallace internal, violet (reg4/reg5, 3818–4106 Å): 0.0322 (28 bins).

## Measured disagreement at the pool lines (rms p90 ratio − 1)

| band | holding | rms | note |
|---|---|---|---|
| near-UV | KP 1984 (molecfit holding, `lm` atlas) | 0.052 | RYA-846's atlas |
| near-UV | KP Kurucz 2005 | 0.121 | the 2005 renormalisation sits ~8% off Wallace |
| violet | HARPS | 0.112 | K I 4044: 1.101 |
| violet | KP Kurucz 2005 | 0.033 | |
| violet | KP 1984 | 0.016 | below Wallace's own 0.032: nets to 0 |

## Result

Restamped, no cell re-run, no abundance or Asplund sigma changed (verified field by field):
Mn 1.1408 -> 1.1409 (251 products), K -> 1.288 (12 violet products). Li has no violet product.

| band | holding | n | pseudo_continuum (dex) min / median / max |
|---|---|---|---|
| Mn near-UV | KP 1984 | 56 | 0.000 / 0.076 / 0.160 |
| Mn near-UV | KP Kurucz 2005 | 56 | 0.240 / 0.343 / 0.381 |
| Mn violet | HARPS | 41 | 0.158 / 0.318 / 0.538 |
| Mn violet | KP Kurucz 2005 | 49 | 0.000 / 0.000 / 0.083 |
| Mn violet | KP 1984 | 49 | 0 |
| K violet (4044.143) | HARPS | 4 | 0.279 |
| K violet (4044.143) | KP 1984 / Kurucz 2005 | 8 | 0 |

Mn near-UV on KP 1984 (median 0.076) sits beside RYA-846's 0.071 for Fe on the same atlas.
The Kurucz-2005 near-UV and the HARPS violet carry the large terms because their
normalisations disagree with Wallace by 12% and 11% at the lines: a property of those
reductions, which this term now states instead of N/A.

Near-UV levers were measured against the near-UV synthesis list whose window fingerprints
match the ledger's record for the K and Mn cells (dbb295b9 / fbb7ee89); a first pass on a list
rebuilt from an older VALD extract gave the same medians to 3 decimals and was discarded.

## Owed (finished elements, not touched)

Fe (25) and Ti (48) near-UV products still carry the old N/A: `finished_element_reaudit.md`
item 2.
