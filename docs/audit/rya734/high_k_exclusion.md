# RYA-734 — the high K lines: noted, not in the product

Ryan 2026-12-28: "note the lines but dont include them in the product. The can be explored
further in our final pdf of each appendix for that element."

## Which lines, and why each one

The blends leg (`blend_leg.md`) showed the modelled blends move these lines by 0.01–0.18 dex
against a 1.0–1.5 dex excess. The per-line test that separates them from the clean lines: at
A(K) = 5.07 (AGSS21), what share of the observed core absorption that the full atomic +
molecular synthesis leaves unexplained does the K line itself supply? (core = ±0.02 Å, each
spectrum against its own window p95; KP Kurucz-2005 and IAG.)

| line (Å) | K line at 5.07 | observed core KP / IAG | K share KP / IAG | cause |
|---|---|---|---|---|
| 7686.785 | 0.01% | 0.44 / 0.33% | 0.03 / 0.04 | absorber not in any list |
| 7777.672 | 0.01% | 0.20 / 0.17% | 0.06 / 0.07 | absorber not in any list |
| 7866.039 | 0.04% | 0.25 / 0.07% | 0.33 / — (IAG no deeper than synthesis without K) | absorber not in any list |
| 7956.824 | 0.06% | 1.98 / 2.12% | 0.10 / 0.08 | absorber not in any list |
| 8078.103 | 0.13% | 1.00 / 1.09% | — (no deeper than synthesis without K) | Fe I 8078.180 missing from the synthesis list |
| 8503.437 | 0.34% | 1.63 / 1.35% | 0.25 / 0.31 | absorber not in any list |
| 8505.107 | 0.28% | 3.48 / 3.45% | 0.25 / 0.26 | absorber not in any list |
| 8904.010 | 0.51% | 1.86 / 1.57% | 0.38 / 0.49 | uncatalogued feature |
| 13377.794 | — | 2.2% (CRIRES+ J) | — | uncatalogued feature, no modelled blender |
| 13397.062 | — | — | — | 50%-transmission H2O; molecfit residual 2% (telluric, as K I 7664.899) |
| *control* 6911.082 | 1.65% | 1.93 / 2.09% | 0.89 / 0.82 | clean |
| *control* 6938.763 | 2.94% | 3.50 / 3.61% | 0.84 / 0.82 | clean |

Every high line is ≤ 0.49; both clean lines are ≥ 0.82, on both atlases.

## How it is applied (no new gate)

`data/registry/problem_children.csv`: 8503/8505 moved from `investigate` (cause not
established, KEEP + FLAG) to `ATOMIC_BLEND / exclude / active`; new rows for the other eight,
each with its measured evidence. `problem_children.aggregate_action` excludes them from the
aggregate on every route (RYA-844): measured on every holding, carried in the per-line files
and the appendix, never aggregated. No automated threshold was added: the list is the one
Ryan named, and each row states its cause.

The products were re-formed by the ORCH's own line patch, reusing every stored fit
(`run_pipeline --element K --band red-optical --band J-edge --route synthesis --engine ts-lte
--patch --lines <the 10 lines> --publish`), so the budget legs re-ran on the new pools.

## Result (K feed 1.260 → 1.288)

| product | before | after | lines |
|---|---|---|---|
| IAG GRADED 1D-LTE / ENGINE-A | 5.421 / 5.292 | 5.193 / 5.101 | 6 → 3 |
| IAG NIST_ALL 1D-LTE / ENGINE-A | 5.430 / 5.437 | 5.303 / 5.124 | 5 → 2 |
| KP-K05 GRADED 1D-LTE / ENGINE-A | 5.454 / 5.301 | 5.131 / 5.085 | 6 → 3 |
| KP-K05 NIST_ALL 1D-LTE / ENGINE-A | 5.646 / 5.653 | 5.416 / 5.104 | 6 → 3 |
| KP molecfit GRADED 1D-LTE / ENGINE-A | 5.412 / 5.100 | 5.097 / 5.061 | 5 → 3 |
| KP molecfit NIST_ALL 1D-LTE / ENGINE-A | 5.726 / 5.572 | 5.212 / 5.032 | 4 → 2 |

Withdrawn to `archive` (their pools held only excluded lines): the three THEORETICAL-set
red-optical cells (1D-LTE and ENGINE-A on IAG, KP-K05, KP molecfit; 6.08–6.42) and the four
J-edge single-line products (6.06–6.57). The AGSS21 headline cells re-formed unchanged
(5.097 / 5.116 / 5.126 1D-LTE); 83 products unchanged. Coverage DONE, every line checked.

## ORCH fixes found on the way

1. `element_publish._withdraw_superseded`: a narrowed run left an emptied cell's ENGINE-A
   product live (the cell emits nothing for it). An empty pool now withdraws every treatment
   of its cell.
2. `element_publish.publish`: a narrowed run replaced `budget/<el>/report.json` with its own
   cells, so coverage read every out-of-scope held cell as NOT_RUN. Out-of-scope records are
   now carried forward.
