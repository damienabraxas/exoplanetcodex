# Finished-element re-audit owed (opened by RYA-734, 2026-12-22)

Ryan 2026-12-22: "no touchy elements already ran, we can re audit them later but focus on the
job. Li and K only" and, on the violet strip, "note it for future reaudit of our elements, if
this is a gap ... it will need to be noted so we dont fuck ourselves in the future".

Nothing below was re-run. Every item is a gap the K/Li redo found that also applies to the
elements already finished (Ni, Fe, Ti, Si, Mg, Cr, Ca, Al, Na, S, P, V; CNO stays excluded).
The identity control (12 elements x 6 bands: canonical, overlay and list fingerprints) moved
0/72 for every item, so no finished cell went stale. The re-audit has to be started on purpose.

| # | Gap | What a finished element is missing | How to clear it |
|---|---|---|---|
| 1 | **Violet strip 3781.5-4200 A had no synthesis list.** VIS is declared 3780-6910 but its list (iSpec GES v6) starts at 4200, so every VIS cell was clipped to 4200+ and no line in the strip was ever fitted. Fixed for new runs by the `violet` band (c0856f9e). | Unrun violet cells; the per-line gate will show every canonical line in 3781.5-4200 as OWED (Fe I, Ti, Cr, Mn, Co, V, Sc, Ca II H&K ...). | Run the element's violet cells (they show WOULD_RUN once its violet litscan entry exists: step 5 holds per ion x band). |
| 2 | **3780-3781.5 A is in no list.** The violet list starts at 3781.0 so near-UV identity stays put; the first half-width is still uncovered. | Lines in 3780-3781.5 show OWED. | Hold with this reason, or rebuild near-UV/violet lists together in a re-key that is allowed to move near-UV. |
| 3 | **J-edge band 13012.6-13494.8 A** (CRIRES+ J past NIR, c06a4a61). | Unrun J-edge cells. | Run them; litscan entry per ion first. |
| 4 | **Canonical lines 12976-13012.6 A** are in no list (NIR list ends 12976.1; J-edge starts 13012.6 to keep NIR's identity). | OWED rows there. | Hold with reason or extend in a re-key. |
| 5 | **NIST J-component totals.** RYA-1268 adopted one J component of an unresolved pair as the canonical gf. Measured: Na I 14 rows, Li I 3 rows (K's 13 fixed in RYA-734). The step-6 hold blocks a remaining element's cells; Li I 4602.87/6103.65/6873.07 are WAIVED (gf_hold_releases.csv, `nist_jcomponent_total_waived`), canonical NOT edited. | Na: its NIST-adopted gf are 0.02-0.05 dex low on those rows. Li: the 3 waived rows. Editing canonical re-keys every element whose VIS/IR window holds the row. | One canonical edit for all, then the affected cells re-run together (dry-run first: `scratchpad idctl` style control). |
| 6 | **Per-line gate changes** (5ac7bd47: ENGINE-A rides the 1D exclusion; set matcher uses canonical's physical-line clusters). | Shows as CODE_DRIFT (informational). Re-running a finished element's gate may flip rows OWED <-> CHECKED. | Re-run `line_coverage` per element; the gate is the done criterion. |
| 7 | **ENGINE-A for aggregated lines of every grade** (`extend_nlte_grid --from-line-coverage`). K needed 8 lines. | Finished elements' gates may owe ENGINE-A on aggregated lines their grids never held. | `scripts/extend_nlte_grid.py --from-line-coverage --element X` on Sirius, append-only. |

Order suggested for the re-audit: items 6 + 7 first (cheap, tell you what is owed), then 1 and
3 (new cells only, nothing published moves), then 5 (the one that re-keys published cells).
