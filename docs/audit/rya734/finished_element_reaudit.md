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
| 1 | **Violet strip 3780-4200 A had no synthesis list.** VIS is declared 3780-6910 but its list (iSpec GES v6) starts at 4200, so every VIS cell was clipped to 4200+ and no line in the strip was ever fitted. Fixed for new runs by RYA-730's element-scoped `gap_bands.violet` (config/synth_bands.yaml; list `data/linelists/gap_bands/violet_3780_4200`, built by `scripts/rya730_build_gap_lists.py`). It serves only the elements named in its `elements` list: Mn, K, Li as of 2026-12-24. (RYA-734's own global `violet` band, c0856f9e, was dropped at the merge with main, 12ad7397: one method.) | Unrun violet cells; the per-line gate will show every canonical line in 3780-4200 as OWED (Fe I, Ti, Cr, Co, V, Sc, Ca II H&K ...). | Add the element to `gap_bands.violet.elements`, add its violet litscan entry (step 5 holds per ion x band), run the violet cells. |
| 2 | **Violet is priced under the VIS policy.** The gap band's `policy: VIS` and `error_budget` resolves 3780-4200 to VIS, so violet products carry NO pseudo-continuum term, though the strip's measured continuum is near-UV-like (2026-12-22: HARPS median 0.609 / p95 0.889, Kitt Peak 0.600 / 0.942; near-UV 0.607 / 0.916). Affects Mn, K and Li violet products now. | Violet sigma may be under-stated by up to the 0.10 dex near-UV pseudo-continuum term. | One fix for all: a violet BandPolicy (measured above) as the gap band's policy, and `error_budget` resolving by `resolve_window`; re-run the violet cells of every element in the list. |
| 3 | **J-edge band 13012.6-13494.8 A** (CRIRES+ J past NIR, c06a4a61). | Unrun J-edge cells. | Run them; litscan entry per ion first. |
| 4 | **Canonical lines 12976-13012.6 A** are in no global list (NIR list ends 12976.1; J-edge starts 13012.6 to keep NIR's identity). RYA-730's `gap_bands.J` (13000-13489.5, `replaces: J-edge`) covers most of it per element (Mn only). | OWED rows there. | Add the element to `gap_bands.J` (it then drops J-edge), or hold with reason. |
| 5 | **NIST J-component totals.** RYA-1268 adopted one J component of an unresolved pair as the canonical gf. Measured: Na I 14 rows, Li I 3 rows (K's 13 fixed in RYA-734). The step-6 hold blocks a remaining element's cells; Li I 4602.87/6103.65/6873.07 are WAIVED (gf_hold_releases.csv, `nist_jcomponent_total_waived`), canonical NOT edited. | Na: its NIST-adopted gf are 0.02-0.05 dex low on those rows. Li: the 3 waived rows. Editing canonical re-keys every element whose VIS/IR window holds the row. | One canonical edit for all, then the affected cells re-run together (dry-run first: `scratchpad idctl` style control). |
| 6 | **Per-line gate changes** (5ac7bd47: ENGINE-A rides the 1D exclusion; set matcher uses canonical's physical-line clusters). | Shows as CODE_DRIFT (informational). Re-running a finished element's gate may flip rows OWED <-> CHECKED. | Re-run `line_coverage` per element; the gate is the done criterion. |
| 7 | **ENGINE-A for aggregated lines of every grade** (`extend_nlte_grid --from-line-coverage`). K needed 8 lines. | Finished elements' gates may owe ENGINE-A on aggregated lines their grids never held. | `scripts/extend_nlte_grid.py --from-line-coverage --element X` on Sirius, append-only. |

Order suggested for the re-audit: items 6 + 7 first (cheap, tell you what is owed), then 1 and
3 (new cells only, nothing published moves), then 5 (the one that re-keys published cells).
