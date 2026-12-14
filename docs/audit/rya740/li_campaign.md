# Solar lithium (Li) campaign -- RYA-740

Branch `ryandamienschmitt/rya-740-solar-lithium` (base `main` d4b8cf9e, 2026-12-08). Campaign ticket: **RYA-740**.
Related: RYA-1199 (Li 6707 gf grade), RYA-563 / RYA-103 / RYA-458 (the upper-limit disposition), RYA-853 (found
the gf value, never applied), RYA-540 (Li PySME NLTE grid, STOP), RYA-1371 (OpenMULTI3D decks), RYA-1396
(literature acquisition), RYA-285 (the fitter's bracket).

This file is the campaign record. It separates what was observed, what was measured, and what is concluded.

---

## 1. Starting state (observed, main d4b8cf9e)

- No Li product in the ORCH feed. The tracker row was **0.727, "upper limit", CURATION-OWED**: the legacy phase_c
  EW channel, labelled "CN-blended UPPER LIMIT ... a clean low value here would be a RED FLAG".
- That limit sat **below** the published detections (AGSS21/AG26 0.96 +/- 0.06; Wang+2021 0.96 +/- 0.05). A limit
  below a detection is itself the red flag.
- Registry `problem_children.csv`: Li I 6707.84 `MOLECULAR_BLEND`, `required_treatment=upper_limit`. The ratified
  constraint `Li_6707_veto_1_409` (RYA-563) forbids any point value for an element with that disposition.
- Prepare: NOT READY (literature sweep owed in 6 bands).

## 2. Defects found (classified)

| # | Class | Defect | Status |
|---|---|---|---|
| D1 | **Critical** | canonical_gf held the Li 6707 doublet's **multiplet total** (log gf 0.174, Wiese & Fuhr 2009 Table 19) on the D2 row (gf_087097, +0.177) and D1 at -0.123. Through the isotope cluster the synthesis ran D2 at +0.177 and D1 at -0.600: total gf +0.07 dex high, branching 6:1 instead of 2:1. Cause: `migrate_gf_single_source.py` seeded NIST by nearest row within 0.02 A. NIST ASD (AAA, Yan+ TP) components: D2 -0.002, D1 -0.303. RYA-1199 described this as a grade over-claim; the defect was the value. Ghezzi+2009 Table 5's HFS components sum to the same NIST values (D2 -0.002, D1 -0.302). | **Fixed** aab6fa13 (`scripts/rya740_fix_li_6707_gf.py`, protected statuses `nist_rya740` / `isotope_cluster_rya740`); test `tests/test_li_6707_gf_rya740.py`. |
| D2 | **Critical** (cross-element) | The synthesis fitter's search bracket was `max(a_solar - 3, 1.0)` (RYA-285, no stated reason) at six sites, including the ORCH route `rya759_nearuv_fe_product.fit_one`. For Li (A_sun 1.05) every fit pinned at exactly **1.000** (`edge_pinned`, 12 lines). For any element with A_sun < 1 (Eu, Pr, Ag, Yb, ...) the whole bracket sat above the Sun. Of the 13 ORCH elements only Li and V have A_sun - 3 < 1; V's floor moves 1.0 -> 0.93, three dex below its solar value. **No published product changes.** | **Fixed** 72a17bb5: one named `abundances_derive.synth_abundance_bracket`; guard test refuses the floor anywhere in `pipeline/` or `scripts/`. |
| D3 | **Major** (disposition) | RYA-563's `upper_limit` for Li rested on "a clean low value is a RED FLAG". The low value was D1. With NIST gf the line is a detection (Sect. 7). The legacy `phase_c_verdict_rya371.py` hardcoded `if el == 'Li'` rather than reading the registry. | **Re-evaluated** 8af4b81c: registry row -> `synthesis` (CSV + generator seed); phase_c reads `is_upper_limit_disposition`. The constraint itself is unchanged; its tests now run on a fixture registry holding the July state. |
| D4 | Warning | The production synthesis uses iSpec's **terrestrial** isotope mix (6Li 7.59%). The solar photosphere has burned its 6Li far more than its 7Li; Wang+2021 synthesise 7Li only. Using 7.59% implicitly asserts a solar 6Li/7Li = 0.082. Measured effect: -0.020 dex for 7Li only, on every holding. | **Measured, not changed**: the published value is the ORCH's; the 7Li-only alternative is in the note. Decision for Ryan (Sect. 10). |
| D5 | Warning | GES v6 blend list differs from the solar-adjusted literature lists (Ghezzi+2009 / Melendez+2012): V I 6707.518 -0.80 vs -1.995; GES lacks Si I 6708.023, Sc I 6707.752, Ca I 6707.771, Ce II 6707.740; Sm II, Fe I 6707.431 differ. The iSpec CN list lacks Mandell's CN 6707.371 (-0.522). | Measured as paired legs (Sect. 6). Lines registered for the Atomic Laboratory (Sect. 11). |
| D6 | Suggestion | `tests/test_rya1222_run_matrix.py::test_a_deck_independent_step_is_built_once_per_run` ("derive_products ran 3 times for 7 decks") and two `test_vis_fe_uncertainty_audit_rya1112.py` tests fail. | **Pre-existing**: fail identically on clean origin/main d4b8cf9e. Not touched. |
| D7 | Major (pricing) | Li has no Scott+2015 / Asplund Table 3 row, so all 18 products HELD on `model_atmosphere` (3D: also `nlte`). | **Fixed** a7cfa951: last tier of `scott_atmosphere` = half the cited solar 3D effect; Scott species never reach it (test). |
| D8 | Warning (register) | `element_verdict._append_problem_csv` only upserted: Li's pre-fix `edge_pinned` rows survived the runs that no longer had them. `asplund_mu1.py` read the Liege atlas from a hardcoded Sirius path. | **Fixed** 268d188a: a full element verdict replaces that element's rows; `data.solar_liege_atlas` in the path register. |

## 3. Literature (Phase 1)

Litscan `data/reference/litscan/Li.yaml` (sweep recorded for near-UV, VIS, red-optical, NIR, H, K). Ten papers added
to the library and `data/refs/bibliography.csv` (Ghezzi 2009, Melendez 2012, Harutyunyan 2018, Mott 2020, Wang 2024,
Lind 2013, Asplund 2006, Melendez 2010, Carlos 2016, Melendez & Ramirez 2007); Wang 2021 and Asplund 2009 already held.

| Source | A(Li) | Method |
|---|---|---|
| Wang+2021 | 0.96 +/- 0.05 (1D LTE 0.98 +/- 0.03) | KPNO/Hamburg flux atlas; 3D NLTE (Balder/Stagger); Ghezzi + Melendez lists |
| AGSS21 / AG26 | 0.96 +/- 0.06 | adopts Wang+2021 |
| Lodders 2025 | 1.04 +/- 0.09 | compilation |
| Asplund 2009 | 1.05 +/- 0.10 | superseded |
| Ghezzi+2009 | 0.96 | 1D LTE |

**Meteoritic, kept separate:** CI 3.26 +/- 0.02 (AG26). Photospheric Li is depleted by ~2.3 dex relative to it; the two
are never combined or compared as one scale.

### 3a. Every held paper, read (2026-12-11)

Done late: the first pass downloaded and cited these papers without reading them for their solar analysis, and
ran the abundance cells first. This table is what should have designed the runs.

| Source | Spectrum | Model / code | Blend list and blend treatment | 1D LTE | NLTE / 3D | Final A(Li) |
|---|---|---|---|---|---|---|
| Muller+1975 (NOT HELD) | disc centre + limb | classical | lab CN subtracted (Brault & Muller 1975); Si I 6708.02 proposed | -- | -- | basis of AGSS09 1.05 |
| Ghezzi+2009 | Kurucz 1984 flux | ATLAS9 + MOOG | Mandell+2004 list; **gf adjusted to the solar spectrum**, CN from a lab carbon arc | 0.96 | -- | 0.96 (LTE) |
| Caffau+2011 | Neckel flux + intensity, Kurucz 2005 | CO5BOLD | Ghezzi list (Reddy+2002 list -> 1.01); Li in 3D NLTE, **blends in 3D LTE** | -- | 3D NLTE | 1.03 +/- 0.03 |
| Melendez+2012 | (HIP 56948 vs Sun) | Kurucz / MAFAGS / MARCS + MOOG | own list (VALD/Kurucz, gf adjusted to the Sun) + CN (Melendez & Barbuy 1999, Mandell 2004) + C2; full table transcribable | -- | -- | (differential) |
| Carlos+2016/2019 | HARPS Vesta | ATLAS9 + MOOG | Melendez+2012 list | 1.03 | INSPECT 1D NLTE +0.04 | 1.07 +0.03/-0.02 |
| Harutyunyan+2018 | Kurucz 2005 flux | ATLAS9 + MOOG; CO5BOLD | G09 / M12 / I14 lists run; **Fe and CNO abundance offsets fitted jointly with Li** (Case B), then **Si and V free** (Case C); line-list spread carried as an error term | 0.99 (A) / 0.98 (B, C) | 3D NLTE - 1D LTE **+0.10** | 1.08 +/- 0.03 |
| Strassmeier+2018 | PEPSI flux | CO5BOLD + NLTE3D | Ghezzi list **+ a V blend + stronger CN** (best fit); Melendez list also run | -- | 3D NLTE | 1.09 +/- 0.04 |
| Wang+2021 | Hamburg (Neckel) flux | MARCS 1D LTE; Stagger + Balder 3D NLTE | Ghezzi **and** Melendez lists, same EW from both | 0.98 +/- 0.03 | 3D NLTE - 1D LTE **-0.02**; UV line blocking in the background opacity, missed before | 0.96 +/- 0.05 |
| AGSS21 / AG26 | -- | adopts Wang+2021 | -- | -- | -- | 0.96 +/- 0.06 |
| Lodders+2025 | -- | compilation | -- | -- | -- | 1.04 +/- 0.09 |
| **Codex v1.24** | KP 1984 molecfit / KP Kurucz 2005 / HARPS | ATLAS9 + Turbospectrum | GES list; **blend partners at iSpec's Asplund 2009 mixture**, not fitted, not our own abundances | 0.977 / 0.974 / 0.990 | 1D NLTE -0.030; cited 3D NLTE -0.02 | 0.957 +/- 0.040 |

What this changes:

1. **The 1D LTE answer is not in dispute.** Every 1D LTE fit on a flux atlas gives 0.96-0.99 (Ghezzi, Harutyunyan,
   Wang); ours is 0.974-0.990. Carlos's HARPS 1.03 uses the Melendez list.
2. **The 3D correction is, and the record did not say so.** CO5BOLD analyses give +0.10 (Harutyunyan) and final
   values 1.03-1.09; Stagger/Balder gives -0.02 (Wang). Wang attributes the change to UV line blocking in the
   NLTE background opacity, which the CO5BOLD work did not include; AGSS21/AG26 adopt Wang. That is a 0.12 dex
   model systematic on the 3D term, bigger than our sigma, and it must be written into the uncertainty documents
   and priced the Asplund way (half the correction spread is 0.06; AGSS21's own sigma is 0.06).
3. **Every analysis treats the blends actively.** Harutyunyan fits Fe and CNO (then Si, V) jointly with Li;
   Strassmeier adds a V blend and strengthens CN; Ghezzi and Melendez adjust gf to the Sun (we do not tune gf, by
   rule); Caffau runs the blends in 3D LTE. We fit Li alone with every partner at iSpec's Asplund 2009 values.
   **Design for the blend work (next, before any re-run is published):**
   - partner abundances from our own published products (Fe, C, N, V, Si, Ca) instead of Asplund 2009;
   - a joint fit of Li with Fe and CNO, then Si and V, on our own engine (the Harutyunyan Case B/C protocol;
     abundances, not gf, are free -- no gf tuning);
   - a per-partner decomposition of 6707 (remove one partner at a time), the [O I] 6300 + Ni way;
   - the line-list leg with **both** lists Wang used (Ghezzi and Melendez 2012, transcribed from its table),
     plus GES; the spread is an error term, as in Harutyunyan.

## 4. Line inventory (Phase 2)

Every NIST Li I multiplet (37) was synthesised alone at A = 1.96 (ten times solar) on MARCS:
`data/audit/rya740/li_line_strengths.csv` (`scripts/rya740_li_line_strengths.py`). Only **6707.81** is measurable
(EW 2.86 mA at A = 0.96, depth 1.3%). Next: 6103.6 at 0.11 mA (depth 0.06%), 8126.4 at 0.02 mA, 4602.9 at 0.02 mA;
every IR line < 0.02 mA. Li II has no photospheric line (first excited level ~59 eV). **No band other than VIS has a
measurable Li line; no abundance is manufactured to populate one.** The red-optical/NIR/H/K cells are HELD with
the reason named.

## 5. Holdings and telluric verification (Phase 3)

`data/audit/orchestrator_prepare/solar_Li_telluric_verification.csv` (`scripts/telluric_verify_lines.py`):
6707.76/6707.91/6707.92 **CLEAN** (Kitt Peak molecfit T_min 0.9998 over +/-1 A); 6103 and 4602 CLEAN; 8126 WEAK
(0.70 within 1 A); 6873.07 in the O2 B band (TELLURIC_BLEND). No infrared Li abundance is reported.

## 6. Synthesis of 6707 (Phase 4): paired sensitivity legs

`scripts/rya740_li_6707_sensitivity.py` reruns the production route (ORCH argv, VIS ts-lte SYNTH GRADED) changing
ONE thing per leg. `data/audit/rya740/li_6707_sensitivity.csv`. Every fit is a real minimum (frac_rise > 0, edge
distance ~2.9 dex).

| Leg | KP Kurucz | KP molecfit | HARPS |
|---|---|---|---|
| baseline (1D LTE, ATLAS9, molecules on, terrestrial isotopes) | 0.974 | 0.977 | 0.990 |
| fit half-width 0.40 / 0.90 A (default 0.62) | +0.000 | +0.000 | +0.000 |
| every molecule removed (CN bracket) | +0.027 | +0.025 | +0.051 |
| 7Li only (6Li = 0) | -0.020 | -0.020 | -0.020 |
| V I 6707.518 at Ghezzi -1.995 | +0.001 | +0.001 | +0.002 |
| Ghezzi's Ce II / Sc I / Ca I on Li D2 added | +0.000 | -0.001 | +0.000 |
| every non-Li atomic line -> Ghezzi Table 5 | -0.041 | -0.046 | -0.031 |

Observations: the window and the lines sitting ON Li change nothing; the V I gf difference of 1.2 dex changes
nothing. The CN term is real (the whole molecular opacity is worth +0.03 to +0.05). The literature list moves A
by -0.03 to -0.05 through the off-Li blends; its gf are partly solar-adjusted, so it is an alternative, not a
referee. **No 6Li/7Li is claimed**: the isotope leg is a modelling assumption, not a measurement.

## 6b. The 6707 blend with our own engine (2026-12-14, step 2)

Section 3a found that every literature analysis treats the blends actively, while the route holds every
partner at iSpec's Asplund 2009 mixture. `scripts/rya740_li_6707_blends.py` measures what that costs. It
**captures the route's own Li 6707 fit** (placed pixels, window 6706.99-6708.54 A, atmosphere, list,
mixture, broadening), refits it with `_fit_synth_flux` itself (the refit reproduces the route exactly on all three
holdings), and changes one thing per leg. Results: `data/audit/rya740/blends/<holding>.json`. No gf is changed
anywhere; abundances are free; the continuum is the route's placement.

| Leg | KP Kurucz | KP molecfit | HARPS |
|---|---|---|---|
| route (A09 partners) | 0.974 (chi2 13.6) | 0.977 (14.8) | 0.990 (39.2) |
| partners at our published Sun table (Fe, C, N, O, Si, V, Cr, Ca, Ti) | 0.947 (11.0) | 0.950 (12.4) | 0.963 (35.7) |
| **Case B joint fit**: d[Fe] x dCNO grid, Li refit at each node (Harutyunyan+2018) | **0.970** (6.5) | **0.983** (7.6) | **0.960** (24.5) |
|   best d[Fe] / dCNO | -0.087 / +0.018 | -0.076 / -0.015 | -0.143 / +0.076 |
| **Case C**: + d[Si], d[V] scanned at the Case-B minimum | **0.974** (4.0) | **0.986** (4.8) | **0.955** (21.9) |
|   best d[Si] / d[V] | +0.23 / +0.35 | +0.23 / +0.35 | +0.12 / +0.50 |
| list: Ghezzi+2009 atomic rows | 0.934 | 0.937 | 0.951 |
| list: Ghezzi+2009 atomic + its CN (Mandell+2004) | 0.934 | 0.937 | 0.951 |
| list: Melendez+2012 atomic rows | 0.915 | 0.918 | 0.930 |
| list: Melendez+2012 atomic + its CN and C2 | 0.926 | 0.928 | 0.941 |

What the 6707 feature is made of (GES list, the fitted synthesis, 6707.60-6708.15 A, each partner's LINES removed;
removing Fe or Si by abundance changes the H- continuum and was rejected): total 4.15-4.28 mA; **Li 3.00-3.10
(72%)**, CN 0.51-0.53, C2 0.15, V 0.13, Ce 0.10, Fe 0.08-0.10, Cr 0.02.

Findings:

1. **Freeing the partners moves Li by -0.004 / +0.006 / -0.030 (Case B), 0.000 / +0.009 / -0.035 (Case C).**
   Harutyunyan+2018 found -0.01 for the Sun (Case A 0.99 -> Case C 0.98). Ours agrees: the joint fit barely moves
   A(Li) on the two Kitt Peak holdings, and the headline cell (KP molecfit) moves +0.006, a quarter of its
   statistical sigma.
2. **The window's Fe is a line-strength correction, not an iron abundance.** d[Fe] -0.08 to -0.14 compensates GES's
   Fe I 6707.431 log gf -2.20, an *astrophysical* (solar-fitted) value held `pending` in canonical_gf; Ghezzi has
   -2.288, Melendez -2.25. dA(Li)/d[Fe] is only +0.01 to +0.03, so this does not reach Li.
3. **CNO is the lever.** dA(Li)/dCNO = -0.38 to -0.40. The window's own CNO is within +-0.08 of Asplund 2009.
   Our published C (8.536, +0.11) alone takes Li to 0.949 **but the window rejects it** (chi2 14.8 -> 16.9). So the
   published-partner leg's -0.027 is C, the one partner the window disfavours; it is not adopted.
4. **Fe I blend in NLTE**: no MPIA node at 6707.43; the same-EP neighbour Fe I 6705.10 gives +0.012 at the Sun.
   Through finding 2, < 0.001 dex on Li.
5. **The literature lists differ from ours mainly by one line: Si I 6708.023** (Israelian+2003), absent from GES. It
   carries 0.78 (Ghezzi -2.91) to 1.0 mA (Melendez -2.80) of the Li feature and takes Li down 0.04-0.06.
   Harutyunyan+2018 flag it as possibly fictitious (no laboratory identification). Our Case C asks for MORE Si
   absorption (d[Si] +0.1 to +0.2 on the GES Si lines) and much more V (+0.35 to +0.5), so the window carries
   absorption that GES does not identify. Strassmeier+2018 likewise added a V blend. This is the
   unidentified-absorption problem the literature describes, and it is not solved by any list.
6. The capture method is validated against the full route: the Ghezzi atomic leg is -0.040/-0.040/-0.039 here
   (continuum frozen) vs -0.041/-0.046/-0.031 through the whole route (continuum re-placed, Sect. 6).

**Conclusion.** Treating the blends the way the literature does, on our engine and within our rules, does not move
the headline: Case C on KP molecfit is 0.986 against the route's 0.977. **The value stays the ORCH's.**
Adopting a joint partner fit as the route would be a method change for every element, so it is Decision 4,
not a Li special case. The remaining blend systematic is the unidentified absorption under 6708.0
(Si I 6708.023 or not): -0.04 to -0.06 dex. That is the same size as the 3D-model term below and comparable to
the published sigma.

**3D-model systematic, priced the Asplund way (step 5).** `solar_nlte_tables.yaml` now declares Harutyunyan+2018's
CO5BOLD correction (+0.10) as `competing_3d` beside Wang+2021's (-0.02), and it is never applied.
`asplund_atmosphere.cited_3d_atmosphere` carries max(half the effect, half the model spread) = **0.06** (was 0.01).
Republished through the ORCH as Li v1.42 (18 products, coverage DONE, verdict PASS): headline 3D NLTE **0.957 +- 0.071** (was +- 0.040), KP Kurucz 0.954 +- 0.073, HARPS 0.970 +- 0.082. Values unchanged; only the atmosphere term moved.

New ORCH defects found on the way:

- D9: `pipeline.synth_cache` keys on the `use_molecules` flag, not on the molecule files' contents. A molecular
  list edit would be answered from cache with the old list's spectra. **Logged only**; the harness gives private
  molecule lists a private cache dir.
- D10: the cited-NLTE registry and its loader were hashed whole into every element's cells, so adding Li's table
  would have made Ca, Mg, Na, P, S and Si STALE with no data moved. **Fixed** in 754a721e: the registry is
  compared per element at the build commit, and the loader reads CODE_DRIFT. Tests:
  `tests/test_cited_registry_scoped_rya740.py`.

## 7. Detection and injection-recovery (Phase 6)

`scripts/rya740_li_6707_detection.py` wraps the route's own fitter on the route's own pixels.
`data/audit/rya740/detection/<holding>.json`.

| Holding | A (1D LTE) | model Li EW | residual RMS | zero-Li z | noise sigma at 0.96 |
|---|---|---|---|---|---|
| KP Kurucz-corrected | 0.974 | 3.05 mA | 0.0030 | 14.2 | 0.029 |
| KP molecfit-corrected | 0.977 | 3.07 mA | 0.0028 | 14.9 | 0.024 |
| HARPS molecfit-corrected | 0.990 | 3.16 mA | 0.0050 | 4.1 | 0.051 |

z: delta-chi2 between A = -5 (no Li) and the best fit, rescaled to the measured residual RMS (red chi2 -> 1,
which absorbs model mismatch) and divided by the pixels per resolution element.

Residual-preserving injection (obs - model(A_best) + model(A_inj), refit), every holding: A_inj 0.0 -> -0.002 to
-0.005; 0.5 -> 0.498-0.499; 0.8 -> 0.799-0.800; 0.96 -> 0.960-0.961; 1.2 and 1.5 exact. **RYA-563 regression:** an
undetectable A_inj = -1.0 returns -1.1 with sigma 0.6-1.5 dex: reported as unconstrained, never as a confident
value or a floor.

## 8. Engines (Phase 5) -- availability matrix

| Treatment | Li I status | Source |
|---|---|---|
| 1D LTE (Turbospectrum/iSpec, ATLAS9 on the ORCH route) | produced | production |
| 3D NLTE, cited (Wang+2021, same EW) | 6707: -0.02 dex | `solar_nlte_tables.yaml` (Li); a published same-EW correction, not an in-transfer Codex 3D calculation |
| 3D NLTE, reproduced | -0.023 (our MARCS curve of growth), -0.010 (our ATLAS9) | Breidablik 1.5.1, `scripts/rya740_li_breidablik_check.py`, `data/audit/rya740/li_breidablik_validation.json` |
| 1D NLTE (ENGINE-A, PySME on the Amarsi 2020 GALAH Li grid) | **produced** (2026-12-10): solar 6707 -0.030, 6103 +0.035, 8126 +0.018 | `data/nlte_grids/Li_Amarsi2020_PySME.csv` + `.prov.json`, `NLTE_CORRECTION_ELEMENTS['Li']`; validated (not tuned) against Wang+2021 Breidablik 1D NLTE -0.042 +/- 0.02 (PASS). Closes the RYA-540 STOP, which had used the double-counted 6707 gf (+0.350) |
| 1D NLTE, reproduced | -0.042 (Breidablik 1.5.1 `Rew(dim=1)`, MARCS, measured EW) | `li_breidablik_validation.json` (`A_1d_nlte`) |
| 1D NLTE, literature | Lind+2009 Table 2: about **+0.04** at the solar EW | `data/reference/lind2009_li/` (VizieR J/A+A/503/541). Opposite sign to Wang+2021: Wang's Fig. 7 attributes it to the Li b-f/b-b background opacity Lind's atom lacked. The 0.08 dex spread is documented evidence; it is not added to sigma (Asplund rule: NLTE term = half the correction, floor 0.03; Lind is superseded, not a co-equal model) |
| Gerber 1D / <3D> | none: Gerber 2023 grids carry no Li | HELD, reason named; RYA-1421 |
| OpenMULTI3D / Bride | none: no Li atom on Keeper | HELD; **RYA-1421** (Li model atom for OpenMULTI3D/Gerber) |
| Other 1D LTE codes (MOOG, Korg) | not run | not ORCH routes; ENGINE-B (second 1D LTE transfer on the route) is produced on every cell and agrees with 1D LTE |

## 9. Results (Phase 7/8)

ORCH run 2026-12-09 (Mac, `run_pipeline.py --star solar --element Li --jobs 3 --publish`), feed **v1.12**
(`data/products/solar/Li.json`); budgets `data/results/orchestrator/budget/solar_Li/`. Element verdict **PASS**
(12 products IN_BAND, 0 problem lines). Coverage **DONE**: 12 published, every other cell HELD with its reason
(no Li line in near-UV / red-optical / NIR / H / K above the detection floor; no Gerber, OpenMULTI3D or ENGINE-A
Li deck). The GRADED pool and the SET-LI_AGSS21 set are the same single line and give identical values.

| Holding | 1D LTE | 3D NLTE (cited, Wang+2021) | stat (fit) |
|---|---|---|---|
| KP Kurucz-2005-corrected (flux) | 0.974 +/- 0.043 | 0.954 +/- 0.043 | 0.029 |
| KP molecfit-corrected (flux) | 0.977 +/- 0.040 | 0.957 +/- 0.040 | 0.024 |
| HARPS molecfit-corrected (flux) | 0.990 +/- 0.057 | 0.970 +/- 0.057 | 0.048 |

Sigma is the feed's `sigma_asplund` (the number the site shows; the feed's separate `sigma_reported` for the 1D LTE products, 0.030/0.026/0.048, has no NLTE floor and is not the published bar), the Asplund+2021 Sect. 2.1 sigma: the fit's curvature sigma (which equals the 20-realisation noise
scatter, Sect. 7) (+) half the cited 3D effect (0.010) (+) NLTE (floor 0.03; for the 3D product half the cited
correction, floor 0.03, because the cited value does not separate NLTE from 3D: a7cfa951). Atomic-data and
blend terms are not in the Asplund sigma; they are on the uncertainty documents and in Sect. 6 / 10.

**Validation (Phase 7), no tuning:** 3D NLTE median 0.957 vs Asplund+2021/AG26 0.96 +/- 0.06 (-0.003) and Wang+2021
0.96 +/- 0.05; 1D LTE 0.977 vs Wang's 0.98 +/- 0.03 on the same atlas. Lodders 2025 1.04 +/- 0.09 is within 1 sigma.
The meteoritic 3.26 is NOT compared: photospheric Li is depleted.

**mu = 1 (Liege, `--asplund-mu1`):** 0.798 with sigma_A 0.64 dex and red chi2 41: the 1D intensity synthesis does
not reproduce the Liege spectrum around 6707 and the fit is effectively unconstrained. A diagnostic, not a value.
(Asplund+2021 adopted Wang's FLUX fit for Li, so flux is the like-for-like geometry here.)

**Other elements touched by the Li gf edit:** the VIS cells of every element fingerprint canonical_gf over
3780-6910 A, so they read STALE until next re-run. Only one graded line of another element has a fit window over
the Li doublet -- V I 6708.094 (Lawler lab gf), one of 174-191 lines in each V median: no measurable change; not
re-run.

## 9b. Every Li I line on every pixel (2026-12-10, "full spectrum")

Line set **LI_NIST_ALL** (`data/reference/line_sets/li_nist_all_LiI*.csv`, built by
`scripts/rya740_li_nist_line_set.py`): every NIST ASD Li I transition 3000-25000 A inside a served band, Ritz air
wavelengths, multiplet-total gf (NIST grade), 29 lines. 21 rows added to `canonical_gf` (tag NIST_ASD); IR/H/K synthesis
lists extended by line edit with element-scoped additions (no other element's cell identity changes). The 6707
doublet stays in LI_AGSS21. Searched and not usable: the VALD3 solar extract has no further Li I line with any
predicted depth; near-UV 3232 / 3671-3746 is outside every ORCH synthesis list (adding it would restale every
element's near-UV cell) and is predicted far below the noise.

Run: `run_pipeline.py --star solar --element Li --pool set` (27 cells, every holding: HARPS, KP Kurucz-2005, KP
molecfit, IAG, CRIRES+ Y / Y-wide / J / H x2 / K; frozen and free continuum). Per-line table:
`data/audit/rya740/li_all_band_limits.csv` (`scripts/rya740_li_all_band_limits.py`, 99 rows).

**Detection gate (new, `constraint_gate.detection_verdict`, DETECTION_Z = 3).** z = sqrt of the chi2 gain of the fit
over the line's absence (A - 6 dex), rescaled to red_chi2 = 1 and divided by pixels per resolution element. Below 3
a line is NOT-DETECTED and carries a one-sided 3-sigma upper limit; it never enters an aggregate. This closes the
RYA-563 shape on the synthesis route (a noise dip passes the non-minimum check). It is an ORCH-wide rule: see
Decision 3.

| Line (A) | Holdings | Outcome | Best 3-sigma limit |
|---|---|---|---|
| 6707.76 | HARPS, KP x2 | **DETECTED**, z 4.1 / 14.1 / 14.9 | -- |
| 6103.65 | HARPS, KP x2 | chi2 flat in A (no information) | A < 2.44 (KP) |
| 4602.89 | HARPS, KP x2 | chi2 flat in A | A < 3.44 (KP) |
| 6873.07, 7135.04 | HARPS, KP x2, IAG | NOT-DETECTED, z <= 0.02 | unbounded in the bracket |
| 8126.45 | IAG, KP x2 | z 7-22 but A = 3.5: **FIT-NOT-PHYSICAL** (telluric WEAK at 8126, T = 0.70); the fit put Li opacity into a residual. Excluded | -- |
| 8465.35 | IAG, KP x2 | edge-pinned / non-minimum | -- |
| NIR 9217-12929 (13) | IAG, KP x2, CRIRES Y / Y-wide / J | NOT-DETECTED or excluded; the z >= 3 fits (9686, 10510, 12929 on KP molecfit) all sit at A 5.4-5.9: FIT-NOT-PHYSICAL | A < 4.4 (12782, CRIRES J) |
| H 16110.88 | CRIRES H x2 | NOT-DETECTED, z 0.02 | unbounded |
| K 19495-24463 (6) | CRIRES K | NOT-DETECTED, z <= 1.7 | A < 5.2 (24463) |

Conclusion, measured not assumed: only 6707 carries solar Li information. Every other line's best limit is 1.5-4
dex above the photospheric value, and every "detection" outside 6707 was a residual absorbed at a non-physical
abundance and caught by the physicality bound. No infrared Li abundance is reported.

**ENGINE-A products (feed v1.18):** HARPS 0.960 +/- 0.057, KP Kurucz-2005 0.944 +/- 0.043, KP molecfit
0.947 +/- 0.040 (1D NLTE). Headline unchanged: 3D NLTE 0.957 +/- 0.040 (KP molecfit).

## 10. Decisions for Ryan

1. **Isotope mix for the Sun.** Production uses terrestrial 6Li (7.59%); Wang+2021 use 7Li only. Effect -0.020 dex.
   Recommendation: 7Li only for the Sun (the photosphere has destroyed its 6Li), as a per-star isotope override
   wired into the ORCH, not a Li special case.
2. **Blend list.** GES vs the solar-adjusted Ghezzi list: -0.03 to -0.05. Recommendation: keep GES (independent of
   the solar answer) and carry the leg as evidence.
3. **Detection gate for every element.** `detection_verdict` runs on every synthesis-route line of every element
   (z < 3 -> excluded with a 3-sigma limit). It is inert for a line that is clearly there, but it can remove weak
   lines from other elements' medians at their next re-run. Recommendation: keep it ORCH-wide (it is the RYA-563
   rule applied where it was missing); the first re-run of each element reports which lines it moved.
4. **Blend partners in the route (Sect. 6b).** The route holds every partner at Asplund 2009. A Harutyunyan-style
   joint partner fit moves Li by +0.006 on the headline holding (-0.03 on HARPS). Recommendation: do not change the
   route for Li. If joint partner fits are wanted, they go into the ORCH for every element, as a measured lever first.
5. **Blend-list systematic.** The unidentified absorption at 6708.0 (Si I 6708.023, kept by Ghezzi and Melendez
   and doubted by Harutyunyan) is worth -0.04 to -0.06. The Asplund budget has no blend term, so it is not in the
   published sigma; it is stated in the note. Recommendation: keep it out of sigma (Asplund-only rule) and keep it in
   the note.

## 11. Atomic Laboratory / Theoretical Codex register

Missing from GES near 6707: Si I 6708.023 (6.00 eV, -2.91, Israelian 2003), Sc I 6707.752 (4.05, -2.67, VALD-2),
Ca I 6707.771 (5.80, -4.02), Ce II 6707.740 (0.50, -3.81); CN 6707.371 (Mandell 2004, -0.522) missing from the iSpec CN
list. None changes A(Li) by more than 0.001 when added (Sect. 6) except as part of the full Ghezzi list.

## 12. Transfer notes for other stars (Phase 9)

- In a cooler or metal-rich star the CN term grows (amplifies with Teff down / [Fe/H] up); the molecules-off leg is
  the bracket to repeat.
- Undepleted stars (A ~ 2-3): the line saturates. Breidablik's grid covers A(Li) -0.5 to 4; the cited solar table
  must NOT be reused for another star (`solar_nlte_tables` is solar-only by construction).
- A 6Li claim needs the line profile at R > 100k and S/N > 500 and the convective shift. Nothing here supports one.
