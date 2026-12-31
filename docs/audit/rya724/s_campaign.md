# Solar sulphur (S) campaign -- RYA-724

Branch `ryandamienschmitt/rya-724-solar-sulfur` (base `main` fd587a03, 2026-11-30). Campaign ticket: **RYA-724**
(the S literature dossier under RYA-709). Related: RYA-492 / RYA-557 (Costa Silva gf, the old 7.486), RYA-753
(S gf-scale RCA), RYA-697 (gf zero-point cluster S/N/P/Cu), RYA-376 (IR line-list readiness), RYA-400 (physics
regime), RYA-401/402 (S NLTE grid), RYA-488 (S I 6757 scope), RYA-1396 (literature acquisition), RYA-1268 (line sets).

This file is the campaign record. It separates what was observed, what was measured, and what is concluded.

---

## 1. Starting state (observed, main fd587a03)

- No S product in the ORCH feed (`data/products/solar/` has no `S.json`). The tracker row (7.486 +/- 0.045, n=2,
  CURATION-OWED) is the 2026-06 RYA-492 fit of S I 6743/6757 on GES/Costa Silva gf with reduced chi2 ~137. It is a
  legacy diagnostic, not an ORCH product, and is superseded by this campaign.
- One registered set, S_AGSS21 (Scott+2015, 8 S I), **0 graded lines**. NLTE table (PySME, Amarsi 2025 atom) covers
  only 6748.68/6757.15. Prepare: NOT READY (missing 8694.626, literature sweep owed in 6 bands).
- Litscan anchor: AG26 7.06 +/- 0.04 (3N); Lodders+2025 7.16 +/- 0.11; AGSS21 7.12 +/- 0.03.

## 2. Defects found (classified)

| # | Class | Defect | Status |
|---|---|---|---|
| D1 | **Critical** | NIST ASD currently *displays* g = 2J (not 2J+1) for S I (e.g. 10455.44: J_i=1 shown g_i=2). NIST's own f closes with 2J+1 (A-f residual 0.000, p95 0.002 dex) and fails with the shown g (p95 0.176). Our pull computed log gf = log(g_i f) from the shown g: every S I NIST log gf was low by log((2J+1)/2J) = 0.176 (J=1), 0.097 (J=2), 0.067 (J=3). The RYA-1268 note "NIST B+ is for a DIFFERENT gf (d=-0.176)" on the 1045 nm triplet, and the old dossier's "0.18 dex Biemont vs NIST disagreement", are this artifact. The adoption guard (NIST A-consistency, 0.05 dex) refused most rows, so only 2 S I lines had ever been graded. Only S I is affected (g parity checked for every committed NIST pull). | **Fixed**: `scripts/rya724_fix_nist_s_i_gweights.py` (455 rows repaired from NIST's own J; 6 K-band 4f-7g rows with tied f left, all D/E). Re-adoption: 27 S I rows NIST-graded (was 2). gf_174180 corrected -0.374 -> -0.323. Upstream NIST display defect: to report to NIST ASD. |
| D2 | **Critical** (independence) | canonical_gf gf_113247 (S I 6743.5466) carries the Costa Silva+2020 Mult. 8 gf, which the authors *adapted to give A(S)=7.12 on the Kurucz atlas* (Costa Silva+2020 Sect. 3). A solar-calibrated gf in the authoritative store. Ungraded (tier OTHER), so it cannot enter a graded pool. | Flagged; see Sect. 5. Not used by any published S product of this campaign. Restoration to an independent gf is Ryan's call (Sect. 5). |
| D3 | Warning | Synthesis-list wavelengths off NIST/Scott for S_AGSS21/S_AMARSI2025 lines: 8694.710 (GES) vs 8694.635 (+0.084 A, ~2.9 km/s); 8670.240 vs 8670.204 (+0.036); 10456.790 vs 10456.752 (+0.038); 10459.460 vs 10459.402 (+0.058). | Joined explicitly by line_id. The offsets enter the per-window fit; reported, list not edited (GES/VALD lists are outside the canonical store). |
| D4 | Suggestion | `pipeline/solar_nlte_tables.deltas` reads CSVs without skipping `#` comment lines (line_sets does). | Worked around (comment moved to README). |
| D5 | Suggestion | `scripts/rya717_p_telluric_verify.py` was P-specific. | Parameterised as `scripts/telluric_verify_lines.py`. |

## 3. Literature (Phase 2)

Read in full from the local PDF unless marked. "NOT HELD" = paywalled; values used only through a held secondary.

| Source | Held | Bands | Ion | Lines / role | Method | gf / atomic data | Limits |
|---|---|---|---|---|---|---|---|
| Amarsi, Li, Grevesse & Jurewicz 2025, A&A 703 A35 | yes | VIS, red-opt, NIR | S I | 7 lines (Scott minus 4694); **S_AMARSI2025** set; Table 2/3 per-line 1L/1N/3L/3N, I and F | 3D NLTE (Stagger+Balder), 146-level atom, Belyaev & Voronov 2020 H collisions | Zerne (1045), CIV3/GRASP mean (weak), BSR in atom | disc-centre headline 7.06 +/- 0.04; flux 7.03 +/- 0.05; 675.7 triplet zero weight |
| Scott et al. 2015, A&A 573 A25 | yes (aa24109-14.pdf) | VIS, red-opt, NIR | S I | 8 lines; **S_AGSS21** | 3D LTE + Takeda 1D NLTE, S_H=0.4 *chosen to bring the line groups together* | mean of FF&T 2011 / Z&B 2006 / D&H 2008 (+/-0.05 collective); Zerne for 1045 | NLTE inconsistent (3D LTE + 1D NLTE); S_H tuned |
| Asplund, Amarsi & Grevesse 2021, A&A 653 A141 | yes | -- | -- | adopts Scott 7.12 +/- 0.03 | | | superseded by AG26 |
| Amarsi & Grevesse 2026, arXiv 2608.23155 | yes | -- | -- | 7.06 +/- 0.04 (3N, photosphere); CI 7.14 +/- 0.04 | | | |
| Lodders, Bergemann & Palme 2025, SSRv | yes | -- | -- | 7.16 +/- 0.11 (flag B-) | compilation | | |
| Caffau & Ludwig 2007, A&A 467 L11 | yes | NIR | [S I] | 1082 nm forbidden: 7.15 +/- 0.01stat +/- 0.05sys | 3D LTE CO5BOLD | | forbidden line, NLTE-free; blends |
| Caffau et al. 2016, A&A 585 A16 | yes | Y | S I | GIANO Y-band S in dwarfs | 1D NLTE | | stellar, not solar |
| Costa Silva et al. 2020, A&A 634 A136 | **yes (new)** | VIS | S I | Mult. 8 6743/6757 | MOOG 1D LTE, Kurucz ATLAS | **gf adapted to give 7.12 on the Kurucz atlas** | solar-calibrated (Sect. 5) |
| Takeda et al. 2005, PASJ 57 751 | **yes (new)** | red-opt, NIR | S I | NLTE for 869, 921-923, 1045 | 1D NLTE, Drawin | | the NLTE Scott used |
| Korotin & Kiselev 2024, Astron. Rep. 68 1159 | **yes (new)** | NIR | S I | 921-923, 1045 triplets | 1D NLTE, 64-level atom | | independent atom (cross-check) |
| Zerne et al. 1997, Phys. Scr. 56 459 | NOT HELD (abstract read) | NIR | S I | 1045 triplet f = 0.600(13), 0.120(3), 0.360(8) | laser lifetimes, tau 46.1(1.0) ns | **experimental, per-line sigma 0.009-0.011 dex, fully correlated** | |
| Li, Amarsi & Jonsson 2026, A&A 707 A141 | **yes (new)** + VizieR table | UV-IR | S I | 1730 E1 lines, per-line estimated class | GRASP2018 MCDHF/RCI | theory; 1045 triplet class A, agrees with Zerne to <0.01 | Theoretical Codex source |
| Podobedova, Kelleher & Wiese 2009, JPCRD 38 171 | **yes (new)** | all | S I-XV | the NIST ASD S compilation and classes | critical compilation | mostly Z&B 2006 BSR | |
| Civis et al. 2024, ApJS 274 32 | **yes (new)** | IR | S I | revised S I levels/IR wavenumbers | FTIR lab | levels, not gf | post-dates the Amarsi atom levels |
| Biemont et al. 1998, ApJ 502 1010 | yes | UV | S I | UV lifetimes/gf | lab | | UV lines chromospheric for the Sun |
| Deb & Hibbert 2008, ADNDT 94 561 | NOT HELD | -- | S I | CIV3 gf | CI | via Amarsi 2025 Table 1 only | |
| Zatsarinny & Bartschat 2006, J. Phys. B 39 2861 | NOT HELD | -- | S I | BSR gf (the NIST "2006JPhB" code) | B-spline R-matrix | via NIST and Amarsi 2025 Table 1 | |

**Gap check against the P campaign.** P missed (i) a modern theory gf set (Nahar BPRM) and (ii) a new NLTE atom
(Andrievsky & Korotin 2026) until late. For S the equivalents were searched explicitly and are now held: Li+2026
GRASP (machine-readable, per-line class) and Korotin & Kiselev 2024. Also new: Civis+2024 revised S I levels.
Still not held: Zerne 1997 full text, Deb & Hibbert 2008, Zatsarinny & Bartschat 2006 (library queue, RYA-1283).

**Post-run sweep (2026-12-02).** Six stellar/collision papers were listed as unchecked when the ORCH ran; checked
afterwards. None adds an S I line or changes a gf, so the run stands.

| Source | Held | Finding |
|---|---|---|
| Caffau+2007, A&A 470 699 | yes | Solar 1045 nm triplet: flux EW 13.66 / 6.87 / 10.65 pm; log gf 0.26 / -0.43 / 0.04 (ours 0.25 / -0.447 / 0.03). Takeda 1D NLTE 7.31 vs 675.7 nm 7.14: independent record of the triplet-high offset (W1, RYA-1416); their EWs match our full-profile EWs, not Amarsi's W_F. |
| Caffau+2005, A&A 441 533 | yes | 74 stars, optical multiplets; quotes literature solar 7.20-7.22, no solar measurement. |
| Matrozis+2013 | yes | [S I] 1082 nm in giants; adopts Grevesse+2007 7.14. |
| Duffau+2017, A&A 604 A128 | yes | GES 1301 stars; adopts 7.16. |
| Ryde 2006, A&A 455 L13 | NOT HELD | [S I] 1082 nm, disk stars (abstract). |
| Belyaev & Voronov 2020, ApJ | NOT HELD | S+H rates inside Amarsi's atom; we use Amarsi's corrections, no direct use. |
| "Kochukhov 2024" | -- | No such S paper found; the entry in my unchecked list was wrong. |

## 4. Line inventory (Phase 3)

Canonical S I rows: 2201 (near-UV 23, VIS 1404, red-optical 505, NIR 19, H 87, K 76; I-band counts from prepare).
After the D1 repair: graded (lab or NIST >= C) per band -- red-optical 4, NIR 6, H 11, K 4, VIS 0, near-UV 0.

Validated abundance diagnostics (literature sets, telluric-verified):

| Line (air A) | Lower-upper | EP | log gf (source) | sigma | Sets | Telluric | NLTE/3D |
|---|---|---|---|---|---|---|---|
| 4694.113 | 4s 5S2 - 5p 5P3 | 6.525 | -1.673 (Scott theory mean) | -- | AGSS21 | CLEAN | Amarsi atom (grid to extend) |
| 4695.443 | 4s 5S2 - 5p 5P2 | 6.525 | -1.829 Scott / -1.79 Amarsi | -- | AGSS21, A25 | CLEAN | A25 Table 3 |
| 6757.171 | 4p 5P3 - 5d 5D (blend) | 7.870 | -0.353 Scott | -- | AGSS21 | CLEAN | PySME grid |
| 8670.183 | 4p 5P1 - 4d 5D0 | 7.866 | -0.879 Scott / -0.87 A25 | -- | AGSS21, A25 | CLEAN | A25 Table 3 |
| 8694.626 | 4p 5P3 - 4d 5D4 | 7.870 | canonical NIST C +0.052 (BSR); Scott +0.101, A25 +0.11 | 0.097 (NIST C) | AGSS21, A25 | CLEAN | A25 Table 3 |
| 10455.449 | 4s 3S1 - 4p 3P2 | 6.860 | +0.250 Zerne | 0.0094 | AGSS21, A25 | CLEAN | A25 Table 3 |
| 10456.757 | 4s 3S1 - 4p 3P0 | 6.860 | -0.447 Zerne | 0.0107 | AGSS21, A25 | CLEAN | A25 Table 3 |
| 10459.406 | 4s 3S1 - 4p 3P1 | 6.860 | +0.030 Zerne | 0.0096 | AGSS21, A25 | CLEAN | A25 Table 3 |

Telluric verification of every set line and every graded S I line above 9000 A:
`data/audit/orchestrator_prepare/solar_S_telluric_verification.csv`. 9212.86 / 9237.54 / 9649.57 (water, T 0.42-0.63)
and 11390.12 are TELLURIC_BLEND; 13776-13832 and 18929 fall in the 1.4/1.9 um water gaps (no transmission model, no
IR product may be reported there); the H-band 15469-16593 lines are CLEAN.

## 5. Historical gf audit (Phase 4): RYA-492 / Costa Silva S I Mult. 8

Observations (primary text, Costa Silva+2020 Sect. 3, local PDF):
- Lines 6743.483/6743.540/6743.640 and 6756.750/6757.000/6757.175 from Kurucz (2004) and Wiese et al. (1969).
- "the values of log gf were slightly adapted [for 6743.483 and 6743.640] ... so that the lines would better match the
  Kurucz Atlas solar spectrum and we could obtain A(S) = 7.12 dex". 6757.000/6757.175 were moved in wavelength only.
- Adapted values: 6743.483 -1.27 (was -1.2473), 6743.640 -0.93 (was -0.8943); 6743.540 -0.95 Kurucz.

Measured here:
- The adapted three-component total gf is log -0.548, equal to the Kurucz total (-0.548) to 0.0001 dex: the
  calibration *redistributed* gf between components; it did not scale the multiplet.
- Independent theory, Li+2026 GRASP (estimated class B): 6743 components -1.383 / -1.031 / -1.141 (total -0.684),
  i.e. the Kurucz/Costa Silva gf is 0.136 dex stronger. 6757 components: GRASP -0.428 / -1.014 / -1.858 vs
  Kurucz/BSR/NIST D+ -0.35 / -0.94 / -1.78 (+0.07-0.08 dex), the BSR-GRASP difference Amarsi 2025 flags.
- In the authoritative store: canonical gf_113247 (6743.5466, one row for the blend) = -0.5476, reference
  "Costa Silva+2020 ... emp.+Kurucz2004 (RYA-492)", tier OTHER, no sigma, in_synth True. Grade: none (correct; it
  must never be graded: an assumed solar abundance entered it).

Conclusions:
- The Costa Silva gf are solar-calibrated (A(S) = 7.12 assumed). An abundance from them is not an independent test of
  any solar S value and is not used as one here.
- The old Codex 7.486 (RYA-557) is not a measurement of record: reduced chi2 ~137 on both windows, and the gf swap
  moved it only -0.03 (RYA-492 json). It is superseded by the ORCH products of this campaign.
- Recommended (Ryan's call, not done): restore gf_113247 to an independent value (Kurucz/Wiese base, or GRASP
  components with their class), keeping the Costa Silva value as a provenance-tagged calibrated branch.

## 6. Engines and models (Phase 6) -- availability matrix

| Treatment | S I status | Source |
|---|---|---|
| 1D LTE (Turbospectrum/iSpec, MARCS) | available | production |
| 1D NLTE, Amarsi 2025 atom via PySME grid | 2 lines (6748/6757); extension owed on Sirius | `S_Amarsi2025_PySME.csv` |
| 1D NLTE, cited (Amarsi 2025 Table 3, flux) | 6 lines | `solar_nlte_tables.yaml` (S) |
| 3D NLTE, cited (Amarsi 2025 Table 3, flux) | 6 lines | same; a published same-EW correction, not an in-transfer Codex 3D calculation |
| Gerber / Turbospectrum NLTE deck | none: no S deck staged | -- |
| OpenMULTI3D / Bride | none: no S model atom in the OM decks (the Amarsi atom is not public as a MULTI file) | -- |
| <3D> / Stagger 3D LTE in-transfer | not run for S | -- |

## 7. Results -- ORCH run 2026-11-30 (Sirius, `run_pipeline.py --star solar --element S --jobs 2 --publish`)

88 cells published, 0 held, 32 dropped (Deep, by rule). Products: `data/products/solar/S.json`; per-line CSVs and
budgets: `data/results/orchestrator/budget/solar_S/`. Engines that have no S deck are HELD with the reason named
(Gerber 1D/<3D>, OpenMULTI3D/Bride): see Sect. 6.

Main published cells (A(S), Asplund-style sigma, n lines):

| Band | Holding | Grade | 1D LTE | 1D NLTE (ENGINE-A) | 3D NLTE (cited A25) | Lines |
|---|---|---|---|---|---|---|
| NIR | KP1984 molecfit (flux) | Reference | 7.341 +/- 0.024 (3) | 7.181 +/- 0.093 | 7.191 +/- 0.091 | 1045 nm triplet, Zerne gf |
| NIR | CRIRES+ Y (Vesta, flux) | Reference | 7.249 +/- 0.035 (3) | 7.108 +/- 0.088 | 7.108 +/- 0.089 | 1045 nm triplet |
| H | CRIRES+ H rya1232 | Codex | 7.009-7.060 (9) | 6.982-7.039 (PySME) | -- | NIST C/C+ (BSR) |
| H | CRIRES+ H rya1094 | Codex | 7.012-7.057 (9-10) | 6.990-7.038 | -- | same |
| K | CRIRES+ K | Codex | 6.910-6.947 (4) | 6.892-6.929 | -- | 3 of 4 TELLURIC_BLEND (see below) |
| red-opt | KP1984 molecfit | Reference | 7.573 +/- 0.024 (2) | 7.543 | 7.534 | 8679.64 / 8680.46 (NIST C) |
| red-opt | KP1984 molecfit | Codex | 7.383 +/- 0.081 (4) | 7.277 | 7.180 (1) | incl. 8670.24 / 8694.71 |
| VIS | KP / HARPS | Reference (set) | 6.79-7.82 (1-3) | 6.77-7.80 | 6.76-7.79 | 4694/4695/6757 |

## 8. Validation and defects found by the run

**W1 (Warning) -- the 1045 nm triplet reads +0.1 to +0.2 dex above Amarsi+2025 with the same gf and broadening.**
Measured, step by step (scripts in the RYA-724 scratch record; numbers reproducible from the atlases on Sirius):
1. Broadening is identical: the IR list's log gamma6 = -7.333 equals ABO sigma = 625, alpha = 0.228 (Amarsi Table 1).
2. Observed full-profile flux EWs (Voigt fit, free continuum) agree across four independent disc-integrated spectra:
   IAG Reiners 2016 13.24/6.37/10.54 pm, IAG Baker 2020 13.19/6.48/10.49, KP1984 13.24/6.40/10.51,
   CRIRES+ Vesta 12.75/6.12/9.91. Amarsi Table 2 W_F (IAG) = 11.30/5.42/9.35 -- reproduced only by integrating
   +/-0.27 A around each core (11.0/5.9/9.0): their W_F omits the damping wings (~15% of the EW).
3. Our 1D LTE MARCS model (xi 1.0) full-profile EW at A = 7.13: 12.23/5.92/9.63 pm; the observed 13.2/6.4/10.5 pm
   inverts to ~7.21/7.20/7.21 by EW. The profile fit gives 7.29/7.34/7.35 (KP): a further ~+0.1 dex, because the fit
   weights the core, which NLTE deepens and 1D LTE cannot reproduce.
4. The cited NLTE/3D corrections (Amarsi Table 3, flux) are same-EW differences. Applied to a profile-fit LTE
   abundance of a strongly NLTE line, they under-correct by roughly the core bias.
Conclusion: the triplet's 1D LTE profile-fit value is biased high (~+0.1) for a known reason; the EW-convention
difference (~+0.08) is a real disagreement with Amarsi's W_F about the wings, not a fit failure (chi2_r 1.2-3.0).
Not a gf problem. Follow-up: an EW-route (or NLTE-synthesis) cell for strongly NLTE lines.

**W2 (Warning) -- 8679.64 / 8680.46 (NIST C) give 7.57.** They sit in the wing of N I 8680.28 (strong). Graded by
NIST class, not used by any solar study. Reported, not culled (culling is Ryan's act).

**W3 (Warning) -- 8670.24 carries a BQZ gf of -1.21 in canonical_gf** vs Scott -0.879, Amarsi -0.87, NIST -0.908
(D+). The line gives 7.93 in every holding; with the literature gf it would be ~7.6, still high: the KP fit finds
0.00 pm with a free Voigt (the line is 0.47 pm in flux, at the noise). Not adopted (ungraded set line; rule).

**W4 (Warning) -- VIS set lines are unreliable in our holdings.** 4695.44 (0.74 pm) ranges 6.79 (KP 2005) to 7.82
(HARPS); 4694.11 7.15-7.48; 6757.15 7.03-7.07 (consistent). Sub-1 pm lines on continuum-limited atlases.

**K band.** 22707.74 / 22795.03 / 22888.49 are TELLURIC_BLEND by the CRIRES+ Paranal transmission (core T 0.85-0.91)
and 22526.05 is WEAK_TELLURIC_CORRECTED; the K value (6.91-6.95) rests on corrected-but-absorbed pixels.

Literature comparison (photospheric; meteoritic CI 7.14 +/- 0.04 is separate):

| Source | A(S) | Basis |
|---|---|---|
| AG26 | 7.06 +/- 0.04 | 3D NLTE disc-centre (Amarsi 2025) |
| Amarsi+2025 flux | 7.03 +/- 0.05 | 3D NLTE flux, IAG |
| AGSS21 / Scott+2015 | 7.12 +/- 0.03 | 3D LTE + 1D NLTE, S_H 0.4 tuned |
| Caffau & Ludwig 2007 | 7.15 +/- 0.05 | [S I] 1082 nm, 3D LTE |
| Lodders+2025 | 7.16 +/- 0.11 | compilation |
| Codex triplet 3D NLTE | 7.11 (CRIRES) - 7.19 (KP) | profile fit + cited A25 corrections (W1: biased ~+0.1) |
| Codex H band 1D NLTE | 6.98-7.04 | NIST C/C+ BSR gf, 9-10 lines |
| Codex 1045 by EW (diagnostic) | 7.21/7.20/7.21 1D LTE -> 7.04/7.08/7.05 with A25 flux 3N-1L | not an ORCH product |

Recommendation (evidence, not tuning): the ORCH product is the record. Read with W1, the two independent routes
that avoid the profile-core bias -- the triplet by EW with Amarsi's flux 3D NLTE corrections (7.04-7.08) and the H band
in 1D NLTE (6.98-7.04) -- agree with AG26 7.06 +/- 0.04. The old Codex 7.486 (Costa Silva gf) is retired.

### 8b. VIS holdings disagreement -> S I 4695.443 quarantined (2026-12-02)

`--coverage` flagged 14 holding disagreements; the VIS ones (HARPS 7.4-7.8 vs KP2005 6.76-6.91 on the S_AGSS21 /
S_AMARSI2025 sets) are one line. Per line, same line list, three spectra:

| line | KP2005 | KP1984 | HARPS |
|---|---|---|---|
| 4694.113 | 7.148 | -- | 7.205 |
| 4695.443 | 6.785 (chi2 5.8) | 7.383 (chi2 7.8) | 7.822 (chi2 66) |
| 6757.150 | 7.066 | -- | 7.031 |

4694 and 6757 agree across holdings (6757 sits on Amarsi's 7.06). 4695.443 does not, and the cause is measured:

* S-removed synthesis (GESv6 + canonical gf, MARCS 1D LTE) is clean at 4695.44 (0.997-0.999): no V/Nb/Gd blend
  contributes. At A = 7.06 the line is 8% deep, EW 5.7 mA in +/-0.2 A.
* The observed model-clean pixels either side of the line differ by 2% in BOTH spectra (1.02 at 4695.29-4695.35,
  1.00 at 4695.56-4695.62, model 0.999). Over +/-0.2 A each 1% of continuum is ~4 mA of EW, i.e. the whole line,
  ~0.4 dex. The result is set by where the continuum is put, not by the Sun.
* The fixed +/-0.62 A synthesis window also contains strong Fe/Cr/Ce features at 4694.85, 4695.13 and 4696.04; a
  one-parameter fit absorbs their residuals into A(S) (HARPS chi2 66).

Disposition: `data/registry/problem_children.csv` S I 4695.443, CONTINUUM_LIMITED, exclude, active. Measured and
tabled, not aggregated. Amarsi+2025 keep the line (3D fit, their own continuum); this is a limit of our 1D fixed-window
fit on a 5 mA line, not a claim about the line.

Feed after the quarantine (v1.108, 2026-12-02; only S|I|VIS records moved, no other element):

| VIS, S_AGSS21 set | KP2005 | KP1984 | HARPS |
|---|---|---|---|
| 1D-LTE (n=2: 4694.113, 6757.150) | 7.107 | 7.272 | 7.118 |
| ENGINE-A 1D NLTE (n=1: 6757.150; 4694 has no departure) | 7.049 | 7.051 | 7.014 |

Withdrawn into `quarantine` with the reason, artifacts kept in `budget/solar_S/superseded/`: the 9 VIS products built
on 4695.443 alone -- S_AMARSI2025 ENGINE-A and ENGINE-A-3DNLTE (x3 holdings; the set has no other VIS line) and
S_AGSS21 ENGINE-A-3DNLTE (x3; no other VIS line has a cited 3D-NLTE correction). Withdrawn with
`publish_product.py --quarantine-where band=VIS --quarantine-where selector=...` (repeat = AND, added here).

Defects in the ORCH found on the way (Warning; logged, not fixed here):

* A treatment that a rebuild correctly does NOT produce (its only line quarantined) leaves its earlier
  `stage/*_<treatment>_products.csv` in place. Neither the `--patch` path nor a `--force` rebuild removes it, and publish
  sweeps it back in as current. Fix belongs in `derive_band_products` (remove the stale stage file on NOT PRODUCED)
  or in `_withdraw_superseded` (a cell that RAN and did not re-emit a treatment withdraws it, even in a narrowed run).
* The ANOMALOUS_SCATTER gate takes n=1 pools as peers. Their sigma_stat is the 0.01 dex quantiser floor, stated as
  UNMEASURED, so a sound 2-line pool reads 6-29x "anomalous". The stale n=1 products above quarantined the rebuilt
  1D-LTE products this way until they were withdrawn.

### 8c. Engine reach, re-checked 2026-12-02

* Gerber+2023 decks cover H, O, Na, Mg, Si, Ca, Ti, Mn, Fe, Co, Ni, Sr, Ba: no S. Gerber 1D and mean-3D legs stay
  HELD for want of an input, not a run.
* Amarsi's Zenodo record (v7, 17064337) holds S departure coefficients (already our ENGINE-A grid) but no model atom.
  RYA-402 (Family-B) routed Amarsi grids through PySME; that stands.
* OpenMULTI3D / Bride need an S MULTI atom. Amarsi's ingredients are public except one: levels (NIST), gf (Li+2026,
  held), photoionisation (Opacity Project), e-collisions (OpenADAS), H collisions Kaulakys (formula) + Belyaev &
  Voronov 2020 charge transfer (paywalled, NOT HELD). Building that atom is a project, not a run.
* Asplund geometry (mu=1, Liege): owed by the checklist; run 2026-12-02 (`--asplund-mu1`).

## 9. Atomic Lab / Theoretical Codex candidates

- S I 4694.11, 4695.44, 8670.18, 8694.63: theory-only gf (CIV3 vs GRASP differ 0.08-0.15 dex). Li+2026 GRASP gives
  per-line estimated classes (VizieR table in `data/reference/s_li2026/`).
- S I 6743/6748/6757 (Mult. 8): BSR (NIST D+) vs GRASP class B differ 0.07-0.14 dex; Costa Silva values solar-calibrated.
- H-band 15400-16597 and K-band lines: NIST C/C+ from BSR only; GRASP comparison is the next independent check.
- 9212.9/9228.1/9237.5: PySME NLTE not derivable (unbracketed EW at grid nodes); telluric anyway.
- 7725.05 [S I]-type 1D-1S: no LS-allowed upper level in the grid's label table.
