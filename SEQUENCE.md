## 2026-12-24 — #658, #660-#661 landed on main (not yet merged into the RYA-1395 branch)

> **Current as of `main` 19d6ff69** (PR #661).

- **RYA-734** — `22cf7a3d` PR #658: solar K (ORCH publication). Record: the RYA-734 PR.
- **RYA-730** — `c18020f9` PR #660: solar Mn (ORCH publication).
- **RYA-730** — `19d6ff69` PR #661: Mn headline text (visible 3D NLTE value on Asplund's lines, 5.412 ± 0.047).

## 2026-12-15 — #655-#656 landed on main (not yet merged into the RYA-1395 branch)

> **Current as of `main` 932cad9b** (PR #656).

- **RYA-740** — `07a82ddf` PR #655: solar Li (ORCH publication; Li v1.42, 0.957 ± 0.071 with the 3D-model spread priced; blend harness on our engine; cited-NLTE registry scoped per element). Record: docs/audit/rya740/li_campaign.md.
- **RYA-1420** — `932cad9b` PR #656: G6 3D synthesis of the O I 777 triplet on STAGGER from 1.5D Bride NLTE departures (1,600-column trace, A(O) 8.693, limb-centre +0.011 dex).

## 2026-12-02 — #648-#649 landed (merged into the RYA-1395 branch)

> **Current as of `main` 7cd8cfc8** (PR #649).

- **RYA-724** — `657f2c7f` PR #648: first ORCH run for Solar sulfur (88 published, 0 held, 32 dropped).
- **RYA-717** — `7cd8cfc8` PR #649: P H-band Theoretical Codex set P_NAHAR2025 (P I 17112.45 kept as a held candidate).

## 2026-11-30 — #647 landed (merged into the RYA-1395 branch)

> **Current as of `main` fd587a03** (PR #647).

- **RYA-1282** — `fd587a03` PR #647: Bride O41f departure grid re-solved with the UV line haze (43,218/43,219 nodes); admission HOLD.

## 2026-11-30 — #641-#642 landed (merged into the RYA-1395 branch)

> **Current as of `main` 0341a30e** (PR #642).

- **RYA-1397** — `46d452a0` PR #641: Solar Cr I 4829 Å abundance published.
- **RYA-717** — `0341a30e` PR #642: Solar phosphorus first ORCH publication (P v1.20, 5.459 ± 0.101).

## 2026-11-27 — RYA-1395 landed (#636); n5 RCI running (this branch)

> **Current as of `main` 700af50c** (PR #636).

- **RYA-1395** — `700af50c` PR #636: own GRASP O I model through v83b (n3–n5 correlated; n6 E1 anomaly traced to rbiotransform conditioning; rtransition has no reverse-order support). HOLD, report only.
- **RYA-1395** (this branch) — v84 sized the weight-selected RCI on n5 (MR at weight > 0.05 equals the MCDHF MR; 394k even / 173k odd CSFs after rcsfinteract); v85 RCI done (energies fixed; 777/844/130 within 0.01 dex of Li; D/E gauge gap 0.96 → 0.72); v86 Breit + QED done (the 135.6 nm spin-forbidden lines go from +0.10/+0.14 to 0.00 vs Li; strong lines unchanged; D/E gap 0.72/0.70 → 0.67/0.69); v87/v87b graded by Li's own dT~ rule (control reproduces Li 987/989): C 177 / D 214 / E 603, no A/B, because our Coulomb gauge is ~12% off on the strongest lines (Li 1.5%); Babushkin agrees with Li and with all 27 experimental gf. HOLD, report only. v88 (f-orbital relabel control, external drive) FAILED_RETAINED at the n5 fixture gate: strong lines (log gf ≥ −1, no f level) are order-invariant to 0.0006 dex, but weak and 4f/5f-mixed lines move 0.01–8 dex with orbital order (a numerical floor on lines below log gf −4); v88b re-gates the n5 arms on strong-line invariance and ran n6: the f relabel turns 777 from +2.3 dex to within 0.23 of Li and the class A gauge gap from 2.2 to 0.15, but 130 nm stays 0.8–1.9 dex off; the n6 d block is the remaining ill-conditioned one (multiplier 231). v89 relabels d as well (multipliers ≤ 8) and CURES n6: key lines within 0.05 dex of Li (777 +0.02 consistent, 130 −0.05), classes A/B/C at n5 quality, D/E gauge gap 0.96/0.85 → 0.69/0.64. v90/v90b size the n6 RCI: 1.02M / 418k CSFs, ~117 GB angular (98 GB without 6h) — more than the free disk; v91 stopped at a list gate (rcsfinteract selection is basis dependent under relabelling); v91b (the full n6 RCI, f + d relabelled, Breit + QED) FAILED_RETAINED in even rangular at the 12 GiB cap (SORT of 425.7M V(k=2) coefficients); GRASP2018 rci does not read rangular's files at all (it computes angular coefficients itself and keeps the Hamiltonian on disk when large), so v91c drops rangular, gated by a byte-identical rerun of the v86 odd rci; v91c passed its control (byte-identical v86 rci without angular files) and finished the n6 RCI for both parities (21.4 h even, 4.4 h odd, ≤ 2.2 GB); E1 running. 143 GB of regenerable scratch deleted with a manifest (data/audit/rya1395/scratch_cleanup_20261202). v91c E1 done: key lines within 0.035 dex of Li; v92 grading B 63 / C 127 / D 369 / E 435 (first class B). Class A blocked by an even/odd orbital energy imbalance (~14,300 cm-1); v93 sized a joint-parity n6 orbital optimisation: GRASP accepts both parities in one list, rangular 6.4 GB / 0.8 h, ~1.8 h per rmcdhf iteration (~70 h for a full joint n6 vs 60 h separate). v94c built the s0 stage on one shared core (after v94/v94b gate stops at even 4p and odd 5d); s0 balance unchanged (joint -12,755 vs separate -11,899 cm-1 on 3s 5S2). v95 sized joint n=7+ correlation layers: 144k-755k CSFs, ~5 weeks of rmcdhf for the ladder (vs 60 h separate n6). v96 audit: the offset is our s0 even core (optimised on 2p4 alone): -20,707 cm-1 separate vs +226 on the shared core; v97 reruns the n3-n6 layers on the v94c shared core: n3-n5 keep the parity offset at -1.7k to -2.8k cm-1 (v77 -14.5k to -14.9k), D/E gauge gap 0.96/0.85 -> 0.75/0.54 at n5; n6 done (offset -5.9k), but its E1 needs the v89 f+d relabel (multipliers f 2.9e5, d 74 unrelabelled).
## 2026-11-29 — RYA-717 Solar phosphorus (this branch)
## 2026-12-24 — RYA-730 solar Mn published (this branch)

- **RYA-730** — first ORCH publication of solar Mn (feed v1.1099: 818 live products, 28 quarantined; 10,174 lines, theoretical included; cell and line coverage DONE, 0 owed). Graded visible Mn I on HARPS and both Kitt Peak atlases: 1D LTE 5.31-5.34, 1D NLTE 5.34-5.39, cited 3D NLTE 5.41-5.44, mean-3D NLTE 5.46-5.47 (AG26 5.47 +/- 0.08, AGSS21 5.42 +/- 0.06). Asplund mu=1: 12 lines 5.315 in 1D LTE, mean -0.012 from Scott+2015 on the same lines. Resonance lines 0.11 dex low in LTE, 0.07 in mean-3D NLTE. Scatter gate compares measured scatters of one line set and abstains below 3 lines (141 -> 13 Mn quarantines; no new flag on 17 published feeds). IAG near-IR single line 9332.05 (6.73) withdrawn. Record: `docs/audit/rya730/mn_campaign.md`.

## 2026-12-23 — RYA-730 solar Mn (this branch); #658 and #659 landed

> **Current as of `main` e49708f8** (PR #659; #658 landed as 22cf7a3d).

- **RYA-734** — `22cf7a3d` PR #658: first ORCH publication of solar K (feed v1.57, 51 products, coverage DONE), the J-edge band, the per-line coverage gate and the NIST J-component hold. The entry below was written on its branch.
- **RYA-1420** — `e49708f8` PR #659: Bride G6 steps 2-3 (coupled 3D for O I 777, 6,400-column check); not this branch's work, recorded for the ledger only.
- **RYA-730** (this branch) — Mn inputs and run: every Mn I-IV line UV to K on every engine, Mn-only gap bands (its J band stands for J-edge), hyperfine overlay, Amarsi 2020 ENGINE-A table, merged-line NLTE lookup, coverage-gate faults fixed. No Mn product yet. Record: `docs/audit/rya730/mn_campaign.md`.

## 2026-12-16 — RYA-734 solar K (this branch)

- **RYA-734** — first ORCH publication of solar K (v1.57; 51 products: 1D LTE, ENGINE-A 1D NLTE, cited AGSS21 3D NLTE; coverage DONE). Headline K_AGSS21 3-line set on Kitt Peak 1984 molecfit, 3D NLTE 5.217 ± 0.048 (AGSS21 5.07); site PR #120. NIST J-component defect fixed in 12 K I gf rows and wired as a PROCESS step 6 hold (`pipeline/nist_jcomponents.py`); K ENGINE-A grid extended to 67 lines (5 placeholder-zero lines dropped, generator fixed); 7664 excluded (telluric), 8503/8505 and 11690/11772 flagged. Record: `docs/audit/rya734/k_campaign.md`.

## 2026-12-15 — RYA-740 Li 7Li only (this branch); #655 and #656 landed

> **Current as of `main` 932cad9b** (PR #656; #655 landed as 07a82ddf).

- **RYA-740** — `07a82ddf` PR #655 landed (Li blend work, v1.42). This branch: per-star `isotope_fractions` (`config/stars.yaml`, `pipeline/star_isotopes.py`, element-scoped `isotope_mix` ledger input); the Sun's Li is 7Li only (Ryan); Li republished v1.60, headline 0.937 ± 0.072 (every product -0.020), coverage DONE.
- **RYA-1420** — `932cad9b` PR #656 landed (G6 3D synthesis); not this branch's work, recorded for the ledger only.

## 2026-12-09 — RYA-740 solar Li (this branch)

> Base `main` d4b8cf9e.

- **RYA-740** (this branch) — first ORCH publication of solar Li (v1.12; 12 products: 1D LTE + cited Wang+2021 3D NLTE; verdict PASS). Headline 0.957 ± 0.040 (AGSS21 0.96). Li 6707 gf repaired to NIST components; fitter bracket floor (pinned every Li fit at 1.000) replaced; RYA-563 upper-limit disposition re-evaluated to synthesis on a measured detection. Site PR carries the Li page, appendix, Sun table and sitemap. Record: docs/audit/rya740/li_campaign.md.

## 2026-12-02 — RYA-724 solar S landed (#648)

> **Current as of `main` 7cd8cfc8** (PR #649; #648 landed as 657f2c7f).

- **RYA-724** — `657f2c7f` PR #648: first ORCH publication of solar S (feed v1.88; 88 published, 0 held, 32 Deep dropped; coverage DONE). NIST ASD S I statistical-weight defect (g=2J) repaired in the NIST pull (455 rows; graded S I 2 -> 27). Amarsi+2025 flux 1D/3D NLTE registered as a cited table; PySME S grid extended to 19 graded lines; per-line telluric verification. Triplet 3D NLTE 7.11-7.19 (profile fit, ~+0.1 biased: RYA-1416); by EW 7.04-7.08; H band 1D NLTE 6.98-7.04. Restales P (RYA-1417). Record: docs/audit/rya724/s_campaign.md. Follow-up on this branch: post-run literature sweep; S I 4695.443 quarantined (CONTINUUM_LIMITED).
## 2026-12-02 — #648 landed; Bride haze scattering and solar 777 centre-to-limb test (this branch)

> **Current as of `main` 7cd8cfc8** (PR #649).

- **RYA-724** — `657f2c7f` PR #648: solar sulphur through the ORCH, first S product (88 published, 0 held, 32 dropped); NIST ASD S I g-weight fix (displayed g = 2J; 455 rows repaired); S_AMARSI2025 set; Amarsi+2025 Table 3 cited S I NLTE. 1045 triplet 3D NLTE (cited) 7.19 KP / 7.11 CRIRES+ Y; H band 1D NLTE 6.98-7.04; AG26 7.06.
- **RYA-1282** — Full 1D background-scattering operator (`scattering_operator='full'`, Newton + Ng; default unchanged) lets the haze run with MULTI's van Regemorter scattering split: triplet levels move <= 0.01 dex on 8 nodes (Amarsi+2020 <= 0.01), absorption-only kept (Lind & Amarsi 2024). Solar O I 777 centre-to-limb vs Pereira+2009b Table 1 (HM74, xi 1.0): limb-centre A(O) LTE +0.41, Bride +0.07 (mean 8.75); the haze moves the Sun <= 0.003 dex either way; MARCS fails (+0.26) as Pereira found. Residual points at the atom's H collisions / 1D. Experimental; no grid or product changed (v302). `docs/audit/rya1282/haze_scattering_and_solar_clv.md`.

## 2026-11-30 — Bride O41f grid with UV line haze; main 94119436 integrated

- **RYA-1282** — Bride O41f departure grid re-solved with an absorption-only VALD UV line haze (solar + all held per-target lists, 321,050 lines): 43,218/43,219 nodes over 3,929 MARCS models ([Fe/H] -1.5..+1.0), retry presets + warm start; top cap and MALI plugin v2 keep a weak NLTE inversion exactly (as MULTI 2.3/Lightweaver); s7000/1.5/+0.5 A(O) 10.1 dropped (Ryan). Bride vs corrected MULTI 2.3 p90 0.028->0.012 (pp), 0.074->0.035 (sph); vs Amarsi+2020 sph p90 0.435->0.402, dwarfs unchanged. Grid experimental, admission HOLD. Superseded PR #598 closed (content carried via #620) (v301).

## 2026-11-19 — Bride collision semantics fixed; RYA-470 landed on main

- **RYA-470** — PR #627 (V line inventory) merged to main as c5d53e7d; not integrated into this branch.
- **RYA-1282** — Bride MULTI-to-LW converter now applies MULTI GENCL collision semantics (CH downward; CH0 directed with detailed-balance reverse); the RH CH0 reading failed the LTE limit and the RH CH reading misses the Gerber+2023 departures (0.088 vs 0.0047 dex). MARCS 5750/4.5: triplet b within 0.0047 dex of Gerber+2023 MARCS O grid, 7772 NLTE/LTE +13.3% (was +1.2%). collision_convention ledger defect fixed c364add1 (v300).

## 2026-11-18 — Main integration and Claude handoff

- **RYA-1388** — Main78ab9eb0/PR626 integrates ORCH line-subset patch/publish and Fe1.612; main bytes retained, no Bride remeasurement.
- **RYA-1371** — Resolve main/branch register and bibliography conflicts, retain all v298 science holds, prepare Claude resume record (v299).

## 2026-11-16 — Actual interior radiation probe

- **RYA-1371** — 32new samples expose2.55percent interpolation mismatch; all ancestors retained under cap, global convergence remains open (v298).

## 2026-11-16 — Saved-field quadrature budget

- **RYA-1371** — BF integration and represented-field refinement separated; actual interior radiation and model admission remain open (v297).

## 2026-11-16 — Joint fixed-state oxygen coefficient/rate milestone

- **RYA-1371** — Joint LTE/source-direction inverses verified in coefficients and rates; numerical and physical admission remain open (v296).

## 2026-11-15 — Full oxygen LTE shape and inverse-input milestone

- **RYA-1371** — Both ion stages reconstructed; LTE/inverse-collision coupling measured. Joint operator and absolute EOS remain open (v295).

## 2026-11-15 — Emission and lower-boundary profile axis

- **RYA-1371** — Both emission profiles measured at fixed populations; independent rates pass. Active thermal/LTE closure remains open (v294).

## 2026-11-15 — Thermal component ownership contract

- **RYA-1371** — Background Kirchhoff and collision reciprocity audited on actual full grid; mixed Planck profile measured and disconnected level41 explicit. Background/lower-boundary emission-profile axis next; science HOLD (v293).

## 2026-11-15 — Joint continuum opacity and rate control

- **RYA-1371** — Native alpha opt-in tested with fresh fixed-population RT and independent rates; default exact, residual essentially unchanged. Complete thermal-profile contract next; science HOLD (v292).

## 2026-11-15 — Second native refinement and FUV contract

- **RYA-1371** — Native86048node comparison and full-state FUV factorial diagnostics complete; thermal-profile floor distinguished from remaining consistency/convergence work, no physics adoption (v291).

## 2026-11-15 — Executed native continuum refinement

- **RYA-1371** — Original-grid/observer112binary reproduction exact;59003node native solve and refined-state bridge replay complete, remaining4->41FUV convergence OPEN (v290).

## 2026-11-15 — Native continuum quadrature/refinement preparation

- **RYA-1371** — All22BF/56depth Gaussian integrals expose native sampling sensitivity; dry59003node grid retains all original nodes, no new RT or adoption (v289).

## 2026-11-15 — Saved native radiation controls

- **RYA-1371** — Saved native J/BF reconstruction and separate field/thermal comparisons completed; whole-field reconstruction and continuum quadrature remain OPEN, no new RT or adoption (v288).

## 2026-11-15 — Oxygen continuum interpolation diagnostic

- **RYA-1371** — Compiled native frequency-Hermite oracle distinguishes interpolation contribution from remaining6/7->40 gap; frozen-field max6.26e-4, no RT adoption (v287).

## 2026-11-14 — Main landing reconciliation

> **Current as of `main` 4994897f** (PR #622; ledger reconciliation only, no production files imported).

- **RYA-728** — Merged PR #622 at4994897f: solar Cr199products, coverage DONE with203held cells; unlabelled NLTE pools HELD; emitting-row model fingerprints. NIR Cr I6.11 remains unexplained. Source: ticket close-out2026-11-15T01:28:51Z and merged diff. This branch has not rerun Cr or changed its products.

## 2026-11-14 — Oxygen field feedback and continuum quadrature

- **RYA-1371** — Continuum balance budget localizes peak BF gap and accounts shared-grid BB changes; science HOLD (v285).

- **RYA-1371** — Native background-knot sampling tested; Fe next-element plan/resource/ion coverage audited, science HOLD (v284).

- **RYA-1371** — Adaptive continuum and same-node higher-order checks localize unresolved UV quadrature;83 tests, HOLD (v283).

- **RYA-1371** — Thermal/strength controls bounded; node doubling exposes OII continuum quadrature sensitivity, adaptive checks next (v282).

## 2026-11-12 — Oxygen shared-grid convergence

- **RYA-1371** — Absolute rates verified; fixed-J thermal terms explain only2.8% of residual,8446 field-feedback test next (v281).

- **RYA-1371** — Integrated BB/BF thermal checks isolate rate-formulation difference; fixed-J absolute replay next (v280).

- **RYA-1371** — Native LTE and collision reciprocity reconstructed; joint thermal qualification next, scientific HOLD (v279).

- **RYA-1371** — Shared4/8/16 numerical convergence and analytic thermal convention canary archived; physical qualification remains HOLD (v278).

## 2026-11-11 — native ghost-boundary qualification

- **RYA-1371** — Native refinement/shared-field checks improve rate comparison; all27instrument/11mode UV-IR targets mapped, full validation open (v277).

- **RYA-1371** — Seven physical-rate grid controls expose coarse-grid agreement bias; dominant8446 pumping isolated, native refinement next (v276).

- **RYA-1371** — Native physical-rate export preserves145 binaries; exact-stage closure measured, remaining transfer differences isolated (v275).

- **RYA-1371** — Source ghost geometry brings all O populations within1.24% of native; fresh coupled/restart passes, physical gates open (v274).

## 2026-11-10 — restored source-width component

- **RYA-1371** — Full-source coupled O/restart passes fresh rates; VIS parity close, outer UV/LTE and solar qualification open (v273).

- **RYA-1371** — Compiled collision binding and stale-state guards pass; full atom/UV/BF reconciliation precedes coupled SE (v272).

- **RYA-1371** — All stored native Oxygen upward collision cells reproduce bit-for-bit; backend adapter/coupled SE next (v271).

- **RYA-1371** — Native ground-H/occupation packet preserves EOS/opacity exactly; collision-matrix and coupled-SE qualification next (v270).

- **RYA-1371** — Current ORCH gap-register main integrated; collider roles and source-direction hypotheses retained for SE qualification (v269).

- **RYA-1371** — Full positive widths restore six-window parity; radiative inputs audited, collider/EOS/SE/solar HOLD (v268).

## 2026-11-09 — reviewed foundation and reference-provider continuation

> **Current as of `main` 10f0dc95** (PR #618 RYA-1373; merged diff and ticket comments8990d0ae/a1c68001 verified; current continuation integrates this main after its pinned d1728c92 experiments, v266).

- **RYA-1373** — `10f0dc95` PR #618 lands the Spectroscopic Frontier inventory/schema/coverage matrix; no scientific adoption or public HTML. Publication remains1377 after1370.
- **RYA-1278** — `d1728c92` PR #619 integrates the completed foundation; Done records software/roadmap integration, not science admission.
- **RYA-1281** — same landing closes the reviewed checkpoint; scientific HOLD remains and newer1371 work is excluded.
- **RYA-1371** — clean main-based continuation preserves independent spectra, chemistry and trace-provider checks; branch v244-246 map253-255; v267 exact original DAMP oracle and density/T10K/xi.25-4 width laws measured; source full-width component next, physical collider/EOS/SE/solar gates HOLD.
## 2026-12-02 — RYA-717 P H-band gf ledger patch (this branch)

- **RYA-724** — `657f2c7f` PR #648: Solar sulfur through the ORCH (S published).
- **RYA-717** (this branch) — canonical_gf + H synthesis list: P I 16590.05, 16803.37, 17112.45 VALD GUES +0.5 replaced by Nahar & Shafique 2025 BPRM gf (-1.006, -0.950, -0.116). The ORCH now re-runs only cells whose own lines see a changed ledger/synthesis-list row (run_matrix uses coverage_report's line-scoped verdict): of 106 H cells it reran P's 4 and S's 4 (S I 16590.98 sits 1 A from P I 16590.05; S values unchanged). P v1.36: new set P_NAHAR2025 (17112.45) 6.325 / 6.455 on CRIRES+ H, ~0.9 dex above the headline (Nahar gf too low, or an unmodelled blend); headline unchanged 5.459; Y-wide AK26 1D-LTE quarantined by the RYA-1092 scatter gate.

## 2026-11-29 — RYA-717 Solar phosphorus (this branch)
## 2026-11-30 — RYA-717 P all-band pass (this branch)

- **RYA-717** (this branch) — P v1.30: every band and instrument checked; P_BERZINSH1997 Theoretical Codex set (3 lines, theoretical gf) adds CRIRES+ J/H/Y-wide and Kitt Peak products; headline 5.459 ± 0.101 unchanged. Site PR adds the set name and regenerates the P pages and Sun table.

## 2026-11-29 — RYA-717 Solar phosphorus (#642, merged)

- **RYA-717** (#642, merged) — first ORCH publication of P (v1.20): 5.459 ± 0.101 on the Asplund line set (AGSS21 5.41; AG26 5.35). AK26 line set + cited NLTE table registered; litscan and band diagnostics complete; 10581 rail explained; per-line telluric verification. Follow-up RYA-1415 (P atom for OpenMULTI3D). Site PR carries the appendix and Sun table row.

## 2026-11-27 — #629-#635 landed; RYA-1395 O I atomic model (this branch)

> **Current as of `main` ff9641e6** (PR #635).

- **RYA-1396** — `4f1e69e9` PR #629: Solar element literature holdings and acquisitions audit.
- **RYA-1397** — `85852d9f` PR #630: validated Solar V I reference patch published.
- **RYA-1397** — `c058aa97` PR #631: Solar Si I H-band Theoretical Codex product released.
- **RYA-1397** — `e31f2ca5` PR #632: outstanding Solar line gaps reconciled; diagnostic runs archived.
- **RYA-731** — `db6c775c` PR #633: Solar nickel products released.
- **RYA-731** — `2a580916` PR #634: Solar Ni II near-UV LTE products published (Ni v1.167).
- **RYA-1397** — `ff9641e6` PR #635: Fe II 7515 released; Fe I uncertainties completed.
- **RYA-1395** (this branch) — our own GRASP O I model: s0 and correlated layers n3-n5 complete (key solar lines within 0.05 dex of Li 2023, Babushkin). n6 E1 anomalous (rbiotransform overlap conditioning); the v83/v83b reverse-order control found GRASP rtransition has no reverse-order support. n5 is the usable correlated model. HOLD, report only.

## 2026-11-26 — Solar Ni release

- **RYA-731** — Stage 223 Solar Ni I products, including OpenMULTI3D and the theoretical infrared set. Ni II remains held.
- **RYA-731** — Ni v1.167: publish six Ni II near-UV LTE products (Clear+2026 gf) with the model-atmosphere term from the paired ATLAS9 / MARCS.GES fits. The two mean-3D LTE Ni II products stay held.
- **RYA-731** — Ni v1.177 / v1.181: publish the 14 near-UV Ni I Reference Grade products (ts-lte, Gerber and OpenMULTI3D decks). Lab lines are now matched by transition (wavelength and lower-level energy), and the gate credits lab gf without a DOI. Coverage NOT_RUN 0.
- **RYA-731** — Ni v1.183: publish the two Ni II near-UV mean-3D LTE products. Model-atmosphere term = half the pool's own mean-3D effect, in quadrature with the 1D grid term.

## 2026-11-24 — RYA-1396 landed and RYA-1397 V I patch staged

> **Current as of `main` 4f1e69e9** (PR #629).

- **RYA-1396** — `4f1e69e9` PR #629 landed the Solar literature acquisition audit.
- **RYA-1397** (this branch) — V I HARPS VIS reference-set product v1.24 adds three features and retains all 27 prior fits. Fe II and Mg II benchmark runs reproduce their existing products. Si I H-band theory diagnostic measured and held for named adoption and budget review. The [campaign reconciliation](data/audit/rya1397/solar_campaign_reconciliation.csv) records remaining work.

## 2026-11-23 — RYA-1354 landed and RYA-1396 literature audit prepared

> **Current as of `main` 18361078** (PR #628).

- **RYA-1354** — `18361078` PR #628 includes the v70c Mg I van der Waals wing study. The harness gate failed and the result remains report-only / HOLD. See the [merged report](docs/audit/rya1354/mg1_vdw_wings_v70c.md) and [Linear result](https://linear.app/ryans-adventure-zone/issue/RYA-1354#comment-91c07865-ca9c-43b0-bfd0-eba6eec9cead).
- **RYA-1396** (this branch) — The [literature audit](data/audit/rya1396/README.md) records holdings for all 27 Solar elements, with Fe II tracked separately, 61 verified local PDF entries, and remaining evidence gaps.

## 2026-11-17 — RYA-1388 landed; RYA-470 V line inventory (this branch)

> **Current as of `main` 78ab9eb0** (PR #626).

- **RYA-1388** — `78ab9eb0` PR #626: ORCH line-list patch mode; Fe HARPS VIS continuum-gate lines refit; live-status tracker written as compact JSON (175 MB indented -> 68 MB).
- **RYA-470** (this branch) — V line inventory: Holmes+2016 V I lab gf (181 lines, only lab V I gf past 1.6 um) outranks Lawler+2014 in 8900-9100 A only; 12 ion x band literature sweep rows; V_AGSS21 30/30 V I graded (set lines now told apart from a neighbour within 0.01 A by lower level); V gap register with 4 lab lines absent from canonical_gf.

## 2026-11-15 — RYA-728 landed; RYA-1350 Ti republished, Fe/Ca gate checked

> **Current as of `main` 4994897f** (PR #622).

- **RYA-728** — `4994897f` PR #622: solar Cr published through the ORCH (coverage DONE); Ward+2023 / Tozzi+1985 lab gf; model registry fingerprinted by its emitting rows.
- **RYA-1350** (this branch) — Ti republished through the continuum gate: feed v1.685, 342 products, coverage DONE; only Ti I NIR KP-molecfit moves > 0.05 (-0.09 to -0.11, 7 lines). mu=1 step reads Liege in the rest frame (+0.43 km/s observed frame) and now covers C/N/O against AGSS21 Table 3 (C -0.084 +/- 0.019; N has no shared indicator; O unconstraining); per line vs A21 1D MARCS Al +0.064, Na +0.069, Mg +0.033, Si +0.035, Ca +0.054, Ti +0.023, Fe +0.026. Gate scan: 0 ungated levels in any element. Ca HARPS VIS rerun identical to published; Fe HARPS VIS moves +0.01 to +0.06 (small pools) and is owed through a line-subset ORCH input (new ticket), not this branch.

## 2026-11-10 — RYA-1378 landed; RYA-1350 branch reconciled

> **Current as of `main` 45901e76** (PR #621).

- **RYA-1378** — `45901e76` PR #621: Atomic Data Gap Register (`pipeline/gap_register.py`, `run_pipeline --gap-register`, run at the end of every element run); 27 solar registers in data/audit/atomic_gap_register/.

## 2026-11-09 — RYA-1278 merge reconciled; RYA-1350 continuum-gate sweep

> **Current as of `main` d1728c92** (PR #619).

- **RYA-1278** — `d1728c92` PR #619: Bride foundation and oxygen research checkpoint integrated; physical model gates remain HOLD.
- **RYA-1350** (this branch) — Asplund-geometry step `run_pipeline --asplund-mu1` measures every element's AGSS21 set at mu=1 on Liege: per line vs A21 1D MARCS Al +0.063, Na +0.068, Mg +0.043, Si +0.047, Ca +0.051, Ti +0.004, Fe +0.023. Continuum-gate sweep: Na/Mg/K clean (pre-10-31); Ti rerun; Fe HARPS VIS (108 lines, up to +0.054) and Ca HARPS VIS (17 lines) queued; Cr rebased by its session.
## 2026-11-14 — RYA-728 solar Cr through the ORCH

- **RYA-728** (this branch) — solar Cr published: 199 products, coverage DONE, 0 owed. Ward+2023 Cr II and Tozzi+1985 Cr I lab gf adopted; a line already held for a >0.5 dex lab move stays held unless `data/reference/gf_hold_releases.csv` releases it. Derive's unlabelled-NLTE refusal is HELD, not FAILED. The model registry is fingerprinted by its emitting rows only (a Bride-row edit no longer makes every built cell stale); `scripts/rya728_rescope_model_registry_fingerprint.py --element <El> --apply` re-stamps an element's records. VIS Cr I/II 5.55-5.60 (Asplund 5.62); NIR Cr I 6.11 on the a5G-z5F multiplet, published as measured, cause open.

## 2026-11-09 — RYA-1378 Atomic Data Gap Register; #618/#619 reconciled

> **Current as of `main` 10f0dc95** (PR #618).

- **RYA-1373** — `10f0dc95` PR #618: Spectroscopic Frontier atomic/molecular coverage product merged.
- **RYA-1278** — `d1728c92` PR #619: Bride foundation and oxygen research checkpoint integrated; physical model gates remain HOLD.
- **RYA-1378** (this branch) — `run_pipeline --gap-register` and every element run write data/audit/atomic_gap_register/solar_<El>.csv: every line the grading holds out of the reference pool (27 elements), for future lab/theory study; gf joined from canonical_gf by line_id, never copied.

## 2026-11-09

- **RYA-1278 / RYA-1281** — integrate the completed Bride foundation and oxygen research checkpoint; physical model gates remain HOLD.
 — solar sensitivity and continuum safeguards

- **RYA-1281** — current ORCH refuses24/96 unsupported continuum fits; all9 independent10K/xi controls pass; T/xi responses nearly parallel, HOLD (v243).

## 2026-11-09 — RYA-1350 landing reconciled

> **Current as of `main` 078cf7de** (RYA-1350 PR #617; merged diff and ticket close-out comment 00b249a8 verified).

- **RYA-1350** — `078cf7de` PR #617: solar Al26->86 and Si56->104 ORCH products; Si cited3D NLTE treatment and5690.42 restored. Model-guided continuum shifts beyond3% now require neighbourhood corroboration within+/-50A (at least3 windows, tolerance0.02); Ti rerun remains Ryan's decision. Bride experimental spectra here retain their predeclared pinned continuum treatment; next ORCH parity replay must include this new policy.

## 2026-11-09 — four-case oxygen numerical milestone

- **RYA-1281** — complete coupling plus cap emissivity derivative passes all four matched T/g controls in126.156s; solar parameter response explains much of the VIS deficit, residual remains; scientific HOLD (v241).

## 2026-11-09 — controlled Ng comparison and fresh-rate screening

- **RYA-1281** — Ng-off baseline agrees; T still times out. Fresh-screened bounded Anderson baseline passes, solar matrix open (v240).

## 2026-11-08 — oxygen operator correction

- **RYA-1281** — Transition-local MALI restores rate identity; baseline passes, T times out; no-Ng controls dry-checked, HOLD (v239).

## 2026-11-08 — matched solar columns and solver admission

- **RYA-1281** — Baseline/g pass; T/solar time out. MALI fixed-point mismatch characterized; conditioning next, HOLD (v238).

## 2026-11-08 — O777 observational-shape milestone

- **RYA-1281** — Complete shape/broadening suite separates reference-level sensitivity from persistent relative line-strength deficit; matched canonical-solar T/g experiment next, science HOLD (v237).

## 2026-11-08 — same-pixel reference values and lineage

- **RYA-1281** — Reference-level values algebraically explain conditioned-area contrast; held source/helper parity and continuum-lineage limits verified, shape-only diagnostics next (v236).

## 2026-11-08 — fixed bracketing continuum controls

- **RYA-1281** — Bracketing removes large synthesis extrapolation, but same-pixel denominator contrast persists; reference-value/lineage audit next (v235).

## 2026-11-08 — paired-H Kitt Peak and pinned ORCH replay

- **RYA-1281** — Small H response survives fixed processing; larger solar residual and one-sided continuum extrapolation remain, crossed support controls next (v234).

## 2026-11-08 — reciprocal fixed-fraction H transfer checks

- **RYA-1281** — Both fraction anchors pass fixed-radiation/replay checks; conditional transfer and SE-feedback contrasts measured, solar diagnostic comparison next (v233).

## 2026-11-08 — completed common-seed paired O NLTE response

- **RYA-1281** — Both H normalizations pass original NLTE controls after common-seed restart; small VIS triplet/departure response measured, transfer-versus-SE attribution next (v232).

## 2026-11-08 — bounded paired-H O NLTE attempts

- **RYA-1281** — Model-H fresh O solve passes; native-H hits original600second budget, no admitted paired spectrum; common closer initialization next (v231).

## 2026-11-08 — paired H background and LTE controls

> **Current as of `main` 7f023fd7** (integration audit; Bride remains stacked separately).

- **RYA-1311** — PR #615 merged Ca near-UV product/budget notes; no pipeline/config/native source changed.
- **RYA-1281** — Isolate paired H budgets; O LTE normalization and nonlinear continuum components close before fresh O NLTE tests (v230).

## 2026-11-08 — native H/density binding inventory

> **Current as of `main` adefcaf0** (integration audit; Bride remains stacked separately).

- **RYA-1353** — PR #614 merged O/Fe transition census; native H/EOS/source inputs remain pinned, no provider/runtime policy change.

- **RYA-1281** — Quantify native EOS versus retained density/H normalization; explicit paired bindings precede native provider use (v229).

## 2026-11-08 — synthetic CN provider array integration

> **Current as of `main` d70d932a** (integration audit; Bride remains stacked separately).

- **RYA-1352** — PR #613 merged grade-governance audit/design proposal; no CN/provider/wavelength code or ratified policy changed.
- **RYA-1311** — PR #612 merged Ca close-out artifacts; no Bride inputs or results replaced.

- **RYA-1281** — Prove installed-LW CN array plumbing on disposable state; matched native H/EOS binding precedes real-column use (v228).

## 2026-11-08 — CN wavelength-coordinate controls

- **RYA-1281** — Measure explicit AIR/vacuum profile mappings and define external-state provider contract; array-level provider checks next (v227).

## 2026-11-08 — CN profile and SI unit checks

- **RYA-1281** — Measure native Voigt approximation and verify external-state SI extinction; frame/provider checks next (v226).

## 2026-11-08 — native CN coefficient reporting

- **RYA-1281** — Preserve spectra while exporting CN states; sampled coefficient arithmetic agrees, profile/SI and primary/EOS checks next (v225).

## 2026-11-08 — CN interface audit

> **Current as of `main` 3baabba9** (integration audit; Bride remains on stacked review branch).

- **RYA-1311** — PR #610 merged Ca IR inputs and products; no Bride source or result replaced.
- **RYA-1349** — PR #611 merged per-element ORCH completeness changes; Bride diagnostic inputs remain pinned separately.

- **RYA-1281** — Trace CN chemistry/partition/isotope conventions; quantify existing serialization, prepare coefficient parity checks (v224).

## 2026-11-07 — native LTE molecular controls

- **RYA-1281** — Nine molecular-family controls identify CN sensitivity and continuum-support changes; source qualification before Bride insertion, HOLD (v223).

## 2026-11-07 — omitted CNO opacity source census

- **RYA-1281** — Account for651held molecular source rows and rank omitted atomic candidates; strengths/source qualification remain open (v222).

## 2026-11-07 — coupled oxygen response to FeII

- **RYA-1281** — Fresh canonical O solves pass independent physical-flow checks; tiny matched spectrum response at retained tolerance (v221).

## 2026-11-07 — latest RYA-1315 ORCH comparison

- **RYA-1281** — Pull merged RYA1315ORCH; all48frozen continuum fits exact under actual current implementation (register v220).

## 2026-11-07 — crossed continuum accounting

> **Current as of `main` de96ae51** (2026-11-07 integration audit; historical Bride controls retained separately).

- **RYA-1315** — PR #609 landed on main de96ae51; Fe/Ti publications and derived artifacts remain separate from frozen Bride controls.
- **RYA-1281** — Cross reference/support choices; selection plus clipping dominates canonical7775response,96endpoints exact (register v219).

## 2026-11-07 — FeII source widths in fixed-O transfer

> **Current as of `main` 459f5614** (2026-11-07 integration audit; historical Bride controls retained separately).

- **RYA-1315** — PR #608 landed on main459f5614; CNO/Na product and atmosphere-budget updates remain separate from this experiment.
- **RYA-1281** — Apply verified FeII depth widths; exact natural replays, tiny direct O response and reference-dependent continuum change (v218).

## 2026-11-06 — FeII atlas profile and native broadening source

- **RYA-1281** — Compare both atlases without fitted gf/width/RV; expose structured shoulders and verify native FeII pressure/Stark branches before a broadened transfer (register v217).

## 2026-11-05 — fixed-oxygen FeII transfer differential

- **RYA-1281** — Replay frozen spectra exactly and isolate FeII7777.12; negligible direct O absorption but2.02-2.09mA7775continuum response, both references/RVs retained (register v216).

## 2026-11-05 — local oxygen-anchor opacity screen and main reconciliation

> **Current as of `main` 9a74d843** (2026-11-05 integration audit; historical Bride controls retained separately).

- **RYA-1311** — PR #607 landed on main9a74d843, including RYA-1315 updates; production Ca/ORCH state lives on that main snapshot, not in this frozen Bride experiment.
- **RYA-1281** — Screen local source-qualified natural LTE opacity; FeII7777.12 becomes a strength-supported transfer candidate, with unchanged O populations and current-main input changes withheld (register v215).

## 2026-11-05 — oxygen anchor influence and source availability

- **RYA-1281** — Reconstruct fixed-anchor shifts and signed cancellation; audit all388candidate source identities without blend attribution (register v214).

## 2026-11-04 — oxygen numerical endpoints and profile geometry

- **RYA-1281** — Bound frozen IAG Gaussian resolution sensitivity below0.1mA; preserve multi-mA reference gap and native LSF/opacity gates (register v213).

- **RYA-1281** — Expose continuum support/termination without changing fits; verify local IAG flags and retain global fractional-flag discrepancy (register v212).

- **RYA-1281** — Decompose frozen continuum references; trace extrapolated anchors and characterize final-pass support/count defect (register v211).

- **RYA-1281** — Complete lower-g refinement with cost-only extension; fresh rates pass, continuum/reference spread remains dominant.
- **RYA-1281** — Record native Ng calls; preserve exact replay and two bounded refusals; disabling acceleration does not close lower-g gap.
- **RYA-1281** — Verify three refined endpoints, retain lower-g timeout, expose xi shape information; numerical/reference gates stay open.

## 2026-11-02 — Stark and coupled oxygen controls

- **RYA-1281** — Verify Stark conventions, expose H2 coverage gap, and converge bounded coupled O; feedback too small for window gap.

## 2026-11-02 — source-selected Fe pressure widths

- **RYA-1281** — Verify native broadening branches and test neutral-H/He widths; isolate small oxygen-window response from Fe wings.

## 2026-11-02 — source-matched trace Fe opacity

- **RYA-1281** — Add bounded41-line FeI mixed-opacity control; separate tiny direct O-window effect from continuum-anchor changes.

## 2026-11-02 — wide oxygen continuum controls

- **RYA-1281** — Reproduce wide fixed-population flux; expose synthesis/IAG continuum spread and retain mixed-opacity qualification gate.

## 2026-11-02 — oxygen local-continuum audit

- **RYA-1281** — Separate bounded ORCH continuum controls from shipped Kitt baseline; expose coverage and one-sided-anchor limits.

## 2026-11-02 — solar bound-input oxygen controls

- **RYA-1281** — five fresh solar10K O controls and rate replays pass; fixedO8.70 Kitt gap7-9%; physical/adoption gates remain open.

## 2026-11-01 — exact-input opacity replay

- **RYA-1281** — kernel/anchor controls clarify2018 native mass definition; held-out cap lengths within0.25%; bounded solar control next.
- **RYA-1281** — native pressure/column gap retained; pressure forcing worsens holdout; official tau/kappa utility sourced for next check.
- **RYA-1281** — six exact coefficient bindings and94 mismatch refusals pass; provider/cap admission remains withheld.
- **RYA-1281** — TS point adapter reproduces native opacity exactly; five solar tables evaluated; local-input/capped-O gate stays open.

## 2026-10-31 — interpolation method tradeoff

- **RYA-1281** — solar10K nearest-cell sensitivity is small across methods; fixed subset row selection; joint-input admission still open.
- **RYA-1281** — bilinear improves held-out T but worsens central columns; neither method admitted; joint input checks continue.

## 2026-10-30 — held-out column interpolation

- **RYA-1281** — native column closure checked; log-layer geometry helps held-out consistency; interpolated caps remain withheld.

## 2026-10-29 — Fe I NUV oxygen controls

- **RYA-1281** — three FeI-background controls converge; UV photoionization halves, OII mismatch shrinks; visible Kitt gap and gates remain.

## 2026-10-29 — merged-main reconciliation

> **Current as of `main` f8c723a8** (fetched during TS budget checkpoint).

- **RYA-1317** — PR606 landed CNO per-group Asplund shifts/sigma stamps; merged diff and ticket00c7a562 checked. No Bride inputs or science state imported.

## 2026-10-29 — independent Fe I continuum diagnosis

- **RYA-1281** — independent near277nm budget traces weak local FeI background; EOS population difference too small; source control next.

## 2026-10-29 — conditional continuum budgets

- **RYA-1281** — UV background differences survive frame/composition controls; local Si/Mg budget traced; producer/opacity gates stay open.

## 2026-10-28 — native LTE normalization and continuum reference

- **RYA-1281** — native LTE formula agrees within0.0614%; exact MARCS opacity acquired, medium still unverified; producer gate open.

> **Current as of `main` dbda7faa** — PR #605 (Fe forest deep-grade display and refreshed product payloads). Scope checked from merged diff; not merged here.

## 2026-10-28 — finite-column boundary checkpoint

- **RYA-1281** — two converged cap controls resolve triplet surface collapse; two failures retained; O II/producer gates remain open.

> **Current as of `main` 42987358** (fetched during the boundary audit).

- **RYA-1310** — `a1130fc6` PR #603 landed:97 IAG VIS products withdrawn; other IAG bands retained. Verified from f252ed62 ticket close and merged diff. Kitt Peak Bride inputs unchanged; no main merge here.
- **RYA-1251** — `4ce679b4` PR #602 lands molecular half-3D uncertainty follow-up; `42987358` PR #604 adds orchestrator runbook lessons. Scope from merged diffs, not a new Bride production result.

## 2026-10-28 — source contracts and current-main reconciliation

- **RYA-1281** — sourced CH0/MN audit and two Mac controls; finite-top boundary is next; no admission or adopted rate change.

> **Current as of `main` 9d3ebbea** (2026-10-28 audit; fetched Git, merged diffs and ticket reports).

- **RYA-1250** — `e1e0790a` PR #600 landed Mg orchestrator work:219 live,24 quarantined,9 held;172 units x9 budget legs. Source: ticket close c36f5495 and merged69569fe3 diff. Recorded only; no Bride rerun or main merge.
- **RYA-1251** — `d72492a0` PR #599 adds the Canocchi bibliography row (ticket169e4ff0 confirms science599 merged); `9d3ebbea` PR #601 lands published-sigma accounting from Asplund2021. Scope verified in merge diffs; no new abundance calculations here.

## 2026-10-28 — merged-main reconciliation

- **RYA-1281** — reverse-reservoir contract probe; no adopted rates; Ryan sets CNO milestone before Fe and another star.

> **Current as of `main` 5d517cbc** (2026-10-28 audit).

- **RYA-1251** — `5d517cbc` PR #595 landed. Latest ticket report: 112 Na products across six bands, 72/360 cells run, zero failed; ENGINE-A table extended by 660 rows. Mean-3D/no-grid and non-convergent-fit holds remain. Sourced from ticket comment 18f57859 and merged diff; this records another branch, not a Bride result.

## 2026-10-28 — Bride oxygen rate conventions

- **RYA-1281** — native spline oracle isolates reverse-charge closure; photospheric b error0.0054, outer/reference gates remain open.

- **RYA-1281** — collision-convention defect traced; safeguarded controls and mixed O+Ni opacity prototype; native MULTI parity remains open.

## 2026-10-27 — Bride oxygen population audit

- **RYA-1281** — matched LTE/NLTE, independent departures and CE/CH controls isolate population mismatch; O6300/O6158 blends remain owed.

## 2026-10-26 — Bride oxygen validation experiments

- **RYA-1281** —36 Mac NLTE controls,10K grid and positive-layer holdouts; solar O777 remains18–19% weak; adaptive/full3D roadmap open.
- **RYA-1281** — first corrected Kitt Peak flux comparison at fixed O8.70; window absorption21–22% low; no abundance fit/admission.
- **RYA-1281** — three converged O reference-node spectra; sampling/initialization controls stable; MULTI mismatch keeps admission open.

## 2026-10-24 — bibliography integration reconciled by RYA-1274

> **Current as of `main` 183310d8** (2026-10-25 audit) — verified from fetched Git and the merged diffs.

- **RYA-1271** — PRs #593/#594 landed the bibliography/source-page refresh and removed internal-note citations; existing v171 records scope.

## 2026-10-25 — merged bootstrap and Bride review branches

- **RYA-1279/1280** — mixed collision grids and ABO conversion fixed; synthetic transfer/SE controls pass; O reference gate open.

- **RYA-1278** — O-first foundation controls tested; atom/reference and RT/SE gates HOLD; RYA-1279–1282 filed; review pending.
- **RYA-1274** — bootstrap/reference discovery merged in PR #596 (`0ade2170`); RYA-1275/1276/1277 remain open.

# Codex Ticket Sequence — chronological landing log

## 2026-11-09 — RYA-1311 near-UV Ca note (#615) landed; pending RYA-1350 Al + Si redo

> **Current as of `main` 7f023fd7** (2026-11-08, RYA-1311 #615).

- **RYA-1311** — `7f023fd7` PR #615: near-UV Ca I Reference published with a preliminary note (4 rows, KPNO kurucz2005/molecfit x 1D-LTE/ENGINE-A); headline 6.405 unchanged.
- **RYA-1350** (pending, branch `ryandamienschmitt/rya-1350-solar-al-si-redo-through-the-orch`) — Al + Si rebuilt through the orchestrator on today's inputs: Al 86 products (all four Gerber treatments, new), Si 104 (Reference Grade pool and a cited 3D NLTE treatment, Amarsi & Asplund 2017 Table 2 on Scott+2015 MARCS LTE, `6e24720f`); both checklists DONE. The RYA-1315 15% continuum bound let local features through (Si I 9891.725 7.56 -> 6.11); a level beyond 3% now needs the same smooth sag in its +/-50 A neighbourhood (`01f51846`), and the Si cells it touched were rerun (`362d93b1`: 9891.725 back to 7.553; all 56 October products within 0.04 dex). Ti II HARPS Reference control unchanged at 4.944.

## 2026-11-08 — RYA-1311 close-out (#612) landed; pending near-UV Ca note

> **Current as of `main` adefcaf0** (2026-11-08, RYA-1353 #614).

- **RYA-1352** — `d70d932a` PR #613: grade-policy audit; documents the conflict between RYA-1351/1352 (primary experimental gf for Codex/Deep) and main's admission of published-uncertainty theory and NIST AAA-C, and proposes a versioned transition-evidence sidecar.
- **RYA-1353** — `adefcaf0` PR #614: O/Fe holdings census for the theoretical-transition initiative; review gates preserved.
- **RYA-1311** — `9ba9830b` PR #612: Ca close-out; near-UV Ca I Reference ENGINE-A built and quarantined with its cell; checklist DONE.
- **RYA-1311** (pending, branch `ryandamienschmitt/rya-1311-ca-nuv-note`) — near-UV Ca I Reference published with a preliminary note (Ryan 2026-11-08: no other near-UV product): 4 rows, KPNO kurucz2005/molecfit x 1D-LTE/ENGINE-A, 6.61-6.68 on 3 lines; 217 live, feed v1.379, headline 6.405 unchanged.

## 2026-11-08 — RYA-1311 (#610) and RYA-1349 (#611) landed; pending RYA-1311 Ca close-out

> **Current as of `main` 3baabba9** (2026-11-07, RYA-1349 #611).

- **RYA-1349** — `3baabba9` PR #611: the orchestrator's per-element checklist proves an element complete (`456b8124`): CODE_DRIFT (only code changed since the build) is reported, not owed; an unbuilt Deep cell owes nothing; ENGINE-A on a quarantined pool is HELD with the quarantine's reason (`a967cd74`); holdings that disagree are flagged. Ti coverage DONE (330 CODE_DRIFT, 0 owed, `ceaf3526`); Ti bookkeeping committed (355 build records); Fe_perline regenerated with the 10 restored Fe II line files, RYA-1055 audit pin 38 -> 55; runbook updated (`87d99e34`).
- **RYA-1311** — `2763973c` PR #610: Ca IR graded (Y/J Elgueta 2024, H/K Civis et al. 2013 QDT, sigma 0.11/line), ENGINE-A extension-table fix, red-optical Ca I ENGINE-A on 3 lines with a note; 213 live, headline 6.405 unchanged.

## 2026-11-07 — RYA-1315 landed; pending RYA-1311 IR branch

> **Current as of `main` 459f5614** (2026-11-07, RYA-1315 #608).

- **RYA-1315** — `459f5614` PR #608: Na on the fixed HARPS continuum; atomic C/N/O error bars on Asplund's own 3D terms (see the pending entry below for detail).
- **RYA-1311** (pending, branch `ryandamienschmitt/rya-1311-ca-ir-graded`) — Y/J Ca graded with Elgueta et al. 2024 (Cepheid-calibrated gf, Codex Grade E2024-ASTRO); ENGINE-A now reads the PySME table element_prepare extends when the registered grid lacks the line (`bd3635fe`; Ca was Mashonkina-only, 8 lines): HARPS VIS REFERENCE ENGINE-A 6.322 (12 lines) -> 6.352 (45); new KP NIR / CRIRES+ J Ca I ENGINE-A 6.411 / 6.502. Scoped publish 48/0 held; headline 6.405 unchanged. H/K Ca: no non-solar-tuned graded gf -> gap.
## 2026-11-06 — pending RYA-1315 branch (Fe + Ti)

- **RYA-1315** (pending, Fe + Ti follow-up to the Na + C/N/O PR #608) — Fe HARPS VIS Fe I/II on the fixed continuum (Fe I GRADED 7.428 -> 7.401, REFERENCE 7.428 -> 7.346, AGSS21 set 7.486 -> 7.398; Fe II REFERENCE 7.848 -> 7.439, set 7.626 -> 7.432); Deep rebuilt with A unchanged; all Fe products on Asplund+2021 atmosphere terms; Ti first publication through the orchestrator (342 products, 0 quarantined; 2 near-UV <3D>-NLTE cells re-run after the abundance-probe fix); SET-* products publish with their reference line_set (`1d99d504`).

## 2026-11-06 — pending RYA-1315 branch (Na + C/N/O)

- **RYA-1315** (pending, branch `ryandamienschmitt/rya-1315-solar-ti-orchestrator-ti-i-primary-selective-ti-ii`) — Na HARPS VIS Na I re-measured on the fixed continuum (GRADED 1D-LTE 6.370 -> 6.283; AGSS21 set A unchanged, sigma 0.11 -> 0.05); atomic C/N/O model_atmosphere = Asplund+2021 Table 3 <3D>-HM and 3D-<3D> halves (C 57 / N 9 / O 28 products, median dsigma -0.007/+0.007/-0.009, A unchanged); a pool line without a published gf sigma no longer holds an Asplund-budget product (`4a4a21d0`); Engine-B <3D> probe for abundance-axis decks (Ti@mean3D). HM74 model table (Cowley & Castelli 2002) staged as reference data. Fe, Ti and Na Deep follow.

## 2026-11-05 — pending RYA-1311 branch

- **RYA-1311** (pending, branch `ryandamienschmitt/rya-1311-ca`, carries RYA-1315 `58bdfc22`) — Ca through the orchestrator on Sirius: 445 cells, 0 failed, zero uncertainty legs (Asplund+2021 sigma from each cell's own products); `Ca.json` v1.324: 177 live (Reference Grade 99 = AGSS21 set 63 + lab-gf pool 36; Codex Grade 78), VIS + red-optical. HARPS AGSS21 3D NLTE 6.405 +/- 0.05, Kitt Peak 6.412/6.413 (HARPS continuum fix 7b28c94f); +0.10 vs A21 is flux vs disk-centre geometry (mu=1 lands on A21). Ca II 5001/6456 gf from AGSS21; 5 Ca I blends registered; near-UV (3 lines, red chi2 28-64) quarantined; near-UV/NIR/H/K are gaps. Fix: the lab-gf REFERENCE pool published as tier ALL (budget scope mismatch -> all quarantined) and as Codex Grade (`18d515ec`).

## 2026-10-29 — RYA-1317 landed

> **Current as of `main` f8c723a8** (2026-10-29, RYA-1317).

- **RYA-1317** — `46fd923d` PR #606 (site #79). CNO Asplund sigma per Amarsi group: the G band uses CH A-X (+0.066), not the CH species row (+0.035); each molecular 3D term is also at least Amarsi Eq. 1's atmosphere term. 1D-LTE CNO products are stamped `asplund_3d_shift` (A21 Table 3, 3D minus 1D MARCS) for the site's family combiner; no A moves. CH Gband sigma_asplund 0.019 -> 0.034.

## 2026-10-28 — RYA-1310 landed

> **Current as of `main` 42987358** (2026-10-28, RYA-1310).

- **RYA-1310** — `a1130fc6` PR #603. IAG is not used in the solar VIS band (Ryan 2026-10-28): `run_matrix.EXCLUDED_HOLDING_BANDS` skips (iag_fts_solar_atlas, VIS) and the run report names it; 97 live IAG VIS products archived (Fe 33, Mg 26, Na 25, Si 6, Al 4, C 3), no headline moved; `Fe_perline.csv` and the rya935 tracker regenerated on Sirius. Site #75 (pages), #76 (Deep Grade yellow), #77 (CSS stamp). Follow-up branch `ryandamienschmitt/fe-forest-shows-deep-grade`: the forest draws Deep Grade in every band; the local-continuum Deep pool gets its own section.

## 2026-10-28 — pending RYA-1250 branch

- **RYA-1250** (pending, branch `ryandamienschmitt/rya-1250-mg-fix`) — Mg through the orchestrator on Sirius: 1548 budget legs, 0 failed; 219 published / 24 quarantined / 9 held. First CRIRES+ K Mg products (7.507). Leg filing, partial-report refusal and empty-pool memo stop a narrowed run from deleting legs or re-trying dead cells.

## 2026-10-24 — RYA-1271 landed; pending RYA-1251 branch

> **Current as of `main` 183310d8** (2026-10-24, RYA-1271).

- **RYA-1271** — `591ad81e` PR #593 (`58550725`, `257cf11d`, `8d5fccc1`) and `183310d8` PR #594 (`05804945`). Bibliography 156 -> 206 rows; /sources regenerates again (vocabulary extended, client-side search, phone-width wrapping); the two internal notes dropped; Codex documents link the current versions.
- **RYA-1251** (pending, branch `ryandamienschmitt/rya-1251-na`) — Na through the orchestrator on the Mac (grid over NFS from Sirius): 38 published / 37 held across 360 cells, 0 failed cells, 0 failed legs. Fixes: hfs-centroid set-line match, SET cell not aliased to GRADED in the budget, unpairable legs hold the component not the element, NLTE fit clamped to the deck's abundance axis, all-lines-failed-SYNTHESIS cells are not current. Full suite 41 failed = main's 41, identical set.

## 2026-10-24 — RYA-1268 / RYA-1270 landed

> **Current as of `main` 2667aa13** (2026-10-24, RYA-1270).

- **RYA-1268** — `e12f8e1e` PR #591 (`8a4c162f`, `60d3b438`, `71bd3d38`). Reference Grade line lists for all 20 remaining elements: 21 Asplund sets registered (271 lines, 178 with a per-line gf sigma, 55 before); lab gf from CDS VizieR Lawler/Wood tables (3,172 lines); `canonical_gf` 3,961 rows with lab or NIST A..C gf + sigma; 199 lines with a > 0.5 dex gf conflict HELD (`held_large_gf_moves.csv`), 32 corrupt NIST rows refused. Orchestrator prepare: P and Zr READY, the rest blocked on cull yes/no. Later commits: IR + near-UV literature sweep, Sc HFS gf fix, HFS-aware band census; Eu AGSS21 set (Lawler 2001 Table 6) + sigma; Zn target; AG26 litscans. Restores FE_AGSS21 + Fe/NIST `gf_error_model` rows dropped by the RYA-1250 merge; `element_publish.py` reference-pool / supersede-scope code NOT restored (belongs on RYA-1232). Tests: 21 failed / 1213 passed on 86 related files, identical set to main.
- **RYA-1270** — `2667aa13` PR #592 (`ac2763d6`; site #61). Roadmap counts elements: the generator derives the solar note from the store; the pinned test failed on main and passes. Full suite 36 failed vs main's 37, none new. Site: "N / 27 elements", Sun 7/27; Origin intro says two years, not a semester.

## 2026-10-18 — pending RYA-1250 branch

- **RYA-1250** — Models and five Mg II gf updates applied; shared cited solar correction route and synthesis dispositions in use. Mg I + II run active; no new test failures; drafts science #585/site #55.

## 2026-09-25 — RYA-1220 CNO close

> **Current as of `main` 62918f6c** (2026-10-08, RYA-1232).
> **Current as of `main` 6a689c46** (2026-10-09, RYA-1233).

- **RYA-1232** — `bc8f2a8f` PR #575 (site #46). Spectra prepared once per holding (HARPS molecfit full-range H2O 5700-6550 / O2 gamma / O2 B, `30ea9247`; `cno_synthesis` reads the DECLARED holding, `fc029ef1`), continuum synthesis-referenced 3-MAD clipped with IAG as the `contref` leg, NLTE = 1/2 own correction floor 0.03, 3D = 1/2 own 3D effect. C/N/O republished on complete budgets: C 8.430 +/- 0.072, N 7.883 +/- 0.182, O 8.660 +/- 0.101. Source: the PR body.
- **RYA-1233** — PRs #570 `8155cd9b`, #571 `cef05f99`, #572 `741900f4`, #576 `62918f6c`, #577 `33a919cf`, #578 `35f05c6d`, #579 `6a689c46` (site #48/#49/#50). Orchestrator governing process (skip-unchanged, process order) and Si end to end: Asplund/Amarsi + Deshmukh/Elgueta/Bergemann line sets, per-star culls in `problem_children.csv`, gf correlation registry (`pipeline/gf_error_model.py`, Si `scale_only`), ENGINE-A NLTE on every Si line (LS selection-rule labels), CRIRES+ H own molecfit sky; `Si.json` v1.138 (42 products), Si appendix page and plain-language site status. Source: the merged PR bodies.

- **RYA-1229** — `31c862d6` PR #563. "The per-line product is a projection of the feed,
  not of a directory": new `pipeline/perline_sources.py`, `generate_perline_product.py`
  rewired, plus reproducibility and feed-driven test suites.
- **RYA-1232** — `bc8f2a8f` PR #575 (site #46, #47). Spectra prepared once for every holding and C/N/O republished: HARPS `solar_harps_molecfit_corrected` was O2-B-only, now full-range (H2O 5700-6550, O2 gamma, O2 B; `scripts/rya1232_harps_full_telluric.py`, molecfit O2 B + calctrans, H2O fitted vs the IAG atlas); `cno_synthesis` HARPS regions had read RAW HARPS under a corrected label. Continuum placed relative to the synthesis, 3-MAD clipped, the IAG atlas a RYA-587 `contref` leg (A/B on Amarsi's N I lines: 7.95 vs 8.12). Asplund+2021 uncertainty rules (NLTE = half own correction, floor 0.03; 3D term); single-line pools priced by profile-fit sigma. Headlines C 8.430 +/- 0.072, N 7.883 +/- 0.182 (CN A-X; N I 7.89-7.91), O 8.660 +/- 0.101. Feed reconciliation 70 blocking -> 0. IR C/O (CRIRES+) and the Fe publish continue on `ryandamienschmitt/rya-1232-ir-cno-fe`.
- **RYA-1230** — `3d9c9ae6` PR #568 (site #44/#45). Solar CNO rerun under molecular opacity in every band and the MODEL-GUIDED standing continuum rule (`pipeline/local_continuum.fit_model_guided`; the first absolute-envelope version double-counted absorption the synthesis also models and was withdrawn), published with full RYA-587 budgets from paired legs: **every live C/N/O product budgeted (C 38 / N 13 / O 19)**. Headlines C 8.460 ± 0.068, N 7.842 ± 0.079 (Lodders/Magg two-line set; N I 7442 rails under A(C)+0.1, so the 4-line AGSS21 set HOLDS), O 8.643 ± 0.076. 🔴 `solar_kpno_molecfit_corrected` was RAW over 8,200 of 9,800 A (RYA-940 corrected six windows); now molecfit-corrected 3000-13000 A, 0 A raw (`505bdf0f`) -- KP CN A-X 8.233 -> 7.896. CN A-X published on IAG 7.871, KP 7.896, CRIRES+ J 8.030 (CN band-strength 0.115 dex from Brooke 2014's lifetime vs Taherian & Slanger). Fe rerun split to RYA-1232.
- **RYA-1233** — `f9752474` PR #569. Orchestrator front door: `run_pipeline.py --all-elements` (Fe-first sweep via `pipeline/run_sweep.py`, per-element loud-fail-continue, `<star>_SWEEP_latest.json`) and the `--element` path RESTORED byte-for-byte from `fce2615d` -- PR #557's merge `315ccc4d` had silently reverted it and the `check_result_generators.py` carve-out. `run_matrix.run()` contract unchanged; 23 new tests. Source: the PR body (no EOS comment on the issue).
- **RYA-1220** — `a7da838a` PR #565. Solar CNO PUBLISHED: C 17 / N 12 / O 7 live, zero
  quarantined. The RYA-1092 species allowlist `{Fe I, Fe II, Al}` is retired (it gated on
  membership of a list, not on anything measured, and held all 36 CNO products — 28
  failing nothing else); `STAT_BASIS_MISMATCH` now tests compatibility, since a chi2
  curvature rescaled to red_chi2 = 1 IS a standard error. Molecular policy ratified:
  CN A-X NIR primary, CN_red and NH near-UV rejected with cited reasons. 1D->3D model-form
  measured per molecule from Amarsi 2021 (+0.035 CH to −0.140 CO). Atomic N I stays at 3
  lines — the 2 added by #557 are CN-blended at 0.67 and 0.75 of their own depth.
  ⚠️ Merged before Sirius CI reported. Reconciled after the fact: pre-merge `2481de7e`
  carried **32** failures and post-merge **33**, so RYA-1220 introduced exactly ONE
  (a committed gold candidate left stale by a note correction, fixed on
  `codex/rya-1220-jacobians-and-ci`). The other 32 are pre-existing main breakage.

## 2026-09-24 — post-rewrite re-anchor

> **Current as of `main` 2481de7e** (2026-09-24, RYA-1220) — re-anchored after the RYA-1228
> history rewrite. 🔴 **EVERY SHA RECORDED ABOVE THIS LINE PREDATES THAT REWRITE AND IS NO
> LONGER AN ANCESTOR OF `main`.** The objects still exist, so `git show` on them works and
> nothing is lost, but `git log <old-sha>..main` returns the whole history and any range
> query against them is meaningless. Earlier stamps (`f3688d5`, `36d5c3d5`) are retained as
> historical record, not as usable baselines. The reconciler now reads the LAST stamp and
> refuses outright on an orphaned one rather than reporting the entire log as drift.

- **RYA-1228** — `94338e09` PR #556. VALD raw-extraction inventory, stewardship policy, and
  the history purge. 54 raw objects (53 LFS + 1 pre-LFS plain blob) preserved and
  hash-verified outside git; `data/linelists/vald_*_raw.txt` removed from every commit on
  all 244 refs. Commit count, tree and every built `linelist_*.csv` unchanged. This is the
  rewrite that orphaned the SHAs above.
- **RYA-1220** — `315ccc4d` PR #557. Nitrogen evidence, native NLTE repair, RYA-587
  migration of all 12 historical N products (all HOLD). ⚠️ This merge also reverted
  RYA-1224 and RYA-1227 and re-introduced the purged raw files; both were repaired below.
- **RYA-1224 / RYA-1227** — `54656fac` PR #558. Restored the work reverted by the RYA-1220
  merge.
- **RYA-1226** — `150bf396` PR #559. near-UV close-out v2.
- **RYA-1223** — `d8eaec91` PR #560. Fe publish v2.
- **RYA-1223** — `9fdf06f3` PR #561. Retired the 7.466 headline claim from the feed's
  opacity notes.
- **RYA-1223** — `2481de7e` PR #562. Tracker refresh so the published Generated stamp is
  coherent.

## 2026-09-15 — pending working branch

- **RYA-1220** — nitrogen evidence audit and measured profile probes; gate remains open for full reproduction and covariance. Not merged.
- **RYA-1220 update (2026-09-23)** — MARCS 2012 acquired on Sirius; native PySME/SMElib repaired by resetting global departure coefficients before LTE syntheses. Na/K controls pass (−0.113/−0.304 dex); native solar N 7468/8216/8683 corrections are −0.0096/−0.0128/−0.0136 dex (median −0.0128). 7442/8629 canonical long-format records and near-UV molecular NH/CN propagation remain open; details in `docs/science/RYA-1220-ticket-update-2026-09-23.md`.

> **Current as of `main` f3688d5** (2026-09-03, RYA-1185) — the landings below were rebuilt from `git log --merges --first-parent origin/main`, not from the previous text of this file. The 2026-08-31 and 2026-09-03 blocks were missing entirely: this log had stopped at 2026-08-30 while sixteen PRs merged.
> **Current as of `main` 36d5c3d5** (2026-09-17, RYA-1184) — the landings below were rebuilt from `git log --merges --first-parent origin/main`, not from the previous text of this file. The 2026-08-31 and 2026-09-03 blocks were missing entirely: this log had stopped at 2026-08-30 while sixteen PRs merged.

**Read this second, after `LEDGERS.md`, for a quick "what happened recently" catch-up.**

One line per merged/landed ticket. Newest first. This is a narrative overlay on
the register — the register carries the deep "why" in `CODEX_STATE_REGISTER.md`;
this file carries the sequence.

**Discipline:** bump this at the same time you bump `CODEX_STATE_REGISTER.md`,
in the same PR. Append-only (never rewrite history; if a landing was wrong or
superseded, add a new line noting the correction, don't edit the original).

**Format:** `- **RYA-XXX** — one-sentence summary; what it unblocks`. Keep it

## 2026-09-16 — pending working branch

- **RYA-1220** — resumed under merged RYA-587; mapped historical N products, measured CN C/O/ξ responses, and isolated the fifth N I line.
under ~140 chars per line. If you need more, it belongs in the register, not here.

---

## 2026-09-17

- **RYA-1222** — orchestrator MVP: `run_pipeline.py --star X --element Y` drives the band×instrument×engine matrix idempotently, one run-report, loud-fail-continue; never writes the science feed
- **RYA-1184** — SEQUENCE-vs-git reconciler + register Version-pointer guard + BLOCKING pre-push hook; re-arms the RYA-659 check while CI is off (RYA-954)

## 2026-09-15

- **RYA-1218** — Si preflight checkpoint (campaign still In Progress); fixed a source-provenance defect where Si II 6371.370 A carried the Si I Garz scale from the RYA-1169 generator
- **RYA-1217** — Al restart Gate 0 CLOSED on main c64eccfe: the campaign cannot start from the required verified pool

## 2026-09-11

- **RYA-1212** — publish gate refuses the 0.17 UNGRADED_GF blanket (no override) and wires RYA-968 per-line gf sigma; 0 of 92 live products carry 0.17 and the 4 Reference bars drop 0.171 → ~0.049–0.052, A and n_lines unchanged
- **RYA-1211** — premise refuted: the 15 "K07" Reference lines were never Kurucz-sourced; the gf join missed because AGSS21 prints nm to 2 dp (0.1 Å) against a 0.02 Å tolerance. 14 of 21 upgraded, citable-σ coverage 5/21 → 17/21, no log gf changed
- **RYA-1210** — published the Fe I / Fe II appendix pages, tracker refresh and social forest from the live feed (v1.158 → v1.163, no abundance, membership or line-count change); the four Asplund-reference systematic terms moved 0.17 → 0.0475 dex
- **RYA-1208** — Gerber matrix v2, rebuilt on current main because merging the stale branch would have reverted RYA-1209's near-UV values; 17 of 19 cells published, and it carries the RYA-1206 `_unlabelled` UnboundLocalError fix main still lacked
- **RYA-1203** — post-RYA-1191 NIR re-ingest rebuilt on current main; clears exactly the two SHA_MISMATCH rows from the RYA-1080 guard and makes all three KP-molecfit NIR Fe I legs agree on one guarded pool (n=23/6/23)

## 2026-09-10

- **RYA-1209** — dropped the K07 line from the near-UV pool so the budget clears at gf rung 3; all four Fe I near-UV products carry post-molecular values below the 7.596/7.642 they replaced, no value calibrated

## 2026-09-09

- **RYA-1207** — near-UV molecular opacity into production through a SEPARATE `.bsyn` list plus a per-band `use_molecules` (the atomic list is unchanged); paired lever −0.050 dex on Fe I, −0.29 on Fe II; 4 Fe II published, 4 Fe I refused on a mixed-gf pool
- **RYA-1206** — CRIRES+ H-arm ENGINE-B-NLTE product emitted (A=7.549, n=9, n_excluded=14); the 12 unlabelled lines are TRANSITION-ABSENT from the Gerber deck, so the boundary is excitation not wavelength and Gerber/ENGINE-A are complementary in H
- **RYA-1204** — near-UV opacity physical fix: two housekeeping fixes plus diagnostics; both levers were measured through monkeypatched runs and never installed, so nothing published moves

## 2026-09-08

- **RYA-1183** — CNO closure test fix (test-only, `tests/test_cno_closure_rya1136.py`). ⚠️ *Sourced from the merged diff alone — this ticket carries NO end-of-session comment; see the RYA-1184 adjudication block.*

## 2026-09-07

- **RYA-1196** — telluric consumer wired to pass its instrument; latent-defect close (the EW route is dead — 0 of 70 live products use it) plus an AST guard over five production paths so a resolver call carrying only a wavelength fails the suite
- **RYA-1195** — retired the CNO manifest's `date.today()` for a static date anchored to the vendoring commit; the stamp was false, not merely non-deterministic, and one unrelated merged commit had already overwritten it *and* reverted RYA-1150's reconciliation
- **RYA-1194** — re-keyed the telluric consumer axis per holding via a new `holding_basis()` rather than re-keying `basis()`; verified measurement outranks the registry label, and exactly ONE decision of 26 holdings moves
- **RYA-1193** — pinned the IR telluric window policy: `ENUMERATION_COMPLETE_TO_A` ratified as a standing concept, so adding spot-flagged bands is a FLOOR and can never relax the readiness gate into looking like a completed survey
- **RYA-1192** — CRIRES+ compared against RAW for the first time (Elgueta's spectra and our Vesta IDPs are the same night, reduced twice): Y verified-corrected, H corrected in 15 of 18 windows; "12 lines in inter-order gaps" was a `len>=20` threshold artifact and the arm serves 25 of 29
- **RYA-1191** — telluric close-out, with its own O₂-γ finding WITHDRAWN: the difference template was mostly a reduction difference. A displaced null proves registration; only a clean-window null proves the template. The deep-band verdicts survive
- **RYA-1182** — separated 8,977 molecular rows out of `canonical_gf.csv` by line surgery (`git diff --numstat` exactly `0 8977`), atomic store intact; the strongest verification self-skips once committed, so the standing guards are the invariant check and the RYA-945 tripwire
- **RYA-1181** — carried the CNO identity fields the ingest already parsed and discarded (J″ survived only inside gf, unreadable; 405 of 408 rows now carry one) and staged 105,858 held UV transitions nothing had counted
- **RYA-1180** — typed all 11 CNO sources and re-graded Li2015_CO as a REDISTRIBUTION (twice derived) carrying the intake's entire 80-row match class; replaced six byte-identical constants rows with dissociation energies parsed positionally from table1.dat's FOURTH (adopted) column
- **RYA-1179** — made the line-key join guard scope-aware: the EP test was FUNCTION-scoped, so one `ep` laundered every wavelength-only comparison below it. Repo scan 0 → 19 findings across 15 files, 11 genuine joins including the live feed writer
- **RYA-1172** — typed the CNO atomic gf pedigree from the compilers' own words: C/N are a 2006 MCHF partial update, O rests on the 1996 Monograph 7 OPACITY Project — one "NIST grade" label spanning ten years and two methods; 403 higher-stage rows read NOT_ESTABLISHED
- **RYA-1171** — corrected the O I 777 triplet's NIST grade A+ → A (σ 0.0086 → 0.0128, 1.49×) with `log_gf` byte-identical on all 169,703 rows; the over-claim had three copies, and the sweep found 2 suspected others (Li I 6707 ×2)
- **RYA-1170** — made the intake DOI resolve from `bibliography.csv` at build time instead of being copied, so divergence is impossible rather than detectable; the copied DOI had drifted onto a DIFFERENT PAPER, and the SSOT holds 2 of the 11 sources this intake cites
- **RYA-935** — live status/tracker refresh (`live_status.json`, `live_tracker.html`, model-availability findings). ⚠️ *Sourced from the merged diff alone — this ticket carries NO end-of-session comment; see the RYA-1184 adjudication block.*
- **RYA-515** — Fe per-line provenance: 12 live products contradict their own committed evidence after RYA-1191's re-run, and the HARPS pair is the dangerous shape — the re-measurement went to a different wavelength stem, so stale evidence still vouches for the stale product; resolution re-keyed on `selector`, not `tier`

## 2026-09-04

- **RYA-1135** — first Fe II ⟨3D⟩-LTE product (A=7.640, n=9; +0.071 over its 1D-LTE sibling is an atmosphere shift, not NLTE physics), and `nlte_ion_capability` became a GATE inside `assert_linelist_supports_nlte` — 854 labelled Fe II lines in-window meant one such line would have emitted LTE under an NLTE label
- **RYA-853** — Fe I lab-gf integrity close-out: the "genuine bad row" WITHDRAWN (a parser had read Belmonte's comparison column), leaving 464 refereed rows at 0 log gf and 0 σ mismatches without a byte of `canonical_gf` changing; 37 corrections remain Ryan's call
- **RYA-715** — regenerated the Fe II dossier from the artifacts and measured its open decision MOOT as posed: one of the two gates is retired, all six contested lines are shallow and non-lab-gf, and no live Fe II product uses the EW route the cull governs

## 2026-09-03

- **RYA-1214** — first Solar CNO products: the merged diff creates `data/products/solar/{C,N,O}.json`. ⚠️ *Sourced from the merged diff alone — this ticket carries NO end-of-session comment; see the RYA-1184 adjudication block.*
- **RYA-1213** — Reference Grade across all five bands on the lab pool with no depth gate. ⚠️ *Sourced from the merged diff and the RYA-1221 post-merge audit — this ticket carries NO end-of-session comment; see the RYA-1184 adjudication block.*
- **RYA-1187** — built the (holding × band × engine) applicability matrix, 60 holding-cells + 32 engine-cells with 0 silent empties; "zero Deep Grade in red-optical/NIR" is NOT a gap, and "Reference appears only in VIS" is FALSE — 17 AGSS21 lines fall outside VIS
- **RYA-1190** — frontier near-UV opacity (diagnostic): Part A refuted as posed — our near-UV list already IS the VALD extract, 0 lines to add, payoff of a deeper re-extraction ≤0.028 dex; red-optical is uncorrected telluric, NIR-H undetermined
- **RYA-1189** — continuum root-cause analysis (diagnostic): the near-UV +27.9% shift is BLEND-DRIVEN, not a continuum error (59 lines/Å, 0 of 10 clean side-bands, no isolated Fe I line exists there); red-optical and NIR-H are the real candidates
- **RYA-1055** — Fe II NLTE capability limit established as a DECK limit: `atom.fe607a` carries 12,635 bound-bound transitions and not one involves an Fe II level; all 10 live Fe II products carry the stamp and the two ENGINE-B-NLTE cells are annotated, not deleted

### Corrections (RYA-1184, 2026-09-17) — append-only, prior lines left intact

- **Ordering defect:** a `## 2026-09-15` section sits at the END of this file (below `## 2026-07-05`), where the RYA-587 landings were appended to a newest-first log. Those lines are correct and are NOT moved (append-only); this note records that they are at the bottom, not the top.
- **Measured drift (git, not memory):** at `origin/main` 36d5c3d5 the reconciler reported **35 tickets across 42 merges** landed since the `f3688d5` stamp and unrecorded, spanning 2026-09-03 → 2026-09-17. All 35 are now recorded; each line above is sourced from that ticket's own end-of-session comment plus its merged diff.
- **Four landings carry NO end-of-session comment** — RYA-1213, RYA-1214, RYA-1183 and RYA-935. Their lines are marked and sourced from the merged diff alone, and they are listed in the RYA-1184 adjudication block for Ryan's confirmation rather than treated as settled.
- **RYA-850** (merged 2026-08-17, 953b98d0, PR #288) is recorded nowhere in this file or the register, and it promoted the graded lab-gf pool to the PRIMARY reported value. The register rows are now annotated; this landing predates the `f3688d5` stamp, so the reconciler does not surface it.

## 2026-09-13

- **RYA-1218** — Si preflight and source correction; exposes identity/grade holds before abundance work.
- **RYA-1134** — Provisional 505-row Al adjudication and holding/engine dispositions; RYA-1217 handoff remains held.

## 2026-09-03

- **RYA-1185** — reconciled register/SEQUENCE/LEDGERS to merged reality (stamped `main f3688d5`) and consolidated `Fe.json` v1.87 → v1.92
- **RYA-1185** (Part A) — folded the per-band dA/dxi into every product: **17 ALIASED + 13 KEY_AMBIGUOUS → 0**; MEASURED 19 → 51; no published A moved
- **RYA-1185** (Part A) — carried the 4 RYA-1106 Asplund products into the feed through `publish_product.py --line-set asplund` (the route RYA-1178 named); feed 66 → 70
- **RYA-1185** (Part A) — grades onto the ratified taxonomy: `Our Grade` → **Codex Grade** (42), `Asplund Grade` → **Reference Grade** (4), Deep Grade (24)
- **RYA-1168** — dA/dxi for the four near-UV Fe pools; the missing run behind RYA-1113 F7 — the arm was never skipped, the BAND was
- **RYA-1163** — dA/dxi for the three IR Fe pools; the xi campaign was band-pinned to VIS
- **red-optical xi** — dA/dxi for the last band, the one nobody had a ticket for; completes per-band xi coverage
- **RYA-1178** — re-emitted `Fe.json` on a complete publication schema (line_set, atlas/telluric state, wavelength range, xi terms, IR irreducible)
- **RYA-1173** — built the AGSS21-lineage solar Al reference set from its primaries and enforced RYA-946's census gate; **AGSS21 publishes no Al line list**
- **RYA-1142** (A6) — the A6 status now follows its own AST evidence instead of being hardcoded
- **RYA-1143/1144/1150** — fixed the three CNO intake defects the QA found (wavelength-only N I join, echoed "published" values, verdict drift)
- **RYA-1169** — Si gf-graded line sets + AGSS21 reference census; output deliberately **BLOCKED**, not frozen

## 2026-08-31

- **RYA-1160** — acquired NIST ASD C/N/O gf: 3,611 graded transitions, the first graded gf source CNO has ever had; O I 777 grade was overstated A+ vs A
- **RYA-1141** (E-series) — audited the Al intake against the recipes the ticket actually names

## 2026-08-30

- **RYA-1132** (source ingest) — normalized 106 Vujnovic rows; promoted six Al I plus Johnson Al II 2669 to GF-LAB; UV policy still blocked
- **RYA-1132** (web follow-up) — found UV lab sources; UV moves to crossmatch review, IR has no new source and remains pipeline-blocked
- **RYA-1132** — froze 505 Al I/II candidates/controls; VIS documented, UV atomic-data-blocked, IR pipeline-blocked; gate stays closed

## 2026-08-25

- **RYA-1044** — the Engine-B band-product leg was UNREACHABLE since it was "wired" (2 tickets Done, 0 products); now runs, and its first product shows +0.141 of the +0.187 was ATMOSPHERE
- **RYA-1040** — ⟨3D⟩ treatment pair as AXES + route wired; the run found the deck was read **TRANSPOSED** and no ⟨3D⟩ deck could synthesise at all
- **RYA-1013** — staged + verified the **O ⟨3D⟩ deck**: its CONSUME leg works (via Gerber, not the SIU route it names); build becomes a referee, not the path
- **RYA-1035** (follow-up) — swept the ⟨3D⟩ aux defect across all 17 published decks: **Mn has Fe's identical defect**; the other 15 are clean
- **RYA-1029** — the ⟨3D⟩ atmosphere loader; the "still owed PHYSICS step" is an interface contract, and iSpec's τ overwrite is an identity here (5e-5)

## 2026-08-24

- **RYA-710** — Fe ⟨3D⟩ **WIRED**: `Fe@mean3D` registered against the PLAIN aux (opposite of Al); cell `T2_FETCH_OWED` → `T2_CONSUME_WIRED`
- **RYA-1035** — Step 0 came back **HAVE**: the Fe ⟨3D⟩ deck was on our own Keeper share all along; 13 matrix cells were mis-stated as builds ⇒ new `T2_FETCH_OWED`
- **RYA-821** (follow-up) — 🔴 **Engine-B NLTE could not run Al AT ALL, on either deck**: the call site hoisted departures out of the χ² loop with no abundance, which is right for Fe (1 value) and REFUSED for Al (31 values, b differing by up to **10.28** between adjacent 0.1-dex nodes). The matrix blamed 'a registry line' — wrong; it was the call site. Now decided **per deck**, evaluated per trial, with `departures_at_abundance` interpolating linearly between brackets (exact at a node, verified byte-identical). **Unblocks Al 1D-NLTE as well as ⟨3D⟩.** Still owed: the ⟨3D⟩ band product needs a `gerber-mean3d` deck choice AND the ⟨3D⟩ atmosphere, not MARCS.GES

- **RYA-821** — **the Al ⟨3D⟩ consume route RUNS**: the deck is **read directly**, bypassing the vendor interpolator, which structurally cannot consume a ⟨3D⟩ deck (needs τ_Ross+P_g; the public STAGGER archives ship neither). Layout verified twice — field sizes and the aux's own pointer stride both give 287,348 B. n_dep=101, log τ −5…+5, median b→1.0015 at depth. 🔴 **Record and aux use DIFFERENT naming conventions — compared on PHYSICS, never strings.** 🔴 **The matrix's `_MEAN3D_WIRED` was hard-coded and LIED about main for days; now DERIVED from `gerber_nlte.DECKS`.** Al: BROKEN → T2_CONSUME_WIRED. Still owed: an end-to-end band product

- **IAG split** — `solar_iag` (Baker+2020, corrected) and `solar_iag_reiners2016` (the BLUE arm) are separate holdings. 🔴 **The 'IAG is uncorrected' doubt was a STALE CATALOGUE ROW, never the reader** — served flux measures 0.18%/0.00% in O₂/H₂O vs 46.25/51.63 raw, so RYA-1026's CLEAN_WITH_ANOMALY was WRONG and is retired. 🔴 **Not a data gap**: Baker starts at 5001.1 Å, the blue 954 Å is Reiners-only and holds **136 primary-lab Fe I lines (29%)**, and there is nothing to correct there (measured vs KP2005 residual: 10.48 vs 10.35% below 0.5). `solar_iag` had declared NO span (RYA-767 shape); both do now, in AIR. No posted value moves — zero Fe IAG products exist

- **RYA-1027** — Fe I **near-UV graded product** on telluric-corrected KP: **A(Fe I) = 7.596 (n=58 deep-graded), ENGINE-A 7.606** vs RYA-759/822's 7.577 ⇒ **+0.019, values HOLD**. 🔴 **The at-gate graded tier is n=1 (3026 Å, continuum-limited, 8.529) — a DECLARED GAP, not a value**; RYA-954 reproduced at band scale, lab Fe I is a deep/saturated population. 🔴 **Wide bar is a RESULT (RYA-777)**: MAD 0.272, and it is FIT-QUALITY limited (red_chi2 47–231 on every line), **not** rail-limited (edge_distance ≥ 1.90). No χ²ᵣ cut — RYA-847 measured that no threshold transfers

- **RYA-1030** — normalisation is **determined from the FLUX at intake**, never asserted from a label; `normalization_state` joins `telluric_applied` and `observed_conditioning` as the third conditioning axis. 🔴 **A declared flag and a MIS-ROUTED file agree perfectly and are both wrong** — the KP2005 class (0.022 dex, for months) and the still-open IAG one. Detector = upper envelope; **both level and slope tests are load-bearing, neither sufficient**. 🔴 **The first tolerance (0.05) was WRONG** — the known-normalised KP1984 atlas failed its own test below 4200 Å; the fix was to establish the DOMAIN (blue edge 4500 = the existing RYA-451/460 class, telluric bands, fill values) and only then re-derive **0.15** from the measured gap. 55/55 validated. Wired into preflight check 7 + the data-audit skill. LOUD STOP, never an auto-fix

## 2026-08-23

- **RYA-1026** — the Fe product is ratified as an **(instrument × band) GRID**; **displayed science is telluric-CORRECTED only** (KP2005-vs-KP1984 whitelisted as the molecfit CONTROL, `as_control=True` stated in code) and the **whole Kitt Peak class is PRE-NORMALISED**, reversing RYA-929 for KP2005. 🔴 **DO NOT NORMALISE ANY KP ATLAS** — a second continuum tilts the spectrum and it has bitten TWICE (RYA-940 on 1984; the 2005 double-normalise forced the VIS re-run). Both rules are GUARDS that raise (`prenormalised_guard`, `telluric_display_policy`), not notes — RYA-929's flag said False for months with nothing objecting. 🔴 **The display gate is STRICTER than `telluric_policy.gate_holding`**: passing the MEASUREMENT gate is not permission to SHIP. 🔴 **The clean set is DERIVED from `applied_state`** — a hand-written one got 2 of 5 wrong and invented the id `solar_delbouille`. No value moves. Unblocks RYA-959/961/908/953/1027/1028 and the 3D umbrella RYA-1029

- **RYA-1005** — Al's Gerber NLTE deck wired; **its grid has an abundance axis Fe's does not** (31 vs 1 A(X)), so `for_node` now interpolates at the synthesis abundance. Gate PASSES but the deck reports b~1 and a delta indistinguishable from LTE at the 0.01 dex quantiser floor — recorded, not tuned.

- **RYA-1002** — Al gets a **primary-lab gf table** (Burheim 2023, 12 lines, 2-11 %) and `gf_grades.GF-LAB` is generalised off the Fe-only file — proved inert on Fe (931 verdicts byte-identical). 7/8 in-range Al lines reach GF-LAB on `linelist_solar`; only 1 on `canonical_gf`.
- **RYA-1006** — the artifact stem gains the **observed-spectrum conditioning** axis (`--local-renorm`, `--degrade-to-R`). 🔴 **It had ALREADY overwritten the rya984_graded_163 anchor — KP 7.417→7.337, HARPS 7.535→7.339, provenance BYTE-IDENTICAL.** Summaries restored from git; per-line CSVs unrecoverable, re-run owed; anchor now loud-fails on an unverifiable part
- **RYA-992** (follow-up) — stage-4 synth GoF cut made **PER ARM** via a measured `ARM_SCALE` registry; `instrument` now required. 🔴 **RYA-995's premise is BACKWARDS — the HARPS bar goes UP (1.0 → 1.357), not down.** Unblocks RYA-968 stage 4
- **RYA-1001** — Al Phase-0 census: Burheim 2023 grades **8** of our Al lines (RYA-835 merged the paper's cm^-1 and A columns); `1995JPhB..` is Opacity-Project **theory**, not lab; 6696.185's NIST C+ is off a 0.88 eV-different transition ⇒ VIS graded pool is **zero**. Unblocks Phase 1 on 13123/13150 via CRIRES+.

## 2026-08-22

- **RYA-988** — cited RT **vmac** for tau Ceti (0.9, Bruntt+2010 B1) + eps Eri (1.8, Saar & Osten 1997 T3). 🔴 **eps Eri absent from Bruntt; VF05 publish NO vmac; Doyle+2014 out of range on BOTH axes.** 🔴 **Bruntt B1's 'Saar' columns are TRANSPOSED (4/4).** Adopted as PAIRS — vsini moves too
- **RYA-963** — α Cen A CRIRES+ telluric: **6/6 gated PASS** (0.21→0.02); new holding. 🔴 **`acen_orbit` A/B CONTESTED: CRIRES pair says inverted, NIRPS anchor disagrees**
- **RYA-964** — `resolve_star()` at intake: one alias lookup in `system_catalog.csv`. 🔴 **`STD` / `Star S5` return UNRESOLVED, loudly — the refusal IS the feature.** eps Eri's four OBJECT spellings now collapse to one id
- **RYA-957** — GBS params adopted for **tau Ceti + eps Eri** (Heiter+2015 / Jofré+2014); RYA-952's holdings row now REGISTERS. 🔴 **tau Ceti's log g is BRACKETED by Heiter Table 10 — solved, not pinned.** tau Boo verified NOT GBS
- **RYA-952** — CRIRES inventory by header truth: 123 files → **64 distinct**, **all CRIRES+, zero classic on drive**. 🔴 **tau Ceti was hiding under `OBJECT='STD'`**; tau Cet co-add SNR 639→1238. 🔴 **The co-add cross-correlation is TELLURIC-LOCKED across a large dBERV**

## 2026-08-21

- **RYA-944** — Delbouille/Liège Jungfraujoch **disk-center INTENSITY** atlas acquired (BASS2000 visible arm, 3000–10000 Å, 2,380,014 pts), audited and registered as `solar_delbouille_liege`. 🔴 **The ticket's CRITICAL "VACUUM wavelengths, convert vac→air" is REFUTED — it is AIR as delivered**: 9 line centroids sit +3 to +14 mÅ from AIR rest and 1.1–2.4 Å from vacuum, so the prescribed conversion would have shifted the atlas ~−1.8 Å. **The residual is physics, not error** — mean +371 m/s = gravitational redshift minus convective blueshift, and Hα (chromospheric, no blueshift) returns **+626 m/s vs the textbook +633**. ⚠️ **The spec's own smoke test could not have caught it**: `argmin` returns the nearest GRID POINT, within 0.002 Å of any value in any medium — a grid-spacing test wearing a medium test's label. Tellurics MEASURED not assumed, against KP (retains) and IAG-Baker2020 (corrected) with a clean-continuum control: **present and saturated in O2** (A-band 26.3% below 0.5, reaching 0.000) but **H2O 7–8× cleaner than Kitt Peak** — the 3580 m altitude signature, so `line_selection`, NOT `corrected`. 🔴 **Incidental CRITICAL: `iag_fts_solar_atlas` is catalogued `telluric_basis=corrected` but the manifest routes it to the telluric-RETAINING Reiners+2016 file** (46% of the O2 A-band below 0.5) — so `exclusion()` excludes nothing there; `telluric_policy.py`'s own IAG table quotes Baker+2020's numbers. Logged, not fixed — needs its own ticket
- **RYA-945** — Fe I/II primary-lab gf backbone into `canonical_gf`: 1,597 rows rewritten, diagnostic pool 475 → 1,826, cited σ 0.030/0.041 vs the 0.20 blanket. 🔴 **The values barely move — the payoff is the σ.** `RU` is Raassen & Uylings, NOT Ruffoni
- **RYA-933/934 enabler** — **both telluric-corrected Kitt Peak holdings were UNREACHABLE**: registered but in no loader, so the Fe reruns had no way to name them. 🔴 **The RYA-904 guard did not catch it — `audited` holdings are exempt, it only demands `verified` ones.** Wired all three with holding-level `pre_normalised` (Kurucz 2005 is ABSOLUTE irradiance and ships no continuum) and a declared 3000–10000 Å span so the IR cannot be served from it
- **RYA-940** — **the 1984 Kitt Peak atlas is telluric-corrected**, with NO observation metadata to work from. 🔴 **Three O2 bands 1300 Å apart agree on airmass to 4% (1.303/1.306/1.352)** — the referee that replaces 'column must be 1.0'. O2 A median 0.744→**0.991**, %<0.5 32.83→**0.55**, RMS vs Kurucz 2005 0.500→**0.092**. ⚠️ **H2O column is NOT an airmass.** 🔴 **H2O 7160–7340 is an honest NULL** — best fit rms of any band, zero-width LSF from every start. **11120–11560 has no external referee at all**
- **RYA-939** — **molecfit built on Sirius** (4.4.4-5, matched to the Mac; no ESO Ubuntu repo exists); the telluric leg is no longer Mac-only. **Dual-machine agreement to 5e-5.** 🔴 **Product filenames came from `~/.esorex/esorex.rc`** — a fully successful run reported `failed (rc=0)`. Normalised solar spectra now TRACKED + generator-registered; the RYA-686 guard extended to `data/processed/`
- **RYA-938** — RYA-929's Kurucz line table was a **VACUUM-vs-AIR** artifact: measured lag **+1.700 Å** vs predicted air–vacuum offset **+1.697 Å**, IAG control **−0.000 Å**; Al I 6696 recovers **0.008 → 0.248**. 🔴 **`lm0840` was a saved HTTP 500 page and `kp_segments()` reported it as "no segment covers 8420 Å"** — 251 files, 250 inventoried. Re-fetched; integrity guard added. **1984 is the only arm past 10000 Å, and it is uncorrected there**

## 2026-08-19

- **RYA-925** — Near-UV Al retracted: 3057 Å is abundance-insensitive in a 146-transition blend; appendix evidence retained, no product.
- **RYA-925** — Calibration gate corrected: Kitt Peak VIS/red-optical replicate within combined 1σ; IR/model continuation remains open.
- **RYA-925** — Al Kitt Peak matrix banked across EW/synth LTE + Amarsi; non-Fe identity defects fixed; VIS fails literature validation, no tuning.
## 2026-08-20

- **RYA-931** — the Molecfit "MIPAS" failure was an **empty SCIENCE table** (HARPS `ERR` is 100% NaN); the message named the last file touched, not the cause. Correction now runs on all ten exposures and `solar_harps_molecfit_corrected` is registered alongside an untouched `solar_harps`. **O₂ B min 0.0060 → 0.7725, pct_below_0.5 22.06 → 0.00.** 🔴 **The fit is BISTABLE — a zero-width LSF converges too; acceptance is physical (O₂ column ≈ 1), and only the STARTING POINT is retried**
- **RYA-929** — full Kitt Peak/Kurucz/IAG sweep proves broad correction agreement; line-level caveats remain diagnostic-only and no abundance is promoted.

## 2026-08-19

- **RYA-929** — Kurucz 2005 Kitt Peak irradiance authenticated, checksum-pinned, staged on Sirius, and registered for independent telluric comparison.
- **RYA-927** — shared telluric route contract covers all catalog instruments; HARPS/Kitt Peak clean-line paths coexist with molecfit/GDAS correction routes.
- **RYA-926** — authority and skill governance settled; RYA-925 dry-read exposes a missing cross-instrument canary.

## 2026-08-18

- **RYA-878** — ANGLE 1 made a MEASURED angle: the production path banks a synthetic EW and one definition serves both sides. Adapter reproduces the engine **1.000**; the **engine** carries the +0.1523. Mostly definitional (range explains 70–88%), residual + per-line spread OPEN.
- **RYA-875** — the SynthesisHandler residual was a LINE-SET artifact: an 18-line median vs a scalar from a different 23-line set. Paired, the offset is **0.0000** (17/18 within ±0.009). RYA-873's declaration deleted because the numbers agree; no bar moves. ANGLE 1 still open.
- **RYA-873** — the harness term's prose is derived from PROVENANCE, so an uncharged residual stops printing "MEASURED". Contamination refuted (15/18 uncontaminated lines still span 0.50–2.07) ⇒ 0.0100 unestablished; nothing charged, no bar moves. RCA = RYA-875.
- **RYA-847** *(part 2)* — the sweep found NO transferable threshold, so the gate is the zero-parameter non-minimum check; near-UV 7.488 → 7.498.
- **RYA-869** — the harness residual follows the HANDLER, not the treatment label; `ENGINE-B-NLTE` was charged the profile fitter's 0.0129 and labelled `ProfileFitHandler` in its own budget. 4 published Fe bars 0.1705→0.1700 / 0.1731→0.1726; no value moves.
- **RYA-855** *(follow-up)* — the two mirrored harness rules in the rung audit are deleted; one rule now, in `pipeline/harness_residual.py`.
- **RYA-871** — the EW per-line artifact carries `ep_eV`; the gf resolver keys on wavelength AND EP, and the tolerance travels with the key so a keyless line is never widened. 107→130 lines priced; 0 rungs, 0 bars, 0 values move.
- **RYA-873** *(filed)* — `SynthesisHandler` is charged 0.0000 while its own banked control measured 0.0100 and PASSED, under prose reading "MEASURED ... not assumed zero".

## 2026-08-17

- **RYA-837 + RYA-843** — IR synthesis-context wiring lands; the NIR rail RCA finds a NORMALISATION failure, not a fitter one, and the real defect is that UNCONSTRAINED fits are accepted (two lines at 7.833/7.979 with chi2 flat across 8 dex). No product published.
- **RYA-848** — the CNO curvature sigma IS the published C/N/O sigma_stat; rescaled by sqrt(red_chi2) and the railed-fit sigma=0.000 arithmetic fixed. **sigma-only, proved by a same-inputs control**; solar O sigma_stat 0.041 → 0.416. CNO product set flagged STALE (banked 2026-06-27, 11 gf commits since).
- **RYA-847** *(in progress)* — three copies of the synthesis accept/reject collapsed into `pipeline/fit_constraint.py`; measure and decide split (`constraint_gate.py`); `SYNTH_CONSTRAINT` left **deliberately None** until a cross-band sweep sets the metric and the cut (RYA-161). Appendix now names excluded lines with their physical cause.

## 2026-08-16

- **RYA-819/831** — gold **v5**: Fe I provenance corrected (Magic −0.05 is wrong in magnitude AND shape); **value 7.466 unchanged**
- **RYA-834** — `canonical_gf` red edge 9199.90 → **12934.67 Å**; 28 Fe I lines adjudicated on PRIMARY LAB (NIST disqualified — agrees to 0.0003 dex, a compilation echo). 762 unblocked; products owed

- **RYA-762** — Fe 9199–13000 Å inventory banked: Engine B **187/239** (the ticket said zero); unmodelled-Pa-beta systematic RETRACTED (Hlinedata carries it); products parked on RYA-379

## 2026-08-15

- **RYA-823** — model-atom levels keyed by the coordinate each level HAS; (J,energy) ∪ term-label union. Cr I/II → REACH-UNKNOWN (was about to land `SERVED, reach 3` of 5353); Fe/Ti/Mn gain 7 rows, all gains, zero Engine-A change

- **RYA-822** — canonical_gf reaches **3000 Å**; near-UV Fe I gf graded — and it changes NOTHING (7.487→7.488): the 0.354 scatter is the Kurucz floor. 61 lab lines exist, **6** were used
- **RYA-759** — near-UV Fe I **7.487 ± 0.120** (n=40, 3000–3780 Å, 1D-LTE); the Balmer "hole" was never there — TS's own `Hlinedata` covers it

## 2026-08-14

- **RYA-759** — CORRECTION: the near-UV route was merged 2026-08-11 (#218), not "unmerged" as v71 said; gate now OPEN but a COMPENSATING-ERROR pass

## 2026-08-13

- **RYA-815** — a reference self-contradiction now withholds THAT element (INDETERMINATE, cell named) while the other 27 proceed; RYA-681's refusal preserved
- **RYA-777** — Fe frontier matrix on the surfaces + frontier standard RATIFIED; tracker regen BLOCKED by RYA-669 (phase_c refuses) and the freshness guard blind spot instrumented
- **RYA-811** — gold **v4** frozen: Fe I label 1D-NLTE → **3D-NLTE**, value 7.466 UNCHANGED; unblocks phase_c + RYA-777 A.1
- **RYA-810** — batch 4 FINAL: 97→**0** literals; the audit is now a HARD GATE, not a ratchet
- **RYA-810** — batch 3: all 19 GRID literals onto the register (116→97); proven equivalent by inode, not by string
- **RYA-810** — batch 2: `pipeline/` is now literal-free; +6 register entries and a `work` root for the Sirius drivers
- **RYA-810** — batch 1: 16 path literals onto the register, retiring ALL 15 that carried a username; `{repo_parent}` derivation means no config and no personal path
- **RYA-810** — path REGISTER (`config/path_register.yaml` + `codex_path`/`require_codex_path`); repo carries structure, roots come from env, not commits
- **RYA-806** — `telluric_applied` per holding, determined from headers and gating the arm; NIRPS is corrected where CRIRES+ is not, so the two axes cannot merge
- **RYA-805** — the 18 Vesta IDPs are NOT telluric-corrected (headers + O₂ band + r=0.996 vs water vapour); no corrected variant exists; RYA-373 shrinks to a run in RYA-797
- **RYA-711 (1+2)** — our grade is now `MQ-A/B/C/D`, never NIST's bare letters; the >25 % gf cut is derived (C = 0.0969 dex vs the ±0.10 gate)
- **RYA-796** — `crires_plus` arm for `load_window`; it REFUSES the staged IDPs (TOPOCENT + moving reflector) — unblocks RYA-797 once RYA-372/373 conditioning runs
- **RYA-796** — co-add is a ROTATION question: 2 of 5 duplicate settings sit 166°/163° apart in sub-observer longitude, the opposite face of Vesta

## 2026-08-12

- **RYA-785** — Fe Gerber Engine-B NLTE deck PASSES (+0.0579 vs published +0.06); the CHECK was an MPIA anchor + 2 blended lines ⇒ unblocks RYA-798
- **RYA-794** — the 18 CRIRES+ Vesta IDPs re-pulled from ESO (lost from us, not the archive); Y certifies ZERO solar Fe I, but J+H certify 74 ⇒ unblocks RYA-797
- **RYA-784** — ENGINE-B wired into `derive_band_products.py`; the driver reserved it and produced no value ⇒ unblocks the RYA-783 Engine-B leg
- **RYA-786** — `telluric_basis` added to `instrument_catalog.csv` + `telluric_policy.py` is the single source; splits "corrected" from "line_selection"
- **RYA-783** — IAG arm added: the telluric split recovers 94 Fe I IR lines (89 KP vs 183 IAG in-aggregate, 2.1x)
- **RYA-789** — acquired Elgueta 2026 `J/A+A/710/A111`; **sp/ holds the Vesta-derived solar spectrum** ⇒ RYA-787 takes the reduced-spectrum route
- **RYA-789** — fetch trap: the mirror links subdirs with no trailing slash, so sp/ saved as an HTML page and reported VESTA=False with every guard green

## 2026-08-11

- **RYA-776/773** — coverage reference REFRESHED post-773: Al I red-optical REACHABLE-NOT-EXTRACTED → **SERVED** (4 lines); it went stale within one merge and no CI guard caught it
- **RYA-776** — generated `data/catalog/engine_coverage.csv`: engine × wavelength reach as a LOOKUP, not a re-derivation; unblocks RYA-306/775 and gives RYA-773 its answer (Al doublets are reachable-not-extracted)
- **RYA-776** — 4 decoding traps each faked an absence (38 UNCOVERED → 2): super-levels, cumulative atom energies, continuum stage, missing `ion` column dropping Ca+Cr

## 2026-08-08

- **RYA-708** — per-(instrument × band) abundances ratified; the cross-instrument delta is a **blend diagnostic** (Al: clean line agrees to 0.019, blended disagrees by 0.092)
- **RYA-708** — coverage service rebased onto the EXISTING instrument catalog (my duplicate deleted); IAG + solar holdings registered; near-UV sweep adds 3633 lines → **5099 untouched**
- **RYA-708** — "all wavelengths, all instruments, all models" written into SCIENCE_STANDARDS; the EW pool is **HARPS-only**, 0 of 808 lines beyond 6910 Å
- **RYA-708** — Kitt Peak found + registered (2960–13000 Å, widest arm); Al now has THREE arms, KP corroborates IAG to 1–2%
- **RYA-708** — coverage service + instrument registry; **corrects v48's false Al NO-DATA** (IAG covers 7835/8772; 8772 is the element's strongest line)
- **RYA-706** — promotion gate ratified: promoted lines get a gf check. Al pilot reaches 6.431 (Asplund 6.43) but **STOPS on 0.339 dex scatter**; all 654 candidates HOLD ungraded
- **RYA-706** — stage-2 (fit→pool) ledger built: 8149 drops classified, **913 UNEXPLAINED**, **229 recovery candidates** incl. 2 clean Al lines for an element reporting nothing
- **RYA-707** — SPP Appendix A mandatory: every unresolved element defends its blank with plots + measured evidence; tool ladder (EW→NLTE→synth) is the spine; solar Al re-diagnosed from the spectrum
- **RYA-705** — refinement-debt gate made true: `In Progress` rows were counted NOWHERE (a phase could close over mid-flight debt); Ca re-homed 562→561; discharged rows now printed, 17→15
- **RYA-694 CORRECTION** — RYA-694 was auto-closed by PR #205's branch name with none of its work done; reopened. Real tickets: RYA-700/701/702 (see register v46)
- **RYA-699** — RYA-691's reliability rule ratified as the 4th RYA-674 constraint (vocabulary single-sourced so the gate can read what the loader writes); codex-mr-code-brief skill homed in `skills/`, narrowing RYA-386
- **RYA-702** — run order ratified: Sun → Alpha Cen A → Alpha Cen B → Procyon → 55 Cnc A; the second star measures the infrastructure, so it adds the least new physics
- **RYA-701** — Al→RYA-523 (saturation, not gf), Y→RYA-683+523 (ion label + saturation), S/N/P/Cu gf rows→RYA-697 (they escalated to closed RYA-161)
- **RYA-694** — systems catalog reconciled with the public site: 19 systems, 5 published-but-untracked added, spectral types backfilled, Copernicus recorded
- **RYA-695** — Kitt Peak wired as Engine B (N/K/Sc); P I refused as a RAILED fit; `none-published` splits impossible tasks from unpulled grids; tracker gains chosen_engine/selection_reason/models_tried; Phase 3 re-emit, Ba 2.237
- **RYA-690** — register header collapsed 8 lines → 1, three orphaned landings rehomed (v33/v37/v38); structure guard + SEQUENCE merge=union
- **RYA-680 + RYA-691** — Co I (4.960) and Ba II (2.237, the RYA-581 deblend, NOT 559's 2.410) wired into _dedicated_engine_B(); `reliable` honoured at every read, silent NLTE→LTE `or` killed (was live for V); no value moved
- **RYA-692** — LTE_ONLY_BY_DESIGN split from NO_MODEL_ATOM: the wiring audit no longer reports P/Sc/Eu's ratified LTE-only disposition as missing atoms; 3 phantom debt rows retired
- **RYA-676** — refinement debt architecture: element_refinement_registry.csv (SSOT) + refinement_debt tracker column + LEDGERS.md + CI guard extension + codex-mr-code-brief skill pre-check; structurally prevents the RYA-524 → 581/585/565 orphan class recurring
- **RYA-585** (backfill; landed PR#189 2026-08-08, no SEQUENCE line at the time) — Zr II deblend fixed the MODEL (rchi2 83→0.39); lines intrinsically insensitive, Zr stays owed, line set declared EXHAUSTED
- **RYA-675** — staleness detector narrowed: artifact_age_stale vs cross_channel_disagreement are now distinct signals with distinct remedies; unblocks honest Ca promotion decision at v4 freeze
- **RYA-674** — ratified constraints re-checked at EVERY emission (registry + gate + SCIENCE_STANDARDS); Fe/Li/CrII protected structurally; `--gold-version` unblocks re-emit
- **RYA-679** — ONE reliability rule; red_chi2 ceiling RETIRED (60.0's sigma_flux rationale refuted); 80 records re-adjudicated, 0 flips; Sr II 4077 kept
- **RYA-682** — two-engine driver inputs preflighted; numpy>=2.3 silently emptied the Engine-B artifact (generate on venv312, not venv_ci)
- **RYA-681** — Fe 1D→3D guard re-keyed on the VALUE + scale-identity gate check; 7.416 now fails; phase_c LOUD-FAILS on gold v3 pending a v4 (RYA-669)
- **RYA-684** — isotope fraction double-applied on 5 VALD-list species (Eu +0.3002); NO live value exposed; convention guarded
- **RYA-686** — a result cannot land without its generator (GENERATORS.yaml + CI guard); RYA-559's Ba harness recorded UNREPRODUCIBLE
- **RYA-581** — Ba II 5853 deblended by in-window blend fit: A(Ba) 2.410 → 2.237, verdict → PASS but HELD (one line, gate 3 unevaluable)
- **RYA-673** — Engine A/B wiring audit across all 27 canonical species; **10 `neither` / 7 `B_only` / only Fe of the 6 PASS elements confirmed on both engines**; 6 synthesis-required species have no Engine B; per-element wiring tickets owed

## 2026-08-07 — gold v3 freeze + pre-527 cleanup

- **RYA-565** — Eu II LTE HFS synthesis DONE → owed-no-value (dEW/dA 13.9 vs floor 40, linear-COG); "finished treatment" wording retired in both registries
- **RYA-668** — Science Product Package (SPP) framework doc landed at docs/SCIENCE_PRODUCT_PACKAGE.md; peer of Glossary/Method/Science-Architecture; unblocks per-star SPP tickets
- **RYA-664** — Na Gerber prov gate block populated (writeback of RYA-533 result); Engine-B gate 1 clears for Na
- **RYA-665** — gold v3 FROZEN (Fe I 7.466 / Mn I 5.466 gold; Co PASS at owed-HELD; N off NLTE-OWED; Ba phantom killed); CURRENT→v3; Phase 1 of split RYA-527 complete
- **RYA-663** — pre-527 per-element disposition report generated; Ca = provisional flip, Na = candidate second flip pending RYA-664
- **RYA-654** — element_status_tracker becomes GENERATED from phase_c + editorial sidecar; physics_regime GET-DATA divergences adjudicated on EW-vs-synthesis axis
- **RYA-653** — shared blank-cause honesty tripwire extracted to `pipeline/provenance_honesty.py`; corrected gold candidate for Ba phantom (promoted to v3 via RYA-665)

## 2026-08-06

- **RYA-660** — Sirius storage crisis: OS drive stalled + remounted read-only, recovered same night; 30→180s SCSI timeout udev rule as mitigation; host-side cause remains OPEN RISK; follow-ons RYA-661/662

## 2026-08-05

- **RYA-313 / RYA-314** — CI + merge gate real for first time in repo history; Sirius self-hosted runner; `CI/test` required; merge-commit style ratified; RYA-506 iSpec makedirs + NumPy 2.0 `np.trapz` regression fixed

## 2026-08-04

- **RYA-659** — register re-synced from 11-ticket drift (RYA-556..652 backlog); `LEDGERS.md` startup index created; register-freshness CI guard wired

## 2026-07-17

- **RYA-553** — solar Fe 1D→3D correction APPLIED (7.516 → 7.466 on true 3D scale); `FE_GATE [7.41,7.51]` restored as real solar gate; unblocks gold v3 freeze

## 2026-07-14

- **RYA-549** — Fe anchor vintage confirmed BENIGN (MPIA δ +0.010 solar, ionization-balance-gated); ab-initio migration deferred to RYA-550 low-pri; unblocks RYA-527

## 2026-07-13

- **RYA-545** — Ti I wired onto Mallinson-2024 ab-initio grid (retires Bergemann-2011 scaled-Drawin +0.108); solar δ +0.0506; corroboration-accept
- **RYA-546** — Mn NLTE re-based to ab-initio Amarsi-2020 +0.024 (was scaled-Drawin +0.107); reverses RYA-411; A(Mn)☉ 5.554 → 5.466 PASS

## 2026-07-10

- **RYA-525** — two-engine floor BUILT (per-line reference-blind selector + inverse-variance aggregation + `CROSS_ENGINE_MIX_GATE` + loud-fail guards)

## 2026-07-09

- **RYA-534** — Family-A TS-Gerber NLTE rollout completed (10/11 clean; Ti CHECK honest strict-xfail; atom swap owed as RYA-548)
- **RYA-530** — capability-sweep reconciliation: 14 BUILT-but-unregistered capabilities registered; Na/Mg/Si NLTE source drift corrected to Amarsi-2020 PySME
- **RYA-361** — closed as Duplicate of RYA-533 (Gerber TS-NLTE vision executed under new forensics-first framing)

## 2026-07-06

- **RYA-533** — TS-native Gerber NLTE deck BUILT + Na-validated on Sirius (median δ −0.068 vs −0.107, PASS); Turbospectrum_NLTE v20.1 compiled
- **RYA-531** — corrected RYA-529 PySME-wholesale row to two-family NLTE-derivation map + Engine-A/B distinction
- **RYA-526** — grid coverage: N wired (RYA-369), missing grids acquired, Mn grid vendored

## 2026-07-05

- **RYA-522** — solar gold reference v2 re-freeze from verdict channel (tiered confidence); C 10.26 → 8.491 (saturated C I fix, RYA-520)
- **RYA-517** — reference stack ratified as py3.12+numpy 2.2; null cross-machine drift confirmed
- **RYA-711** — the ELEMENT PROTOCOL lands (authored, never merged; RYA-709 cited a file that did not exist). **+Step 3a: an element's curation travels with the element, not the route** — Fe II uncurated 7.656 vs curated 7.466
- **RYA-906** — physics-axis naming: store `route/scale/model/atmos/gf`, derive the display name, keep `treatment` as a permanent dual label. **Route from the HANDLER, never the label** — `1D-LTE` is used by both routes
- **RYA-905** — solar_harps `telluric_applied` measured from flux: **not-applied**. 🔴 kpno_solar_atlas scores WORSE (51.3 vs 22.06) on the same metric — the atlases are not uniformly corrected; per-line clean-line selection is the method, not correction

## 2026-09-15

- **RYA-587** — Review checkpoint: shared uncertainty gate and 13 recovered Reference xi stamps; full budget migration remains open.

- **RYA-587** — Reference xi integration complete in RYA-1213 0835200f; reuse existing Fe evidence and advance to other elements.
- **RYA-587 / RYA-1213** — Integrated 13 completed VIS xi results; zero Reference NOT_IN_CAMPAIGN entries, no new synthesis.

### 2026-09-15 — RYA-587 merge scope and CNO priority

Canonical covariance API and new/changed-product admission checks land together. Existing legacy products may be retained exactly without certifying completeness; no Fe synthesis was repeated. Per-product migration remains open: CNO with RYA-1220 nitrogen first, followed by Al and Si.
### 2026-09-15 — RYA-1213 provenance-registry integration repair

Reconciled inherited Al/Si result registrations and moved seven audit-only source declarations beside their actual files. Existing generator checks cover all 1185 tracked artifacts; no measurement rerun or value change. Two historical Al checkpoint aggregations explicitly lack a committed harness.

## 2026-09-18

- **RYA-1224** — the `min_paired = 3` xi floor becomes a property of the RULE, not of the artifacts. It was declared by all four band-keyed runs and by no code, so the RYA-1120 campaign route never applied it and **one physical pool carried two honesty standards** — UNMEASURED at Reference, ALIASED at Deep. **ALIASED 6 → 0 in the published feed** (`Fe.json` v1.219 → v1.220), published A moves **0 of 160**. 🔴 **18 artifacts are published at TWO tiers with byte-equal `provenance.sha256`** — the Fe II VIS Deep/Reference rows are ONE CSV whose filename says `DEEPGRADED`, `line_set_resolved` differing only because RYA-1127 derives it from `tier`; 11 of those 18 pairs had been returning two different xi verdicts, now 18 of 18 return one. A cross-tier derivative is served only on proven identity (hash + full physical key + `A`/`n_lines`/`n_excluded`, and `n_paired == n_lines`), never on matching counts. The ticket's stated 4/2 split of the six was really **3 ENGINE-A (n=2) + 3 1D-LTE (n=8)**; the audit artifact had it right and only the prose erred.
- **RYA-1224 / RYA-587** — two defects kept the corrected layer out of the file. `LEGACY_RIDE_ALONG_STAMPS = ("generated_at", "code_commit")`: `enrich` restamps both on every product every run, and the legacy exemption compared whole dicts, so **all 160 rows lost their exemption to a clock tick** and the feed was unwritable by its own emitter (refusals 160 → 16). Then 🔴 **the gate was preserving a KNOWN DEFECT** — a `sigma`/`xi_state` change is exactly what it must refuse without evidence, so the borrowed derivative stayed live because it was already in the file. Ryan's ruling: a narrow `xi_layer_correction_problems()` route, admitting a re-publication only when the changed set is a SUBSET of `XI_LAYER_FIELDS`, `A`/`n_lines`/`n_excluded` also pass a by-name RYA-161 check, an ASSERTION names an artifact that resolves on disk, a WITHDRAWAL leaves nothing readable, and the sigma arithmetic is recomputed because the route skips `validate`. **Evidence is owed to ASSERT a number, not to WITHDRAW one.** The route fires once: a second emit changes only the two clock stamps. Full RYA-587 budget migration for Fe remains open — `validate` makes `stellar.teff`/`stellar.logg` mandatory, which RYA-1112 found the published `sigma_syst` omits, so honest budgets would move `sigma_reported` on all 160 rows.

### 2026-09-18 — RYA-1224 scope and what it does not close

Sirius: identical failure set to main (6 = 6), zero new failures, +57 passes. `data/results/rya1055/fe2_label_audit.json` regenerated because it re-derives feed sigmas under `--check` — six rows move and **zero `within_reported_bar` verdicts flip**, checked because removing a borrowed sigma term NARROWS the bar. Left open and adjudicated on the ticket, not recorded as a landing: RYA-1168 and RYA-1213 measured dA/dxi **2.0–2.8× apart on a byte-identical artifact** at identical `n_paired` (subsequently root-caused by RYA-1225 to RYA-1207's molecular opacity landing between the two runs, `use_molecules` being near-UV only). Also flagged, not fixed: neither a published product feed nor RYA-587's publication gate is a member of `pipeline/state_surfaces.py`, so the register-freshness gate reports "0 state surfaces changed" for a PR that rewrites both.

## 2026-09-19

- **RYA-1227** — the xi campaign CLOSES: **NOT_IN_CAMPAIGN 11 -> 0 feed-wide** (`Fe.json` v1.220 -> v1.221, MEASURED 113 -> 124), published A moves **0 of 160**. 🔴 **`NOT_IN_CAMPAIGN` was never a disposition, it was an unfinished campaign** — those products published a `sigma_reported` with the xi term ABSENT, not zero, on 1D engines where microturbulence plainly applies while the same engines were MEASURED in other bands. **Root cause measured from the artifacts, not assumed:** every affected product artifact is stamped 2026-09-08/09-10 and every band-keyed xi run predates it (NIR/H 2026-08-30, near-UV and red-optical 2026-09-03, VIS older), so RYA-1208's Gerber fan-out landed AFTER the campaigns and its cells never had a xi leg. Measured on Sirius, 11 units x 2 legs, each on the product's OWN pool (`--lines-tier graded` / `--lines-deep-graded`, never `reference`) and on the current synthesis — the two near-UV Fe II cells post-RYA-1207. 11 of 11 MEASURED, zero incomplete, **zero sign disagreements with the aggregate route**. Every 1D engine (models 1-4 **by `model_id`**, because model 7 shares `atlas9` with models 1 and 3 and an atmosphere test would call full 3D a 1D engine) now reads MEASURED or UNMEASURED and nothing else.
- **RYA-1227 / RYA-1224** — the ticket listed 16 owed cells; **it is 11**. Five were already resolved by RYA-1224's same-artifact route (3 Fe II VIS gerber, CRIRES+ H 1D-LTE, H ENGINE-B-NLTE); the list was taken from `Fe.json` v1.219 and v1.220 already read 11. ⚠️ **Three pools agree with RYA-1213's REFERENCE slope to 4 decimals, and that is pool identity, not borrowing** — the H gerber and both near-UV Fe II gerber line sets are byte-for-byte the same lines at GRADED/DEEPGRADED and REFERENCE (compared by wavelength, not by count), so two independent campaigns on one pool agreeing is a free reproducibility check rather than a defect.

### 2026-09-19 — RYA-1227 scope and what it deliberately did not do

The same legs also measured **1D-LTE and ENGINE-A** on these pools, band-keyed and arguably better evidence than what those cells carry today — **not emitted**, because those cells are already MEASURED and a second derivative would move a published sigma on products the ticket never named. They are recorded in the artifact under `base_treatments_measured_but_not_emitted` so the narrowing is auditable and reversible. `data/results/rya1055/fe2_label_audit.json` regenerated (it re-derives feed sigmas under `--check`): two near-UV Fe II rows move, **zero `within_reported_bar` verdicts flip** — checked because removing or adding a sigma term changes a bar's width and can flip an ionisation-balance agreement. Also recorded for the next runner: **a fresh clone cannot run the near-UV legs** until `pipeline.nearuv_linelist.build()` writes the 12 MB untracked `atomic_lines.tsv`; the first pass of those four legs failed on exactly that.

## 2026-09-24

- **RYA-1226 / RYA-1225** — near-UV Fe uncertainty close-out. **Six of the eight near-UV Fe rows now carry a complete, validated RYA-587 budget and publish** (`Fe.json` v1.221 -> v1.222); they are the first products in the feed to carry one at all. published A moves **0 of 160**. RYA-1225's adjudicated Fe II slope (-0.1100, post-RYA-1207 synthesis) is applied; near-UV Fe I was measured on its OWN pool on Sirius (kurucz2005 -0.1700, n=55 paired) with **no same-pool adoption**, and the two molecfit Fe I rows are HELD rather than salvaged because their pool moved (Fe I 3427.119 A rails at xi=1.10) — an incomplete budget must not publish.
- **RYA-1226 (Ryan's 2026-09-19 correction)** — 🔴 **blends is NOT an open uncertainty component and the 0.1721 dex ceiling is WITHDRAWN.** RYA-1190's own verdict is that this band's catalogued opacity is "already complete to the VALD threshold", so there are no un-modelled resolvable blends; what it found was an OPACITY deficit, and RYA-1204 corrected it and RYA-1207 wired it into the very synthesis these products run on. Both candidate numbers (the 0.1721 deficit, the ~0.028 payoff) are PRE-correction, so either bills the product for an error already removed. **The normalization term is now MEASURED**: RYA-846's sigma_delta at these 40 product lines, 0.070975 dex — the NET term, deconfounded from Wallace's own internal scatter, not the raw 0.1254 which would charge this product for the comparison reduction's noise. It supersedes the assumed 0.100 that RYA-846's artifact names as `assumed_term_dex`. The observed-holding-spread continuum floor (0.1075) is withdrawn as **circular** — half the kurucz2005-vs-molecfit spread prices each product from its sibling's answer — and it exceeded the real measurement. Bars **2.35-2.70x -> 1.83-2.00x**; bound share of variance **85% -> 81.6%**, measured share 6.3% -> **18.4%**.

### 2026-09-24 — RYA-1226 what remains owed

The grid-shift lever Ryan asked to have VERIFIED rather than assumed **exists**: RYA-1032 `atmosphere_nuisance`, atlas9 -> marcs-ges, family and NLTE held fixed, same 67-line pool, 0.004 dex. RYA-1032's STAGGER step is recorded as the different axis it is — 0.101 dex but `varied: dim`, the 1D -> <3D> dimensionality step this feed carries as its own treatment. ⚠️ **81.6% of the published near-UV variance is now a SINGLE term**: `profile_ew` at 0.2160, measured by RYA-1220 on **N I at 8216 A on solar_iag** — a different element, band and holding, whose own artifact declares `steps_are_adopted_uncertainties: false`. One near-UV half-width sweep on the Fe pool retires it and buys back four fifths of the bar. Also owed: sigma_delta for Kurucz2005-vs-1984KP specifically (RYA-1133 called it blocked on missing per-line files; RYA-908 emitted them the same day and 14 are in the tree, so it is RUNNABLE and would refine rather than unblock), and the molecfit Fe I xi bracket. 🔴 **RYA-587 still has no BOUNDED state** — a conservative ceiling and a measurement both read `DEFINED`, so a consumer cannot tell them apart from the schema alone.

## 2026-09-24 (later)

- **RYA-1223** — Fe publish: the live site refreshes from feed **v1.163 -> v1.222** and all five bands reconcile. 🔴 **No live abundance was ever wrong** — across the whole reconcile every stale row differed in `sigma_reported` / `sigma_xi` / `xi_state` ALONE; rows where `A` differs: **0**. The first pass corrected **20** stale bars and added **56** Reference-Grade products (the live site carried **no Reference tier at all** — RYA-1213 merged 09-16, the site was generated 09-11 — so it gained a tier rather than four bands); this pass adds RYA-1226's **6** migrated near-UV rows. ORPHAN 0 throughout. ⚠️ The ticket's smoke test expects the corrected bars to be LARGER: 16 widen and **4 NARROW**, and the 4 are the honest ones because RYA-1224 removed a *borrowed* sigma_xi from sub-floor holds. ⚠️ The live snapshot was **v1.163, not v1.158**.
- **RYA-1223 / RYA-1226** — near-UV is no longer held. Option B (2026-09-19) published the four complete bands first and held near-UV pending RYA-1226's component wiring; RYA-1226 landed, so the band reconciles normally and its page notice now states the real remaining caveat (two Fe I molecfit rows on a legacy bar pending their xi bracket; most of the quoted systematic on the migrated rows is a conservative profile-width term carried from another band) instead of "systematic under development". **No pre-opacity ~7.9xx value ships** — verified independently against both the feed and the live site; the earlier "stale site value" alarm was a FALSE POSITIVE that matched the WAVELENGTHS 5807.975/6077.976, not abundances.

### 2026-09-24 — RYA-1223 what it deliberately did not do

Everything is generated by the site's own `scripts/generate_fe_publication.py`; no page hand-edited and no value typed (RYA-914). The per-band best-value headline selection was left exactly as already instructed — it renders the VIS Reference Amarsi 3D-NLTE anchor and **7.466 is not the headline**. 🔴 **Budget completeness does NOT pass feed-wide and does not pass differentially**: `sigma_syst_components` is `(published_syst, sigma_xi)` on 154 of 160 products with no named stellar-parameter term in any band, the sourced budget reaches no product path (RYA-1112 F1 standing), and `audit_uncertainty_rya587.py` reported "full-contract complete set: []" with 160/160 failing before RYA-1226 — six now pass. Ryan ruled PROCEED on the grounds that the reconcile is strictly more honest than a live site carrying 16 too-small bars and 7 xi-less products. Teff/logg stays owed to **RYA-1120**, canonical budgets to **RYA-587**. Also recorded, not fixed: the near-UV `opacity_note` carried in `Fe.json` still asserts "the headline, which rests on the VIS anchor 7.466" — stale prose on 5 products that no script writes, so the fix belongs to the RYA-1178 emitter path.

## 2026-11-03

- **RYA-1281 / v203** — Pinned full-domain H2 source tables and bounded fixed-ne hydrogen chemistry checks on Mac; all56 rows covered, source reconstruction residual explicit, no H2 RT or production admission.

- **RYA-1281 / v204** — Paired H2 pressure control changes O apertures below0.000094mA; full chemistry/xi/reference gates remain open.

- **RYA-1281 / v205** — Fresh solar xi0.9/1/1.1 solves pass; broader multi-parameter sweep recorded as owed, not completed.

- **RYA-1281 / v206** — Wider xi gives7distinct points; hotter Teff preflight exposes collision-domain gap, broader axes remain open.

- **RYA-1281 / v207** — Fresh Teff/gravity cases and nominal refinement pass; multi-mA physical responses dwarf tested sampling changes.
