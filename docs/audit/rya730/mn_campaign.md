# RYA-730 -- solar manganese (Mn I, Mn II) through the ORCH

Branch `ryandamienschmitt/rya-730-solar-manganese`, base `main` 6e863aac.
Scope: all bands, all holdings, all engines with a model. Literature first.

## 1. Starting state (observed)

- No Mn ORCH product. Legacy tracker value 5.466 +/- 0.154 (RYA-473/546: three 6013-6021 lines, HARPS).
- ENGINE-A was registered on `Mn_Bergemann_MPIA.csv` (scaled Drawin H collisions), already marked
  superseded for the Sun in RYA-546 with the repoint owed.
- Gerber `Mn` deck staged and gated (RYA-534) but not registered. Same for its mean-3D deck.

## 2. Literature

| Study | Treatment | A(Mn) | Notes |
|---|---|---|---|
| Amarsi & Grevesse 2026 | mean of Scott+2015 and Bergemann+2019 | **5.47 +/- 0.08** | our anchor |
| Bergemann+2019 (A&A 631 A80) | 1D LTE / 1D NLTE / 3D NLTE, flux | 5.34 +/- 0.04 / 5.41 +/- 0.05 / 5.52 +/- 0.04 | 3D NLTE minus 1D LTE +0.22 (resonance lines), +0.15 (higher excitation). No per-line solar table. Leaves out 4761, 4762, 4765, 4766, 4783, 4823 (blended) |
| Scott+2015 (A&A 573 A26) | 3D LTE + 1D NLTE (Bergemann, S_H = 1), disk centre | 5.42 +/- 0.04 | 14 Mn I lines, Table 1. No Mn II line judged usable |
| Asplund+2021 | = Scott+2015 | 5.42 +/- 0.06 | sigma widened |
| Lodders+2025 | compilation | 5.52 +/- 0.05 | |
| Blackwell-Whitehead & Bergemann 2007 | 1D LTE and 1D NLTE | LTE 5.33 +/- 0.1, NLTE 5.37 +/- 0.05 | 94 lab gf (Table 1), adopted where they move a line by 0.5 dex or less |
| Bergemann & Gehren 2007 | 1D NLTE formation | -- | Table 1 prints the Booth gf; Table 5 the hyperfine constants |

Per ion and band searches: `data/reference/litscan/Mn.yaml`. New rows in `data/refs/bibliography.csv`.

## 3. Line data

1. **Hyperfine structure was missing.** The GES list (4200-9200 A) carries about 40 graded Mn I lines as
   single components, 9 of them in the Scott set. An unsplit Mn line saturates too early and reads high.
   `data/linelists/ges_v6_hfs_overlay/components.tsv` splits 343 Mn lines into 4501 components from our
   own VALD hyperfine extracts. It is element-scoped: only an Mn cell reads it, so no finished element
   goes stale. Checked against patterns computed from the published A and B constants: rms widths agree
   to 0.05 mA on most lines, 0.76 mA at worst for Scott's lines and 1.2 mA for Den Hartog's.
   Component gf are normalised, so the line total is always the canonical gf.
2. **Total gf conservation.** Every graded line was summed through the production loader, separated by
   upper level: every total equals the canonical value.
3. **gf changes** (`data/audit/rya730/mn_gf_corrections.csv`):
   - 6013.51 / 6016.64 / 6021.79 to Den Hartog 2011 (-0.354 / -0.181 / -0.054).
   - 13 Booth 1984 lines from 3 eV levels lowered 0.13 dex, as Scott+2015 Sect. 6.5.1 prescribes. Checked
     without any solar abundance: Booth minus lab is +0.115 +/- 0.035 on the 12 lines held on both scales,
     and +0.007 on the 5 lines at 2 eV. Extra 0.035 dex carried on those rows.
   - 7 set lines moved to the gf Scott+2015 used (4265, 4453, 4457, 4470, 4498, 4502, 5388).
   - Blackwell-Whitehead & Bergemann 2007 lab gf on the lines they measured. Moves over 0.5 dex are held.
     Their scale confirms the 0.13 dex Booth correction.
   - Wide infrared hyperfine patterns are stored as several catalogue rows. Each pattern is now counted
     as one line, and the rows sum to the lab total where there is one (13415.64, 17496.09, 9243.28, 10692.08).

### Every line, UV to IR

Ryan, 2026-12-22: every line, theoretical ones included, for every engine. What was missing, and the fix:

| Gap found | Fix |
|---|---|
| Lines without a published gf error were in no pool, so never fitted (about 9,000) | `MN_THEORETICAL` sets for Mn I, II, III and IV (per-line gate and sets from RYA-734) |
| No synthesis list from 3780 to 4200 A: 472 Mn lines, among them the 4030-4034 resonance triplet and set line 4082.94 | Gap band `violet` |
| Pixels beyond the band edges in the CRIRES+ J and H products | Gap bands `J` (13000-13489.5), `H-blue`, `H-red` |
| The near-IR list held 3 of the 83 Mn transitions VALD has there, and the catalogue was no better, so no check could see it | The rest added with full hyperfine patterns |
| 63 NIST lines and 2 lab-measured lines in no list | Added |
| VALD's extracts leave out lines below a depth limit, so matching them proves little. Kurucz's full Mn I and Mn II files hold 32,205 transitions from 3000 to 25000 A between known levels; 822 that the Sun could show were in no list of ours | Added (152 of them in the infrared bands). The other 24,650 are listed with a predicted solar depth in `mn_kurucz_not_added.csv.gz`: 22,180 below 0.03%, 2,467 where no spectrum of ours has data, 4 inside a line we already carry |
| 119 graded lines were in no pool: too deep for GRADED, or of unknown depth, and not laboratory lines | `MN_GRADED_ALL`, every graded line at any depth |
| The readiness check had no row for the gap bands, so their cells would never have run | It reads the element's own bands |
| No molecular opacity from 378 to 400 nm or in the other gaps | CH, CN, NH and OH lists built from our VALD extracts |

Gap bands and added lines are scoped to Mn (`config/synth_bands.yaml`, `data/linelists/element_overlays/`).
Other elements keep the same bands, lists and cell identities. Other elements very likely have the same
near-IR and 3780-4200 A gaps.

Where the spectra really have data, probed on 2026-12-22: CRIRES+ J to 13478 A, H from 14954 to 17584 A, K
to 24844 A; Kitt Peak to about 13000 A. The gap bands cover all of it. Lines in the water-vapour gaps between
those limits are listed as held, with that reason.

The inventory is 10,174 lines: 289 with a published gf error and 9,885 without.

**Shared synthesis for large sets.** One synthesis per line per trial abundance would take days for 9,000
lines. A set of 100 lines or more shares synthesis blocks 6 nm wide, on abundance nodes 0.2 dex apart with
cubic interpolation. The interpolation error on a curve of growth is under 0.002 in flux.

## 4. NLTE sources

| Engine | Source | Mn I | Mn II |
|---|---|---|---|
| ENGINE-A | Amarsi+2020 grid through PySME, hyperfine-resolved | yes | where the grid holds both levels |
| Gerber 1D and mean 3D | `atom.mn281kbc` | yes (1645 transitions) | yes (44) |
| OpenMULTI3D 1D | `atom.mn281kbc`, solved on the solar MARCS model, 21 abundances 4.5-6.5 | yes | yes |
| ENGINE-A-3DNLTE | Scott+2015 Table 1, 3D NLTE minus MARCS LTE, +0.063 to +0.151 | 14 set lines | no |
| Bride | no Mn model; OpenMULTI3D serves Mn, so there is no gap to fill | no | no |

**The supplier's index for the mean-3D file is wrong at the solar temperature.** It labels all seven
Teff 5777 models (metallicity -4 to +0.5) as solar: 150 of 4,769 rows. The reader refused them, so the first
run's mean-3D cells failed instead of using a metal-poor Sun. The records in the file name themselves, and each
of the 25 abundances has exactly one solar record, so the reader now uses the record's own name. The Al, Ca, Ti,
Cr and Ni indexes have no wrong rows.

**Zero-flux pixels at the window edges, in every NLTE fit whose departures depend on abundance.** Those
spectra were computed on the fit window itself with no margin, so the first and last pixels came back as zero
flux and the broadening smeared them inwards. LTE fits, and Fe (one abundance in its file), used a wider grid and
were clean. On Mn I 6013, 6016 and 6021 in mean-3D NLTE the reduced chi-squared was 84 to 94 and is now 1.9, 12.4
and 7.1, the same as in LTE. The abundances moved by -0.004 to -0.006 dex and the error priced from the fit
fell by a factor of 3 to 7. The finished elements' stored Gerber fits (Al, Ca, Cr, Ti) show the same raised
chi-squared; the same small effect on their values is expected but has not been measured.

**NLTE fits on those same files had no detection test.** The test compares the fit with a spectrum that has no
line in it, at an abundance far below the file's range, so it was skipped. A line that LTE rejected as not
detected could still count in the NLTE mean: Mn I 3776.53 (z = 0.2) was in the near-UV NLTE products. The
line-free spectrum needs no departures, so the test now runs for every deck. Refitting the 25 graded near-UV
lines left every abundance unchanged and removed that one line. The big theoretical sets were already tested.

**Near-UV NLTE and LTE means are not over the same lines.** The Mn files stop at A = 6.1 (1D) and 6.4 (mean 3D),
and a line whose fit runs to that limit is excluded, never extrapolated. In the near-UV that removes the
high-abundance lines from NLTE only, which pulls the NLTE mean down. Compare treatments line by line there.

**All three NLTE routes use one model atom.** The Amarsi grid's level and transition counts (198 / 1645
Mn I, 82 / 44 Mn II) are those of `mn281kbc`. Agreement between them tests the codes and the solvers. It
says nothing about errors in the atom.

The cited 3D table is Scott's 3D LTE abundance plus a separate 1D NLTE correction, at disk centre. It is not
a consistent 3D NLTE solution, and it averages +0.11 where Bergemann+2019 quote +0.15 in flux.

**Lines with no NLTE label.** A synthesis list must name each line's lower and upper level in the model atom.
Where it does not, Turbospectrum would compute the line in LTE under an NLTE name. Those lines are left out of
the NLTE products and recorded as `NO-NLTE-LABEL`, and the per-line gate reports them as held, not checked. The
atom has 44 Mn II transitions, so none of the near-UV theoretical Mn II lines has an NLTE value.

## 5. Notes for readers of the products

- **Near-UV and infrared values vary more than the visible.** This is expected (Ryan, 2026-12-22). They are
  published with their uncertainty and a note, not held. In the near-UV the lines are crowded and weak against
  absorption the line lists do not hold; Cr and Ti run high in the same band.
- **The two Kitt Peak atlases differ in the near-UV.** For the laboratory lines of Mn I in 1D LTE the 1984 atlas gives
  5.53 +/- 0.14 and the 2005 atlas 5.75 +/- 0.16 (statistical). Both are published as measured. Neither atlas is
  renormalised. With the lines added on 2026-12-26 (Sect. 10) these are 5.37 +/- 0.12 and 5.45 +/- 0.10.
- **Mn II in H and K.** The 11 theoretical Mn II lines in H, H-red and K were test-fitted. None is detected.

## 6. Merged physical lines (found 2026-12-22)

`canonical_gf` keeps one row per physical line: transitions from one lower level closer than 0.10 A,
at their gf-weighted centre with their gf summed. The fitter looked for a single list row within
0.005 A of that centre, so a merged line could be reported "not in the synthesis list" although the
synthesis carried it. In Mn this dropped 52 lines over all bands, among them the strong Mn I 3532.06
and the lab line 4018.10. Every selector now uses the gf step's own grouping and tolerances, and
every Mn I and Mn II line of every band matches (checked band by band against the loaded lists).

- Four lines at 9199.1-9199.9 A sat between the optical list and the near-IR list. They are now in the
  near-IR overlay, with their GES components.
- 3532.057 is the sum of 3531.99 and 3532.11, both measured by Den Hartog+2011: log gf 0.386 +/- 0.016
  (the list sum was 0.385). It moves from the theoretical to the graded set. All 262 merged Mn lines
  were checked against the lab tables; it is the only one.
- 3007.65 and 3706.07 are covered by NIST only at grades E and D, below the C needed for a graded line.
- Other elements have merged rows too; the effect on them has not been measured.

## 7. Findings during the full run (2026-12-23)

**HARPS below 4200 A has a normalisation fault.** The measured local continuum
(`continuum_level`) of `solar_harps_molecfit_corrected` against the synthesis is 0.12 at 3790 A,
0.27 at 3807, 0.64 at 3824, 0.79-0.91 at 3834-3844, and 0.83-0.91 over 4018-4197 A. Kitt Peak
1984 on the same lines is 0.92-1.00 above 4018 A. `pipeline/local_continuum.py` measures the
offset but does not apply it here ("MEASURED, NOT APPLIED: pseudo-continuum regime"), and keeps
the shipped continuum where the level is past its limits; redward of 4200 A it applies it.
Effect on Mn I MN_GRADED_ALL, 1D LTE: HARPS 5.842 (17 lines) against Kitt Peak 5.378 (24) and
5.454 (23), so about +0.4 dex. It is the spectrum, not the lines: from 4200 A HARPS gives 5.332,
Kitt Peak 5.311 and 5.313. The HARPS violet value must carry this note and must not enter a
headline or a cross-instrument comparison.

**Mn II NLTE is limited by the model atom.** `atom.mn281kbc` holds six odd-parity Mn II levels
(z7P* 2,3,4 and z5P* 1,2,3). A bound-bound departure needs both levels, so only 11 graded Mn II
lines qualify, all near-UV (3438.97-3497.53 A). No graded Mn II line from 4200 A to 13000 A has
its upper level in the atom. Those NLTE cells are held with that reason; no LTE value stands in.

**K-band Mn II has no NLTE product.** The three Mn II lines in the band (20860.773, 20889.931,
20996.724 A) start from levels at 10.18 eV that carry no label in the model atom, so every
NLTE engine is held there and only the LTE engines measure them. The orchestrator first sent the
OpenMULTI3D NLTE cell to the fitter, which refused it (one FAILED cell): its hold check read the
band's base line list only, and these lines come from the element's overlay list. The check now
counts both lists; no other Mn cell changes.

**H band: no graded line is measurable.** Eleven of the graded Mn I lines there (15949.693 to
17103.535 A, lower level 2.11 to 2.19 eV) are forbidden transitions from NIST with log gf between
-9.6 and -11.9; the Sun shows no line and every fit ends at the edge of the range or without a
minimum. They are kept, with that reason, and give no abundance. The H-band values come from the
theoretical set only (OpenMULTI3D NLTE, solar_crires_plus_h_rya1232, six lines: 15152.357,
15159.218, 15217.662, 15262.416, 16707.959, 16913.749 A).

## 8. The per-line coverage gate: faults found and fixed (2026-12-23)

`pipeline/line_coverage.py` decides whether every line was checked in every band and engine. On Mn
it was wrong in both directions. Finished elements, K and Li included, have not been re-checked.

| Fault | Effect | Fix |
|---|---|---|
| A blended line was credited in every treatment once any treatment fitted its feature | hid lines never fitted by an engine | credited only where that treatment has a row for the feature |
| The registry entry is a dict and was read as a path | the correction table's recorded reasons were lost for every element | reads the entry's `grid` |
| A merged line sits at its centroid, its fit at the strongest component (up to 0.2 A away) | fitted lines reported as never fitted | `pipeline/merged_lines.py`, the gf step's own clustering, including components made at load time |
| A pool refused because none of its lines has an NLTE level pair | its lines reported as owed | held, with that reason |

The same centroid offset had a scientific effect. The ENGINE-A lookup searches within 0.06 A of the
fitted wavelength, so fifteen merged lines with a table value were reported "not served", the lab lines
Mn I 12976, 13282 and 13319 A among them (+0.041, +0.039, +0.047 dex). The lookup now goes through
the line's own components. The 11 graded near-UV Mn II lines in the table are applied as well
(-0.005 to -0.012 dex). The affected `ts-lte` cells were re-run.

## 8b. Whose absorption was measured (2026-12-23)

The fit scales one Mn abundance for every Mn line in its window, and the detection test asked only
whether Mn is seen there. A line too weak to exist in the Sun was therefore accepted with the
abundance of whichever stronger Mn I line shared its window. Test cells in VIS, 1D LTE:

| Cell | Accepted before | Median | Accepted after | Median |
|---|---|---|---|---|
| Mn III theoretical, HARPS | 9 | 5.587 | 0 | - |
| Mn II theoretical, Kitt Peak | 55 | 5.360 | 10 | 6.322 |
| Mn I graded, Kitt Peak | 54 | 5.311 | 52 | 5.311 |

`pipeline/line_attribution.py` now synthesises each accepted fit's window three times: with no Mn,
with only the lines of the fitted line's ion and gf class, and with only the other Mn lines. When the
first group makes less than half of the summed absorption, the fit is kept in the per-line file with
its share (`own_share`) and left out of the aggregate. The test is for every element; only Mn has
been re-assembled with it.

It also exposed a matching fault. A named set's lines were matched to the synthesis list by
wavelength alone, so three Mn I lines were taken for a neighbour: 4452.999 (Asplund set, EP 2.94,
taken for a Kurucz line at EP 3.77), 4079.24 and 4041.332. They are now matched by lower level too.

The cells were rebuilt from their stored fits (`--patch --reuse-from`); every test after the fit was
applied again. Two faults in that reuse path were fixed: a reused fit lost its detection result, and
a free-continuum note was read as a changed continuum.

A third fault was in the bookkeeping, not the numbers. Cells running side by side recorded each
other's files: the VIS window contains the violet band, and files were claimed by time stamp. On the
Mac, 106 cells held 1,351 files of a neighbouring band. `run_matrix.owns_file` now keeps a cell to its
own band, and the existing records were cleaned the same way. No abundance file was altered.

### What the high theoretical values are

With the attribution test in place, some faint predicted lines still fit at A(Mn) 6.2-6.9. In these
the Mn line is the only listed absorber, so the share test cannot reject them. In the red-optical
Kitt Peak cell the well-detected lines lie at 5.35-5.56 and the high values are mostly weak
detections. An absorber missing from the list is the simplest reading; a wrong theoretical gf is the
other. They are not separated here (RYA-1426). The Mn II theoretical medians near 6.3 should not be
read as a manganese abundance.

Other follow-ups: finished elements (RYA-1422), HARPS below 4200 A (RYA-1424), shared line handling
(RYA-1425).

## 8c. Rebuild and publish stage: faults found and fixed (2026-12-24)

**Reusing a fit on the other machine.** The Mac refused 114 Gerber cells fitted on Sirius because the
continuum level had "changed". Over 787 paired levels the two processors differ by about 1e-7, and the
allowance was 1e-9. It is now 1e-5, set from those pairs. For 84 lines the level had really moved (by up
to about 0.2%, a different choice of continuum pixels); those were refitted. On 114 per-line files
built on both machines no abundance and no line membership differs.

**The uncertainty step** (`scripts/rya1230_cno_budget.py`) held 423 of 1,301 products for bookkeeping:

| Fault | Fix |
|---|---|
| It did not know the gap bands (violet, J, H-blue, H-red) | reads the element's own bands |
| gf rows were matched by wavelength, so a merged line, or a row with a recorded duplicate, had no match | merged lines join at their centroid; duplicates are dropped |
| Hyperfine components counted by the wrong list | counted from the merged line |
| NLTE products had no 3D-atmosphere term | take it from their LTE partner |

No abundance changed. Some uncertainties grew: the CRIRES+ near-IR graded value went from 0.039 to
0.056 when the laboratory gf error of 12976 A was found.

**The scatter gate** (`pipeline/product_eligibility.py`) sets aside a product whose line-to-line
scatter is more than 3 times that of its peers. Two faults put 141 Mn products there. A one-line pool has no scatter and
carries a 0.01 dex stand-in, which was read as a real scatter: the violet graded pool, 20 lines, was
called "21.78 times" its peers. And every named set shares one tier, so theoretical, graded and
Asplund lines were compared with each other. The gate now compares measured scatters of the same
line set only. On the 17 published feeds it flags no product it did not flag before.

A third fault showed in the next build: two lines were treated as a scatter. Two 1D LTE decks gave the
same 5.534 from the same two Kitt Peak near-IR lines, and one was set aside while the other went live.
The gate now needs three lines. Every flag on three or more lines, in every published feed, is unchanged.

## 9. Which code made the results

The cells were fitted before main's K work (#658) was merged into this branch, and are published from
that code. The merge changes 12 K I log gf values (by 0.02 to 0.07 dex) and adds a fallback to the
stage script's line matcher. One accepted Mn line lies within 1 A of a changed K line: Mn I 4965.854,
0.83 A from K I 4965.027. It has not been refitted with the new K value.

Finished cells were carried between the Mac and Sirius with `scripts/transfer_run_cells.py`, which
checks every file against its recorded digest.

## 10. Results

Feed v1.1099: 818 live products, 28 in quarantine (13 by the scatter gate, 15 withdrawn, see below).
Coverage: 10,174 lines over every band and engine, none owed in cells or lines; 1,930 product cells are held, each with its
reason in `coverage.json`. The verdict reads REVIEW, as for K and Ni, because LTE and theoretical products are
judged against the literature value too.

The committed `solar_Mn_latest.json` leaves out its copy of the problem-line list (48 of 57 MB); the same rows are in
`solar_problem_lines.csv`.

Numbers come from `figures/mn_comparisons.json`, written by `scripts/rya730_mn_figures.py` from the feed.

### Graded visible Mn I (4200-6910 A, 48 to 57 lines; 11 or 12 for the cited 3D NLTE)

| Analysis | HARPS | Kitt Peak 2005 | Kitt Peak 1984 |
|---|---|---|---|
| 1D LTE, Turbospectrum | 5.332 +/- 0.040 | 5.315 +/- 0.038 | 5.314 +/- 0.037 |
| 1D LTE, Gerber setup | 5.340 +/- 0.040 | 5.318 +/- 0.038 | 5.327 +/- 0.037 |
| 1D LTE, OpenMULTI3D | 5.340 +/- 0.040 | 5.317 +/- 0.038 | 5.327 +/- 0.037 |
| 1D NLTE, Amarsi grid | 5.359 +/- 0.050 | 5.338 +/- 0.048 | 5.344 +/- 0.048 |
| 1D NLTE, Gerber | 5.387 +/- 0.039 | 5.367 +/- 0.037 | 5.373 +/- 0.037 |
| 1D NLTE, OpenMULTI3D | 5.373 +/- 0.039 | 5.351 +/- 0.038 | 5.356 +/- 0.037 |
| 3D NLTE, cited corrections | 5.436 +/- 0.057 | 5.412 +/- 0.055 | 5.432 +/- 0.056 |
| mean-3D LTE | 5.441 +/- 0.040 | 5.416 +/- 0.038 | 5.423 +/- 0.037 |
| mean-3D NLTE | 5.472 +/- 0.039 | 5.461 +/- 0.037 | 5.470 +/- 0.036 |

The three spectra agree within 0.03 dex in every row. Literature: Asplund+2021 5.42 +/- 0.06, AG26 5.47 +/- 0.08,
Lodders+2025 5.52 +/- 0.05, Bergemann+2019 5.34 (1D LTE), 5.41 (1D NLTE), 5.52 (3D NLTE). Our 1D LTE agrees
with theirs to 0.03 dex. Our 3D NLTE from cited corrections is 0.08 to 0.11 dex below Bergemann's.

![Engines](figures/mn_engines_visible.png)

### Asplund's lines measured Asplund's way

Disk-centre intensity (Liege atlas), 1D LTE, `asplund_mu1.json`: 12 lines give 5.315, and the mean
difference from Scott+2015's own 1D MARCS LTE values on the same lines is -0.012 dex. The line data and
the fit therefore reproduce the published analysis. 5388.50 A was measured (5.037) but is not averaged.
4082.94 A lies in the violet band and is not part of this run.

### Which number is the headline

**5.412 +/- 0.047**: Asplund's visible lines in 3D NLTE (cited Bergemann corrections), 12 lines on Kitt Peak 2005.
Ryan, 2026-12-24: the headline follows what the literature offers, as for the other elements, normally visible and 3D.
Asplund+2021 5.42 +/- 0.06 (-0.008); AG26 5.47 +/- 0.08 (-0.06). The same lines give 5.432 on Kitt Peak 1984 and 5.436 on
HARPS (11 lines).

The set's one violet line, 4082.94 A, stays published in its own band but is not in the headline. In 3D NLTE it gives
5.61 and 5.63 (Kitt Peak) and 6.12 (HARPS), against 5.396 in Scott+2015. Weighting it in by its uncertainty would
give 5.477 +/- 0.051, with 30% of the weight on that one line. (The site's rule: `LINE_SET_BANDS` in its `cno_selection.py`.)

### Other bands, graded Mn I, mean-3D NLTE

| Band | Result | Reading |
|---|---|---|
| near-UV | 5.55 (KP 1984, 19 lines), 5.73 (KP 2005, 20) | crowded; the two atlases differ by 0.18 |
| violet | 5.54 and 5.61 (Kitt Peak, 22 lines), 5.94 (HARPS, 13) | HARPS is unreliable below 4200 A (RYA-1424) |
| red-optical | 5.33 +/- 0.24 (KP 2005, 3), 5.46 (KP 1984, 1) | few lines |
| near-IR | 5.61 (CRIRES+, 2), 5.66 (KP 1984, 2) | two lines |
| J | 5.53 +/- 0.06 (CRIRES+, 4) | graded gf |

H and K have no graded Mn line that gives a value; their products are theoretical.

![Bands](figures/mn_bands.png)

### Resonance against excited lines (Kitt Peak 1984, visible, medians)

| Lower level | 1D LTE | mean-3D NLTE |
|---|---|---|
| 0 eV (2 lines) | 5.22 | 5.40 |
| 2 eV (6) | 5.33 | 5.47 |
| 3 eV (38 to 41) | 5.34 | 5.48 |
| above 3.5 eV (9) | 5.28 | 5.41 |

The resonance lines read about 0.11 dex low in LTE and 0.07 in mean-3D NLTE. Non-LTE in a mean 3D
atmosphere removes part of the difference, not all of it. There are only two such lines in this range.

![Excitation](figures/mn_excitation.png)

### Not manganese abundances

- **Theoretical Mn II** mostly reads 6.1 to 6.4 (5.2 to 5.7 in the violet and red). The spread follows the calculated
  gf values and blends. No ionization balance is claimed. Graded Mn II is no better placed: 5.5 to 6.4 in the near-UV
  and 6.1 to 6.7 in the visible.
- **IAG near-IR graded, 6.73 to 6.78.** One line, 9332.05 A, detected at 3.5 sigma with reduced chi-squared 8.8 in
  a water-vapour region. Its sister line 9243.36 A in the same spectrum limits A(Mn) to below 5.83.
  Withdrawn to quarantine, following the Ni I ruling of 2026-11-29. Moved, not deleted.

### Patch, 2026-12-26: Blackwell-Whitehead+2005 lines graded (feed v1.1408)

The paper (MNRAS 361, 1281) is now held. Its Table 3 is transcribed in full (38 rows). Twenty Mn I lines that sat in the
theoretical set now carry its laboratory uncertainty and are graded. No log gf changed. Only the affected lines were
refitted; every other stored fit was reused after its continuum was checked.

| Graded Mn I, near-UV | KP 2005 | KP 1984 |
|---|---|---|
| 1D LTE | 5.933 (14 lines) -> 5.655 (21) | 5.579 (14) -> 5.443 (22) |
| 1D NLTE, Gerber | 5.726 (10) -> 5.572 (17) | 5.546 (12) -> 5.436 (19) |
| 1D NLTE, OpenMULTI3D | 5.902 (13) -> 5.662 (20) | 5.621 (14) -> 5.489 (21) |
| mean-3D NLTE | 6.024 (13) -> 5.734 (21) | 5.694 (12) -> 5.571 (20) |

- **Unchanged:** the headline, 5.412 +/- 0.047, and every graded visible value (0.001 dex at most).
- **Violet:** 4068.01 A joins. The full graded set moves by 0.04 dex at most. The small Codex Grade pool goes from one line to two and
  moves by about 0.2 dex.
- **Theoretical sets:** they lose the 20 lines. Near-UV moves by up to 0.11 dex, visible by up to 0.035.
- **Six visible lines** (4607.59, 4626.87, 4661.85, 5364.47, 5402.59, 5426.19) are graded but give no accepted value on any spectrum.
- **3623.78 A** gives 6.89 on Kitt Peak 1984 and passes the line gates there; Kitt Peak 2005 rejects it at 6.98. The product is
  a median, so one such line has little weight. It is not a manganese abundance.

**Strong lines next door (found here, not fixed).** Each line is synthesised in a window about 1.6 A wide. Opacity from the wings of a
strong line outside that window is left out. At Mn I 3577.87, beside Fe I 3581, the model flux is 0.607 in the narrow
window and 0.566 with 60 A, and the line reads about 0.33 dex high. 3586.54 reads 0.07-0.08 high; most other new near-UV lines agree to 0.01-0.02.
On the 13 visible Asplund lines the difference is 3.3% of the absorption at 4265.92, 2.5% at 5388.50, 1.0% at 5420.35 and below
0.6% on the other ten. This is how every element's lines are fitted, not something Mn or this patch introduced, so it needs its own decision.

**Pipeline faults fixed with the patch**
- A cell was called stale when the same element's inputs moved for lines it does not use. The first dry run wanted 850 cells.
  The check now compares the cell's own pool, set and line inputs in its band.
- A graded set of 100 lines or more switched to block synthesis, which places the continuum slightly differently. Graded sets
  now always use the per-line fit.
- An NLTE table is still compared by wavelength, not by ion: three new Mn I rows marked the visible Mn II, III and IV cells. They were re-run.

### Patch, 2026-12-28: Mn I 3577.868 quarantined (feed v1.1500)

3577.868 A sits in the wing of Fe I 3581.19, one of the strongest lines in the solar spectrum. The fit window leaves that wing
out, so the line reads about 0.33 dex high (see above). Reduced chi-squared is about 100 on both atlases. Its gf is sound. No solar
abundance paper with searchable text in the reference library uses it. It is excluded from every aggregate and stays measured
and tabled.

| Graded Mn I, near-UV | KP 2005 | KP 1984 |
|---|---|---|
| 1D LTE | 5.655 (21 lines) -> 5.591 (20) | 5.443 (22) -> 5.400 (21) |
| 1D NLTE, Gerber | 5.572 (17) -> 5.536 (16) | 5.436 (19) -> 5.424 (18) |
| 1D NLTE, OpenMULTI3D | 5.662 (20) -> 5.579 (19) | 5.489 (21) -> 5.455 (20) |
| mean-3D NLTE | 5.734 (21) -> 5.731 (20) | 5.571 (20) -> 5.551 (19) |

- **Unchanged:** the headline, 5.412 +/- 0.047, and every product outside the near-UV.
- **Near-UV Mn II** was refitted as well. No abundance moved; error bars moved by at most 0.01 dex.
- **Publisher fault, found and fixed.** The full republish put the 15 withdrawn IAG near-IR products (9332.05 A, 6.73 to 6.78) back
  live, from files identical to the ones withdrawn. They are withdrawn again. A withdrawal made by hand now stands until the
  product is re-measured.
- **Shared problem-line list:** three merge-conflict marker lines, left by the 28 December merge, are removed.

### Left for a later patch

- 6016.67 and 6021.82 A are second catalogue rows of the graded lines 6016.64 and 6021.79 A and sit in the theoretical
  pool as well, with the same log gf.

### Reproduce

    python run_pipeline.py --star solar --element Mn --dry-run          # what is owed
    python run_pipeline.py --star solar --element Mn --jobs 3 --publish # run and publish
    python run_pipeline.py --star solar --element Mn --asplund-mu1      # disk-centre comparison
    python run_pipeline.py --star solar --element Mn --coverage         # exits 3 if anything is owed
    python scripts/rya730_mn_figures.py --feed data/products/solar/Mn.json --stage data/results/orchestrator/budget/solar_Mn/stage
