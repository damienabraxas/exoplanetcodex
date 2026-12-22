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
| Blackwell-Whitehead & Bergemann 2007 | 1D LTE | 5.37 +/- 0.05 | NOT HELD; the publisher refuses automated download |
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
4. **No synthesis list from 3780 to 4200 A.** The set line 4082.945 and the 4030-4034 resonance triplet
   cannot be measured by synthesis. A graded pool there would also need every blend in the window.

## 4. NLTE sources

| Engine | Source | Mn I | Mn II |
|---|---|---|---|
| ENGINE-A | Amarsi+2020 grid through PySME, hyperfine-resolved | yes | see Sect. 5 |
| Gerber 1D and mean 3D | `atom.mn281kbc` | yes (1645 transitions) | yes (44) |
| OpenMULTI3D 1D | `atom.mn281kbc`, solved on the solar MARCS model, 21 abundances 4.5-6.5 | yes | yes |
| ENGINE-A-3DNLTE | Scott+2015 Table 1, 3D NLTE minus MARCS LTE, +0.063 to +0.151 | 14 set lines | no |
| Bride | no Mn model; OpenMULTI3D serves Mn, so there is no gap to fill | no | no |

**All three NLTE routes use one model atom.** The Amarsi grid's level and transition counts (198 / 1645
Mn I, 82 / 44 Mn II) are those of `mn281kbc`. Agreement between them tests the codes and the solvers. It
says nothing about errors in the atom.

The cited 3D table is Scott's 3D LTE abundance plus a separate 1D NLTE correction, at disk centre. It is not
a consistent 3D NLTE solution, and it averages +0.11 where Bergemann+2019 quote +0.15 in flux.
