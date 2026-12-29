# RYA-1395: our own O I atomic model (v91c) — closing write-up

Status: **CANDIDATE / HOLD.** Nothing here writes a gf, grade or σ into a published product. That needs Ryan's ruling under RYA-1352. The published solar O (CNO) is not touched.

## The model

v91c is a GRASP2018 relativistic configuration-interaction (RCI) model of neutral oxygen, built on our own orbitals.

- **Orbitals:** MCDHF spectroscopic stage (v72–v75), then correlation layers n3–n6 (v77–v78), with the f and d orbitals relabelled before the transition step (v89).
- **CI:** 1s closed, 2s open, single and double excitations into the n6 set, with Breit and QED (v86 showed these must stay on). There are 1,004,617 even CSFs and 418k odd CSFs, run per J block (v91c).
- **Gauges:** Babushkin (length) is the reported value. Coulomb (velocity) is used only for the gauge gap.
- **Energies:** line strengths are evaluated at NIST transition energies.

The shared-core alternative (v94–v99) fixed the excited-level balance but left the ground term under-bound. It overestimated the 27 lab gf by 0.17 dex, so Ryan closed that track on 12-22 and kept v91c.

## How good it is

| Test | Result | Where |
|---|---|---|
| 994 E1 lines vs Li et al. 2023 | Key lines within 0.035 dex (777 +0.008, 844.6 −0.014, 130.2 +0.012). Classes B 63 / C 127 / D 369 / E 435. There is no A class, because the Coulomb gauge is off (parity imbalance). | `data/audit/rya1395/grading_v92` |
| 27 experimental gf (all ground-state UV) | 25 of 27 within the experimental uncertainty | v92 |
| 76 lifetimes vs Li | Median ratio 1.015; 76% within 10% | `lifetimes_v100` |
| 35 measured lifetimes | 19 within 2σ (Li: 22) | `lifetimes_v100` |
| [O I] M1 at NIST energies | 63/146 µm 1.000 × NIST; 630.0 1.044; 636.4 1.068; 297.2 0.910 | `forbidden_v102` |
| [O I] E2 | 557.7 1.06 × NIST (Babushkin gauge), but Coulomb/Babushkin = 0.33; 295.9 2.0 × NIST | `forbidden_e2_v102b` |
| Airglow A(557.7)/A(297.2) | 19.5 (NIST 16.7; nightglow 9.8 ± 1.0). Not resolved, which matches the published theory. | v102b |
| Solar test: v91c gf into the 31 live O products | Shifts +0.011 (777/844), +0.053 (926), −0.022 (615.8), +0.039 (630.0) dex, all inside σ. The IAG 3D-NLTE spread between indicators narrows from 0.100 to 0.059 dex; KPNO results are mixed. | `solar_test_v103` |

## Known weaknesses

These are graded, not hidden.

1. **ns Rydberg series.** The decay channel from 4s/5s/6s 3S to the ground runs 1.3–2.1 × Li. The 1130 nm 3p 5P–4s 5S lines are 0.078 dex below Li. v101 showed this is a correlation limit, not an orbital-labelling artefact.
2. **3d–4f complexes at 1802 and 1824 nm.** 4f mixing moves gf between neighbouring components. Summed over each complex, v91c is 0.15–0.16 dex below the line list. Individual components can be off by 0.4 dex.
3. **3947 Å (3s 5S–4p 5P).** Class E, 0.51 dex below Li.
4. **Gauge gap.** The 777 triplet is class D on the gauge gap, even though its Babushkin value matches NIST to 0.01 dex. 557.7 E2 has a gauge ratio of 0.33.

## The candidate product: `data/audit/rya1395/tc_product_v104/solar_fill.csv`

This follows the Na v62 form.

- **Coverage:** every O I feature in our solar line list (71 features; rows within 0.15 Å summed) is listed with the v91c log gf, its Coulomb value, σ, class, and the comparison with the line list, the canonical gf and its NIST class, and Li 2023.
- **Totals:** 64 of 71 features carry a v91c value, including 33 of the 34 measurable features (depth ≥ 1%).
- **Gaps:** 16 measurable features have no graded gf in our canonical list today. v91c fills 15 of them:

| Features | v91c class | σ (dex) | vs line list |
|---|---|---|---|
| UV resonance 1302.2 / 1304.9 / 1306.0, and 1152.2 | B | 0.041 | ≤ 0.007 |
| 1355.6 / 1358.5 (intercombination 3P–5S) | D | 0.10–0.15 | −0.08 / −0.15 |
| 11286–11287 (3p 3P–3d 3D) | B | 0.03–0.04 | ≤ 0.007 |
| 11295–11302 (3p 5P–4s 5S) | B (but see weakness 1) | 0.041 | −0.10 |
| 18021.2–18021.8 (3d 5D–4f) | B/C, component sum only (weakness 2) | 0.03–0.05 | complex −0.15 |

The one measurable feature v91c doesn't cover is 1217.648 Å (depth 0.04). It has no match in the v91c line set.

## Reproduce

All of these run on the Mac in seconds, from committed inputs:

```
python3 scripts/rya1395_solar_test_v103.py     # gates: 31/31 products reproduced; 19/19 components matched
python3 scripts/rya1395_tc_product_v104.py
```

The native runs are on Sirius under `/mnt/codex-data/codex/rya1354/runs/` (v91c: `rci_n6_v91c`) and `/mnt/codex-ext/codex-scratch/rya1395/` (v101, v102, v102b). Each milestone's driver snapshot is in its `evidence/` folder. Each milestone was declared and reported on RYA-1395.

## What it is for next

The model's methods carry over to the next elements:

- the per-block RCI;
- the f/d relabel before rbiotransform;
- grading against Li's rule;
- the gf-swap solar test.

To adopt the fill, Ryan needs to rule under RYA-1352. If he does, the 15 gap features enter the canonical gf with their v91c class and σ, and they are measured through the ORCH like any other new lines (new lines are a later patch).
