# RYA-1436: Fe atomic model — literature check and sizing (v1)

Status: **PLAN / HOLD.** No wavefunctions, energies or rates have been computed. On Sirius, only three `rcsfgenerate` validation lists ran, each taking seconds.

## Literature check

- **Scope:** every document in the local reference folder: 718 text files extracted (413 PDFs plus txt/html/tsv).
- **Scans:** 25 PDFs are image-only. I read the first page of the seven Fe-relevant or unnamed ones:
  - Bard 1991 and 1994 (Fe I lab gf);
  - Hannaford 1992 and Bergeson 1996 (Fe II);
  - two NIST compilations (V/Cr/Mn and CNO);
  - one unnamed 1993 ApJ scan.
- **Web:** two searches, only for the ab initio work the folder lacks.
- **Index:** 45 documents carry substantial Fe atomic-data content.

**What the folder says about how theoretical Fe gf are made**

| Source | Method | What it says about accuracy |
|---|---|---|
| Kurucz (Fe I), as described in Peterson 2015 | Cowan code, LS coupling with full CI over 61 even and 50 odd configurations (18,655 / 18,850 levels), least-squares fitted to 442 / 559 known levels, with Hartree–Fock transition integrals | Our RYA-1354 calibration against 493 lab gf: median +0.075 dex, robust σ 0.20, heavy tails on spin-changing and weak lines. Ruffoni 2013 lists seven IR transitions Kurucz predicts as significant that the lab does not see. Belmonte 2017 and Ruffoni 2014 still use Kurucz branching fractions to judge completeness. |
| Raassen & Uylings 1998 (Fe II) | Semi-empirical orthogonal operators: eigenvectors fitted to observed levels, MCDF transition integrals, and a core-polarization correction "generally yielding a reduction of 5-10%" | Good agreement with the then-recent experiments; Fuhr & Wiese 2006 compare it throughout. NIST ASD uses it for 17 Fe II lines (Den Hartog 2019). |
| Donnelly & Hibbert 2001, Pickering et al. (Fe II) | CIV3 configuration interaction (ab initio-like, with fine-tuning) | Fuhr & Wiese 2006: "very good" for a6D–z6D°, "only fair-to-good" for a6D–z6F° and a6D–z6P°. NIST rates them C+. |
| Hannaford 1992 (Fe II) | Experimental lifetimes vs Kurucz | Kurucz's Fe II theoretical lifetimes are about 10% shorter than measured; a −0.05 dex scale was needed. |
| Fuhr & Wiese 2006 (NIST critical compilation) | — | Semi-empirical calculations "often contain large disagreements with the experimental data … impossible to estimate their uncertainties". NIST's Fe I tables are experimental only. |
| Heiter et al. 2021 (Gaia-ESO atomic data) | — | Priority order: lab, then advanced QM (Opacity Project, MCHF), then Kurucz. Fe has no MCHF. |

**What is NOT in the literature:** a fully ab initio MCDHF/RCI Fe I calculation that reaches lab accuracy. Neither the folder nor the web search finds one. Ab initio Fe work is limited to:
- Fe II collision calculations (Tayal & Zatsarinny 2018, B-spline R-matrix, 340 levels);
- higher ions (Fe IV MCDHF).

The O approach of Li et al. 2023 has never been done for neutral iron. Our model is therefore a genuine test rather than a reproduction, and the lab set will measure it.

**Lessons for the method**
1. **Core polarization (3p) matters for 3d transitions.** Raassen & Uylings' 5–10% reduction and Hannaford's 10% Kurucz lifetime offset both say so. A valence-only model will probably come out too strong by about 0.04 dex.
2. **Level mixing decides the weak and spin-changing lines.** Kurucz gets those wrong because his fitted eigenvectors are wrong there. An ab initio model is only better if its energies separate the near-degenerate levels correctly. The usual fix is a fine-tuned RCI (diagonal shifts to the observed energies). This should be a separately labelled variant, never mixed with the ab initio result.

## Sizing (`scripts/rya1436_fe_sizing_v1.py` → `data/audit/rya1436/fe_sizing_v1/fe_sizing_v1.json`)

**Counter:** `scripts/rya1436_csf_count.py` is a pure-Python jj-CSF counter. On Sirius it matched `rcsfgenerate` exactly, J by J, in three cases:
- Fe I even, SD into n5: 2,655 to 11,160 CSFs per block;
- Fe I odd, S;
- O I even, SD n4.

**Setup:**
- **References:** Fe I even 3d⁶4s² / 3d⁷4s / 3d⁸, odd 3d⁶4s4p / 3d⁷4p. Fe II even 3d⁶4s / 3d⁷ / 3d⁵4s², odd 3d⁶4p / 3d⁵4s4p.
- **Blocks:** Fe I J 0–7; Fe II J ½–11/2.
- **Counts:** before rcsfinteract, which kept 57–82% for O.
- **Cost floor:** extrapolated from our O RCI (t ∝ N^2.2). Fe matrix elements cost more, so the real cost will be higher.

| Model | Fe I odd: largest block | Fe I odd: all blocks, floor | Fe II odd: largest block |
|---|---|---|---|
| SD valence → n5 {5s,5p,5d,4f} | 46k | 1.2 h | 34k |
| SD valence → n5 + 5f, 5g | 110k | 8.6 h | 82k |
| **SD valence → n6 {6s,6p,6d,5f,5g}** | **179k** | **24 h** | 133k |
| **SD valence + one 3p hole → n5** | **309k** | **78 h** | 297k |
| SD valence + one 3s/3p hole → n5 | 755k | 560 h | 852k |
| SD valence + one 3p hole → n6 | 1.19M | 1,600 h | 1.15M |

Even parity is 4–5× smaller throughout. Reference for scale: the O v91c largest block was 256k CSFs, and its even CI took 21.4 h.

**Reading:**
- Valence correlation to n6 is the same scale as v91c.
- Core-valence through 3p is feasible only at n5, at about 3+ days for the odd parity.
- Anything with 3s holes, or 3p at n6, is out of reach on Sirius.
- Fe II costs about the same as Fe I.

## Recommended plan (needs Ryan's go before each Sirius run)

1. **Fe I first.** It has the 493 lab gf, the lifetimes, the Kurucz calibration to beat and the solar lines. Fe II costs the same and has far less lab data.
2. **s0:** MCDHF-EOL spectroscopic orbitals for the lab-line terms (3d, 4s, 4p, plus 5s/4d/5p for the higher levels). This is small and takes hours.
3. **Valence layers n5 → n6, then RCI** (largest block about 180k): around 1–2 days. Grade against all 493 lab gf and the lifetimes at each layer.
4. **Core-valence RCI with one 3p hole at n5** (largest block about 310k): around 3–5 days. Its job is the core-polarization correction; the lab set will say what it buys.
5. A **fine-tuned RCI variant**, kept separately labelled, for the near-degenerate (spin-changing) levels.
6. Then the same closing steps as O: solar test and a Theoretical Codex candidate fill (the IR gap: 271 of 345 Kurucz candidates lie beyond 1 µm, RYA-1354).
