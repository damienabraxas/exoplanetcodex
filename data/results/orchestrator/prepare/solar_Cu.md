PREPARE solar Cu  -> NOT READY -- blocking: literature_sweep 3
  F literature: litscan yes; set bibliography keys ['grevesse2015_heavy', 'kurucz_online']
  F3 literature sweep: 4 ion x band recorded, 3 owed (owed cells are HELD until the search is recorded in the litscan)
      OWED Cu I H: lines but no graded gf: no measured diagnostic
      OWED Cu I K: lines but no graded gf: no measured diagnostic
      OWED Cu I red-optical: lines but no graded gf: no measured diagnostic
  I line inventory (in list / set / reference / codex / ungraded / lab table):
      Cu I   H               12 /  12 /    0 /    0 /    12 /    0
      Cu I   J-edge           0 /   0 /    0 /    0 /     0 /    0
      Cu I   K                9 /   9 /    0 /    0 /     9 /    0
      Cu I   NIR              0 /   0 /    0 /    0 /     0 /    0
      Cu I   VIS            781 / 771 /    0 /   13 /   768 /    0
      Cu I   near-UV        188 / 184 /    0 /    4 /   184 /    0
      Cu I   red-optical    362 / 364 /    0 /    0 /   362 /    0
  A published sets: 3018 lines; adopt authors' gf on 0; sigma only 0; prior-adjudication conflicts 3; missing from canonical_gf: 0
      CONFLICT CU_AGSS21 Cu I 5105.541: canonical -1.542 (adjudicated_kr1968_rya466) vs authors -1.516 (d +0.026) -- prior adjudication kept; review item, not blocking
      CONFLICT CU_AGSS21 Cu I 5218.201: canonical 0.364 (adjudicated_kr1968_rya466) vs authors 0.264 (d -0.100) -- prior adjudication kept; review item, not blocking
      CONFLICT CU_AGSS21 Cu I 5220.07: canonical -0.59 (adjudicated_kr1968_rya466) vs authors -0.616 (d -0.026) -- prior adjudication kept; review item, not blocking
  B gf source NIST_ASD: 17 graded lines, classified
  F2 literature need: 362 Cu I lines in the red-optical band, none with a published gf uncertainty: no Codex/Deep pool until a lab or error-stated gf source is found (RYA-1237 register input) [solar_iag, solar_kpno_kurucz2005_corrected, solar_kpno_molecfit_corrected]
  F2 literature need: 12 Cu I lines in the H band, none with a published gf uncertainty: no Codex/Deep pool until a lab or error-stated gf source is found (RYA-1237 register input) [solar_crires_plus_h_rya1094, solar_crires_plus_h_rya1232]
  F2 literature need: 9 Cu I lines in the K band, none with a published gf uncertainty: no Codex/Deep pool until a lab or error-stated gf source is found (RYA-1237 register input) [solar_crires_plus_k_rya1219]
  C saturated, not a solar-literature line (measured, reported, NOT culled): 9
      Cu I 4062.637: rew -4.208 depth 0.341
      Cu I 4248.956: rew -4.348 depth 0.618
      Cu I 4530.78: rew -4.213 depth 0.687
      Cu I 4539.708: rew -4.792 depth 0.321
      Cu I 5153.231: rew -4.656 depth 0.425
      Cu I 3194.094: rew -3.931 depth 0.728
      Cu I 3247.537: rew -3.847 depth 0.971
      Cu I 3273.954: rew -4.006 depth 0.963
      Cu I 3337.842: rew -4.044 depth 0.867
  D NLTE: 17 graded line(s) not in data/nlte_grids/Cu_Caliskan2024_PySME.csv -> on Sirius: scripts/extend_nlte_grid.py --element Cu --write
  E holdings: 18 windows; 0 not serving / frame off rest
