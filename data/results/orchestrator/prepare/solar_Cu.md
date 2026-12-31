PREPARE solar Cu  -> NOT READY -- blocking: literature_sweep 2
  F literature: litscan yes; set bibliography keys ['grevesse2015_heavy', 'kurucz_online']
  F3 literature sweep: 14 ion x band recorded, 2 owed (owed cells are HELD until the search is recorded in the litscan)
      OWED Cu I H: lines but no graded gf: no measured diagnostic
      OWED Cu I K: lines but no graded gf: no measured diagnostic
  I line inventory (in list / set / reference / codex / ungraded / lab table):
      Cu I   H               12 /  12 /    0 /    0 /    12 /    0
      Cu I   J-edge           0 /   0 /    0 /    0 /     0 /    0
      Cu I   K                9 /   9 /    0 /    0 /     9 /    0
      Cu I   NIR              0 /   0 /    0 /    0 /     0 /    0
      Cu I   VIS            781 / 766 /    3 /   18 /   763 /    0
      Cu I   near-UV        188 / 184 /    0 /    4 /   184 /    0
      Cu I   red-optical    362 / 362 /    2 /    2 /   360 /    0
      Cu I   violet          21 /  19 /    0 /    2 /    19 /    0
      Cu II  H                0 /   0 /    0 /    0 /     0 /    0
      Cu II  J-edge           0 /   0 /    0 /    0 /     0 /    0
      Cu II  K                0 /   0 /    0 /    0 /     0 /    0
      Cu II  NIR            100 /   0 /    0 /  100 /     0 /    0
      Cu II  VIS           1136 / 1047 /    0 /   89 /  1047 /    0
      Cu II  near-UV         10 /   0 /    0 /   10 /     0 /    0
      Cu II  red-optical    650 / 624 /    0 /   26 /   624 /    0
      Cu II  violet           7 /   1 /    0 /    6 /     1 /    0
  A published sets: 3011 lines; adopt authors' gf on 0; sigma only 0; prior-adjudication conflicts 0; missing from canonical_gf: 0
  B gf source CU_NIST_ALL: 225 graded lines, NOT in gf_error_model (UNREVIEWED)
  B gf source NIST_ASD: 18 graded lines, classified
  B gf source AGSS21_Cu_KR1968: 3 graded lines, classified
  B gf source AGSS21_Cu_Bielski1975: 2 graded lines, NOT in gf_error_model (UNREVIEWED)
  B gf source NIST-C+ (recorded, not adopted: RYA-834): 1 graded lines, classified
  F2 literature need: 12 Cu I lines in the H band, none with a published gf uncertainty: no Codex/Deep pool until a lab or error-stated gf source is found (RYA-1237 register input) [solar_crires_plus_h_rya1094, solar_crires_plus_h_rya1232]
  F2 literature need: 9 Cu I lines in the K band, none with a published gf uncertainty: no Codex/Deep pool until a lab or error-stated gf source is found (RYA-1237 register input) [solar_crires_plus_k_rya1219]
  C saturated, not a solar-literature line (measured, reported, NOT culled): 25
      Cu I 4062.637: rew -4.208 depth 0.341
      Cu I 4248.956: rew -4.348 depth 0.618
      Cu I 4530.78: rew -4.213 depth 0.687
      Cu I 4539.708: rew -4.792 depth 0.321
      Cu I 5153.231: rew -4.656 depth 0.425
      Cu I 5782.122: rew -4.73 depth 0.429
      Cu I 3194.094: rew -3.931 depth 0.728
      Cu I 3247.537: rew -3.847 depth 0.971
      Cu I 3273.954: rew -4.006 depth 0.963
      Cu I 3337.842: rew -4.044 depth 0.867
      Cu II 3290.417: rew -4.194 depth 0.304
      Cu II 3301.228: rew -4.432 depth 0.771
      Cu II 3338.647: rew -4.09 depth 0.817
      Cu II 3370.453: rew -3.974 depth 0.873
      Cu II 3374.951: rew -4.13 depth 0.504
      Cu II 3380.711: rew -3.803 depth 0.81
      Cu II 3903.176: rew -3.94 depth 0.707
      Cu II 3920.656: rew -3.925 depth 0.701
      Cu II 4227.94: rew -4.233 depth 0.581
      Cu II 4555.919: rew -4.301 depth 0.74
      Cu II 4681.993: rew -4.407 depth 0.483
      Cu II 4918.378: rew -4.361 depth 0.636
      Cu II 4985.505: rew -4.332 depth 0.637
      Cu II 5067.094: rew -4.669 depth 0.413
      Cu II 5183.366: rew -3.939 depth 0.663
  D NLTE: 243 graded line(s) not in data/nlte_grids/Cu_Caliskan2024_PySME.csv -> on Sirius: scripts/extend_nlte_grid.py --element Cu --write
  E holdings: 21 windows; 0 not serving / frame off rest
