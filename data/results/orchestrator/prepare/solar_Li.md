PREPARE solar Li  -> READY to measure
  F literature: litscan yes; set bibliography keys ['kurucz_online', 'wang2021_li']
  F3 literature sweep: 8 ion x band recorded, 0 owed (owed cells are HELD until the search is recorded in the litscan)
  I line inventory (in list / set / reference / codex / ungraded / lab table):
      Li I   H                1 /   0 /    0 /    1 /     0 /    0
      Li I   J-edge           0 /   0 /    0 /    0 /     0 /    0
      Li I   K                7 /   0 /    0 /    7 /     0 /    0
      Li I   NIR             13 /   0 /    0 /   13 /     0 /    0
      Li I   VIS             16 /   5 /    0 /   13 /     3 /    0
      Li I   near-UV          4 /   0 /    0 /    4 /     0 /    0
      Li I   red-optical      9 /   6 /    0 /    3 /     6 /    0
      Li I   violet           5 /   0 /    0 /    5 /     0 /    0
  A published sets: 12 lines; adopt authors' gf on 0; sigma only 0; prior-adjudication conflicts 1; missing from canonical_gf: 0
      CONFLICT LI_AGSS21 Li I 6707.91: canonical 0.174 (isotope_cluster_rya740) vs authors -0.303 (d -0.477) -- prior adjudication kept; review item, not blocking
  B gf source NIST_ASD: 29 graded lines, classified
  B gf source LI_NIST_ALL: 12 graded lines, NOT in gf_error_model (UNREVIEWED)
  C saturated, not a solar-literature line (measured, reported, NOT culled): 8
      Li I 4602.8699: rew -4.488 depth 0.629
      Li I 3232.657: rew -3.996 depth 0.432
      Li I 3671.718: rew -4.332 depth 0.645
      Li I 3720.923: rew -3.974 depth 0.458
      Li I 3746.613: rew -3.968 depth 0.588
      Li I 3795.057: rew -3.886 depth 0.924
      Li I 3835.622: rew -3.93 depth 0.603
      Li I 4132.594: rew -4.094 depth 0.523
  D NLTE: 35 graded line(s) not in data/nlte_grids/Li_Amarsi2020_PySME.csv -> on Sirius: scripts/extend_nlte_grid.py --element Li --write
  E holdings: 21 windows; 0 not serving / frame off rest
