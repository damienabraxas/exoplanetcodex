# `nlte_labels.tsv`: NLTE level labels for the GES v6 synthesis list

The GES list lives in the iSpec install, so its sidecar is committed here. Written by
`run_matrix._ensure_ges_labels` when GES labels fewer than half of an element's graded lines and
the element has no published feed. Only that element's cells read it, and it replaces that
element's own GES labels. See `pipeline/nlte_label_sidecar.py`.

Cr (RYA-728), measured: 0 of 27 graded Cr I and 1 of 8 graded Cr II had both levels labelled in
GES, and that one (4588.199) disagreed with VALD's terms. Sidecar: 27 of 27 and 8 of 8; Cr I 4310
of 8152 rows and Cr II 3197 of 6648 labelled, with 17 Cr II rows left unlabelled because the routes
named different levels. Routes: VALD line record, VALD level table, and RYA-818's term join. Energy
matching is never used (RYA-818: wrong level 18% of the time for Cr I, 35% for Cr II).

Mn (RYA-730), measured on 1,399 rows (every graded line and one in six of the rest): GES labels
both levels of about 2 in 3 graded lines, but 36 of the 211 rows both sources label name a different
level, and GES's choice contradicts the line's own J (5255.287 starts from J = 5.5 and is labelled
a4G2). So a label that cannot hold the line's J now also triggers a sidecar, for an element with no
published feed.
