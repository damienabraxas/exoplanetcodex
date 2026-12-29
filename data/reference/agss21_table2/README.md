# Asplund, Amarsi & Grevesse 2021 — Table 2, photospheric column

Source: Asplund M., Amarsi A. M., Grevesse N. 2021, A&A 653, A141, Table 2
("Present-day solar photospheric abundances"), local copy
`Reference documents/aa40445-21.pdf`, page 5. Transcribed from the PDF text layer
(RYA-734, 2026-12-28); C, N, O checked against the abstract's prose
(8.46 ± 0.04, 7.83 ± 0.07, 8.69 ± 0.04).

Columns: `Z, element, A_photosphere, sigma_dex`. Elements whose recommended value
is not photospheric (He helioseismology, noble gases solar wind, meteoritic-only
rows) keep the Table 2 photosphere entry where one is printed; meteorite-only rows
are absent.

Used by `pipeline/blend_leg.py`: a blending element's abundance is offset by its
Table 2 sigma to price how well the blend in a line's window is known.

Note: `config/constants.SOLAR_ASPLUND2021` carries Li 1.05 and Na 6.24, which differ
from this table (0.96, 6.22). Not changed here.
