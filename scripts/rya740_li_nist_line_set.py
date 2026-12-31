#!/usr/bin/env python3
"""RYA-740 -- every graded NIST Li I line becomes a measurable cell: the LI_NIST_ALL line set.

WHY. Li had one measured line (6707). Every other band was HELD on "canonical_gf holds no Li I
line in this window" (near-UV, NIR, H, K) or on an empty graded pool (6103, 8126: the graded
selector takes only lines that appear as FEATURES in the measured solar catalogue, so a line
too weak to be a feature can never be measured, and never be shown to be absent). A line that
was never put to the spectrum has not been shown undetectable; it has been assumed so
(feedback: an absence is a hypothesis). This script puts every graded NIST Li I transition the
ORCH can synthesise into a registered line set, so the set pools run on every holding that
covers them, and the detection gate (constraint_gate.detection_verdict, RYA-740) decides,
on the real pixels, detection or a 3-sigma upper limit.

SOURCE. data/linelists/primary_gf/nist_asd_Li_I_3000_25000.tsv (NIST ASD pull, RYA-1268).
Our solar VALD3 Extract Stellar deliveries carry ONLY the 6707 doublet for Li (every other
Li I line is under VALD's own central-depth cutoff for the Sun -- itself recorded as evidence),
so the transitions come from NIST, not VALD:
  * wavelength: the Ritz value from NIST's level energies (vacuum, 1e8/dE), converted to air
    (pipeline.wavelength_util.vac_to_air). The tabulated IR wavelengths are printed to
    0.1-1 A (12782.0, 17552.0, 18697.0), too coarse to centre a fit window.
  * J: lower from g_i; upper from A_ki = 6.670e15 g_i f_ik / (g_k lambda^2).
  * log gf, NIST accuracy grade -> sigma_dex = log10(1 + acc%/100).
  * damping: none in NIST -> radiative 0 (Turbospectrum default), Unsold vdW x 2.5
    (published_line_add.apply, the GESv6 factor). Adequate for lines predicted <= 0.1 mA.
One canonical row per synthesis cluster (components within gf_resolver.HFS_GAP), the
cluster's total gf, as published_line_add requires.

WHERE THE LINES GO.
  >= 9200 A   the IR/H/K synthesis lists (element_prepare.SYNTH_LISTS), ELEMENT-SCOPED
              (RYA-728) so no other element's cell identity moves; canonical rows appended.
  3780-9200   iSpec's GES list (outside the repo). Lines GES already carries (4602, 6103,
              6873, 8126, ...) join the set through their existing canonical rows; lines it
              lacks are reported, not silently skipped.
  < 3780      the near-UV list is a BUILD artifact (not in the repo): reported.
Clashes with another element's pool line are ACCEPTED and recorded: a Li line predicted at
<= 0.02 mA (data/audit/rya740/li_line_strengths.csv) cannot move another element's fit.

Usage:  python scripts/rya740_li_nist_line_set.py            # plan only
        python scripts/rya740_li_nist_line_set.py --write    # write lists, canonical, set

RYA-734: the Li-only body is now the generic `pipeline.nist_line_set` (one implementation for
every element; new lines go to element overlays). This wrapper keeps the RYA-740 entry point.
"""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))


def main() -> int:
    from pipeline.nist_line_set import build
    build("Li", "I", write="--write" in sys.argv)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
