"""RYA-1395 v97: the v77/v78 correlation layers (n3..n6, separate per parity, Li's scheme) on the v94c shared-core s0.

Declared on RYA-1395 before launch. The v96 balance audit found the even/odd offset at s0 is a CORE effect: our
sequential s0 optimised the even core on 2p4 alone, so every even 2p3 nl level sat on a core built for 2p4
(offset mean d(odd) - mean d(even 2p3 nl) = -20,707 cm-1). On the v94c shared core (2p4 + 2p3 3s targets) the offset
is +226 cm-1. The separate layers keep 1s,2s,2p frozen, so they inherit whichever core s0 gives them; the separate
MCDHF stayed at -14.5k..-18.0k through n3..n6.

This run is v77 UNCHANGED (scheme, grid, strict criterion, method 3, floor rule, identity gate, E1 + Li report per
layer) with: s0 = v94c even_7_ci / odd_7_ci, and the v78 rmcdhf budget (72 h per parity per layer; v77's 24 h
stopped n6 even). One niced process; first failure stops, FAILED_RETAINED; a budget stop is MEASURED.
Reported after the run by the v96 audit on these stages: the parity offset per layer vs v77/v78.
"""
from pathlib import Path
import shutil
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rya1395_mcdhf_layers_v77 as V77  # noqa: E402

V77.SCHEMA = 'rya1395.layers-on-joint-core-v97'
V77.E.BUDGET_S = dict(V77.E.BUDGET_S, rmcdhf=72 * 3600)

if __name__ == '__main__':
    out = Path(sys.argv[sys.argv.index('--out') + 1]).resolve()
    try:
        V77.main()
    finally:
        if out.is_dir():
            shutil.copyfile(__file__, out / Path(__file__).name)
