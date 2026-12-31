"""RYA-1395 v98: the v91c n6 RCI, UNCHANGED, on the v97 (shared-core) n6 MCDHF orbitals.

Declared on RYA-1395 before launch (Ryan, 12-14: "continue to next run"). v97 reran the v77/v78 layers on the v94c
shared-core s0: the parity offset at n6 is -5,863 cm-1 (v78 -18,023), but its native n6 E1 is +2..+7 dex off Li,
the known rbiotransform failure (f multiplier 2.9e5, d 74), because v97 ran without the v89 f + d relabel.

This run is v91c UNCHANGED (scheme, v89 'fd' relabel, rcsfinteract DC against the relabelled MR, Breit static limit
+ VP + SE n<=2, no rangular, gate (0) byte-identical v86 odd rci rerun, gates (a)-(e), E1 + Li report). The v91c
argument --v78 (the n6 MCDHF orbital source) is given the v97 run instead; v97's lists and MR are v78's by
construction, so the v90 list gate (a) applies as is. The v89 'fd' order is perm.py's best d order for the v97
orbitals (multiplier 5.6) and puts f at <= 2.2; the s block stays at 19.8 unrelabelled (v78 8.0, n5 d 28 was clean).
Reported after the run: the v96 balance audit on the RCI levels; E1 by class vs Li, v91c and v86.
"""
from pathlib import Path
import json
import shutil
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rya1395_rci_n6_v91 as V91  # noqa: E402

V91.SCHEMA = 'rya1395.rci-n6-on-joint-core-v98'
# v86 rci.res was deleted on 12-02 (regenerable); these are the sizes the v91c receipt measured from it.
V91.V86_RCI_RES_GB = {'even': 5.43, 'odd': 1.79}
_save = V91.V.save


def _arg(name):
    return Path(sys.argv[sys.argv.index(name) + 1]).resolve()


def save(a, receipt):
    receipt['declared'] = 'RYA-1395 (v98 declaration)'
    receipt['orbitals_from'] = str(a.v78)
    _save(a, receipt)


if __name__ == '__main__':
    src = _arg('--v78')
    status = json.loads((src / 'receipt.json').read_text())['status']
    if status != 'LAYERS_COMPLETED_REVIEW_REQUIRED' or not (src / 'n6_even').is_dir():
        raise ValueError(f'{src}: the v97 layers are not complete ({status})')
    V91.V.save = save
    out = _arg('--out')
    try:
        V91.main()
    finally:
        if out.is_dir():
            shutil.copyfile(__file__, out / Path(__file__).name)
