"""RYA-1395 v95: size joint-parity correlation layers with their own labels (n = 7+) on the v94c s0 (Sirius).

Declared on RYA-1395 before launch (Ryan chose this route 12-09). CSF lists and cost ESTIMATES only: rcsfgenerate,
no solver. Nothing adopted.

With one orbital set the s0 spectroscopic union already holds ns/np up to 6, nd/nf up to 5, so Li's per-parity
layer rule would add almost no correlation orbitals. Here each correlation layer adds the next free orbital of every
l up to Li's l_max for that layer (n3: l<=2, n4: l<=3, n5: l<=4, n6: l<=5):
    L1 (as n3): 7s,7p,6d          -> active 7s,7p,6d,5f
    L2 (as n4): 8s,8p,7d,6f       -> active 8s,8p,7d,6f
    L3 (as n5): 9s,9p,8d,7f,5g    -> active 9s,9p,8d,7f,5g
    L4 (as n6): 10s,10p,9d,8f,6g,6h -> active 10s,10p,9d,8f,6g,6h
Per parity the list is Li's MCDHF scheme otherwise unchanged (the v53 MR, 1s/2s closed, SD from 2p + the outer
electron, v53 2J ranges). Both parities form one joint list (v93 showed rmcdhf takes it).
Reported per layer: CSFs per block and parity; sum over blocks of N^2 (the Hamiltonian scale); projected rmcdhf
seconds per iteration = v93's measured 6,456 s x (sum N^2 / v93 sum N^2) (ESTIMATE); against the separate v77/v78
lists at the matching layer.
"""
import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import platform
import shutil
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rya1354_mcdhf_eol as E  # noqa: E402
import rya1395_joint_parity_sizing_v93 as J  # noqa: E402

SCHEMA = 'rya1395.joint-layers-sizing-v95'
LAYERS = {'L1': ('7s,7p,6d,5f', 3), 'L2': ('8s,8p,7d,6f', 4), 'L3': ('9s,9p,8d,7f,5g', 5),
          'L4': ('10s,10p,9d,8f,6g,6h', 6)}
V93_S_PER_ITER = 6456


def stdin(parity, active):
    kept, omitted = E.references('mcdhf', parity, 6)
    if omitted:
        raise ValueError('MR incomplete')
    return '*\n0\n' + '\n'.join(kept) + '\n\n' + active + '\n' + E.TWOJ[parity] + '\n2\nn\n'


def n2(blocks):
    return sum(c * c for c in blocks.values())


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for k in ('grasp-bin', 'v77', 'v78', 'v93', 'out'):
        ap.add_argument(f'--{k}', type=Path, required=True)
    a = ap.parse_args()
    if platform.node().lower().split('.')[0] != 'sirius':
        raise RuntimeError('Atomic solvers belong on Sirius')
    for k, v in vars(a).items():
        setattr(a, k, v.resolve())
    a.out.mkdir(parents=True, exist_ok=False)
    for f in (__file__, E.__file__, J.__file__):
        shutil.copyfile(f, a.out / Path(f).name)
    v93 = json.loads((a.v93 / 'receipt.json').read_text())
    base = n2(v93['joint_list']['blocks'])
    sep = {**json.loads((a.v77 / 'receipt.json').read_text())['stages'],
           **json.loads((a.v78 / 'receipt.json').read_text())['stages']}
    receipt = dict(schema=SCHEMA, status='RUNNING', scientific_admission='HOLD', adoption_allowed=False,
                   declared='RYA-1395 (v95 declaration)', started_utc=datetime.now(timezone.utc).isoformat(),
                   calibration=dict(v93_sum_n2=base, v93_s_per_iteration=V93_S_PER_ITER, kind='ESTIMATE'), layers={})
    try:
        for name, (active, li_n) in LAYERS.items():
            rec = receipt['layers'][name] = dict(active=active, matches_li_layer=f'n{li_n}')
            joint = {}
            for parity in ('even', 'odd'):
                d = a.out / name / parity
                d.mkdir(parents=True)
                rec[f'rcsfgenerate_{parity}'] = E.timed(a.grasp_bin / 'rcsfgenerate', stdin(parity, active), d,
                                                        E.BUDGET_S['rcsfgenerate'], E.MEM_CAP_BYTES)
                blocks = dict(J.block_counts(J.split(d / 'rcsf.out')[1]))
                rec[parity] = dict(blocks=blocks, csfs=sum(blocks.values()))
                s = sep.get(f'n{li_n}_{parity}', {}).get('blocks')
                rec[parity]['separate_li_layer_csfs'] = sum(s.values()) if s else None
                joint.update(blocks)
                (d / 'rcsf.out').unlink()   # regenerable; counts kept
            rec['joint_csfs'] = sum(joint.values())
            rec['joint_sum_n2'] = n2(joint)
            rec['rmcdhf_s_per_iteration_estimate'] = round(V93_S_PER_ITER * rec['joint_sum_n2'] / base)
            rec['rmcdhf_h_at_39_iterations_estimate'] = round(rec['rmcdhf_s_per_iteration_estimate'] * 39 / 3600, 1)
            (a.out / 'receipt.json').write_text(json.dumps(receipt, indent=2) + '\n')
        receipt['status'] = 'SIZING_COMPLETED_REVIEW_REQUIRED'
    except Exception as exc:
        receipt.update(status='FAILED_RETAINED', error=f'{type(exc).__name__}: {exc}')
        raise
    finally:
        receipt['finished_utc'] = datetime.now(timezone.utc).isoformat()
        (a.out / 'receipt.json').write_text(json.dumps(receipt, indent=2) + '\n')


if __name__ == '__main__':
    main()
