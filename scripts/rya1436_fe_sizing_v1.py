"""RYA-1436 v1: size candidate GRASP correlation models for Fe I and Fe II (CSF counts only, Mac).

Counts come from rya1436_csf_count (validated per J against rcsfgenerate on Sirius: Fe I even SD,
Fe I odd S, O I even SD, all exact). rcsfinteract is not applied, so these are upper bounds; the O work
measured it keeping 57-82%. Cost is extrapolated from our own O RCI timings (v52: rci time ~ N^2.2,
87.7k CSFs -> 4,165 s; v91c: largest block 255,606 CSFs, the even CI 21.4 h). Fe has 26 electrons and
open 3d shells, so its matrix elements cost more than O's; the extrapolation is a floor, not an estimate.

References (multireference, MR) cover the levels of the lab lines:
  Fe I  even 3d6 4s2, 3d7 4s, 3d8         | odd 3d6 4s 4p, 3d7 4p
  Fe II even 3d6 4s, 3d7, 3d5 4s2          | odd 3d6 4p, 3d5 4s 4p
"""
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rya1436_csf_count as C

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'data/audit/rya1436/fe_sizing_v1'
AR = '1s2.2s2.2p6.3s2.3p6'
CORE_ALL = {'1s', '2s', '2p', '3s', '3p'}
CORE_NO3P = {'1s', '2s', '2p', '3s'}
CORE_NO3S3P = {'1s', '2s', '2p'}
REFS = {
    ('Fe I', 'even'): ['3d6.4s2', '3d7.4s1', '3d8'],
    ('Fe I', 'odd'): ['3d6.4s1.4p1', '3d7.4p1'],
    ('Fe II', 'even'): ['3d6.4s1', '3d7', '3d5.4s2'],
    ('Fe II', 'odd'): ['3d6.4p1', '3d5.4s1.4p1'],
}
# 2J of the blocks the lab lines need: Fe I J 0-7, Fe II J 1/2-11/2
TWOJ = {'Fe I': (0, 14), 'Fe II': (1, 11)}
SCHEMES = [
    # name, nmax s,p,d,f,g, nexc, core, max_holes
    ('MR only', None, 0, CORE_ALL, None),
    ('SD valence -> n5 {5s,5p,5d,4f}', [5, 5, 5, 4], 2, CORE_ALL, None),
    ('SD valence -> n5 {5s,5p,5d,5f,5g}', [5, 5, 5, 5, 5], 2, CORE_ALL, None),
    ('SD valence -> n6 {6s,6p,6d,5f,5g}', [6, 6, 6, 5, 5], 2, CORE_ALL, None),
    ('SD valence + 1 hole in 3p -> n5 {5s,5p,5d,4f}', [5, 5, 5, 4], 2, CORE_NO3P, {'3p': 1}),
    ('SD valence + 1 hole in 3s3p -> n5 {5s,5p,5d,4f}', [5, 5, 5, 4], 2, CORE_NO3S3P, {'3p': 1, '3s': 1}),
    ('SD valence + 1 hole in 3p -> n6 {6s,6p,6d,5f,5g}', [6, 6, 6, 5, 5], 2, CORE_NO3P, {'3p': 1}),
]
T_REF_N, T_REF_S, EXP = 87_723, 4165.0, 2.2


def hours(n):
    return T_REF_S * (n / T_REF_N) ** EXP / 3600


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    closed = C.parse_conf(AR)
    for name, nmax, nexc, core, holes in SCHEMES:
        for (ion, par), refs in REFS.items():
            R = [{**closed, **C.parse_conf(r)} for r in refs]
            t0 = time.time()
            if nmax is None:
                act = sorted({o for r in R for o in r})
                per = C.count(R, CORE_ALL, act, 0, TWOJ[ion])
                nconf = len(R)
            else:
                act = C.active_set(nmax)
                per = C.count(R, core, act, nexc, TWOJ[ion], holes)
                nconf = len(C.expand(R, core, act, nexc, holes))
            big = max(per.values())
            rows.append(dict(scheme=name, ion=ion, parity=par, refs='+'.join(refs), n_configs=nconf,
                             csfs_total=sum(per.values()), largest_block=big,
                             largest_block_J=[k / 2 for k, v in per.items() if v == big][0],
                             blocks={f'{k / 2:g}': v for k, v in per.items()},
                             rci_hours_largest_block_floor=round(hours(big), 1),
                             rci_hours_all_blocks_floor=round(sum(hours(v) for v in per.values()), 1),
                             count_seconds=round(time.time() - t0, 1)))
            r = rows[-1]
            print(f"{name:48s} {ion:5s} {par:4s} configs {nconf:6d}  CSFs {r['csfs_total']:>10,d}  "
                  f"largest {big:>9,d} (J={r['largest_block_J']:g})  floor {r['rci_hours_all_blocks_floor']:>9.1f} h",
                  flush=True)
    (OUT / 'fe_sizing_v1.json').write_text(json.dumps(dict(
        schema='rya1436.fe-sizing-v1', status='SIZING_ONLY', rcsfinteract_applied=False,
        cost_model=dict(basis='O RCI timings (RYA-1354 v52, RYA-1395 v91c)', t_ref_csfs=T_REF_N, t_ref_s=T_REF_S,
                        exponent=EXP, note='floor for Fe: more electrons and open 3d per matrix element'),
        validation='rya1436_csf_count matches rcsfgenerate per J (Fe I even SD n5, Fe I odd S n5, O I even SD n4)',
        rows=rows), indent=1) + '\n')
    return 0


if __name__ == '__main__':
    sys.exit(main())
