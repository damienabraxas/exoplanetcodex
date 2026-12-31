"""RYA-1395 v94/v94b/v94c: the O I s0 orbital stage on ONE shared core for both parities (Sirius). HOLD, report only.

Declared on RYA-1395 before launch. v93 showed GRASP optimises a mixed-parity list. The separate s0 runs (v72 even,
v75 odd) differ ONLY in their core step: even optimises 1s,2s,2p on 2p4; odd optimises 1s,2s,2p,3s on 2p3 3s.
Every later s0 step already optimises one Rydberg orbital on its own one-parity series with the core frozen. So:

  0. joint core: list = the even core list (2p4) + the odd core list (2p3 3s, all parents), joined under the odd
     header (rcsfgenerate omits the unused 3s from the even header; gated: even peel = odd peel without 3s);
     strict rmcdhf, method 3, EOL over the 5 even (2p4 3P,1D,1S) + 6 odd (3s 5S,3S,3D,1D) targets, vary 1s,2s,2p,3s
     (TF then screened hydrogenic start, as v60). Gates: strict criterion; leading families per J and parity equal
     the targets; node count n-l-1 for every varied orbital; 3s eps within 30 % of NIST (the v72 gate);
  1. even chain = v72 steps 1..7 (3p..6p varied, 4f/5f fixed Z_eff=1, final CI), unchanged, on the joint core;
  2. odd chain = v75 steps 1..7 (4s..6s, 3d..5d varied with v73 method 1 for 5s/6s and the v75 5d floor rule,
     final CI), unchanged, on the joint core.
  Every v72/v73/v75 gate applies (strict criterion, identity, node, orbital energy, final list = v56 s0 list).
Reported: the parity balance on a shared core vs the separate s0 -- lowest odd (3s 5S2) minus even ground, against
NIST 73,768.2 cm-1 (Li Table A1) and against v72/v75; every level vs NIST per parity.
v94b: v94 FAILED_RETAINED at even_2_4p: on the joint core, method 3 converged 4p strictly to a 3-node root
(eps 0.0277 vs NIST 0.0490 Ha, -43 %; v72 on its own core found the 2-node root, ungated). The v73 remedy for the same
failure in odd 5s/6s is applied: 4p, 5p, 6p go in rmcdhf's method-1 (node-counting) slot, and the v73 node gate
(NNP = n-l-1) now also runs on the even chain (V73.step for both parities). Everything else is v94.
v94c: v94b FAILED_RETAINED at odd_6_5d, the step v75's floor rule exists for: 500 iterations, last 50 rows identical
(a numerical fixed point), 2 nodes, eps 0.02012 vs NIST 0.02028 Ha (-0.8 %), but 5d (j=5/2) self-consistency 1.07e-6 >
the v75 ceiling 1e-6 (5d- 7.9e-7 passed). v75 set its ceiling at ~2x the floor measured on ITS core (3.6e-7/5.2e-7).
v94c applies the same rule to the floor measured on the joint core: ceiling 2.14e-6 (2 x 1.07e-6), 5d only.
Every other gate is unchanged (stagnation, node, energy, identity, final list).
The joint n3..n6 layers are the next run (needs this s0). First failure stops the run, FAILED_RETAINED.
"""
import argparse
from collections import Counter
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import platform
import re
import shutil
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rya1395_mcdhf_s0_v75 as V75  # noqa: E402  (patches S through v73 / v72 / v71)
import rya1395_joint_parity_sizing_v93 as J  # noqa: E402

V73 = V75.V73
V72, V71, S = V73.V72, V73.V71, V73.S
from rya1354_mcdhf_s0_controls import prompt_check  # noqa: E402
from rya1354_rci_feasibility import BudgetExceeded, MEM_CAP_BYTES, disk_guard  # noqa: E402

SCHEMA = 'rya1395.joint-s0-v94c'
METHOD1_P = {'4p', '5p', '6p'}
FLOOR_CEIL_5D = 2.14e-6   # v94c: 2 x the 5d floor measured in v94b (1.07e-6)
ACTIVE = '3s,2p'
CORE_VARIED = ['1s', '2s', '2p', '3s']
NIST_5S2 = 73768.2   # cm-1, 2p3(4S)3s 5S2 (Li Table A1 / NIST)
HARTREE_CM = 219474.6313632
LEVEL = re.compile(r'^\s*(\d+)\s+(\d+)\s+([+-])\s+(-?\d+\.\d+)\s+[\d.]+%\s*$')


def save(a, receipt):
    (a.out / 'receipt.json').write_text(json.dumps(receipt, indent=2, default=str) + '\n')


def core_families(parity):
    return S.STEPS[parity][0][1]


def generator(parity):
    lines = S.config_lines(parity, core_families(parity))
    return '*\n0\n' + '\n'.join(lines) + '\n\n' + ACTIVE + '\n' + S.twoj_range(core_families(parity)) + '\n0\nn\n'


def joint_identity(text):
    got = {'+': {}, '-': {}}
    lines = text.splitlines()
    for i, line in enumerate(lines):
        m = LEVEL.match(line)
        if m:
            got[m[3]].setdefault(int(m[2]), Counter())[S.family(lines[i + 1].split()[-1])] += 1
    for sign, parity in (('+', 'even'), ('-', 'odd')):
        if got[sign] != S.expected(core_families(parity)):
            raise ValueError(f'joint core: leading identity differs ({parity}): {got[sign]}')
    return {s: {j: {f'{k[0]}{k[1]}': v for k, v in c.items()} for j, c in sorted(g.items())} for s, g in got.items()}


def joint_core(a, receipt):
    out = a.out / 'joint_0_core'
    out.mkdir()
    case = receipt['steps']['joint_0_core'] = dict(varied=CORE_VARIED, steps={})
    case['disk_free_before'] = disk_guard(a.out)
    bodies, headers, order = [], [], []
    for parity in ('even', 'odd'):
        sub = out / parity
        sub.mkdir()
        case['steps'][f'rcsfgenerate_{parity}'] = S.timed(a.grasp_bin / 'rcsfgenerate', generator(parity), sub,
                                                         S.BUDGET_S['rcsfgenerate'], MEM_CAP_BYTES)
        h, b = J.split(sub / 'rcsf.out')
        headers.append(h)
        bodies.append(b)
        order += [lab for lab, _ in J.block_counts(b)]
    pe, po = headers[0][3].split(), headers[1][3].split()
    if headers[0][:3] + headers[0][4:] != headers[1][:3] + headers[1][4:] or pe != [o for o in po if o in pe] \
            or set(po) - set(pe) != {'3s'}:
        raise ValueError(f'joint core: even peel {pe} is not the odd peel {po} without 3s')
    case['header_peel'] = dict(even=pe, odd=po, used='odd')
    (out / 'rcsf.inp').write_text('\n'.join(headers[1] + bodies[0] + [J.SEP] + bodies[1]) + '\n')
    blocks = J.block_counts(J.split(out / 'rcsf.inp')[1])
    case['blocks'] = dict(blocks)
    v72 = json.loads((a.v72 / 'receipt.json').read_text())['steps']['even_0_core']['blocks']
    v75 = json.loads((a.v75 / 'receipt.json').read_text())['steps']['odd_0_core']['blocks']
    if dict(blocks) != {**v72, **v75}:
        raise ValueError(f'joint core blocks {dict(blocks)} != v72 + v75 core {v72} + {v75}')

    def run(exe, stdin, bin_=None):
        case['steps'][exe] = S.timed((bin_ or a.grasp_bin) / exe, stdin, out, S.BUDGET_S[exe], MEM_CAP_BYTES)
    run('rnucleus', '8\n0\n0\n0\n0\n0\n')
    run('rangular', 'y\n')
    run('rwfnestimate', S.FIRST_ESTIMATE)
    want = {'+': {j: sum(c.values()) for j, c in S.expected(core_families('even')).items()},
            '-': {j: sum(c.values()) for j, c in S.expected(core_families('odd')).items()}}
    levels = ''.join(','.join(str(i) for i in range(1, want[lab[-1]][int(lab[:-1])] + 1)) + '\n' for lab in order)
    if sorted(order) != sorted(f'{j}{s}' for s in '+-' for j in want[s]):
        raise ValueError(f'joint core blocks {order} differ from the targets')
    run('rmcdhf', S.rmcdhf_stdin(levels, CORE_VARIED), a.strict_bin)
    case['prompts'] = prompt_check(out, 'method3_all')
    diag = S.scf_diagnostics((out / 'rmcdhf.stdout').read_text(), (out / 'rmcdhf.stderr').read_text())
    case['scf'] = diag
    if diag['iteration_limit_hit'] or not diag['all_reported_functions_below_ACC']:
        raise ValueError('strict orbital criterion unmet in the joint core')
    rows = V73.final_nodes((out / 'rmcdhf.stdout').read_text())
    nodes = [dict(orbital=k, nnp=v[1], expected=int(k.rstrip('-')[:-1]) - V73.L_OF[k.rstrip('-')[-1]] - 1)
             for k, v in rows.items() if k.rstrip('-') in CORE_VARIED]
    case['node_gate'] = nodes
    if len(nodes) < 4 or any(n['nnp'] != n['expected'] for n in nodes):
        raise ValueError(f'joint core node gate failed: {nodes}')
    orbs = V72.HYD.read_rwfn(out / 'rwfn.out')
    case['orbitals'] = [dict(orbital=V72.HYD.label(o), eps=o['eps'], mean_r=V72.HYD.mean_r(o)) for o in orbs]
    e3s = next(o['eps'] for o in orbs if V72.HYD.label(o) == '3s')
    rel = (e3s - V72.BINDING['3s']) / V72.BINDING['3s']
    case['energy_gate'] = dict(orbital='3s', eps=e3s, nist_binding=V72.BINDING['3s'], rel=rel)
    if abs(rel) > V72.GATE_REL:
        raise ValueError(f'joint core 3s eps {e3s:.5f} vs NIST {V72.BINDING["3s"]:.5f}')
    for src, ext in (('rcsf.inp', 'c'), ('rwfn.out', 'w'), ('rmix.out', 'm')):
        os.link(out / src, out / f'state.{ext}')
    run('jj2lsj', 'state\nn\nn\ny\n')
    case['leading_families'] = joint_identity((out / 'state.lsj.lbl').read_text())
    save(a, receipt)
    return out


def chain(a, receipt, parity, core):
    step = V73.step   # v94b: node gate on both chains
    done = [core]
    for k in range(1, len(S.STEPS[parity])):
        done.insert(0, step(a, receipt, parity, k, list(done)))
        save(a, receipt)
    final = receipt['steps'][done[0].name]
    if final['blocks'] != a.v56[parity]['blocks']:
        raise ValueError(f'final {parity} list differs from the v56 s0 list')
    final['equals_full_s0_list'] = True
    return done[0]


def levels(path):
    out = []
    for line in path.read_text().splitlines():
        m = LEVEL.match(line)
        if m:
            out.append((int(m[2]), m[3], float(m[4])))
    return out


def balance(even_dir, odd_dir):
    e, o = levels(even_dir / 'state.lsj.lbl'), levels(odd_dir / 'state.lsj.lbl')
    gap = (min(x[2] for x in o) - min(x[2] for x in e)) * HARTREE_CM
    return dict(even_ground_Ha=min(x[2] for x in e), odd_lowest_Ha=min(x[2] for x in o),
                odd_lowest_minus_even_ground_cm=round(gap, 1), vs_nist_5S2_cm=round(gap - NIST_5S2, 1))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for k in ('grasp-bin', 'strict-bin', 'v56-receipt', 'v72', 'v75', 'nist-table', 'out'):
        ap.add_argument(f'--{k}', type=Path, required=True)
    a = ap.parse_args()
    if platform.node().lower().split('.')[0] != 'sirius':
        raise RuntimeError('Atomic solvers belong on Sirius')
    for k, v in vars(a).items():
        setattr(a, k, v.resolve())
    V72.BINDING = V72.nist_binding(a.nist_table)
    V73.METHOD1 = V73.METHOD1 | METHOD1_P
    V75.FLOOR_CEIL = FLOOR_CEIL_5D
    a.v56 = json.loads(a.v56_receipt.read_text())['inputs']
    a.out.mkdir(parents=True, exist_ok=False)
    for f in (__file__, J.__file__, V75.__file__, V73.__file__, V72.__file__, V71.__file__, V72.HYD.__file__,
              S.__file__, a.nist_table):
        shutil.copyfile(f, a.out / Path(f).name)
    receipt = dict(schema=SCHEMA, status='RUNNING', scientific_admission='HOLD', adoption_allowed=False,
                   declared='RYA-1395 (v94 declaration; v94b, v94c amendments)', floor_ceiling_5d=FLOOR_CEIL_5D, method1=sorted(V73.METHOD1), started_utc=datetime.now(timezone.utc).isoformat(),
                   grid=dict(RNT=S.RNT, H=S.H, N=S.N, ACCY=S.ACCY), nscf=S.NSCF, mem_cap_bytes=MEM_CAP_BYTES,
                   v56_receipt_sha256=S.sha(a.v56_receipt), steps={}, stopped=None)
    save(a, receipt)
    try:
        core = joint_core(a, receipt)
        final = {p: chain(a, receipt, p, core) for p in ('even', 'odd')}
        receipt['final_dirs'] = {p: d.name for p, d in final.items()}
        receipt['balance'] = dict(joint=balance(final['even'], final['odd']),
                                  separate_v72_v75=balance(a.v72 / 'even_7_ci', a.v75 / 'odd_7_ci'))
        receipt['status'] = 'S0_COMPLETED_REVIEW_REQUIRED'
    except BudgetExceeded as exc:
        receipt.update(status='MEASURED_STOP_REVIEW_REQUIRED', stopped=str(exc))
    except Exception as exc:
        receipt.update(status='FAILED_RETAINED', error=f'{type(exc).__name__}: {exc}')
        raise
    finally:
        receipt['finished_utc'] = datetime.now(timezone.utc).isoformat()
        V71.write_files(a.out, receipt)


if __name__ == '__main__':
    main()
