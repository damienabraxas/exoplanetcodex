"""RYA-1395 v93: sizing for ONE n6 orbital set optimised on both parities together (Sirius). HOLD, report only.

Declared on RYA-1395 before launch. Why: with separate even/odd orbitals the n6 model puts the even parity
~14,300 cm-1 high relative to the odd (v91c), and the imbalance is already in the MCDHF orbitals, not the RCI lists
(3s 5S2 excitation vs NIST 73,768 cm-1: v77 n5 MCDHF -5,865, v78 n6 MCDHF -8,031). A joint set removes the
parity-dependent orbitals, the biorthogonal transformation and the fd relabel workaround. Before a multi-day
joint ladder we measure what it costs. Nothing here is adopted.

Steps (one niced process, codex-data disk):
  1. joint list = v78 n6_even rcsf.inp + ' *' + v78 n6_odd rcsf.inp body (identical peel headers, gated);
     per-block CSF counts must equal v78's (gate);
  2. rnucleus (the v78 isodata, gated identical in both parities);
  3. rangular on the joint list at the 12 GiB address-space cap. Stopping at the cap is a MEASURED outcome
     (the answer would be: the memory-light rmcdhf_mem route), not a failure;
  4. strict rmcdhf, NSCF = 2, EOL over all 81 targets (45 even + 36 odd, standard weights), starting from the
     v78 n6_even orbitals, varying the union of the n6 layer orbitals (6s,6p,6d,6f,6g,6h). The iteration-limit
     stop is EXPECTED here (sizing) and recorded; any other refusal is FAILED_RETAINED;
  5. the angular files are deleted (regenerable; names and bytes kept in the receipt).
Reported: rangular wall/RSS/angular bytes; rmcdhf wall per iteration and RSS; that rmcdhf accepted mixed-parity
blocks; projection of a joint n6 optimisation (iterations as v78) vs the separate runs.
"""
import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import platform
import re
import shutil
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rya1354_mcdhf_eol as E  # noqa: E402
import rya1354_mcdhf_s0_sequential as S  # noqa: E402
from rya1354_rci_feasibility import BudgetExceeded, MEM_CAP_BYTES, dir_bytes, parse_time  # noqa: E402

SCHEMA = 'rya1395.joint-parity-sizing-v93'
NSCF = 2
BUDGET = {'rnucleus': 600, 'rangular': 4 * 3600, 'rmcdhf': 12 * 3600}
VARIED = '6s*,6p*,6d*,6f*,6g*,6h*'
LIMIT = "rc=0 ['MAXIMUM ITERATIONS IN SCF EXCEEDED']"
SEP = ' *'


def save(a, receipt):
    (a.out / 'receipt.json').write_text(json.dumps(receipt, indent=2, default=str) + '\n')


def split(path):
    lines = path.read_text().splitlines()
    return lines[:5], lines[5:]


def block_counts(body):
    """CSFs per block (3 lines each) and the block label (J+parity) of each block, in file order."""
    out, n, lab = [], 0, None
    for i, line in enumerate(body):
        if line.strip() == '*':
            out.append((lab, n))
            n, lab = 0, None
            continue
        n += 1
        if n % 3 == 0 and lab is None:
            lab = line.split()[-1]
    out.append((lab, n))
    if any(c % 3 for _, c in out):
        raise ValueError('incomplete CSF records')
    return [(lab, c // 3) for lab, c in out]


def merge(a, receipt):
    he, be = split(a.v78 / 'n6_even' / 'rcsf.inp')
    ho, bo = split(a.v78 / 'n6_odd' / 'rcsf.inp')
    if he != ho:
        raise ValueError('gate 1: even and odd n6 lists have different headers')
    if be[-1].strip() == '*' or bo[-1].strip() == '*':
        raise ValueError('gate 1: a list ends with a block separator')
    (a.out / 'rcsf.inp').write_text('\n'.join(he + be + [SEP] + bo) + '\n')
    got = block_counts(split(a.out / 'rcsf.inp')[1])
    v78 = json.loads((a.v78 / 'receipt.json').read_text())['stages']
    want = list(v78['n6_even']['blocks'].items()) + list(v78['n6_odd']['blocks'].items())
    if got != want:
        raise ValueError(f'gate 1: joint blocks {got} != v78 {want}')
    receipt['joint_list'] = dict(blocks=dict(got), csfs=sum(c for _, c in got), sha256=E.sha(a.out / 'rcsf.inp'),
                                 even_sha256=E.sha(a.v78 / 'n6_even' / 'rcsf.inp'),
                                 odd_sha256=E.sha(a.v78 / 'n6_odd' / 'rcsf.inp'))
    return [lab for lab, _ in got]


def levels(order):
    """One line per block, in file order: the targeted roots of that J and parity."""
    want = {'+': E.roots('even'), '-': E.roots('odd')}
    lines = []
    for lab in order:
        j, p = int(lab[:-1]), lab[-1]
        lines.append(','.join(str(i) for i in range(1, want[p][j] + 1)))
    if sorted(order) != sorted(f'{j}{p}' for p in '+-' for j in want[p]):
        raise ValueError(f'blocks {order} differ from the targets')
    return '\n'.join(lines) + '\n'


def rmcdhf_stdin(lv):
    return (f'n\nn\ny\nn\ny\n{S.GRID}y\n{S.ACCY:.17g}\n{lv}5\n{VARIED}\n\n{NSCF}\n'
            f'y\nn\ny\n\n\n{VARIED}\n\n'
            'n\nn\nn\nn\nn\nn\n1\n')


def rmcdhf_sized(a, receipt, stdin):
    try:
        rec = E.timed(a.strict_bin / 'rmcdhf', stdin, a.out, BUDGET['rmcdhf'], MEM_CAP_BYTES)
        rec['iteration_limit_hit'] = False
    except ValueError as exc:
        if not str(exc).endswith(LIMIT):
            raise
        rec = dict(executable=str(a.strict_bin / 'rmcdhf'), returncode=0, iteration_limit_hit=True,
                   **parse_time(a.out / 'rmcdhf.time'))
        rec['wall_s'] = wall(a.out / 'rmcdhf.time')
    out = (a.out / 'rmcdhf.stdout').read_text(errors='replace')
    rec['iterations'] = len(re.findall(r'Iteration number', out))
    if rec['iterations'] < 1:
        raise ValueError('rmcdhf completed no iteration on the joint list')
    return rec


def wall(path):
    m = re.search(r'Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (\S+)', path.read_text())
    parts = [float(x) for x in m[1].split(':')]
    return round(sum(v * 60 ** i for i, v in enumerate(reversed(parts))), 2)


def projection(a, rec):
    """Joint n6 time if it needs as many iterations as the slower separate run (v78)."""
    v77 = json.loads((a.v77 / 'receipt.json').read_text())
    v78 = json.loads((a.v78 / 'receipt.json').read_text())['stages']
    if v77.get('stopped') != 'rmcdhf exceeded 86400 s in n6_even':
        raise ValueError(f'v77 stop is not the expected 24 h n6_even budget: {v77.get("stopped")}')
    even_s = 86400 + v78['n6_even']['steps']['rmcdhf']['wall_s']   # v77 15 iterations + v78 6
    odd_s = v78['n6_odd']['steps']['rmcdhf']['wall_s']
    iters = dict(even=15 + 6, odd=39)
    per = rec['wall_s'] / rec['iterations']
    return dict(separate_even_s=even_s, separate_odd_s=odd_s, separate_iterations=iters,
                separate_per_iteration_s=dict(even=round(even_s / iters['even']), odd=round(odd_s / iters['odd'])),
                joint_per_iteration_s=round(per), joint_at_39_iterations_h=round(per * 39 / 3600, 1),
                separate_total_h=round((even_s + odd_s) / 3600, 1))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for k in ('grasp-bin', 'strict-bin', 'v77', 'v78', 'out'):
        ap.add_argument(f'--{k}', type=Path, required=True)
    a = ap.parse_args()
    if platform.node().lower().split('.')[0] != 'sirius':
        raise RuntimeError('Atomic solvers belong on Sirius')
    for k, v in vars(a).items():
        setattr(a, k, v.resolve())
    a.out.mkdir(parents=True, exist_ok=False)
    for f in (__file__, E.__file__, S.__file__):
        shutil.copyfile(f, a.out / Path(f).name)
    receipt = dict(schema=SCHEMA, status='RUNNING', scientific_admission='HOLD', adoption_allowed=False,
                   declared='RYA-1395 (v93 declaration)', started_utc=datetime.now(timezone.utc).isoformat(),
                   budgets_s=BUDGET, mem_cap_bytes=MEM_CAP_BYTES, nscf=NSCF, varied=VARIED, steps={}, stopped=None)
    save(a, receipt)
    try:
        order = merge(a, receipt)
        iso = [E.sha(a.v78 / p / 'isodata') for p in ('n6_even', 'n6_odd')]
        if iso[0] != iso[1]:
            raise ValueError('gate 2: even and odd isodata differ')
        shutil.copyfile(a.v78 / 'n6_even' / 'isodata', a.out / 'isodata')
        receipt['steps']['rnucleus'] = dict(skipped='v78 isodata copied (gated identical in both parities)', sha256=iso[0])
        free = shutil.disk_usage(a.out).free
        need = int(1.5 * (10.64 + 5.88) * 1e9 + 10e9)   # v78 n6 angular bytes even + odd (cleanup manifest)
        receipt['disk'] = dict(free_bytes=free, need_bytes=need)
        if free < need:
            raise BudgetExceeded(f'disk: {free} B free < {need} B')
        receipt['steps']['rangular'] = E.timed(a.grasp_bin / 'rangular', 'y\n', a.out, BUDGET['rangular'], MEM_CAP_BYTES)
        receipt['angular_bytes'] = dir_bytes(a.out, 'mcp.')
        save(a, receipt)
        shutil.copyfile(a.v78 / 'n6_even' / 'rwfn.out', a.out / 'rwfn.inp')
        receipt['start_orbitals'] = dict(path=str(a.v78 / 'n6_even' / 'rwfn.out'), sha256=E.sha(a.out / 'rwfn.inp'))
        rec = rmcdhf_sized(a, receipt, rmcdhf_stdin(levels(order)))
        receipt['steps']['rmcdhf'] = rec
        receipt['projection'] = projection(a, rec)
        receipt['status'] = 'SIZING_COMPLETED_REVIEW_REQUIRED'
    except BudgetExceeded as exc:
        receipt.update(status='MEASURED_STOP_REVIEW_REQUIRED', stopped=str(exc))
    except Exception as exc:
        receipt.update(status='FAILED_RETAINED', error=f'{type(exc).__name__}: {exc}')
        raise
    finally:
        receipt['finished_utc'] = datetime.now(timezone.utc).isoformat()
        mcp = sorted(a.out.glob('mcp.*')) + sorted(a.out.glob('tmp.*'))
        receipt['deleted_regenerable'] = {p.name: p.stat().st_size for p in mcp}
        save(a, receipt)
        for p in mcp:
            p.unlink()
        receipt['files'] = {p.name: dict(sha256=E.sha(p), bytes=p.stat().st_size)
                            for p in sorted(a.out.iterdir()) if p.is_file() and p.name != 'receipt.json'}
        save(a, receipt)


if __name__ == '__main__':
    main()
