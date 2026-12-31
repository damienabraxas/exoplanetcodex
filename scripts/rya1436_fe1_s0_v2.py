"""RYA-1436 v2: Fe I spectroscopic (s0, Dirac-Fock) orbitals with GRASP2018 (Sirius only).

Plan (literature_and_sizing_v1.md, step 2). The lessons from the O s0 stage (RYA-1395 v58-v75) are carried over:
  - half grid (H = 0.03125, N = 439) and the strict orbital criterion (ACCY 6e-8, strict rmcdhf build);
  - one new spectroscopic orbital per step, earlier orbitals frozen; each Rydberg orbital optimised on its
    own series only;
  - method 1 (node counting) for the Rydberg orbitals 5s, 4d, 5p (O v72/v73: method 3 found wrong roots);
  - gates after every varied step: strict convergence; radial node count NNP = n - l - 1; orbital energy
    within 30% of the NIST binding of the lowest level of its 3d6(5D)4s(6D) nl series (Fe I limit
    63737.704 cm-1, NIST ASD). 3d is reported but not gated (no single binding).
  - O v96 lesson (the even/odd offset came from separately optimised cores): the core is optimised ONCE on the
    even multireference (MR) and shared. Two odd variants are run so the lab decides, not a choice:
      shared: odd varies 4p only (1s-3p, 3d, 4s from the even MR step)
      own:    odd varies 3d, 4s, 4p (core 1s-3p shared)

  even: mr   {3d6 4s2, 3d7 4s, 3d8}  vary 1s..3p, 3d, 4s   (EOL, all 81 levels, standard weights)
        5s   {3d6 4s 5s}             vary 5s (method 1)
        4d   {3d6 4s 4d}             vary 4d (method 1)
        ci   all five configurations, every orbital fixed (759 CSFs)
  odd:  4p   {3d6 4s 4p, 3d7 4p}     vary 4p [shared] or 3d, 4s, 4p [own]
        5p   {3d6 4s 5p}             vary 5p (method 1)
        ci   all three configurations, fixed (830 CSFs)
  E1:   even ci -> odd ci (rbiotransform + rtransition, both gauges), for each odd variant.

Point nucleus (as in the O runs). Ar core (rcsfgenerate core code 3). Nothing observed enters the
optimisation; NIST energies only gate orbital energies. HOLD, report only.
"""
import argparse
import csv
import json
import math
import os
import platform
import re
import shutil
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from rya1354_rci_feasibility import BudgetExceeded, MEM_CAP_BYTES, disk_guard, timed  # noqa: E402
from rya1354_mcdhf_s0_controls import prompt_check  # noqa: E402
from rya1354_two_method_summary import scf_diagnostics  # noqa: E402
from rya1354_triplet_correlation import transitions  # noqa: E402
from rya1354_solver_smoke import sha  # noqa: E402
import rya1395_hydrogenic_rwfn as HYD  # noqa: E402
import numpy as np  # noqa: E402

SCHEMA = 'rya1436.fe1-s0-v2h'
NSCF = 500
Z = 26
RNT = math.exp(-65 / 16) / Z   # GRASP's own default first point, exp(-65/16)/Z (v2: /8 copied from O stalled 1s at 1.8e-6)
H = 0.03125
N = 439
ACCY = .0625 ** 6
GRID = f'{RNT:.17g}\n{H:.17g}\n0\n{N}\n'
BUDGET = {'rcsfgenerate': 600, 'rnucleus': 300, 'rangular': 3600, 'rwfnestimate': 600, 'rmcdhf': 43200,
          'jj2lsj': 3600}
IP_CM = 63737.704
HARTREE_CM = 219474.6313632
GATE_REL = 0.30
L = 'spdfgh'
METHOD1 = {'5s', '4d', '5p'}
# v2d FAILED_RETAINED: 4d (TF/screened-hydrogenic start) fell into the inner (3d-like) well of the d double-well
# potential: method 1 diverged, method 3 found NNP 2/4 roots, a hydrogenic start was worse. Diagnostics
# (~/scratch/rya1436/diag_4d_*): on the pure top-J levels of the series 4d (j=5/2) converges to 0.0604 Ha
# (NIST 0.0610); seeding BOTH j components with that shape, the full 42-level series converges strictly and
# methods 1 and 3 agree (4d- 0.05778, 4d 0.05769, NNP 1). So l>0 Rydberg orbitals get a seed stage.
SEEDED = {'4d', '5p'}
CORE = ['1s', '2s', '2p', '3s', '3p']

STEPS = {
    'even': [('mr', ['3d6.4s2', '3d7.4s1', '3d8'], CORE + ['3d', '4s']),
             ('5s', ['3d6.4s1.5s1'], ['5s']),
             ('4d', ['3d6.4s1.4d1'], ['4d']),
             ('ci', ['3d6.4s2', '3d7.4s1', '3d8', '3d6.4s1.5s1', '3d6.4s1.4d1'], [])],
    'odd_shared': [('4p', ['3d6.4s1.4p1', '3d7.4p1'], ['4p']),
                   ('5p', ['3d6.4s1.5p1'], ['5p']),
                   ('ci', ['3d6.4s1.4p1', '3d7.4p1', '3d6.4s1.5p1'], [])],
    'odd_own': [('4p', ['3d6.4s1.4p1', '3d7.4p1'], ['3d', '4s', '4p']),
                ('5p', ['3d6.4s1.5p1'], ['5p']),
                ('ci', ['3d6.4s1.4p1', '3d7.4p1', '3d6.4s1.5p1'], [])],
}
ROW = re.compile(r'^\s+(\d+)([spdfgh])(-?)\s+(-?[\d.]+D[+-]\d+)\s+(\d)\s+.*\s(\d+)\s*$')


def conf_line(c):
    """'3d6.4s1.4p1' -> '3d(6,*)4s(1,*)4p(1,*)'"""
    out = ''
    for part in c.split('.'):
        nl, k = part[:2], part[2:] or '1'
        out += f'{nl}({k},*)'
    return out


def active(confs):
    top = {'s': 3, 'p': 3}
    for c in confs:
        for part in c.split('.'):
            n, l = int(part[0]), part[1]
            top[l] = max(top.get(l, 0), n)
    return ','.join(f'{top[l]}{l}' for l in L if l in top)


def generator_stdin(confs, twoj_max, twoj_min=0):
    return '*\n3\n' + '\n'.join(conf_line(c) for c in confs) + f'\n\n{active(confs)}\n{twoj_min},{twoj_max}\n0\nn\n'


def blocks(path):
    """[(label, ncsf)] in file order from a native .c list."""
    out, buf, cur = [], [], None
    with open(path) as f:
        for _ in range(5):
            next(f)
        for line in f:
            if line.startswith('*') or line.startswith(' *'):
                cur = None
                continue
            buf.append(line.rstrip('\n'))
            if len(buf) == 3:
                lab = buf[2].split()[-1]
                if cur is None:
                    out.append([lab, 0])
                    cur = lab
                out[-1][1] += 1
                buf = []
    return [tuple(x) for x in out]


def parent_series(l):
    """Levels per 2J of 3d6(5D)4s(6D) nl: the 6D parent (S=5/2, L=2) coupled to one nl electron.
    v2c FAILED_RETAINED: 4d optimised on all 552 levels of 3d6 4s 4d (many on excited Fe+ parents, near or above
    the limit) oscillated and IMPROV failed. As in O (v60), a Rydberg orbital is optimised on its lowest-parent
    series only: 4d 42 levels (NIST 41), 5s 10, 5p 28."""
    per = Counter()
    for twoS in (6, 4):
        for L_ in range(abs(2 - l), 2 + l + 1):
            for twoJ in range(abs(2 * L_ - twoS), 2 * L_ + twoS + 1, 2):
                per[twoJ] += 1
    return dict(sorted(per.items()))


def levels_stdin(blk, targets=None):
    if targets is not None:
        got = {int(lab[:-1]) * 2 if lab[:-1].isdigit() else None: n for lab, n in blk}
        if sorted(got) != sorted(targets):
            raise ValueError(f'CSF blocks {sorted(got)} differ from the targeted 2J {sorted(targets)}')
        out = ''
        for lab, n in blk:
            k = targets[int(lab[:-1]) * 2]
            if k > n:
                raise ValueError(f'block {lab}: {k} targets > {n} CSFs')
            out += (f'1-{k}' if k > 1 else '1') + '\n'
        return out

    # Range syntax: v2b FAILED_RETAINED because '1,2,...,105' overflows rmcdhf's input line (O blocks were small).
    return ''.join((f'1-{n}' if n > 1 else '1') + '\n' for _, n in blk)


def rmcdhf_stdin(levels, varied, method1):
    v = ','.join(f'{o}*' for o in varied)
    m1 = v if method1 else ''
    m3 = '' if method1 else v
    return (f'n\nn\ny\nn\ny\n{GRID}y\n{ACCY:.17g}\n{levels}5\n{v}\n{v}\n{NSCF}\n'
            f'y\nn\ny\n{m1}\n\n{m3}\n\n'
            'n\nn\nn\nn\nn\nn\n1\n')


def nist_bindings(path):
    """Binding (Ha) of the lowest NIST level of each 3d6(5D)4s(6D) nl series, and of 4s (the limit)."""
    low = {}
    with open(path) as f:
        for r in csv.DictReader(f, delimiter='\t'):
            c = r['Configuration'].strip().strip('"')
            e = r['Level (cm-1)'].strip().strip('"').strip('[]()?+x ')
            try:
                e = float(e)
            except ValueError:
                continue
            nl = None
            if re.match(r'3d6\.\(5D\)\.4s\.4p\.\(3P\*\)$', c):
                nl = '4p'
            else:
                m = re.match(r'3d6\.(?:\(5D\)\.)?4s(?:\.| )\(6D(?:<[^>]*>)?\)\.(\d[spdf])$', c)
                if m:
                    nl = m[1]
            if nl:
                low[nl] = min(low.get(nl, 1e99), e)
    b = {nl: (IP_CM - e) / HARTREE_CM for nl, e in low.items()}
    b['4s'] = IP_CM / HARTREE_CM
    return b


def final_rows(text):
    last = {}
    for line in text.splitlines():
        m = ROW.match(line)
        if m:
            last[f'{m[1]}{m[2]}{m[3]}'] = dict(eps=float(m[4].replace('D', 'E')), method=int(m[5]), nnp=int(m[6]))
    return last


def gates(out, case, varied, binding):
    rows = final_rows((out / 'rmcdhf.stdout').read_text())
    checks = []
    for lab, r in rows.items():
        nl = lab.rstrip('-')
        if nl not in varied:
            continue
        want = int(nl[:-1]) - L.index(nl[-1]) - 1
        c = dict(orbital=lab, eps=r['eps'], method=r['method'], nnp=r['nnp'], nnp_expected=want, nodes_ok=r['nnp'] == want)
        if nl in binding:
            c.update(nist_binding=binding[nl], rel=(r['eps'] - binding[nl]) / binding[nl])
            c['energy_ok'] = abs(c['rel']) <= GATE_REL
        checks.append(c)
    case['gates'] = checks
    if {c['orbital'].rstrip('-') for c in checks} != set(varied):
        raise ValueError(f'{out.name}: iteration rows missing for some varied orbitals: {varied}')
    bad = [c for c in checks if not c['nodes_ok'] or c.get('energy_ok') is False]
    if bad:
        raise ValueError(f'{out.name}: gate failed: ' + '; '.join(
            f"{c['orbital']} NNP {c['nnp']}/{c['nnp_expected']} eps {c['eps']:.5f} vs {c.get('nist_binding', float('nan')):.5f}"
            for c in bad))


def lsj_summary(text):
    per = Counter()
    for line in text.splitlines():
        m = re.match(r'^\s*(\d+)\s+(\d+)\s+([+-])\s+(-?\d+\.\d+)\s+[\d.]+%\s*$', line)
        if m:
            per[int(m[2])] += 1
    return dict(sorted(per.items()))


def seed_stage(a, out, case, run_in, confs, nl, targets, previous):
    """Optimise nl on the top two 2J blocks of its series (method 3), copy the j=l+1/2 shape to both j."""
    sd = out / 'seed'
    sd.mkdir()
    top = sorted(targets)[-2:]
    sub = {j: targets[j] for j in top}
    case['seed'] = dict(twoJ=top, levels=sub, native={})

    def run(exe, stdin, bin_=None):
        case['seed']['native'][exe] = timed((bin_ or a.grasp_bin) / exe, stdin, sd, BUDGET[exe], MEM_CAP_BYTES)

    run('rcsfgenerate', generator_stdin(confs, top[-1], top[0]))
    os.link(sd / 'rcsf.out', sd / 'rcsf.inp')
    run('rnucleus', f'{Z}\n0\n0\n0\n0\n0\n')
    run('rangular', 'y\n')
    for i, d in enumerate(previous):
        os.link(d / 'rwfn.out', sd / f'prev{i}.w')
    run('rwfnestimate', f'n\nn\n\ny\nn\ny\n{GRID}' + ''.join(f'1\nprev{i}.w\n*\n' for i in range(len(previous)))
        + '2\n*\n3\n*\nn\n')
    run('rmcdhf', rmcdhf_stdin(levels_stdin(blocks(sd / 'rcsf.out'), sub), [nl], False), a.strict_bin)
    prompt_check(sd, 'method3_all')
    diag = scf_diagnostics((sd / 'rmcdhf.stdout').read_text(), (sd / 'rmcdhf.stderr').read_text())
    case['seed']['scf'] = diag
    if diag['iteration_limit_hit'] or not diag['all_reported_functions_below_ACC']:
        raise ValueError(f'{out.name}/seed: strict orbital criterion unmet')
    rows = final_rows((sd / 'rmcdhf.stdout').read_text())
    want = int(nl[:-1]) - L.index(nl[-1]) - 1
    case['seed']['rows'] = rows
    if rows[nl]['nnp'] != want:   # only j=l+1/2 is gated: j=l-1/2 may not reach the top J (v2d: 4d- free at J=7)
        raise ValueError(f'{out.name}/seed: {nl} NNP {rows[nl]["nnp"]} != {want}')
    o = [x for x in HYD.read_rwfn(sd / 'rwfn.out') if HYD.label(x) == nl][0]
    P, R, seed = o['P'], o['R'], []
    lq = L.index(nl[-1])
    for jm in (True, False):
        kap = HYD.kappa(lq, jm)
        dP = np.gradient(P, R, edge_order=2)
        Q = np.where(R > 0, (dP + kap * P / np.where(R > 0, R, 1.0)) / (2 * HYD.C_AU), 0.0)
        nrm = float(np.sqrt(np.sum((P ** 2 + Q ** 2) * np.gradient(R))))
        seed.append((o['n'], kap, o['eps'], o['my'], o['p0'] / nrm, P / nrm, Q / nrm, R))
    HYD.write_rwfn(out / 'seed.w', seed)
    case['seed']['eps'] = o['eps']


def step(a, receipt, seq, k, previous, binding):
    label, confs, varied = STEPS[seq][k]
    name = f'{seq}_{k}_{label}'
    out = a.out / name
    out.mkdir()
    case = dict(seq=seq, step=k, label=label, configurations=confs, varied=varied,
                method=(1 if set(varied) & METHOD1 else 3) if varied else None, native={})
    receipt['steps'][name] = case
    case['disk_free_before'] = disk_guard(a.out)

    def run(exe, stdin, bin_=None):
        case['native'][exe] = timed((bin_ or a.grasp_bin) / exe, stdin, out, BUDGET[exe], MEM_CAP_BYTES)

    series = label in METHOD1
    targets = parent_series(L.index(label[-1])) if series else None
    case['eol_targets_per_2J'] = targets
    run('rcsfgenerate', generator_stdin(confs, max(targets) if series else a.twoj_max, min(targets) if series else 0))
    os.link(out / 'rcsf.out', out / 'rcsf.inp')
    blk = blocks(out / 'rcsf.out')
    case['blocks'] = {lab: n for lab, n in blk}
    case['csfs'] = sum(n for _, n in blk)
    run('rnucleus', f'{Z}\n0\n0\n0\n0\n0\n')
    run('rangular', 'y\n')
    if not previous:
        run('rwfnestimate', f'n\nn\n\ny\nn\ny\n{GRID}2\n*\n3\n*\nn\n')
    else:
        seeded = ''
        if label in SEEDED:
            seed_stage(a, out, case, run, confs, label, targets, previous)
            seeded = f'1\nseed.w\n{label}*\n'
        for i, d in enumerate(previous):
            os.link(d / 'rwfn.out', out / f'prev{i}.w')
        case['estimate_sources'] = (['seed.w'] if seeded else []) + [d.name for d in previous]
        run('rwfnestimate', f'n\nn\n\ny\nn\ny\n{GRID}' + seeded
            + ''.join(f'1\nprev{i}.w\n*\n' for i in range(len(previous))) + '2\n*\n3\n*\nn\n')
    levels = levels_stdin(blk, targets)
    method1 = bool(set(varied) & METHOD1)
    if varied:
        run('rmcdhf', rmcdhf_stdin(levels, varied, method1), a.strict_bin)
        case['prompts'] = prompt_check(out, 'method3_all')
        diag = scf_diagnostics((out / 'rmcdhf.stdout').read_text(), (out / 'rmcdhf.stderr').read_text())
        case['scf'] = diag
        if diag['iteration_limit_hit'] or not diag['all_reported_functions_below_ACC']:
            raise ValueError(f'{name}: strict orbital criterion unmet (max {diag["max_reported_self_consistency"]:.3g})')
        gates(out, case, varied, binding)
    else:
        run('rmcdhf', rmcdhf_stdin(levels, [], False))
        case['prompts'] = prompt_check(out, 'method3_all')
        if 'performing CI calculation' not in (out / 'rmcdhf.stderr').read_text():
            raise ValueError(f'{name}: rmcdhf did not report a fixed-orbital CI')
    for src, ext in (('rcsf.inp', 'c'), ('rwfn.out', 'w'), ('rmix.out', 'm')):
        os.link(out / src, out / f'state.{ext}')
    run('jj2lsj', 'state\nn\nn\ny\n')
    case['levels_per_J'] = lsj_summary((out / 'state.lsj.lbl').read_text())
    (a.out / 'progress.json').write_text(json.dumps({k_: v for k_, v in receipt.items() if k_ != 'files'}, indent=2) + '\n')
    return out


def e1_unlabelled(a, receipt, seq):
    """v2f: with lsj.lbl present rtransition stops at the 101st level of a block ('INCORRECT INPUT ... lsj.lbl
    inconsistent': its fused 3-digit level field; the label energies agree to 1e-9 Ha) and leaves a partial .t that
    the shared transitions() guard accepts. Rerun rtransition on a copy without the label files; levels are
    labelled downstream by (Pos, J) from state.lsj.lbl."""
    src = a.out / f'E1_{seq}'
    dst = a.out / f'E1_{seq}_unlabelled'
    shutil.copytree(src, dst)
    for f in dst.iterdir():   # v2g FAILED_RETAINED: timed() refuses to overwrite the copied rtransition.* records
        if f.name in ('lower.lsj.lbl', 'upper.lsj.lbl', 'lower.upper.t', 'lower.upper.t.lsj') or f.name.startswith('rtransition.'):
            f.unlink()
    stdin = (src / 'rtransition.stdin').read_text()
    rec = timed(a.grasp_bin / 'rtransition', stdin, dst, 3600, MEM_CAP_BYTES)
    if 'INCORRECT INPUT' in (dst / 'rtransition.stdout').read_text():
        raise ValueError(f'E1_{seq}_unlabelled: rtransition still refused')
    rows = sum(1 for l in open(dst / 'lower.upper.t') if ' C ' in l)
    receipt['transitions'][seq + '_unlabelled'] = dict(native=rec, rows=rows,
                                                       labelled_run_refused='INCORRECT INPUT' in (src / 'rtransition.stdout').read_text())


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--grasp-bin', type=Path, required=True)
    ap.add_argument('--strict-bin', type=Path, required=True)
    ap.add_argument('--nist-levels', type=Path, required=True)
    ap.add_argument('--out', type=Path, required=True)
    ap.add_argument('--twoj-max', type=int, default=20)
    a = ap.parse_args()
    if platform.node().lower().split('.')[0] != 'sirius':
        raise RuntimeError('Atomic solvers belong on Sirius')
    for key, v in vars(a).items():
        if isinstance(v, Path):
            setattr(a, key, v.resolve())
    a.out.mkdir(parents=True, exist_ok=False)
    shutil.copyfile(__file__, a.out / 'driver.py')
    binding = nist_bindings(a.nist_levels)
    receipt = dict(schema=SCHEMA, status='RUNNING', scientific_admission='HOLD', adoption_allowed=False,
                   declared='RYA-1436', started_utc=datetime.now(timezone.utc).isoformat(),
                   grid=dict(RNT=RNT, H=H, N=N, ACCY=ACCY), nscf=NSCF, nist_bindings_ha=binding,
                   nist_levels_sha256=sha(a.nist_levels), plan={s: [dict(label=l, configurations=c, varied=v)
                                                                  for l, c, v in st] for s, st in STEPS.items()},
                   steps={}, transitions={}, stopped=None)
    try:
        even_mr, odd_4p, ci = None, None, {}
        for seq in ('even', 'odd_shared', 'odd_own'):
            # odd starts from the even MR step (shared core). v2e FAILED_RETAINED: odd_own from a TF 4p collapsed
            # 4p to an NNP-9 root and dragged 3d/4s (0.80/0.52 Ha); odd_own now refines the shared-core 4p.
            shared = {'even': [], 'odd_shared': [even_mr], 'odd_own': [odd_4p, even_mr]}[seq]
            mine = []
            for k in range(len(STEPS[seq])):
                mine.append(step(a, receipt, seq, k, list(reversed(mine)) + shared, binding))   # newest first
            if seq == 'even':
                even_mr = mine[0]
            if seq == 'odd_shared':
                odd_4p = mine[0]
            ci[seq] = mine[-1]
        for seq in ('odd_shared', 'odd_own'):
            receipt['transitions'][seq] = transitions(a.grasp_bin, ci['even'], ci[seq], a.out / f'E1_{seq}', 'E1', False)
            e1_unlabelled(a, receipt, seq)
        receipt['status'] = 'S0_COMPLETED_REVIEW_REQUIRED'
    except BudgetExceeded as exc:
        receipt.update(status='MEASURED_STOP_REVIEW_REQUIRED', stopped=str(exc))
    except Exception as exc:
        receipt.update(status='FAILED_RETAINED', error=f'{type(exc).__name__}: {exc}')
        raise
    finally:
        receipt['finished_utc'] = datetime.now(timezone.utc).isoformat()
        (a.out / 'receipt.json').write_text(json.dumps(receipt, indent=2) + '\n')   # saved before hashing (v91b lesson)
        files = {}
        seen = {}
        for p in sorted(a.out.rglob('*')):
            if p.is_file() and p.name != 'receipt.json':
                key = (p.stat().st_dev, p.stat().st_ino)
                if key not in seen:
                    seen[key] = dict(sha256=sha(p), bytes=p.stat().st_size)
                files[str(p.relative_to(a.out))] = seen[key]
        receipt['files'] = files
        (a.out / 'receipt.json').write_text(json.dumps(receipt, indent=2) + '\n')


if __name__ == '__main__':
    main()
