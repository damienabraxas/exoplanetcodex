"""RYA-1436 v3: Fe I valence correlation layers n5 -> n6 + RCI on the shared-core s0 base (Sirius only).

Step 3 of literature_and_sizing_v1.md; Ryan's go 12-31. Base: v2h s0 (shared core). Method as O (RYA-1395 v77/v91)
with one change forced by size, standard in MCDHF of open-d atoms (SrD orbitals, SD RCI):

  per layer n and parity:
    list   SD from 3d, 4s, 4p of the MR (even 3d6 4s2 / 3d7 4s / 3d8; odd 3d6 4s 4p / 3d7 4p), Ar core closed,
           2J 0..14 (the lab lines need J <= 7). 3d7 5s and 3d7 4d (89 unmatched lab lines in v2h) enter as singles.
    MCDHF  on the SrD subset (<= 1 electron in the correlation orbitals; spectroscopic 1s..5p unrestricted),
           EOL on target levels, only the new layer's orbitals varied (n5: 5d, 4f; n6: 6s, 6p, 6d, 5f, 5g),
           everything else frozen (s0 shared core + 5s/4d from even s0, 4p/5p from odd s0). Method 3, strict ACCY;
           O v77 measured-floor admission (final self-consistency <= 1e-6 and the last 50 rows identical).
    RCI    full SD list reduced by rcsfinteract (DC, against the MR), Breit + QED (O v86), target levels.
    E1     rbiotransform + rtransition (CI mixing), then the unlabelled rerun (v2f finding).
  Targets per parity and J: the number of NIST levels of that parity and J up to the highest level met by the 465
  lab gf lines (even 166, odd 250; covers all 76 even / 85 odd lab-line levels).

Gates: rbiotransform 'Normal orbital ordering'; disk before rangular >= 2 x (prediction from the last measured
stage, scaled by sum N_J^2) + 20 GB; n6 starts only if its MCDHF + RCI time predicted from the measured n5 (scaled by
sum N_J^2) is <= --n6-budget-h; otherwise MEASURED_STOP for review. mcp.* (regenerable) deleted after each MCDHF,
rci.res after E1 (sizes kept). First failure stops and is kept. HOLD, report only.
"""
import argparse
import csv
import json
import os
import platform
import re
import shutil
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rya1436_fe1_s0_v2 as S0  # noqa: E402
from rya1354_rci_feasibility import BudgetExceeded, MEM_CAP_BYTES, disk_guard, timed, mr_input, interact_table  # noqa: E402
from rya1354_mcdhf_s0_controls import prompt_check  # noqa: E402
from rya1354_two_method_summary import scf_diagnostics  # noqa: E402
from rya1354_triplet_correlation import transitions  # noqa: E402
from rya1354_solver_smoke import sha  # noqa: E402
import rya1395_hydrogenic_rwfn as HYD  # noqa: E402
import numpy as np  # noqa: E402

SCHEMA = 'rya1436.fe1-layers-v3c'   # v3c: run with grasp-strict-scf-v2 (sign-invariant CONSIS; v3b 5d stuck at 0.210)
REFS = {'even': ['3d6.4s2', '3d7.4s1', '3d8'], 'odd': ['3d6.4s1.4p1', '3d7.4p1']}
LAYERS = {'n5': dict(active='5s,5p,5d,4f', new=['5d', '4f']),
          'n6': dict(active='6s,6p,6d,5f,5g', new=['6s', '6p', '6d', '5f', '5g'])}
SPEC = {'1s', '2s', '2p', '3s', '3p', '3d', '4s', '4p', '4d', '5s', '5p'}
TWOJ = (0, 14)
NSCF = 100
FLOOR_CEIL, STAGNANT = 1e-6, 50
RCI_BREIT_QED = 'y\ny\n1.d-6\ny\nn\nn\ny\n2\n'   # O v86: transverse, scaled freq, 1e-6, VP, no NMS/SMS, SE n<=2
BUDGET = {'rcsfgenerate': 3600, 'rcsfinteract': 14400, 'rnucleus': 600, 'rangular': 172800, 'rwfnestimate': 1800,
          'rmcdhf': 345600, 'rci': 432000, 'jj2lsj': 14400, 'rtransition': 86400}
NO_HASH = re.compile(r'^(rci\.res|tmp\.\d+|mcp\.\d+)$')
ITER = re.compile(r'^\s+(\d+[spdfgh]-?)\s+-?[\d.]+D[+-]\d+\s+\d\s+\S+\s+(\S+)\s+\S+\s+\S+\s+\d+\s+\d+\s+\d+\s+\d+\s*$')


def gen_stdin(confs, active, nexc):
    return ('*\n3\n' + '\n'.join(S0.conf_line(c) for c in confs) + f'\n\n{active}\n{TWOJ[0]},{TWOJ[1]}\n{nexc}\nn\n')


def targets(nist_path, lab_path):
    """{parity: {2J: N}} = NIST levels of that parity and J up to the highest lab-line level of the parity."""
    lv = []
    with open(nist_path) as f:
        for r in csv.DictReader(f, delimiter='\t'):
            u = {k: (v or '').strip().strip('"') for k, v in r.items()}
            try:
                e, J = float(u['Level (cm-1)'].strip('[]()?+x ')), int(u['J'])
            except ValueError:
                continue
            lv.append((e, J, 'odd' if u['Term'].endswith('*') else 'even'))
    by = {round(e, 1): (e, J, p) for e, J, p in lv}
    used = set()
    with open(lab_path) as f:
        for r in csv.DictReader(f):
            for k in ('elo_cm1', 'eup_cm1'):
                x = by.get(round(float(r[k]), 1))
                if x:
                    used.add(x)
    out = {}
    for p in ('even', 'odd'):
        emax = max(e for e, J, pp in used if pp == p)
        out[p] = dict(sorted(Counter(2 * J for e, J, pp in lv if pp == p and e <= emax + 1).items()))
    return out


def srd_filter(src, dst, corr):
    """Copy a .c list keeping CSFs with <= 1 electron in the correlation orbitals; block structure preserved."""
    occ = re.compile(r'(\d+[spdfgh])-?\s*\(\s*(\d+)\)')
    kept, dropped = Counter(), Counter()
    with open(src) as f, open(dst, 'w') as g:
        for _ in range(5):
            g.write(next(f))
        blk, buf = 0, []
        for line in f:
            if line.startswith(' *') or line.startswith('*'):
                g.write(line)
                blk += 1
                continue
            buf.append(line)
            if len(buf) == 3:
                n = sum(int(k) for o, k in occ.findall(buf[0]) if o in corr)
                if n <= 1:
                    g.writelines(buf)
                    kept[blk] += 1
                else:
                    dropped[blk] += 1
                buf = []
    if any(kept[b] == 0 for b in range(blk + 1)):
        raise ValueError(f'{dst}: SrD filter emptied a block')
    return dict(kept=sum(kept.values()), dropped=sum(dropped.values()))


def sum_n2(blk):
    return sum(n * n for _, n in blk)


def floor_admission(stdout, varied):
    """O v77: final self-consistency <= 1e-6 and the last STAGNANT rows of every varied orbital identical."""
    hist = {}
    for line in stdout.splitlines():
        m = ITER.match(line)
        if m and m[1].rstrip('-') in varied:
            hist.setdefault(m[1], []).append(float(m[2].replace('D', 'E')))
    if not hist:
        return False, {}
    rep = {k: dict(final=v[-1], rows=len(v), stagnant=len(v) >= STAGNANT and len(set(v[-STAGNANT:])) == 1)
           for k, v in hist.items()}
    return all(r['final'] <= FLOOR_CEIL and r['stagnant'] for r in rep.values()), rep


def mcdhf(a, receipt, layer, parity, prev, state):
    out = a.out / f'{layer}_{parity}_mcdhf'
    out.mkdir()
    case = receipt['stages'][out.name] = dict(layer=layer, parity=parity, native={})
    lay = LAYERS[layer]
    corr = set(_upto(layer))   # every correlation orbital up to this layer

    def run(exe, stdin, bin_=None, cwd=out):
        case['native'][exe if cwd == out else f'{cwd.name}/{exe}'] = timed(
            (bin_ or a.grasp_bin) / exe, stdin, cwd, BUDGET[exe], MEM_CAP_BYTES)
        save(a, receipt)

    for sub in ('full', 'mr'):
        (out / 'list' / sub).mkdir(parents=True)
    run('rcsfgenerate', gen_stdin(REFS[parity], lay['active'], 2), cwd=out / 'list' / 'full')
    run('rcsfgenerate', gen_stdin(REFS[parity], S0.active(REFS[parity]), 0), cwd=out / 'list' / 'mr')
    case['srd'] = srd_filter(out / 'list' / 'full' / 'rcsf.out', out / 'rcsf.inp', corr)
    blk = S0.blocks(out / 'rcsf.inp')
    case['blocks'] = dict(blk)
    case['full_blocks'] = dict(S0.blocks(out / 'list' / 'full' / 'rcsf.out'))
    case['sum_n2'] = sum_n2(blk)
    free = disk_guard(out)
    if state.get('angular_per_n2'):
        need = 2 * state['angular_per_n2'] * case['sum_n2'] + 20 * 1024 ** 3
        case['disk_gate'] = dict(free=free, need=need)
        if free < need:
            raise BudgetExceeded(f'{out.name}: disk gate {free / 1e9:.0f} GB free < {need / 1e9:.0f} GB needed')
    run('rnucleus', f'{S0.Z}\n0\n0\n0\n0\n0\n')
    run('rangular', 'y\n')
    ang = sum(p.stat().st_size for p in out.glob('mcp.*'))
    case['angular_bytes'] = ang
    state['angular_per_n2'] = max(state.get('angular_per_n2', 0), ang / case['sum_n2'])
    for i, d in enumerate(prev):   # v3 FAILED_RETAINED: hard link across filesystems (s0 on /mnt/codex-data)
        shutil.copyfile(d, out / f'prev{i}.w')
    case['estimate_sources'] = [str(d) for d in prev]
    run('rwfnestimate', f'n\nn\n\ny\nn\ny\n{S0.GRID}' + ''.join(f'1\nprev{i}.w\n*\n' for i in range(len(prev)))
        + '2\n*\n3\n*\nn\n')
    levels = S0.levels_stdin(blk, a.targets[parity])
    v = ','.join(f'{o}*' for o in lay['new'])
    stdin = (f'n\nn\ny\nn\ny\n{S0.GRID}y\n{S0.ACCY:.17g}\n{levels}5\n{v}\n{v}\n{NSCF}\n'
             f'y\nn\ny\n\n\n{v}\n\nn\nn\nn\nn\nn\nn\n1\n')
    try:
        run('rmcdhf', stdin, a.strict_bin)
        hit_limit = False
    except ValueError as exc:
        if 'MAXIMUM ITERATIONS IN SCF EXCEEDED' not in str(exc):
            raise
        hit_limit = True
        case['rmcdhf_limit'] = str(exc)
    case['prompts'] = prompt_check(out, 'method3_all')
    text = (out / 'rmcdhf.stdout').read_text()
    diag = scf_diagnostics(text, (out / 'rmcdhf.stderr').read_text())
    case['scf'] = diag
    if hit_limit or diag['iteration_limit_hit'] or not diag['all_reported_functions_below_ACC']:
        ok, rep = floor_admission(text, lay['new'])
        case['floor_admission'] = dict(admitted=ok, rows=rep)
        if not ok:
            raise ValueError(f'{out.name}: neither the strict criterion nor the measured floor was met')
        case['admission'] = 'measured_floor'
    else:
        case['admission'] = 'strict'
    case['final_rows'] = S0.final_rows(text)
    for src, ext in (('rcsf.inp', 'c'), ('rwfn.out', 'w'), ('rmix.out', 'm')):
        os.link(out / src, out / f'state.{ext}')
    run('jj2lsj', 'state\nn\nn\ny\n')
    case['levels_per_J'] = S0.lsj_summary((out / 'state.lsj.lbl').read_text())
    for p in out.glob('mcp.*'):
        p.unlink()
    case['angular_deleted'] = True
    save(a, receipt)
    return out


def _upto(layer):
    names = list(LAYERS)
    return sum([LAYERS[n]['new'] for n in names[:names.index(layer) + 1]], [])


def rci(a, receipt, layer, parity, mc):
    out = a.out / f'{layer}_{parity}_rci'
    out.mkdir()
    case = receipt['stages'][out.name] = dict(layer=layer, parity=parity, native={})
    # rya1354 reduce() is O-specific (8-electron inventory); same steps here: full list as rcsf.inp, MR derived
    # with the full header (mr_input), rcsfinteract Dirac-Coulomb ('1').
    dc = out / 'DC'
    dc.mkdir()
    full = mc / 'list' / 'full' / 'rcsf.out'
    os.link(full, dc / 'rcsf.inp')
    case['mr_derivation'] = mr_input(full, mc / 'list' / 'mr' / 'rcsf.out', dc / 'rcsfmr.inp')
    case['native']['rcsfinteract'] = timed(a.grasp_bin / 'rcsfinteract', '1\n', dc, BUDGET['rcsfinteract'], MEM_CAP_BYTES)
    table = interact_table((dc / 'rcsfinteract.stdout').read_text())
    case['interact_table'] = table
    fb = [n for _, n in S0.blocks(full)]
    rb = [n for _, n in S0.blocks(dc / 'rcsf.out')]
    mb = [n for _, n in S0.blocks(mc / 'list' / 'mr' / 'rcsf.out')]
    if [t['before'] for t in table] != fb or [t['after'] for t in table] != rb or any(
            t['after'] < t['MR'] for t in table) or sum(t['MR'] for t in table) != sum(mb):
        raise ValueError(f'{out.name}: rcsfinteract table disagrees with the lists (before/after/MR)')
    os.link(out / 'DC' / 'rcsf.out', out / 'state.c')
    os.link(out / 'DC' / 'rcsf.out', out / 'rcsf.inp')
    blk = S0.blocks(out / 'state.c')
    case['blocks'] = dict(blk)
    case['sum_n2'] = sum_n2(blk)
    shutil.copyfile(mc / 'isodata', out / 'isodata')
    shutil.copyfile(mc / 'rwfn.out', out / 'state.w')
    case['orbitals_sha256'] = sha(out / 'state.w')
    disk_guard(out)
    case['native']['rci'] = timed(a.grasp_bin / 'rci', f'y\nstate\n{RCI_BREIT_QED}{S0.levels_stdin(blk, a.targets[parity])}',
                                  out, BUDGET['rci'], MEM_CAP_BYTES)
    case['rci_res_bytes'] = (out / 'rci.res').stat().st_size if (out / 'rci.res').exists() else None
    case['native']['jj2lsj'] = timed(a.grasp_bin / 'jj2lsj', 'state\ny\nn\ny\n', out, BUDGET['jj2lsj'], MEM_CAP_BYTES)
    case['levels_per_J'] = S0.lsj_summary((out / 'state.lsj.lbl').read_text())
    save(a, receipt)
    return out


def e1(a, receipt, layer, even, odd):
    out = a.out / f'{layer}_E1'
    case = receipt['transitions'][out.name] = dict(labelled=transitions(a.grasp_bin, even, odd, out, 'E1', False, ci=True))
    if 'Normal orbital ordering' not in (out / 'rbiotransform.stdout').read_text():
        raise ValueError(f'{out.name}: rbiotransform did not report "Normal orbital ordering"')
    dst = a.out / f'{layer}_E1_unlabelled'
    shutil.copytree(out, dst)
    for f in dst.iterdir():
        if f.name.endswith('.lsj.lbl') or f.name.startswith('lower.upper.') or f.name.startswith('rtransition.'):
            f.unlink()
    case['unlabelled'] = timed(a.grasp_bin / 'rtransition', (out / 'rtransition.stdin').read_text(), dst,
                               BUDGET['rtransition'], MEM_CAP_BYTES)
    if 'INCORRECT INPUT' in (dst / 'rtransition.stdout').read_text():
        raise ValueError(f'{dst.name}: rtransition refused')
    case['rows'] = sum(1 for line in open(dst / 'lower.upper.ct') if ' C ' in line)
    case['labelled_run_refused'] = 'INCORRECT INPUT' in (out / 'rtransition.stdout').read_text()
    for d in (even, odd):
        if (d / 'rci.res').exists():
            receipt['stages'][d.name]['rci_res_deleted'] = True
            (d / 'rci.res').unlink()
    save(a, receipt)


def save(a, receipt):
    (a.out / 'progress.json').write_text(json.dumps({k: v for k, v in receipt.items() if k != 'files'}, indent=2) + '\n')


def shared_core_gate(even_w, odd_w):
    ev = {HYD.label(o): o for o in HYD.read_rwfn(even_w)}
    od = {HYD.label(o): o for o in HYD.read_rwfn(odd_w)}
    common = sorted(set(ev) & set(od))
    bad = [k for k in common if ev[k]['my'] != od[k]['my'] or not np.array_equal(ev[k]['P'], od[k]['P'])]
    if bad:
        raise ValueError(f'shared-core gate: even/odd s0 orbitals differ: {bad}')
    return dict(common=common, even_only=sorted(set(ev) - set(od)), odd_only=sorted(set(od) - set(ev)))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--grasp-bin', type=Path, required=True)
    ap.add_argument('--strict-bin', type=Path, required=True)
    ap.add_argument('--s0', type=Path, required=True, help='v2h run dir')
    ap.add_argument('--nist-levels', type=Path, required=True)
    ap.add_argument('--lab-gf', type=Path, required=True)
    ap.add_argument('--out', type=Path, required=True)
    ap.add_argument('--n6-budget-h', type=float, default=72.0)
    a = ap.parse_args()
    if platform.node().lower().split('.')[0] != 'sirius':
        raise RuntimeError('Atomic solvers belong on Sirius')
    for key, v in vars(a).items():
        if isinstance(v, Path):
            setattr(a, key, v.resolve())
    a.out.mkdir(parents=True, exist_ok=False)
    shutil.copyfile(__file__, a.out / 'driver.py')
    a.targets = targets(a.nist_levels, a.lab_gf)
    s0 = {'even': a.s0 / 'even_3_ci' / 'rwfn.out', 'odd': a.s0 / 'odd_shared_2_ci' / 'rwfn.out'}
    receipt = dict(schema=SCHEMA, status='RUNNING', scientific_admission='HOLD', adoption_allowed=False,
                   declared='RYA-1436', started_utc=datetime.now(timezone.utc).isoformat(), refs=REFS, layers=LAYERS,
                   targets_per_2J=a.targets, s0={k: dict(path=str(v), sha256=sha(v)) for k, v in s0.items()},
                   inputs=dict(nist=sha(a.nist_levels), lab_gf=sha(a.lab_gf)), stages={}, transitions={}, stopped=None)
    try:
        receipt['shared_core'] = shared_core_gate(s0['even'], s0['odd'])
        state, done, timing = {}, {}, {}
        for layer in LAYERS:
            if layer == 'n6':
                pred = 0.0
                for p in ('even', 'odd'):
                    m5, r5 = receipt['stages'][f'n5_{p}_mcdhf'], receipt['stages'][f'n5_{p}_rci']
                    t_m = sum(x.get('wall_s', 0) for x in m5['native'].values() if isinstance(x, dict))
                    t_r = sum(x.get('wall_s', 0) for x in r5['native'].values() if isinstance(x, dict))
                    srd6, full6 = _predict_n2(a, p)
                    pred += t_m * srd6 / m5['sum_n2'] + t_r * full6 / r5['sum_n2']
                receipt['n6_prediction_h'] = pred / 3600
                save(a, receipt)
                if pred / 3600 > a.n6_budget_h:
                    raise BudgetExceeded(f'n6 predicted {pred / 3600:.0f} h > budget {a.n6_budget_h:.0f} h')
            for parity in ('even', 'odd'):
                prev = ([done[(prev_layer(layer), parity)] / 'rwfn.out'] if prev_layer(layer) else []) + \
                       [s0[parity], s0['odd' if parity == 'even' else 'even']]
                done[(layer, parity)] = mcdhf(a, receipt, layer, parity, prev, state)
            r = {p: rci(a, receipt, layer, p, done[(layer, p)]) for p in ('even', 'odd')}
            e1(a, receipt, layer, r['even'], r['odd'])
            receipt[f'{layer}_complete_utc'] = datetime.now(timezone.utc).isoformat()
            save(a, receipt)
        receipt['status'] = 'LAYERS_COMPLETED_REVIEW_REQUIRED'
    except BudgetExceeded as exc:
        receipt.update(status='MEASURED_STOP_REVIEW_REQUIRED', stopped=str(exc))
    except Exception as exc:
        receipt.update(status='FAILED_RETAINED', error=f'{type(exc).__name__}: {exc}')
        raise
    finally:
        receipt['finished_utc'] = datetime.now(timezone.utc).isoformat()
        (a.out / 'receipt.json').write_text(json.dumps(receipt, indent=2) + '\n')
        files, seen = {}, {}
        for p in sorted(a.out.rglob('*')):
            if not p.is_file() or p.name in ('receipt.json', 'progress.json'):
                continue
            st = p.stat()
            if NO_HASH.match(p.name) or st.st_size > 2 * 1024 ** 3:
                files[str(p.relative_to(a.out))] = dict(bytes=st.st_size, sha256=None)
                continue
            key = (st.st_dev, st.st_ino)
            if key not in seen:
                seen[key] = dict(sha256=sha(p), bytes=st.st_size)
            files[str(p.relative_to(a.out))] = seen[key]
        receipt['files'] = files
        (a.out / 'receipt.json').write_text(json.dumps(receipt, indent=2) + '\n')


def prev_layer(layer):
    names = list(LAYERS)
    i = names.index(layer)
    return names[i - 1] if i else None


def _predict_n2(a, parity):
    """sum N_J^2 of the n6 SrD and full-SD lists, from rcsfgenerate in a scratch dir (seconds)."""
    d = a.out / f'n6_{parity}_sizing'
    d.mkdir()
    timed(a.grasp_bin / 'rcsfgenerate', gen_stdin(REFS[parity], LAYERS['n6']['active'], 2), d,
          BUDGET['rcsfgenerate'], MEM_CAP_BYTES)
    srd_filter(d / 'rcsf.out', d / 'srd.c', set(_upto('n6')))
    full = sum_n2(S0.blocks(d / 'rcsf.out'))
    srd = sum_n2(S0.blocks(d / 'srd.c'))
    (d / 'rcsf.out').unlink()
    (d / 'srd.c').unlink()
    return srd, full


if __name__ == '__main__':
    main()
