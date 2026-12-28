"""RYA-1395 v102b: [O I] E2 from v91c, 1S0 (J=0) -> J=2 only: 557.7 and 295.9 nm (Sirius only). HOLD, report only.

Declared on RYA-1395 before launch. Follows v102, whose rtransition finished M1 (~58 h) and was killed at the
72 h budget in the E2 stage. The E2 lines that matter and that NIST lacks a measurement-grade value for are
1S0 -> 1D2 (557.7 nm) and 1S0 -> 3P2 (295.9 nm): J = 0 -> J = 2. So:

    lower = the v91c even CI cut to its J = 0 block (53,503 CSFs, 6 levels);
    upper = the v91c even CI cut to its J = 2 block (242,191 CSFs, 14 levels);
    rbiotransform + rtransition E2 (lower x upper only; about 1/14 of the v102 M1 CSF-pair work).

The cut keeps the chosen blocks' CSF lines and mixing records byte-for-byte (v102 trimmed only a prefix; here a
block can be picked from the middle) and recounts the G92MIX header. No vector changes.

Gates (the first failure stops the run; everything is kept):
  (a) each side holds exactly the one chosen block (2J+1 = 1 or 5), its CSF lines and mixing records
      byte-identical to the original's;
  (b) CONTROL before production on the v97 n3 even MCDHF: the same J0 x J2 cut must reproduce every J0 <-> J2 E2
      channel of v102's control_n3_full run (both gauges, 1e-9 relative), with the same channel set;
  (c) production: every record parsed; finite non-negative rates; 1S0 -> 1D2 and 1S0 -> 3P2 found by leading label.

Output: forbidden_e2_v91c.csv and receipt.json. The report (NIST energies, A_E2 ~ sigma^5; NIST; Slanger+2006
A(557.7)/A(297.2) = 9.8 +- 1.0; Gattinger) is separate. One niced process; 72 h budget per native command.
"""
import argparse
import csv
import json
import platform
import shutil
import struct
import sys
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rya1395_forbidden_v102 as F  # noqa: E402
from rya1354_rci_feasibility import MEM_CAP_BYTES, timed  # noqa: E402
from rya1354_solver_smoke import sha  # noqa: E402

SCHEMA = 'rya1395.forbidden-e2-v102b'
SIDES = {'lower': 1, 'upper': 5}   # 2J+1 of the one block each side keeps
STDIN_RTRANSITION = 'y\n{ci}\nlower\nupper\nE2\nn\n'   # getrmp: 'E2 only between levels with different J?' -> no


def pick(src_c, src_m, dst_c, dst_m, two_j_plus_1):
    """Gate (a): keep exactly the block with this 2J+1."""
    recs = F.fortran_records(src_m)
    nelec, ncftot, nw, nvectot, nvecsiz, nblock = struct.unpack('<6i', recs[1])
    if recs[0][:6] != b'G92MIX' or len(recs) != 2 + 4 * nblock:
        raise ValueError('gate (a): not a consistent G92MIX file')
    heads = [struct.unpack('<5i', recs[2 + 4 * b][:20]) for b in range(nblock)]
    hits = [b for b, h in enumerate(heads) if h[3] == two_j_plus_1]
    if len(hits) != 1:
        raise ValueError(f'gate (a): {len(hits)} blocks with 2J+1 = {two_j_plus_1}')
    b = hits[0]
    _, ncf, nev, _, _ = heads[b]
    kept = recs[2 + 4 * b:6 + 4 * b]
    with dst_m.open('xb') as f:
        f.write(F.pack(recs[0]) + F.pack(struct.pack('<6i', nelec, ncf, nw, nev, ncf * nev, 1)))
        for r in kept:
            f.write(F.pack(r))
    lines = src_c.read_text().splitlines(keepends=True)
    seps = [i for i, s in enumerate(lines) if i >= 5 and s.lstrip().startswith('*')]
    if len(seps) != nblock - 1:
        raise ValueError('gate (a): CSF list block count differs from the mixing file')
    starts, ends = [5] + [s + 1 for s in seps], seps + [len(lines)]
    body = lines[starts[b]:ends[b]]
    if len(body) != 3 * ncf:
        raise ValueError(f'gate (a): block {b + 1} has {len(body) / 3} CSFs in the list, {ncf} in the mixing file')
    dst_c.write_text(''.join(lines[:5] + body))
    back = F.fortran_records(dst_m)
    if len(back) != 6 or back[2:] != kept or dst_c.read_text().splitlines(keepends=True)[5:] != body:
        raise ValueError('gate (a): kept block not byte-identical')
    return dict(block=b + 1, two_j_plus_1=two_j_plus_1, ncf=ncf, nev=nev)


def transition(a, receipt, name, src, ext):
    out = a.out / name
    out.mkdir()
    blocks = {}
    for tag, jp in SIDES.items():
        blocks[tag] = pick(src / 'state.c', src / f'state.{ext}', out / f'{tag}.c', out / f'{tag}.{ext}', jp)
        shutil.copyfile(src / 'state.w', out / f'{tag}.w')
    shutil.copyfile(src / 'isodata', out / 'isodata')
    ci = 'y' if ext == 'cm' else 'n'
    steps = {}
    for exe, stdin in (('rbiotransform', f'y\n{ci}\nlower\nupper\ny\n'),
                       ('rtransition', STDIN_RTRANSITION.format(ci=ci))):
        steps[exe] = timed(a.grasp_bin / exe, stdin, out, F.BUDGET, MEM_CAP_BYTES)
        F.save(a, receipt)
    if 'Normal orbital ordering' not in (out / 'rbiotransform.stdout').read_text():
        raise ValueError(f'{name}: rbiotransform did not report normal orbital ordering')
    rows = F.parse(out / ('lower.upper.ct' if ext == 'cm' else 'lower.upper.t'))
    receipt['stages'][name] = dict(source=str(src), blocks=blocks, steps=steps, channels=len(rows))
    F.save(a, receipt)
    return rows


def control(ref, got):
    """Gate (b): v102 control_n3_full J0 <-> J2 E2 channels vs this cut."""
    want = {k: v for k, v in ref.items() if k[0] == 'E2' and {k[2], k[4]} == {0, 2}}
    if set(want) != set(got):
        raise ValueError(f'gate (b): channel sets differ: {sorted(set(want) ^ set(got))[:6]}')
    worst = 0.
    for k, r in got.items():
        for f in ('A_first_s1', 'A_B_s1', 'model_sigma_cm1'):
            x, y = want[k][f], r[f]
            worst = max(worst, abs(x - y) / max(abs(x), abs(y), 1e-300))
    if worst > 1e-9:
        raise ValueError(f'gate (b): cut differs from the full run by {worst:.3e} relative')
    return dict(channels=len(got), max_rel_diff=worst)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--grasp-bin', type=Path, required=True)
    ap.add_argument('--v91c', type=Path, required=True)
    ap.add_argument('--control', type=Path, required=True, help='runs/layers_joint_core_v97/n3_even')
    ap.add_argument('--control-ref', type=Path, required=True, help='v102 control_n3_full/lower.upper.t')
    ap.add_argument('--out', type=Path, required=True)
    ap.add_argument('--declared', required=True)
    a = ap.parse_args()
    if platform.node().lower().split('.')[0] != 'sirius':
        raise RuntimeError('Solver calculations belong on Sirius')
    a.grasp_bin = a.grasp_bin.resolve()
    a.out.mkdir(parents=True, exist_ok=False)
    shutil.copyfile(Path(__file__), a.out / Path(__file__).name)
    receipt = dict(schema=SCHEMA, status='RUNNING', scientific_admission='HOLD', adoption_allowed=False,
                   declared=a.declared, started_utc=datetime.now(timezone.utc).isoformat(), sides=SIDES, stages={})
    try:
        even = a.v91c / 'even'
        receipt['inputs'] = {str(p): sha(p) for p in (even / 'state.cm', even / 'state.w', a.control / 'state.m',
                                                    a.control / 'state.w', a.control_ref)}
        F.save(a, receipt)
        receipt['gate_b'] = control(F.parse(a.control_ref), transition(a, receipt, 'control_n3_J0xJ2', a.control, 'm'))
        F.save(a, receipt)
        rows = transition(a, receipt, 'v91c_E2_J0xJ2', even, 'cm')
        lab = F.labels(even / 'state.lsj.lbl')
        found = set()
        with (a.out / 'forbidden_e2_v91c.csv').open('w', newline='') as f:
            w = csv.writer(f)
            w.writerow(['operator', 'upper_J', 'upper_pos', 'upper_label', 'lower_J', 'lower_pos', 'lower_label',
                        'model_sigma_cm1', 'A_C_s1', 'A_B_s1', 'gf_C', 'gf_B'])
            for k, r in sorted(rows.items()):
                ul, ll = lab[(r['upper_J'], r['upper_pos'])], lab[(r['lower_J'], r['lower_pos'])]
                mu, ml = F.GROUND_LABEL.fullmatch(ul[0]), F.GROUND_LABEL.fullmatch(ll[0])
                if mu and ml:
                    found.add((mu.group(1) + str(r['upper_J']), ml.group(1) + str(r['lower_J'])))
                w.writerow([r['operator'], r['upper_J'], r['upper_pos'], ul[0], r['lower_J'], r['lower_pos'], ll[0],
                            r['model_sigma_cm1'], r['A_first_s1'], r['A_B_s1'], r['gf_first'], r['gf_B']])
        receipt['ground_channels_found'] = sorted(found)
        if not {('1S0', '1D2'), ('1S0', '3P2')} <= found:
            raise ValueError(f'gate (c): 557.7 / 295.9 channels not found by label: {sorted(found)}')
        receipt['status'] = 'FORBIDDEN_E2_V102B_COMPLETED_REVIEW_REQUIRED'
    except Exception as exc:
        receipt.update(status='FAILED_RETAINED', error=f'{type(exc).__name__}: {exc}')
        raise
    finally:
        receipt['finished_utc'] = datetime.now(timezone.utc).isoformat()
        F.save(a, receipt)


if __name__ == '__main__':
    main()
