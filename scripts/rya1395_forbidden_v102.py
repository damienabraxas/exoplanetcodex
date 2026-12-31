"""RYA-1395 v102: [O I] forbidden lines (M1, E2) from v91c, THE O I model (Sirius only). HOLD, report only.

Declared on RYA-1395 before launch.

v91c is the n6 RCI (Breit + QED) on the v89 'fd' orbitals. Its even-parity CI holds 1,004,617 CSFs in six J
blocks (J = 0..5, 45 levels). The forbidden lines of interest (630.0, 636.4, 557.7, 297.2, 295.9 nm, the 63 and
146 um fine-structure lines) all sit inside 2p4 (J <= 2). M1 and E2 between J <= 2 levels need only the J = 0, 1, 2
blocks (462,448 CSFs, 31 levels). Their angular cost is what the run pays for, so the CI is TRIMMED to those blocks:

    state.c:  the file up to the third block separator (byte prefix of the original);
    state.cm: G92MIX header recounted (NCFTOT, NVECTOT, NVECSIZ, NBLOCK = 3); the block records byte-copied.

No vector is changed. Then rbiotransform + rtransition M1,E2 on lower = upper (GRASP's MRGCSL merges the two
identical lists, as in the November forbidden ladder).

Gates (the first failure stops the run; everything is kept):
  (a) trimming: the blocks kept are 2J+1 = 1, 3, 5 in order; the .c prefix carries exactly their CSF counts;
      every kept .cm record is byte-identical to the original's;
  (b) CONTROL before production, on the v97 joint-core n3 even MCDHF (21,088 CSFs, the same six-block structure):
      rtransition M1,E2 on the full file and on the trimmed file. Every J <= 2 channel must agree to 1e-9 relative,
      in both gauges; the full run has no J <= 2 channel the trimmed run lacks, and vice versa;
  (c) production: every printed record parsed; the two identical directions agree (kept once, never summed);
      every rate finite and non-negative; the five 2p4 levels found by leading label.

Output: forbidden_v91c.csv (every M1/E2 channel among the 31 levels, model energies, both gauges for E2, leading
LSJ labels) and receipt.json. The comparison with NIST / Froese Fischer & Tachiev / Storey & Zeippen and with
measurements is a separate report, at NIST energies (A_M1 ~ sigma^3, A_E2 ~ sigma^5).

One niced process; 72 h budget per native command.
"""
import argparse
import csv
import json
import math
import platform
import re
import shutil
import struct
import sys
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from rya1354_rci_feasibility import MEM_CAP_BYTES, timed  # noqa: E402
from rya1354_solver_smoke import sha  # noqa: E402

SCHEMA = 'rya1395.forbidden-v102'
BUDGET = 259200
KEEP_2J1 = (1, 3, 5)
OPERATORS = 'M1,E2'
SAME_J = 'n\nn\n'   # getrmp: 'M1/E2 only between levels with different J?' -> no (1D2 -> 3P2 is same J)
NUM = r'[\d.D+\-E]+'
RECORD = re.compile(rf'^\s*f([12])\s+(\d+)\s+(\d+)\s+\+\s+f([12])\s+(\d+)\s+(\d+)\s+\+\s+({NUM})\s+([CM])\s+({NUM})\s+({NUM})\s+({NUM})', re.M)
BABUSHKIN = re.compile(rf'\s+B\s+({NUM})\s+({NUM})\s+({NUM})')
SECTION = re.compile(r'(Electric|Magnetic) 2\*\*\(\s*(\d+)\)-pole transitions')
GROUND_LABEL = re.compile(r'1s\(2\)\.2s\(2\)\.2p\(4\)_(\w+)')
GROUND = {('2', '3P'), ('1', '3P'), ('0', '3P'), ('2', '1D'), ('0', '1S')}


def fortran_records(path):
    data, out, i = path.read_bytes(), [], 0
    while i < len(data):
        n = struct.unpack('<i', data[i:i + 4])[0]
        if n <= 0 or struct.unpack('<i', data[i + 4 + n:i + 8 + n])[0] != n:
            raise ValueError(f'{path.name}: not a plain sequential unformatted record at byte {i}')
        out.append(data[i + 4:i + 4 + n])
        i += 8 + n
    return out


def pack(rec):
    return struct.pack('<i', len(rec)) + rec + struct.pack('<i', len(rec))


def trim(src_c, src_m, dst_c, dst_m):
    """Gate (a). Returns the kept block table."""
    recs = fortran_records(src_m)
    if recs[0][:6] != b'G92MIX':
        raise ValueError('gate (a): not a G92MIX mixing file')
    nelec, ncftot, nw, nvectot, nvecsiz, nblock = struct.unpack('<6i', recs[1])
    if len(recs) != 2 + 4 * nblock:
        raise ValueError('gate (a): record count does not match NBLOCK')
    blocks = []
    for b in range(nblock):
        r = recs[2 + 4 * b:6 + 4 * b]
        nb, ncf, nev, jp, ip = struct.unpack('<5i', r[0][:20])
        if len(r[3]) != 8 * ncf * nev or len(r[1]) != 4 * nev:
            raise ValueError('gate (a): block record sizes inconsistent')
        blocks.append(dict(nb=nb, ncf=ncf, nev=nev, two_j_plus_1=jp, parity=ip, recs=r))
    if sum(b['ncf'] for b in blocks) != ncftot or sum(b['nev'] for b in blocks) != nvectot:
        raise ValueError('gate (a): header totals do not match the blocks')
    kept = blocks[:len(KEEP_2J1)]
    if tuple(b['two_j_plus_1'] for b in kept) != KEEP_2J1:
        raise ValueError(f'gate (a): first blocks are 2J+1 {[b["two_j_plus_1"] for b in kept]}, not {KEEP_2J1}')
    head = struct.pack('<6i', nelec, sum(b['ncf'] for b in kept), nw, sum(b['nev'] for b in kept),
                       sum(b['ncf'] * b['nev'] for b in kept), len(kept))
    with dst_m.open('xb') as f:
        f.write(pack(recs[0]) + pack(head))
        for b in kept:
            for r in b['recs']:
                f.write(pack(r))
    # .c: 5 header lines, 3-line CSF records, ' *' between blocks
    lines = src_c.read_text().splitlines(keepends=True)
    seps = [i for i, s in enumerate(lines) if i >= 5 and s.lstrip().startswith('*')]
    if len(seps) != nblock - 1:
        raise ValueError('gate (a): CSF list block count differs from the mixing file')
    end = seps[len(kept) - 1]
    bounds = [5] + [s + 1 for s in seps[:len(kept) - 1]] + [end]
    counts = [(bounds[k + 1] - bounds[k] - (1 if k < len(kept) - 1 else 0)) // 3 for k in range(len(kept))]
    if counts != [b['ncf'] for b in kept]:
        raise ValueError(f'gate (a): CSF counts {counts} differ from mixing-file counts')
    dst_c.write_text(''.join(lines[:end]))
    if not src_c.read_bytes().startswith(dst_c.read_bytes()):
        raise ValueError('gate (a): trimmed CSF list is not a byte prefix of the original')
    back = fortran_records(dst_m)
    if any(x != y for x, y in zip(back[2:], recs[2:2 + 4 * len(kept)])) or len(back) != 2 + 4 * len(kept):
        raise ValueError('gate (a): kept mixing records not byte-identical')
    return [{k: v for k, v in b.items() if k != 'recs'} for b in blocks], counts


def conv(v):
    return float(v.replace('D', 'E'))


def parse(path):
    """Gate (c) parse: {(op, up, uj, lo, lj): row}, directions checked equal and kept once."""
    text = path.read_text()
    parts = SECTION.split(text)
    out = {}
    for i in range(1, len(parts), 3):
        kind, k, body = parts[i:i + 3]
        op = ('E' if kind == 'Electric' else 'M') + k
        found = list(RECORD.finditer(body))
        if len(found) != len(re.findall(r'^\s*f[12]\s+\d', body, re.M)):
            raise ValueError(f'gate (c): unparsed record in {path.name} {op}')
        for m in found:
            _, u, uj, _, lo, lj, en, gauge, a, gf, s = m.groups()
            b = BABUSHKIN.match(body[m.end():])
            if op.startswith('E') and b is None:
                raise ValueError(f'gate (c): {op} record without Babushkin gauge')
            row = dict(operator=op, upper_pos=int(u), upper_J=int(uj), lower_pos=int(lo), lower_J=int(lj),
                       model_sigma_cm1=conv(en), A_first_s1=conv(a), gf_first=conv(gf), S_first=conv(s),
                       first_gauge=gauge,
                       A_B_s1=conv(b.group(1)) if b else None, gf_B=conv(b.group(2)) if b else None,
                       S_B=conv(b.group(3)) if b else None)
            vals = [v for v in (row['A_first_s1'], row['A_B_s1']) if v is not None]
            if not all(math.isfinite(v) and v >= 0 for v in vals) or row['model_sigma_cm1'] <= 0:
                raise ValueError(f'gate (c): invalid rate {row}')
            key = (op, row['upper_pos'], row['upper_J'], row['lower_pos'], row['lower_J'])
            if key in out and out[key] != row:
                raise ValueError(f'gate (c): directions disagree for {key}; refuse averaging')
            out[key] = row
    if not out:
        raise ValueError(f'gate (c): no M1/E2 records in {path.name}')
    return out


def labels(path):
    """{(J, pos): (leading configuration+term string, weight)} from a .lsj.lbl file."""
    out, lines = {}, path.read_text().splitlines()
    head = re.compile(r'^\s*(\d+)\s+(\d+)\s+([+-])\s+(-?[\d.]+)\s+([\d.]+)%')
    for i, s in enumerate(lines):
        m = head.match(s)
        if m and i + 1 < len(lines):
            comp = lines[i + 1].split()
            out[(int(m.group(2)), int(m.group(1)))] = (comp[-1], float(comp[1]) if len(comp) > 2 else None)
    return out


def transition(a, receipt, name, src, ext, trimmed):
    out = a.out / name
    out.mkdir()
    for tag in ('lower', 'upper'):
        if trimmed:
            table, counts = trim(src / 'state.c', src / f'state.{ext}', out / f'{tag}.c', out / f'{tag}.{ext}')
        else:
            shutil.copyfile(src / 'state.c', out / f'{tag}.c')
            shutil.copyfile(src / f'state.{ext}', out / f'{tag}.{ext}')
        shutil.copyfile(src / 'state.w', out / f'{tag}.w')
    shutil.copyfile(src / 'isodata', out / 'isodata')
    ci = 'y' if ext == 'cm' else 'n'
    steps = {}
    for exe, stdin in (('rbiotransform', f'y\n{ci}\nlower\nupper\ny\n'),
                       ('rtransition', f'y\n{ci}\nlower\nupper\n{OPERATORS}\n{SAME_J}')):
        steps[exe] = timed(a.grasp_bin / exe, stdin, out, BUDGET, MEM_CAP_BYTES)
        save(a, receipt)
    if 'Normal orbital ordering' not in (out / 'rbiotransform.stdout').read_text():
        raise ValueError(f'{name}: rbiotransform did not report normal orbital ordering')
    result = out / ('lower.upper.ct' if ext == 'cm' else 'lower.upper.t')
    rows = parse(result)
    receipt['stages'][name] = dict(source=str(src), trimmed=trimmed, steps=steps, channels=len(rows),
                                   blocks=table if trimmed else None)
    save(a, receipt)
    return rows


def control(full, cut):
    """Gate (b)."""
    low = {k: v for k, v in full.items() if k[2] <= 2 and k[4] <= 2}
    if set(low) != set(cut):
        raise ValueError(f'gate (b): channel sets differ: {len(set(low) - set(cut))} full-only, {len(set(cut) - set(low))} trimmed-only')
    worst = 0.
    for k, r in cut.items():
        for f in ('A_first_s1', 'A_B_s1', 'model_sigma_cm1'):
            x, y = low[k][f], r[f]
            if x is None and y is None:
                continue
            d = abs(x - y) / max(abs(x), abs(y), 1e-300)
            worst = max(worst, d)
    if worst > 1e-9:
        raise ValueError(f'gate (b): trimmed differs from full by {worst:.3e} relative')
    return dict(channels_J_le_2=len(cut), channels_full=len(full), max_rel_diff=worst)


def save(a, receipt):
    (a.out / 'receipt.json').write_text(json.dumps(receipt, indent=2, default=str) + '\n')


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--grasp-bin', type=Path, required=True)
    ap.add_argument('--v91c', type=Path, required=True, help='runs/rci_n6_v91c (even/state.{c,cm,w}, isodata)')
    ap.add_argument('--control', type=Path, required=True, help='runs/layers_joint_core_v97/n3_even')
    ap.add_argument('--out', type=Path, required=True)
    ap.add_argument('--declared', required=True)
    a = ap.parse_args()
    if platform.node().lower().split('.')[0] != 'sirius':
        raise RuntimeError('Solver calculations belong on Sirius')
    a.grasp_bin = a.grasp_bin.resolve()
    a.out.mkdir(parents=True, exist_ok=False)
    shutil.copyfile(Path(__file__), a.out / Path(__file__).name)
    receipt = dict(schema=SCHEMA, status='RUNNING', scientific_admission='HOLD', adoption_allowed=False,
                   declared=a.declared, started_utc=datetime.now(timezone.utc).isoformat(),
                   operators=OPERATORS, kept_2J_plus_1=KEEP_2J1, stages={})
    try:
        even = a.v91c / 'even'
        for p in (even / 'state.c', even / 'state.cm', even / 'state.w', even / 'isodata',
                  a.control / 'state.c', a.control / 'state.m', a.control / 'state.w', a.control / 'isodata'):
            if not p.is_file():
                raise FileNotFoundError(p)
        receipt['inputs'] = {str(p): sha(p) for p in (even / 'state.cm', even / 'state.w',
                                                    a.control / 'state.m', a.control / 'state.w')}
        save(a, receipt)
        full = transition(a, receipt, 'control_n3_full', a.control, 'm', False)
        cut = transition(a, receipt, 'control_n3_trimmed', a.control, 'm', True)
        receipt['gate_b'] = control(full, cut)
        save(a, receipt)
        rows = transition(a, receipt, 'v91c_M1E2', even, 'cm', True)
        lab = labels(even / 'state.lsj.lbl')
        found = set()
        with (a.out / 'forbidden_v91c.csv').open('w', newline='') as f:
            w = csv.writer(f)
            w.writerow(['operator', 'upper_J', 'upper_pos', 'upper_label', 'lower_J', 'lower_pos', 'lower_label',
                        'model_sigma_cm1', 'A_first_s1', 'first_gauge', 'A_B_s1', 'gf_first', 'gf_B'])
            for k, r in sorted(rows.items()):
                ul, ll = lab.get((r['upper_J'], r['upper_pos'])), lab.get((r['lower_J'], r['lower_pos']))
                if ul is None or ll is None:
                    raise ValueError(f'gate (c): no lsj label for {k}')
                for j, (s, _) in ((r['upper_J'], ul), (r['lower_J'], ll)):
                    m = GROUND_LABEL.fullmatch(s)
                    if m:
                        found.add((str(j), m.group(1)))
                w.writerow([r['operator'], r['upper_J'], r['upper_pos'], ul[0], r['lower_J'], r['lower_pos'], ll[0],
                            r['model_sigma_cm1'], r['A_first_s1'], r['first_gauge'], r['A_B_s1'], r['gf_first'], r['gf_B']])
        receipt['ground_levels_found'] = sorted(found)
        if not GROUND <= found:
            raise ValueError(f'gate (c): 2p4 levels missing by label: {GROUND - found}')
        receipt['status'] = 'FORBIDDEN_V102_COMPLETED_REVIEW_REQUIRED'
    except Exception as exc:
        receipt.update(status='FAILED_RETAINED', error=f'{type(exc).__name__}: {exc}')
        raise
    finally:
        receipt['finished_utc'] = datetime.now(timezone.utc).isoformat()
        save(a, receipt)


if __name__ == '__main__':
    main()
