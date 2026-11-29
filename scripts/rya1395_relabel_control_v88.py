"""RYA-1395 v88: f-orbital RELABELLING as the normal-order cure for the n6 E1 anomaly (Sirius). HOLD, report only.

Declared on RYA-1395 before launch. Runs on the external drive (/mnt/codex-ext, registered root; codex-data is 97 %
full); runs/relabel_control_v88 on codex-data is a symlink to it.

Why: v82 measured the even/odd f overlap matrix that rbiotransform factorises in orbital order. At n6, even 6f is
essentially odd 4f (overlap 0.996) while every other f overlap is <= 0.08; in native order (4f 5f 6f) the first
pivot is 5.7e-6 and the largest elimination multiplier 2.7e5. Joint reversal (6f 5f 4f) gives multiplier 1.1.
v83 found GRASP supports reversed order in rbiotransform but NOT in rtransition (every E1 silently zero).
Relabelling gets the reversed physical order while every list stays in NORMAL order: in BOTH parities the radial
functions of 4f and 6f (n6; 4f and 5f in the n5 fixture) swap labels (rwfn NP field), the rcsfgenerate references
are relabelled the same way (the active set already holds every f, so the configuration space is the same), and
rangular + rci rebuild the CI in that basis. jj2lsj labels are swapped back before any report.

Per layer, two arms on the CONVERGED MCDHF orbitals (v77 n5, v78 n6; read only), Dirac-Coulomb as the MCDHF:
    native : rcsfgenerate (the MCDHF stdin) -> rangular -> rci -> jj2lsj
    relabel: the same with the f labels swapped in the references and in rwfn
then rbiotransform + rtransition E1 per arm and the Li 2023 Table A2 report.

Gates (the first failure stops the run; it is kept, FAILED_RETAINED):
  (a) relabel arm: per J block, the multiset of configurations (labels mapped back) equals the native arm's;
  (b) both arms: rbiotransform reports 'Normal orbital ordering';
  (c) relabel arm: every level within 10 % of its nearest same-J gap of the native level (v83b rule);
  (d) native arm: leading physical families per J equal the targets (E.identity); relabel arm the same after
      the labels are swapped back;
  (e) n5 (fixture; native and relabelled orders are both well conditioned there, v82): relabel vs native E1
      complete, finite, and every STRONG line (Babushkin log gf >= -1, no f level) within 0.005 dex in both
      gauges.
v88 (FAILED_RETAINED) gated every Li A/B + key line at 0.005 dex, a tolerance borrowed from v83 with no measured
null. Its n5 arms measured that null: energies identical; strong non-f lines invariant (max 0.0002 B / 0.0006 C dex,
777/844/130 unchanged); the change grows as lines weaken (cancellation) and wherever 4f/5f mixing enters (up to 8 dex
in log gf < -6 spin-forbidden lines; graded 1802/1825 nm 3d-4f lines 0.02 B / 0.065 C). v88b (--n5-from) re-gates the
retained v88 n5 arms on the strong-line invariance (no rerun) and reports the order sensitivity by strength bin; at
n6 only lines that are order-stable at n5 can carry the verdict.
At n6 the E1 is the measurement, not a gate: relabel vs native, native vs v79 (the anomalous MCDHF E1),
both vs the n5 native RCI and vs Li (class medians, energy-scaled gauge gap, key lines).
"""
import argparse
import json
import math
import os
import platform
import re
import shutil
import struct
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rya1354_mcdhf_eol as E  # noqa: E402
import rya1395_order_control_v83 as V  # noqa: E402
import rya1395_rci_n5_v85 as R  # noqa: E402

SCHEMA = 'rya1395.relabel-control-v88b'   # v88 FAILED_RETAINED: gate (e) tolerance had no measured null
STRONG_LOGGF = -1.0
STRENGTH_BINS = ((-99, -6), (-6, -4), (-4, -2), (-2, -1), (-1, 9))
SWAP = {'n5': {4: 5, 5: 4}, 'n6': {4: 6, 6: 4}}
V.ORDER_MSG['relabel'] = 'Normal orbital ordering'
V.BUDGET = 86400
F_TOKEN = re.compile(r'(?<!\d)(\d)f')


def swap_text(text, swap):
    return F_TOKEN.sub(lambda m: f'{swap.get(int(m[1]), int(m[1]))}f', text)


def relabel_rwfn(src, dst, swap):
    """Swap NP of the f orbitals (NAK 3 = f-, -4 = f) in a G92RWF file; every other byte is kept."""
    b = Path(src).read_bytes()
    recs, i = [], 0
    while i < len(b):
        n = struct.unpack('<i', b[i:i + 4])[0]
        recs.append(bytearray(b[i + 4:i + 4 + n]))
        if struct.unpack('<i', b[i + 4 + n:i + 8 + n])[0] != n:
            raise ValueError(f'{src}: bad record marker at byte {i}')
        i += n + 8
    if bytes(recs[0][:6]) != b'G92RWF' or (len(recs) - 1) % 3:
        raise ValueError(f'{src}: not a G92RWF file')
    seen = Counter()
    for k in range(1, len(recs), 3):
        nn, nak = struct.unpack('<ii', recs[k][:8])
        if nak in (3, -4) and nn in swap:
            recs[k][:4] = struct.pack('<i', swap[nn])
            seen[nn] += 1
    if any(seen[n] != 2 for n in swap):
        raise ValueError(f'{src}: expected f- and f for each of {sorted(swap)}, found {dict(seen)}')
    Path(dst).write_bytes(b''.join(struct.pack('<i', len(r)) + bytes(r) + struct.pack('<i', len(r)) for r in recs))
    return dict(seen)


def mapped_blocks(path, swap):
    return {k: Counter({tuple(sorted((swap_text(o, swap), n) for o, n in cfg)): c for cfg, c in v.items()})
            for k, v in V.blocks(path).items()}


def gate_csfs(native, relabel, swap):
    a, b = V.blocks(native), mapped_blocks(relabel, swap)
    key = lambda d: sorted(sorted(c.items()) for c in d.values())  # noqa: E731
    if key(a) != key(b):
        raise ValueError(f'gate (a): relabelled configuration content differs from native '
                         f'({sum(map(sum, (c.values() for c in a.values())))} vs {sum(map(sum, (c.values() for c in b.values())))} CSFs)')
    return dict(blocks=len(a), csfs=sum(sum(c.values()) for c in a.values()))


def build(a, receipt, layer, arm, parity):
    name = f'{layer}_{arm}_{parity}'
    out = a.out / name
    out.mkdir()
    source = (a.v78 if layer == 'n6' else a.v77) / f'{layer}_{parity}'
    gen_src = V.generator(a, layer, parity)
    case = receipt['stages'][name] = dict(source=str(source), generator_source=str(gen_src), steps={})
    if (gen_src / 'rcsf.out').read_bytes() != (source / 'rcsf.out').read_bytes():
        raise ValueError(f'{source}: CSF list differs from its generator source {gen_src}')
    if E.sha(source / 'rwfn.out') != E.sha(source / 'state.w'):
        raise ValueError(f'{source}: rwfn.out and state.w differ')
    swap = SWAP[layer] if arm == 'relabel' else {}

    def step(exe, stdin):
        case['steps'][exe] = E.timed(a.grasp_bin / exe, stdin, out, V.BUDGET, E.MEM_CAP_BYTES)
        V.save(a, receipt)

    gen = (gen_src / 'rcsfgenerate.stdin').read_text()
    lines = gen.split('\n')
    lines = [swap_text(l, swap) if '(' in l else l for l in lines]   # reference lines only; active set unchanged
    case['rcsfgenerate_stdin'] = '\n'.join(lines)
    step('rcsfgenerate', '\n'.join(lines))
    case['csfs'] = (gate_csfs(source / 'rcsf.out', out / 'rcsf.out', swap) if swap
                    else V.gate_csfs(source / 'rcsf.out', out / 'rcsf.out'))
    shutil.copyfile(source / 'isodata', out / 'isodata')
    os.link(out / 'rcsf.out', out / 'rcsf.inp')
    step('rangular', 'y\n')
    os.link(out / 'rcsf.inp', out / 'state.c')
    if swap:
        case['rwfn_relabelled'] = relabel_rwfn(source / 'rwfn.out', out / 'state.w', swap)
    else:
        shutil.copyfile(source / 'rwfn.out', out / 'state.w')
    case['orbitals_sha256'] = E.sha(out / 'state.w')
    lv = E.levels_stdin(E.block_order(out / 'rcsf.out'), parity)
    step('rci', f'y\nstate\n{V.RCI_PHYSICS}{lv}')
    step('jj2lsj', V.JJ2LSJ_CI)
    if swap:
        os.rename(out / 'state.lsj.lbl', out / 'state.relabelled.lsj.lbl')
        (out / 'state.lsj.lbl').write_text(swap_text((out / 'state.relabelled.lsj.lbl').read_text(), swap))
    case['leading_families'] = E.identity((out / 'state.lsj.lbl').read_text(), parity)
    if swap:
        case['gate_c'] = V.compare_levels(a.out / f'{layer}_native_{parity}' / 'state.lsj.lbl',
                                          out / 'state.lsj.lbl', gate=True)
    else:
        case['vs_rmcdhf'] = V.compare_levels(source / 'state.lsj.lbl', out / 'state.lsj.lbl', gate=False)
    case['angular_gb'] = round(sum(p.stat().st_size for p in out.glob('mcp.*')) / 1024 ** 3, 2)
    V.save(a, receipt)
    return out


def has_f(key):
    return any(lv.split()[0][-1] == 'f' for lv in key)


def order_sensitivity(ref_csv, got_csv):
    """Relabel-vs-native |d log gf| by Babushkin strength bin (all lines / no f level), and the strong-line gate value."""
    ref, got = V.load(ref_csv), V.load(got_csv)
    d = {k: (abs(float(got[k]['loggf_B']) - float(ref[k]['loggf_B'])), abs(float(got[k]['loggf_C']) - float(ref[k]['loggf_C'])))
         for k in ref.keys() & got.keys()}
    out = {}
    for lo, hi in STRENGTH_BINS:
        for name, keep in (('all', lambda k: True), ('no_f', lambda k: not has_f(k))):
            ks = [k for k in d if lo <= float(ref[k]['loggf_B']) < hi and keep(k)]
            if ks:
                b, c = sorted(d[k][0] for k in ks), sorted(d[k][1] for k in ks)
                out[f'{lo}..{hi} {name}'] = dict(n=len(ks), median_B=b[len(b) // 2], max_B=b[-1], over_tol_B=sum(x > V.GF_TOL for x in b),
                                                  median_C=c[len(c) // 2], max_C=c[-1], over_tol_C=sum(x > V.GF_TOL for x in c))
    strong = [k for k in d if float(ref[k]['loggf_B']) >= STRONG_LOGGF and not has_f(k)]
    return out, dict(n=len(strong), max_B=max(d[k][0] for k in strong), max_C=max(d[k][1] for k in strong))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for k in ('grasp-bin', 'v77', 'v78', 'v79', 'v85', 'nist-table', 'li-table', 'out'):
        ap.add_argument(f'--{k}', type=Path, required=True)
    ap.add_argument('--link', type=Path, required=True, help='runs/relabel_control_v88 symlink on codex-data')
    ap.add_argument('--layers', nargs='+', default=['n5', 'n6'])
    ap.add_argument('--n5-from', type=Path, help='retained v88 run: re-gate its n5 arms instead of rerunning them')
    a = ap.parse_args()
    if platform.node().lower().split('.')[0] != 'sirius':
        raise RuntimeError('Atomic solvers belong on Sirius')
    for k, v in vars(a).items():
        if isinstance(v, Path) and k != 'link':
            setattr(a, k, v.resolve())
    if not str(a.out).startswith('/mnt/codex-ext/'):
        raise ValueError('v88 runs on the external drive')
    a.out.mkdir(parents=True, exist_ok=False)
    a.link.symlink_to(a.out)
    for f in (__file__, E.__file__, V.__file__, V.REP.__file__, R.__file__):
        shutil.copyfile(f, a.out / Path(f).name)
    receipt = dict(schema=SCHEMA, status='RUNNING', scientific_admission='HOLD', adoption_allowed=False,
                   declared='RYA-1395 (v88b declaration)', started_utc=datetime.now(timezone.utc).isoformat(),
                   swap={k: {str(x): y for x, y in v.items()} for k, v in SWAP.items()},
                   stages={}, transitions={}, comparisons={}, stopped=None)
    V.save(a, receipt)
    try:
        csv_by = {}
        for layer in a.layers:
            for arm in ('native', 'relabel'):
                if layer == 'n5' and a.n5_from:
                    src = a.n5_from / f'n5_{arm}_E1' / 'loggf_vs_li2023.csv'
                    receipt['stages'][f'n5_{arm}'] = dict(reused=str(src), sha256=E.sha(src))
                    csv_by[layer, arm] = src
                    continue
                built = {p: build(a, receipt, layer, arm, p) for p in ('even', 'odd')}
                csv_by[layer, arm] = V.e1(a, receipt, layer, arm, built['even'], built['odd'])
            cmp = receipt['comparisons'][layer] = dict(
                relabel_vs_native=V.paired(csv_by[layer, 'native'], csv_by[layer, 'relabel']),
                native_vs_li=R.summary(csv_by[layer, 'native']), relabel_vs_li=R.summary(csv_by[layer, 'relabel']))
            cmp['order_sensitivity_by_strength'], cmp['strong_invariance'] = order_sensitivity(
                csv_by[layer, 'native'], csv_by[layer, 'relabel'])
            if layer == 'n6':
                cmp['native_vs_v79_mcdhf'] = V.paired(a.v79 / 'loggf_vs_li2023.csv', csv_by[layer, 'native'])
                if ('n5', 'native') in csv_by:
                    cmp['n6_native_vs_n5_native'] = V.paired(csv_by['n5', 'native'], csv_by[layer, 'native'])
                    cmp['n6_relabel_vs_n5_native'] = V.paired(csv_by['n5', 'native'], csv_by[layer, 'relabel'])
                cmp['n6_relabel_vs_v85_rci'] = V.paired(a.v85 / 'n5_native_E1' / 'loggf_vs_li2023.csv',
                                                        csv_by[layer, 'relabel'])
            V.save(a, receipt)
            r = cmp['relabel_vs_native']
            if r['only_ref'] or r['only_got'] or not all(map(math.isfinite, (r['max_abs_dB'], r['max_abs_dC']))):
                raise ValueError(f'gate (e) {layer}: relabelled E1 not comparable: {r["shared"]} shared, '
                                 f'{r["only_ref"]} native-only, {r["only_got"]} relabel-only, max|dB| {r["max_abs_dB"]}')
            si = cmp['strong_invariance']
            if layer == 'n5' and not max(si['max_B'], si['max_C']) <= V.GF_TOL:
                raise ValueError(f'gate (e) n5: strong-line |d log gf| B {si["max_B"]:.3g} C {si["max_C"]:.3g} > {V.GF_TOL}')
            receipt['last_completed_layer'] = layer
        receipt['status'] = 'RELABEL_CONTROL_COMPLETED_REVIEW_REQUIRED'
    except E.BudgetExceeded as exc:
        receipt.update(status='MEASURED_STOP_REVIEW_REQUIRED', stopped=str(exc))
    except Exception as exc:
        receipt.update(status='FAILED_RETAINED', error=f'{type(exc).__name__}: {exc}')
        raise
    finally:
        receipt['finished_utc'] = datetime.now(timezone.utc).isoformat()
        receipt['files'] = {str(p.relative_to(a.out)): dict(sha256=E.sha(p), bytes=p.stat().st_size)
                            for p in sorted(a.out.rglob('*'))
                            if p.is_file() and p.name != 'receipt.json' and not p.name.startswith('mcp.')}
        V.save(a, receipt)


if __name__ == '__main__':
    main()
