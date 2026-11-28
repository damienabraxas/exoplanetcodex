"""RYA-1395 v86: the v85 n5 RCI with Breit + QED (Sirius). HOLD, report only.

Declared on RYA-1395 before launch. Identical to v85 (runs/rci_n5_v85) in CSF lists, orbitals and angular
data; ONLY the rci Hamiltonian changes (Li 2023 includes the Breit interaction and leading QED in the RCI):
    transverse photon (Breit) on, frequencies scaled to the static limit (factor 1e-6, as v52);
    vacuum polarisation on; self-energy on for orbitals n <= 2 (the physical core; correlation orbitals
    have no hydrogenic self-energy meaning); normal and specific mass shift off (as v85).
The v85 Coulomb angular files (mcp.*) are made read-only and hard-linked (no copy, no new disk); rci only
reads them (rangular is not rerun). Their sizes and mtimes are checked unchanged after rci.

Gates (the first failure stops the run; FAILED_RETAINED):
  (a) state.c, state.w, isodata are byte-identical to v85 (sha256 against the v85 receipt / files);
  (b) v85 mcp.* unchanged after rci (size, mtime);
  (c) identity: leading physical families per J equal the targets (E.identity);
  (d) rbiotransform normal ordering; (e) E1 complete and finite (every v77 n5 transition, no extra).
Reported: Breit+QED shifts vs v85 per level; E1 vs v85, vs v77 n5 and vs Li (by class, gauges, key lines).
"""
import argparse
import json
import math
import os
from pathlib import Path
import platform
import shutil
import stat
import sys
from datetime import datetime, timezone

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rya1354_mcdhf_eol as E  # noqa: E402
import rya1395_order_control_v83 as V  # noqa: E402
import rya1395_rci_n5_v85 as R  # noqa: E402

SCHEMA = 'rya1395.rci-breit-qed-v86'
QED_NMAX = 2
RCI_BREIT_QED = f'y\ny\n1.d-6\ny\nn\nn\ny\n{QED_NMAX}\n'   # transverse, scale freq, factor, VP, NMS, SMS, SE, SE n<=
BUDGET_RCI = 172800
V.BUDGET = 172800


def build(a, receipt, parity, v85):
    src = a.v85 / parity
    out = a.out / parity
    out.mkdir()
    case = receipt['stages'][parity] = dict(steps={})
    for name in ('rcsf.inp', 'state.w', 'isodata'):
        shutil.copyfile(src / name, out / ('state.c' if name == 'rcsf.inp' else name))
    if E.sha(out / 'state.c') != v85['stages'][parity]['list_sha256']:
        raise ValueError(f'gate (a) {parity}: CSF list differs from v85')
    if E.sha(out / 'state.w') != v85['stages'][parity]['orbitals_sha256']:
        raise ValueError(f'gate (a) {parity}: orbitals differ from v85')
    if E.sha(out / 'isodata') != E.sha(src / 'isodata'):
        raise ValueError(f'gate (a) {parity}: isodata differs from v85')
    mcp = sorted(src.glob('mcp.*'))
    if not mcp:
        raise ValueError(f'{src}: no angular files')
    before = {}
    for p in mcp:
        p.chmod(p.stat().st_mode & ~(stat.S_IWUSR | stat.S_IWGRP | stat.S_IWOTH))
        os.link(p, out / p.name)
        before[p.name] = (p.stat().st_size, p.stat().st_mtime_ns)
    case['angular_linked_from_v85'] = {k: v[0] for k, v in before.items()}
    lv = E.levels_stdin(E.block_order(out / 'state.c'), parity)
    case['steps']['rci'] = E.timed(a.grasp_bin / 'rci', f'y\nstate\n{RCI_BREIT_QED}{lv}', out, BUDGET_RCI, E.MEM_CAP_BYTES)
    V.save(a, receipt)
    after = {p.name: (p.stat().st_size, p.stat().st_mtime_ns) for p in mcp}
    if after != before:
        raise ValueError(f'gate (b) {parity}: v85 angular files changed during rci')
    case['steps']['jj2lsj'] = E.timed(a.grasp_bin / 'jj2lsj', V.JJ2LSJ_CI, out, 3600, E.MEM_CAP_BYTES)
    case['leading_families'] = E.identity((out / 'state.lsj.lbl').read_text(), parity)
    case['vs_v85'] = V.compare_levels(src / 'state.lsj.lbl', out / 'state.lsj.lbl', gate=False)
    case['energy_shift_vs_v85'] = R.shifts(src / 'state.lsj.lbl', out / 'state.lsj.lbl')
    V.save(a, receipt)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for k in ('grasp-bin', 'v77', 'v85', 'nist-table', 'li-table', 'out'):
        ap.add_argument(f'--{k}', type=Path, required=True)
    a = ap.parse_args()
    if platform.node().lower().split('.')[0] != 'sirius':
        raise RuntimeError('Atomic solvers belong on Sirius')
    for k, v in vars(a).items():
        setattr(a, k, v.resolve())
    v85 = json.loads((a.v85 / 'receipt.json').read_text())
    if v85['status'] != 'RCI_COMPLETED_REVIEW_REQUIRED':
        raise ValueError('v85 is not complete')
    a.out.mkdir(parents=True, exist_ok=False)
    for f in (__file__, E.__file__, V.__file__, V.REP.__file__, R.__file__):
        shutil.copyfile(f, a.out / Path(f).name)
    receipt = dict(schema=SCHEMA, status='RUNNING', scientific_admission='HOLD', adoption_allowed=False,
                   declared='RYA-1395 (v86 declaration)', started_utc=datetime.now(timezone.utc).isoformat(),
                   rci_physics=dict(transverse=True, frequency_scale=1e-6, vacuum_polarisation=True, nms=False,
                                    sms=False, self_energy=True, self_energy_n_max=QED_NMAX),
                   stages={}, transitions={}, comparisons={}, stopped=None)
    V.save(a, receipt)
    try:
        built = {p: build(a, receipt, p, v85) for p in ('even', 'odd')}
        csv86 = V.e1(a, receipt, 'n5', 'native', built['even'], built['odd'])
        csv85 = a.v85 / 'n5_native_E1' / 'loggf_vs_li2023.csv'
        csv77 = a.v77 / 'n5_E1' / 'loggf_vs_li2023.csv'
        cmp = receipt['comparisons'] = dict(v86_vs_v85=V.paired(csv85, csv86), v86_vs_v77=V.paired(csv77, csv86),
                                            v85_vs_li=R.summary(csv85), v86_vs_li=R.summary(csv86))
        V.save(a, receipt)
        r = cmp['v86_vs_v85']
        if r['only_ref'] or r['only_got'] or not all(map(math.isfinite, (r['max_abs_dB'], r['max_abs_dC']))):
            raise ValueError(f'gate (e): E1 incomplete or non-finite: {r["shared"]} shared, {r["only_ref"]} v85-only, '
                             f'{r["only_got"]} v86-only, max|dB| {r["max_abs_dB"]}')
        receipt['status'] = 'RCI_COMPLETED_REVIEW_REQUIRED'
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
