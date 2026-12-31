"""RYA-1395 v91: weight-selected RCI on the n6 model, f + d relabelled, Breit + QED (Sirius root disk). HOLD, report only.

Declared on RYA-1395 before launch, with the v90 sizes (runs/rci_sizing_v90). Ryan chose the Sirius root disk
(11-30): the even angular data (~91 GB estimated) fits no other disk; the out dir is under /home/... on /dev/sdb2 and
runs/rci_n6_v91 on codex-data is a symlink to it.

Per parity, on the v78 n6 MCDHF orbitals (read only):
    the v90 RCI scheme (1s closed, 2s opened, SD from n=2 + outer into 6s,6p,6d,6f,6g,6h; MR = the v78 MCDHF MR;
    even MR + 2s2p4 ns/nd n=3..6) REGENERATED with the references relabelled by the v89 'fd' map, then
    rcsfinteract DC against the relabelled MR -> rci (v86 physics: Breit static limit + VP + SE n<=2)
    -> jj2lsj; labels mapped back. Orbitals: v78 rwfn.out with the same relabelling (v88 relabel_rwfn).
Then rbiotransform + rtransition E1 and the Li 2023 Table A2 report.

v91c: NO rangular. v91b (FAILED_RETAINED) stopped in even rangular at the 12 GiB cap (SORT of 425,734,461 V(k=2)
coefficients), and its driver was then OOM-killed hashing an 11.9 GB rangular tmp file. GRASP2018 rci does not read
rangular's mcp files: it reads only isodata, name.c, name.w and computes the spin-angular coefficients itself
(rci90/rci92.f90 inputs; setham_gg.f90 ONESCALAR/RKCO_GG). It writes the Hamiltonian to rci.res and keeps it in core
only when 1.5 x nonzeros <= 268,435,456 (maneig.f90 NINCOR), else Davidson reads it from disk, so rci memory is bounded.
Gate (b) is therefore on rci.res: free >= 1.5 x (v86 n5 rci.res of that parity) x (sum over J blocks of N^2, v91c / v86)
+ 10 GB. rci.res is deleted after E1 (regenerable; size kept). Files are hashed streamed; rci.res and any tmp.* are
not hashed; the receipt is saved before hashing.

Gates (the first failure stops the run; FAILED_RETAINED):
  (0) control: v86's n5 odd rci rerun with the v91c rci call, from only state.c, state.w, isodata (no mcp.* present),
      gives a state.cm byte-identical to v86's (proves rci needs no angular files and the call is unchanged);
  (a) per J block, the relabelled FULL and MR lists mapped back have the configuration content of v90's (v88
      gate_csfs). v91 (FAILED_RETAINED) gated the rcsfinteract-reduced list: jj CSFs couple in orbital order, so
      relabelling gives a unitarily equivalent but different basis, and rcsfinteract's 'interacts with the MR'
      selection is basis dependent (even 1,004,617 vs v90 1,019,933; full and MR identical). The reduced list
      is the same rule applied in the relabelled basis; its per-block counts vs v90 are reported (v91b);
  (b) disk: free space before rci >= the rci.res estimate above;
  (c) identity: leading physical families per J equal the targets (E.identity, labels mapped back);
  (d) rbiotransform reports normal orbital ordering;
  (e) E1 complete and finite: every transition of the v89 n6 E1 present, no extra, all log gf finite.
A native command over its budget is a MEASURED stop (kept, reviewed). One niced process; parities in sequence.
Reported: RCI vs v89 (same orbitals, Dirac-Coulomb MCDHF-space CI) levels and E1; vs v86 (n5 RCI, Breit + QED);
vs Li by class, both gauges, energy-scaled gauge gap, key lines. Angular files are deleted only after E1 is complete
(regenerable; the measured size is kept in the receipt).
"""
import argparse
import hashlib
import re
import json
import math
import os
from pathlib import Path
import platform
import shutil
import sys
from datetime import datetime, timezone

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rya1354_mcdhf_eol as E  # noqa: E402
import rya1354_rci_feasibility as F  # noqa: E402
import rya1395_order_control_v83 as V  # noqa: E402
import rya1395_rci_n5_v85 as R  # noqa: E402
import rya1395_rci_breit_qed_v86 as B  # noqa: E402
import rya1395_relabel_control_v88 as L  # noqa: E402
import rya1395_rci_sizing_v84 as S  # noqa: E402

SCHEMA = 'rya1395.rci-n6-v91c'   # v91: gate (a) on the basis-dependent reduced list; v91b: rangular out of memory
SWAP = L.SCHEMES['fd']['n6']
BUDGET = {'rci': 432000, 'jj2lsj': 7200}
V.BUDGET = 259200          # rbiotransform / rtransition inside V.e1
V.ORDER_MSG['rci'] = 'Normal orbital ordering'
DISK_MARGIN_GB, DISK_FACTOR = 10, 1.5
V86_RCI_RES_GB = {}  # v98: v86 rci.res was deleted 12-02 (regenerable); use the sizes v91c measured
SKIP_HASH = re.compile(r'^(rci\.res|tmp\.\d+|mcp\.\d+)$')


def sha_stream(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 24), b''):
            h.update(chunk)
    return h.hexdigest()


def v86_blocks(v86, parity):
    return [int(n) for n in re.findall(r'Block\s+\d+\s*,\s*ncf\s*=\s*(\d+)', (v86 / parity / 'rci.stdout').read_text())]


def control(a, receipt):
    out = a.out / 'control_v86_odd'
    out.mkdir()
    src = a.v86 / 'odd'
    for name in ('state.c', 'state.w', 'isodata'):
        shutil.copyfile(src / name, out / name)
    lv = E.levels_stdin(E.block_order(out / 'state.c'), 'odd')
    step = E.timed(a.grasp_bin / 'rci', f'y\nstate\n{B.RCI_BREIT_QED}{lv}', out, BUDGET['rci'], E.MEM_CAP_BYTES)
    want, got = sha_stream(src / 'state.cm'), sha_stream(out / 'state.cm')
    receipt['control_v86_odd'] = dict(rci=step, v86_state_cm_sha256=want, rerun_state_cm_sha256=got, identical=want == got,
                                      mcp_present=sorted(p.name for p in out.glob('mcp.*')))
    V.save(a, receipt)
    if want != got:
        raise ValueError('gate (0): rci without angular files does not reproduce the v86 odd state.cm')
    (out / 'rci.res').unlink()


def build(a, receipt, parity, sizing):
    out = a.out / parity
    out.mkdir()
    case = receipt['stages'][parity] = dict(steps={})
    src = a.v78 / f'n6_{parity}'
    refs = [L.swap_text(r, SWAP) for r in sizing[parity]['references']]
    case['references_relabelled'] = refs
    S.ACTIVE = S.LAYERS['n6']['active']
    gen = out / 'list'
    for sub in ('full', 'mr'):
        (gen / sub).mkdir(parents=True)
    case['steps']['rcsfgenerate_full'] = F.timed(a.grasp_bin / 'rcsfgenerate', S.stdin(refs, parity, 2), gen / 'full',
                                                 F.BUDGET_S['rcsfgenerate'])
    case['steps']['rcsfgenerate_mr'] = F.timed(a.grasp_bin / 'rcsfgenerate', S.stdin(refs, parity, 0), gen / 'mr',
                                               F.BUDGET_S['rcsfgenerate'])
    step, table, inv = F.reduce(a.grasp_bin, gen, parity, 6, 'DC', gen / 'full' / 'rcsf.out', gen / 'mr' / 'rcsf.out')
    case['steps']['rcsfinteract_DC'] = step
    case['blocks'] = inv['blocks']
    case['csfs'] = {sub: L.gate_csfs(a.v90 / parity / sub / 'rcsf.out', gen / sub / 'rcsf.out', SWAP) for sub in ('full', 'mr')}
    case['dc_blocks_vs_v90'] = {k: dict(v91b=inv['blocks'].get(k, 0), v90=b['dc_reduced'])
                                for k, b in sizing[parity]['blocks'].items()}
    V.save(a, receipt)
    os.link(gen / 'DC' / 'rcsf.out', out / 'rcsf.inp')
    shutil.copyfile(src / 'isodata', out / 'isodata')
    if E.sha(src / 'rwfn.out') != E.sha(src / 'state.w'):
        raise ValueError(f'{src}: rwfn.out and state.w differ')
    case['rwfn_relabelled'] = L.relabel_rwfn(src / 'rwfn.out', out / 'state.w', SWAP)
    case['orbitals_sha256'] = E.sha(out / 'state.w')
    ref_blocks = v86_blocks(a.v86, parity)
    if not ref_blocks:
        raise ValueError(f'{parity}: no block sizes in the v86 rci.stdout')
    ratio = sum(n * n for n in inv['blocks'].values()) / sum(n * n for n in ref_blocks)
    ref_res = V86_RCI_RES_GB.get(parity) or (a.v86 / parity / 'rci.res').stat().st_size / 1024 ** 3
    need = DISK_FACTOR * ref_res * ratio + DISK_MARGIN_GB
    free = shutil.disk_usage(out).free / 1024 ** 3
    case['disk'] = dict(free_gb=round(free, 1), required_gb=round(need, 1), v86_rci_res_gb=round(ref_res, 2),
                        sum_n2_ratio_vs_v86=round(ratio, 3), v86_blocks=ref_blocks)
    if free < need:
        raise ValueError(f'gate (b) {parity}: {free:.1f} GB free < {need:.1f} GB required')

    def run(exe, stdin):
        case['steps'][exe] = E.timed(a.grasp_bin / exe, stdin, out, BUDGET[exe], E.MEM_CAP_BYTES)
        V.save(a, receipt)

    os.link(out / 'rcsf.inp', out / 'state.c')
    lv = E.levels_stdin(E.block_order(out / 'rcsf.inp'), parity)
    run('rci', f'y\nstate\n{B.RCI_BREIT_QED}{lv}')
    case['rci_res_gb_measured'] = round((out / 'rci.res').stat().st_size / 1024 ** 3, 2)
    run('jj2lsj', V.JJ2LSJ_CI)
    os.rename(out / 'state.lsj.lbl', out / 'state.relabelled.lsj.lbl')
    (out / 'state.lsj.lbl').write_text(L.swap_text((out / 'state.relabelled.lsj.lbl').read_text(), L.inverse(SWAP)))
    case['leading_families'] = E.identity((out / 'state.lsj.lbl').read_text(), parity)
    ref = a.v89 / f'n6_relabel_{parity}' / 'state.lsj.lbl'
    case['vs_v89_ci'] = V.compare_levels(ref, out / 'state.lsj.lbl', gate=False)
    case['energy_shift_vs_v89'] = R.shifts(ref, out / 'state.lsj.lbl')
    V.save(a, receipt)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for k in ('grasp-bin', 'v78', 'v89', 'v86', 'v90', 'nist-table', 'li-table', 'out'):
        ap.add_argument(f'--{k}', type=Path, required=True)
    ap.add_argument('--link', type=Path, required=True, help='runs/rci_n6_v91c symlink on codex-data')
    a = ap.parse_args()
    if platform.node().lower().split('.')[0] != 'sirius':
        raise RuntimeError('Atomic solvers belong on Sirius')
    for k, v in vars(a).items():
        if isinstance(v, Path) and k != 'link':
            setattr(a, k, v.resolve())
    if str(a.out).startswith('/mnt/'):
        raise ValueError('v91 runs on the Sirius root disk (Ryan, 11-30)')
    sizing = json.loads((a.v90 / 'receipt.json').read_text())
    if sizing['status'] != 'COMPLETE' or sizing.get('layer') != 'n6':
        raise ValueError('v90 n6 sizing is not COMPLETE')
    for run, want in ((a.v89, 'RELABEL_CONTROL_COMPLETED_REVIEW_REQUIRED'), (a.v86, 'RCI_COMPLETED_REVIEW_REQUIRED')):
        if json.loads((run / 'receipt.json').read_text())['status'] != want:
            raise ValueError(f'{run} is not complete')
    a.out.mkdir(parents=True, exist_ok=False)
    a.link.symlink_to(a.out)
    for m in (sys.modules[__name__], E, F, V, V.REP, R, B, L, S):
        shutil.copyfile(m.__file__, a.out / Path(m.__file__).name)
    receipt = dict(schema=SCHEMA, status='RUNNING', scientific_admission='HOLD', adoption_allowed=False,
                   declared='RYA-1395 (v91c declaration)', started_utc=datetime.now(timezone.utc).isoformat(),
                   relabel={c: {str(x): y for x, y in m.items()} for c, m in SWAP.items()},
                   rci_physics=dict(transverse=True, frequency_scale=1e-6, vacuum_polarisation=True, self_energy_n_max=B.QED_NMAX),
                   budgets_s=dict(BUDGET, rbiotransform=V.BUDGET, rtransition=V.BUDGET),
                   v90_estimate_totals=sizing['estimate_totals'], stages={}, transitions={}, comparisons={}, stopped=None)
    V.save(a, receipt)
    try:
        control(a, receipt)
        built = {p: build(a, receipt, p, sizing) for p in ('even', 'odd')}
        rci_csv = V.e1(a, receipt, 'n6', 'rci', built['even'], built['odd'])
        v89_csv = a.v89 / 'n6_relabel_E1' / 'loggf_vs_li2023.csv'
        v86_csv = a.v86 / 'n5_native_E1' / 'loggf_vs_li2023.csv'
        cmp = receipt['comparisons'] = dict(rci_vs_v89_ci=V.paired(v89_csv, rci_csv), rci_vs_v86_n5=V.paired(v86_csv, rci_csv),
                                            v86_vs_li=R.summary(v86_csv), v89_vs_li=R.summary(v89_csv), rci_vs_li=R.summary(rci_csv))
        V.save(a, receipt)
        r = cmp['rci_vs_v89_ci']
        if r['only_ref'] or r['only_got'] or not all(map(math.isfinite, (r['max_abs_dB'], r['max_abs_dC']))):
            raise ValueError(f'gate (e): E1 incomplete or non-finite: {r["shared"]} shared, {r["only_ref"]} v89-only, '
                             f'{r["only_got"]} RCI-only, max|dB| {r["max_abs_dB"]}')
        for p in ('even', 'odd'):
            (built[p] / 'rci.res').unlink()
        receipt['rci_res_deleted_after_e1'] = True
        receipt['status'] = 'RCI_COMPLETED_REVIEW_REQUIRED'
    except E.BudgetExceeded as exc:
        receipt.update(status='MEASURED_STOP_REVIEW_REQUIRED', stopped=str(exc))
    except Exception as exc:
        receipt.update(status='FAILED_RETAINED', error=f'{type(exc).__name__}: {exc}')
        raise
    finally:
        receipt['finished_utc'] = datetime.now(timezone.utc).isoformat()
        V.save(a, receipt)
        receipt['files'] = {str(p.relative_to(a.out)): dict(sha256=sha_stream(p), bytes=p.stat().st_size)
                            for p in sorted(a.out.rglob('*'))
                            if p.is_file() and p.name != 'receipt.json' and not SKIP_HASH.match(p.name)}
        V.save(a, receipt)


if __name__ == '__main__':
    main()
