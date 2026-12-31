"""RYA-1436 v3c: rmcdhf 'strict-scf-v2' = RYA-1354 strict-scf-v1 + a sign-invariant CONSIS (Sirius only).

Why (v3b FAILED_RETAINED, n5 even): the 5d (j=5/2) correlation orbital was stationary (eps to 1e-8, Norm-1 1e-10,
weighted energy to 1e-10 Ha over 6 iterations, orthogonal to 3d/4d to 1e-12) but its self-consistency stayed at
exactly 0.210. CONSIS takes max |P - PF| + |Q - QF| (x sqrt(occupation)) BEFORE DAMPOR; SOLVE (method 3) fixes the
sign at the first oscillation of the new P on MTP0 points, DAMPOR re-counts it on the damped PF on max(MTPN, MTPO)
points. For 5d (a small inner lobe near the counting threshold) the two disagree, so each new solution is -PF and
CONSIS measures 2|PF|: predicted 2 max(|P|+|Q|) sqrt(0.026186) = 0.2104 vs reported 0.210. The overall sign of an
orbital is a gauge, so the measure becomes min over the two signs. The tolerance (ACCY) is unchanged.

The build reuses strict-scf-v1's recorded compile flags and link line, swapping in the patched consis object.
Control (run separately): the v2h s0 driver with this binary must reproduce v2h's gates and E1 tables exactly
(no orbital there flips sign, so both measures agree).
"""
import hashlib
import json
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path('/mnt/codex-data/codex/rya1354/toolchains')
V1 = ROOT / 'grasp-strict-scf-v1'
V2 = ROOT / 'grasp-strict-scf-v2'
SRC = ROOT / 'grasp/src/appl/rmcdhf90/consis.f90'
OLD = '''         DELTAO = ABS(P(I)-PF(I,J)) + ABS(Q(I)-QF(I,J))
         SCMEA = DMAX1(DELTAO,SCMEA)
      END DO'''
NEW = '''         DELTAO = ABS(P(I)-PF(I,J)) + ABS(Q(I)-QF(I,J))
         SCMEA = DMAX1(DELTAO,SCMEA)
!        RYA-1436 v3c: the same measure for the opposite overall sign (a gauge); keep the smaller.
         DELTAO = ABS(P(I)+PF(I,J)) + ABS(Q(I)+QF(I,J))
         SCMEP = DMAX1(DELTAO,SCMEP)
      END DO
      SCMEA = DMIN1(SCMEA,SCMEP)'''


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def main():
    if V2.exists():
        sys.exit(f'{V2} exists')
    V2.mkdir()
    r1 = json.loads((V1 / 'receipt.json').read_text())
    text = SRC.read_text()
    if text.count(OLD) != 1:
        raise ValueError('CONSIS loop not found exactly once')
    patched = text.replace(OLD, NEW)
    decl = '      REAL(DOUBLE) :: SCMEA, DELTAO'
    if patched.count(decl) != 1:
        raise ValueError('CONSIS declaration not found exactly once')
    patched = patched.replace(decl, decl + ', SCMEP')
    init = '      SCMEA = 0.0D00'
    if patched.count(init) != 1:
        raise ValueError('CONSIS initialisation not found exactly once')
    patched = patched.replace(init, init + '\n      SCMEP = 0.0D00')
    shutil.copyfile(SRC, V2 / 'consis.original.f90')
    (V2 / 'consis.f90').write_text(patched)
    diff = subprocess.run(['diff', '-u', str(V2 / 'consis.original.f90'), str(V2 / 'consis.f90')],
                          capture_output=True, text=True).stdout
    (V2 / 'sign_invariant_consis.patch').write_text(diff)
    compile_cmd = [c if not c.endswith('scf.f90') else str(V2 / 'consis.f90') for c in r1['compile']]
    compile_cmd = [c if not c.endswith('scf.f90.o') else str(V2 / 'consis.f90.o') for c in compile_cmd]
    cwd = Path(r1.get('link_cwd') or ROOT / 'grasp/build/src/appl/rmcdhf90')
    log = []
    p = subprocess.run(compile_cmd, cwd=cwd, capture_output=True, text=True)
    log.append(dict(cmd=compile_cmd, rc=p.returncode, out=p.stdout + p.stderr))
    if p.returncode:
        raise RuntimeError(p.stderr)
    link = list(r1['link'])
    hits = [i for i, c in enumerate(link) if c.endswith('/consis.f90.o')]
    if len(hits) != 1:
        raise ValueError(f'consis object appears {len(hits)} times in the v1 link line')
    link[hits[0]] = str(V2 / 'consis.f90.o')
    out_i = link.index('-o') + 1
    link[out_i] = str(V2 / 'rmcdhf')
    p = subprocess.run(link, cwd=cwd, capture_output=True, text=True)
    log.append(dict(cmd=link, rc=p.returncode, out=p.stdout + p.stderr))
    if p.returncode:
        raise RuntimeError(p.stderr)
    (V2 / 'build.log').write_text(json.dumps(log, indent=1))
    rec = dict(schema='rya1436.strict-scf-build.v2', base=str(V1), base_receipt_sha256=sha(V1 / 'receipt.json'),
               base_executable_sha256=sha(V1 / 'rmcdhf'), consis_source_sha256=sha(SRC),
               patch_sha256=sha(V2 / 'sign_invariant_consis.patch'), compile=compile_cmd, link=link,
               link_cwd=str(cwd), executable_sha256=sha(V2 / 'rmcdhf'))
    (V2 / 'receipt.json').write_text(json.dumps(rec, indent=1) + '\n')
    print(json.dumps({k: rec[k] for k in ('executable_sha256', 'patch_sha256')}))


if __name__ == '__main__':
    main()
