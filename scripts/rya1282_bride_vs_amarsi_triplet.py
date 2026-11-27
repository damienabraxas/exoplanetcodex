#!/usr/bin/env python
"""RYA-1282: Bride npz sets vs the Amarsi+2020 GALAH O grid (777 triplet levels), PAIRED.

Each --npz name=DIR is compared with the Amarsi records (amarsi_triplet.jsonl, extracted from
nlte_O_scatt_pysme.grd) on the SAME cases: a case enters only if every set has a converged
departure array for it. Metric per case: max |log b_bride - log b_amarsi| over the four triplet
levels on log tau500 -3..0, Amarsi interpolated onto the MARCS depth scale; the Bride is
interpolated in A(O) between converged nodes. Same MARCS convention Amarsi used (pp t01 for
log g > 3.5, sph t02 m1.0 otherwise). A(O) = 8.66 (Grevesse+2007) + [Fe/H] + [O/Fe].

Generalises the comparison in bride_mac_checks/rya1282-grid-completion/stage_and_compare.py.
"""
import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from rya1282_o_grid_compare import A_SUN_G07, TRIPLET, at_abundance, model_convention_ok  # noqa: E402


def load_reference(path):
    ref = {}
    with open(path) as fh:
        source = json.loads(next(fh))
        for line in fh:
            t, g, m, ab, depth, b = json.loads(line)
            ref.setdefault((t, g, m), []).append((ab, np.array(depth), np.array(b)))
    return source, ref


def compare(sets, ref, models=None):
    """sets: {name: Path}. Returns rows with one column per set (max |dlog b|, dex)."""
    names = list(sets)
    first = sets[names[0]]
    mids = sorted(models) if models is not None else sorted(p.stem for p in first.glob('*.npz')
                                                           if not p.name.endswith('.tmp.npz'))
    rows = []
    for mid in mids:
        paths = {n: d / f'{mid}.npz' for n, d in sets.items()}
        if not all(p.exists() for p in paths.values()):
            continue
        Z = {n: np.load(p) for n, p in paths.items()}
        z0 = Z[names[0]]
        t, g, m = float(z0['teff']), float(z0['logg']), float(z0['feh'])
        if not model_convention_ok(mid, g) or (mid.startswith('s') and '_m1.0_' not in mid):
            continue
        depth = z0['logtau']
        for n in names[1:]:
            if not np.array_equal(Z[n]['logtau'], depth) or str(Z[n]['model_id']) != mid:
                raise ValueError(f'{mid}: set {n} differs in depth scale or identity')
        ph = (depth >= -3) & (depth <= 0)
        for ab, rt, rb in ref.get((t, g, m), []):
            A = A_SUN_G07 + m + ab
            if depth[ph].min() < rt[0] or depth[ph].max() > rt[-1]:
                continue
            amarsi = np.array([np.interp(depth[ph], rt, x) for x in rb])
            row = dict(model=mid, teff=t, logg=g, feh=m, oxygen_fe=ab, abundance=round(A, 3))
            for n, z in Z.items():
                lb = at_abundance(z['abundances'], z['b'][:, TRIPLET], A, z['ok'])
                if lb is None:
                    break
                row[n] = float(np.abs(lb[:, ph] - amarsi).max())
            else:
                rows.append(row)
    return rows


def summarise(rows, names):
    def st(x):
        x = np.asarray(x)
        return dict(n=int(x.size), median=float(np.median(x)), p90=float(np.quantile(x, .9)),
                    max=float(x.max())) if x.size else dict(n=0)
    out = {}
    for geom in ('p', 's'):
        sel = [r for r in rows if r['model'][0] == geom]
        out[geom] = {n: st([r[n] for r in sel]) for n in names}
        if len(names) > 1:
            d = [r[names[1]] - r[names[0]] for r in sel]
            out[geom][f'{names[1]}_minus_{names[0]}'] = st(d)
            # fraction of cases where the FIRST set is closer to Amarsi than the second
            out[geom][f'{names[0]}_closer_fraction'] = float(np.mean(np.array(d) > 0)) if d else None
    out['by_logg'] = {}
    for lg in sorted({r['logg'] for r in rows}):
        sel = [r for r in rows if r['logg'] == lg]
        out['by_logg'][str(lg)] = {n: float(np.median([r[n] for r in sel])) for n in names}
        out['by_logg'][str(lg)]['n'] = len(sel)
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--npz', action='append', required=True, help='name=DIR; first set defines the models')
    p.add_argument('--reference', required=True, help='amarsi_triplet.jsonl')
    p.add_argument('--out', required=True, help='output directory')
    a = p.parse_args()
    sets = dict(s.split('=', 1) for s in a.npz)
    sets = {k: Path(v).expanduser() for k, v in sets.items()}
    source, ref = load_reference(a.reference)
    rows = compare(sets, ref)
    if not rows:
        sys.exit('no common converged cases')
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    with (out / 'amarsi_triplet_paired.csv').open('w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    summary = dict(reference_source=source, sets={k: str(v) for k, v in sets.items()},
                   cases=len(rows), **summarise(rows, list(sets)))
    (out / 'amarsi_triplet_paired.json').write_text(json.dumps(summary, indent=1) + '\n')
    print(json.dumps(summary, indent=1))


if __name__ == '__main__':
    main()
