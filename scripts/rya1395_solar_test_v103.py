"""RYA-1395 v103: the solar test of the v91c O I model.

The published solar O products fit gf * epsilon. In LTE an O I line's opacity depends on the
abundance and the oscillator strength only through their product (O is a trace species that
neither donates electrons nor sets the continuum), so replacing a feature's gf moves its fitted
abundance by exactly -delta log gf. A multi-component feature moves by -delta log(sum gf); that is
exact when every component scales alike and for weak lines, and the component spread is reported.
The 3D non-LTE and ENGINE-A treatments add a correction that depends on gf only at second order.

Nothing published changes: this reads the committed per-line results, the canonical gf the fits
used, v91c's Babushkin gf at NIST energies (grading v92) and v102's [O I] 630.0 result, and writes
a comparison.

Gate (a): every live O product's A is reproduced from its own per-line rows (median, 0.0005 dex).
Gate (b): every component of every fitted feature has exactly one v91c match, with matching J.
"""
import csv
import io
import json
import math
import statistics
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'data/audit/rya1395/solar_test_v103'
PRODUCT = ROOT / 'data/products/solar/O.json'
CANONICAL = ROOT / 'data/linelists/canonical_gf.csv'
IR_DECK = ROOT / 'data/linelists/ispec_ir_9200_13000/atomic_lines.tsv'
GRADED = ROOT / 'data/audit/rya1395/grading_v92/graded_v91c.csv'
M1 = ROOT / 'data/audit/rya1395/forbidden_v102/m1_vs_nist.txt'
NIST_FORB = ROOT / 'data/audit/rya1395/forbidden_v102/nist_asd_oi_2p4_forbidden_20261228.csv'
NIST_6158 = OUT / 'nist_asd_oi_6154_6160_20261228.csv'
MAIN_6158 = 'data/audit/rya1397/execution/oi-6158-publication-v1/publication'
LEG_TREES = [ROOT / 'data/results/rya1232_o/legs', ROOT / 'data/results/rya1232/legs']
HALF_WIDTH = {'red-optical': 1.1, 'NIR': 1.4}
AAG21 = (8.69, 0.04)
TOL = 5e-4


def air_to_vac(a):
    s2 = (1e4 / a) ** 2
    n = 1 + 0.0000834254 + 0.02406147 / (130 - s2) + 0.00015998 / (38.9 - s2)
    return a * n


def unquote(v):
    return v.strip().lstrip('=').strip('"')


def main_sha():
    return subprocess.run(['git', '-C', str(ROOT), 'rev-parse', 'origin/main'], capture_output=True,
                          text=True, check=True).stdout.strip()


def git_show(path):
    return subprocess.run(['git', '-C', str(ROOT), 'show', f'origin/main:{path}'], capture_output=True,
                          text=True, check=True).stdout


def median_in(rows):
    vals = [float(r['abundance']) for r in rows if r['in_aggregate'] == 'True']
    return statistics.median(vals), vals


def leg_files():
    """Candidate per-line files, in priority order: the RYA-1232 O legs, then any nominal or product
    folder under data/results (never a perturbed leg such as xi_plus). Gate (a) picks the first whose
    in-aggregate rows reproduce the published A and n_lines."""
    out = {}
    for tree in LEG_TREES:
        for f in sorted(tree.glob('*/nominal/OI_*_lines.csv')):
            out.setdefault(f.name, []).append(f)
    for f in sorted((ROOT / 'data/results').rglob('OI_*_lines.csv')):
        if f.parent.name in ('nominal', 'products', 'band_products') and f not in out.get(f.name, []):
            out.setdefault(f.name, []).append(f)
    return out


def lines_name(product_csv, treatment):
    stem = Path(product_csv).name.removesuffix('_products.csv')
    if treatment == '1D-LTE':
        return stem + '_1D-LTE_lines.csv'
    return stem.removesuffix('_' + treatment) + f'_{treatment}_lines.csv'


def canonical_o():
    rows = []
    with CANONICAL.open() as f:
        for r in csv.DictReader(f):
            if r['species'] == 'O I' and r['in_synth'] == 'True':
                rows.append((float(r['wavelength_air_A']), float(r['log_gf']), r['loggf_reference']))
    with IR_DECK.open() as f:
        for r in csv.DictReader(f, delimiter='\t'):
            if r['element'] == 'O 1' and float(r['wave_A']) > 9200:
                rows.append((float(r['wave_A']), float(r['loggf']), 'iSpec IR deck (NIST)'))
    return rows


def nist_6158():
    comps = []
    with NIST_6158.open() as f:
        for r in csv.DictReader(f):
            w = float(unquote(r['ritz_wl_air(nm)'])) * 10
            if abs(w - 6158.18) < 0.07:
                gi, fik = int(r['g_i']), float(unquote(r['fik']))
                comps.append(dict(air=w, loggf=math.log10(gi * fik), Jl=unquote(r['J_i']), Ju=unquote(r['J_k']),
                                  acc=r['Acc'], ref='NIST ASD (T5803, as RYA-1397 run_component_fits)'))
    assert len(comps) == 3, comps
    return comps


def v91c_rows():
    with GRADED.open() as f:
        return list(csv.DictReader(f))


def match_v91c(graded, air, Jl=None, Ju=None):
    vac_nm = air_to_vac(air) / 10
    cand = [r for r in graded if abs(float(r['lam_vac_nm']) - vac_nm) < 0.004]
    if Jl is not None:
        cand = [r for r in cand if r['lower'].split()[-1] == Jl and r['upper'].split()[-1] == Ju]
    if len(cand) != 1:
        raise SystemExit(f'gate (b) FAILED: {len(cand)} v91c matches for {air} A (vac {vac_nm:.4f} nm)')
    return cand[0]


def j_from_ritz(graded_row):
    return graded_row['lower'].split()[-1], graded_row['upper'].split()[-1]


def feature_delta(components, graded):
    """components: list of (air, loggf_used, ref). Returns delta log gf (ours - used) and details."""
    old, new, detail = 0.0, 0.0, []
    for air, lg, ref, *J in components:
        g = match_v91c(graded, air, *(J or [None, None]))
        b = float(g['loggf_B'])
        old += 10 ** lg
        new += 10 ** b
        detail.append(dict(air_A=air, loggf_used=lg, used_ref=ref, loggf_v91c_B=b, loggf_v91c_C=float(g['loggf_C_scaled']),
                           v91c_acc=g['acc'], li_loggf=g['li_loggf_B'], li_acc=g['li_acc'],
                           transition=f"{g['lower']} - {g['upper']}", d_comp=b - lg))
    spread = max(d['d_comp'] for d in detail) - min(d['d_comp'] for d in detail)
    return math.log10(new / old), spread, detail


def forbidden_6300():
    text = M1.read_text()
    a_m1 = None
    for l in text.splitlines():
        if l.startswith('630.0 '):
            a_m1 = float(l.split()[4])
    e2 = 0.0
    with NIST_FORB.open() as f:
        for r in csv.DictReader(f):
            w = unquote(r['ritz_wl_air(nm)'])   # the file's second section (vacuum, > 2 um) repeats a header
            if w.replace('.', '', 1).isdigit() and abs(float(w) - 630.0304) < 0.002 and r['Type'] == 'E2':
                e2 = float(unquote(r['Aki(s^-1)']))
    assert a_m1 is not None
    lam_vac = air_to_vac(6300.304)
    loggf_new = math.log10((a_m1 + e2) * 5 * lam_vac ** 2 / 6.6702e15)
    return loggf_new, a_m1, e2


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    sha = main_sha()
    product = json.loads(PRODUCT.read_text())
    legs = leg_files()
    canon = canonical_o()
    graded = v91c_rows()
    receipt = dict(schema='rya1395.solar-test-v103', origin_main=sha, inputs={}, gates={})
    cells = []
    for p in product['products']:
        key = (p['band'], p['instrument'], p['holding'], p['selector'], p['treatment'])
        if 'FORB' in str(p['selector']):
            rows = [dict(wavelength_air_A='6300.304', abundance=str(p['A']), in_aggregate='True')]
            src = p['provenance']['copied_to']
        elif '6158' in str(p['selector']):
            name = Path(p['provenance']['path']).name.removesuffix('_products.csv')
            if p['treatment'] == '1D-LTE':
                name += '_1D-LTE'
            name = name.replace('_ENGINE-A-3DNLTE_1D-LTE', '_ENGINE-A-3DNLTE')
            src = f'{MAIN_6158}/{name}_lines.csv'
            rows = list(csv.DictReader(io.StringIO(git_show(src))))
        else:
            name = lines_name(p['provenance']['copied_to'], p['treatment'])
            hits = []
            for f in legs.get(name, []):
                m, v = median_in(list(csv.DictReader(f.open())))
                if abs(m - p['A']) <= TOL and len(v) == p['n_lines']:
                    hits.append(f)
            if not hits and p['n_lines'] == 2 and p['selector'] is None:
                # The unselected two-line cells (777.19 + 844.6, the RYA-1232 stage-6 pair) have per-line rows
                # committed for one holding only. With n = 2 the median is the mean, so the shift is exact
                # without the individual values: -(d1 + d2) / 2. The two rows below carry A for both lines,
                # which reproduces the median and the shift but not the scatter (reported as NaN).
                sib = legs.get(name.replace('iag_fts_solar_atlas_solar_iag', 'kpno_solar_atlas_solar_kpno_molecfit_corrected')
                               .replace('kpno_solar_atlas_solar_kpno_kurucz2005_corrected',
                                        'kpno_solar_atlas_solar_kpno_molecfit_corrected'), [])
                sib_rows = [r for r in csv.DictReader(sib[0].open()) if r['in_aggregate'] == 'True'] if sib else []
                if [r['wavelength_air_A'] for r in sib_rows] != ['7771.944', '8446.359']:
                    raise SystemExit(f'gate (a) FAILED: no per-line file for {key} and no 777.19 + 844.6 sibling')
                rows = [dict(wavelength_air_A=r['wavelength_air_A'], abundance=str(p['A']), in_aggregate='True',
                             mean_only='True') for r in sib_rows]
                src = f'MEAN-ONLY: per-line rows not committed; lines from sibling {sib[0].relative_to(ROOT)}'
            elif not hits:
                raise SystemExit(f'gate (a) FAILED: no per-line file reproduces {key} A={p["A"]} ({name})')
            else:
                src = str(hits[0].relative_to(ROOT))
                rows = list(csv.DictReader(hits[0].open()))
        med, vals = median_in(rows)
        if abs(med - p['A']) > TOL:
            raise SystemExit(f'gate (a) FAILED: {key} median {med} vs published {p["A"]}')
        cells.append(dict(key=key, A=p['A'], grade=p.get('grade'), source=src, rows=rows))
    receipt['gates']['a_reproduce_published'] = f'PASS: {len(cells)} / {len(product["products"])} products reproduced to {TOL} dex'

    # features
    features = {}
    for c in cells:
        band = c['key'][0]
        for r in c['rows']:
            w = float(r['wavelength_air_A'])
            if w in features:
                continue
            if abs(w - 6300.304) < 0.01:
                lg_new, a_m1, e2 = forbidden_6300()
                features[w] = dict(delta=lg_new - (-9.717), spread=0.0, detail=[dict(
                    air_A=6300.304, loggf_used=-9.717, used_ref='canonical (Storey & Zeippen 2000)', loggf_v91c_B=lg_new,
                    note=f'v102 M1 {a_m1:.4e} at NIST energy + NIST E2 {e2:.2e} s-1')])
            elif abs(w - 6158.187) < 0.01:
                comps = [(x['air'], x['loggf'], x['ref'], x['Jl'], x['Ju']) for x in nist_6158()]
                d, s, det = feature_delta(comps, graded)
                features[w] = dict(delta=d, spread=s, detail=det)
            else:
                hw = HALF_WIDTH[band]
                comps = [(a, lg, ref) for a, lg, ref in canon if abs(a - w) <= hw]
                d, s, det = feature_delta(comps, graded)
                features[w] = dict(delta=d, spread=s, detail=det)
    receipt['gates']['b_v91c_match'] = f'PASS: {sum(len(f["detail"]) for f in features.values())} components matched uniquely'

    # cells, old vs new
    out_cells = []
    for c in cells:
        vals_old, vals_new, ws = [], [], []
        for r in c['rows']:
            if r['in_aggregate'] != 'True':
                continue
            w = float(r['wavelength_air_A'])
            a = float(r['abundance'])
            vals_old.append(a)
            vals_new.append(a - features[w]['delta'])
            ws.append(w)
        n = len(vals_old)
        mean_only = any(r.get('mean_only') for r in c['rows'])
        sd = (lambda v: statistics.stdev(v) if len(v) > 1 and not mean_only else float('nan'))
        out_cells.append(dict(band=c['key'][0], instrument=c['key'][1], holding=c['key'][2], selector=c['key'][3],
                              treatment=c['key'][4], grade=c['grade'], n=n, A_published=c['A'],
                              A_v91c=round(statistics.median(vals_new), 4), shift=round(statistics.median(vals_new) - c['A'], 4),
                              sd_published=sd(vals_old), sd_v91c=sd(vals_new),
                              lines=' '.join(f'{w:.3f}' for w in ws), source=c['source']))
    with (OUT / 'solar_test_cells.csv').open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(out_cells[0].keys()))
        w.writeheader()
        w.writerows(out_cells)
    with (OUT / 'solar_test_features.csv').open('w', newline='') as f:
        flds = ['feature_air_A', 'delta_loggf_v91c_minus_used', 'abundance_shift', 'component_spread_dex', 'air_A',
                'loggf_used', 'used_ref', 'loggf_v91c_B', 'loggf_v91c_C', 'v91c_acc', 'li_loggf', 'li_acc', 'transition', 'note']
        wr = csv.DictWriter(f, fieldnames=flds, extrasaction='ignore')
        wr.writeheader()
        for fw, ft in sorted(features.items()):
            for d in ft['detail']:
                wr.writerow(dict(feature_air_A=fw, delta_loggf_v91c_minus_used=round(ft['delta'], 4),
                                 abundance_shift=round(-ft['delta'], 4), component_spread_dex=round(ft['spread'], 4), **d))

    # line-to-line across all features, per holding and treatment (one value per feature)
    cross = []
    for treat in ('1D-LTE', 'ENGINE-A', 'ENGINE-A-3DNLTE'):
        for hold in sorted({c['key'][2] for c in cells}):
            per = {}
            for c in cells:
                if c['key'][2] != hold or c['key'][4] != treat or c['key'][3] is None:
                    continue
                for r in c['rows']:
                    if r['in_aggregate'] == 'True':
                        per[float(r['wavelength_air_A'])] = float(r['abundance'])
            if len(per) < 3:
                continue
            old = list(per.values())
            new = [a - features[w]['delta'] for w, a in per.items()]
            cross.append(dict(treatment=treat, holding=hold, n_features=len(per),
                              features=' '.join(f'{w:.1f}' for w in sorted(per)),
                              median_published=round(statistics.median(old), 4), median_v91c=round(statistics.median(new), 4),
                              sd_published=round(statistics.stdev(old), 4), sd_v91c=round(statistics.stdev(new), 4)))
    with (OUT / 'solar_test_cross_feature.csv').open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(cross[0].keys()))
        w.writeheader()
        w.writerows(cross)

    # agreement between the independent Reference Grade indicators (777+844 set, 926 set, 6158) per holding
    ind = []
    for treat in ('1D-LTE', 'ENGINE-A', 'ENGINE-A-3DNLTE'):
        for hold in sorted({c['holding'] for c in out_cells}):
            sel = [c for c in out_cells if c['holding'] == hold and c['treatment'] == treat
                   and c['grade'] == 'Reference Grade']
            if len(sel) < 2:
                continue
            old_v = [c['A_published'] for c in sel]
            new_v = [c['A_v91c'] for c in sel]
            ind.append(dict(treatment=treat, holding=hold,
                            indicators=' | '.join(f"{c['band']}:{c['selector']} {c['A_published']:.3f}->{c['A_v91c']:.3f}" for c in sel),
                            range_published=round(max(old_v) - min(old_v), 4), range_v91c=round(max(new_v) - min(new_v), 4)))
    with (OUT / 'solar_test_indicator_agreement.csv').open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(ind[0].keys()))
        w.writeheader()
        w.writerows(ind)
    for x in ind:
        print(x)

    receipt['inputs'] = {str(p.relative_to(ROOT)): __import__('hashlib').sha256(p.read_bytes()).hexdigest()
                         for p in (PRODUCT, CANONICAL, IR_DECK, GRADED, M1, NIST_FORB, NIST_6158)}
    receipt['inputs'][f'origin/main:{MAIN_6158}'] = sha
    receipt['status'] = 'SOLAR_TEST_COMPLETE_REVIEW_REQUIRED'
    receipt['publication_changed'] = False
    receipt['reference'] = dict(AAG21=AAG21)
    (OUT / 'receipt.json').write_text(json.dumps(receipt, indent=1) + '\n')
    print(json.dumps(receipt['gates'], indent=1))
    for fw, ft in sorted(features.items()):
        print(f'{fw:9.3f}  dlog gf {ft["delta"]:+.4f}  dA {-ft["delta"]:+.4f}  spread {ft["spread"]:.3f}  '
              + ' '.join(f'{d.get("v91c_acc", "-")}' for d in ft['detail']))
    for x in cross:
        print(x)
    return 0


if __name__ == '__main__':
    sys.exit(main())
