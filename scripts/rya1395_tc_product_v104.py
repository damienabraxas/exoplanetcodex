"""RYA-1395 v104: the O I Theoretical Codex candidate product from the v91c model (the Na v62 'solar fill' form).

Every O I feature in our solar line list (data/linelists/linelist_solar.csv; rows within 0.15 A are one
observable feature, their gf summed) gets the v91c Babushkin log gf at NIST energies, an uncertainty and
an accuracy class from the v92 grading (Li et al. 2023 rule), and the comparison with the line list, the
canonical gf (and its NIST class) and Li 2023.

Matching: every v91c transition whose NIST vacuum wavelength falls inside the feature's span +/- 0.05 A is
summed (this also sums the unresolved 4f/5f pairs, where v92 showed the sum is stable to 0.03 dex).

sigma per component = log10(1 + dT~) (Li's dT~ at NIST wavelength); feature sigma = gf-weighted quadrature.

Status CANDIDATE / HOLD: nothing here writes a gf, grade or sigma into a product (RYA-1352 ruling owed),
and the published O (CNO) is not touched.
"""
import csv
import json
import math
import hashlib
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'data/audit/rya1395/tc_product_v104'
LINELIST = ROOT / 'data/linelists/linelist_solar.csv'
CANONICAL = ROOT / 'data/linelists/canonical_gf.csv'
GRADED = ROOT / 'data/audit/rya1395/grading_v92/graded_v91c.csv'
SOLAR = ROOT / 'data/audit/rya1395/solar_test_v103/solar_test_features.csv'
GROUP_A = 0.15
WIN_A = 0.05
MEASURABLE = 0.01
CLASS_ORDER = 'A+ A B+ B C+ C D+ D E'.split()


def air_to_vac(a):
    if a < 2000:   # the line list carries vacuum wavelengths below 2000 A (there is no air there)
        return a
    s2 = (1e4 / a) ** 2
    return a * (1 + 8.336624212083e-5 + 2.408926869968e-2 / (1.301065924522e2 - s2)
                + 1.599740894897e-4 / (3.892568793293e1 - s2))


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    ll = [r for r in csv.DictReader(LINELIST.open()) if (r['element'], r['ion']) == ('O', 'I')]
    canon = [r for r in csv.DictReader(CANONICAL.open()) if r['species'] == 'O I']
    graded = list(csv.DictReader(GRADED.open()))
    for g in graded:
        g['vac_A'] = float(g['lam_vac_nm']) * 10
    rows = sorted((dict(air=float(r['wavelength_air_A']), ep=float(r['excitation_potential_eV']),
                        gf=10 ** float(r['log_gf']), depth=float(r['central_depth'] or 0), src=r['loggf_source'])
                   for r in ll), key=lambda x: x['air'])
    feats = []
    for x in rows:
        if feats and x['air'] - feats[-1][-1]['air'] <= GROUP_A and abs(x['ep'] - feats[-1][-1]['ep']) < 0.05:
            feats[-1].append(x)
        else:
            feats.append([x])
    out, unmatched = [], []
    for m in feats:
        lo, hi = air_to_vac(m[0]['air']) - WIN_A, air_to_vac(m[-1]['air']) + WIN_A
        cs = [g for g in graded if lo <= g['vac_A'] <= hi and math.isfinite(float(g['loggf_B']))]
        gf_ll = sum(x['gf'] for x in m)
        air = sum(x['air'] * x['gf'] for x in m) / gf_ll
        can = [c for c in canon if m[0]['air'] - 0.01 <= float(c['wavelength_air_A']) <= m[-1]['air'] + 0.01]
        can_grades = sorted({c['nist_grade'] for c in can if c['nist_grade']}, key=CLASS_ORDER.index)
        can_gf = sum(10 ** float(c['log_gf']) for c in can) if can else None
        rec = dict(feature_air_A=round(air, 3), ep_eV=m[0]['ep'], n_linelist_rows=len(m),
                   max_depth=max(x['depth'] for x in m), measurable=max(x['depth'] for x in m) >= MEASURABLE,
                   linelist_loggf=round(math.log10(gf_ll), 3),
                   canonical_loggf=round(math.log10(can_gf), 3) if can_gf else None,
                   canonical_nist_class='|'.join(can_grades), graded_today=bool(can_grades))
        if not cs:
            unmatched.append(rec)
            rec.update(model_loggf=None, n_model_components=0)
            out.append(rec)
            continue
        gfs = [10 ** float(g['loggf_B']) for g in cs]
        g_tot = sum(gfs)
        sig = [math.log10(1 + float(g['dT_tilde'])) for g in cs]
        dom = cs[max(range(len(cs)), key=lambda i: gfs[i])]
        li = [g for g in cs if g['li_loggf_B'] not in ('', None)]
        li_gf = sum(10 ** float(g['li_loggf_B']) for g in li) if len(li) == len(cs) else None
        gC = sum(10 ** float(g['loggf_C_scaled']) for g in cs if math.isfinite(float(g['loggf_C_scaled'])))
        rec.update(n_model_components=len(cs), transition=f"{dom['lower']} - {dom['upper']}",
                   model_loggf=round(math.log10(g_tot), 4),
                   model_loggf_coulomb=round(math.log10(gC), 4) if gC > 0 else None,
                   model_sigma_dex=round(math.sqrt(sum((gi * si) ** 2 for gi, si in zip(gfs, sig))) / g_tot, 4),
                   model_class=dom['acc'], li2023_loggf=round(math.log10(li_gf), 4) if li_gf else None,
                   li2023_class=dom['li_acc'],
                   d_model_minus_linelist=round(math.log10(g_tot) - math.log10(gf_ll), 4),
                   d_model_minus_canonical=round(math.log10(g_tot) - math.log10(can_gf), 4) if can_gf else None,
                   d_model_minus_li=round(math.log10(g_tot) - math.log10(li_gf), 4) if li_gf else None)
        out.append(rec)
    # [O I] 630.0 is M1+E2, not in the E1 grading: take v103's value (v102 M1 at NIST energy + NIST E2)
    for r in csv.DictReader(SOLAR.open()):
        if r['feature_air_A'] == '6300.304':
            for rec in out:
                if abs(rec['feature_air_A'] - 6300.304) < 0.01:
                    lg = float(r['loggf_v91c_B'])
                    rec.update(model_loggf=round(lg, 4), n_model_components=1, transition='2p(4) 3P 2 - 2p(4) 1D 2 (M1+E2)',
                               model_class='B+ (v102: 1.044 x NIST)', d_model_minus_linelist=round(lg - rec['linelist_loggf'], 4),
                               d_model_minus_canonical=round(lg - rec['canonical_loggf'], 4) if rec['canonical_loggf'] else None)
                    if rec in unmatched:
                        unmatched.remove(rec)
    # 4f/5f complexes: v92 showed 4f mixing moves gf between neighbouring components while the sum is stable,
    # so features whose dominant upper level is nf and that lie within 1.5 A of each other are also summed.
    cx, cid = [], 0
    for rec in out:
        if rec.get('model_loggf') is None or not any(f' {n}f ' in rec.get('transition', '') for n in '45'):
            continue
        if cx and rec['feature_air_A'] - cx[-1][-1]['feature_air_A'] <= 1.5:
            cx[-1].append(rec)
        else:
            cx.append([rec])
    complexes = []
    for c in cx:
        if len(c) < 2:
            continue
        cid += 1
        m = math.log10(sum(10 ** r['model_loggf'] for r in c))
        l = math.log10(sum(10 ** r['linelist_loggf'] for r in c))
        for r in c:
            r['nf_complex'] = cid
        complexes.append(dict(complex=cid, air_A=f"{c[0]['feature_air_A']}-{c[-1]['feature_air_A']}", n=len(c),
                              model_loggf=round(m, 4), linelist_loggf=round(l, 4), d=round(m - l, 4)))
    flds = ['feature_air_A', 'ep_eV', 'n_linelist_rows', 'max_depth', 'measurable', 'transition', 'n_model_components',
            'model_loggf', 'model_loggf_coulomb', 'model_sigma_dex', 'model_class', 'linelist_loggf', 'canonical_loggf',
            'canonical_nist_class', 'graded_today', 'li2023_loggf', 'li2023_class', 'd_model_minus_linelist',
            'd_model_minus_canonical', 'd_model_minus_li', 'nf_complex']
    with (OUT / 'solar_fill.csv').open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=flds, extrasaction='ignore')
        w.writeheader()
        w.writerows(out)
    meas = [r for r in out if r['measurable']]
    gaps = [r for r in meas if not r['graded_today']]
    summary = dict(features=len(out), measurable=len(meas), with_model=sum(r['model_loggf'] is not None for r in out),
                   measurable_with_model=sum(r['model_loggf'] is not None for r in meas),
                   measurable_gaps=len(gaps), gaps_filled=sum(r['model_loggf'] is not None for r in gaps),
                   model_class_measurable=dict(Counter(str(r.get('model_class')) for r in meas)),
                   unmatched=[r['feature_air_A'] for r in unmatched], nf_complexes=complexes)
    receipt = dict(schema='rya1395.tc-product-v104', status='CANDIDATE_HOLD', publication_changed=False,
                   summary=summary, inputs={str(p.relative_to(ROOT)): sha(p) for p in (LINELIST, CANONICAL, GRADED, SOLAR)})
    (OUT / 'receipt.json').write_text(json.dumps(receipt, indent=1) + '\n')
    print(json.dumps(summary, indent=1))
    for r in meas:
        print(f"{r['feature_air_A']:10.3f} d={r['max_depth']:.3f} {str(r.get('model_class')):6s} "
              f"model {r.get('model_loggf')} sig {r.get('model_sigma_dex')} ll {r['linelist_loggf']} "
              f"can {r['canonical_loggf']} ({r['canonical_nist_class']}) dLi {r.get('d_model_minus_li')} {r.get('transition', '')}")
    return 0


if __name__ == '__main__':
    sys.exit(main())
