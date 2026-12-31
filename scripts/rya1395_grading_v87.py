"""RYA-1395 v87: accuracy classes for the v86 n5 RCI (Breit + QED) E1 data, by Li 2023's own rule. HOLD, report only.

No solver runs. Reads the v86 report CSV (loggf_vs_li2023.csv) and Li 2023 Table A2.

Rule (Li et al. 2023, A&A 674, A54, Sect. 3.2.3 and Table 5, the dT~ procedure that gives Table A2's Acc column):
    dT    = |A_B - A_C| / max(A_B, A_C), both gauges at the experimental (NIST) wavelength;
    dT_av = mean dT over the transitions in the same A bin: A < 1e-2, 1e-2..1e1, 1e1..1e3, 1e3..5e5, 5e5..3.5e6, >= 3.5e6 s-1;
    dT~   = max(dT, dT_av);  class A <= 3 %, B <= 10 %, C <= 25 %, D <= 50 %, E > 50 %.
Li's CF refinement needs cancellation factors GRASP2018 rtransition does not print, so it is not used (nor is it by
Li's published Acc column). At the NIST wavelength A_B / A_C = gf_B / gf_C, with our Coulomb gf rescaled by
2 log10(sigma_model / sigma_NIST) (GRASP's Coulomb S carries 1 / omega_model^2; the v77 lesson).

Control (gate): the same code applied to Li's own Table A2 (their A_B and dT) must reproduce Li's Acc column, up to
0.5 % of lines and each only to an adjacent class (Li prints dT to 4 decimals, so a boundary line can round across;
measured 987 / 989 before launch, both listed in the receipt).
Reported: our class per line; the class confusion against Li; whether our class covers our distance from Li;
the same with gf summed over the unresolved 4f/5f J pairs (5F_J + 3F_J lie within 0.5 cm-1 in Li Table A1, so
only their sum is observable); our lines vs every experimental gf Li Table 3 quotes.
"""
import argparse
import csv
import json
import math
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
import re
import statistics
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rya1395_s0_e1_report as REP  # noqa: E402

SCHEMA = 'rya1395.grading-v87b'   # v87 FAILED_RETAINED: Table 3 blend 'J 1+2' unmatched
BINS = (1e-2, 1e1, 1e3, 5e5, 3.5e6)
LIMITS = (('A', 0.03), ('B', 0.10), ('C', 0.25), ('D', 0.50))
CLASSES = 'ABCDE'
CONTROL_MAX_FRAC = 0.005   # Li prints dT to 4 decimals: a line at a class boundary can round across it
TOL_DEX = {c: math.log10(1 + u) for c, u in LIMITS} | {'E': math.log10(2.0)}


def a_bin(a):
    return sum(a >= b for b in BINS)


def classify(dt):
    return next((c for c, u in LIMITS if dt <= u), 'E')


def dt_tilde(items):
    """items: list of (A, dT). Returns dT~ per item and the bin means."""
    by = defaultdict(list)
    for a, dt in items:
        by[a_bin(a)].append(dt)
    av = {b: statistics.fmean(v) for b, v in by.items()}
    return [max(dt, av[a_bin(a)]) for a, dt in items], {str(b): dict(n=len(by[b]), dT_av=av[b]) for b in sorted(av)}


def j_of(label):
    return int(label.split()[-1])


def a_rate(gf, sigma, g_upper):
    return 6.6702e15 * gf / (g_upper * (1e8 / sigma) ** 2)


def control(li_table):
    rows = REP.table_rows(li_table)
    items = [(float(r[14]), float(r[16])) for r in rows]
    dtt, bins = dt_tilde(items)
    got = [classify(x) for x in dtt]
    want = [r[19].strip() for r in rows]
    agree = sum(g == w for g, w in zip(got, want))
    miss = [dict(line=f'{r[5].strip()} {r[6]} -> {r[1].strip()} {r[2]}', nm=float(r[9]), A=float(r[14]), dT=float(r[16]),
                 dT_tilde=round(x, 5), li=w, ours=g) for r, x, g, w in zip(rows, dtt, got, want) if g != w]
    ok = len(miss) <= CONTROL_MAX_FRAC * len(rows) and all(abs(CLASSES.index(m['li']) - CLASSES.index(m['ours'])) == 1 for m in miss)
    return dict(n=len(rows), agree=agree, mismatches=miss, bins=bins), ok


def f_key(label):
    cfg, mult_l, j = re.match(r'(\S+)\s+(\S+)\s+(\d+)$', label).groups()
    return (cfg, '*', j) if cfg[-1] == 'f' else (cfg, mult_l, j)


def grade(e1_csv):
    rows = [r for r in csv.DictReader(open(e1_csv, newline=''))]
    items = []
    for r in rows:
        sig = float(r['sigma_nist'])
        b = float(r['loggf_B'])
        c = float(r['loggf_C']) + 2 * math.log10(float(r['sigma_model']) / sig)
        if not (math.isfinite(b) and math.isfinite(c)):
            raise ValueError(f'non-finite gf: {r["lower"]} -> {r["upper"]}')
        r['loggf_C_scaled'] = c
        r['dT'] = 1 - 10 ** (-abs(b - c))
        r['A_B'] = a_rate(10 ** b, sig, 2 * j_of(r['upper']) + 1)
        items.append((r['A_B'], r['dT']))
    dtt, bins = dt_tilde(items)
    for r, x in zip(rows, dtt):
        r['dT_tilde'] = x
        r['acc'] = classify(x)
    return rows, bins


def coverage(rows):
    """Does our class tolerance cover our distance from Li (Li's own tolerance added linearly in dex)?"""
    out = {}
    g = [r for r in rows if r['d_B']]
    for c in CLASSES:
        rs = [r for r in g if r['acc'] == c]
        if rs:
            ok = sum(abs(float(r['d_B'])) <= TOL_DEX[c] + TOL_DEX[r['li_acc']] for r in rs)
            out[c] = dict(n=len(rs), covered=ok, frac=round(ok / len(rs), 3),
                          median_abs_d=round(statistics.median(abs(float(r['d_B'])) for r in rs), 4))
    return out


def summed_f(rows):
    g = defaultdict(list)
    for r in rows:
        if r['d_B']:
            g[(f_key(r['lower']), f_key(r['upper']))].append(r)
    out = []
    for k, v in g.items():
        if len(v) < 2 or not any(x[0][-1] == 'f' for x in k):
            continue
        ours = math.log10(sum(10 ** float(r['loggf_B']) for r in v))
        li = math.log10(sum(10 ** float(r['li_loggf_B']) for r in v))
        worst = max(v, key=lambda r: CLASSES.index(r['acc']))['acc']
        out.append(dict(lower=' '.join(k[0]), upper=' '.join(k[1]), n=len(v), loggf_sum=round(ours, 4),
                        li_loggf_sum=round(li, 4), d=round(ours - li, 4),
                        individual_median_abs_d=round(statistics.median(abs(float(r['d_B'])) for r in v), 4),
                        our_worst_acc=worst))
    return out


def experimental(rows, table3):
    """Li Table 3 quotes a blend as J '1+2': our gf is summed over every listed J pair (unc. gf-weighted dT~)."""
    out = []
    for e in csv.DictReader(open(table3, newline='')):
        jl, ju = e['lower_J'].split('+'), e['upper_J'].split('+')
        cand = [r for r in rows if abs(float(r['lam_vac_nm']) - float(e['lambda_vac_nm'])) < 0.02
                and r['lower'].split()[-1] in jl and r['upper'].split()[-1] in ju]
        if len(cand) != len(jl) * len(ju):
            raise ValueError(f'experimental line {e["lambda_vac_nm"]} J {e["lower_J"]}-{e["upper_J"]}: {len(cand)} matches')
        gf = sum(10 ** float(r['loggf_B']) for r in cand)
        unc = sum(10 ** float(r['loggf_B']) * r['dT_tilde'] for r in cand) / gf
        z = (gf - float(e['exp_gf'])) / float(e['exp_sigma'])
        out.append(dict(nm=float(e['lambda_vac_nm']), J=f'{e["lower_J"]}-{e["upper_J"]}', ref=e['exp_ref'],
                        exp_gf=float(e['exp_gf']), exp_sigma=float(e['exp_sigma']), our_gf=round(gf, 5),
                        our_acc=max((r['acc'] for r in cand), key=CLASSES.index), our_unc=round(unc, 4),
                        li_gf=float(e['li_gf_B']), z_exp=round(z, 2),
                        within_exp_plus_our=abs(gf - float(e['exp_gf'])) <= float(e['exp_sigma']) + unc * gf))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--e1-csv', type=Path, required=True)
    ap.add_argument('--li-table', type=Path, required=True)
    ap.add_argument('--table3', type=Path, required=True)
    ap.add_argument('--out', type=Path, required=True)
    ap.add_argument('--tag', default='v86', help='names the graded CSV (graded_<tag>.csv); v92 grades v91c')
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=False)
    receipt = dict(schema=SCHEMA, status='RUNNING', scientific_admission='HOLD', adoption_allowed=False,
                   declared='RYA-1395 (v87 declaration)', started_utc=datetime.now(timezone.utc).isoformat(),
                   inputs={k: dict(path=str(getattr(a, k)), sha256=__import__('hashlib').sha256(getattr(a, k).read_bytes()).hexdigest())
                           for k in ('e1_csv', 'li_table', 'table3')})
    rpath = a.out / 'receipt.json'
    try:
        receipt['control_li_reproduced'], ok = control(a.li_table)
        if not ok:
            raise ValueError(f'control: the dT~ rule does not reproduce Li Table A2 Acc '
                             f'({receipt["control_li_reproduced"]["agree"]}/{receipt["control_li_reproduced"]["n"]})')
        rows, bins = grade(a.e1_csv)
        receipt['our_bins'] = bins
        receipt['our_classes'] = dict(sorted(Counter(r['acc'] for r in rows).items()))
        g = [r for r in rows if r['li_acc']]
        receipt['li_classes_same_lines'] = dict(sorted(Counter(r['li_acc'] for r in g).items()))
        receipt['confusion_li_to_ours'] = {f'{li}->{c}': n for (li, c), n in
                                          sorted(Counter((r['li_acc'], r['acc']) for r in g).items())}
        receipt['coverage_vs_li'] = coverage(rows)
        fs = summed_f(rows)
        receipt['f_pairs_summed'] = dict(groups=len(fs), median_abs_d_summed=round(statistics.median(abs(x['d']) for x in fs), 4),
                                        median_abs_d_individual=round(statistics.median(x['individual_median_abs_d'] for x in fs), 4),
                                        rows=fs)
        receipt['experimental_gf'] = experimental(rows, a.table3)
        cols = ['lam_vac_nm', 'lower', 'upper', 'loggf_B', 'loggf_C_scaled', 'dT', 'A_B', 'dT_tilde', 'acc',
                'li_loggf_B', 'li_acc', 'd_B', 'model_order_flipped']
        with open(a.out / f'graded_{a.tag}.csv', 'w', newline='') as fh:
            w = csv.DictWriter(fh, fieldnames=cols, extrasaction='ignore')
            w.writeheader()
            w.writerows(rows)
        receipt['status'] = 'COMPLETE_REVIEW_REQUIRED'
    except Exception as exc:  # noqa: BLE001 - every failure is retained
        receipt.update(status='FAILED_RETAINED', error=f'{type(exc).__name__}: {exc}')
        raise
    finally:
        receipt['finished_utc'] = datetime.now(timezone.utc).isoformat()
        rpath.write_text(json.dumps(receipt, indent=1, default=str))


if __name__ == '__main__':
    main()
