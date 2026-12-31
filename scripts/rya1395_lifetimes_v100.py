"""RYA-1395 v100: radiative lifetimes of O I from our model's E1 rates, against Li 2023 and every experiment in Li's
Table 2. HOLD, report only. No solver runs.

Declared on RYA-1395 before running (Ryan, 12-22: "keep v91c, continue to next stage").

tau(upper) = 1 / sum over lower levels of A(upper -> lower), E1 only (Li's Table A1 lifetimes are E1 only too),
both gauges. A = 6.6702e15 * gf / (g_u * lambda_vac[A]^2) at the NIST wavelength; Coulomb gf rescaled by
2 log10(sigma_model / sigma_NIST) (GRASP Coulomb S carries 1 / omega_model^2; the v77 lesson).

Gates (fail = FAILED_RETAINED, nothing reported as a result):
  (c) control: the same summation over Li's own Table A2 A values reproduces Li's Table A1 lifetimes. First run
      (FAILED_RETAINED, 36/76): A2 is at NIST wavelengths, A1 at Li's MCDHF energies (even levels 2-7 % short,
      = (sigma_MCDHF/sigma_NIST)^3). The control rescales each A2 rate by that cube; residual mismatch above 2 % then
      measures list truncation, and those levels are excluded from the Li comparison. Our tau is at NIST energies
      (what an experiment measures), so it is compared with Li's A2 summed at NIST energies (same convention);
      Li's published A1 values are reported beside it.
  (k) completeness: per upper level, the share of Li's A2 decay rate in channels our E1 list does not have. A level
      missing more than 2 % of Li's rate is flagged and kept out of the verdict.
  (t) transcription: Li Table 2 (data/audit/rya1395/lifetimes_v100/li2023_table2_lifetimes.csv) is checked against
      Li's own Table A1: each row's "Present" B value must equal Li's A1 tau_l for the stated J to 1 % (that is how
      the J each term-level row quotes is fixed), and against the prose of Li Sect. 3.1 (asserted below).

Reported: our tau_B / tau_C for every level with complete channels; ratio to Li per level (median, spread, worst);
per Table 2 state, ours vs Li vs every experiment (z = (ours - exp) / sigma_exp), and which experiments agree with ours.
"""
import argparse
import csv
import hashlib
import json
import math
import statistics
import sys
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rya1395_s0_e1_report as REP  # noqa: E402

A_CONST = 6.6702e15    # A [s-1] = A_CONST * gf / (g_u * lambda_A^2)
MAX_SHORTFALL = 0.02


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def key_str(k):
    return ' '.join(map(str, k))


def ours(e1_csv):
    """Sum A per upper level from our E1 report CSV (gf at the NIST wavelength)."""
    rate, chans = defaultdict(lambda: [0.0, 0.0]), defaultdict(set)
    for r in csv.DictReader(open(e1_csv)):
        if '' in (r['loggf_B'], r['loggf_C'], r['sigma_model'], r['sigma_nist']):
            continue
        gB, gC = float(r['loggf_B']), float(r['loggf_C'])
        if not (math.isfinite(gB) and math.isfinite(gC)):
            continue
        gC += 2 * math.log10(float(r['sigma_model']) / float(r['sigma_nist']))
        g_u = 2 * int(r['upper'].split()[-1]) + 1
        lam_A = 10 * float(r['lam_vac_nm'])
        for i, g in enumerate((gB, gC)):
            rate[r['upper']][i] += A_CONST * 10 ** g / (g_u * lam_A ** 2)
        chans[r['upper']].add(r['lower'])
    return rate, chans


def li_a2(path, energies):
    """Li's A2 rates are adjusted to NIST wavelengths; their A1 lifetimes are at their own MCDHF energies. rate = at
    NIST (B, C); rate_comp = rescaled by (sigma_MCDHF / sigma_NIST)^3 (A = sigma^3 S), the convention of A1."""
    rate, rate_comp, chan = defaultdict(lambda: [0.0, 0.0]), defaultdict(lambda: [0.0, 0.0]), defaultdict(dict)
    for r in REP.table_rows(path):
        up, lo = key_str(REP.key_from_li(r[1], r[2], r[3])), key_str(REP.key_from_li(r[5], r[6], r[7]))
        aB, aC = float(r[14]), float(r[15])
        (cu, nu), (cl, nl) = energies[up], energies[lo]
        f = ((cu - cl) / (nu - nl)) ** 3
        for i, x in enumerate((aB, aC)):
            rate[up][i] += x
            rate_comp[up][i] += x * f
        chan[up][lo] = aB
    return rate, rate_comp, chan


def li_a1(path):
    out, energies = {}, {}
    for r in REP.table_rows(path):
        k = key_str(REP.key_from_li(r[2], r[3], r[4]))
        energies[k] = (float(r[6]), float(r[7]))   # (E_MCDHF, E_NIST)
        if r[9].strip() and r[10].strip():
            out[k] = (float(r[9]), float(r[10]))
    return out, energies


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for k in ('e1-csv', 'li-a1', 'li-a2', 'table2', 'out'):
        ap.add_argument(f'--{k}', type=Path, required=True)
    ap.add_argument('--model', default='v91c')
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=False)
    receipt = dict(schema='rya1395.lifetimes-v100', status='RUNNING', scientific_admission='HOLD', adoption_allowed=False,
                   declared='RYA-1395 (v100 declaration)', model=a.model, started_utc=datetime.now(timezone.utc).isoformat(),
                   inputs={k: dict(path=str(getattr(a, k.replace('-', '_'))), sha256=sha(getattr(a, k.replace('-', '_'))))
                           for k in ('e1-csv', 'li-a1', 'li-a2', 'table2')})
    save = lambda: (a.out / 'receipt.json').write_text(json.dumps(receipt, indent=1, default=str) + '\n')
    try:
        A1, energies = li_a1(a.li_a1)
        L_rate, L_comp, L_chan = li_a2(a.li_a2, energies)
        O_rate, O_chan = ours(a.e1_csv)

        # (c) control: Li's A2 sums vs Li's A1 lifetimes
        ctrl, short_li = [], set()
        for k, (tl, tv) in A1.items():
            if k not in L_rate:
                continue
            r = (1 / L_comp[k][0]) / tl
            ctrl.append((k, r))
            if abs(r - 1) > MAX_SHORTFALL:
                short_li.add(k)
        if not ctrl:
            raise ValueError('control: no level of Li A1 found in Li A2')
        within = [k for k, r in ctrl if abs(r - 1) <= MAX_SHORTFALL]
        raw = [(1 / L_rate[k][0]) / A1[k][0] for k, _ in ctrl]
        receipt['control_li_a2_vs_a1'] = dict(levels=len(ctrl), within_2pct=len(within),
                                              median_ratio=statistics.median(r for _, r in ctrl),
                                              median_ratio_without_energy_rescale=statistics.median(raw),
                                              within_2pct_without_rescale=sum(abs(x - 1) <= MAX_SHORTFALL for x in raw),
                                              outside=sorted(((k, round(r, 4)) for k, r in ctrl if k in short_li),
                                                             key=lambda x: -abs(x[1] - 1)))
        if len(within) < 0.8 * len(ctrl):
            raise ValueError(f'control: Li A2 reproduces Li A1 for only {len(within)}/{len(ctrl)} levels')

        # (k) completeness of our channels against Li's
        incomplete = {}
        for up, ch in L_chan.items():
            tot = sum(ch.values())
            miss = sum(v for lo, v in ch.items() if lo not in O_chan.get(up, set()))
            if tot > 0 and miss / tot > MAX_SHORTFALL:
                incomplete[up] = round(miss / tot, 4)
        receipt['our_channel_shortfall_over_2pct'] = dict(sorted(incomplete.items(), key=lambda x: -x[1]))

        # per-level comparison with Li A1
        rows = []
        for k, (tl, tv) in sorted(A1.items(), key=lambda x: x[0]):
            if k not in O_rate or k not in L_rate:
                continue
            tB, tC = 1 / O_rate[k][0], 1 / O_rate[k][1]
            lnB, lnC = 1 / L_rate[k][0], 1 / L_rate[k][1]
            rows.append(dict(level=k, tau_B=tB, tau_C=tC, li_nist_tau_B=lnB, li_nist_tau_C=lnC, li_a1_tau_B=tl, li_a1_tau_C=tv,
                             ratio_B=tB / lnB, ratio_C=tC / lnC,
                             gauge_pct=100 * abs(tB - tC) / max(tB, tC), li_gauge_pct=100 * abs(tl - tv) / max(tl, tv),
                             our_incomplete=k in incomplete, li_list_short=k in short_li))
        with open(a.out / f'lifetimes_{a.model}.csv', 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        clean = [r for r in rows if not r['our_incomplete'] and not r['li_list_short']]
        dl = [math.log10(r['ratio_B']) for r in clean]
        receipt['vs_li_a1'] = dict(
            levels=len(rows), clean=len(clean),
            median_ratio_B=statistics.median(r['ratio_B'] for r in clean),
            median_abs_dex_B=statistics.median(abs(x) for x in dl),
            frac_within_10pct_B=sum(abs(r['ratio_B'] - 1) <= 0.10 for r in clean) / len(clean),
            frac_within_25pct_B=sum(abs(r['ratio_B'] - 1) <= 0.25 for r in clean) / len(clean),
            median_gauge_pct=statistics.median(r['gauge_pct'] for r in clean),
            li_median_gauge_pct=statistics.median(r['li_gauge_pct'] for r in clean),
            worst=[dict(level=r['level'], ratio_B=round(r['ratio_B'], 3)) for r in
                   sorted(clean, key=lambda r: -abs(math.log10(r['ratio_B'])))[:12]])
        save()

        # (t) Table 2 transcription + experiments
        t2 = list(csv.DictReader(open(a.table2)))
        exp_rows, states = [], {}
        for r in t2:
            unit = {'us': 1e-6, 'ns': 1e-9}[r['unit']]
            k = r['level']
            if k not in A1:
                raise ValueError(f'(t) {k} not in Li A1')
            pres = float(r['li_present_B']) * unit
            if abs(A1[k][0] / pres - 1) > 0.01:
                raise ValueError(f'(t) {k}: Li Table 2 present {pres:.4g} s vs Li A1 {A1[k][0]:.4g} s')
            if k not in O_rate:
                raise ValueError(f'(t) {k}: no E1 channel in our model')
            tB, tC = 1 / O_rate[k][0], 1 / O_rate[k][1]
            ex, es = float(r['exp']) * unit, float(r['exp_sigma']) * unit
            exp_rows.append(dict(level=k, unit=r['unit'], ref=r['ref'], exp=float(r['exp']), exp_sigma=float(r['exp_sigma']),
                                 ours_B=tB / unit, ours_C=tC / unit, li_B=A1[k][0] / unit, li_C=A1[k][1] / unit,
                                 li_nist_B=1 / L_rate[k][0] / unit, z_ours=(tB - ex) / es, z_li=(A1[k][0] - ex) / es,
                                 z_li_nist=(1 / L_rate[k][0] - ex) / es, our_incomplete=k in incomplete))
            states[k] = dict(ours_B=tB / unit, ours_C=tC / unit, li_B=A1[k][0] / unit, li_nist_B=1 / L_rate[k][0] / unit,
                             unit=r['unit'])
        # prose of Li Sect. 3.1 (the v-transcription rule): 5S2 present 209/213 us; Savage & Lawrence 1966 3S too large
        p = {(r['level'], r['ref']): r for r in exp_rows}
        assert abs(states['3s 5S 2']['li_B'] - 209) < 1, 'prose: 3s 5S2 present 209 us'
        assert p[('3s 3S 1', 'Savage & Lawrence 1966')]['exp'] > max(
            x['exp'] for x in exp_rows if x['level'] == '3s 3S 1' and x['ref'] != 'Savage & Lawrence 1966'), 'prose: SL66 too large'
        with open(a.out / f'lifetimes_vs_experiment_{a.model}.csv', 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=list(exp_rows[0]))
            w.writeheader()
            w.writerows(exp_rows)
        receipt['vs_experiment'] = dict(
            measurements=len(exp_rows), states=len(states),
            ours_within_2sigma=sum(abs(x['z_ours']) <= 2 for x in exp_rows),
            li_within_2sigma=sum(abs(x['z_li']) <= 2 for x in exp_rows),
            li_nist_within_2sigma=sum(abs(x['z_li_nist']) <= 2 for x in exp_rows),
            median_abs_z_ours=statistics.median(abs(x['z_ours']) for x in exp_rows),
            median_abs_z_li=statistics.median(abs(x['z_li']) for x in exp_rows),
            per_state={k: dict(v, ratio_to_li_nist=round(v['ours_B'] / v['li_nist_B'], 4)) for k, v in states.items()})
        receipt['status'] = 'LIFETIMES_COMPLETED_REVIEW_REQUIRED'
    except Exception as exc:
        receipt.update(status='FAILED_RETAINED', error=f'{type(exc).__name__}: {exc}')
        raise
    finally:
        receipt['finished_utc'] = datetime.now(timezone.utc).isoformat()
        save()


if __name__ == '__main__':
    main()
