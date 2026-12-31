"""RYA-1436 v2h report (Mac): Fe I s0 levels vs NIST and E1 vs the lab gf set. Report only: HOLD, no adoption.

Levels. A model level (leading LSJ component from jj2lsj) and a NIST level are compared within a group
(configuration, parity, J, 2S+1[, L]). L is used except for 3d6 4s 4p: NIST couples (4s4p) first and jj2lsj
couples 3d6(5D)4s(6D)4p, so L differs between the schemes there but S and J do not. Within a group the NIST levels
(a subset: not every level is observed) are aligned to the model levels by an order-preserving dynamic program
minimising |E_model - E_NIST - shift|, shift = the configuration's lowest-level offset. Model energies are relative
to the model level matched to NIST a 5D4 (the ground).

E1. Each lab line's lower/upper energies are matched to NIST levels (0.05 cm-1), mapped to model levels, and the
model line strength S (Babushkin B, Coulomb C) is converted to gf with the NIST wavenumber:
gf = 2 sigma S / (3 * 219474.63), as in the O reports.

The E1 tables come from rtransition rerun WITHOUT lsj.lbl files (driver v2h: E1_*_unlabelled): with them rtransition
stops at the 101st level of a block (its fused 3-digit level field; the label energies match to 1e-9 Ha), and the
shared transitions() guard missed it because a partial .t existed.

Usage: rya1436_fe1_s0_report.py RUN_DIR E1_DIR NIST_LEVELS LAB_GF OUT_DIR
  RUN_DIR  data/audit/rya1436/fe1_s0_v2h (ci-step state.lsj.lbl + receipt)
  E1_DIR   holds odd_shared/lower.upper.t, odd_own/lower.upper.t
"""
import csv
import json
import math
import re
import statistics as st
import sys
from collections import Counter, defaultdict
from pathlib import Path

HC = 219474.6313632
LVL = re.compile(r'^\s*(\d+)\s+(\d+)\s+([+-])\s+(-?\d+\.\d+)\s+([\d.]+)%')
TROW = re.compile(r'^\s*(f[12])\s*(\d+)\s+(\d+)\s+([+-])\s+(f[12])\s*(\d+)\s+(\d+)\s+([+-])\s+([\d.]+)\s+([CB])\s+(\S+)\s+(\S+)\s+(\S+)')
BROW = re.compile(r'^\s+([CB])\s+(\S+)\s+(\S+)\s+(\S+)\s*$')
MODEL_CONFS = {'+': {'3d6.4s2', '3d7.4s', '3d8', '3d6.4s.5s', '3d6.4s.4d'},
               '-': {'3d6.4s.4p', '3d7.4p', '3d6.4s.5p'}}
NO_L = {'3d6.4s.4p'}


def conf_key(tokens):
    return '.'.join(f'{nl}{occ if occ > 1 else ""}' for nl, occ in tokens)


def ours(label):
    """'3d(6)5D.4s_4D.5s_5D' -> ('3d6.4s.5s', 5, 'D')."""
    conf, term = label.rsplit('_', 1)
    toks = []
    for piece in conf.split('.'):
        m = re.match(r'(\d[spdf])(?:\((\d+)\))?', piece)
        toks.append((m[1], int(m[2] or 1)))
    return conf_key(toks), int(term[0]), term[1]


def nist_conf(c):
    c = re.sub(r'\([^)]*\)', '', c).replace(' ', '.')
    return conf_key([(nl, int(o or 1)) for nl, o in re.findall(r'(\d[spdf])(\d*)', c)])


def model_levels(path, parity):
    out, lines = [], Path(path).read_text().splitlines()
    for i, l in enumerate(lines):
        m = LVL.match(l)
        if m and m[3] == parity:
            conf, mult, L = ours(lines[i + 1].split()[-1])
            out.append(dict(pos=int(m[1]), J=int(m[2]), E_ha=float(m[4]), conf=conf, mult=mult, L=L,
                            label=lines[i + 1].split()[-1], weight=float(lines[i + 1].split()[1])))
    return out


def nist_levels(path):
    out = []
    with open(path) as f:
        for r in csv.DictReader(f, delimiter='\t'):
            u = {k: (v or '').strip().strip('"') for k, v in r.items()}
            try:
                e = float(u['Level (cm-1)'].strip('[]()?+x '))
                J = int(u['J'])
            except ValueError:
                continue
            m = re.match(r'^(?:[a-z]\s+)?(\d)([SPDFGHIKLMN])(\*?)$', u['Term'])
            if not m:
                continue                      # JK-coupled or unassigned terms
            conf = nist_conf(u['Configuration'])
            par = '-' if m[3] else '+'
            if conf in MODEL_CONFS[par]:
                out.append(dict(E=e, J=J, mult=int(m[1]), L=m[2], par=par, conf=conf, term=u['Term'],
                                nist_conf=u['Configuration']))
    return out


def group(conf, J, mult, L):
    return (conf, J, mult) if conf in NO_L else (conf, J, mult, L)


def align(model, nist, shift):
    """Order-preserving: every NIST level gets a distinct model level; model levels may be skipped."""
    n, m = len(nist), len(model)
    if n > m:
        nist = nist[:m]
        n = m
    INF = float('inf')
    D = [[INF] * (m + 1) for _ in range(n + 1)]
    D[0] = [0.0] * (m + 1)
    for i in range(1, n + 1):
        for j in range(i, m + 1):
            D[i][j] = min(D[i][j - 1], D[i - 1][j - 1] + abs(model[j - 1]['E_cm'] - nist[i - 1]['E'] - shift))
    pairs, i, j = [], n, m
    while i > 0:
        if D[i][j] == D[i][j - 1] and j > i:
            j -= 1
        else:
            pairs.append((nist[i - 1], model[j - 1]))
            i, j = i - 1, j - 1
    return pairs[::-1]


def map_levels(even, odd, nist):
    """{(par, NIST E): model level} and the per-level table."""
    allm = [dict(x, par='+') for x in even] + [dict(x, par='-') for x in odd]
    rough = min(x['E_ha'] for x in even)
    for x in allm:
        x['E_cm'] = (x['E_ha'] - rough) * HC
    g_m, g_n = defaultdict(list), defaultdict(list)
    for x in allm:
        g_m[(x['par'],) + group(x['conf'], x['J'], x['mult'], x['L'])].append(x)
    for x in nist:
        g_n[(x['par'],) + group(x['conf'], x['J'], x['mult'], x['L'])].append(x)
    shift = {}
    for c in {x['conf'] for x in nist}:
        mm = [x['E_cm'] for x in allm if x['conf'] == c]
        nn = [x['E'] for x in nist if x['conf'] == c]
        if mm and nn:
            shift[c] = min(mm) - min(nn)
    pairs, short = [], []
    for k, nl in g_n.items():
        ml = sorted(g_m.get(k, []), key=lambda x: x['E_cm'])
        nl = sorted(nl, key=lambda x: x['E'])
        if len(nl) > len(ml):
            short.append((k, len(nl), len(ml)))
        pairs += align(ml, nl, shift.get(k[1], 0.0))
    # re-zero on the model level matched to NIST a 5D4
    g = [m_ for n_, m_ in pairs if n_['E'] == 0.0]
    zero = g[0]['E_cm'] if g else 0.0
    rows = []
    for n_, m_ in pairs:
        rows.append(dict(par=n_['par'], conf=n_['conf'], nist_conf=n_['nist_conf'], term=n_['term'], J=n_['J'],
                         E_nist=n_['E'], E_model=m_['E_cm'] - zero, dE=m_['E_cm'] - zero - n_['E'],
                         model_pos=m_['pos'], model_label=m_['label'], model_weight=m_['weight']))
    return rows, short, {(r['par'], r['E_nist']): r for r in rows}


def read_t(path):
    """{(even pos, even J, odd pos, odd J): {sigma_model, S_B, S_C}}; f1 = lower file = even, f2 = odd."""
    res, cur = {}, None
    with open(path) as f:
        for l in f:
            m = TROW.match(l)
            if m:
                lv = {m[1]: (int(m[2]), int(m[3])), m[5]: (int(m[6]), int(m[7]))}
                key = lv['f1'] + lv['f2']
                cur = res.setdefault(key, dict(sigma_model=float(m[9])))
                cur[f'S_{m[10]}'] = float(m[13].replace('D', 'E'))
                continue
            b = BROW.match(l)
            if b and cur is not None:
                cur[f'S_{b[1]}'] = float(b[4].replace('D', 'E'))
    return res


def robust(d):
    if not d:
        return dict(n=0)
    med = st.median(d)
    return dict(n=len(d), median=med, sigma_mad=1.4826 * st.median([abs(x - med) for x in d]),
                rms=math.sqrt(sum(x * x for x in d) / len(d)))


def main(run_dir, e1_dir, nist_path, lab_path, out_dir):
    run, e1, out = Path(run_dir), Path(e1_dir), Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    nist = nist_levels(nist_path)
    even = model_levels(run / 'even_3_ci' / 'state.lsj.lbl', '+')
    lab = list(csv.DictReader(open(lab_path)))
    summary = dict(schema='rya1436.fe1-s0-report-v2h', admission='HOLD', variants={})
    for v in ('odd_shared', 'odd_own'):
        odd = model_levels(run / f'{v}_2_ci' / 'state.lsj.lbl', '-')
        rows, short, lmap = map_levels(even, odd, nist)
        with open(out / f'levels_{v}.csv', 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(sorted(rows, key=lambda r: r['E_nist']))
        lev = {}
        for par in '+-':
            for c in sorted(MODEL_CONFS[par]):
                d = [r['dE'] for r in rows if r['conf'] == c and r['par'] == par]
                if d:
                    lev[f'{c}{"" if par == "+" else "*"}'] = robust(d)
        t = read_t(e1 / v / 'lower.upper.t')
        lines, miss = [], Counter()
        for r in lab:
            elo, eup = float(r['elo_cm1']), float(r['eup_cm1'])
            ends = []
            for E in (elo, eup):
                hit = [x for k, x in lmap.items() if abs(k[1] - E) < 0.05]
                ends.append(hit[0] if hit else None)
            if None in ends:
                miss['level not in model configurations / not mapped'] += 1
                continue
            lo, up = ends
            if lo['par'] == up['par']:
                miss['same parity'] += 1
                continue
            ev, od = (lo, up) if lo['par'] == '+' else (up, lo)
            k = (ev['model_pos'], ev['J'], od['model_pos'], od['J'])
            T = t.get(k)
            if T is None:
                miss['no model transition (|dJ|>1?)'] += 1
                continue
            sig = eup - elo
            rec = dict(source=r['source'], wavelength_air_A=float(r['wavelength_air_A']), elo=elo, eup=eup,
                       lower=f"{lo['nist_conf']} {lo['term']} J{lo['J']}", upper=f"{up['nist_conf']} {up['term']} J{up['J']}",
                       family=f"{lo['conf']} - {up['conf']}", loggf_lab=float(r['loggf']), e_lab=float(r['e_loggf_dex']),
                       sigma_model=T['sigma_model'])
            for g in 'BC':
                gf = 2 * sig * T.get(f'S_{g}', 0.0) / (3 * HC)
                rec[f'loggf_{g}'] = math.log10(gf) if gf > 0 else float('nan')
            rec['d_B'] = rec['loggf_B'] - rec['loggf_lab']
            rec['gauge_BC'] = rec['loggf_B'] - rec['loggf_C']
            lines.append(rec)
        with open(out / f'e1_lab_{v}.csv', 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=list(lines[0]))
            w.writeheader()
            w.writerows(lines)
        fin = [x for x in lines if math.isfinite(x['d_B'])]
        fam = Counter(x['family'] for x in fin)
        summary['variants'][v] = dict(
            levels_mapped=len(rows), groups_with_fewer_model_than_nist=len(short), level_dE_cm1_by_config=lev,
            lab_lines=len(lab), lab_matched=len(fin), lab_unmatched=dict(miss),
            dlogf_B_all=robust([x['d_B'] for x in fin]),
            dlogf_B_by_source={s: robust([x['d_B'] for x in fin if x['source'] == s]) for s in sorted({x['source'] for x in fin})},
            dlogf_B_by_family={f_: robust([x['d_B'] for x in fin if x['family'] == f_]) for f_, n in fam.most_common() if n >= 5},
            gauge_abs_median=st.median([abs(x['gauge_BC']) for x in fin if math.isfinite(x['gauge_BC'])]))
    (out / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    for v, s in summary['variants'].items():
        a = s['dlogf_B_all']
        print(f"\n== {v}: {s['levels_mapped']} levels mapped; lab {s['lab_matched']}/{s['lab_lines']} matched {s['lab_unmatched']}")
        for c, d in s['level_dE_cm1_by_config'].items():
            print(f"   {c:12s} n={d['n']:3d}  dE median {d['median']:+9.0f}  sigma {d['sigma_mad']:7.0f} cm-1")
        print(f"   dlog gf (B - lab): median {a['median']:+.3f}  sigma_MAD {a['sigma_mad']:.3f}  rms {a['rms']:.3f}  |B-C| median {s['gauge_abs_median']:.3f}")
        for f_, d in s['dlogf_B_by_family'].items():
            print(f"     {f_:28s} n={d['n']:3d} median {d['median']:+.3f} sigma {d['sigma_mad']:.3f}")


if __name__ == '__main__':
    main(*sys.argv[1:6])
