"""RYA-1395 v96: layer-by-layer parity balance audit of the existing O I models. No solver; reads files only.

Declared on RYA-1395 before running. For each stage (s0, v77 n3-n5 MCDHF, v78 n6 MCDHF, v85 n5 RCI Dirac-Coulomb,
v86 n5 RCI Breit+QED, v89 n6 relabelled MCDHF-space CI, v91c n6 RCI Breit+QED; and the v94c joint s0), every level of
state.lsj.lbl in both parities is matched to Li 2023 Table A1 (NIST energy) by its leading LSJ label, and
    d = (E_level - E_even_ground) x 219474.63 - E_NIST       (cm-1; even ground = 2p4 3P2 of the SAME stage)
is summarised by family (configuration of the outer electron) and parity. The parity offset is
    mean d(odd families) - mean d(even 2p3 nl families)
i.e. the rigid shift between the two orbital sets, free of the 2p4 ground's own correlation error, which is
reported separately (d of 2p4 1D2, 1S0 and the mean even-excited d, which carries the ground error).
Report only.
"""
import argparse
from collections import defaultdict
import json
from pathlib import Path
import statistics
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rya1395_s0_e1_report as REP  # noqa: E402

HC = 219474.6313632
STAGES = [  # (stage, even path, odd path) relative to runs/
    ('s0 separate (v72/v75)', 'mcdhf_s0_v72_even/even_7_ci', 'mcdhf_s0_v75_odd/odd_7_ci'),
    ('s0 joint core (v94c)', 'joint_s0_v94c/even_7_ci', 'joint_s0_v94c/odd_7_ci'),
    ('n3 MCDHF (v77)', 'mcdhf_layers_v77/n3_even', 'mcdhf_layers_v77/n3_odd'),
    ('n4 MCDHF (v77)', 'mcdhf_layers_v77/n4_even', 'mcdhf_layers_v77/n4_odd'),
    ('n5 MCDHF (v77)', 'mcdhf_layers_v77/n5_even', 'mcdhf_layers_v77/n5_odd'),
    ('n6 MCDHF (v78)', 'mcdhf_layers_v78/n6_even', 'mcdhf_layers_v78/n6_odd'),
    ('n6 CI relabelled (v89)', 'relabel_control_v89/n6_relabel_even', 'relabel_control_v89/n6_relabel_odd'),
    ('n5 RCI DC (v85)', 'rci_n5_v85/even', 'rci_n5_v85/odd'),
    ('n5 RCI Breit+QED (v86)', 'rci_n5_breit_qed_v86/even', 'rci_n5_breit_qed_v86/odd'),
    ('n6 RCI Breit+QED (v91c)', 'rci_n6_v91c/even', 'rci_n6_v91c/odd'),
    ('n3 MCDHF joint core (v97)', 'layers_joint_core_v97/n3_even', 'layers_joint_core_v97/n3_odd'),
    ('n4 MCDHF joint core (v97)', 'layers_joint_core_v97/n4_even', 'layers_joint_core_v97/n4_odd'),
    ('n5 MCDHF joint core (v97)', 'layers_joint_core_v97/n5_even', 'layers_joint_core_v97/n5_odd'),
    ('n6 MCDHF joint core (v97)', 'layers_joint_core_v97/n6_even', 'layers_joint_core_v97/n6_odd'),
    ('n6 RCI B+QED joint (v98)', 'rci_n6_v98/even', 'rci_n6_v98/odd'),
]


def read(path):
    """[(key, J, parity, E_Ha)] from a state.lsj.lbl."""
    out, lines = [], path.read_text().splitlines()
    for i, l in enumerate(lines):
        m = REP.LVL.match(l)
        if m:
            out.append((REP.key_from_ours(lines[i + 1].split()[-1], int(m[2])), m[3], float(m[4])))
    return out


def stage(runs, even, odd, nist):
    lv = read(runs / even / 'state.lsj.lbl') + read(runs / odd / 'state.lsj.lbl')
    g = [e for k, p, e in lv if k == ('2p(4)', '3P', 2)]
    if len(g) != 1:
        raise ValueError(f'{even}: {len(g)} ground levels')
    fam, unmatched = defaultdict(list), []
    rows = []
    for k, p, e in lv:
        if k not in nist:
            unmatched.append(k)
            continue
        d = (e - g[0]) * HC - nist[k]
        rows.append(dict(key=list(k), parity=p, d=round(d, 1)))
        if k[0] != '2p(4)' or k != ('2p(4)', '3P', 2):
            fam[(p, k[0])].append(d)
    even_exc = [d for (p, c), v in fam.items() if p == '+' and c != '2p(4)' for d in v]
    odd_all = [d for (p, c), v in fam.items() if p == '-' for d in v]
    s5 = next((r['d'] for r in rows if r['key'] == ['3s', '5S', 2]), None)
    return dict(
        ground_Ha=g[0], matched=len(rows), unmatched=len(unmatched),
        even_excited_mean=round(statistics.fmean(even_exc), 1), even_excited_sd=round(statistics.pstdev(even_exc), 1),
        odd_mean=round(statistics.fmean(odd_all), 1), odd_sd=round(statistics.pstdev(odd_all), 1),
        parity_offset=round(statistics.fmean(odd_all) - statistics.fmean(even_exc), 1),
        d_3s_5S2=s5,
        d_1D2=next((r['d'] for r in rows if r['key'] == ['2p(4)', '1D', 2]), None),
        d_1S0=next((r['d'] for r in rows if r['key'] == ['2p(4)', '1S', 0]), None),
        families={f'{p}{c}': dict(n=len(v), mean=round(statistics.fmean(v), 1)) for (p, c), v in sorted(fam.items())},
        levels=rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--runs', type=Path, required=True)
    ap.add_argument('--nist-table', type=Path, required=True)
    ap.add_argument('--out', type=Path, required=True)
    a = ap.parse_args()
    nist = {REP.key_from_li(r[2], r[3], r[4]): float(r[7]) for r in REP.table_rows(a.nist_table)}
    out = dict(schema='rya1395.balance-audit-v96', declared='RYA-1395 (v96 declaration)', stages={})
    for name, ev, od in STAGES:
        out['stages'][name] = stage(a.runs, ev, od, nist)
    a.out.write_text(json.dumps(out, indent=1) + '\n')
    print(f'{"stage":26s} {"grd->exc even":>13s} {"odd":>9s} {"offset":>9s} {"sd e/o":>13s} {"5S2":>8s} {"1D2":>7s} {"1S0":>7s} m/u')
    for k, s in out['stages'].items():
        print(f'{k:26s} {s["even_excited_mean"]:13.0f} {s["odd_mean"]:9.0f} {s["parity_offset"]:9.0f} '
              f'{s["even_excited_sd"]:6.0f}/{s["odd_sd"]:<6.0f} {s["d_3s_5S2"]:8.0f} {s["d_1D2"]:7.0f} {s["d_1S0"]:7.0f} '
              f'{s["matched"]}/{s["unmatched"]}')


if __name__ == '__main__':
    main()
