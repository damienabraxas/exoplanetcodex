#!/usr/bin/env python3
"""RYA-730 -- correct the Mn rows of canonical_gf before the solar run. Atomic data only: no
solar abundance enters any decision here.

  python scripts/rya730_mn_gf_corrections.py            # show
  python scripts/rya730_mn_gf_corrections.py --apply    # edit those rows, log the old values

A  LAB      6013.51 / 6016.64 / 6021.79. Den Hartog+2011 measured all three. RYA-468 wrote the
            6016 and 6021 values on single-component duplicate rows; the rows the synthesis reads
            (6 GES components, 0.03 A away) kept an ungraded value and Booth's (via NIST, +0.087).
B  SCALE    Booth+1984's 3 eV lines, as NIST carries them. Den Hartog+2011 and Blackwell-
            Whitehead & Bergemann 2007 put that system 0.13 dex too high (Scott+2015 Sect. 6.5.1);
            against the 12 lines we hold on both scales the offset is +0.115 +/- 0.035 (2 eV
            system: +0.007), which is the shared scale error. Lines with a newer lab value have
            it; the rest get Scott's -0.13, the treatment Scott gives 4265.9 and 4457.0.
C  IR       12975.99: a 6-component fragment of the 12975.91 line (the other extract cut the
            pattern) that the resolver matched instead of the measured total.
E  BW07     Blackwell-Whitehead & Bergemann 2007 Table 1 (94 lines; PDF supplied 2026-12-22). Lab
            outranks NIST and the list value; Den Hartog's lab values stay. The five lines from
            z6D 7/2 are not transcribed: their printed gf contradict the paper's own branching
            fractions and lifetime by up to 0.6 dex. A move over 0.5 dex is held (Ryan 2026-10-23).
            Set lines keep Scott's gf; the ones he took from BW07 get its error and lab tier.
F  FRAGMENT IR hyperfine patterns wider than the catalogue's 0.10 A component gap are stored as
            several rows, one per cluster (the resolver needs them: one canonical row per list
            cluster). They are ONE transition: the strongest row is the line, the others are marked
            hfs_fragment_of_<it> so sets and coverage count it once. Where a lab total exists for
            the transition (17496.09 BW07, 13415.64 BW11), every row gets the same shift so the
            pattern sums to the lab value; its branching is untouched.
G  LAB SUM  3532.057 is one row for two transitions 0.1 A apart, 3531.99 and 3532.11. Den Hartog+2011
            measured both; neither matches the merged row alone, so it had stayed a list value. The
            row takes the sum. Both rest on the same calibration, so the errors add linearly.
H  BW05     Blackwell-Whitehead+2005 (MNRAS 361, 1281) Table 3 (PDF supplied 2026-12-24). 20 lines that
            carried its gf through VALD or GES without a grade get its printed error and the lab tier;
            no log gf moves. Lines measured by Den Hartog+2011 and the Asplund-set line keep theirs. Rows
            from w6P 7/2 and w6P 5/2 (3290.97, 3320.69, 15981.76, 16707.96) are not transcribed: their
            printed gf disagree with the paper's own transition probabilities by 0.22-0.36 dex.
D  COUNT    hfs_n_components = what the cell now synthesises (pipeline.hfs_overlay).
"""
from __future__ import annotations

import csv
import io
import math
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
CANON = ROOT / "data/linelists/canonical_gf.csv"
LOG = ROOT / "data/audit/rya730/mn_gf_corrections.csv"
DH = "Den Hartog et al. 2011 (ApJS 194, 35), machine-readable table J/ApJS/194/35 (stated uncertainty)"
DH_DOI = "10.1088/0067-0049/194/2/35"
BW = "Blackwell-Whitehead & Bergemann 2007 (A&A 472, L43), Table 1 (stated uncertainty)"
BW05 = "Blackwell-Whitehead et al. 2005 (MNRAS 361, 1281), Table 3 (stated uncertainty)"
HOLD = 0.5
HELD: list = []
LAB = {"gf_089918": 6013.51, "gf_089920": 6016.67, "gf_089927": 6021.82}
SCALE_DEX, SCALE_SIGMA = -0.13, 0.035
SCALE_TAG = "MN_BOOTH84_3EV_RESCALED"
#: set lines: their gf and sigma arrive through the MN_AGSS21 adoption (prepare --apply)
SET_LINES = {"gf_088548", "gf_088664", "gf_088669", "gf_088683", "gf_088696", "gf_088698"}


def fragments(mn, lab, out: dict) -> None:
    """Rule F, into `out`. Transitions come from the IR synthesis lists (they carry J)."""
    from config.synth_bands import GAP_BANDS, SYNTH_BANDS
    from pipeline.element_overlay import overlay_for
    names = ["NIR", "J", "H-blue", "H", "H-red", "K"]
    one = mn[(mn.species == "Mn I") & (mn.wavelength_air_A > 9199)]
    for b in ({**SYNTH_BANDS, **GAP_BANDS}[n] for n in names):
        t = pd.read_csv(b.linelist, sep="\t", low_memory=False)
        if overlay_for(b.linelist).exists():
            t = pd.concat([t, pd.read_csv(overlay_for(b.linelist), sep="\t", low_memory=False)])
        # one level's energy is printed 4.3318 and 4.3319 within one pattern: group on the gap
        t = t[t.element == "Mn 1"].sort_values("lower_state_eV")
        t = t.assign(lev=(t.lower_state_eV.diff() > .0005).cumsum()).sort_values(
            ["lev", "lower_j", "upper_j", "wave_A"])
        new = ((t.lev != t.lev.shift()) | (t.lower_j != t.lower_j.shift())
               | (t.upper_j != t.upper_j.shift()) | (t.upper_state_eV.diff().abs() > .0015)
               | (t.wave_A.diff().abs() > 1.2)).cumsum()
        for _, g in t.groupby(new):
            if len(g) < 3:
                continue
            rows = one[one.wavelength_air_A.between(g.wave_A.min() - .02, g.wave_A.max() + .02)
                       & ((one.excitation_potential_eV - g.lower_state_eV.iloc[0]).abs() < .002)
                       & ~one.adjudication_status.astype(str).str.startswith("duplicate_of")]
            # a canonical row belongs to this transition only if it is one of its own clusters
            gw, gf = g.wave_A.to_numpy(float), 10 ** g.loggf.to_numpy(float)
            cl = (g.wave_A.diff() > 0.10).cumsum().to_numpy()
            cen = [float((gw[cl == k] * gf[cl == k]).sum() / gf[cl == k].sum()) for k in set(cl)]
            rows = rows[[min(abs(w - c) for c in cen) < 0.02 for w in rows.wavelength_air_A]]
            if len(rows) < 2:
                continue
            f = 10 ** rows.log_gf.astype(float)
            head, total = f.idxmax(), math.log10(f.sum())
            w0 = float((rows.wavelength_air_A * f).sum() / f.sum())
            hit = lab[((lab.wavelength_air_A - w0).abs() < 0.3)
                      & ((lab.ep_eV - rows.excitation_potential_eV.iloc[0]).abs() < .01)]
            shift, src = 0.0, None
            if len(hit) == 1:
                src = hit.iloc[0]
                shift = float(src.loggf) - total
                if abs(shift) > HOLD:
                    HELD.append((w0, round(total, 3), src.loggf, "fragmented line moves by more than 0.5 dex"))
                    shift, src = 0.0, None
            for lid, r in rows.iterrows():
                e = {"_why": f"F fragment of one transition at {w0:.2f}"}
                if lid != head:
                    e["adjudication_status"] = f"hfs_fragment_of_{head}"
                if src is not None:
                    if abs(shift) > 1e-3:   # below the printed 0.01
                        e["log_gf"] = round(float(r.log_gf) + shift, 6)
                    if lid == head:
                        e.update(gf_sigma_dex=src.loggf_sigma_dex, lab_source_tag=src.paper, gf_tier="LAB",
                                 gf_source_doi=src.doi, adjudication_status="adopted_rya730_lab_total",
                                 loggf_reference=f"{src.paper} lab total {src.loggf:+.3f} shared over "
                                                 f"{len(rows)} hyperfine clusters")
                out[lid] = e


def plan() -> dict:
    """{line_id: {column: new value}}"""
    from pipeline.hfs_overlay import n_components
    c = pd.read_csv(CANON, low_memory=False)
    mn = c[c.species.isin(["Mn I", "Mn II"])].set_index("line_id")
    lab = pd.read_csv(ROOT / "data/reference/lab_gf_tables/lab_gf_lines.csv")
    lab = lab[(lab.paper == "denhartog2011") & (lab.species == "Mn I")]
    out: dict = {}
    for lid, w in LAB.items():
        r = lab[(lab.wavelength_air_A - w).abs() < 0.005]
        assert len(r) == 1, (lid, w)
        r = r.iloc[0]
        assert abs(mn.excitation_potential_eV[lid] - r.ep_eV) < 0.01
        out[lid] = dict(log_gf=r.loggf, gf_sigma_dex=r.loggf_sigma_dex, loggf_reference=DH, nist_grade="",
                        lab_source_tag="denhartog2011", gf_source_doi=DH_DOI, gf_tier="LAB",
                        adjudication_status="adopted_rya730_lab_table", _why="A lab value on the synthesised row")
    parts = lab[lab.wavelength_air_A.isin([3531.99, 3532.11])]
    assert len(parts) == 2 and abs(mn.wavelength_air_A["gf_160964"] - 3532.057) < 0.001
    gf = 10 ** parts.loggf.astype(float)
    out["gf_160964"] = dict(log_gf=round(math.log10(gf.sum()), 4),
                            gf_sigma_dex=round(float((gf * parts.loggf_sigma_dex).sum() / gf.sum()), 4),
                            loggf_reference=DH + "; sum of 3531.99 and 3532.11", lab_source_tag="denhartog2011",
                            gf_source_doi=DH_DOI, gf_tier="LAB", nist_grade="",
                            adjudication_status="adopted_rya730_lab_sum", _why="G lab sum of a merged row")
    booth = mn[mn.loggf_reference.astype(str).str.contains("TP ref T4649")
               & (mn.adjudication_status != "adopted_rya730_booth_rescaled")   # never lowered twice
               & mn.excitation_potential_eV.between(2.85, 3.15)]
    for lid, r in booth.iterrows():
        if lid in SET_LINES or lid in LAB:
            continue
        out[lid] = dict(log_gf=round(r.log_gf + SCALE_DEX, 3),
                        gf_sigma_dex=round(math.hypot(r.gf_sigma_dex, SCALE_SIGMA), 4),
                        loggf_reference=(f"Booth et al. 1984 via {r.loggf_reference}, lowered 0.13 dex to the "
                                         "Blackwell-Whitehead & Bergemann 2007 scale (Scott et al. 2015 Sect. 6.5.1)"),
                        lab_source_tag=SCALE_TAG, adjudication_status="adopted_rya730_booth_rescaled",
                        _why="B Booth 3 eV scale")
    bw = pd.read_csv(ROOT / "data/reference/lab_gf_tables/lab_gf_lines.csv")
    bw_all, bw = bw, bw[bw.paper == "bwb2007_mn"]
    one = mn[mn.species == "Mn I"]
    for r in bw.itertuples():
        hit = one[((one.wavelength_air_A - r.wavelength_air_A).abs() < 0.06)
                  & ((one.excitation_potential_eV - r.ep_eV).abs() < 0.01)]
        if not len(hit):
            HELD.append((r.wavelength_air_A, None, r.loggf, "no canonical row"))
            continue
        # two rows = a GES fragment beside the synthesised row, which has the more components
        lid = hit.hfs_n_components.astype(int).idxmax()
        row = hit.loc[lid]
        if row.lab_source_tag in ("denhartog2011", "bw2011_mn1") or lid in LAB:
            continue
        if str(row.adjudication_status).startswith("adopted_rya1233") or lid == "gf_089037":
            if abs(row.log_gf - r.loggf) > 0.011:
                HELD.append((r.wavelength_air_A, row.log_gf, r.loggf, "set line keeps Scott+2015's gf"))
                continue
            # 4671.69 already carries the lab error the set table states (0.0195, Den Hartog)
            sig = 0.0195 if lid == "gf_088777" else r.loggf_sigma_dex
            out.setdefault(lid, {}).update(gf_sigma_dex=sig, lab_source_tag="bwb2007_mn", gf_tier="LAB",
                                           _why="E set line, BW07 gf and printed error")
            continue
        if not str(row.adjudication_status).endswith("adopted_rya730_bw07") and abs(row.log_gf - r.loggf) > HOLD:
            HELD.append((r.wavelength_air_A, row.log_gf, r.loggf, "moves the line by more than 0.5 dex"))
            continue
        out[lid] = dict(log_gf=r.loggf, gf_sigma_dex=r.loggf_sigma_dex, loggf_reference=BW, nist_grade="",
                        lab_source_tag="bwb2007_mn", gf_source_doi=r.doi, gf_tier="LAB",
                        adjudication_status="adopted_rya730_bw07", _why="E BW07 lab value")
    for r in bw_all[bw_all.paper == "bw2005_mn1"].itertuples():
        hit = one[((one.wavelength_air_A - r.wavelength_air_A).abs() < 0.03)
                  & ((one.excitation_potential_eV - r.ep_eV).abs() < 0.01)]
        if not 3000 < r.wavelength_air_A < 9200 or hit.gf_sigma_dex.notna().any():
            continue   # outside the bands, in rule F's hands (IR), or already graded
        assert len(hit) == 1 and abs(hit.log_gf.iloc[0] - r.loggf) < 0.005, (r.wavelength_air_A, hit)
        out.setdefault(hit.index[0], {}).update(
            gf_sigma_dex=r.loggf_sigma_dex, loggf_reference=BW05, nist_grade="", lab_source_tag="bw2005_mn1",
            gf_source_doi=r.doi, gf_tier="LAB", adjudication_status="adopted_rya730_bw05", _why="H BW05 lab value")
    fragments(mn, bw_all[bw_all.paper.isin(["bwb2007_mn", "bw2011_mn1", "bw2005_mn1"])], out)
    out["gf_171110"] = dict(log_gf=mn.log_gf["gf_168309"], hfs_n_components=int(mn.hfs_n_components["gf_168309"]),
                            loggf_reference=mn.loggf_reference["gf_168309"],
                            gf_source_doi=mn.gf_source_doi["gf_168309"],
                            adjudication_status="duplicate_of_gf_168309_rya730", _why="C fragment of 12975.91")
    for lid, r in mn[mn.gf_sigma_dex.notna() | mn.index.isin({"gf_089341", *out})].iterrows():
        if r.wavelength_air_A < 4200 or r.wavelength_air_A > 9200:
            continue
        n = n_components(r.species, r.wavelength_air_A, r.excitation_potential_eV)
        if n and n != int(r.hfs_n_components):
            out.setdefault(lid, {"_why": "D component count"})["hfs_n_components"] = n
    return out


def main() -> int:
    p = plan()
    text = CANON.read_text(encoding="utf-8")
    lines = text.splitlines(keepends=True)
    head = next(csv.reader([lines[0]]))
    log = []
    for i, ln in enumerate(lines):
        lid = ln.split(",", 1)[0]
        if lid not in p:
            continue
        row = dict(zip(head, next(csv.reader([ln]))))
        # a row that lives only in an element overlay keeps saying so (run_matrix leaves such
        # rows out of every other element's cell identity)
        st = p[lid].get("adjudication_status")
        if st and row["adjudication_status"].startswith("element_overlay") and not st.startswith("element_overlay"):
            p[lid]["adjudication_status"] = f"element_overlay_{st}"
        for k, v in p[lid].items():
            if k.startswith("_") or str(row[k]) == str(v):
                continue
            log.append(dict(line_id=lid, species=row["species"], wavelength_air_A=row["wavelength_air_A"],
                            column=k, old=row[k], new=str(v), why=p[lid]["_why"]))
            row[k] = str(v)
        buf = io.StringIO(newline="")
        csv.writer(buf, lineterminator="\n").writerow([row[h] for h in head])
        lines[i] = buf.getvalue()
    for x in log:
        if x["column"] in ("log_gf", "gf_sigma_dex"):
            print(f"{x['line_id']} {x['species']} {x['wavelength_air_A']:>10} {x['column']:13s} {x['old']:>9} -> {x['new']:>7}  {x['why']}")
    for h in HELD:
        print("HELD  %.3f canonical %s, BW07 %s: %s" % h)
    print(f"{len(p)} rows, {len(log)} fields")
    if "--apply" in sys.argv and log:
        CANON.write_text("".join(lines), encoding="utf-8")
        LOG.parent.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(log).to_csv(LOG, index=False, lineterminator="\n", mode="a", header=not LOG.exists())
        print("applied; logged to", LOG.relative_to(ROOT))
    return 0


if __name__ == "__main__":
    sys.exit(main())
