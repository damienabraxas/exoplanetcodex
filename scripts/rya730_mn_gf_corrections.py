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
LAB = {"gf_089918": 6013.51, "gf_089920": 6016.67, "gf_089927": 6021.82}
SCALE_DEX, SCALE_SIGMA = -0.13, 0.035
SCALE_TAG = "MN_BOOTH84_3EV_RESCALED"
#: set lines: their gf and sigma arrive through the MN_AGSS21 adoption (prepare --apply)
SET_LINES = {"gf_088548", "gf_088664", "gf_088669", "gf_088683", "gf_088696", "gf_088698"}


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
    out["gf_171110"] = dict(log_gf=mn.log_gf["gf_168309"], hfs_n_components=int(mn.hfs_n_components["gf_168309"]),
                            loggf_reference=mn.loggf_reference["gf_168309"],
                            gf_source_doi=mn.gf_source_doi["gf_168309"],
                            adjudication_status="duplicate_of_gf_168309_rya730", _why="C fragment of 12975.91")
    for lid, r in mn[mn.gf_sigma_dex.notna() | mn.index.isin(["gf_089341"])].iterrows():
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
    print(f"{len(p)} rows, {len(log)} fields")
    if "--apply" in sys.argv and log:
        CANON.write_text("".join(lines), encoding="utf-8")
        LOG.parent.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(log).to_csv(LOG, index=False, lineterminator="\n", mode="a", header=not LOG.exists())
        print("applied; logged to", LOG.relative_to(ROOT))
    return 0


if __name__ == "__main__":
    sys.exit(main())
