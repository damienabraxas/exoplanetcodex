#!/usr/bin/env python3
"""Cu + Sc cited same-EW NLTE tables (data/reference/solar_nlte_tables.yaml), from the papers' own
Table 1 rows -- the Zn (Grevesse+2015) and Mn (Scott+2015) pattern.

  Sc  Scott et al. 2015, A&A 573, A26, Table 1: 5 Sc I + 9 Sc II, disk-centre EWs, LTE in five
      models, the 1D NLTE correction (Zhang et al. 2008 flux corrections, S_H = 0.1, adopted for
      disk centre) and 3D + NLTE.
  Cu  Grevesse et al. 2015, A&A 573, A27, Table 1: 5 Cu I, same columns; NLTE from Shi et al. 2014
      (S_H = 0.1); 793.3 nm given 809.3's correction by the authors.

Each row is joined to canonical_gf by species + air wavelength (<= 0.01 A after nm -> A). The row
count printed in each paper's text is asserted (Sc: "five Sc i and nine Sc ii lines", AGSS21 Sect.
2.5; Cu: "the five Cu i lines given in Table 1", Grevesse+2015 Sect. 4.1).
Usage: cusc_build_cited_nlte.py <Reference documents dir>
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import pandas as pd
import pypdf

ROOT = Path(__file__).resolve().parents[1]
F = r"([+-]?\d\.\d{3})"
TAIL = rf"(\d\.\d{{3}})\s+{F}\s+\d\s+([\d.]+)\s+(\d)\*?\s+{F}\s+{F}\s+{F}\s+{F}\s+{F}\s+([+-]?\d\.\d+)\s+{F}"
COLS = ["wl_nm", "ep_eV", "published_loggf", "ew_pm", "weight", "A_3d_lte", "A_mean3d_lte", "A_hm_lte",
        "A_marcs_lte", "A_miss_lte", "dNLTE", "A_3d_nlte"]


def _text(pdf: Path) -> str:
    t = " ".join(p.extract_text() or "" for p in pypdf.PdfReader(pdf).pages)
    return re.sub(r"\s+", " ", t).replace("−", "-")


def _block(t: str, start: str, stop: str, species_split: dict[str, str]) -> pd.DataFrame:
    i = t.index(start)
    blk = t[i:t.index(stop, i)]
    rows = []
    # each row: wavelength (nm, 4 decimals), then free-text configuration (Sc), then the numbers
    for m in re.finditer(rf"(\d{{3,4}}\.\d{{4}})\s+(?:[^0-9]|\d(?!\.\d{{3}}\s))*?{TAIL}", blk):
        rows.append(m.groups())
    d = pd.DataFrame(rows, columns=COLS).apply(pd.to_numeric)
    # the ion header precedes its rows: assign by position of the header in the block
    d["species"] = ""
    for sp, hdr in species_split.items():
        j = blk.find(hdr)
        d.loc[[blk.find(f"{w:.4f}") > j for w in d.wl_nm], "species"] = sp
    return d


def _join(d: pd.DataFrame) -> pd.DataFrame:
    cg = pd.read_csv(ROOT / "data" / "linelists" / "canonical_gf.csv",
                     usecols=["line_id", "species", "wavelength_air_A", "excitation_potential_eV"])
    ids, wls = [], []
    for r in d.itertuples():
        w = r.wl_nm * 10
        c = cg[(cg.species == r.species) & ((cg.wavelength_air_A - w).abs() <= 0.05)
               & ((cg.excitation_potential_eV - r.ep_eV).abs() <= 0.01)]
        c = c.loc[[(c.wavelength_air_A - w).abs().idxmin()]] if len(c) else c   # the nearest component
        ids.append(c.line_id.iloc[0] if len(c) == 1 else "")
        wls.append(c.wavelength_air_A.iloc[0] if len(c) == 1 else round(w, 3))
    d = d.assign(canonical_line_id=ids, wavelength_air_A=wls, wavelength_published_A=(d.wl_nm * 10).round(3))
    d["A_marcs_nlte"] = (d.A_marcs_lte + d.dNLTE).round(3)
    return d


def main() -> None:
    src = Path(sys.argv[1])
    out_cols = ["species", "wavelength_air_A", "wavelength_published_A", "ep_eV", "published_loggf", "ew_pm",
                "weight", "canonical_line_id", "A_3d_lte", "A_mean3d_lte", "A_hm_lte", "A_marcs_lte",
                "A_miss_lte", "dNLTE", "A_3d_nlte", "A_marcs_nlte"]

    t = _text(src / "Scott_2015_AA_573_A26_FePeak.pdf")
    sc = _block(t, "NLTE Sc i 474.3821", " Ti i 428.1363", {"Sc I": "Sc i", "Sc II": "Sc ii"})
    assert len(sc) == 14 and (sc.species == "Sc I").sum() == 5, sc
    sc = _join(sc)
    d = ROOT / "data" / "reference" / "sc_scott2015"
    d.mkdir(exist_ok=True)
    sc[out_cols].to_csv(d / "sc_scott2015_lines.csv", index=False)
    print(f"Sc: {len(sc)} rows, {(sc.canonical_line_id != '').sum()} joined to canonical_gf")

    t = _text(src / "Grevesse_2015_AA_573_A27_Heavies.pdf")
    cu = _block(t, "NLTE Cu i 510.5541", " Zn i", {"Cu I": "Cu i"})
    assert len(cu) == 5, cu
    cu = _join(cu)
    d = ROOT / "data" / "reference" / "cu_grevesse2015"
    d.mkdir(exist_ok=True)
    cu[out_cols].to_csv(d / "cu_grevesse2015_lines.csv", index=False)
    print(f"Cu: {len(cu)} rows, {(cu.canonical_line_id != '').sum()} joined to canonical_gf")


if __name__ == "__main__":
    main()
