#!/usr/bin/env python3
"""RYA-730 -- add the Blackwell-Whitehead & Bergemann 2007 lab lines the NIR list (9200-13000 A)
lacks, through the ORCH's own add path (pipeline.published_line_add) and its clash guard.

  python scripts/rya730_add_mn_nir_lab_lines.py            # show
  python scripts/rya730_add_mn_nir_lab_lines.py --apply    # Sirius: needs the VALD hfs-on extracts
"""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from pipeline import published_line_add as pla  # noqa: E402

PAPER = "bwb2007_mn"


def main() -> int:
    lab = pd.read_csv(ROOT / "data/reference/lab_gf_tables/lab_gf_lines.csv")
    lab = lab[(lab.paper == PAPER) & lab.wavelength_air_A.between(9200, 13000)]
    canon = pd.read_csv(pla.CANONICAL, low_memory=False)
    mn = canon[canon.species == "Mn I"]
    plans = []
    for r in lab.itertuples():
        if ((mn.wavelength_air_A - r.wavelength_air_A).abs().lt(0.1)
                & (mn.excitation_potential_eV - r.ep_eV).abs().lt(0.01)).any():
            print(f"{r.wavelength_air_A}: present")
            continue
        try:
            p = pla.plan(dict(species="Mn I", wavelength_A=r.wavelength_air_A, ep_eV=r.ep_eV, set=PAPER,
                              authors_loggf=r.loggf, authors_sigma_dex=r.loggf_sigma_dex))
        except pla.LineAddError as exc:
            print(f"{r.wavelength_air_A}: NOT ADDED: {exc}")
            continue
        print({k: v for k, v in p.items() if not k.startswith("_")})
        plans.append(p)
    if "--apply" in sys.argv and plans:
        ok = [p for p in plans if not p["clashes"]]
        pla.apply(ok, citation={PAPER: {"doi": "10.1051/0004-6361:20078165",
                                        "citation": "Blackwell-Whitehead & Bergemann 2007 (A&A 472, L43), Table 1"}},
                  tier="LAB", status="added_rya730_bw07", element_scoped=True, at_centroid=True)
        print(f"added {len(ok)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
