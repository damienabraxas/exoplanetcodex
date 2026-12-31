#!/usr/bin/env python3
"""RYA-1268 -- adopt the lab-referenced gf of every remaining element into canonical_gf: the
"any lab-referenced line" half of Reference Grade (Ryan 2026-10-21).

Order of precedence per canonical row (species, wavelength <= WTOL_A, lower level <= 0.02 eV,
unique):
  1. LAB      -- a lab paper's own machine-readable table (lab_gf_lines.csv): its gf and its
                 A +/- dA error. gf_tier LAB, i.e. the orchestrator's `reference` pool.
  2. LAB      -- a VALD line whose gf code is a lab paper we cannot hold (LHSNWC Sc, LGWSC Ti I,
                 LWHS Eu II) AND that NIST ASD grades A..C on the same gf (|d| <= SAME_GF_DEX):
                 the lab gf, priced by NIST's class.
  3. NIST-C+  -- any other NIST ASD line of class A..C: NIST's gf and class (the RYA-1250 Mg
                 adjudication convention). Graded (Codex/Deep pools), not `reference`.
Guards (each refusal is counted in the summary):
  * UPPER LEVEL -- the candidate's upper energy must equal (<= 0.02 eV) that of a VALD line at
    the canonical row's wavelength and EP. Wavelength + lower EP alone matched unrelated weak
    Kurucz lines that share a lower level (V I 7936.845: -6.07 -> -1.83).
  * NIST A-CONSISTENCY -- NIST's log gf must equal log10(1.4992e-16 lambda^2 g_k A) from its own
    A-value (<= 0.05 dex, g_k from VALD's J_up): astroquery returned fik=16 for Zn I 11054.25
    (log gf +1.68; its A gives -0.36, VALD -0.30). A corrupt row is refused, never repaired.
  * no VALD counterpart -> the gf may not move more than NO_VALD_MAX_DEX.
A row that is already graded, or that another ticket adjudicated, is never touched. Every change is logged with the old values in
data/audit/rya1268_line_coverage/canonical_adoption.csv. Culls are not this script's business.
"""
from __future__ import annotations

import io
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from pipeline.gf_grades import GRADED_NIST_CLASSES, is_gf_graded, nist_sigma_dex  # noqa: E402

CANON = ROOT / "data" / "linelists" / "canonical_gf.csv"
LAB = ROOT / "data" / "reference" / "lab_gf_tables" / "lab_gf_lines.csv"
AUD = ROOT / "data" / "audit" / "rya1268_line_coverage"
PRIMARY = ROOT / "data" / "linelists" / "primary_gf"
WTOL_A = 0.03           # lab / NIST / VALD wavelengths share the same energy levels
SAME_GF_DEX = 0.03
SAME_GF_WTOL_A = 0.06
UP_TOL_EV = 0.02
A_TOL_DEX = 0.05
NO_VALD_MAX_DEX = 0.5
# Ryan 2026-10-23: "super bad dex should not be included". A gf that would move a line by more
# than this is HELD -- not adopted -- and listed for review in held_large_gf_moves.csv. Blends
# are the synthesis' job; a gross gf disagreement is not.
HOLD_MOVE_DEX = 0.5
# A row another ticket already adjudicated (nist / adjudicated_kr1968_rya466 / isotope_rya1075 /
# adjudicated_rya468 / flagged_manual_pull_rya354 ...) is finished work: never overwritten here.
# Only these workflow states are open to adoption.
OPEN_STATUS = {"", "single_source", "pending", "agreed"}
VALD_LAB = {"LHSNWC": ("lawler2019_sc", "Lawler et al. 2019 (ApJS 241, 21)", "10.3847/1538-4365/ab08ef"),
            "LGWSC": ("lawler2013", "Lawler et al. 2013 (ApJS 205, 11)", "10.1088/0067-0049/205/2/11"),
            "LWHS": ("lawler2001_eu2", "Lawler et al. 2001 (ApJ 563, 1075)", "10.1086/323407")}
CITE = {"wood2013_ti2": "Wood et al. 2013 (ApJS 208, 27)", "lawler2014_v1": "Lawler et al. 2014 (ApJS 215, 20)",
        "wood2014_v2": "Wood et al. 2014 (ApJS 214, 18)", "lawler2017_cr2": "Lawler et al. 2017 (ApJS 228, 10)",
        "lawler2015": "Lawler et al. 2015 (ApJS 220, 13)", "wood2014": "Wood et al. 2014 (ApJS 211, 20)",
        "denhartog2011": "Den Hartog et al. 2011 (ApJS 194, 35)", "sobeck2007": "Sobeck et al. 2007 (ApJ 667, 1267)",
        "lawler2001_eu2": "Lawler et al. 2001 (ApJ 563, 1075)",
        # parsed from the paper's own PDF (rya1268_parse_lab_pdfs.py); Ca I keys carry ":<ExptRef>"
        "bw2006_ti1": "Blackwell-Whitehead et al. 2006 (MNRAS 373, 1603)",
        "bwb2007_mn": "Blackwell-Whitehead & Bergemann 2007 (A&A 472, L43)",
        "bw2005_mn1": "Blackwell-Whitehead et al. 2005 (MNRAS 361, 1281)",
        "rl2012_zn1": "Roederer & Lawler 2012 (ApJ 750, 76)",
        "bw2011_mn1": "Blackwell-Whitehead et al. 2011 (A&A 525, A44)",
        "denhartog2021_ca1": "Den Hartog et al. 2021 (ApJS 255, 27)",
        "lawler2018_co2": "Lawler et al. 2018 (ApJS 238, 7)",
        "lawler2019_sc": "Lawler et al. 2019 (ApJS 241, 21)",
        "gurell2010_cr2": "Gurell et al. 2010 (A&A 511, A68)",
        "nilsson2006_cr2": "Nilsson et al. 2006 (A&A 445, 1165)",
        # RYA-728: journal machine-readable table / hand transcription of a scanned table
        "ward2023_cr2": "Ward et al. 2023 (ApJ 959, 8)",
        "tozzi1985_cr1": "Tozzi, Brunner & Huber 1985 (MNRAS 217, 423)",
        # RYA-470: Imperial FTS BFs on TR-LIF lifetimes, VizieR ASU-TSV export (CDS unreachable)
        "holmes2016_v1": "Holmes et al. 2016 (ApJS 224, 35)",
        # RYA-731: hand transcriptions of scanned furnace tables (rya731_transcribe_ni1_furnace.py)
        "blackwell1989_ni1": "Blackwell, Booth, Petford & Laming 1989 (MNRAS 236, 235)",
        "huber1980_ni1": "Huber & Sandeman 1980 (A&A 86, 95)"}


def nist() -> pd.DataFrame:
    parts = []
    for f in sorted(PRIMARY.glob("nist_asd_*_*_3000_25000.tsv")):
        d = pd.read_csv(f, sep="\t")
        el, ion = f.name.split("_")[2:4]
        parts.append(d.assign(species=f"{el} {ion}"))
    n = pd.concat(parts, ignore_index=True)
    n = n.rename(columns={"aki_s-1": "aki"})
    return n[n.log_gf.notna() & n.wavelength_A.notna() & n.nist_grade.isin(GRADED_NIST_CLASSES)]


def match(cg: pd.DataFrame, by_sp: dict, sp: str, w: float, ep: float):
    """The open row at this wavelength and lower level, when exactly one row of the species is
    there. Uniqueness is judged on ALL the species' rows: canonical_gf can hold a transition twice
    (Cr I 4351.762 / 4351.788), and once one is adopted the other only looks unique (RYA-728)."""
    c = by_sp.get(sp)
    if c is None:
        return None
    every = cg[cg.species == sp]
    h = every[((every.wavelength_air_A - w).abs() <= WTOL_A) & ((every.excitation_potential_eV - ep).abs() <= 0.02)]
    return h.index[0] if len(h) == 1 and h.index[0] in c.index else None


def match_same_gf(cg: pd.DataFrame, by_sp: dict, sp: str, w: float, ep: float, gf: float):
    """A lab wavelength printed to 2 decimals can sit past WTOL_A from VALD's for the same
    transition (RYA-728: Sobeck 5224.97 / canonical 5224.925, both log gf +0.07). The wider
    window holds only when the lower level and the gf agree too, and exactly one row qualifies."""
    c = by_sp.get(sp)
    if c is None:
        return None
    every = cg[cg.species == sp]
    h = every[((every.wavelength_air_A - w).abs() <= SAME_GF_WTOL_A)
              & ((every.excitation_potential_eV - ep).abs() <= 0.02) & ((every.log_gf - gf).abs() <= SAME_GF_DEX)]
    return h.index[0] if len(h) == 1 and h.index[0] in c.index else None


def write_only_rows(cg: pd.DataFrame, rows: list[int]) -> None:
    """Replace only the adopted rows' lines. A full to_csv reformats floats in rows nobody touched
    (RYA-728: 157 Ti I and Ca I lines changed text and no value), and those bytes key finished
    elements' cells."""
    buf = io.StringIO(newline="")
    cg.loc[rows].to_csv(buf, index=False, header=False)
    new = buf.getvalue().splitlines(keepends=True)
    with CANON.open(encoding="utf-8", newline="") as fh:
        lines = fh.readlines()
    for i, text in zip(rows, new):
        if lines[i + 1].split(",", 1)[0] != text.split(",", 1)[0]:
            raise SystemExit(f"canonical_gf row {i}: line_id does not match line {i + 1}; nothing written")
        lines[i + 1] = text
    with CANON.open("w", encoding="utf-8", newline="") as fh:
        fh.writelines(lines)


def nist_upper(raw: str) -> float:
    try:
        return float(str(raw).split("-")[-1].strip().strip("[]()?+x "))
    except ValueError:
        return np.nan


def main(only_element: str | None = None) -> None:
    """`only_element` (RYA-728) adopts one element's new sources and leaves every other row and
    every other element's audit rows as they are: finished elements are not re-planned."""
    cg = pd.read_csv(CANON, low_memory=False)
    species = sorted(set(pd.read_csv(LAB).species) | set(nist().species))
    if only_element:
        species = [s for s in species if s.split()[0] == only_element]
    graded0 = is_gf_graded(cg) | ~cg.adjudication_status.fillna("").isin(OPEN_STATUS)
    by_sp = {sp: cg[(cg.species == sp) & ~graded0] for sp in species}
    log, taken = [], set()
    vall = pd.read_csv(AUD / "vald_solar_gf_refs.csv")
    vall = vall[vall.species.isin(species)]
    vby = {sp: g for sp, g in vall.groupby("species")}
    refused = {"upper_level": 0, "nist_A_inconsistent": 0, "no_vald_big_move": 0}

    def vald_levels(i):
        g = vby.get(cg.at[i, "species"])
        if g is None:
            return g
        return g[((g.wavelength_air_A - cg.at[i, "wavelength_air_A"]).abs() <= 0.01)
                 & ((g.ep_eV - cg.at[i, "excitation_potential_eV"]).abs() <= 0.02)]

    held = []
    # RYA-728: a line held for a >HOLD_MOVE_DEX lab disagreement stays held until it is released
    # on purpose. Lab sources that far apart make the line a discrepancy (RYA-1378 register); a later
    # source landing near the list value does not settle it by itself (Cr II 3179.449, 3183.33:
    # Gurell vs Ward). A hold is not a write-off: a better lab gf releases it through a row in
    # data/reference/gf_hold_releases.csv naming the line_id, the releasing source and the reason.
    held_before = set(pd.read_csv(AUD / "held_large_gf_moves.csv").line_id)
    _rel = pd.read_csv(ROOT / "data" / "reference" / "gf_hold_releases.csv")
    released = set(zip(_rel.line_id, _rel.release_source))
    refused["already_held"] = 0

    def ok(i, gf, e_up, a_hz=None, w=None, src=""):
        if cg.at[i, "line_id"] in held_before and (cg.at[i, "line_id"], src) not in released:
            refused["already_held"] += 1
            return False
        if abs(gf - float(cg.at[i, "log_gf"])) > HOLD_MOVE_DEX:
            held.append({"line_id": cg.at[i, "line_id"], "species": cg.at[i, "species"],
                         "wavelength_air_A": cg.at[i, "wavelength_air_A"],
                         "ep_eV": cg.at[i, "excitation_potential_eV"],
                         "canonical_loggf": cg.at[i, "log_gf"], "canonical_tier": cg.at[i, "gf_tier"],
                         "candidate_loggf": gf, "candidate_source": src,
                         "d_dex": round(gf - float(cg.at[i, "log_gf"]), 3)})
            return False
        lv = vald_levels(i)
        if lv is None or lv.empty:
            if abs(gf - float(cg.at[i, "log_gf"])) > NO_VALD_MAX_DEX:
                refused["no_vald_big_move"] += 1
                return False
            return True
        hit = lv[(lv.ep_upper_eV - e_up).abs() <= UP_TOL_EV]
        if hit.empty:
            refused["upper_level"] += 1
            return False
        if a_hz is not None:
            gk = 2 * float(hit.j_upper.iloc[0]) + 1
            if abs(np.log10(1.4992e-16 * w * w * gk * a_hz) - gf) > A_TOL_DEX:
                refused["nist_A_inconsistent"] += 1
                return False
        return True

    def write(i, gf, sig, tier, ref, doi, tag, status, grade=None):
        log.append({"line_id": cg.at[i, "line_id"], "species": cg.at[i, "species"],
                    "wavelength_air_A": cg.at[i, "wavelength_air_A"], "old_loggf": cg.at[i, "log_gf"],
                    "old_tier": cg.at[i, "gf_tier"], "old_reference": cg.at[i, "loggf_reference"],
                    "new_loggf": gf, "new_sigma_dex": sig, "new_tier": tier, "new_reference": ref,
                    "nist_grade": grade or "", "status": status})
        cg.at[i, "log_gf"] = gf
        cg.at[i, "gf_sigma_dex"] = sig
        cg.at[i, "gf_tier"] = tier
        cg.at[i, "loggf_reference"] = ref
        cg.at[i, "gf_source_doi"] = doi
        cg.at[i, "lab_source_tag"] = tag
        cg.at[i, "adjudication_status"] = status
        if grade:
            cg.at[i, "nist_grade"] = grade
        taken.add(i)

    # 1. lab tables
    # Scott+2015's Ti I precedence is Lawler+2013 > Nitz+1998 > Blackwell-Whitehead+2006: BW2006
    # yields wherever VALD carries one of the first two (LGWSC / NWL) -- at 5252.100 they differ
    # by 0.27 dex and AGSS21 adopted Lawler's.
    vr = pd.read_csv(AUD / "vald_solar_gf_refs.csv")
    outranked = {"bw2006_ti1": vr[(vr.species == "Ti I") & vr.gf_ref_code.isin({"LGWSC", "NWL"})]}
    # RYA-728: Ward+2023 (NIST) re-measured Gurell+2010's Cr II levels with Gurell's own lifetimes
    # "to confirm the work of Gurell", and found a radiometric-calibration problem (BRs off by ~2x
    # for the redder decays of y4F9/2), a misidentified line and three likely-incorrect A-values.
    # Gurell yields wherever Ward measured the same line.
    _lab = pd.read_csv(LAB)
    outranked["gurell2010_cr2"] = _lab[_lab.paper == "ward2023_cr2"]
    # RYA-470: Holmes+2016 measured Lawler+2014's V I lines near 9000 A (8900-9100 A) and found
    # Lawler's gf 0.18 +/- 0.03 dex too weak there (its own Table 4 flag a; Sect. 4); Wood+2018
    # (ApJS 234, 25) confirms the offset from Arcturus and recommends Holmes. Everywhere else the
    # two agree (166 shared lines, median 0.000 dex, sd 0.039), so Lawler yields ONLY in that window.
    _h = _lab[_lab.paper == "holmes2016_v1"]
    outranked["lawler2014_v1"] = _h[_h.wavelength_air_A.between(8900, 9100)]
    for r in pd.read_csv(LAB).itertuples():
        if r.paper in outranked and (
                (outranked[r.paper].wavelength_air_A - r.wavelength_air_A).abs() <= 0.06).any():
            continue
        i = match(cg, by_sp, r.species, r.wavelength_air_A, r.ep_eV)
        if i is None:
            i = match_same_gf(cg, by_sp, r.species, r.wavelength_air_A, r.ep_eV, r.loggf)
        if i is None or i in taken or not ok(i, r.loggf, r.ep_upper_eV, src=r.paper):
            continue
        key, _, sub = r.paper.partition(":")
        where = (f"machine-readable table {r.vizier}" if isinstance(r.vizier, str) and r.vizier
                 else "table parsed from the paper's PDF") + (f", experiment {sub}" if sub else "")
        write(i, r.loggf, r.loggf_sigma_dex, "LAB", f"{CITE[key]}, {where} (stated uncertainty)",
              r.doi, r.paper,
              "adopted_rya1268_lab_table")
    n = nist()
    # 2. VALD lab code + NIST class on the same gf
    v = pd.read_csv(AUD / "vald_solar_gf_refs.csv")
    v = v[v.gf_ref_code.isin(VALD_LAB)]
    for r in v.itertuples():
        i = match(cg, by_sp, r.species, r.wavelength_air_A, r.ep_eV)
        if i is None or i in taken:
            continue
        c = n[(n.species == r.species) & ((n.wavelength_A - r.wavelength_air_A).abs() <= WTOL_A)
              & ((n.ei_eV - r.ep_eV).abs() <= 0.02) & ((n.log_gf - r.loggf).abs() <= SAME_GF_DEX)]
        if len(c) != 1 or not ok(i, r.loggf, r.ep_upper_eV, src=f"VALD {r.gf_ref_code}"):
            continue
        g = str(c.nist_grade.iloc[0])
        bib, cite, doi = VALD_LAB[r.gf_ref_code]
        write(i, r.loggf, round(nist_sigma_dex(g), 4), "LAB",
              f"{cite} via VALD ({r.gf_ref_code}); sigma: NIST ASD class {g} on the same gf",
              doi, bib, "adopted_rya1268_vald_lab_nist_sigma", grade=g)
    # 2b. an Asplund-cited line whose adopting paper STATES its gf error (Gallagher+2020 Table 1,
    #     Storm+2024 Eu II 12% / Y II 10%, Grevesse+2015 Zr II 5-10%, Scott+2015 [Ca II]): the
    #     published gf at that sigma. Zr II (Ljung+2006) and Eu II (Lawler+2001) have no free
    #     machine-readable table, so this is the only route that prices them.
    ref = pd.read_csv(ROOT / "data" / "reference" / "agss21_cited_sets" / "agss21_reference_lines.csv")
    ref = ref[ref.gf_sigma_basis.fillna("").str.startswith("stated") & ref.loggf_sigma_dex.notna()
              & ref.canonical_line_id.notna()]
    # a line two sets share takes the AGSS21 set's own route (Y II: Grevesse over Storm+2024)
    claim = pd.read_csv(ROOT / "data" / "reference" / "agss21_cited_sets" / "agss21_reference_lines.csv")
    claim = claim.groupby("canonical_line_id").set_name.nunique()
    ref = ref[ref.canonical_line_id.map(claim).eq(1)]
    lid = pd.Series(cg.index, index=cg.line_id)
    for r in ref.itertuples():
        i = lid.get(r.canonical_line_id)
        if i is None or i in taken or graded0.iloc[i]:
            continue
        # the audit already joined this line on lambda + EP; the published table prints no upper
        # level, so only the hold guard applies (e_up is VALD's own, the closest-gf component)
        lv = vald_levels(i)
        e_up = (float(lv.ep_upper_eV.iloc[(lv.loggf - r.published_loggf).abs().argmin()])
                if lv is not None and len(lv) else np.nan)
        if not ok(i, float(r.published_loggf), e_up, src=f"{r.set_name} stated sigma"):
            continue
        write(i, float(r.published_loggf), float(r.loggf_sigma_dex), "LAB",
              f"{r.citation}; gf {r.gf_source_per_line}; sigma {r.gf_sigma_basis}", r.doi, r.paper,
              "adopted_rya1268_published_stated_sigma")
    # 3. NIST A..C
    for r in n.itertuples():
        i = match(cg, by_sp, r.species, r.wavelength_A, r.ei_eV)
        if (i is None or i in taken or pd.isna(r.aki)
                or not ok(i, float(r.log_gf), nist_upper(r.ei_ek_raw), float(r.aki), r.wavelength_A,
                                       src=f"NIST {r.nist_grade}")):
            continue
        write(i, round(float(r.log_gf), 3), round(nist_sigma_dex(r.nist_grade), 4), "NIST-C+",
              f"NIST ASD (accuracy {r.nist_grade}; TP ref {r.ref_transition_probability})", None,
              "NIST_ASD", "adopted_rya1268_nist_asd", grade=r.nist_grade)
    if only_element:
        write_only_rows(cg, sorted(taken))
    else:
        cg.to_csv(CANON, index=False)
    a = pd.DataFrame(log)
    h = pd.DataFrame(held).drop_duplicates("line_id") if held else pd.DataFrame()
    if only_element:
        old_a = pd.read_csv(AUD / "canonical_adoption.csv")
        old_h = pd.read_csv(AUD / "held_large_gf_moves.csv")
        a_out = pd.concat([old_a, a], ignore_index=True) if len(a) else old_a
        h_new = h[~h.line_id.isin(old_h.line_id)] if len(h) else h
        h_out = pd.concat([old_h, h_new], ignore_index=True) if len(h_new) else old_h
    else:
        a_out, h_out = a, h
    a_out.to_csv(AUD / "canonical_adoption.csv", index=False)
    h_out.to_csv(AUD / "held_large_gf_moves.csv", index=False)
    if a.empty:
        print("no rows adopted")
        return
    print(a.groupby(["species", "new_tier"]).size().unstack(fill_value=0).to_string())
    print("refused:", refused, "| held (>", HOLD_MOVE_DEX, "dex):", len({h["line_id"] for h in held}))
    print(len(a), "rows adopted;", int((a.old_loggf - a.new_loggf).abs().gt(0.1).sum()), "moved > 0.1 dex")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else None)
