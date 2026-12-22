"""Every graded NIST ASD line of an element/ion becomes a measurable line: the {EL}_NIST_ALL set.

Generalised from RYA-740's Li-only script (scripts/rya740_li_nist_line_set.py, now a wrapper)
for RYA-734 (Ryan 2026-12-22: "every line including our reference grade and theoretical grade
products"). The per-line coverage gate (pipeline/line_coverage.py) found NIST lines canonical_gf
never ingested -- 69 K I (11019.85/11022.65 AA, 12579.97/12609.74 AA, 4641.88 AAA, ...) and 21
Li I -- so no census, and no fit, could ever reach them.

SOURCE. data/linelists/primary_gf/nist_asd_{El}_{ion}_3000_25000.tsv (RYA-1268 NIST pull).
  * wavelength: the Ritz value from NIST's level energies (vacuum, 1e8/dE), converted to air
    (pipeline.wavelength_util.vac_to_air) -- the tabulated IR wavelengths are 0.1-1 A coarse.
  * J: lower from g_i; upper from A_ki = 6.670e15 g_i f_ik / (g_k lambda^2).
  * log gf and NIST accuracy grade -> sigma_dex = log10(1 + acc%/100).
  * damping: none in NIST -> radiative 0, Unsold vdW x 2.5 (published_line_add.apply).
  * hyperfine: NIST gives the fine-structure transition only; one component at the
    gf-weighted centroid of each multiplet cluster (components within gf_resolver.HFS_GAP).
    For K I (39K, A(4p) <= 9 MHz) and Li I (unresolved at solar widths) the hfs span is
    << the 0.10 A cluster gap; an element with resolved hfs needs VALD components instead.

WHERE THE LINES GO. Lines canonical_gf already holds (within 0.15 A) join the set through
their existing rows. A new line goes to the ELEMENT OVERLAY of the list its band synthesises
from (pipeline/element_overlay.py) -- near-UV, GES (VIS/red-optical) and IR/H/K alike --
merged only when this element is fitted, so no other element's synthesis or identity moves
and no clash is possible. Lines between synthesis bands are reported, not added. Lines the
element's AGSS21 set owns are left to it.
"""
from __future__ import annotations

import csv
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
LINE_SETS = ROOT / "data" / "reference" / "line_sets"
REGISTRY = LINE_SETS / "REGISTRY.csv"
EV_PER_CM = 1.0 / 8065.543937
CANON_MATCH_A = 0.15


def nist_path(symbol: str, ion: str) -> Path:
    return ROOT / "data" / "linelists" / "primary_gf" / f"nist_asd_{symbol}_{ion}_3000_25000.tsv"


def set_name(symbol: str) -> str:
    return f"{symbol.upper()}_NIST_ALL"


def set_csv(symbol: str, ion: str, graded: bool = False) -> Path:
    return LINE_SETS / f"{symbol.lower()}_nist_all_{symbol}{ion}{'_graded' if graded else ''}.csv"


def nist_components(symbol: str, ion: str) -> list[dict]:
    from pipeline.wavelength_util import vac_to_air
    out = []
    with open(nist_path(symbol, ion), newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if not r["log_gf"] or not r["nist_grade"]:
                continue
            # NIST flags a tentative or interpolated level: "8.637136?", "[7.1]", "(7.1)"
            lo_ev, hi_ev = [float(x) for x in re.findall(r"\d+\.?\d*", r["ei_ek_raw"])[:2]]
            w_vac = 1e8 / ((hi_ev - lo_ev) / EV_PER_CM)
            w_air = float(vac_to_air(np.array([w_vac]))[0])
            gi, fik, aki = float(r["gi"]), float(r["fik"]), float(r["aki_s-1"])
            gk = 6.670e15 * gi * fik / (w_vac ** 2 * aki)
            acc = float(r["nist_acc_pct"]) if r["nist_acc_pct"] else np.nan
            out.append(dict(w=w_air, w_tab=float(r["wavelength_A"]), gf=float(r["log_gf"]),
                            ep=lo_ev, eu=hi_ev, j_low=(gi - 1) / 2,
                            j_up=round((gk - 1) / 2 * 2) / 2,
                            grade=r["nist_grade"], acc=acc, ref=r["ref_transition_probability"]))
    return sorted(out, key=lambda c: c["w"])


def clusters(comps: list[dict]) -> list[list[dict]]:
    """Components of one multiplet (same lower and upper energy, to 0.01 eV) within HFS_GAP."""
    from pipeline.gf_resolver import HFS_GAP
    by_mult: dict = {}
    for c in comps:
        by_mult.setdefault((round(c["ep"], 2), round(c["eu"], 2)), []).append(c)
    out = []
    for mult in by_mult.values():
        mult = sorted(mult, key=lambda c: c["w"])
        cur = [mult[0]]
        for c in mult[1:]:
            if c["w"] - cur[-1]["w"] <= HFS_GAP:
                cur.append(c)
            else:
                out.append(cur)
                cur = [c]
        out.append(cur)
    return sorted(out, key=lambda g: g[0]["w"])


def vald_record(symbol: str, ion: str, c: dict) -> dict:
    """The record shape nearuv_linelist.to_ispec_array reads."""
    return {"element": symbol, "ion": ion, "wavelength": c["w"], "log_gf": c["gf"],
            "e_low_eV": c["ep"], "e_up_eV": c["eu"], "j_low": c["j_low"], "j_up": c["j_up"],
            "lande_lower": 99.0, "lande_upper": 99.0, "damping_rad": 0.0,
            "damping_stark": 0.0, "damping_vdW": 0.0, "central_depth": 0.0}


def agss21_waves(symbol: str) -> list[float]:
    """Lines the element's AGSS21 set owns (left to that set)."""
    f = LINE_SETS / f"{symbol.lower()}_agss21_{symbol}I.csv"
    if not f.exists():
        return []
    return [float(x) for x in pd.read_csv(f).wavelength_air_A]


def build(symbol: str, ion: str = "I", *, ticket: str = "RYA-734", exclude=None,
          write: bool = False, echo: bool = True) -> dict:
    """Plan (and with write=True, apply) the element's NIST_ALL set. Returns the report."""
    from pipeline import published_line_add as pla
    from pipeline.element_overlay import OVERLAY_STATUS, base_list_for, overlay_for
    name = set_name(symbol)
    src = f"NIST ASD {symbol} {ion} ({nist_path(symbol, ion).relative_to(ROOT)})"
    source = (f"NIST ASD {symbol} {ion}, every graded transition 3000-25000 A; set selected by "
              f"the Codex ({ticket}) to put every {symbol} line to the spectrum")
    cite = {name: {"doi": "10.18434/T4W30F", "citation": f"NIST ASD (Kramida et al.), {symbol} {ion}"}}
    owned = list(exclude) if exclude is not None else agss21_waves(symbol)
    canon = pd.read_csv(pla.CANONICAL, low_memory=False)
    have = canon[canon.species == f"{symbol} {ion}"]
    plans, set_rows = [], []
    report = {"in_canonical": [], "not_synthesisable": [], "owned_by_agss21": [], "added": []}
    for g in clusters(nist_components(symbol, ion)):
        wl = np.array([c["w"] for c in g])
        gf = np.array([c["gf"] for c in g])
        tot = float(np.log10(np.sum(10 ** gf)))
        cen = float(np.sum(wl * 10 ** gf) / np.sum(10 ** gf))
        acc = np.nanmax([c["acc"] for c in g])
        sig = round(float(np.log10(1 + acc / 100.0)), 4) if np.isfinite(acc) else None
        grade = "/".join(sorted({c["grade"] for c in g}))
        base = dict(cen=round(cen, 3), ep=round(g[0]["ep"], 4), loggf=round(tot, 3),
                    grade=grade, sigma_dex=sig, n=len(g))
        if any(abs(cen - w) <= CANON_MATCH_A for w in owned):
            report["owned_by_agss21"].append(base)
            continue
        hit = have[(have.wavelength_air_A - cen).abs() <= CANON_MATCH_A]
        if len(hit):
            h = hit.iloc[(hit.wavelength_air_A - cen).abs().argsort()[:1]].iloc[0]
            set_rows.append(dict(w=float(h.wavelength_air_A), ep=float(h.excitation_potential_eV),
                                 gf=float(h.log_gf)))
            report["in_canonical"].append({**base, "canonical": str(h.line_id),
                                           "canonical_wavelength_A": float(h.wavelength_air_A)})
            continue
        try:
            lst = base_list_for(cen)
        except ValueError:
            report["not_synthesisable"].append({**base, "why": (
                "between declared synthesis bands (13000-15007, 17494-19452 A): "
                "no holding has a cell there")})
            continue
        ov = overlay_for(lst)
        plans.append({"species": f"{symbol} {ion}", "wavelength_A": round(cen, 3),
                      "ep_eV": g[0]["ep"], "set": name, "authors_loggf": round(tot, 3),
                      "authors_sigma_dex": sig, "authors_gf_source": f"NIST ASD {grade}",
                      "extract": src, "n_components": len(g), "centroid_A": round(cen, 4),
                      "vald_total_loggf": round(tot, 3),
                      "synthesis_list": str(ov.relative_to(ROOT)), "synthesis_existing": False,
                      "clashes": [], "_components": [vald_record(symbol, ion, c) for c in g]})
        set_rows.append(dict(w=round(cen, 3), ep=round(g[0]["ep"], 4), gf=round(tot, 3)))
    if echo:
        for p in plans:
            print(f"  ADD  {p['wavelength_A']:10.3f}  EP {p['ep_eV']:.3f}  gf {p['authors_loggf']:+.3f}"
                  f"  n={p['n_components']}  -> {Path(p['synthesis_list']).parent.name}")
        for r in report["in_canonical"]:
            print(f"  HAVE {r['cen']:10.3f}  -> {r['canonical']} {r['canonical_wavelength_A']}")
        for r in report["owned_by_agss21"]:
            print(f"  OWN  {r['cen']:10.3f}  (the element's AGSS21 set)")
        for r in report["not_synthesisable"]:
            print(f"  SKIP {r['cen']:10.3f}  {r['why']}")
    report["plans"] = [{k: v for k, v in p.items() if k != "_components"} for p in plans]
    if not write:
        return report
    if plans:
        report["added"] = pla.apply(plans, citation=cite, tier="NIST-C+",
                                    status=f"{OVERLAY_STATUS}_nist_{ticket.lower().replace('-', '')}",
                                    at_centroid=True)
    cols = ["line_set", "species", "wavelength_air_A", "wavelength_published_A", "ep_eV",
            "loggf_published", "band_published", "match_tol_A", "source", "doi", "gf_graded",
            "culled_in"]
    from config.synth_bands import SYNTH_BANDS
    out = []
    for r in sorted(set_rows, key=lambda x: x["w"]):
        b = next((k for k, v in SYNTH_BANDS.items() if v.lo_A <= r["w"] < v.hi_A), "")
        out.append([name, f"{symbol} {ion}", r["w"], r["w"], r["ep"], r["gf"], b,
                    0.01, source, cite[name]["doi"], True, ""])
    df = pd.DataFrame(out, columns=cols)
    df.to_csv(set_csv(symbol, ion), index=False)
    df.to_csv(set_csv(symbol, ion, graded=True), index=False)
    reg = REGISTRY.read_text().splitlines()      # the registry is CRLF (line_sets rebuild)
    reg = [l for l in reg if not l.startswith(f"{symbol},{ion},{name},")]
    lo, hi = min(r["w"] for r in set_rows), max(r["w"] for r in set_rows)
    reg.append(",".join([
        symbol, ion, name, str(set_csv(symbol, ion).relative_to(ROOT)), str(len(out)),
        str(set_csv(symbol, ion, True).relative_to(ROOT)), str(len(out)), "0", f"{lo:.3f}",
        f"{hi:.3f}", "nist_asd", cite[name]["doi"], f'"{source}"',
        '"NIST ASD log gf and accuracy grade (Ritz wavelengths from level energies)"',
        "False", ticket]))
    REGISTRY.write_bytes(("\r\n".join(reg) + "\r\n").encode())
    audit = ROOT / "data" / "audit" / "orchestrator_prepare" / f"solar_{symbol}_added_lines.json"
    audit.parent.mkdir(parents=True, exist_ok=True)
    audit.write_text(json.dumps(report, indent=1, default=str) + "\n")
    if echo:
        print(f"written: {len(plans)} added, set {len(out)} lines -> {set_csv(symbol, ion).name}")
    return report


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--element", required=True)
    ap.add_argument("--ion", default="I")
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args()
    build(a.element, a.ion, write=a.write)
