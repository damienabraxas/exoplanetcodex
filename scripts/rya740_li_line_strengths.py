#!/usr/bin/env python3
"""RYA-740 -- predicted solar strength of EVERY NIST Li I line, 3000-25000 A.

Why. The literature sweep must not call a band empty from a hand estimate. Each NIST ASD
Li I multiplet with a graded gf (data/linelists/primary_gf/nist_asd_Li_I_3000_25000.tsv) is
synthesised ALONE (no blends), at the literature solar abundance A(Li)=0.96 (Wang+2021,
AGSS21) and at a 1.0 dex higher bracket, on the production 1D model (MARCS.GES at the
STAR_PARAMS solar parameters, Turbospectrum via the shared `_synth_flux_at_abund`).

The Li equivalent width is the difference between the synthesis at A and at A-4 dex
(`pipeline.synth_ew` convention), so another element can never enter it. Broadening is off
(EW-invariant). Output: the predicted EW (mA) and central depth for each multiplet, and
the detection verdict against a stated threshold.

This is a DIAGNOSTIC: it measures nothing on a spectrum and writes no product. Damping is
taken from the GES 610.4 nm row for lines GES does not carry; for a line this weak the
EW is on the linear part of the curve of growth and does not depend on damping.

Usage (Mac):  source config/hosts/mac.env;
  PYTHONPATH=$HOME/codex/engines/ispec_src ~/codex/venv/bin/python scripts/rya740_li_line_strengths.py
"""
from __future__ import annotations

import csv
import sys
import tempfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

NIST = ROOT / "data/linelists/primary_gf/nist_asd_Li_I_3000_25000.tsv"
GES = None  # resolved through abundances_derive
OUT = ROOT / "data/audit/rya740/li_line_strengths.csv"
A_LIT = 0.96          # Wang+2021 3D NLTE / AGSS21 / AG26
A_HI = A_LIT + 1.0    # a bracket, not a claim
DEPLETE = 4.0         # pipeline.synth_ew.EW_DEPLETION_DEX
#: A line is called detectable in principle only if its predicted EW is at least this.
#: 0.1 mA is ~3x the best 6707-window noise EW (S/N ~ 1000 at R ~ 115k gives
#: sigma_EW ~ 1.5 * FWHM / SNR ~ 0.08 mA). It is a screen for "worth measuring", not a
#: detection criterion; the 6707 detection test is done separately by injection-recovery.
SCREEN_mA = 0.1


def band_of(w: float) -> str:
    from pipeline.band_policy import resolve, BandPolicyError
    try:
        return resolve(w).name
    except BandPolicyError:
        return "outside-declared-bands"


def nist_groups():
    rows = []
    with open(NIST, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if not r["log_gf"]:
                continue
            w = float(r["wavelength_ritz_A"] or r["wavelength_A"])
            lo, hi = [float(x) for x in r["ei_ek_raw"].replace("-", " ").split()[:2]]
            rows.append(dict(w=w, gf=float(r["log_gf"]), ep=lo, eu=hi,
                             grade=r["nist_grade"], ref=r["ref_transition_probability"]))
    # one group per (lower-config EP rounded, upper EP rounded): fine-structure multiplet
    groups: dict = {}
    for r in rows:
        k = (round(r["ep"], 2), round(r["eu"], 2))
        groups.setdefault(k, []).append(r)
    return [sorted(v, key=lambda x: x["w"]) for v in groups.values()]


def main() -> int:
    from pipeline import abundances_derive as ad
    import ispec
    from config.constants import STAR_PARAMS
    sp = STAR_PARAMS["solar"]
    atm = ad._load_atmosphere(sp["teff"], sp["logg"], 0.0, sp["xi"], model_grid="MARCS.GES")
    iso = ispec.read_isotope_data(ad._SYNTH_ISOTOPE_FILE)
    sab = ispec.read_solar_abundances(ad._ISPEC_SOLAR_ABUND_FILE)

    # template row: GES Li I 6103.538
    with open(ad._SYNTH_LINELIST_FILE, newline="") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        tmpl = next(l.rstrip("\n").split("\t") for l in fh if l.startswith("Li 1\t6103.538"))
    col = {c: i for i, c in enumerate(hdr)}

    out = []
    for grp in nist_groups():
        wls = [g["w"] for g in grp]
        lines = []
        for g in grp:
            row = list(tmpl)
            row[col["wave_A"]] = f"{g['w']:.4f}"
            row[col["wave_nm"]] = f"{g['w'] / 10:.5f}"
            row[col["loggf"]] = f"{g['gf']:.3f}"
            row[col["lower_state_eV"]] = f"{g['ep']:.4f}"
            row[col["lower_state_cm1"]] = f"{g['ep'] * 8065.544:.3f}"
            row[col["upper_state_eV"]] = f"{g['eu']:.4f}"
            row[col["upper_state_cm1"]] = f"{g['eu'] * 8065.544:.3f}"
            row[col["spectrum_synthe_isotope"]] = "7"   # 7Li only (Wang+2021); 6Li ~ 0 in the Sun
            row[col["reference_code"]] = "NIST"
            lines.append("\t".join(row))
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "atomic_lines.tsv"
            p.write_text("\t".join(hdr) + "\n" + "\n".join(lines) + "\n")
            ll = ispec.read_atomic_linelist(str(p))
            lo, hi = min(wls) - 1.5, max(wls) + 1.5
            wave_nm = np.arange(lo, hi, 0.004) / 10.0
            fl = {}
            (Path(td) / "ts").mkdir()
            for A in (A_LIT, A_HI, A_LIT - DEPLETE):
                fl[A] = ad._synth_flux_at_abund(
                    wave_nm, atm, sp["teff"], sp["logg"], 0.0, sp["xi"], ll, iso, sab,
                    "Li", 3, A, tmp_dir=str(Path(td) / "ts"))
        ew = {A: float(np.trapezoid(np.clip(fl[A_LIT - DEPLETE] - fl[A], 0, None), wave_nm)) * 1e4
              for A in (A_LIT, A_HI)}
        depth = float(np.max(fl[A_LIT - DEPLETE] - fl[A_LIT]))
        gftot = float(np.log10(np.sum([10 ** g["gf"] for g in grp])))
        w0 = float(np.average(wls, weights=[10 ** g["gf"] for g in grp]))
        out.append(dict(
            wavelength_air_A=f"{w0:.3f}", band=band_of(w0), n_components=len(grp),
            ep_eV=f"{grp[0]['ep']:.3f}", loggf_total=f"{gftot:.3f}",
            nist_grades="/".join(sorted({g['grade'] for g in grp})),
            ew_mA_at_0p96=f"{ew[A_LIT]:.4g}", ew_mA_at_1p96=f"{ew[A_HI]:.4g}",
            central_depth_at_0p96=f"{depth:.3g}",
            verdict=("ABOVE_SCREEN" if ew[A_LIT] >= SCREEN_mA else "BELOW_DETECTION")))
        print(f"  {w0:10.3f} {out[-1]['band']:12s} EP {grp[0]['ep']:.2f}  log gf {gftot:+.3f}  "
              f"EW {ew[A_LIT]:.4g} mA  depth {depth:.2e}  {out[-1]['verdict']}")
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(sorted(out, key=lambda r: float(r["wavelength_air_A"])))
    print(f"wrote {OUT.relative_to(ROOT)} ({len(out)} multiplets)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
