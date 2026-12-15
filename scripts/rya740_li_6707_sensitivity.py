"""RYA-740 Phase 4/6: paired sensitivity legs for solar Li I 6707 on the PRODUCTION synthesis route.

Each leg runs `scripts/derive_band_products.py` itself -- the same argv the ORCH resolves for a
VIS ts-lte SYNTH GRADED cell (pipeline.run_descriptor) -- and changes exactly ONE thing, so the
difference to the baseline leg is the effect of that one thing on the same pixels, the same
continuum rule and the same fitter (memory: measure a lever paired, never against the feed).
No fitting code is copied: atomic-list and isotope legs wrap `pipeline.nearuv_synth.
build_solar_context`, which the route imports at call time, and edit only the context it returns.

Legs
  baseline         the route exactly as the ORCH runs it
  hw_0.40/hw_0.90  fit half-width swept (the route's own provenance says it "must be swept")
  molecules_off    CN (and every molecule) removed: the whole molecular contribution, a bracket
  li7_only         6Li fraction 0 (iSpec default is terrestrial 7.59%; Wang+2021 synthesise 7Li only)
  v1_ghezzi        V I 6707.518 at Ghezzi+2009 Table 5 (VALD-2) -1.995 instead of GES -0.800
  ghezzi_on_li     only Ghezzi's Ce II 6707.740, Sc I 6707.752, Ca I 6707.771 added (absent from GES)
  ghezzi_atomic    every non-Li atomic line 6706.5-6708.7 replaced by Ghezzi+2009 Table 5's atomic
                   lines (their gf are partly solar-ADJUSTED -- an alternative list, not a referee)

Added rows (Ghezzi lines GES lacks) copy the damping of the nearest same-species GES row; the
lines are weak (<= 3 mA) so this is stated rather than modelled. CN rows of Ghezzi's list are NOT
added: the molecular list is a separate file; `molecules_off` brackets the CN term instead.

Usage:
  python scripts/rya740_li_6707_sensitivity.py --all [--jobs 3]     # every leg x holding
  python scripts/rya740_li_6707_sensitivity.py --leg NAME --holding H --instrument I
Writes data/audit/rya740/sensitivity/<leg>/<holding>/... and the summary
data/audit/rya740/li_6707_sensitivity.csv.
"""
from __future__ import annotations

import argparse
import csv
import glob
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))
OUT = ROOT / "data/audit/rya740/sensitivity"
SUMMARY = ROOT / "data/audit/rya740/li_6707_sensitivity.csv"

HOLDINGS = [("kpno_solar_atlas", "solar_kpno_kurucz2005_corrected"),
            ("kpno_solar_atlas", "solar_kpno_molecfit_corrected"),
            ("harps", "solar_harps_molecfit_corrected")]

#: Ghezzi, Cunha, Smith et al. 2009, ApJ 698, 451, Table 5 -- atomic, non-Li rows only.
#: (element, ion, wave_A, EP_eV, loggf, original ref)
GHEZZI_ATOMIC = [
    ("Fe", 2, 6706.880, 5.956, -4.504, "V"), ("Si", 1, 6706.980, 5.954, -2.797, "V"),
    ("Fe", 1, 6707.431, 4.608, -2.288, "R02"), ("Sm", 2, 6707.473, 0.933, -1.477, "V"),
    ("V", 1, 6707.518, 2.743, -1.995, "V"), ("Cr", 1, 6707.596, 4.208, -2.767, "V"),
    ("Ce", 2, 6707.740, 0.500, -3.810, "R02"), ("Sc", 1, 6707.752, 4.049, -2.672, "V"),
    ("Ca", 1, 6707.771, 5.796, -4.015, "R02"), ("Ti", 1, 6707.964, 1.879, -6.903, "V"),
    ("Si", 1, 6708.023, 6.000, -2.910, "I03"), ("V", 1, 6708.094, 1.218, -3.113, "V"),
    ("Ca", 1, 6708.275, 2.710, -3.377, "K97"), ("Fe", 1, 6708.577, 5.446, -2.728, "V"),
]
GHEZZI_SPAN = (6706.5, 6708.7)

LEGS = {
    "baseline": {},
    "hw_0.40": {"argv": ["--half-width-A", "0.40"]},
    "hw_0.90": {"argv": ["--half-width-A", "0.90"]},
    "molecules_off": {"argv": ["--molecules", "off"]},
    "li7_only": {"ctx": "li7_only"},
    "v1_ghezzi": {"ctx": "v1_ghezzi"},
    "ghezzi_atomic": {"ctx": "ghezzi_atomic"},
    "ghezzi_on_li": {"ctx": "ghezzi_on_li"},
}

EV_CM1 = 8065.544
HC_EV_A = 12398.42


def _row_like(ll, el: str, ion: int, wave: float, ep: float, loggf: float):
    sp = f"{el} {ion}"
    same = np.flatnonzero(ll["element"] == sp)
    if same.size == 0:
        raise SystemExit(f"no {sp} row in the synthesis list to template an added line from")
    r = ll[same[np.argmin(np.abs(ll["wave_A"][same] - wave))]].copy()
    r["wave_A"], r["wave_nm"], r["loggf"] = wave, wave / 10.0, loggf
    r["lower_state_eV"], r["lower_state_cm1"] = ep, ep * EV_CM1
    up = ep + HC_EV_A / wave
    r["upper_state_eV"], r["upper_state_cm1"] = up, up * EV_CM1
    r["spectrum_synthe_isotope"] = 0
    return r


def mutate(ctx: dict, leg: str) -> dict:
    ll = ctx["linelist"]
    if leg == "li7_only":
        iso = ctx["isotopes"].copy()
        li = iso["atomic_code"] == 3
        iso["relative_abundance_in_the_solar_system"][li & (iso["mass_number"] == 6)] = 0.0
        iso["relative_abundance_in_the_solar_system"][li & (iso["mass_number"] == 7)] = 1.0
        ctx["isotopes"] = iso
    elif leg == "v1_ghezzi":
        m = (ll["element"] == "V 1") & (np.abs(ll["wave_A"] - 6707.518) < 0.002)
        assert m.sum() == 1, f"V I 6707.518: {m.sum()} rows"
        ll = ll.copy()
        ll["loggf"][m] = -1.995
        ctx["linelist"] = ll
    elif leg == "ghezzi_atomic":
        inwin = (ll["wave_A"] >= GHEZZI_SPAN[0]) & (ll["wave_A"] <= GHEZZI_SPAN[1])
        drop = inwin & (ll["element"] != "Li 1") & (ll["molecule"] != "T")
        assert drop.sum() >= 15, f"expected the GES atomic blends, found {drop.sum()}"
        new = [_row_like(ll, el, ion, w, ep, g) for el, ion, w, ep, g, _ in GHEZZI_ATOMIC]
        out = np.concatenate([ll[~drop], np.array(new, dtype=ll.dtype)])
        ctx["linelist"] = out[np.argsort(out["wave_A"], kind="stable")]
    elif leg == "ghezzi_on_li":
        # only the three Ghezzi lines GES lacks that sit ON Li D2 (6707.74-6707.78)
        add = [g for g in GHEZZI_ATOMIC if 6707.70 < g[2] < 6707.80]
        assert [g[0] for g in add] == ["Ce", "Sc", "Ca"], add
        new = [_row_like(ll, el, ion, w, ep, g) for el, ion, w, ep, g, _ in add]
        out = np.concatenate([ll, np.array(new, dtype=ll.dtype)])
        ctx["linelist"] = out[np.argsort(out["wave_A"], kind="stable")]
    elif leg:
        raise SystemExit(f"unknown ctx leg {leg!r}")
    return ctx


def run_leg_inprocess(leg: str, argv: list[str]) -> None:
    """Child-process entry: patch the context builder, then run the production route."""
    spec = LEGS[leg]
    if spec.get("ctx"):
        import pipeline.nearuv_synth as ns
        _orig = ns.build_solar_context

        def _patched(*a, **k):
            return mutate(_orig(*a, **k), spec["ctx"])
        ns.build_solar_context = _patched
    import derive_band_products as dbp
    sys.argv = ["derive_band_products.py"] + argv + list(spec.get("argv", []))
    dbp.main()


def route_argv(instrument: str, holding: str, out: Path) -> list[str]:
    # pipeline.run_descriptor: common + deck + out + pool + synthesis flags, VIS ts-lte GRADED
    return ["--element", "Li", "--ion", "I", "--lo", "3780", "--hi", "6910",
            "--instrument", instrument, "--holding", holding,
            "--engine-b-deck", "ts-lte", "--out", str(out),
            "--lines-tier", "graded", "--force-synthesis", "--clip-to-synthesis-list"]


def one(leg: str, instrument: str, holding: str) -> tuple:
    out = OUT / leg / holding
    out.mkdir(parents=True, exist_ok=True)
    log = out / "run.log"
    cmd = [sys.executable, __file__, "--leg", leg, "--instrument", instrument,
           "--holding", holding]
    with open(log, "w") as fh:
        rc = subprocess.call(cmd, stdout=fh, stderr=subprocess.STDOUT, cwd=ROOT)
    return leg, holding, rc


def read_line(leg: str, holding: str) -> dict:
    hits = glob.glob(str(OUT / leg / holding / "LiI_*_SYNTH_GRADED_1D-LTE_lines.csv"))
    if len(hits) != 1:
        return {"status": f"no lines file ({len(hits)})"}
    rows = [r for r in csv.DictReader(open(hits[0]))
            if abs(float(r["wavelength_air_A"]) - 6707.764) < 0.01]
    if len(rows) != 1:
        return {"status": f"6707 rows: {len(rows)}"}
    r = rows[0]
    return {"status": "ok" if r["in_aggregate"] == "True" else r["excluded_reason"],
            "A": r["abundance"], "red_chi2": r["red_chi2"],
            "frac_rise_weaker": r["frac_rise_weaker"],
            "edge_distance_dex": r["edge_distance_dex"],
            "continuum_level": r["continuum_level"]}


def summarise() -> None:
    rows = []
    for _, holding in HOLDINGS:
        base = read_line("baseline", holding)
        for leg in LEGS:
            r = read_line(leg, holding)
            d = ""
            if r.get("A") and base.get("A"):
                d = f"{float(r['A']) - float(base['A']):+.3f}"
            rows.append({"holding": holding, "leg": leg, "delta_vs_baseline": d, **r})
    keys = ["holding", "leg", "A", "delta_vs_baseline", "status", "red_chi2",
            "frac_rise_weaker", "edge_distance_dex", "continuum_level"]
    SUMMARY.parent.mkdir(parents=True, exist_ok=True)
    with open(SUMMARY, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print(f"{r['holding']:34s} {r['leg']:14s} A={r.get('A', ''):>7s} "
              f"d={r['delta_vs_baseline']:>7s} {r['status'][:40]}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--summary-only", action="store_true")
    ap.add_argument("--jobs", type=int, default=3)
    ap.add_argument("--leg", choices=sorted(LEGS))
    ap.add_argument("--instrument")
    ap.add_argument("--holding")
    a = ap.parse_args()
    if a.leg and a.holding and not a.all:
        run_leg_inprocess(a.leg, route_argv(a.instrument, a.holding, OUT / a.leg / a.holding))
        return
    if a.all:
        jobs = [(leg, i, h) for leg in LEGS for i, h in HOLDINGS]
        with ThreadPoolExecutor(a.jobs) as ex:
            for leg, h, rc in ex.map(lambda t: one(*t), jobs):
                print(f"[{'ok' if rc == 0 else f'rc={rc}'}] {leg} {h}", flush=True)
    summarise()


if __name__ == "__main__":
    main()
