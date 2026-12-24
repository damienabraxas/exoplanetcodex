"""RYA-730: campaign figures and the line-by-line comparisons, from the published Mn feed.

    python scripts/rya730_mn_figures.py [--feed F] [--stage DIR] [--out DIR]

Reads only published products and their per-line tables. Writes three PNGs and
`mn_comparisons.json` (every number quoted in docs/audit/rya730/mn_campaign.md section 10).
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, SOFT, GRID, REF = "#191919", "#666666", "#e6e6e6", "#8a8a8a"
HOLD = [("solar_harps_molecfit_corrected", "HARPS", BLUE, "o"),
        ("solar_kpno_kurucz2005_corrected", "Kitt Peak (2005)", ORANGE, "s"),
        ("solar_kpno_molecfit_corrected", "Kitt Peak (1984)", AQUA, "D")]
ENG = [("1D-LTE", "1D LTE, Turbospectrum"), ("synth-1D-LTE-gerber", "1D LTE, Gerber setup"),
       ("synth-1D-LTE-openmulti3d", "1D LTE, OpenMULTI3D"),
       ("ENGINE-A", "1D NLTE, Amarsi grid"), ("ENGINE-B-NLTE", "1D NLTE, Gerber"),
       ("synth-1D-NLTE-openmulti3d", "1D NLTE, OpenMULTI3D"),
       ("ENGINE-A-3DNLTE", "3D NLTE, cited correction"),
       ("synth-mean3D-LTE-gerber-stagger", "mean-3D LTE"),
       ("synth-mean3D-NLTE-gerber-stagger", "mean-3D NLTE")]
#: Bergemann+2019 flux values, for the treatments they computed
B19 = {"1D-LTE": (5.34, .04), "ENGINE-A": (5.41, .05), "ENGINE-A-3DNLTE": (5.52, .04)}
BANDS = [("near-UV", "near-UV\n3000-3780"), ("violet", "violet\n3780-4200"), ("VIS", "visible\n4200-6910"),
         ("red-optical", "red\n6910-9199"), ("NIR", "near-IR\n9199-13000"), ("J", "J\n13000-13490")]


def style(ax, grid="x"):
    ax.grid(axis=grid, color=GRID, lw=.8)
    ax.set_axisbelow(True)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color("#cccccc")
    ax.tick_params(colors=SOFT, length=0, labelsize=9)


def pick(P, **kw):
    return [p for p in P if all(p.get(k) == v for k, v in kw.items())]


def lines_of(p, stage):
    stem = Path(p["provenance"]["path"]).name.removesuffix("_products.csv")
    f = stage / f"{stem}_lines.csv"
    t = pd.read_csv(f if f.exists() else stage / f"{stem}_{p['treatment']}_lines.csv")
    return t[t.in_aggregate.astype(str) == "True"]


def main():
    a = argparse.ArgumentParser()
    a.add_argument("--feed", default=str(ROOT / "data/products/solar/Mn.json"))
    a.add_argument("--stage", default=str(ROOT / "data/results/orchestrator/budget/solar_Mn/stage"))
    a.add_argument("--out", default=str(ROOT / "docs/audit/rya730/figures"))
    a = a.parse_args()
    P = json.loads(Path(a.feed).read_text())["products"]
    stage, out = Path(a.stage), Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.family": "DejaVu Sans", "text.color": INK,
                         "axes.labelcolor": SOFT, "font.size": 10})
    res: dict = {}

    # 1. visible graded lines, every engine and spectrum
    fig, ax = plt.subplots(figsize=(8.6, 5.6), dpi=160)
    ax.axvspan(5.39, 5.55, color="#f1f1f1", lw=0)
    ax.axvline(5.47, color=REF, lw=1)
    ax.text(5.474, -0.72, "literature 5.47 ± 0.08", color=SOFT, fontsize=8.5, va="center")
    for i, (t, _) in enumerate(ENG):
        for j, (h, lab, c, m) in enumerate(HOLD):
            q = pick(P, ion="I", band="VIS", holding=h, selector="SET-MN_GRADED_ALL", treatment=t)
            if q:
                ax.errorbar(q[0]["A"], i + (j - 1) * .22, xerr=q[0]["sigma_reported"], fmt=m, ms=6.5, color=c,
                            mec="white", mew=1, elinewidth=1.6, label=lab if i == 0 else None)
                res.setdefault("vis_graded", {}).setdefault(t, {})[lab] = [
                    q[0]["A"], round(q[0]["sigma_reported"], 3), q[0]["n_lines"]]
        if t in B19:
            ax.errorbar(B19[t][0], i + .42, xerr=B19[t][1], fmt="x", ms=6, color=REF, elinewidth=1,
                        label="Bergemann et al. 2019" if t == "1D-LTE" else None)
    ax.set_yticks(range(len(ENG)), [e[1] for e in ENG])
    ax.set_ylim(len(ENG) - .4, -1)
    ax.set_xlabel("A(Mn) from the graded visible Mn I lines")
    ax.legend(frameon=False, fontsize=8.5, loc="upper center", bbox_to_anchor=(.42, -.1), ncol=4)
    ax.set_title("Visible Mn I: departures from LTE and the 3D atmosphere both raise the abundance",
                 loc="left", fontsize=11, x=-.29)
    style(ax)
    fig.savefig(out / "mn_engines_visible.png", bbox_inches="tight"); plt.close(fig)

    # 2. bands, mean-3D NLTE, laboratory/graded lines
    fig, ax = plt.subplots(figsize=(8.6, 4.6), dpi=160)
    ax.axhspan(5.39, 5.55, color="#f1f1f1", lw=0); ax.axhline(5.47, color=REF, lw=1)
    crires = ("solar_crires_plus_j_rya1219", "CRIRES+", "#6a4ce2", "^")
    seen = set()
    for i, (b, _) in enumerate(BANDS):
        for j, (h, lab, c, m) in enumerate(HOLD + [crires]):
            q = pick(P, ion="I", band=b, holding=h, selector="SET-MN_GRADED_ALL",
                     treatment="synth-mean3D-NLTE-gerber-stagger")
            if not q:
                continue
            q = q[0]
            ax.errorbar(i + (j - 1.5) * .17, q["A"], yerr=q["sigma_reported"], fmt=m, ms=7, color=c, mec="white",
                        mew=1, elinewidth=1.6, label=None if lab in seen else lab)
            ax.text(i + (j - 1.5) * .17, q["A"] + q["sigma_reported"] + .02, str(q["n_lines"]),
                    ha="center", fontsize=8, color=SOFT)
            seen.add(lab)
            res.setdefault("bands_m3nlte", {}).setdefault(b, {})[lab] = [
                q["A"], round(q["sigma_reported"], 3), q["n_lines"]]
    ax.set_xticks(range(len(BANDS)), [b[1] for b in BANDS]); ax.set_xlim(-.6, len(BANDS) - .4)
    ax.set_ylabel("A(Mn), mean-3D NLTE")
    ax.legend(frameon=False, fontsize=8.5, loc="upper right", ncol=2)
    ax.set_title("Graded Mn I lines by band. Numbers are lines used; grey is the literature value, 5.47 ± 0.08",
                 loc="left", fontsize=10.5)
    style(ax, "y")
    fig.savefig(out / "mn_bands.png", bbox_inches="tight"); plt.close(fig)

    # 3. line by line against excitation energy
    fig, ax = plt.subplots(figsize=(8.6, 4.6), dpi=160)
    h = "solar_kpno_molecfit_corrected"
    for t, lab, c, m in (("synth-1D-LTE-gerber", "1D LTE", BLUE, "o"),
                         ("synth-mean3D-NLTE-gerber-stagger", "mean-3D NLTE", ORANGE, "s")):
        x = pd.concat([lines_of(q[0], stage) for b in ("violet", "VIS", "red-optical")
                       if (q := pick(P, ion="I", band=b, holding=h, selector="SET-MN_GRADED_ALL", treatment=t))])
        ax.scatter(x.ep_eV, x.abundance, s=44, marker=m, color=c, ec="white", lw=1, label=lab)
        v = x[x.wavelength_air_A >= 4200]
        k = np.polyfit(v.ep_eV, v.abundance, 1)
        res.setdefault("excitation", {})[t] = {"slope_dex_per_eV_visible": round(float(k[0]), 4), "groups_visible": {
            g: [round(float(s.abundance.median()), 3), round(float(s.abundance.std()), 3), int(len(s))]
            for g, s in v.groupby(pd.cut(v.ep_eV, [-.1, .1, 2.5, 3.5, 9],
                                         labels=["0 eV", "2 eV", "3 eV", ">3.5 eV"]), observed=True)}}
    ax.axhline(5.47, color=REF, lw=1)
    ax.set_xlabel("Excitation energy of the lower level (eV)"); ax.set_ylabel("A(Mn), one line")
    ax.legend(frameon=False, fontsize=9, loc="upper left", ncol=2)
    ax.set_title("Graded Mn I lines 3780-9199 Å, Kitt Peak 1984 atlas", loc="left", fontsize=11)
    style(ax, "y")
    fig.savefig(out / "mn_excitation.png", bbox_inches="tight"); plt.close(fig)

    # Asplund line set: as split by band, and line by line
    for hold, lab, *_ in HOLD:
        for t in ("ENGINE-A-3DNLTE", "synth-mean3D-NLTE-gerber-stagger", "1D-LTE"):
            q = [p for b in ("violet", "VIS") for p in pick(P, ion="I", band=b, holding=hold,
                                                            selector="SET-MN_AGSS21", treatment=t)]
            if not q:
                continue
            x = pd.concat([lines_of(p, stage) for p in q])
            w = np.array([p["sigma_reported"] ** -2 for p in q])
            res.setdefault("asplund_set", {}).setdefault(lab, {})[t] = {
                "parts": {p["band"]: [p["A"], round(p["sigma_reported"], 3), p["n_lines"]] for p in q},
                "bands_weighted_by_sigma": round(float(np.sum(w * [p["A"] for p in q]) / w.sum()), 3),
                "line_by_line_median": round(float(x.abundance.median()), 3),
                "line_by_line_mean": round(float(x.abundance.mean()), 3), "n": int(len(x))}
    (out / "mn_comparisons.json").write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps({k: res[k] for k in ("excitation", "asplund_set")}, indent=1))


if __name__ == "__main__":
    main()
