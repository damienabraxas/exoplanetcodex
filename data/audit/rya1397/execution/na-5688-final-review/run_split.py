"""Measure the Na I 5688 Å combined fine-structure strength response on Kitt Peak."""
import csv
import math
from pathlib import Path
import runpy
import sys

import numpy as np

from config.synth_bands import SYNTH_BANDS
from pipeline import abundances_derive as synthesis


def main():
    out = Path(sys.argv[1]).resolve()
    instrument, holding = sys.argv[2:]
    out.mkdir()
    deck = SYNTH_BANDS["VIS"].linelist.resolve()
    load = synthesis._load_synth_resources
    selector = out / "input.csv"
    selector.write_text("species,wavelength_air_A,ep_eV,match_tol_A\nNa I,5688.205,2.104,.005\n")
    strengths = out / "oscillator_strengths.csv"
    strengths.write_text("mode,air_A,upper_J,overlay_loggf,used_loggf\n")

    def load_pair(linelist_file=None, *args, **kwargs):
        rows, isotope, chemistry = load(linelist_file, *args, **kwargs)
        if Path(linelist_file or deck).resolve() != deck:
            return rows, isotope, chemistry
        mask = ((rows["element"] == "Na 1") & (abs(rows["wave_A"] - 5688.205) < .002)
                & (rows["lower_j"] == 1.5) & (abs(rows["lower_state_eV"] - 2.104) < .002))
        if mask.sum() != 1:
            raise RuntimeError("Expected one Na I combined deck entry")
        if mode == "control":
            return rows, isotope, chemistry
        template, = rows[mask]
        components = np.repeat(rows[mask], 2)
        for row, (wave, j, f) in zip(components, ((5688.193, 1.5, .00982), (5688.205, 2.5, .0884))):
            wavenumber = float(template["lower_state_cm1"]) + (
                float(template["upper_state_cm1"]) - float(template["lower_state_cm1"])
            ) * 5688.205 / wave
            for key, value in {
                "wave_A": wave, "wave_nm": wave / 10, "upper_j": j, "upper_g": 2*j+1,
                "upper_state_cm1": wavenumber, "upper_state_eV": wavenumber / 8065.544,
                "loggf": math.log10(4 * f),
            }.items():
                row[key] = value
        combined = np.concatenate([rows[~mask], components])
        return combined[np.argsort(combined["wave_A"], kind="stable")], isotope, chemistry

    synthesis._load_synth_resources = load_pair
    runner = Path("scripts/derive_band_products.py").resolve()
    sys.path.insert(0, str(runner.parent))
    for mode in ("control", "lind"):
        stage = out / mode
        stage.mkdir()
        sys.argv = [str(runner), "--element", "Na", "--ion", "I", "--lo", "5683",
                    "--hi", "5693", "--instrument", instrument, "--holding",
                    holding, "--force-synthesis", "--skip-engine-b", "--half-width-A", "0.15",
                    "--lines-from-set", f"NAI_RYA1397_5688_SPLIT={selector}", "--out", str(stage)]
        print(f"{mode}: {sys.argv}", flush=True)
        runpy.run_path(str(runner), run_name="__main__")


if __name__ == "__main__":
    main()
