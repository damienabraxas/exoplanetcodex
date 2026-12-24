"""RYA-730: the budget reads an element's own (gap) bands, not only the global ones."""
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))


@pytest.mark.parametrize("wave,gap", [(4030.753, "violet"), (13281.49, "J"), (17550.0, "H-red")])
def test_the_hfs_check_reads_the_list_the_gap_band_was_synthesised_with(wave, gap):
    import rya1230_cno_budget as b
    from config.synth_bands import GAP_BANDS
    assert b._synthesis_list_for(wave, "Mn") == ROOT / str(GAP_BANDS[gap].linelist)


def test_an_element_without_gap_bands_is_unchanged():
    import rya1230_cno_budget as b
    assert b._synthesis_list_for(4030.753, "Fe") == b._synthesis_list_for(4030.753)
    assert b._synthesis_list_for(5000.0, "Mn") == b._synthesis_list_for(5000.0)


def test_a_merged_line_is_joined_at_its_centroid():
    from pipeline import merged_lines
    import pandas as pd
    cg = pd.read_csv(ROOT / "data/linelists/canonical_gf.csv", low_memory=False)
    cg = cg[cg.species == "Mn I"]
    row = cg[(cg.wavelength_air_A - 4018.129).abs() < 0.3].sort_values("log_gf").iloc[-1]
    c = merged_lines.centroid_of("Mn I", 4018.129, float(row.excitation_potential_eV))
    assert c is not None and abs(c - row.wavelength_air_A) < 0.01
    assert merged_lines.centroid_of("Mn I", 4018.129, 9.99) is None


def test_every_nlte_treatment_has_an_lte_partner():
    import rya1230_cno_budget as b
    from pipeline.run_matrix import DECK_EMITS
    nlte = {t for ts in DECK_EMITS.values() for t in ts if t.startswith("ENGINE-A") or "NLTE" in t}
    assert nlte <= set(b.NLTE_LTE_PARTNER)
