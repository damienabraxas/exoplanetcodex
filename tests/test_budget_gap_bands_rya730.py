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
