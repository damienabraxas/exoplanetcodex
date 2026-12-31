"""RYA-729 -- the RYA-684 double-application cannot reach a Cu fit on any band's run path.

RYA-684: an ISOTOPE-CODED block (``29.063`` / ``29.065``) whose gf already carry the isotope
fraction is weakened by -log10(sum f^2) = 0.2415 dex for Cu I, because Turbospectrum applies
``isotopfrac`` again (bsyn.f:1350). The two safe forms are (A) coded + fraction-free gf and
(B) uncoded + folded gf.

What each band hands the engine for Cu, checked here:
  * a band whose list is ``ispec_ges_v6`` uses the GES HFS/ISO list on the iSpec path, which the
    committed RYA-684 record measures as FRACTION_FREE for Cu I (form A);
  * a band with its own ``atomic_lines.tsv`` must carry Cu UNCODED (form B): every Cu row's
    Turbospectrum species is the bare element (29.0), never an isotope code;
  * no band's list may be one of the TSFitPy VALD "for-grid" files, the surface the record
    measures as FOLDED.
Gerber and OpenMULTI3D have no Cu atom (no deck, no cell), so they have no Cu surface.
The per-band lists are gitignored build products: a band whose list is not on this machine is
reported by name in the skip reason, never passed silently.
"""
import json
import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from config.synth_bands import GAP_BANDS, SYNTH_BANDS  # noqa: E402

RECORD = ROOT / "data" / "audit" / "rya684_isotope_gf_audit.json"
BANDS = {**{f"synth:{k}": v for k, v in SYNTH_BANDS.items()},
         **{f"gap:{k}": v for k, v in GAP_BANDS.items()}}


def _verdict(surface: str) -> str:
    rec = json.loads(RECORD.read_text())
    hit = [r for r in rec["results"] if r["Z"] == 29 and r["ion"] == 1 and r["surface"] == surface]
    assert len(hit) == 1, f"RYA-684 record has {len(hit)} Cu I rows for {surface!r}"
    return hit[0]["verdict"]


def _coded_cu(d: pd.DataFrame) -> pd.DataFrame:
    cu = d[d.element.astype(str).str.startswith("Cu ")]
    return cu[(pd.to_numeric(cu.turbospectrum_species) * 1000).round() % 1000 != 0]


def test_positive_control_the_check_sees_an_isotope_code():
    d = pd.DataFrame({"element": ["Cu 1", "Cu 1", "Cu 1", "Fe 1"],
                      "turbospectrum_species": ["29.0", "29.063", "29.065", "26.0"]})
    assert sorted(_coded_cu(d).turbospectrum_species) == ["29.063", "29.065"]


def test_ges_ispec_path_is_fraction_free_for_cu():
    if any(b.linelist_spec == "ispec_ges_v6" for b in BANDS.values()):
        assert _verdict("ges(iSpec path)") == "FRACTION_FREE"


def test_no_band_runs_on_the_folded_vald_for_grid_surface():
    assert _verdict("vald(bsyn harnesses)") == "FOLDED"   # the record still knows the trap
    bad = {k: b.linelist_spec for k, b in BANDS.items()
           if "for-grid" in str(b.linelist_spec).lower() or "linelist_vald" in str(b.linelist_spec)}
    assert not bad, f"band(s) synthesise from the FOLDED VALD for-grid surface: {bad}"


@pytest.mark.parametrize("band", sorted(k for k, b in BANDS.items() if b.linelist_spec != "ispec_ges_v6"))
def test_band_list_carries_cu_uncoded(band):
    p = ROOT / BANDS[band].linelist_spec
    if not p.exists():
        pytest.skip(f"{band}: {p.relative_to(ROOT)} not built on this machine (gitignored)")
    d = pd.read_csv(p, sep="\t", low_memory=False, usecols=["element", "turbospectrum_species"])
    coded = _coded_cu(d)
    assert coded.empty, (f"{band}: {len(coded)} Cu rows are isotope-coded "
                         f"{sorted(coded.turbospectrum_species.astype(str).unique())}; with VALD's folded "
                         f"gf that is RYA-684's +0.2415 dex double application")
