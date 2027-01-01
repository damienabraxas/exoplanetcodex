"""RYA-735: a line past the end of a band's blend list is held only on a measured depth."""
import csv

import pytest

from pipeline import line_coverage as lc

HEAD = "star,species,wavelength_air_A,depth_added,observed_depth_min,evidence\n"


def test_listed_line_has_its_reason_and_neighbours_do_not():
    assert "sodium adds" in lc._too_weak("solar", "Na I", 12982.935)
    assert lc._too_weak("solar", "Na I", 12982.99) is None
    assert lc._too_weak("solar", "Mg I", 12982.935) is None
    assert lc._too_weak("procyon", "Na I", 12982.935) is None


def test_a_visible_line_is_refused(tmp_path, monkeypatch):
    f = tmp_path / "weak.csv"
    f.write_text(HEAD + 'solar,Na I,5000.0,0.01,0.02,"x"\n')
    monkeypatch.setattr(lc, "TOO_WEAK", f)
    with pytest.raises(ValueError, match="measure it"):
        lc._too_weak("solar", "Na I", 5000.0)


def test_rows_match_the_line_scan():
    scan = {(r["species"], r["wavelength_air_A"]): r for r in csv.DictReader(
        (lc.ROOT / "data/audit/rya735_na_line_scan/na_line_scan.csv").open())}
    rows = csv.DictReader(x for x in lc.TOO_WEAK.open() if not x.startswith("#"))
    for r in rows:
        s = scan[r["species"], r["wavelength_air_A"]]
        obs = [float(v) for k, v in s.items() if k.startswith("obs_") and v]
        assert float(r["depth_added"]) == float(s["depth_added"])
        assert float(r["observed_depth_min"]) == min(obs)
