"""RYA-730: hyperfine components for Mn lines the GES list carries unsplit, and the Mn gf fixes."""
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from pipeline import hfs_overlay as H
from pipeline.hfs_pattern import pattern, width_mA

ROOT = Path(__file__).resolve().parents[1]
GES_NAME = "GESv6_atom_hfs_iso.420_920nm/atomic_lines.tsv"
DT = [("element", "U8"), ("wave_A", float), ("wave_nm", float), ("loggf", float),
      ("lower_state_eV", float), ("lower_j", float), ("upper_j", float), ("nlte_label_low", "U12")]


def _list(rows=(("Mn 1", 4470.132, -0.444, 2.941, 1.5, 1.5, "a4D"), ("Fe 1", 4470.3, -2.0, 3.0, 2.0, 2.0, "x"))):
    return np.array([(e, w, w / 10, g, ep, jl, ju, lab) for e, w, g, ep, jl, ju, lab in rows], dtype=DT)


def _mn_list():
    d = H.read("Mn").drop_duplicates(["element", "parent_wave_A", "lower_state_eV", "lower_j", "upper_j"])
    return _list([(r.element, r.parent_wave_A, -1.0, r.lower_state_eV, r.lower_j, r.upper_j, f"L{i}")
                  for i, r in enumerate(d.itertuples())] + [("Fe 1", 4470.3, -2.0, 3.0, 2.0, 2.0, "x")])


def test_total_gf_is_conserved_and_labels_are_inherited():
    base = _mn_list()
    out, n = H.apply(base.copy(), GES_NAME, "Mn")
    assert n == len(base) - 1 and len(out) == len(H.read("Mn")) + 1
    assert (np.diff(out["wave_A"]) >= 0).all()
    for r in base[base["element"] != "Fe 1"]:
        m = out["nlte_label_low"] == r["nlte_label_low"]
        assert m.sum() > 1
        assert np.log10((10 ** out["loggf"][m]).sum()) == pytest.approx(r["loggf"], abs=1e-6)
        assert np.allclose(out["wave_nm"][m] * 10, out["wave_A"][m])


@pytest.mark.parametrize("element", ["Fe", "Cr", None])
def test_no_other_element_sees_it(element):
    base = _mn_list()
    out, n = H.apply(base, GES_NAME, element)
    assert n == 0 and out is base
    assert element is None or H.fingerprint(element, 4200, 6900) is None


def test_only_the_ges_list_is_overlaid_and_a_missing_parent_raises():
    base = _mn_list()
    assert H.apply(base, "data/linelists/ispec_ir_9200_13000/atomic_lines.tsv", "Mn")[0] is base
    with pytest.raises(ValueError, match="matches 0 rows"):
        H.apply(_list(), GES_NAME, "Mn")


def test_patterns_match_laboratory_constants():
    """Scott+2015 Table 2 A and B constants, through Casimir's formula: independent of VALD."""
    lab = pd.read_csv(ROOT / "data/reference/mn_hfs/scott2015_table2_mn1_hfs.csv")
    ov, seen = H.read("Mn"), 0
    for r in lab.itertuples():
        g = ov[((ov.parent_wave_A - r.wavelength_air_A).abs() < .05) & ((ov.lower_state_eV - r.ep_eV).abs() < .01)]
        if g.empty:
            continue
        w, s = pattern(r.wavelength_air_A, r.j_low, r.A_low_MHz, r.B_low_MHz, r.j_up, r.A_up_MHz, r.B_up_MHz)
        assert s.sum() == pytest.approx(1.0, abs=1e-9) and len(w) == len(g)
        assert width_mA(g.wave_A.values, g.gf_fraction.values) == pytest.approx(width_mA(w, s), abs=0.8)
        seen += 1
    assert seen == 10


def test_the_synthesised_rows_carry_the_lab_gf():
    c = pd.read_csv(ROOT / "data/linelists/canonical_gf.csv", low_memory=False).set_index("line_id")
    for lid, gf in {"gf_089918": -0.354, "gf_089920": -0.181, "gf_089927": -0.054}.items():
        assert c.log_gf[lid] == pytest.approx(gf) and c.gf_tier[lid] == "LAB" and c.gf_sigma_dex[lid] < 0.02
    assert c.log_gf["gf_171110"] == c.log_gf["gf_168309"]


def test_the_booth_correction_is_applied_once():
    import importlib.util
    spec = importlib.util.spec_from_file_location("m", ROOT / "scripts/rya730_mn_gf_corrections.py")
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    booth = {k: v for k, v in m.plan().items() if v["_why"].startswith("B")}
    assert not booth
    log = pd.read_csv(m.LOG)
    g = log[log.why.str.startswith("B") & (log.column == "log_gf")]
    assert len(g) == 13 and np.allclose(g.new.astype(float) - g.old.astype(float), -0.13)


def test_bw07_table_is_self_consistent_and_lab_outranks_nist():
    """Every transcribed BW07 gf equals the one its own A implies; the z6D 7/2 rows are absent."""
    d = pd.read_csv(ROOT / "data/reference/lab_gf_tables/transcribed/bwb2007_mn.csv")
    assert len(d) == 89 and not (d.wavelength_air_A - 4055.54).abs().lt(0.1).any()
    g_up = {4.8889: 8, 5.1334: 6, 5.2319: 2, 5.3963: 8, 5.4911: 10, 5.5202: 8, 5.5416: 6, 5.5563: 4,
            5.6728: 8, 5.6959: 6, 5.7137: 4, 5.7243: 2}
    g = d.ep_upper_eV.map(lambda e: next(v for k, v in g_up.items() if abs(k - e) < 0.0006))
    calc = np.log10(1.4992e-16 * d.wavelength_air_A ** 2 * g * d.A_1e6_s * 1e6)
    assert (calc - d.loggf).abs().max() < 0.06
    c = pd.read_csv(ROOT / "data/linelists/canonical_gf.csv", low_memory=False).set_index("line_id")
    assert c.log_gf["gf_088659"] == 0.13 and c.gf_tier["gf_088659"] == "LAB"     # was Booth, lowered
    assert c.log_gf["gf_089037"] == -1.636                                       # Scott's 5004.89 stays


def test_mn_litscan_parses_and_covers_every_ion_and_band():
    import yaml
    bands = yaml.safe_load((ROOT / "data/reference/litscan/Mn.yaml").read_text())["literature_sweep"]["bands"]
    from pipeline import run_matrix as rm
    cells = {(c.ion, c.band) for c in rm.expand("solar", "Mn")}
    rows = {(b["ion"], b["band"]) for b in bands}
    assert cells and cells <= rows, sorted(cells - rows)
    assert all((ROOT / b["diagnostic"]).exists() for b in bands if "diagnostic" in b)


def test_bw2005_lines_are_graded_and_its_inconsistent_rows_are_not():
    lab = pd.read_csv(ROOT / "data/reference/lab_gf_tables/transcribed/bw2005_mn1.csv")
    assert len(lab) == 38
    c = pd.read_csv(ROOT / "data/linelists/canonical_gf.csv", low_memory=False)
    mn = c[c.species == "Mn I"]
    got = mn[mn.lab_source_tag == "bw2005_mn1"]
    assert len(got) == 20 and got.gf_sigma_dex.between(0.04, 0.11).all() and (got.gf_tier == "LAB").all()
    for w in (3290.971, 3320.694, 15981.757, 16707.959):   # w6P 7/2 and 5/2
        r = mn[(mn.wavelength_air_A - w).abs() < 0.002]
        assert len(r) == 1 and r.gf_sigma_dex.isna().all()
        assert not ((lab.wavelength_air_A - w).abs() < 0.02).any()
