"""RYA-730: a theoretical line's departure term comes from its OWN two levels, or it is held."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))


@pytest.fixture
def ext(monkeypatch):
    import extend_nlte_grid as x
    # the a4P 1/2 lower level, its real upper (J 3/2), and a collapsed Rydberg level nearer in energy
    grid = {"energy": [3.3825, 7.3812, 7.3806], "J": [0.5, 1.5, 0.0],
            "conf": ["3d5.4s2", "3d6.(a3P).4p", "3d5.4s.(7S).18p"], "term": ["a4P", "u4P*", "6P*"]}
    monkeypatch.setattr(x, "ELEMENT", "Mn")
    monkeypatch.setattr(x, "ION", 1)
    monkeypatch.setattr(x.pn, "_LABEL_TABLE", {"Mn": "x"})
    monkeypatch.setattr(x.pn, "_label_levels", lambda el: grid)
    monkeypatch.setattr(x.pn, "_ion_level_indices", lambda g, el, ion: np.arange(3))
    monkeypatch.setattr(x.pn, "decode_grid_label", str)
    rows = pd.DataFrame({"wave_A": [3100.258, 3100.309], "lower_state_eV": 3.3825, "loggf": [-0.80, -0.90],
                         "upper_state_eV": 7.3805, "lower_j": 0.5, "upper_j": [1.5, 0.5]})
    monkeypatch.setattr(x, "_synth_rows", lambda wl: rows)
    return x, grid


def test_the_upper_level_is_the_one_with_the_lines_own_J(ext):
    x, _ = ext
    lo, up, jl, ju, eup = x.strict_labels(3100.282, 3.3825)
    assert (lo, up, jl, ju) == ("3d5.4s2 a4P", "3d6.(a3P).4p u4P*", 0.5, 1.5)
    assert eup == pytest.approx(7.3805)


def test_a_line_whose_level_the_grid_does_not_resolve_is_held(ext):
    x, grid = ext
    grid["energy"][1] = 7.40                 # the right J is now 20 meV off: not this level
    with pytest.raises(ValueError, match="no upper level"):
        x.strict_labels(3100.282, 3.3825)


def test_only_ungraded_lines_strong_enough_to_show_are_asked_for(ext, monkeypatch):
    x, _ = ext
    monkeypatch.setitem(x._LL, ("canonical", "Mn"), pd.DataFrame({
        "species": "Mn I", "wavelength_air_A": [5000.0, 5001.0, 5002.0], "excitation_potential_eV": [2.0, 2.0, 6.0],
        "log_gf": [-1.0, -1.0, -4.0], "gf_sigma_dex": [np.nan, 0.02, np.nan], "line_id": list("abc"),
        "adjudication_status": ""}))
    assert x.theoretical_lines(-5.0) == [5000.0]


def test_the_gate_states_why_a_faint_theoretical_line_has_no_correction(tmp_path, monkeypatch):
    import json
    from pipeline import line_coverage as lc
    from config import constants
    (tmp_path / "data/nlte_grids").mkdir(parents=True)
    (tmp_path / "data/linelists").mkdir(parents=True)
    monkeypatch.setattr(lc, "ROOT", tmp_path)
    monkeypatch.setitem(constants.NLTE_CORRECTION_ELEMENTS, "Mn", "data/nlte_grids/Mn_x.csv")
    (tmp_path / "data/nlte_grids/Mn_x.prov.json").write_text(json.dumps(
        {"not_derivable_by_ion": {"1": {"6000.0": "no level"}}, "theoretical_min_strength_by_ion": {"1": -5.0}}))
    pd.DataFrame({"species": "Mn I", "wavelength_air_A": [5000.0, 5001.0, 5002.0],
                  "excitation_potential_eV": [2.0, 6.0, 6.0], "log_gf": [-1.0, -4.0, -4.0],
                  "gf_sigma_dex": [np.nan, np.nan, 0.05]}).to_csv(tmp_path / "data/linelists/canonical_gf.csv")
    nd = lc._not_derivable("Mn", "I")
    assert set(nd) == {6000.0, 5001.0}        # a strong line, or a graded one, is still owed
    assert "too weak" in nd[5001.0]
