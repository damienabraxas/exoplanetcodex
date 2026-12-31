"""RYA-730: a merged line's correction is found through its own components, and only them."""
import math

import pytest

from pipeline import merged_lines as ml
from pipeline.nlte_corrections import _mpia_element_delta, extension_element_delta, nlte_ions


def _need(species, w):
    if ml._base_list(species, w) is None:
        pytest.skip("synthesis list not on this host")


def test_the_centroid_and_the_components_are_inverse():
    _need("Mn I", 13281.49)
    assert abs(ml.centroid_of("Mn I", 13281.621) - 13281.490) < 2e-3
    assert any(abs(x - 13281.621) < 2e-3 for x in ml.components("Mn I", 13281.490, 2.9197))


def test_hyperfine_components_made_at_load_time_are_seen():
    """Mn I 9172.064 is one row in the GES list and is split when the list is loaded."""
    _need("Mn I", 9172.064)
    assert abs(ml.centroid_of("Mn I", 9172.19175) - 9172.064) < 2e-3


def test_a_wavelength_that_is_no_component_belongs_to_no_line():
    _need("Mn I", 13281.49)
    assert ml.centroid_of("Mn I", 13281.70) is None


@pytest.mark.parametrize("w", [12976.043, 13281.621, 13319.006])
def test_a_lab_line_fitted_off_its_centroid_gets_its_correction(w):
    _need("Mn I", w)
    args = ("Mn", w, 5772.0, 4.44, 0.0)
    assert not math.isfinite(_mpia_element_delta(*args, tol=0.06, ion="I"))
    assert 0.0 < extension_element_delta(*args, tol=0.06, ion="I") < 0.1


def test_mn_ii_is_served_from_the_registered_table():
    assert nlte_ions("Mn") == (1, 2)
    assert abs(_mpia_element_delta("Mn", 3460.314, 5772.0, 4.44, 0.0, tol=0.06, ion="II")) < 0.05


def test_a_cited_3d_value_reaches_a_merged_line():
    """Mn I 5004.894 is fitted at 5004.877; its cited value is keyed on the centroid."""
    _need("Mn I", 5004.894)
    from pipeline import solar_nlte_tables as snt
    d = snt.deltas("Mn", "I", [5004.877, 5004.80], "3D", star="solar")
    assert set(d) == {5004.877} and d[5004.877] == pytest.approx(0.07)


def test_a_refusal_keeps_its_reason_past_the_log_lines(tmp_path, monkeypatch):
    import json
    from pipeline import run_matrix as rm
    monkeypatch.setattr(rm, "EMPTY_POOLS", tmp_path / "e.json")
    log = "[2026-12-23 12:36:48,627] [INFO] [spectrum:x:789]: Spectra convolved!"
    rm.record_empty_pool("k", "h", " | ".join([f"derive_products: exit 1: {log}", log, log,
                                                "NLTE was requested but NOT ONE of the 26 lines"]))
    assert "NOT ONE of the 26" in json.loads((tmp_path / "e.json").read_text())["k"]["why"]
