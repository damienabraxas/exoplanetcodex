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
