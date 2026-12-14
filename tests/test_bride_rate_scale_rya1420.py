"""RYA-1420 G6 coupling: the J-bar(3D)/J-bar(1.5D) rate correction."""
from types import SimpleNamespace

import numpy as np
import pytest

from pipeline.bride_columns import radiative_rate_correction

ND = 5


def _active():
    lines = [SimpleNamespace(i=0, j=1, type='Line', Rij=np.full(ND, 2.), Bij=3., Bji=1.5),
             SimpleNamespace(i=1, j=2, type='Line', Rij=np.full(ND, 5.), Bij=1., Bji=0.2),
             SimpleNamespace(i=0, j=2, type='Continuum', Rij=np.full(ND, 7.), Bij=1., Bji=1.)]
    return SimpleNamespace(Gamma=np.zeros((3, 3, ND)), trans=lines)


def test_unit_ratio_changes_nothing():
    assert not radiative_rate_correction(_active(), {(0, 1): np.ones(ND)}).any()


def test_correction_conserves_particles_and_keeps_the_einstein_b_ratio():
    r = np.linspace(0.9, 1.1, ND)
    dG = radiative_rate_correction(_active(), {(0, 1): r, (1, 2): 2 * r})
    np.testing.assert_allclose(dG.sum(axis=0), 0., atol=1e-14)           # each column sums to zero
    np.testing.assert_allclose(dG[1, 0], (r - 1) * 2.)                     # absorption 0 -> 1
    np.testing.assert_allclose(dG[0, 1], (r - 1) * 2. * 1.5 / 3.)          # stimulated 1 -> 0
    np.testing.assert_allclose(dG[2, 1], (2 * r - 1) * 5.)


@pytest.mark.parametrize('key', [(0, 2), (2, 0)])
def test_a_continuum_or_unknown_transition_is_refused(key):
    with pytest.raises(ValueError):
        radiative_rate_correction(_active(), {key: np.ones(ND)})
