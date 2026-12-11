"""RYA-1420: the 3D emergent-intensity tracer against exact limits."""
import numpy as np
import pytest

from pipeline.bride_3d_synthesis import _periodic_shift, emergent


def _slab(nz=200, ny=6, nx=8, nl=3, a=1.0, b=2.0):
    """Horizontally uniform slab, constant chi, S linear in vertical tau: S = a + b tau."""
    z = np.linspace(0., -2e5, nz)                # m, top first
    chi = np.full((nz, ny, nx, nl), 1e-4)         # tau_bottom = 20
    tau = 1e-4 * (z[0] - z)
    S = (a + b * tau)[:, None, None, None] * np.ones((1, ny, nx, nl))
    return z, chi, chi * S


@pytest.mark.parametrize('mu', [1.0, 0.793, 0.424, 0.197])
@pytest.mark.parametrize('phi', [0., 0.7, np.pi / 2])
def test_linear_source_gives_eddington_barbier_exactly(mu, phi):
    # exact for S linear in tau: I(mu) = a + b mu (+ the bottom term, e^-20/mu, negligible)
    z, chi, eta = _slab()
    I = emergent(chi, eta, z, mu=mu, phi=phi, dx=5e4, dy=7e4)
    assert np.allclose(I, 1.0 + 2.0 * mu, rtol=1e-6)


def test_structure_along_x_seen_along_y_is_the_columns_own_slanted_ray():
    z, chi, eta = _slab(nx=8)
    S = eta / chi
    S *= (1 + 0.3 * np.sin(2 * np.pi * np.arange(8) / 8))[None, None, :, None]
    I = emergent(chi, chi * S, z, mu=0.5, phi=np.pi / 2, dx=5e4, dy=5e4)
    for i in range(8):
        one = emergent(chi[:, :1, i:i + 1], (chi * S)[:, :1, i:i + 1], z, mu=0.5, dx=5e4, dy=5e4)
        assert np.allclose(I[:, i], one[0, 0], rtol=1e-12)


def test_integer_shift_is_a_roll_and_cubic_reproduces_a_cubic_on_the_period():
    a = np.random.default_rng(1).random((5, 7))
    assert np.array_equal(_periodic_shift(a, 3., 1), np.roll(a, -3, 1))
    x = np.arange(64)
    f = np.sin(2 * np.pi * x / 64)
    assert np.allclose(_periodic_shift(f, 0.37, 0), np.sin(2 * np.pi * (x + 0.37) / 64), atol=2e-5)


def test_velocity_shifts_the_line_and_needs_a_uniform_grid():
    nz, nl = 120, 201
    z = np.linspace(0., -1e5, nz)
    w = np.linspace(7771.0, 7773.0, nl)
    prof = 1 + 50 * np.exp(-((w - 7772.0) / 0.05) ** 2)
    chi = 1e-4 * prof[None, None, None, :] * np.ones((nz, 1, 1, 1))
    eta = chi * (1 + 1e-5 * (z[0] - z))[:, None, None, None]
    v = np.full((nz, 1, 1), 3000.)                 # 3 km/s toward the observer at mu = 1
    I0 = emergent(chi, eta, z, mu=1.)
    I1 = emergent(chi, eta, z, mu=1., vx=0 * v, vy=0 * v, vz=v, wave_air_A=w)
    shift = w[np.argmin(I1[0, 0])] - w[np.argmin(I0[0, 0])]
    assert shift == pytest.approx(-7772.0 * 3000. / 299792458., abs=0.011)   # blue shift
    with pytest.raises(ValueError):
        emergent(chi, eta, z, mu=1., vx=0 * v, vy=0 * v, vz=v, wave_air_A=w ** 1.01)
