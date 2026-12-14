"""RYA-1420 G6 step 2: J-bar at every grid point (3D and plane-parallel, same solver)."""
import numpy as np
import pytest

from pipeline.bride_3d_synthesis import MEAN_RAYS, bezier3_sweep, emergent, mean_line_intensity

WIN = [(0., 1e9)]


def _cube(nz=120, ny=6, nx=8, nl=41, structured=False):
    z = np.linspace(0., -3e5, nz)
    w = np.linspace(7770., 7772., nl)
    prof = np.exp(-((w - 7771.) / 0.1) ** 2)
    chi = 1e-5 * (1 + 30 * prof) * np.exp((z[0] - z[:, None, None, None]) / 6e4) * np.ones((1, ny, nx, 1))
    T = (1 + 0.5 * (z[0] - z) / 1e5)[:, None, None, None]
    if structured:
        T = T * (1 + 0.2 * np.sin(2 * np.pi * np.arange(nx) / nx))[None, None, :, None]
    S = T * np.ones_like(chi)
    return z, chi, chi * S, w


def test_ray_weights_sum_to_one_and_cover_both_hemispheres():
    assert np.isclose(sum(r[3] for r in MEAN_RAYS), 1.)
    assert sum(r[2] for r in MEAN_RAYS) == len(MEAN_RAYS) // 2


def test_sweep_records_every_layer_and_ends_at_the_emergent_intensity():
    z, chi, eta, w = _cube()
    seen = {}
    I0 = bezier3_sweep(lambda k: (chi[k], eta[k] / chi[k]), z, 0.6, record=lambda k, I: seen.__setitem__(k, I))
    assert sorted(seen) == list(range(len(z)))
    np.testing.assert_array_equal(seen[0], I0)
    np.testing.assert_allclose(I0, emergent(chi, eta, z, mu=0.6, phi=0., dx=1e4, dy=1e4))


def test_horizontally_uniform_cube_3d_equals_plane_parallel():
    z, chi, eta, w = _cube()
    kw = dict(windows=WIN, wave_air_A=w, dx=3e4, dy=3e4)
    j3 = mean_line_intensity(chi, eta, z, lambda k: chi[k], **kw)
    j1 = mean_line_intensity(chi, eta, z, lambda k: chi[k], plane_parallel=True, **kw)
    np.testing.assert_allclose(j3, j1, rtol=1e-10)


def test_thermalised_depth_gives_j_equal_s_and_top_gives_about_half():
    z, chi, eta, w = _cube()
    S = eta / chi
    jb = mean_line_intensity(chi, eta, z, lambda k: chi[k], windows=WIN, wave_air_A=w, plane_parallel=True)
    sbar = (S * chi).sum(-1) / chi.sum(-1)
    assert abs(jb[-10, 0, 0, 0] / sbar[-10, 0, 0] - 1) < 0.01
    assert 0.3 < jb[0, 0, 0, 0] / sbar[0, 0, 0] < 0.7


def test_uniform_flow_leaves_the_rest_frame_j_bar_unchanged():
    """Gas moving as a whole: in its own rest frame nothing changes (Doppler conventions)."""
    z, chi, eta, w = _cube(nl=161, structured=True)
    w = np.linspace(7769., 7773., 161)
    kw = dict(windows=[(7770.5, 7771.5)], wave_air_A=w, dx=3e4, dy=3e4)
    j0 = mean_line_intensity(chi, eta, z, lambda k: chi[k], **kw)
    v = np.ones(z.shape + chi.shape[1:3])
    jm = mean_line_intensity(chi, eta, z, lambda k: chi[k], vx=3e3 * v, vy=-2e3 * v, vz=4e3 * v, **kw)
    np.testing.assert_allclose(jm, j0, rtol=2e-3)


def test_horizontal_structure_mixes_light_between_columns():
    z, chi, eta, w = _cube(structured=True)
    kw = dict(windows=WIN, wave_air_A=w, dx=3e4, dy=3e4)
    j3 = mean_line_intensity(chi, eta, z, lambda k: chi[k], **kw)
    j1 = mean_line_intensity(chi, eta, z, lambda k: chi[k], plane_parallel=True, **kw)
    hot, cold = 2, 6                                  # sin peak / trough columns
    assert j3[5, 0, hot, 0] < j1[5, 0, hot, 0] and j3[5, 0, cold, 0] > j1[5, 0, cold, 0]
    np.testing.assert_allclose(j3[5].mean(), j1[5].mean(), rtol=0.05)
