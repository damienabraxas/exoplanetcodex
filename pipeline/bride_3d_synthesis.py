"""RYA-1420 (Bride G6, step 1): emergent intensity through a 3D cube along inclined rays.

The statistical equilibrium stays 1.5D (each column solved as its own plane-parallel NLTE
atmosphere, pipeline.bride_columns); only the final formal solution is 3D. Amarsi+2016
(MNRAS 455, 3735, Sect. 3.3) measured this split against full 3D NLTE for O I 777: ~0.01 dex in
the worst case (solar-metallicity turn-off star); Pereira+2009a and Amarsi+2016/2018 compute
their final emergent spectra the same way (long characteristics through the cube, opacity and
source function interpolated onto each oblique ray, several azimuths per mu).

Steps
  column_opacity   per column, at rest (no velocity): total opacity chi and emissivity eta
                   (line + background, background scattering as sca * J) from Lightweaver with
                   the column's fixed populations, on a uniform air-wavelength grid; plus the
                   continuum (continuum-only context) on a few wavelengths.
  emergent         the cube's emergent intensity for one ray (mu, phi): every layer is shifted
                   periodically so that each column of the sheared cube is a straight ray ending
                   at one surface grid point (cubic periodic interpolation of log chi, log eta;
                   linear for velocity), the opacities are Doppler shifted by the projected
                   velocity v.n, and the transfer equation is integrated upward with Lightweaver's
                   cubic Bezier scheme (bezier3_upward, a port of piecewise_bezier3_1d).

For a complete-redistribution line the profile at velocity v is the rest profile shifted by
v.n/c, so one rest-frame extraction per column serves every ray. Velocity sign: v.n > 0 toward
the observer gives a blue shift (checked against Lightweaver at mu = 1, RYA-1420 12-08).
"""
from __future__ import annotations

import numpy as np

C_M_S = 299792458.


# --------------------------------------------------------------------------- per column

def column_opacity(col, atom, populations, *, abundances_dex, logg_cgs, wave_air_A, cont_air_A, rays=3,
                   iterations=3, vturb_m_s=0.):
    """chi, eta (lam, depth) at rest for the line grid, and chi_c, eta_c on `cont_air_A`.

    `col` is the native column record (its velocity is ignored: the rest frame is extracted);
    `populations` the active atom's fixed populations on the column's depth points.
    """
    from pipeline.bride_columns import column_context, converge_radiation
    from pipeline.wavelength_util import air_to_vac
    rest = dict(col)
    rest['vlos_m_s'] = np.zeros_like(np.asarray(col['vlos_m_s'], float))
    kw = dict(abundances_dex=abundances_dex, logg_cgs=logg_cgs, vturb_m_s=vturb_m_s, rays=rays)
    out = []
    for cont, wl in ((False, wave_air_A), (True, cont_air_A)):
        ctx = column_context(rest, atom, ng=False, fixed_populations=populations, continuum_only=cont, **kw)
        converge_radiation(ctx)
        mus, w = np.array(ctx.atmos.muz), np.array(ctx.atmos.wmu)
        _, rc = ctx.compute_rays(wavelengths=np.asarray(air_to_vac(np.asarray(wl))) * .1, mus=mus,
                                 returnCtx=True, upOnly=False)
        rc.atmos.pyAtmos.wmu[:] = w
        rc.depthData.fill = True
        for _ in range(iterations):          # J for the background scattering term at these wavelengths
            rc.formal_sol_gamma_matrices(lambdaIterate=True)
        chi_all = np.asarray(rc.depthData.chi)
        chi = chi_all[:, 0, 1, :]
        if not np.allclose(chi_all, chi[:, None, None, :], rtol=1e-10, atol=0):
            raise ValueError('Rest-frame opacity differs between rays: the column still carries a velocity')
        eta = np.asarray(rc.depthData.eta)[:, 0, 1, :] + np.asarray(rc.background.sca) * np.asarray(rc.spect.J)
        if not (np.all(chi > 0) and np.all(eta > 0) and np.isfinite(eta).all()):
            raise ValueError('Nonpositive extracted opacity or emissivity')
        out += [chi.copy(), eta.copy()]
    return tuple(out)


def interpolate_departures(b, logtau_from, logtau_to):
    """Departure coefficients (level, depth) moved from one log tau500 grid to another, linear
    in log b; outside the source grid each level is held at its nearest value (the 1.5D grid
    spans log tau500 -6..+2, where b is already ~1 at the bottom)."""
    b = np.asarray(b, float)
    lf, lt = np.asarray(logtau_from, float), np.asarray(logtau_to, float)
    if not (np.all(np.diff(lf) > 0) and np.all(np.diff(lt) > 0)):
        raise ValueError('log tau grids must increase (top first)')
    return np.array([10 ** np.interp(lt, lf, np.log10(row)) for row in b])


# --------------------------------------------------------------------------- 3D tracer

def _periodic_shift(a, s, axis):
    """a sampled at index i + s (periodic), cubic (Catmull-Rom) interpolation."""
    n0 = int(np.floor(s))
    t = s - n0
    if t == 0.:
        return np.roll(a, -n0, axis=axis)
    p = [np.roll(a, -(n0 + k), axis=axis) for k in (-1, 0, 1, 2)]
    w = (-0.5 * t ** 3 + t ** 2 - 0.5 * t, 1.5 * t ** 3 - 2.5 * t ** 2 + 1,
         -1.5 * t ** 3 + 2 * t ** 2 + 0.5 * t, 0.5 * t ** 3 - 0.5 * t ** 2)
    return w[0] * p[0] + w[1] * p[1] + w[2] * p[2] + w[3] * p[3]


def _periodic_shift_linear(a, s, axis):
    n0 = int(np.floor(s))
    t = s - n0
    return (1 - t) * np.roll(a, -n0, axis=axis) + t * np.roll(a, -(n0 + 1), axis=axis)


def _doppler(a, frac):
    """a (..., lam) on a uniform grid sampled at lam index + frac (per point; clamped at the ends)."""
    n = a.shape[-1]
    idx = np.arange(n) + frac[..., None]
    i0 = np.clip(np.floor(idx).astype(int), 0, n - 2)
    t = np.clip(idx - i0, 0., 1.)
    return (1 - t) * np.take_along_axis(a, i0, -1) + t * np.take_along_axis(a, i0 + 1, -1)


def _cent_deriv(dsuw, dsdw, yuw, y0, ydw):
    """Steffen (1990) derivative, as Lightweaver's Bezier::cent_deriv."""
    s0 = (ydw - y0) / dsdw
    suw = (y0 - yuw) / dsuw
    p0 = np.abs((suw * dsdw + s0 * dsuw) / (dsdw + dsuw))
    return (np.copysign(1., s0) + np.copysign(1., suw)) * np.minimum(np.abs(suw), np.minimum(np.abs(s0), 0.5 * p0))


def _bezier3_coeffs(dt):
    """Lightweaver Bezier::Bezier3_coeffs, vectorised: (alpha, beta, gamma, delta, exp(-dt))."""
    dt = np.asarray(dt, float)
    small, big = dt < 5e-2, dt > 30.
    d = np.where(small | big, 1., dt)
    d2, d3 = d * d, d * d * d
    e = np.exp(-d)
    a = (6. - e * (6. + 6. * d + 3 * d2 + d3)) / d3
    b = (6. * e - 6. + 6. * d - 3. * d2 + d3) / d3
    g = 3. * (2. * d - 6. + e * (6. + 4. * d + d2)) / d3
    dl = 3. * (6. - 4. * d + d2 - 2. * e * (3. + d)) / d3
    t, t2, t3 = dt, dt * dt, dt * dt * dt
    a = np.where(small, 0.25 * t - 0.2 * t2 + t3 / 12., a)
    b = np.where(small, 0.25 * t - 0.05 * t2 + t3 / 120., b)
    g = np.where(small, 0.25 * t - 0.15 * t2 + 0.05 * t3, g)
    dl = np.where(small, 0.25 * t - 0.1 * t2 + 0.025 * t3, dl)
    e = np.where(small, 1. - t + 0.5 * t2 - t3 / 6., e)
    bt = np.where(big, t, 1.)
    bt2, bt3 = bt * bt, bt * bt * bt
    a = np.where(big, 6. / bt3, a)
    b = np.where(big, (-6. + 6. * bt - 3. * bt2 + bt3) / bt3, b)
    g = np.where(big, 3. * (2. * bt - 6.) / bt3, g)
    dl = np.where(big, 3. * (6. - 4. * bt + bt2) / bt3, dl)
    e = np.where(big, 0., e)
    return a, b, g, dl, e


def _w2(dt):
    """Lightweaver w2 (linear short-characteristic weights)."""
    dt = np.asarray(dt, float)
    e = np.exp(-np.minimum(dt, 50.))
    w0 = np.where(dt < 5e-4, dt * (1 - 0.5 * dt), np.where(dt > 50., 1., 1 - e))
    w1 = np.where(dt < 5e-4, dt * dt * (0.5 - dt / 3.), np.where(dt > 50., 1., (1 - e) - dt * e))
    return w0, w1


def bezier3_upward(layer, z, mu):
    """Emergent intensity at layer 0 for an upward ray: a port of Lightweaver 0.16.1
    piecewise_bezier3_1d (FormalScalar.cpp) with its THERMALISED lower boundary, the source
    function standing in for B at the bottom two points. `layer(k)` -> (chi, S) arrays of one
    shape for layer k (top first); z heights (top first); path lengths |dz| / mu."""
    return bezier3_sweep(layer, z, mu)


def bezier3_sweep(layer, z, mu, *, start='diffusion', record=None):
    """The bezier3_upward integration from layer n-1 to layer 0, with the intensity at every
    layer passed to `record(k, I)` (k = n-1 first) when given. start='diffusion' is Lightweaver's
    thermalised lower boundary; start='zero' is no incoming radiation (a downward ray entering at
    the top, with the layers given in reverse order). Returns the intensity at layer 0."""
    if start not in ('diffusion', 'zero'):
        raise ValueError("start must be 'diffusion' or 'zero'")
    n = len(z)
    if n < 4:
        raise ValueError('Need at least 4 layers')
    d = np.abs(np.diff(np.asarray(z, float))) / mu          # d[k] = path between k and k+1
    cache = {}

    def L(k):
        if k not in cache:
            cache[k] = layer(k)
            for old in [q for q in cache if q > k + 2]:
                del cache[old]
        return cache[k]

    chi_b, S_b = L(n - 1)
    chi_a, S_a = L(n - 2)
    dtau0 = 0.5 * (chi_b + chi_a) * d[n - 2]
    I = S_b + (S_b - S_a) / dtau0 if start == 'diffusion' else np.zeros_like(S_b * chi_a)
    if record is not None:
        record(n - 1, I)
    k = n - 2
    ds_uw, ds_dw = d[k], d[k - 1]
    c_u, c_0, c_d = L(k + 1)[0], L(k)[0], L(k - 1)[0]
    dx_uw = (c_0 - c_u) / ds_uw
    dx_c = _cent_deriv(ds_uw, ds_dw, c_u, c_0, c_d)
    Cuw = c_u + ds_uw / 3. * dx_uw
    C0 = c_0 - ds_uw / 3. * dx_c
    dtau_uw = ds_uw * (c_0 + c_u + Cuw + C0) * 0.25
    dS_uw = (L(k)[1] - L(k + 1)[1]) / dtau_uw
    while k != 1:
        ds_dw2 = d[k - 2]
        c_0, c_d, c_dd = L(k)[0], L(k - 1)[0], L(k - 2)[0]
        dx_dw = _cent_deriv(ds_dw, ds_dw2, c_0, c_d, c_dd)
        Cuw = c_0 + ds_dw / 3. * dx_c
        C0 = c_d - ds_dw / 3. * dx_dw
        dtau_dw = ds_dw * (c_0 + c_d + Cuw + C0) * 0.25
        a, b, g, dl, e = _bezier3_coeffs(dtau_uw)
        S_u, S_0, S_d = L(k + 1)[1], L(k)[1], L(k - 1)[1]
        dS_c = _cent_deriv(dtau_uw, dtau_dw, S_u, S_0, S_d)
        I = I * e + a * S_u + b * S_0 + g * (S_u + dtau_uw / 3. * dS_uw) + dl * (S_0 - dtau_uw / 3. * dS_c)
        if record is not None:
            record(k, I)
        ds_uw, ds_dw, dx_uw, dx_c, dtau_uw, dS_uw = ds_dw, ds_dw2, dx_c, dx_dw, dtau_dw, dS_c
        k -= 1
    # k = 1
    ds_dw = d[0]
    c_0, c_d = L(1)[0], L(0)[0]
    dx_dw = (c_d - c_0) / ds_dw
    Cuw = c_0 + ds_dw / 3. * dx_c
    C0 = c_d - ds_dw / 3. * dx_dw
    dtau_dw = ds_dw * (c_0 + c_d + Cuw + C0) * 0.25
    a, b, g, dl, e = _bezier3_coeffs(dtau_uw)
    S_u, S_0, S_d = L(2)[1], L(1)[1], L(0)[1]
    dS_c = _cent_deriv(dtau_uw, dtau_dw, S_u, S_0, S_d)
    I = I * e + a * S_u + b * S_0 + g * (S_u + dtau_uw / 3. * dS_uw) + dl * (S_0 - dtau_uw / 3. * dS_c)
    if record is not None:
        record(1, I)
    # k = 0: piecewise linear
    dtau = 0.5 * (L(0)[0] + L(1)[0]) * d[0]
    dS = (L(0)[1] - L(1)[1]) / dtau
    w0, w1 = _w2(dtau)
    I = (1. - w0) * I + w0 * L(0)[1] - w1 * dS
    if record is not None:
        record(0, I)
    return I


def _ray_sampler(chi, eta, z, *, mu, phi, dx, dy, vx, vy, vz, wave_air_A, up=True, plane_parallel=False):
    """For the ray of direction n = (sin cos phi, sin sin phi, +mu if up else -mu) through each top
    grid point P (an upward ray ENDS at P, a downward ray STARTS at P), returns
      layer(k) -> (chi, S) of layer k sampled where the ray crosses it (periodic cubic shift of
                  log chi, log eta; Doppler shifted by v.n, v.n > 0 toward the observer = blue),
      shifts(k) -> (sy, sx), that crossing point minus P in grid units,
      dfrac(k)  -> per-point Doppler index shift, or None for a static cube.
    plane_parallel=True keeps every column on its own (no horizontal shift, v.n = +-vz mu): the
    1.5D limit of the same solver."""
    z = np.asarray(z, float)
    if not np.all(np.diff(z) < 0):
        raise ValueError('z must be heights, top first')
    if not 0. < mu <= 1.:
        raise ValueError('mu must be in (0, 1]')
    sin = np.sqrt(max(0., 1. - mu * mu))
    tan = 0. if plane_parallel else sin / mu
    cx, cy = np.cos(phi), np.sin(phi)
    sgn = 1. if up else -1.
    moving = vz is not None
    if moving:
        w = np.asarray(wave_air_A, float)
        h = np.diff(w)
        if not np.allclose(h, h[0], rtol=1e-6):
            raise ValueError('Doppler shifting needs a uniform wavelength grid')
        per_ms = w.mean() / (C_M_S * h[0])          # index shift per (m/s) of v.n
    if tan > 0 and (dx is None or dy is None):
        raise ValueError('dx, dy required for inclined rays')

    def shifts(k):
        off = (z[0] - z[k]) * tan                     # horizontal distance from P along the ray
        return -sgn * off * cy / dy if tan else 0., -sgn * off * cx / dx if tan else 0.

    def _sample(a, k, f):
        if tan > 0:
            sy, sx = shifts(k)
            for ax, s in ((0, sy), (1, sx)):
                a = f(a, s, ax)
        return a

    def dfrac(k):
        if not moving:
            return None
        vn = sgn * vz[k] * mu
        if tan > 0:
            vn = vn + sin * (cx * vx[k] + cy * vy[k])
        return _sample(vn, k, _periodic_shift_linear) * per_ms

    def layer(k):
        lc = _sample(np.log(np.asarray(chi[k], float)), k, _periodic_shift)
        le = _sample(np.log(np.asarray(eta[k], float)), k, _periodic_shift)
        c, e = np.exp(lc), np.exp(le)
        if moving:
            fr = dfrac(k)
            c, e = _doppler(c, fr), _doppler(e, fr)
        return c, e / c

    return layer, shifts, dfrac


def emergent(chi, eta, z, *, mu, phi=0., dx=None, dy=None, vx=None, vy=None, vz=None, wave_air_A=None):
    """Emergent intensity (ny, nx, lam) at the cube's top for the ray (mu, phi).

    chi, eta: (nz, ny, nx, lam) at rest, top layer first; z (nz) heights, decreasing.
    dx, dy: horizontal grid spacing (m), needed for mu < 1. vx, vy, vz (nz, ny, nx) m/s and the
    uniform air-wavelength grid wave_air_A: needed for any velocity (omit all for a static cube).
    """
    layer, _, _ = _ray_sampler(chi, eta, z, mu=mu, phi=phi, dx=dx, dy=dy, vx=vx, vy=vy, vz=vz,
                               wave_air_A=wave_air_A)
    return bezier3_upward(layer, np.asarray(z, float), mu)


#: Angle set for mean intensities: 3 Gauss-Legendre mu on (0, 1) x 4 azimuths (45 + 90 j deg),
#: each up and down (24 rays); weights sum to 1.
_GL_X, _GL_W = np.polynomial.legendre.leggauss(3)
MEAN_RAYS = [(float(0.5 * (x + 1)), float(np.pi / 4 + j * np.pi / 2), up, float(0.5 * w / 8))
             for x, w in zip(_GL_X, _GL_W) for j in range(4) for up in (True, False)]


def mean_line_intensity(chi, eta, z, profile, *, windows, wave_air_A, dx=None, dy=None, vx=None, vy=None,
                        vz=None, rays=None, plane_parallel=False):
    """Profile-weighted angle-averaged intensity J-bar (nz, ny, nx, nwin) at every grid point.

    profile(k) -> (ny, nx, lam) rest-frame weight of layer k (the line opacity); within each
    wavelength window [lo, hi) J-bar = sum I_rest * w / sum w, the lab-frame intensity moved to
    each point's rest frame by its own v.n. Upward rays start from the thermalised lower boundary,
    downward rays from zero incoming intensity at the top. plane_parallel=True gives the 1.5D
    (column-by-column) J-bar with the same solver, angles and vertical velocities."""
    z = np.asarray(z, float)
    n = len(z)
    w = np.asarray(wave_air_A, float)
    masks = [(w >= lo) & (w < hi) for lo, hi in windows]
    out = None
    for mu, phi, up, wt in (MEAN_RAYS if rays is None else rays):
        layer, shifts, dfrac = _ray_sampler(chi, eta, z, mu=mu, phi=phi, dx=dx, dy=dy, vx=vx, vy=vy, vz=vz,
                                            wave_air_A=wave_air_A, up=up, plane_parallel=plane_parallel)

        def record(k, I, shifts=shifts, dfrac=dfrac):
            nonlocal out
            sy, sx = shifts(k)
            fr = None if dfrac is None else dfrac(k)
            if sy or sx:                             # back from the ray's crossing points to the grid
                lI = np.log(np.maximum(I, 1e-300))
                for ax, s in ((0, -sy), (1, -sx)):
                    lI = _periodic_shift(lI, s, ax)
                    fr = None if fr is None else _periodic_shift_linear(fr, s, ax)
                I = np.exp(lI)
            if fr is not None:
                I = _doppler(I, -fr)                 # lab frame -> the point's rest frame
            p = np.asarray(profile(k), float)
            jb = np.stack([(I[..., m] * p[..., m]).sum(-1) / p[..., m].sum(-1) for m in masks], -1)
            if out is None:
                out = np.zeros((n,) + jb.shape)
            out[k] += wt * jb

        if up:
            bezier3_sweep(layer, z, mu, record=record)
        else:                                        # integrate top -> bottom: layers in reverse order
            bezier3_sweep(lambda k, layer=layer: layer(n - 1 - k), -z[::-1], mu, start='zero',
                          record=lambda k, I, record=record: record(n - 1 - k, I))
    return out
