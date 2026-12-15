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
    I = S_b + (S_b - S_a) / dtau0                               # diffusion condition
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
    # k = 0: piecewise linear
    dtau = 0.5 * (L(0)[0] + L(1)[0]) * d[0]
    dS = (L(0)[1] - L(1)[1]) / dtau
    w0, w1 = _w2(dtau)
    return (1. - w0) * I + w0 * L(0)[1] - w1 * dS


def emergent(chi, eta, z, *, mu, phi=0., dx=None, dy=None, vx=None, vy=None, vz=None, wave_air_A=None):
    """Emergent intensity (ny, nx, lam) at the cube's top for the ray (mu, phi).

    chi, eta: (nz, ny, nx, lam) at rest, top layer first; z (nz) heights, decreasing.
    dx, dy: horizontal grid spacing (m), needed for mu < 1. vx, vy, vz (nz, ny, nx) m/s and the
    uniform air-wavelength grid wave_air_A: needed for any velocity (omit all for a static cube).
    """
    z = np.asarray(z, float)          # chi, eta: arrays or any object whose [k] gives layer k
    if not np.all(np.diff(z) < 0):
        raise ValueError('z must be heights, top first')
    if not 0. < mu <= 1.:
        raise ValueError('mu must be in (0, 1]')
    sin = np.sqrt(max(0., 1. - mu * mu))
    tan = sin / mu
    cx, cy = np.cos(phi), np.sin(phi)
    moving = vz is not None
    if moving:
        w = np.asarray(wave_air_A, float)
        h = np.diff(w)
        if not np.allclose(h, h[0], rtol=1e-6):
            raise ValueError('Doppler shifting needs a uniform wavelength grid')
        per_ms = w.mean() / (C_M_S * h[0])          # index shift per (m/s) of v.n
    if tan > 0 and (dx is None or dy is None):
        raise ValueError('dx, dy required for inclined rays')

    def layer(k):
        """chi, S of layer k sampled on this ray's points (shifted, Doppler shifted)."""
        lc, le = np.log(np.asarray(chi[k], float)), np.log(np.asarray(eta[k], float))
        if tan > 0:
            off = (z[0] - z[k]) * tan                 # horizontal distance back along the ray
            sx, sy = -off * cx / dx, -off * cy / dy
            for a, s in ((0, sy), (1, sx)):
                lc, le = _periodic_shift(lc, s, a), _periodic_shift(le, s, a)
        c, e = np.exp(lc), np.exp(le)
        if moving:
            vn = vz[k] * mu
            if tan > 0:
                vn = vn + sin * (cx * vx[k] + cy * vy[k])
                for a, s in ((0, sy), (1, sx)):
                    vn = _periodic_shift_linear(vn, s, a)
            frac = vn * per_ms
            c, e = _doppler(c, frac), _doppler(e, frac)
        return c, e / c

    return bezier3_upward(layer, z, mu)
