"""Experimental uniform-source cap above a finite native column-mass boundary.

This is a static 1D source-family diagnostic, not an atmosphere extension or an
adopted reconstruction of the unknown grid producer. No free thickness factor.
"""
import numpy as np
import time
import warnings
from lightweaver import BoundaryCondition

# Largest |chi| * path through the cap accepted for an inverted (chi < 0) line: beyond one
# e-fold of amplification the uniform-slab cap is no longer a safe boundary model.
MAX_INVERSION_DEPTH = 1.0


def cap_intensity(chi_m_inv, eta_per_m, length_m, mus):
    """Exact slab solution with zero external illumination and constant chi/eta.

    chi < 0 (an NLTE population inversion in a line at the top layer) is kept, as MULTI 2.3
    (TRPT/ESCAPE warn and carry the negative opacity) and Lightweaver's formal solver do: the
    same exact expression then gives a weakly amplified slab, I = eta (1 - exp(-chi s)) / chi.
    A warning is issued; a STRONG inversion (|chi| s > MAX_INVERSION_DEPTH) is refused, since the
    uniform-slab assumption cannot be trusted there (RYA-1282 11-29)."""
    chi=np.asarray(chi_m_inv,dtype=float);eta=np.asarray(eta_per_m,dtype=float)
    mu=np.asarray(mus,dtype=float)
    if (chi.ndim!=1 or eta.shape!=chi.shape or mu.ndim!=1 or not mu.size
            or not np.isfinite(chi).all() or not np.isfinite(eta).all()
            or np.any(eta<0) or not np.isfinite(length_m)
            or length_m<0 or not np.isfinite(mu).all() or np.any(mu<=0) or np.any(mu>1)):
        raise ValueError('Cap requires finite coefficients, nonnegative emissivity/length and 0<mu<=1')
    distance=length_m/mu
    if np.any(chi<0):
        amp=float(np.max(-chi[chi<0]))*float(distance.max())
        if amp>MAX_INVERSION_DEPTH:
            raise ValueError(f'Cap: strong population inversion at the top layer (|chi| s = {amp:.3g})')
        warnings.warn(f'Cap: negative top-layer opacity kept at {int(np.sum(chi<0))} wavelength(s), '
                      f'|chi| s <= {amp:.3g} (NLTE inversion)', RuntimeWarning, stacklevel=2)
    attenuation=-np.expm1(-chi[:,None]*distance[None,:])
    factor=np.broadcast_to(distance,attenuation.shape).copy()
    np.divide(attenuation,chi[:,None],out=factor,where=chi[:,None]!=0)
    return eta[:,None]*factor


class FiniteColumnCap(BoundaryCondition):
    """Frozen coefficient snapshot, explicitly refreshed by the outer iteration.

    Contains no Context pointer: compute_rays can safely deepcopy it and sample
    new angles/wavelengths. Snapshot interpolation is linear and in-domain only.
    """
    def __init__(self, length_m):
        if not np.isfinite(length_m) or length_m<0:
            raise ValueError('Invalid native-column cap length')
        self.length_m=float(length_m)
        self.wave=None
        self.chi=None
        self.eta=None

    def compute_bc(self, atmos, spect):
        wave=np.asarray(spect.wavelength)
        if self.wave is None:
            return np.zeros((len(wave),len(self.muz),1))
        if wave.min()<self.wave[0] or wave.max()>self.wave[-1]:
            raise ValueError('Cap snapshot cannot extrapolate wavelengths')
        chi=np.interp(wave,self.wave,self.chi)
        eta=np.interp(wave,self.wave,self.eta)
        return np.ascontiguousarray(cap_intensity(chi,eta,self.length_m,abs(self.muz))[:,:,None])

    def update_from_context(self, ctx, previous_J_top):
        """Store actual top chi and eta+sca*Jdag used by this formal solution."""
        wave=np.asarray(ctx.spect.wavelength)
        chi=np.asarray(ctx.depthData.chi)[:,:,:,0]
        eta=np.asarray(ctx.depthData.eta)[:,:,:,0]
        if chi.ndim!=3 or chi.shape[0]!=len(wave):
            raise ValueError('Wrong depth coefficient shape')
        if not np.any(chi>0):
            raise ValueError('No top-depth coefficients captured; use the full formal-solution path')
        # Static CRD diagnostic: all angles/directions must give the same chi/eta.
        np.testing.assert_allclose(chi,np.broadcast_to(chi[:,0,0,None,None],chi.shape),rtol=1e-12,atol=0)
        np.testing.assert_allclose(eta,np.broadcast_to(eta[:,0,0,None,None],eta.shape),rtol=1e-12,atol=0)
        new_chi=chi[:,0,0].copy()
        new_eta=eta[:,0,0]+np.asarray(ctx.background.sca)[:,0]*previous_J_top
        mu=abs(np.asarray(ctx.atmos.pyAtmos.muz))
        new=cap_intensity(new_chi,new_eta,self.length_m,mu)
        old=np.zeros_like(new) if self.wave is None else cap_intensity(self.chi,self.eta,self.length_m,mu)
        delta=float(np.max(abs(new-old)/np.maximum(abs(new),np.finfo(float).tiny)))
        self.wave=wave.copy();self.chi=new_chi;self.eta=new_eta.copy()
        return delta


def cap_from_structure(structure):
    """Native m/rho sets an opacity-per-mass cap; refuse invented columns."""
    if 'column_mass_kg_m2' not in structure:
        raise ValueError('Native column mass is required for the finite-column cap')
    column=np.asarray(structure['column_mass_kg_m2'])
    rho=np.asarray(structure['rho_kg_m3'])
    if (column.shape!=rho.shape or not np.isfinite(column).all()
            or np.any(column<=0) or np.any(np.diff(column)<=0)
            or not np.isfinite(rho).all() or np.any(rho<=0)):
        raise ValueError('Invalid native column-mass/density metadata')
    return FiniteColumnCap(column[0]/rho[0])


def emergent_rays(ctx, wavelengths, mus, weights):
    """Retain grid-point rays and transfer through the same cap to its outer face.

    Capture coefficients on the actual diagnostic wavelength/ray grid, avoiding
    interpolation of sharp line opacity for the emergent cap correction.
    """
    _, rayctx=ctx.compute_rays(wavelengths=wavelengths,mus=mus,returnCtx=True,upOnly=False)
    weights=np.asarray(weights,dtype=float)
    if (weights.shape!=np.asarray(mus).shape or not np.isfinite(weights).all()
            or np.any(weights<=0) or not np.isclose(weights.sum(),1.,rtol=1e-14,atol=0)):
        raise ValueError('Explicit normalized angular quadrature weights required')
    # Atmosphere.rays is for ray tracing and leaves J-quadrature weights unset.
    # Full coefficient capture also updates J, so supply the actual flux quadrature.
    rayctx.atmos.pyAtmos.wmu[:]=weights
    rayctx.depthData.fill=True
    previous_J_top=np.array(rayctx.spect.J)[:,0].copy()
    # simple formal_sol intentionally disables StoreDepthData in LW0.16.1.
    # This full formal solve updates rates/J, but never updates populations.
    rayctx.formal_sol_gamma_matrices(lambdaIterate=True)
    if not np.isfinite(np.asarray(rayctx.spect.J)).all():
        raise ValueError('Nonfinite diagnostic-ray radiation field')
    grid=np.array(rayctx.spect.I)
    expected_shape=(len(wavelengths),len(mus))
    # LW squeezes its ray axis for a single mu. Restore only that documented
    # axis before applying the per-wavelength cap, or NumPy broadcasts to NxN.
    if grid.ndim==1 and len(mus)==1:
        grid=grid[:,None]
    if grid.shape!=expected_shape:
        raise ValueError('Unexpected emergent wavelength/ray layout')
    cap=rayctx.atmos.pyAtmos.zUpperBc
    chi=np.asarray(rayctx.depthData.chi)[:,0,1,0]
    eta=np.asarray(rayctx.depthData.eta)[:,0,1,0]+np.asarray(rayctx.background.sca)[:,0]*previous_J_top
    outgoing=grid*np.exp(-chi[:,None]*cap.length_m/np.asarray(mus)[None,:])
    outgoing+=cap_intensity(chi,eta,cap.length_m,mus)
    return grid,outgoing


def converge_cap_radiation(ctx, *, rtol, maxiter, deadline):
    """Solve J and the cap at fixed populations before a population-map step.

    The one-refresh-per-SE-step control is retained separately. This nested
    iteration changes no physical coefficient or boundary equation.
    """
    cap=ctx.atmos.pyAtmos.zUpperBc
    original_J=np.array(ctx.spect.J).copy()
    mu=abs(np.asarray(ctx.atmos.pyAtmos.muz))
    original_boundary=(np.zeros((len(ctx.spect.wavelength),len(mu))) if cap.wave is None
                       else cap_intensity(cap.chi,cap.eta,cap.length_m,mu))
    for index in range(maxiter):
        if time.perf_counter()>deadline:
            raise TimeoutError('Fixed-population cap radiation budget exceeded')
        previous_J_top=np.array(ctx.spect.J)[:,0].copy()
        update=ctx.formal_sol_gamma_matrices(lambdaIterate=True)
        if not np.isfinite(update.dJMax):
            raise ValueError('Nonfinite cap radiation update; verify angular quadrature')
        boundary_change=cap.update_from_context(ctx,previous_J_top)
        if max(update.dJMax,boundary_change)<rtol:
            break
    else:
        raise RuntimeError(f'Fixed-population cap radiation did not converge: J={update.dJMax}, cap={boundary_change}')
    final_J=np.array(ctx.spect.J)
    final_boundary=cap_intensity(cap.chi,cap.eta,cap.length_m,mu)
    relative=lambda new,old:float(np.max(abs(new-old)/np.maximum(abs(new),np.finfo(float).tiny)))
    return dict(iterations=index+1,final_J_change=float(update.dJMax),
                final_boundary_change=boundary_change,
                outer_J_change=relative(final_J,original_J),
                outer_boundary_change=relative(final_boundary,original_boundary))


# ---- RYA-1282: default top boundary of the Bride column path ----------------------------
def scale_height_cap_length(temperature_K, ne_m3, nHtot_m3, abundances_dex, logg_cgs):
    """Overlying column mass / density at the top layer = pressure scale height P/(rho g).

    For an isothermal hydrostatic layer above the model top the overlying column mass
    is P_top/g, so length = P/(rho g) carries exactly the overlying optical depth for a
    constant opacity per mass. P = (n_nuclei + n_e) k T (atoms; molecules neglected at the
    top, measured at <=0.15% of H for the Sun); rho from the same abundance table.
    No free parameter: everything is the column's own top state.
    """
    import lightweaver.constants as c
    from lightweaver.atomic_table import PeriodicTable
    ab = np.asarray(abundances_dex, dtype=float)
    rel = 10 ** (ab - 12.0)
    rel[0] = 1.0                                           # H defines the scale
    mass_per_H = sum(r * PeriodicTable[i + 1].mass for i, r in enumerate(rel)) * c.Amu
    nuclei_per_H = float(rel.sum())
    P = (nHtot_m3 * nuclei_per_H + ne_m3) * c.KBoltzmann * temperature_K
    rho = nHtot_m3 * mass_per_H
    g = 10 ** logg_cgs / 100.
    L = P / (rho * g)
    if not np.isfinite(L) or L <= 0:
        raise ValueError('Invalid scale-height cap length')
    return float(L)


class ColumnCap(BoundaryCondition):
    """Uniform-source slab of length L above the top layer, per INCOMING ray.

    Like FiniteColumnCap, but stores the actual top-layer chi/eta of every downward ray
    (toObs = 0) so a column with velocities gets each direction's own Doppler-shifted
    opacity. Refreshed from the formal solution each iteration (lagged); the solve's
    convergence includes the boundary change. A ray not in the snapshot (compute_rays
    at new angles) takes the nearest stored mu: the 1D emergent intensity does not
    depend on the incoming top boundary at fixed J.
    """
    def __init__(self, length_m):
        if not np.isfinite(length_m) or length_m < 0:
            raise ValueError('Invalid cap length')
        self.length_m = float(length_m)
        self.wave = self.mu = self.chi = self.eta = None

    def compute_bc(self, atmos, spect):
        wave = np.asarray(spect.wavelength)
        mus = np.abs(np.asarray(self.muz))
        if self.wave is None:
            return np.zeros((len(wave), len(mus), 1))
        if wave.min() < self.wave[0] or wave.max() > self.wave[-1]:
            raise ValueError('Cap snapshot cannot extrapolate wavelengths')
        out = np.empty((len(wave), len(mus), 1))
        for k, m in enumerate(mus):
            j = int(np.argmin(abs(self.mu - m)))
            chi = np.interp(wave, self.wave, self.chi[:, j])
            eta = np.interp(wave, self.wave, self.eta[:, j])
            out[:, k, 0] = cap_intensity(chi, eta, self.length_m, np.array([m]))[:, 0]
        return np.ascontiguousarray(out)

    def current(self, mus):
        """Incoming intensity (wave, mu) of the stored snapshot; zeros before the first refresh."""
        mus = np.abs(np.asarray(mus, dtype=float))
        if self.wave is None:
            return None
        return np.stack([cap_intensity(self.chi[:, j], self.eta[:, j], self.length_m, mus[j:j + 1])[:, 0]
                         for j in range(len(mus))], 1)

    def update_from_context(self, ctx, previous_J_top):
        wave = np.asarray(ctx.spect.wavelength)
        chi = np.asarray(ctx.depthData.chi)[:, :, 0, 0]      # (wave, mu) downward, top layer
        eta = np.asarray(ctx.depthData.eta)[:, :, 0, 0]
        if chi.shape[0] != len(wave) or not np.any(chi > 0):
            raise ValueError('No top-layer coefficients captured (depthData.fill must be on)')
        eta = eta + np.asarray(ctx.background.sca)[:, 0][:, None] * np.asarray(previous_J_top)[:, None]
        mu = np.abs(np.asarray(ctx.atmos.pyAtmos.muz))
        new = np.stack([cap_intensity(chi[:, j], eta[:, j], self.length_m, mu[j:j + 1])[:, 0]
                        for j in range(len(mu))], 1)
        old = (np.zeros_like(new) if self.wave is None else
               np.stack([cap_intensity(self.chi[:, j], self.eta[:, j], self.length_m, mu[j:j + 1])[:, 0]
                         for j in range(len(mu))], 1))
        delta = float(np.max(abs(new - old) / np.maximum(abs(new), np.finfo(float).tiny)))
        self.wave, self.mu, self.chi, self.eta = wave.copy(), mu.copy(), chi.copy(), eta.copy()
        return delta
