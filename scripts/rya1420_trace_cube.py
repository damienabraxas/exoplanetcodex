#!/usr/bin/env python
"""RYA-1420 stage 3: O I 777 centre-to-limb through the STAGGER cube (1.5D NLTE populations,
3D emergent intensities), against Pereira+2009b Table 1.

Assembles the stage-2 columns (stride-2 grid) into a cube trimmed below the depth where every
column has log tau500 >= TRIM, scales the line part of chi and eta by 10**(A - 8.7) (b fixed),
and traces rays at Pereira's five mu and four azimuths (0, 90, 180, 270 deg) with
bride_3d_synthesis.emergent (periodic box, projected velocities). Spectra are averaged over the
surface and the azimuths; EWs are inverted per line and mu.

Memory: the line cube is (layers, ny, nx, wavelengths) float32 twice; TRACE_CHUNKS=k (default 1)
traces the wavelength grid in k pieces, each loaded with a margin wider than the largest Doppler
shift in the cube (|v| max), so every kept wavelength sees exactly what the whole-grid trace sees
(each wavelength is solved on its own; only the per-layer Doppler resampling reaches neighbours).

usage: [TRACE_STRIDE=2] [TRACE_CHUNKS=1] rya1420_trace_cube.py EXTRACT_DIR OUT_DIR trace A [A ...]
       (writes spectra_A<A>.npz)
       rya1420_trace_cube.py EXTRACT_DIR OUT_DIR analyse           (reads them, writes summary.json)
"""
from __future__ import annotations

import json
import os
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(Path.home() / 'bride_rya1118'))

MU = [0.999, 0.793, 0.608, 0.424, 0.197]
PHI = [0., 0.5 * np.pi, np.pi, 1.5 * np.pi]
TRIM = 3.0
A_POPS = 8.7
WIN = ((7771.2, 7773.0), (7773.0, 7774.8), (7774.8, 7776.5))
#: Pereira+2009b Table 1, mA at MU (same as rya1282_solar_o777_clv.OBS)
OBS = {'7771.941': [84.8, 80.0, 72.1, 63.8, 50.9], '7774.166': [74.4, 69.6, 62.1, 54.4, 42.2],
       '7775.390': [59.0, 54.7, 48.3, 41.7, 30.8]}


def read_cube():
    from multi3d_read import read_atmos_multi3d
    from config.constants import require_codex_path
    sys.path.insert(0, str(ROOT / 'scripts'))
    from run_bride_stagger_columns import SNAPSHOT
    base = Path(require_codex_path('engines.bride_eval'))
    return read_atmos_multi3d(str(base / f'mesh.{SNAPSHOT}'), str(base / f'atm3d.{SNAPSHOT}'))


def chunks(nlam, k, margin):
    """k contiguous kept index ranges [keep0, keep1) covering 0..nlam, each loaded as [lo, hi), the
    kept range widened by margin on both sides (clipped at the grid ends)."""
    edges = np.linspace(0, nlam, k + 1).round().astype(int)
    return [(max(a - margin, 0), min(b + margin, nlam), a, b) for a, b in zip(edges[:-1].tolist(), edges[1:].tolist())]


def doppler_margin(cube, wave):
    """Wavelength points spanned by the largest |v| in the cube, plus 2 (interpolation stencil)."""
    vmax = float(np.sqrt(cube['vx'] ** 2 + cube['vy'] ** 2 + cube['vz'] ** 2).max())
    return int(np.ceil(vmax / 2.99792458e8 * wave.mean() / (wave[1] - wave[0]))) + 2


def load(extract, stride=2, offset=0, lam=slice(None), cube=None):
    """The trimmed cube on the stride grid; lam selects wavelength points of the line grid."""
    cube = read_cube() if cube is None else cube
    ny, nx = cube['temperature'].shape[1:]
    ys, xs = list(range(offset, ny, stride)), list(range(offset, nx, stride))
    f0 = np.load(extract / f'x{xs[0]:02d}_y{ys[0]:02d}.npz')
    nz = f0['chi'].shape[0]
    nl = len(f0['wave_air_A'][lam])
    lt = np.empty((nz, len(ys), len(xs)), np.float32)
    for j, iy in enumerate(ys):
        for i, ix in enumerate(xs):
            lt[:, j, i] = np.load(extract / f'x{ix:02d}_y{iy:02d}.npz')['logtau500']
    kmax = int(np.argmax(lt.min(axis=(1, 2)) >= TRIM)) if (lt.min(axis=(1, 2)) >= TRIM).any() else nz - 1
    n = kmax + 1
    shape = (n, len(ys), len(xs))
    chil, etal = np.empty(shape + (nl,), np.float32), np.empty(shape + (nl,), np.float32)
    chic, etac = np.empty(shape + (6,), np.float32), np.empty(shape + (6,), np.float32)
    wave, wc = f0['wave_air_A'][lam], f0['cont_air_A']
    for j, iy in enumerate(ys):
        for i, ix in enumerate(xs):
            f = np.load(extract / f'x{ix:02d}_y{iy:02d}.npz')
            c, e = f['chi'][:n, lam], f['eta'][:n, lam]
            cc, ec = f['chic'][:n], f['etac'][:n]
            chic[:, j, i], etac[:, j, i] = cc, ec
            # line part = total - background (background linear in wavelength between the 6 points)
            cb = np.array([np.interp(wave, wc, row) for row in cc])
            eb = np.array([np.interp(wave, wc, row) for row in ec])
            chil[:, j, i], etal[:, j, i] = c - cb, e - eb
    sl = (slice(0, n), slice(offset, ny, stride), slice(offset, nx, stride))
    dx = float(np.mean(np.diff(cube['x']))) * stride
    dy = float(np.mean(np.diff(cube['y']))) * stride
    return dict(z=np.asarray(cube['z'][:n], float), chil=chil, etal=etal, chic=chic, etac=etac, wave=wave, wc=wc,
                vx=cube['vx'][sl], vy=cube['vy'][sl], vz=cube['vz'][sl], dx=dx, dy=dy, trim_layer=kmax,
                trim_depth_km=float(cube['z'][kmax]) / 1e3, ncol=len(xs) * len(ys))


class Scaled:
    """Layer k of background + s * line, the background linear in wavelength from 6 points."""
    def __init__(self, line, bg, wave, wc, s):
        self.line, self.bg, self.wave, self.wc, self.s = line, bg, wave, wc, s
        self.t = np.interp(wave, wc, np.arange(len(wc)))          # fractional index into wc

    def __getitem__(self, k):
        i0 = np.clip(np.floor(self.t).astype(int), 0, len(self.wc) - 2)
        f = self.t - i0
        b = self.bg[k].astype(float)
        bg = (1 - f) * b[..., i0] + f * b[..., i0 + 1]
        return bg + self.s * self.line[k].astype(float)


def trace(extract, out, abundances):
    from pipeline.bride_3d_synthesis import emergent
    stride, k = int(os.environ.get('TRACE_STRIDE', 2)), int(os.environ.get('TRACE_CHUNKS', 1))
    cube = read_cube()
    xs = sorted(extract.glob('x*_y*.npz'))
    wave = np.load(xs[0])['wave_air_A']
    parts = chunks(len(wave), k, doppler_margin(cube, wave))
    out.mkdir(parents=True, exist_ok=True)
    line = np.zeros((len(abundances), len(MU), len(PHI), len(wave)))
    for lo, hi, a, b in parts:
        d = load(extract, stride=stride, lam=slice(lo, hi), cube=cube)
        if a == 0:
            meta = {k: d[k] for k in ('dx', 'dy', 'trim_layer', 'trim_depth_km', 'ncol')}
            meta['chunks'] = [list(c) for c in parts]
            print(json.dumps(meta), flush=True)
            cont = np.zeros((len(MU), len(PHI), len(d['wc'])))
            for m, mu in enumerate(MU):
                for p, phi in enumerate(PHI):
                    cont[m, p] = emergent(d['chic'], d['etac'], d['z'], mu=mu, phi=phi, dx=d['dx'],
                                          dy=d['dy']).mean((0, 1))
        keep = slice(a - lo, b - lo)
        for ia, A in enumerate(abundances):
            s = 10 ** (A - A_POPS)
            chi = Scaled(d['chil'], d['chic'], d['wave'], d['wc'], s)
            eta = Scaled(d['etal'], d['etac'], d['wave'], d['wc'], s)
            for m, mu in enumerate(MU):
                for p, phi in enumerate(PHI):
                    t0 = time.perf_counter()
                    line[ia, m, p, a:b] = emergent(chi, eta, d['z'], mu=mu, phi=phi, dx=d['dx'], dy=d['dy'],
                                                   vx=d['vx'], vy=d['vy'], vz=d['vz'],
                                                   wave_air_A=d['wave']).mean((0, 1))[keep]
                    print(json.dumps(dict(A=A, chunk=[a, b], mu=mu, phi=round(phi, 3),
                                          seconds=round(time.perf_counter() - t0, 1))), flush=True)
        del d, chi, eta
    for ia, A in enumerate(abundances):
        np.savez(out / f'spectra_A{A:.2f}.npz', line=line[ia], cont=cont, wave=wave, wc=np.load(xs[0])['cont_air_A'],
                 mu=MU, phi=PHI, meta=json.dumps(meta))


def analyse(out):
    files = sorted(out.glob('spectra_A*.npz'))
    As = np.array([float(f.stem.split('_A')[1]) for f in files])
    EW = []                                                     # (A, line, mu)
    for f in files:
        z = np.load(f)
        w = z['wave']
        line = z['line'].mean(1)                                # azimuth average
        cont = np.array([np.interp(w, z['wc'], c) for c in z['cont'].mean(1)])
        EW.append([[np.trapezoid(1 - line[m][(w >= lo) & (w < hi)] / cont[m][(w >= lo) & (w < hi)],
                                 w[(w >= lo) & (w < hi)]) * 1e3 for m in range(len(MU))] for lo, hi in WIN])
    EW = np.array(EW)
    fit = {}
    for i, (lam, obs) in enumerate(OBS.items()):
        fit[lam] = [float(np.interp(np.log10(obs[m]), np.log10(EW[:, i, m]), As, left=np.nan, right=np.nan))
                    for m in range(len(MU))]
    allA = np.array(list(fit.values()))
    res = dict(mu=MU, abundances=As.tolist(), ew_mA=EW.round(2).tolist(), A_per_line_mu=fit,
               A_mean_per_mu=np.nanmean(allA, 0).round(3).tolist(), A_mean=round(float(np.nanmean(allA)), 3),
               limb_minus_centre=round(float(np.nanmean(allA[:, -1] - allA[:, 0])), 3),
               sigma_15=round(float(np.nanstd(allA)), 3), meta=json.loads(str(np.load(files[0])['meta'])),
               observations='Pereira, Asplund & Kiselman 2009b, Table 1')
    (out / 'summary.json').write_text(json.dumps(res, indent=1) + '\n')
    print(json.dumps({k: res[k] for k in ('A_mean_per_mu', 'A_mean', 'limb_minus_centre', 'sigma_15')}))


if __name__ == '__main__':
    ext, out, mode = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3]
    if mode == 'trace':
        trace(ext, out, [float(x) for x in sys.argv[4:]])
    else:
        analyse(out)
