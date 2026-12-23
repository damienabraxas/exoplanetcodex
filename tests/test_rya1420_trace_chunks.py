"""RYA-1420: the wavelength chunks of rya1420_trace_cube cover the grid once, with the margin."""
import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest

spec = importlib.util.spec_from_file_location(
    'rya1420_trace_cube', Path(__file__).resolve().parents[1] / 'scripts' / 'rya1420_trace_cube.py')
tc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(tc)


@pytest.mark.parametrize('n,k,m', [(751, 1, 50), (751, 6, 54), (10, 3, 2), (751, 751, 0)])
def test_chunks_partition_the_grid(n, k, m):
    parts = tc.chunks(n, k, m)
    kept = np.concatenate([np.arange(a, b) for _, _, a, b in parts])
    assert np.array_equal(kept, np.arange(n))                       # every point kept exactly once
    json.dumps(parts)                                               # plain ints (logged as JSON)
    for lo, hi, a, b in parts:
        assert lo == max(a - m, 0) and hi == min(b + m, n)


def test_margin_spans_the_largest_doppler_shift():
    wave = np.arange(7770., 7777.5 + 1e-9, 0.01)
    v = np.zeros((2, 3, 3)); v[1, 2, 2] = 2.0e4                     # 20 km/s at one point
    cube = dict(vx=v, vy=np.zeros_like(v), vz=np.zeros_like(v))
    shift = 2.0e4 / 2.99792458e8 * wave.mean() / 0.01             # 51.9 points
    assert tc.doppler_margin(cube, wave) == int(np.ceil(shift)) + 2
