"""RYA-1282: `merge` stages a base grid plus ordered retries without losing provenance."""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import rya1282_o_departure_grid as R                                     # noqa: E402

LT = np.linspace(-4, 1, 5)


def _npz(d, mid, abund, ok, val, haze='h'):
    b = np.stack([np.full((41, len(LT)), v if o else np.nan) for o, v in zip(ok, val)])
    np.savez(d / f'{mid}.npz', model_id=mid, engine='bride', teff=5000., logg=4., feh=0., alpha=0., vturb=1.,
             abundances=np.array(abund), logtau=LT, b=b, ok=np.array(ok), steps=np.ones(len(ok), int),
             seconds=np.ones(len(ok)), error=np.array(['' if o else 'Radiation (J/cap) failed' for o in ok]),
             haze_sha256=haze, solve_kwargs='{}')


def _grid(tmp, name, haze='h'):
    d = tmp / name; d.mkdir()
    (d / 'manifest.json').write_text(json.dumps(dict(engine='bride', haze_sha256=haze)))
    return d


def test_merge_takes_first_retry_that_solved_and_reports_the_rest(tmp_path, monkeypatch):
    base, r1, r2 = _grid(tmp_path, 'base'), _grid(tmp_path, 'r1'), _grid(tmp_path, 'r2')
    _npz(base, 'mA', [8.0, 8.2, 8.4], [True, False, False], [1., 0, 0])
    _npz(base, 'mB', [8.0], [True], [3.])
    _npz(r1, 'mA', [8.2, 8.4], [True, False], [1.5, 0])          # retry selection = failed nodes only
    _npz(r2, 'mA', [8.2, 8.4], [True, False], [9.9, 0])          # later retry must not override r1
    files = [base / 'mA.npz', base / 'mB.npz']
    failed = {'mA': [dict(abundance=8.2, error='x'), dict(abundance=8.4, error='x')]}
    monkeypatch.setattr(R, '_audit_manifest', lambda out, aux: (files, [], failed))
    out = tmp_path / 'stage'
    R.cmd_merge(argparse.Namespace(base=str(base), retry=[str(r1), str(r2)], out=str(out), aux=None))
    z = np.load(out / 'mA.npz')
    assert z['ok'].tolist() == [True, True, False]
    assert z['b'][1, 0, 0] == 1.5 and z['b'][0, 0, 0] == 1.
    assert z['recovered_from'].tolist() == ['', 'r1', '']
    assert (out / 'mB.npz').read_bytes() == (base / 'mB.npz').read_bytes()
    rep = json.loads((out / 'merge.json').read_text())
    assert [r['A'] for r in rep['recovered']] == [8.2] and [u['A'] for u in rep['unresolved']] == [8.4]


def test_merge_refuses_a_retry_with_a_different_haze(tmp_path, monkeypatch):
    base, r1 = _grid(tmp_path, 'base', 'h'), _grid(tmp_path, 'r1', 'other')
    _npz(base, 'mA', [8.0], [False], [0])
    monkeypatch.setattr(R, '_audit_manifest', lambda out, aux: ([base / 'mA.npz'], [], {'mA': []}))
    with pytest.raises(ValueError, match='haze'):
        R.cmd_merge(argparse.Namespace(base=str(base), retry=[str(r1)], out=str(tmp_path / 's'), aux=None))
