"""RYA-730: a deck whose departures depend on A(X) is synthesised on the padded grid, never on
the caller's own pixels (whose edges came back as flux 0), and its nodes are shared."""
import inspect
import sys
import types

import numpy as np
import pytest

from pipeline import synth_cache as sc


class Stamp(tuple):
    abundance_dependent = True


def _nd(a):
    return Stamp((np.full((2, 3), a), 1, 2, 3, 4, float(a), "x"))


@pytest.fixture
def cached(tmp_path, monkeypatch):
    """`install()` over a fake synthesiser that zeroes its first and last pixel, as iSpec does."""
    calls = []

    def fake(waveobs_nm, trial_A, R=0, element="Mn", nlte_departures=None, tmp_dir=None):
        w = np.asarray(waveobs_nm)
        b = 1.0 if nlte_departures is None else float(nlte_departures[element][0][0, 0]) / 5.4
        f = 1.0 - 0.1 * b * 10 ** (0.3 * (trial_A - 5.4)) * np.exp(-((w - 601.35) / 0.01) ** 2)
        f[0] = f[-1] = 0.0
        calls.append((round(float(w[0]), 4), round(float(trial_A), 3)))
        return f

    spec = types.SimpleNamespace(
        create_spectrum_structure=lambda w, f: {"waveobs": w, "flux": f},
        convolve_spectrum=lambda s, R, **k: s)
    ispec = types.ModuleType("ispec")
    ispec.spectrum = spec
    monkeypatch.setitem(sys.modules, "ispec", ispec)
    monkeypatch.setitem(sys.modules, "ispec.spectrum", spec)
    import pipeline.abundances_derive as AD
    monkeypatch.setattr(AD, "_synth_flux_at_abund", fake)
    monkeypatch.setattr(sc, "_INSTALLED", False)
    monkeypatch.setattr(sc, "_CHUNKS", {})
    monkeypatch.setattr(sc, "_DEPARTURES", {})
    monkeypatch.setattr(sc, "_SCRATCH", set())
    monkeypatch.setenv("CODEX_SYNTH_CACHE_DIR", str(tmp_path))
    monkeypatch.setenv("CODEX_SYNTH_CACHE", "1")
    monkeypatch.setattr("atexit.register", lambda *a, **k: None)
    assert sc.install()
    return AD._synth_flux_at_abund, calls


W = np.arange(601.289, 601.413, 0.0002)


def _truth(a):
    return 1.0 - 0.1 * (a / 5.4) * 10 ** (0.3 * (a - 5.4)) * np.exp(-((W - 601.35) / 0.01) ** 2)


@pytest.mark.parametrize("provider", [True, False])
def test_no_zero_pixel_reaches_the_window(cached, provider):
    synth, _ = cached
    if provider:
        sc.set_departures("Mn", "deck", _nd, 4.0, 6.4)
    f = synth(W, trial_A=5.43, element="Mn", nlte_departures={"Mn": _nd(5.43)})
    assert np.abs(f - _truth(5.43)).max() < 1e-4


def test_nodes_are_shared_and_carry_their_own_departures(cached):
    synth, calls = cached
    sc.set_departures("Mn", "deck", _nd, 4.0, 6.4)
    for a in (5.41, 5.42, 5.43, 5.44):
        synth(W, trial_A=a, element="Mn", nlte_departures={"Mn": _nd(a)})
    assert len(calls) == 4


def test_foreign_departures_are_not_answered_by_the_provider(cached):
    synth, calls = cached
    sc.set_departures("Mn", "deck", _nd, 4.0, 6.4)
    f = synth(W, trial_A=5.43, element="Mn", nlte_departures={"Mn": _nd(4.8)})
    assert [c[1] for c in calls] == [5.43] and f.min() > 0.9 and abs(f.min() - _truth(5.43).min()) > 0.005


def test_nodes_stay_on_the_axis():
    assert sc.axis_nodes(4.02, 4.0, 6.4)[0] == 4.0 and sc.axis_nodes(6.39, 4.0, 6.4)[-1] == 6.4
    n = sc.axis_nodes(5.43, 4.0, 6.4)
    assert n == [5.35, 5.4, 5.45, 5.5]


def test_the_direct_call_is_gone():
    assert "return orig(*a, **k)" not in inspect.getsource(sc)


def test_the_marker_is_answered_from_the_nodes(cached):
    """The fitter no longer computes the trial's own departures; the answer is identical."""
    synth, _ = cached
    sc.set_departures("Mn", "deck", _nd, 4.0, 6.4)
    assert sc.serves("Mn")
    full = synth(W, trial_A=5.43, element="Mn", nlte_departures={"Mn": _nd(5.43)})
    mark = synth(W, trial_A=5.43, element="Mn", nlte_departures={"Mn": sc.ProviderDepartures()})
    assert np.array_equal(full, mark)
    with pytest.raises(RuntimeError):
        synth(W, trial_A=6.9, element="Mn", nlte_departures={"Mn": sc.ProviderDepartures()})
    sc.set_departures("Mn")
    assert not sc.serves("Mn")


def test_an_interpolated_node_is_computed_once_per_machine(tmp_path, monkeypatch):
    from pipeline import gerber_nlte as gn
    monkeypatch.setenv("CODEX_SYNTH_CACHE_DIR", str(tmp_path / "cache"))
    monkeypatch.setenv("CODEX_SYNTH_CACHE", "1")
    for n in ("interp", "grid", "aux", "atm"):
        (tmp_path / n).write_text(n)
    monkeypatch.setattr(gn, "INTERP", str(tmp_path / "interp"))
    monkeypatch.setattr(gn, "GT", str(tmp_path))
    monkeypatch.setitem(gn.DECKS, "Mn", dict(gn.DECKS["Mn"], grid="grid", aux="aux"))
    monkeypatch.setattr(gn, "deck_atmosphere", lambda e: str(tmp_path / "atm"))
    runs = []

    def vendor(element, node, teff, logg, feh, abundance, workdir):
        runs.append(abundance)
        p = tmp_path / "coef.dat"
        p.write_text(f"departures at {abundance:.2f}")
        return str(p)
    monkeypatch.setattr(gn, "_interpolate", vendor)
    ask = lambda a: open(gn._interpolate_once("Mn", "solar", 5777, 4.44, 0.0, a, "x")).read()
    assert ask(5.40) == ask(5.40) == "departures at 5.40" and ask(5.45) == "departures at 5.45"
    assert runs == [5.40, 5.45]
    (tmp_path / "grid").write_text("restaged deck")
    ask(5.40)
    assert runs == [5.40, 5.45, 5.40]
