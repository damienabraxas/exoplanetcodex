"""
pipeline/pysme_nlte.py
======================
RYA-402 Option 2 — derive NLTE abundance corrections from the Amarsi PySME
departure grids by synthesising NLTE vs LTE in PySME (the native consumer of the
`.grd` files), for the Family-B elements (Al, K, Cu, S) whose grids exist only in
SME form (no Turbospectrum model atom).

VALIDATED against the Na anchor (RYA-402 Step 3, the guard): PySME reproduces the
INSPECT Lind-2011 solar Na correction to within tolerance —

    Na I 5682.633  delta -0.121
    Na I 5688.205  delta -0.138
    median        -0.129   vs anchor -0.107 +/- 0.03   -> PASS

so the machinery (grid read + line<->level match + NLTE synthesis + delta
extraction, with the correct sign) is trusted. This is validate-don't-tune: the
anchor is REPRODUCED, never fitted.

Method
------
For each diagnostic line at fixed stellar params: synthesise the line in NLTE (the
grid's departures applied) -> EW_NLTE, and on an LTE curve of growth EW_LTE(A);
the NLTE correction is delta = A(NLTE) - A(LTE) for a fixed EW, i.e.
  delta = A_used - A*,   where EW_LTE(A*) = EW_NLTE   (note the sign).

Gotchas baked in (each was a real failure mode while validating):
  * NLTE needs the VALD3 LONG line format (short silently runs LTE).
  * lines match grid levels by (species, configuration, term, 2J+1) — the long
    line's term_lower/upper must read 'conf term' exactly as the grid encodes them.
  * PySME's NLTE LFS resolves the grid via a file URI, which breaks on a path with
    spaces — we symlink the grid into a space-free temp dir.
  * the ABO van der Waals broadening (gamvw, e.g. 1955.327) matters: these lines
    are saturated and delta is damping-sensitive.

Requires `pysme-astro` (pip). Heavy (synthesis) + needs the MARCS atmosphere grid
(auto-downloaded once) — so this is a manual/offline derivation tool, not a CI test.
"""
from __future__ import annotations

import os
import tempfile
from pathlib import Path

from pipeline import _runtime as _rt   # RYA-514: force-fork + single-thread BLAS (before numpy)
import numpy as np
from pipeline.species import parse_ion
from pipeline._numcompat import trapezoid as _trapezoid  # numpy>=2 removed np.trapz (RYA-313)

# Diagnostic lines per element, with the grid level labels for NLTE matching.
# (wl_A, loggf, Elow_eV, Jlow, Eup_eV, Jup, term_lower, term_upper, gamvw_ABO)
# Na is the VALIDATION anchor (Lind 2011 INSPECT, solar delta -0.107).
NLTE_LINES = {
    'Na': [
        (5682.633, -0.706, 2.102, 0.5, 4.284, 1.5, '2p6.3p 2P*', '2p6.4d 2D', 1955.327),
        (5688.205, -0.404, 2.104, 1.5, 4.283, 2.5, '2p6.3p 2P*', '2p6.4d 2D', 1955.327),
    ],
    # Al I subordinate doublet 4s 2S -> 5p 2P* (the clean Na-analog: subordinate,
    # weak, not the saturated resonance regime). gamvw=0 -> Unsold (GES waals=0).
    # RYA-773 extends this from the 6696/6698 pair to Al's CLEAN doublet — 7835/7836
    # (3d 2D -> 6f 2F*) and 8772/8773 (3d 2D -> 5f 2F*). Those are the lines the pipeline
    # actually measures and agrees on; 6696/6698 were the lines the extract happened to
    # serve. Level-reach verdict (scripts/rya773_al_level_reach.py): the atom already
    # carries every level involved — 3d 2D at index 7/8, 5f 2F* at 23/24, 6f 2F* at 32/33
    # — to within 54 ueV, so no new/enlarged model atom is needed.
    #
    # The upper term is resolved by the E1 SELECTION RULE, not by the energy alone: the
    # atom puts 5g 2G only 5.5 meV above 5f 2F* and 6g 2G 3.4 meV above 6f 2F*, but a 2G
    # (l=4) upper is dipole-forbidden from a 2D (l=2) lower, so 2F* is the only candidate.
    #
    # Two-component features (RYA-716 established these are genuine distinct J-components
    # from one lower level, NOT catalogue duplicates): 7836.134 carries 2.5->3.5 at
    # loggf -0.494 plus 2.5->2.5 at -1.795, and 8773.9 carries 2.5->3.5 at -0.161 plus
    # 2.5->2.5 at -1.462. Both are emitted through the HFS-component channel so the
    # feature desaturates on the true summed opacity instead of one over-strong line —
    # legitimate here because the two upper J levels are the SAME term at the same energy
    # (the atom lists 6f 2F* J=2.5 and J=3.5 both at 5.6034263 eV), so they share a
    # departure coefficient; scripts/rya773_extend_al_grid.py --check-levels measures that
    # agreement against the grid rather than assuming it.
    #
    # gamvw is read from the project line list, never invented: VALD gives 0 (Unsold) for
    # 6696/6698/7835/7836 and log gamma = -6.675 for the 8772/8773 pair.
    'Al': [
        (6696.023, -1.569, 3.143, 0.5, 4.994, 1.5, '3s2.4s 2S', '3s2.5p 2P*', 0.0),
        (6698.673, -1.870, 3.143, 0.5, 4.993, 0.5, '3s2.4s 2S', '3s2.5p 2P*', 0.0),
        (7835.309, -0.649, 4.0215, 1.5, 5.6034, 2.5, '3s2.3d 2D', '3s2.6f 2F*', 0.0),
        (7836.134, -0.494, 4.0216, 2.5, 5.6034, 3.5, '3s2.3d 2D', '3s2.6f 2F*', 0.0,
         [(7836.134, -0.494, '3s2.6f 2F*', 3.5),
          (7836.134, -1.795, '3s2.6f 2F*', 2.5)]),
        (8772.865, -0.316, 4.0215, 1.5, 5.4344, 2.5, '3s2.3d 2D', '3s2.5f 2F*', -6.675),
        (8773.897, -0.161, 4.0216, 2.5, 5.4344, 3.5, '3s2.3d 2D', '3s2.5f 2F*', -6.675,
         [(8773.896, -0.161, '3s2.5f 2F*', 3.5),
          (8773.899, -1.462, '3s2.5f 2F*', 2.5)]),
    ],
    # Cu I 5782 (3d9.4s2 2D -> 3d10.4p 2P*), the standard NLTE-studied line, used to
    # validate the machinery + the HFS x NLTE interaction. RYA-402 finding: Cu NLTE is
    # SMALL (single-component delta +0.001; HFS-resolved 10-component +0.003 -> HFS x
    # NLTE interaction ~+0.002 dex, NEGLIGIBLE for this weak line; would only bite a
    # saturated HFS line). Consistent with Shi et al. 2014 (small positive optical Cu).
    # NOT registered for production: our MEASURED Cu lines are inadequate (4767 EW=198
    # mA at EP 5.7 is unphysical -> junk; 4704 upper is a high-Rydberg state with no
    # clean grid level) and the standard lines (5105/5220/5782) are unmeasured. Cu's
    # blocker is line quality (RYA-395 curation), not the NLTE machinery.
    'Cu': [
        (5782.130, -1.488, 1.642, 1.5, 3.786, 0.5, '3d9.4s2 2D', '3d10.4p 2P*', -7.79),
    ],
    # S I multiplet-8 high-excitation subordinate lines 4p 5P -> 5d 5D* (6748/6757),
    # the standard optical S diagnostics (we measure them, clean). Small negative NLTE
    # (high-excitation -> both levels ~thermalised): solar median -0.016. gamvw=0 Unsold.
    'S': [
        (6748.680, -0.639, 7.868, 2.0, 9.704, 3.0, '3s2.3p3.(4S*).4p 5P', '3s2.3p3.(4S*).5d 5D*', 0.0),
        (6757.150, -0.240, 7.870, 3.0, 9.704, 4.0, '3s2.3p3.(4S*).4p 5P', '3s2.3p3.(4S*).5d 5D*', 0.0),
    ],
    # K I resonance doublet 7665/7699 (4s 2S -> 4p 2P*, GROUND state lower) -- the boss
    # fight: SATURATED + LARGE negative NLTE (line much stronger in NLTE) + sits in the
    # O2 telluric A-band. ABO van der Waals (487/485). Needs the wide-window/bracket
    # derivation (_DERIV_OPTS['K']). Solar: 7665 -0.27, 7699 -0.31, median -0.29.
    'K': [
        (7664.899, 0.149, 0.0, 0.5, 1.617, 1.5, '3p6.4s 2S', '3p6.4p 2P*', 487.23),
        (7698.964, -0.154, 0.0, 0.5, 1.610, 0.5, '3p6.4s 2S', '3p6.4p 2P*', 485.23),
    ],
    # N I red-optical atomic primary (RYA-369): 7468/8216/8683 (2s2.2p2.3s 4P ->
    # 2s2.2p2.3p), high-excitation (EP ~10.3 eV), DECOUPLED from C/O. Amarsi/GALAH PySME
    # grid (nlte_N_scatt_pysme.grd, Zenodo 3982506). RYA-369 load-test: solar delta is a
    # SMALL negative (median ~-0.015, NOT the "large NLTE" the strategy anticipated for the
    # Sun) — sign-discipline OK (RYA-339). Labels auto-resolved from the grid levels.
    'N': [
        (7468.31, -0.183, 10.336, 2.5, 11.996, 1.5, '2s2.2p2.(3P).3s    4P', '2s2.2p2.(3P).3p    4S*', 528.227),
        (8216.34, 0.138, 10.336, 2.5, 11.845, 2.5, '2s2.2p2.(3P).3s    4P', '2s2.2p2.(3P).3p    4P*', 496.229),
        (8683.40, 0.105, 10.330, 1.5, 11.758, 2.5, '2s2.2p2.(3P).3s    4P', '2s2.2p2.(3P).3p    4D*', 480.231),
    ],
    # Ti I diagnostic triplet 5689/5648/5662 (3d2.(3F).4s.4p z-levels -> 3d2.4s.(4F).5s e-levels),
    # the RYA-542/534 GES-identified clean lines that overlap the grid. Grid = Mallinson-2024
    # (Zenodo 10753497, ab-initio Grumer-Barklem-2020 H collisions), the correct replacement for
    # the outdated Bergemann-2011 scaled-Drawin atom (RYA-544/546). Labels are resolved by ENERGY
    # from the grid's shipped NIST table label_Ti.txt (NOT auto_labels): our Amarsi-format .grd
    # reader mis-parses the Mallinson grid's internal level array (same v1.10 container, different
    # layout), so we freeze the energy-matched grid-native labels here; PySME's native set_nlte
    # reads the .grd departures directly (RYA-544). Solar delta +0.0506 (per-line +0.050/054/051),
    # reproduces Mallinson-2024 +0.052 — corroboration-certified, RYA-545. gamvw = ABO (GES).
    'Ti': [
        (5689.460, -0.360, 2.297, 2.0, 4.476, 3.0, '3d2.(3F).4s.4p.(3P*) z5D*', '3d2.4s.(4F).5s e5F', 794.242),
        (5648.565, -0.161, 2.495, 3.0, 4.690, 4.0, '3d2.(3F).4s.4p.(3P*) z3D*', '3d2.4s.(4F).5s e3F', 926.229),
        (5662.150,  0.010, 2.318, 4.0, 4.508, 5.0, '3d2.(3F).4s.4p.(3P*) z5D*', '3d2.4s.(4F).5s e5F', 808.240),
    ],
}

# Solar A(X) reference (Asplund 2021) for the COG zero point.
_A_SUN = {'Na': 6.24, 'Al': 6.43, 'K': 5.07, 'Cu': 4.18, 'S': 7.12, 'N': 7.83,
          'Li': 1.05,   # RYA-540: Li I 6707 (Amarsi-2020 GALAH grid)
          'Ti': 4.97}   # RYA-545: Ti I 5689/5648/5662 (Mallinson-2024)

_GRID_FILENAME = {
    'Na': 'nlte_Na_scatt_pysme.grd', 'Al': 'nlte_Al_scatt_pysme.grd',
    'K': 'nlte_K_scatt_pysme.grd', 'Cu': 'nlte_Cu_caliskan_Oct2024_pysme.grd',
    'S': 'nlte_S_ama51_Sep2024_pysme.grd', 'N': 'nlte_N_scatt_pysme.grd',  # RYA-369
    'Li': 'nlte_Li_scatt_pysme.grd',  # RYA-540 (Amarsi-2020 GALAH; Zenodo 3982506)
    # RYA-409 Part B re-source (v3 Amarsi-2020 grids, [Fe/H] -> +1):
    'Mg': 'nlte_Mg_scatt_pysme.grd', 'Si': 'nlte_Si_scatt_pysme.grd',
    'Ca': 'nlte_Ca_scatt_pysme.grd', 'Mn': 'nlte_Mn_scatt_pysme.grd',
    # RYA-545: Mallinson-2024 Ti grid (Zenodo 10753497, ab-initio; supersedes Bergemann-2011).
    'Ti': 'nlte_Ti_pysme.grd',
}
_REPO = Path(__file__).resolve().parents[1]
# repo root is already on sys.path (the `from pipeline import _runtime` above requires it)
from config.constants import (sirius_grid_path, assert_on_sirius,  # noqa: E402  (RYA-567)
                              require_sirius_grid_dir)             # RYA-695

# RYA-567: the PySME `.grd` source departure grids are a COMPUTE INPUT single-sourced
# from the Sirius data root (/mnt/codex-data/grids/nlte/amarsi_galah) — NEVER a repo-
# local Mac copy. Path built via the Sirius resolver (no existence check at import);
# _spacefree_grid() loud-fails at access, and nlte_delta() gates the whole leg with
# assert_on_sirius(). No silent local fallback (mirrors RYA-409).
_GRID_DIR = sirius_grid_path('grids', 'nlte', 'amarsi_galah')


def decode_grid_label(raw) -> str:
    """Decode one fixed-width level-label field from a PySME `.grd`.

    RYA-773. The grid stores `conf` / `term` / `spec` as fixed-width **NUL-padded** byte
    fields, and `str.strip()` does NOT remove NUL — it is not whitespace. Decoding with
    `.strip()` alone therefore yielded labels like `'3s2.5f\\x00 2F*\\x00'`.

    HOW MUCH THAT MATTERED: nothing, measured. Because PySME matches a line to a grid
    level on (species, configuration, term, 2J+1) — and an unmatched level is not an
    error, it just synthesises the line in LTE — the obvious worry was that every delta
    derived through `auto_labels` had silently run in LTE. That was tested rather than
    assumed, deriving Al 6696/6698 both ways at solar
    (`scripts/rya773_extend_al_grid.py --prove-nul-bug`):

        6696.023  clean -0.0275   NUL-padded -0.0275
        6698.673  clean -0.0171   NUL-padded -0.0171

    Identical to four decimals, so PySME normalises the padding on its side and no
    previously derived correction is affected. This function is therefore HYGIENE, not
    a fix: it exists so the labels a caller inspects, logs or compares are the strings
    the atom actually uses, and so the next reader does not have to re-run that test.
    """
    b = bytes(raw) if not isinstance(raw, (bytes, bytearray)) else bytes(raw)
    return b.decode('latin1').strip('\x00 \t\r\n')


def _ion_level_indices(grid, element, ion):
    """Keep excitation energies within their own ion's energy origin."""
    stage = parse_ion(ion)
    species = f"{element} {stage}"
    indices = np.array([i for i, raw in enumerate(grid.get('spec'))
                        if decode_grid_label(raw) == species], dtype=int)
    if not len(indices):
        raise ValueError(f"{species}: no levels in departure grid")
    return indices


def auto_labels(element: str, elow_eV: float, eup_eV: float, tol: float = 0.06, *, ion=1):
    """Resolve the grid level labels for a line by NEAREST ENERGY — so Family-A
    re-derivations (Mg/Si/Ca/Mn) don't need hand-mapping like Al/S did. Returns
    (term_lower 'conf term', term_upper 'conf term', j_lo, j_up). Raises if either
    level is >tol eV from any grid level (a wrong-level match is exactly where a
    silent NLTE error hides). RYA-409."""
    from pipeline.nlte_bfactor_synth import read_amarsi_grid
    g = read_amarsi_grid(element)
    E = g.get('energy'); J = g.get('J')
    conf = g.get('conf'); term = g.get('term')
    indices = _ion_level_indices(g, element, ion)

    def _dec(arr, i):
        return decode_grid_label(arr[i])

    def _match(e):
        i = int(indices[np.argmin(np.abs(E[indices] - e))])
        if abs(float(E[i]) - e) > tol:
            raise ValueError(f"{element}: no grid level within {tol} eV of {e:.3f} eV "
                             f"(nearest {float(E[i]):.3f}).")
        return i

    il, iu = _match(elow_eV), _match(eup_eV)
    return (f"{_dec(conf, il)} {_dec(term, il)}", f"{_dec(conf, iu)} {_dec(term, iu)}",
            float(J[il]), float(J[iu]))


#: Grids whose `.grd` level array `read_amarsi_grid` mis-parses (RYA-545: Mallinson 2024 Ti,
#: same v1.10 container, different layout). Their levels are read from the grid's own shipped
#: label table -- the file its README says line labels must match, in the grid's level order.
#: S (RYA-724): the Amarsi+2025 ama51 grid carries conf/spec/J but no level energies, so
#: labels_by_selection_rules cannot place a line; label_S.txt (same Zenodo record) lists the same
#: 181 levels in the grid's order -- checked level by level (configuration and J, 0 mismatches).
_LABEL_TABLE = {'Ti': 'label_Ti.txt', 'S': 'label_S.txt'}


def _label_levels(element: str) -> dict:
    """The shipped label table as the `read_amarsi_grid` keys labels_by_selection_rules reads.
    Format '(i4,x,a4,x,a30,x,a10,x,f5.1,x,f20.9)'; species 'Ti 1' etc. RYA-1315."""
    rows = [ln for ln in (_GRID_DIR / _LABEL_TABLE[element]).read_text().splitlines()
            if ln.strip() and not ln.lstrip().startswith('#')]
    enc = lambda s: s.strip().encode('latin1')                       # noqa: E731
    return {'spec': [enc(r[5:9]) for r in rows], 'conf': [enc(r[10:40]) for r in rows],
            'term': [enc(r[41:51]) for r in rows],
            'J': [float(r[52:57]) for r in rows], 'energy': [float(r[58:78]) for r in rows]}


def labels_by_selection_rules(element: str, elow_eV: float, eup_eV: float,
                              tol: float = 0.06, *, ion=1):
    """Grid level labels for a line, the upper level chosen by the LS SELECTION RULES
    (RYA-1233). Returns (term_lower, term_upper, j_lo, j_up, note).

    `auto_labels` takes the nearest level in energy for both ends. Where the line data's
    upper level is not LS-coupled, the nearest grid level can be one the transition cannot
    reach: Si 6125.021 (J 1->5), 6741.628 (J 3->1), 7034.901 (J 2->4), 7226.208 (J 1->3).
    Amarsi & Asplund 2017 (MNRAS 464, 264, Sect. 2.3.1) met exactly 674.2/703.5/722.6 nm and
    resolved them by the selection rules -- for 722.6 nm both 3D2 and 3F2 qualify; they
    took 3D2 and found the departure coefficients differ by <0.01% where the line forms.
    Here: lower = nearest level within `tol`; upper = the NEAREST level within `tol` of the
    opposite parity with |dJ| <= 1 and not J 0->0. None within `tol` RAISES."""
    if element in _LABEL_TABLE:
        g = _label_levels(element)
    else:
        from pipeline.nlte_bfactor_synth import read_amarsi_grid
        g = read_amarsi_grid(element)
    E = np.asarray(g.get('energy'), float)
    J = np.asarray(g.get('J'), float)
    conf, term = g.get('conf'), g.get('term')
    indices = _ion_level_indices(g, element, ion)

    def lab(i):
        return f"{decode_grid_label(conf[i])} {decode_grid_label(term[i])}"

    def odd(i):
        return '*' in decode_grid_label(term[i])

    il = int(indices[np.argmin(np.abs(E[indices] - elow_eV))])
    if abs(E[il] - elow_eV) > tol:
        raise ValueError(f"{element}: no grid level within {tol} eV of the lower {elow_eV:.3f} eV")
    near = int(indices[np.argmin(np.abs(E[indices] - eup_eV))])
    cand = [i for i in indices
            if abs(E[i] - eup_eV) <= tol and odd(i) != odd(il)
            and abs(J[i] - J[il]) <= 1 and not (J[i] == 0 and J[il] == 0)]
    if not cand:
        raise ValueError(f"{element}: no LS-allowed upper level within {tol} eV of "
                         f"{eup_eV:.3f} eV from {lab(il)} J={J[il]:.0f}")
    iu = min(cand, key=lambda i: abs(E[i] - eup_eV))
    note = "" if iu == near else (
        f"nearest-energy upper {lab(near)} J={J[near]:g} is not reachable from "
        f"{lab(il)} J={J[il]:g}; selection rules give {lab(iu)} J={J[iu]:g} "
        f"({abs(E[iu] - eup_eV) * 1000:.0f} meV off)")
    return lab(il), lab(iu), float(J[il]), float(J[iu]), note


def _spacefree_grid(element: str) -> str:
    """PySME resolves the NLTE grid via a file URI, which breaks on a path with
    spaces. Symlink the vendored grid into a space-free temp dir and return that."""
    # RYA-695: check the STORE before the file. An empty/absent amarsi_galah makes
    # every element look un-intaken one at a time; the store-level guard names the
    # staging fault once, instead of 15 identical per-element mysteries.
    require_sirius_grid_dir('grids', 'nlte', 'amarsi_galah',
                            context=f'PySME departure grid for {element}')
    src = _GRID_DIR / _GRID_FILENAME[element]
    if not src.exists():
        raise FileNotFoundError(f"PySME grid for {element} not intaken: {src}")
    d = Path(tempfile.gettempdir()) / 'rya402_pysme_grids'
    d.mkdir(exist_ok=True)
    link = d / _GRID_FILENAME[element]
    # Replace a stale/broken link (e.g. left by a previous run whose grid was since
    # freed to manage disk) — os.path.lexists catches a broken symlink that
    # link.exists() reports absent, which would make os.symlink raise FileExists.
    if os.path.lexists(link):
        if not link.exists() or os.path.realpath(link) != str(src.resolve()):
            os.unlink(link)
    if not os.path.lexists(link):
        os.symlink(src, link)
    return str(link)


# Per-element derivation options. Saturated resonance lines (K 7665/7699) need a
# WIDE EW window (broad damping wings) and a WIDE abundance bracket (the COG is flat,
# so EW barely moves with A) — the standard narrow settings under-integrate the wing
# and fail to bracket. (ew_hw in A, offs = abundance offsets for the LTE COG.)
_DERIV_OPTS = {
    'K': {'ew_hw': 2.0, 'offs': (-0.4, -0.2, 0.0, 0.2, 0.4)},
    # Li I 6707 is a ground-state resonance doublet: wide bracket like K (the COG can be
    # flat if the solar line saturates), wide EW window for the blended doublet. RYA-540.
    'Li': {'ew_hw': 1.5, 'offs': (-0.4, -0.2, 0.0, 0.2, 0.4)},
    # Si I high-excitation red/IR lines: corrections beyond +/-0.2 railed the default bracket
    # (RYA-1233). The default's five points are kept, so in-bracket values are unchanged.
    'Si': {'ew_hw': 0.8, 'offs': (-0.4, -0.2, -0.1, 0.0, 0.1, 0.2, 0.4)},
}
_DEFAULT_OPTS = {'ew_hw': 0.8, 'offs': (-0.2, -0.1, 0.0, 0.1, 0.2)}


def _linelist_rows(element, lines, *, ion=1):
    """Build PySME long-format line rows from diagnostic lines. HFS-resolved (RYA-411):
    a line's optional 10th element is a list of (wl, gflog) hyperfine components — each is
    emitted as its own row sharing the feature's lower/upper NLTE level labels (HFS splits
    the level by ~ueV, so the departure coefficients are identical). Pure logic (no PySME),
    so the HFS expansion is unit-testable without the gitignored grid.
    Optional entry 11 carries explicit gamrad/gamqst (log damping constants);
    required for ions, where the historical neutral defaults are inappropriate.
    """
    ion = parse_ion(ion)
    rows = []
    for line in lines:
        wl, gf, elo, jlo, eup, jup, tl, tu, vw = line[:9]
        broadening = line[10] if len(line) > 10 else None
        if ion != 1 and broadening is None:
            raise ValueError(f"{element} {ion} {wl}: explicit radiative and Stark broadening required")
        rad, stark = ((broadening['gamrad'], broadening['gamqst'])
                      if broadening is not None else (7.8, 0.0))
        if not np.all(np.isfinite([rad, stark, vw])):
            raise ValueError(f"{element} {ion} {wl}: non-finite broadening")
        comps = line[9] if len(line) > 9 and line[9] else [(wl, gf)]
        for comp in comps:
            # A component is (wl, gflog) — hyperfine structure, which splits a level by
            # ~ueV so the departures are shared — or (wl, gflog, term_upper, j_up) for a
            # component that is a genuinely DIFFERENT upper level.
            #
            # RYA-773 added the second form. Al's 7836.134 and 8773.9 are each two
            # J-components from one lower level (RYA-716: real transitions, not catalogue
            # duplicates), and the grid says their upper levels do NOT share departures:
            # 6f 2F* J=2.5 vs J=3.5 differ by up to 0.9% in b over depth, 5f 2F* by 1.8%
            # (measured, scripts/rya773_extend_al_grid.py --check-levels). Small, but
            # there is no reason to approximate it when the label is known — and had it
            # been large, the HFS channel would have quietly averaged it away.
            cwl, cgf = comp[0], comp[1]
            ctu = comp[2] if len(comp) > 2 else tu
            cjup = comp[3] if len(comp) > 3 else jup
            rows.append(dict(species=f'{element} {ion}', wlcent=cwl, excit=elo, gflog=cgf,
                             gamrad=rad, gamqst=stark, gamvw=vw, atom_number=_Z(element),
                             ionization=ion, lande_lower=0.0, lande_upper=0.0, lande=0.0,
                             j_lo=jlo, j_up=cjup, e_upp=eup, term_lower=tl,
                             term_upper=ctu,
                             error=0.0, depth=0.6, reference='RYA-411'))
    return rows


#: PySME integration accuracy (accrt = accwi) for the NLTE-delta syntheses.
ACCURACY = 1e-6


def assert_nlte_engaged(flags, rows):
    """Reject PySME's silent LTE fallback for any requested component."""
    flags = np.asarray(flags).reshape(-1)
    if len(flags) != len(rows) or not np.all(flags == 1):
        raise RuntimeError("NLTE departures were not applied to every requested component")


def _synth_ew(element, offset, nlte, star, lines, grid_path, ew_hw=0.8, *, ion=1):
    """One PySME synthesis; returns {feature_wl: EW_mA}. Lazy PySME import (fail-loud).

    HFS-resolved (RYA-411): a diagnostic 'line' may carry an optional 10th element — a
    list of (wl, gflog) hyperfine components. When present, each component is emitted as
    its OWN line (sharing the feature's lower/upper NLTE level labels, EP, J, vdW — HFS
    splits the level by ~ueV so the departure coefficients are identical), so the feature
    DESATURATES correctly instead of being a single over-saturated gf-summed line (which
    suppressed the Mn NLTE delta in RYA-410). EW is still integrated per FEATURE center."""
    import pandas as pd
    from pysme.sme import SME_Structure
    from pysme.abund import Abund
    from pysme.linelist.linelist import LineList
    from pysme.synthesize import synthesize_spectrum

    rows = _linelist_rows(element, lines, ion=ion)
    sme = SME_Structure()
    sme.teff, sme.logg, sme.monh = star['teff'], star['logg'], star['feh']
    sme.vmic, sme.vmac, sme.vsini = star.get('vmic', 1.0), 0.0, 0.0
    ab = Abund.solar(); ab[element] = _A_SUN[element] + offset; sme.abund = ab
    # PySME requires the line list ascending in wavelength.
    sme.linelist = LineList(pd.DataFrame(rows).sort_values('wlcent').reset_index(drop=True),
                            lineformat='long')
    wmin = min(l[0] for l in lines) - 2.0
    wmax = max(l[0] for l in lines) + 2.0
    sme.wave = np.linspace(wmin, wmax, int((wmax - wmin) * 220))
    sme.atmo.source = 'marcs2012.sav'; sme.atmo.method = 'grid'; sme.atmo.geom = 'PP'
    # RYA-1233: PySME's default integration accuracy (accrt 1e-4, accwi 3e-3) leaves ~0.05%
    # structure in the flux -- the whole EW of a 1 mA line: Si I 8013.042 read 3.46 mA at
    # -0.4 dex vs 0.87 at solar. At 1e-6 the curve is monotonic (0.344 .. 2.109 mA) and the
    # solar point is unchanged (0.864).
    sme.accrt = ACCURACY; sme.accwi = ACCURACY
    if nlte:
        sme.nlte.set_nlte(element, grid_path)
    sme = synthesize_spectrum(sme)
    if nlte:
        assert_nlte_engaged(sme.nlte.flags, rows)
    w = np.asarray(sme.wave[0]); f = np.asarray(sme.synth[0])

    def ew(c, hw=ew_hw):
        m = (w > c - hw) & (w < c + hw)
        return float(_trapezoid(1 - f[m], w[m]) * 1000.0)
    return {l[0]: ew(l[0]) for l in lines}


def _Z(el):
    return {'Li': 3, 'N': 7, 'Na': 11, 'Mg': 12, 'Al': 13, 'Si': 14, 'S': 16,
            'K': 19, 'Ca': 20, 'Ti': 22, 'Mn': 25, 'Cu': 29}[el]


def assert_in_grid_hull(element: str, star: dict) -> dict:
    """RYA-546 (Addition B): HARD-FAIL if the star's (Teff, logg, [Fe/H]) falls outside the
    element's departure-grid coverage — no silent extrapolation off the boundary. The grids
    are axis-rectangular (Teff × logg × [Fe/H] node vectors) so the bounding box IS the hull.
    Solar is safely in-hull; metal-rich/cool targets (55 Cnc A [Fe/H]=+0.32, alpha Cen A) ride
    the edge, so this guard keeps a later target run from extrapolating and returning a
    plausible-looking wrong δ. Returns the coverage bounds (logged by the caller)."""
    from pipeline.nlte_bfactor_synth import read_amarsi_grid
    g = read_amarsi_grid(element)
    axes = {'teff': (float(np.min(g.teff)), float(np.max(g.teff))),
            'logg': (float(np.min(g.logg)), float(np.max(g.logg))),
            'feh':  (float(np.min(g.feh)),  float(np.max(g.feh)))}
    pt = {'teff': float(star['teff']), 'logg': float(star['logg']), 'feh': float(star['feh'])}
    oob = {k: (pt[k], axes[k]) for k in axes if not (axes[k][0] <= pt[k] <= axes[k][1])}
    if oob:
        raise ValueError(
            f"{element}: star {pt} is OUTSIDE the NLTE grid hull on {list(oob)} — bounds {oob}. "
            f"Refusing to extrapolate off the grid boundary (RYA-546 Addition B: no silent "
            f"extrapolation). Acquire a wider grid or exclude this target.")
    return axes


def _select_lines(element: str, lines=None) -> list:
    """Resolve the `lines` argument of `nlte_delta` to rows of NLTE_LINES[element].

    Accepts None (all of them), already-resolved rows, or wavelengths. A wavelength that
    matches no registered diagnostic RAISES rather than silently narrowing the run — a
    typo'd wavelength that quietly derived a subset would look exactly like a successful
    derivation of the lines you asked for.
    """
    registered = NLTE_LINES.get(element, [])
    if lines is None:
        return list(registered)
    by_wl = {row[0]: row for row in registered}
    out, missing = [], []
    for item in lines:
        if isinstance(item, (tuple, list)):
            out.append(item)
            continue
        hit = [w for w in by_wl if abs(float(w) - float(item)) <= 0.01]
        if not hit:
            missing.append(float(item))
        else:
            out.append(by_wl[hit[0]])
    if missing:
        raise KeyError(
            f"{element}: no registered NLTE diagnostic within 0.01 A of {missing}. "
            f"Registered: {sorted(by_wl)}. Add the line to NLTE_LINES with its grid "
            f"level labels rather than deriving a silently smaller set.")
    return out


def nlte_delta(element: str, star: dict = None, offs=None, lines=None, *, ion=1) -> dict:
    """Per-line NLTE abundance correction delta = A(NLTE) - A(LTE) via PySME, plus
    the median. Uses per-element derivation options (_DERIV_OPTS) — wide EW window +
    bracket for saturated lines (K). Raises if the element has no diagnostic lines.
    RYA-546 Addition B: hard-fails if the star node is outside the grid hull.

    `lines` restricts the run to a SUBSET of the element's registered diagnostics,
    given either as rows from NLTE_LINES[element] or as wavelengths. It exists because
    the synthesis window spans min(line) to max(line): once Al gained the 8772/8773 pair
    (RYA-773), one call over all six lines would synthesise 6694-8776 A — ~2000 A at 220
    points/A — to measure six features. Deriving doublet by doublet keeps each window a
    few A wide and changes no number, since the features are far apart and independent.
    Subsetting, not a second derivation function: one code path stays authoritative.
    """
    ion = parse_ion(ion)
    if ion != 1 and (lines is None or any(not isinstance(l, (tuple, list)) for l in lines)):
        raise ValueError("Ionized species require explicit diagnostic rows; neutral defaults cannot be reused")
    if element not in NLTE_LINES and lines is None:
        raise KeyError(f"No NLTE diagnostic lines registered for {element} "
                       f"(have {list(NLTE_LINES)}). Add them from the grid level labels.")
    # RYA-567: heavy Sirius-only compute leg (reads the .grd grids + PySME/MARCS RT).
    # Refuse to run against a local-Mac copy — loud-fail naming the missing Sirius root.
    assert_on_sirius(f"RYA-402 PySME NLTE derivation ({element})")
    opts = _DERIV_OPTS.get(element, _DEFAULT_OPTS)
    offs = offs if offs is not None else opts['offs']
    ew_hw = opts['ew_hw']
    star = star or {'teff': 5772, 'logg': 4.44, 'feh': 0.0, 'vmic': 1.0}
    _bounds = assert_in_grid_hull(element, star)   # RYA-546 Addition B — no silent extrapolation
    print(f"  [in-hull guard {element}] star ok; grid coverage Teff{_bounds['teff']} "
          f"logg{_bounds['logg']} [Fe/H]{_bounds['feh']}")
    lines = _select_lines(element, lines)
    from pipeline.nlte_environment import require
    require()  # LTE comparison must reset the native departure coefficients.
    grid = _spacefree_grid(element)
    ew_nlte = _synth_ew(element, 0.0, True, star, lines, grid, ew_hw=ew_hw, ion=ion)
    cog = {l[0]: [] for l in lines}
    for off in offs:
        ew_lte = _synth_ew(element, off, False, star, lines, grid, ew_hw=ew_hw, ion=ion)
        for l in lines:
            cog[l[0]].append(ew_lte[l[0]])
    A = _A_SUN[element] + np.array(offs)
    per_line = {}
    for l in lines:
        wl = l[0]
        # A(NLTE)=A_sun minus A_LTE(=a_star); NaN when the COG cannot invert it
        per_line[wl] = _A_SUN[element] - cog_invert(ew_nlte[wl], cog[wl], A)
    return {'element': element, 'ion': ion, 'per_line': per_line,
            'delta_median': float(np.nanmedian(list(per_line.values()))),
            'ew_nlte_mA': ew_nlte, 'lte_cog_mA': cog,
            'abundance_offsets': list(offs)}


def cog_invert(ew: float, cog, abundances) -> float:
    """The LTE abundance whose EW equals `ew` on the curve of growth, or NaN.

    RYA-1233: np.interp CLAMPS outside the curve -- an NLTE EW beyond the LTE bracket came
    back as exactly the bracket edge (37 Si I lines read -0.200 / +0.200). Out of range, or a
    non-monotonic curve, is NaN: no value, never a rail."""
    c = np.asarray(cog, dtype=float)
    if not (np.all(np.diff(c) > 0) and c[0] <= ew <= c[-1]):
        return float("nan")
    return float(np.interp(ew, c, np.asarray(abundances, dtype=float)))


# Published solar anchors for the Step-3 guard — each element validated against its
# OWN published delta (reproduce, never fit). (anchor, tol, reference).
#   Na: Lind 2011 INSPECT solar median -0.107 (the strong subordinate doublet).
#   Al: Nordlander & Lind 2017 (A&A 607, A75) — subordinate optical lines have
#       "small negative abundance corrections of at most -0.04 dex on the lower MS";
#       so the solar 6696/6698 correction is near-zero-to-slightly-negative. Anchor
#       the band there (NOT the +0.2 resonance 3961 line).
_ANCHOR = {
    'Na': (-0.107, 0.03, 'Lind et al. 2011 INSPECT (Na I 5682/5688)'),
    'Al': (-0.02, 0.04, 'Nordlander & Lind 2017, A&A 607 A75 (subordinate Al I; <=-0.04 dex on the lower MS)'),
    'Cu': (0.01, 0.05, 'Shi et al. 2014 (small positive ~+0.02 for optical Cu I in the Sun; approximate band)'),
    'S':  (-0.04, 0.07, 'Amarsi et al. 2025 (A&A 703 A35, grid source) / Takeda 2005: optical high-excitation S I (6757 mult-8) small negative, 0 to ~-0.1'),
    'K':  (-0.27, 0.10, 'Reggiani et al. 2019 (A&A 627 A177) / Andrievsky et al. 2006: K I 7665/7699 resonance, severe negative NLTE (line stronger in NLTE); solar ~-0.2..-0.3'),
    # Li I 6707 (RYA-740). Two published 1D NLTE calculations DISAGREE for the Sun:
    #   Lind, Asplund & Barklem 2009 (A&A 503, 541) Table 2: +0.07 at 5500/4.5/0.0 and +0.01
    #     at 6000/4.5/0.0 -> about +0.04 at 5772 K (data/reference/lind2009_li). This is the
    #     "small positive" RYA-540 anchored on.
    #   Wang et al. 2021 (MNRAS 500, 2159), the AGSS21 source: Breidablik 1.5.1 1D NLTE on
    #     our solar MARCS curve of growth at the measured EW gives -0.042 (ATLAS9 -0.029;
    #     data/audit/rya740/li_breidablik_validation.json).
    # Wang+2021 Fig. 7 names the cause: Li b-f and b-b background opacity, absent in Lind 2009,
    # drives the correction negative above ~5000 K. The GALAH grid this deck reads (Amarsi+2020)
    # is the newer calculation, so the anchor is Wang's, and the 0.08 dex spread between the two
    # published atoms is carried as the NLTE-model systematic, never hidden. The tolerance 0.02
    # is the measured MARCS/ATLAS9 spread (0.013) rounded up, not a chosen band.
    'Li': (-0.042, 0.02, 'Wang et al. 2021 (MNRAS 500, 2159) Breidablik 1.5.1 1D NLTE (MARCS), solar Li I 6707 at the measured EW, data/audit/rya740/li_breidablik_validation.json (RYA-740; Lind 2009 gives +0.04: superseded, Wang+2021 Fig. 7)'),
    'Ti': (0.052, 0.03, 'Mallinson et al. 2024 (A&A 687 A5) ab-initio Grumer-Barklem-2020 H collisions, ionization-balance-validated solar Ti I +0.052 (Mallinson 2022 +0.03 / Sitnova 2020 +0.03); our PySME/MARCS derivation reproduces +0.0506, RYA-544/545)'),
}


_ANCHOR_LINE = {'Li': 6707.81}


def validate(element: str = 'Na') -> dict:
    """The RYA-402 Step-3 guard, generalised per element: reproduce the element's OWN
    published solar delta. `passed` True iff within tolerance. NEVER tunes the anchor —
    if it cannot be reproduced, `passed` is False and the caller STOPS."""
    if element not in _ANCHOR:
        raise KeyError(f"No published anchor for {element}; have {list(_ANCHOR)}")
    res = nlte_delta(element)
    anchor, tol, ref = _ANCHOR[element]
    res['anchor'] = anchor
    res['anchor_tol'] = tol
    # An anchor for ONE line (Li: 6707 only, RYA-740) is compared with that line's delta,
    # never with a median over every line the deck carries.
    wl = _ANCHOR_LINE.get(element)
    if wl is not None:
        key = min(res['per_line'], key=lambda w: abs(float(w) - wl))
        if abs(float(key) - wl) > 0.5:
            raise KeyError(f"{element}: anchor line {wl} not among {list(res['per_line'])}")
        res['anchor_line_A'] = float(key)
        res['anchor_delta'] = float(res['per_line'][key])
    else:
        res['anchor_delta'] = res['delta_median']
    res['passed'] = abs(res['anchor_delta'] - anchor) <= tol
    res['ref'] = ref
    return res


def validate_na() -> dict:
    """Back-compat alias — the Na guard."""
    return validate('Na')


if __name__ == '__main__':
    import json, sys
    el = sys.argv[1] if len(sys.argv) > 1 else 'Na'
    print(json.dumps(validate(el), indent=2, default=float))
