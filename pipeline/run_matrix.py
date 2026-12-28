"""Expands (star, element) into RunDescriptors and executes the runnable ones; decides no science.

RYA-1222 (RYA-767 Seam 2's executor). Owns: the CELL AXES of a run matrix, the
order cells are attempted in, whether a cell's work is already current, and one
report that names every cell. Does NOT own: whether a run is possible (that is
`run_descriptor.resolve`), whether the data is ready (that is RYA-1069's
conductor), or any measurement (that is the stage scripts). It runs nothing it
was not handed by the resolver and it never decides a number.

WHY THIS EXISTS
---------------
`run_descriptor.resolve()` answers ONE descriptor. Producing an element meant a
person writing the descriptors out, remembering which holdings exist, which
bands each instrument reaches, which decks are live, and which of those cells
were already built last week. That is the loop this closes: the judgment is in
the ledgers, and the executor makes no decisions at all.

THE FOUR RULES THIS FILE ENFORCES
---------------------------------
1. NO AXIS IS TYPED HERE. Holdings and instruments come from
   `holdings_manifest_registry.csv`, band edges from `config/synth_bands.yaml`
   via RYA-1069's `bands_for` (so the matrix and the preflight agree cell for
   cell), instrument reach from `instrument_catalog.csv`, the engine axis from
   `model_registry.csv`, the ion axis from the graded pool in
   `canonical_gf.csv`, and the element vocabulary from `elements_master.json`.
   A literal list of any of them would be a second declaration of a fact that
   already has a home, which is how RYA-845's double-count survived.

2. EVERY CELL GETS A TERMINAL STATUS. A cell that cannot run is BLOCKED or
   NOT_READY *with the reason*, never dropped. RYA-1187: a silent gap and an
   honest empty read identically to every downstream consumer, and only one of
   them is a finding. The sole cells never produced are the ones the wired
   `HoldingSpec` positively declares out of span -- and that is a declaration,
   not an absence.

3. ONE FAILURE IS ONE CELL. A stage error is captured, the cell goes FAILED,
   and the matrix continues. An aborted matrix reports nothing about the cells
   it never reached, which is the same silent gap as rule 2 wearing a crash.

4. WORK ALREADY CURRENT IS NOT REDONE. A cell is SKIP when the published feed
   still holds this cell's products AND the inputs-hash recorded for the cell
   equals the one this run computes. The hash is over the descriptor, the
   ordered stage scripts' own bytes, and the named input artifacts -- so a code
   edit or a re-staged spectrum invalidates it and a clock tick does not. The
   hash lives in a sidecar ledger, NOT on the product; see `LEDGER` for the
   measurement that forced that and why it changes nothing about the guarantee.

WHAT A "CELL" IS
----------------
(band x instrument/holding x ion x engine-deck) for one (star, element). The
holding is on the axis and the instrument is not enough: RYA-933/934 collided
`solar_harps` with `solar_harps_molecfit_corrected`, two products differing by
exactly whether tellurics were removed.
"""
from __future__ import annotations

import csv
import hashlib
import importlib.util
import json
import os
import re
import subprocess
import sys
import time
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

from pipeline.run_descriptor import (RunDescriptor, resolve, method_for,  # noqa: E402
                                     permitted_methods, ROUTE_TOKEN, deck_out_dir, POOLS,
                                     LINE_SET_REGISTRY, SET_POOL_PREFIX)
from pipeline import band_policy  # noqa: E402

MODEL_REGISTRY = ROOT / "data" / "catalog" / "model_registry.csv"
#: RYA-1233: `run_pipeline --prepare` writes its report here; the run reads READY from it.
PREPARE_DIR = ROOT / "data" / "results" / "orchestrator" / "prepare"
HOLDINGS_REGISTRY = ROOT / "data" / "catalog" / "holdings_manifest_registry.csv"
CANONICAL_GF = ROOT / "data" / "linelists" / "canonical_gf.csv"
ELEMENTS_MASTER = ROOT / "data" / "config" / "elements_master.json"
PRODUCTS = ROOT / "data" / "products"
REPORT_DIR = ROOT / "data" / "results" / "orchestrator"
LITSCAN_DIR = ROOT / "data" / "reference" / "litscan"
#: RYA-1233, governing process step 9: IRON FIRST -- the Fe result sets [Fe/H] for every
#: other element. Moved here from run_sweep so a single-element run obeys it too.
FE_FIRST = ("Fe",)
#: Where stage artifacts are looked up and recorded relative to (RYA-1233). The repo root;
#: a separate name only so the bookkeeping can be pointed at a scratch tree in a test.
ARTIFACT_ROOT = ROOT
#: What lands in REPORT_DIR and why the hash is not on the product:
#: docs/orchestrator_run_reports_rya1222.md

# ── the terminal statuses ────────────────────────────────────────────────────
#
# SKIP and DONE are the only ones that mean "this cell's work exists". The rest
# are all honest empties and each names a DIFFERENT owner: BLOCKED is the
# resolver's (this run cannot be expressed), NOT_READY is the data's (RYA-1069
# names the conditioning stage owed), FAILED is ours (a stage ran and broke).
# Collapsing any two of them would put a wiring fault in a data verdict's
# clothes -- the RYA-833 shape.
DONE, SKIP, FAILED, BLOCKED, NOT_READY = "DONE", "SKIP", "FAILED", "BLOCKED", "NOT_READY"
#: --dry-run only. A cell that passed every gate and WOULD have been executed.
#: It is its own status because the four above are all claims about the world and
#: this one is a claim about an intention: calling it DONE would report work that
#: did not happen, and calling it NOT_READY would blame the data for a run we
#: chose not to start.
WOULD_RUN = "WOULD_RUN"
#: 🔴 The cell RAN, every stage exited 0, and NOTHING reached the published feed.
#:
#: `derive_band_products.py` writes an artifact under `data/results/band_products/`
#: and then tells the operator to publish it -- publication is `publish_product.py`,
#: which is human-gated on purpose: RYA-1034 requires a stated `--reason` to move a
#: value and RYA-772 calls copying a foreign artifact without provenance laundering.
#: An orchestrator that auto-published would be doing exactly that.
#:
#: So this state is real and it must not be called DONE. Currency is defined against
#: the PUBLISHED product, so a cell in this state is not current and WILL be re-run
#: on the next pass -- which is the loop this ticket exists to kill, and the only
#: honest thing to do is say so in the report rather than let it spin silently.
UNPUBLISHED = "UNPUBLISHED"
#: RYA-1233. A step of Ryan's governing process that must precede measurement (steps 1-8,
#: and step 9's "iron first") is not complete for this cell. Nothing is dispatched; the
#: reason names the step and the artifact that is missing. See `PROCESS_STEPS`.
HELD = "HELD"
STATUSES = (DONE, SKIP, FAILED, BLOCKED, NOT_READY, HELD, WOULD_RUN, UNPUBLISHED)
#: A cell whose work exists. Everything else lands in the report's `resume` list.
TERMINAL_OK = (DONE, SKIP)


class MatrixError(RuntimeError):
    """The matrix itself cannot be built -- distinct from any cell failing."""


# ═════════════════════════════════════════════════════════════════════════════
# The engine axis
# ═════════════════════════════════════════════════════════════════════════════
#
# The DISPATCHABLE engine axis is the deck -- `derive_band_products.py
# --engine-b-deck` -- because that is the only engine knob a run actually turns.
# `model_registry.csv` is the axis of TREATMENTS, which are what a deck EMITS: a
# single `ts-lte` run writes both a 1D-LTE and an ENGINE-A product. The two are
# not the same list and pretending they were is what would fabricate cells.
#
# So the binding below is the one fact this file declares, and `assert_registry_covered`
# makes it impossible to hold it wrong quietly: every live token in the registry
# must be claimed by a deck or explicitly named un-dispatchable WITH A REASON, and
# every token a deck claims must still be live. A new registry row therefore fails
# loud here instead of silently never being run.
DECK_EMITS: dict[str, tuple[str, ...]] = {
    "ts-lte": ("1D-LTE", "ENGINE-A", "ENGINE-A-3DNLTE"),
    "gerber-1d-lte": ("synth-1D-LTE-gerber",),
    "gerber-nlte": ("ENGINE-B-NLTE",),
    "gerber-mean3d-lte": ("synth-mean3D-LTE-gerber-stagger",),
    "gerber-mean3d": ("synth-mean3D-NLTE-gerber-stagger",),
    # RYA-1371 (Ryan 2026-11-18): OpenMULTI3D is a publication engine wherever it has a
    # model atom. Departures from pipeline.openmulti3d_nlte, through the same TS fit.
    "openmulti3d-1d-lte": ("synth-1D-LTE-openmulti3d",),
    "openmulti3d-nlte": ("synth-1D-NLTE-openmulti3d",),
}

#: RYA-1040 -- `gerber-mean3d` and `gerber-mean3d-lte` are a MANDATORY PAIR: the
#: NLTE effect is (<3D>-NLTE minus <3D>-LTE) on ONE atmosphere, because
#: differencing against 1D-LTE would report the 1D -> mean-3D ATMOSPHERE shift as
#: non-LTE physics (RYA-542). Selecting one of them alone is refused.
DECK_PAIRS: dict[str, str] = {"gerber-mean3d": "gerber-mean3d-lte",
                              "gerber-mean3d-lte": "gerber-mean3d",
                              # RYA-1371: same rule -- model 11 minus model 10, one atmosphere.
                              "openmulti3d-nlte": "openmulti3d-1d-lte",
                              "openmulti3d-1d-lte": "openmulti3d-nlte"}

# derive_band_products emits cited/grid 3D corrections from the LTE fit when
# available. They must survive orchestration/publication like its 1D correction.
NOT_DISPATCHABLE: dict[str, str] = {}


from pipeline.gerber_nlte import is_label as _gn_is_label  # noqa: E402  RYA-1371


def _registry_rows() -> list[dict]:
    with MODEL_REGISTRY.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def live_treatments() -> set[str]:
    """Every treatment token the model registry currently declares live.

    `status` is the registry's own gate: `in-dev` and `not-emitted` rows carry no
    stored token and must not become matrix cells.
    """
    return {r["stored_token"].strip() for r in _registry_rows()
            if r["status"].strip() == "live"
            and r["stored_token"].strip() not in ("", "-")}


def assert_registry_covered() -> None:
    """The deck binding and the model registry agree, or we stop.

    Loud both ways on purpose. An unclaimed live token is a treatment that would
    never be produced and never be missed; a claimed dead token is a deck that
    would be dispatched for a product nothing accepts.
    """
    live = live_treatments()
    claimed = {t for toks in DECK_EMITS.values() for t in toks}
    unclaimed = live - claimed - set(NOT_DISPATCHABLE)
    if unclaimed:
        raise MatrixError(
            f"model_registry.csv declares {sorted(unclaimed)} live, and no deck in "
            f"DECK_EMITS emits them and NOT_DISPATCHABLE does not name them. A live "
            f"treatment that no cell produces is a silent gap: bind it to a deck, or "
            f"name it un-dispatchable WITH THE REASON.")
    stale = claimed - live
    if stale:
        raise MatrixError(
            f"DECK_EMITS claims {sorted(stale)}, which model_registry.csv no longer "
            f"lists as live. Dispatching a deck for a retired treatment writes a "
            f"product with nowhere to land.")


def decks() -> tuple[str, ...]:
    """The engine axis, in a stable order. Checked against the registry first."""
    assert_registry_covered()
    return tuple(DECK_EMITS)


# ═════════════════════════════════════════════════════════════════════════════
# Adapters -- the two modules that must never be imported by name
# ═════════════════════════════════════════════════════════════════════════════

_ADAPTERS: dict = {}


def preflight():
    """RYA-1069's conductor, loaded BY PATH and never fatally.

    By path because `scripts/` holds ~90 modules whose names would shadow real
    packages on the next import anyone adds -- the reason RYA-1069 loads its own
    adapters the same way. Never fatally because `measure_band_ew` resolves the
    Kitt Peak atlas AT IMPORT and `SystemExit`s when it is absent: that is
    RYA-1064 friction #3, and inheriting it would stop an Alpha Cen matrix on
    unrelated SOLAR bytes.
    """
    if "preflight" not in _ADAPTERS:
        spec = importlib.util.spec_from_file_location(
            "_preflight_rya1222", ROOT / "scripts" / "preflight_readiness.py")
        mod = importlib.util.module_from_spec(spec)
        sys.modules["_preflight_rya1222"] = mod
        try:
            spec.loader.exec_module(mod)
            _ADAPTERS["preflight"], _ADAPTERS["preflight_why"] = mod, ""
        except BaseException as exc:            # SystemExit included, deliberately
            sys.modules.pop("_preflight_rya1222", None)
            _ADAPTERS["preflight"] = None
            _ADAPTERS["preflight_why"] = f"{type(exc).__name__}: {str(exc).splitlines()[0]}"
    return _ADAPTERS["preflight"]


def _publisher():
    """`scripts/publish_product.py` -- the SSOT for what a product's IDENTITY is.

    Imported rather than re-derived so this layer and the publisher cannot drift
    about which fields key a product (RYA-1127 added `line_set` to that key after
    two legs collided on it).
    """
    if "publisher" not in _ADAPTERS:
        spec = importlib.util.spec_from_file_location(
            "_publish_rya1222", ROOT / "scripts" / "publish_product.py")
        mod = importlib.util.module_from_spec(spec)
        sys.modules["_publish_rya1222"] = mod
        spec.loader.exec_module(mod)
        _ADAPTERS["publisher"] = mod
    return _ADAPTERS["publisher"]


# ═════════════════════════════════════════════════════════════════════════════
# The element and ion axes
# ═════════════════════════════════════════════════════════════════════════════

def canonical_elements() -> list[str]:
    """The targets, from `elements_master.json`. Never a literal here."""
    doc = json.loads(ELEMENTS_MASTER.read_text(encoding="utf-8"))
    return [e["symbol"] for e in doc["elements"]]


def validate_element(element: str) -> str:
    """The element, or a refusal naming the vocabulary.

    `elements_master.json` lists `Fe` and `Fe II` as separate targets because the
    linelist writes both as element='Fe' and tells them apart by the ion column.
    This layer takes the SYMBOL and expands the ion axis itself, so `Fe II` is
    accepted and read as (element=Fe, ion=II) rather than being refused for a
    spelling the master list itself uses.
    """
    raw = element.strip()
    known = canonical_elements()
    if raw in known:
        return raw
    raise MatrixError(
        f"{element!r} is not one of the {len(known)} canonical targets in "
        f"{ELEMENTS_MASTER.relative_to(ROOT)}. Add it there before running it; do not "
        f"fall through to a silent default. Known: {', '.join(known)}")


def split_symbol(element: str) -> tuple[str, str | None]:
    """`Fe II` -> ('Fe', 'II'); `Si` -> ('Si', None). The master list's own spelling."""
    parts = element.split()
    return (parts[0], parts[1]) if len(parts) == 2 else (parts[0], None)


_ION_ORDER = ("I", "II", "III", "IV", "V", "VI")


def graded_ions(element: str) -> list[str]:
    """Ions of this element the GRADED pool actually holds a line for.

    The ion axis is the pool's, not a guess: running Si III because the periodic
    table permits it would fabricate a cell that no line can ever fill. The tier
    vocabulary is imported from `gf_empirical` rather than re-enumerated -- a
    second copy of that set is how a pool definition drifts (RYA-945).
    """
    key = ("ions", element)
    if key not in _ADAPTERS:
        import pandas as pd
        from pipeline.gf_empirical import GRADED_TIERS
        df = pd.read_csv(CANONICAL_GF, low_memory=False,
                         usecols=["species", "gf_tier"])
        df = df[df.gf_tier.astype(str).isin(GRADED_TIERS)]
        sp = df.species.astype(str).str.split()
        hit = {i for e, i in zip(sp.str[0], sp.str[-1]) if e == element}
        _ADAPTERS[key] = [i for i in _ION_ORDER if i in hit]
    return _ADAPTERS[key]


# ═════════════════════════════════════════════════════════════════════════════
# The expander
# ═════════════════════════════════════════════════════════════════════════════

def holdings_for(star: str) -> list[dict]:
    """Every registered holding of this system. Refuses rather than guessing one."""
    with HOLDINGS_REGISTRY.open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    hits = [r for r in rows if r["system_id"] == star]
    if not hits:
        known = sorted({r["system_id"] for r in rows})
        raise MatrixError(
            f"no holdings for system {star!r} in {HOLDINGS_REGISTRY.name} -- refuse, do "
            f"not guess one. Registered systems: {', '.join(known)}")
    return hits


# ═════════════════════════════════════════════════════════════════════════════
# Ryan's governing process (RYA-1233 header, 2026-10-01): steps 1-8, and step 9's
# iron-first, come BEFORE any measurement. Each is read off the artifact that proves it.
# Steps 2-4 for a holding are what puts it on the matrix at all (`is_raw`,
# `unwired_holdings`) plus the continuum check per cell; 6-7 are per cell (band window).
# ═════════════════════════════════════════════════════════════════════════════

_EQUILIBRIUM_PARAMS = {"teff", "logg", "xi"}


def process_steps(star: str, symbol: str, ions: list[str] | None = None) -> list[dict]:
    """The element-level steps that must be complete before ANY cell of this element is
    measured: 1 star, 5 litscan, 8 stellar parameters, 9 iron first. One row per step:
    {step, name, ok, evidence}. Evidence names the artifact either way."""
    from config.constants import get_star_params
    rows: list[dict] = []
    try:
        params = get_star_params(star)
        rows.append({"step": 1, "name": "star selected", "ok": True,
                     "evidence": f"config/stars.yaml has {star!r}"})
    except KeyError as exc:
        params = None
        rows.append({"step": 1, "name": "star selected", "ok": False,
                     "evidence": f"config/stars.yaml: {exc}"})
    # Step 5 is per ION: a litscan names the ion it covers (Fe.yaml is Fe I and says Fe II
    # is tracked separately), so Fe II is not "done" because Fe I's literature is.
    lit = LITSCAN_DIR / f"{symbol}.yaml"
    try:
        lit_name = str(lit.relative_to(ROOT))
    except ValueError:
        lit_name = str(lit)
    lit_ions: list[str] = []
    if lit.exists():
        try:
            import yaml
            _doc = yaml.safe_load(lit.read_text(encoding="utf-8")) or {}
            # `ions` when one literature value covers several ions (Si: Si I + Si II
            # determined jointly); otherwise the single `ion`.
            lit_ions = [str(i).strip() for i in (_doc.get("ions") or [_doc.get("ion", "I")])]
        except Exception as exc:                               # noqa: BLE001
            print(f"WARNING: {lit_name} unreadable ({type(exc).__name__}: {exc})",
                  file=sys.stderr)
    lit_ion = "/".join(lit_ions) if lit_ions else None
    for ion in (ions or ["I"]):
        ok = ion in lit_ions
        rows.append({"step": 5, "name": f"literature (litscan) {symbol} {ion}", "ok": ok,
                     "ion": ion,
                     "evidence": (lit_name if ok else
                                  f"{lit_name} covers {symbol} {lit_ion}, not {symbol} {ion}"
                                  if lit_ion else
                                  f"no {lit_name} -- the literature on this element for "
                                  f"this star has not been gathered")})
    if params is not None:
        unsolved = sorted(set(params.get("solve", [])) & _EQUILIBRIUM_PARAMS)
        rows.append({"step": 8, "name": "stellar parameters", "ok": not unsolved,
                     "evidence": ("pinned in config/stars.yaml" if not unsolved else
                                  f"{unsolved} must be SOLVED for {star}; no solved-"
                                  f"parameter artifact exists")})
    # RYA-1233: steps 6-8 ARE `run_pipeline --prepare`. Measuring before it was READY is what
    # made Si loop (lines culled after measuring, gf adopted after measuring); the run now
    # refuses to measure an element whose prepare report is missing or not READY.
    prep = PREPARE_DIR / f"{star}_{symbol}.json"
    try:
        _p = json.loads(prep.read_text()) if prep.exists() else None
    except Exception:                                          # noqa: BLE001
        _p = None
    blocking = ", ".join(f"{k} {v}" for k, v in ((_p or {}).get("blocking") or {}).items() if v)
    try:
        pname = str(prep.relative_to(ROOT))
    except ValueError:                       # a redirected report dir (tests, scratch)
        pname = str(prep)
    rows.append({"step": 7, "name": "lines prepared (--prepare READY)",
                 "ok": bool(_p and _p.get("ready")),
                 "evidence": (f"{pname} READY" if _p and _p.get("ready") else
                              f"{pname} NOT READY -- {blocking}" if _p else
                              f"no {pname} -- run `run_pipeline.py --star {star} "
                              f"--element {symbol} --prepare` and review it before measuring")})
    if symbol not in FE_FIRST:
        try:
            fe = sum(len(load_feed(star, s).get("products", [])) for s in FE_FIRST)
        except Exception as exc:                               # noqa: BLE001
            fe, why = 0, f"{type(exc).__name__}: {exc}"
        else:
            why = ""
        rows.append({"step": 9, "name": "iron first", "ok": fe > 0,
                     "evidence": (f"{fe} published {'/'.join(FE_FIRST)} product(s) for "
                                  f"{star}" if fe else
                                  f"no published Fe product for {star} -- Fe sets [Fe/H] "
                                  f"for every other element {why}").strip()})
    return rows


def _canonical_species(symbol: str, ion: str):
    key = ("canon", symbol, ion)
    if key not in _ADAPTERS:
        import pandas as pd
        from pipeline.gf_grades import is_gf_graded
        from pipeline import problem_children as _pc
        df = pd.read_csv(CANONICAL_GF, low_memory=False,
                         usecols=["species", "wavelength_air_A", "gf_tier", "gf_sigma_dex",
                                  "nist_grade"])
        df = df[df.species.astype(str) == f"{symbol} {ion}"]
        # A line the registry EXCLUDES (exclude + active) is not a graded line for this
        # star: derive drops it from every aggregate, so counting it here dispatched cells
        # derive then refused (Si 4102.9 made IAG Reiners 4047-5001 A look runnable).
        _t = _pc.line_dispositions()
        _culled = df.wavelength_air_A.astype(float).map(
            lambda w: _pc.aggregate_action(_pc.disposition_for_line(symbol, ion, w, table=_t))
            == "exclude").values
        # The SAME definitions derive_band_products' selectors use, pool by pool:
        #   reference -- LAB-tier lines (`gf_tier` contains "LAB");
        #   codex / deep -- gf-graded = ANY published gf uncertainty (RYA-1233, Ryan's
        #     ruling; pipeline.gf_grades.is_gf_graded): lab gf, a stored gf sigma, NIST A-C.
        _ADAPTERS[key] = (df.wavelength_air_A.astype(float).values,
                          {"reference": df.gf_tier.astype(str).str.contains("LAB", na=False).values
                                        & ~_culled,
                           "graded": is_gf_graded(df).values & ~_culled})
    return _ADAPTERS[key]


def _openmulti3d_hold(d: RunDescriptor) -> str:
    """RYA-1371: '' when an OpenMULTI3D deck exists for the element and the star is the Sun.
    The deck is solved on the solar MARCS node only (openmulti3d_nlte.for_node refuses any
    other star), so a non-solar cell is held here rather than failing inside derive."""
    try:
        from pipeline import openmulti3d_nlte as omn
    except Exception as exc:
        return f"ENGINE: {d.engine_deck} adapter unavailable ({type(exc).__name__})"
    if d.element not in omn.DECKS:
        return (f"ENGINE: no OpenMULTI3D deck for {d.element} (decks exist for "
                f"{', '.join(sorted({k.split('@')[0] for k in omn.DECKS}))}); RYA-1371 adds "
                f"one per Keeper atom")
    if str(getattr(d, "star", "sun")).lower() not in ("sun", "solar"):
        return (f"ENGINE: the OpenMULTI3D deck is solved on the solar MARCS node only; "
                f"{d.star} needs its own solve")
    if d.method == "profile-fit":
        # derive refuses it (RYA-1371), so a planned cell could only FAIL (RYA-730)
        return (f"ENGINE: {d.engine_deck} is wired on the synthesis route only; the same lines "
                f"are fitted by this band's SYNTH cells")
    if d.engine_deck == "openmulti3d-nlte":
        from pipeline.gerber_nlte import atom_ion_reach
        from pipeline.species import parse_ion

        atom = omn.DECKS[d.element]["atom"]
        reach = atom_ion_reach(atom)
        if reach and not reach.get(parse_ion(d.ion), False):
            return f"ENGINE: {atom} has no bound-bound transitions for {d.element} {d.ion}"
    return ""


def _deck_hold(d: RunDescriptor) -> str:
    """'' when the cell's deck exists for its element. The Gerber 2023 decks are per element
    (pipeline.gerber_nlte.DECKS: Fe, Al, ...); without this a Si gerber cell resolved fine,
    failed inside derive, and the coverage table counted it as owed work."""
    if d.engine_deck.startswith("openmulti3d-"):
        return _openmulti3d_hold(d)
    if not d.engine_deck.startswith("gerber-"):
        return ""
    try:
        from pipeline.gerber_nlte import DECKS
    except Exception as exc:                       # the adapter cannot load here
        return f"ENGINE: {d.engine_deck} adapter unavailable ({type(exc).__name__})"
    key = d.element + ("@mean3D" if "mean3d" in d.engine_deck else "")
    if key not in DECKS:
        have = sorted({k.split("@")[0] for k in DECKS if ("@mean3D" in k) == ("mean3d" in d.engine_deck)})
        from pipeline.gerber_nlte import staged_unregistered
        if ("<3D>" if "mean3d" in d.engine_deck else "1D") in staged_unregistered(d.element):
            return (f"ENGINE: {d.element} Gerber deck is STAGED on this host but NOT REGISTERED in "
                    f"gerber_nlte.DECKS: a wiring gap, not a physical limit (see prepare check G)")
        return (f"ENGINE: no Gerber {'mean-3D ' if 'mean3d' in d.engine_deck else ''}deck for "
                f"{d.element} (decks exist for {', '.join(have)})")
    if d.engine_deck in ('gerber-nlte', 'gerber-mean3d'):
        from pipeline.gerber_nlte import nlte_ion_capability
        capable, reason = nlte_ion_capability(key, d.ion)
        if capable is False:
            return f'ENGINE: {reason}'
    return ""


_LABEL_COUNTS: dict = {}


def _nlte_label_hold(d: RunDescriptor) -> str:
    """'' unless an in-transfer NLTE cell's band list labels NOT ONE line of its species in
    its window (RYA-1251).

    bsyn applies departures per labelled line, so such a cell can only fail inside derive
    (`gerber_nlte.assert_linelist_supports_nlte`) -- 11 Mg IR/H cells FAILED that way in
    RYA-1250. Known before dispatch, it is a HOLD with its reason, not a failure. The
    VALD-built band lists are written unlabelled by design; labels arrive in the list's
    `nlte_labels.tsv` sidecar (RYA-1250 fix), which this counts too, so the hold clears by
    itself once a sidecar labels the species. The iSpec GES list is left to derive's own
    per-window/per-pool guard (it labels most species, partially).
    """
    if d.engine_deck not in ("gerber-nlte", "gerber-mean3d", "openmulti3d-nlte"):
        return ""
    try:
        import pandas as pd
        from config import synth_bands as sb
        from pipeline.species import parse_ion
        mid = 0.5 * (d.lo_A + d.hi_A)
        _gap = sb.gap_band_for(d.element, d.lo_A, d.hi_A)
        band = sb.GAP_BANDS[_gap] if _gap else next(
            (b for b in sb.SYNTH_BANDS.values() if b.lo_A <= mid <= b.hi_A), None)
        if band is None or band.linelist_spec == sb.ISPEC_GES_V6:
            return ""
        path = band.linelist
        species = f"{d.element} {parse_ion(d.ion)}"
        key = (str(path), species, d.lo_A, d.hi_A)
        if key not in _LABEL_COUNTS:
            n_lines = n_lab = 0
            # RYA-730: the element's overlay rows are synthesised with the band list, so they
            # count here too. The three Mn II K-band lines exist only there: read as "0 lines",
            # the cell was dispatched and FAILED inside derive.
            from pipeline.element_overlay import overlay_for
            overlay = overlay_for(path)
            in_list = (lambda t: _gn_is_label(t.nlte_label_low)
                       & _gn_is_label(t.nlte_label_up))
            in_sidecar = (lambda t: t["nlte"].astype(str) == "T")
            for f, labelled in ((path, in_list), (path.parent / "nlte_labels.tsv", in_sidecar),
                                (overlay, in_list),
                                (overlay.parent / "nlte_labels.tsv", in_sidecar)):
                if not f.exists():
                    continue
                t = pd.read_csv(f, sep="\t", low_memory=False)
                t = t[(t.element.astype(str).str.strip() == species)
                      & (t.wave_A.astype(float) >= d.lo_A) & (t.wave_A.astype(float) <= d.hi_A)]
                if f in (path, overlay):
                    n_lines += len(t)
                try:
                    n_lab += int(labelled(t).sum())
                except (AttributeError, KeyError):
                    pass
            _LABEL_COUNTS[key] = (n_lines, n_lab)
        n_lines, n_lab = _LABEL_COUNTS[key]
    except Exception:                                          # noqa: BLE001
        return ""          # cannot tell here: derive's own guard still refuses at run time
    if n_lines and not n_lab:
        return (f"ENGINE: {d.engine_deck} needs NLTE level labels, and none of the {n_lines} "
                f"{d.element} {d.ion} lines in {d.lo_A:g}-{d.hi_A:g} A of "
                f"{Path(path).parent.name} carries one (VALD-built lists are written "
                f"unlabelled; labels come from that list's nlte_labels.tsv sidecar). The "
                f"1D-LTE cells measure these lines.")
    return ""


def deck_host_ready(d: RunDescriptor) -> str:
    """'' when THIS host holds the deck's data; else NOT_READY's reason. The Gerber decks'
    model atom + aux tables are Sirius-only: on the Mac every gerber cell used to FAIL inside
    derive (RYA-1233 Al, 68 cells). Owed work on another host is NOT_READY, never FAILED."""
    if d.engine_deck.startswith("openmulti3d-"):
        # RYA-1371: a built deck is enough; otherwise the atom + the pinned engine build it.
        try:
            from pipeline import openmulti3d_nlte as omn
            if d.element not in omn.DECKS:
                return ""                      # _deck_hold names it
            if (omn.deck_dir(d.element) / "deck.json").exists():
                return ""
            atom = Path(omn.deck_spec(d.element)["atom_path"])
            if not atom.exists():
                return (f"ENGINE: {d.engine_deck} needs the Keeper atom {atom.name} in "
                        f"engines.openmulti3d_atoms ({atom.parent}) on this host")
            omn.engine()
        except Exception as exc:               # noqa: BLE001
            return f"ENGINE: {d.engine_deck} cannot build its deck on this host ({exc})"
        return ""
    if not d.engine_deck.startswith("gerber-"):
        return ""
    try:
        from pipeline.gerber_nlte import DECKS, GT
    except Exception as exc:
        return f"ENGINE: {d.engine_deck} adapter unavailable here ({type(exc).__name__})"
    key = d.element + ("@mean3D" if "mean3d" in d.engine_deck else "")
    deck = DECKS.get(key) or {}
    missing = [f for f in (deck.get("aux"), deck.get("atom")) if f and not os.path.exists(f"{GT}/{f}")]
    return (f"ENGINE: {d.engine_deck} deck data is Sirius-only and absent on this host "
            f"({', '.join(missing)} under {GT}) -- run this cell on Sirius") if missing else ""


def preparation_hold_for_cell(report: dict, d: RunDescriptor) -> str:
    """Scope a reviewed, structured preparation report to the affected cell.

    Legacy/malformed reports remain fail-closed. A missing IR transition must not
    stop an independently prepared optical cell, or a different ion.
    """
    if report.get('ready'):
        return ''
    if not report.get('scoped_readiness'):
        return 'PROCESS step 7: preparation is not READY'
    required = {'nlte_missing', 'adopt', 'cull_candidates', 'missing_lines', 'holdings', 'literature'}
    if not required <= report.keys():
        return 'PROCESS step 7: incomplete preparation report'
    known = {'nlte_missing', 'adopt', 'cull_candidates', 'missing_solar_literature_lines',
             'holdings_frame', 'literature', 'literature_sweep'}
    if any(v for k, v in report.get('blocking', {}).items() if k not in known):
        return 'PROCESS step 7: unknown preparation blocker'
    lit = report['literature']
    if not lit.get('litscan') or lit.get('missing_bib_keys'):
        return 'PROCESS step 5: unresolved literature'
    # RYA-728: scoped to this ion x band. A report written before this check has no key: its own
    # `ready` already answered above, and a not-ready one is judged on the rest of this function.
    for owed in (report.get('literature_sweep') or {}).get('owed', []):
        if owed['ion'] == d.ion and owed['band'] == d.band:
            return (f"PROCESS step 5: literature sweep owed for {d.element} {d.ion} {d.band} "
                    f"({owed['why']})")
    def relevant(row):
        return (row.get('species') == f'{d.element} {d.ion}'
                and d.lo_A <= float(row['wavelength_A']) <= d.hi_A)
    # Missing cited 3D-NLTE rows are reported per line, but do not suppress the
    # initial reference/LTE measurement.  The product records the NLTE value as
    # unavailable until the Bergemann/Amarsi grid is extended.  Preparation
    # already keeps this category out of `blocking`; repeating it here would
    # reintroduce the stale hard gate at dispatch time.
    # RYA-1251: cull candidates are measured and reported, never a hold (Ryan 2026-10-24)
    for kind in ('adopt', 'missing_lines'):
        if kind in _RULE_PLAN_ASSUMED:
            continue        # a dry run's forecast: `run(prepare_first=True)` applies it first
        rows = report[kind]
        if kind == 'missing_lines':
            # An Asplund line whose gf uncertainty is unresolved is still a
            # declared measurement line.  It belongs in the abundance/3D-NLTE
            # derivation and becomes an uncertainty/publication hold later.
            rows = [r for r in rows
                    if 'no resolved gf uncertainty' not in str(r.get('add_refused', '')).lower()]
        if any(relevant(r) for r in rows):
            return f'PROCESS step 7: {kind} in this species/window'
    if any(not r.get('ok', False) and r.get('holding') == d.holding for r in report['holdings']):
        return 'PROCESS step 4: holding frame unresolved'
    return ''


#: Plan kinds a DRY run treats as applied (RYA-1251): the real run applies them by rule
#: before it dispatches, so holding on them would forecast work that will not be held.
_RULE_PLAN_ASSUMED: set = set()


#: Ryan 2026-11-02/03: no NEW Deep product; an existing one is corrected, never created.
DEEP_POLICY = "Deep dropped (Ryan 2026-11-03): no new Deep product; existing ones are only corrected"


def deep_policy_hold(d: RunDescriptor) -> str:
    """DEEP_POLICY for a Deep cell of an element with no live Deep product, else ''. The planner
    ran these cells for every new element and left them UNPUBLISHED (Ni: 35) (RYA-730)."""
    if d.pool != "deep":
        return ""
    live = ROOT / "data" / "products" / d.star / f"{d.element}.json"
    if live.exists() and "DEEPGRADED" in live.read_text(encoding="utf-8"):
        return ""
    return DEEP_POLICY


def cell_process_hold(d: RunDescriptor) -> str:
    """'' when steps 4 (continuum), 6 (lines secured) and 7 (graded lines) are complete
    for this cell's holding and window; otherwise the reason, naming the step."""
    prep = PREPARE_DIR / f"{d.star}_{d.element}.json"
    if prep.exists():
        report = json.loads(prep.read_text())
        hold = preparation_hold_for_cell(report, d)
        if hold:
            return hold
        if d.method != 'synthesis' and any(
                r['species'] == f'{d.element} {d.ion}' and d.lo_A <= r['wavelength_A'] <= d.hi_A
                for r in report.get('route_requirements', [])):
            return 'PROCESS step 7: registered lines require synthesis'
    deck_hold = _deck_hold(d) or _nlte_label_hold(d)
    if deck_hold:
        return deck_hold
    p = preflight()
    spec = p.holding_spec(d.holding) if p is not None else None
    if spec is not None and not spec.pre_normalised:
        return (f"PROCESS step 4 (continuum): {d.holding} ships no continuum-normalised "
                f"product; the per-band continuum is prepared once, before measurement")
    if d.pool and d.pool.startswith(SET_POOL_PREFIX):
        name = d.pool[len(SET_POOL_PREFIX):]
        rows = [r for r in line_sets_for(d.element, d.ion, d.star) if r['set_name'] == name]
        # The declared reference selection is sufficient to derive cited model
        # corrections.  gf grading is evaluated later by the uncertainty budget;
        # using the graded/cull file here incorrectly prevents 3D-NLTE artifacts
        # from being emitted for a valid literature line set.
        if not any(d.lo_A <= w <= d.hi_A
                   for r in rows for w in r.get('coverage_waves', r['waves'])):
            return f'PROCESS step 6: published set {name} has no declared line in this window'
        return ""
    w, masks = _canonical_species(d.element, d.ion)
    graded = masks["reference" if d.pool == "reference" else "graded"]
    inwin = (w >= d.lo_A) & (w <= d.hi_A)
    if not inwin.any():
        return (f"PROCESS step 6 (lines secured): canonical_gf.csv holds no "
                f"{d.element} {d.ion} line in {d.lo_A:g}-{d.hi_A:g} A")
    # RYA-734: a NIST-adopted gf must be the TOTAL of the NIST components it stands for
    # (RYA-1268 kept the first J component of an unresolved pair). Fix canonical_gf, then run.
    from pipeline.nist_jcomponents import defects_in_window
    _jd = defects_in_window(d.element, d.ion, d.lo_A, d.hi_A)
    if _jd:
        return (f"PROCESS step 6 (lines secured): {len(_jd)} NIST-adopted {d.element} {d.ion} "
                f"canonical gf in {d.lo_A:g}-{d.hi_A:g} A hold one J component, not the NIST "
                f"total (" + ", ".join(f"{x['wave_A']:.3f}: {x['canonical']:+.3f} -> "
                                       f"{x['nist_total']:+.3f}" for x in _jd[:4])
                + "); correct canonical_gf.csv (RYA-734)")
    if not (inwin & graded).any():
        return (f"PROCESS step 7 (graded lines): none of the {int(inwin.sum())} "
                f"{d.element} {d.ion} lines in {d.lo_A:g}-{d.hi_A:g} A carries a "
                f"{'LAB-tier gf' if d.pool == 'reference' else 'published gf uncertainty'}, "
                f"so no {d.pool or 'graded'} pool exists here")
    return ""


#: derive_band_products' own refusals of an empty / too-small pool, all raised before any
#: synthesis runs. Matched on its message text so nothing is re-decided here.
EMPTY_POOL_MARKERS = (
    "pool that is not graded",
    "no graded line in this band sits above the EW depth gate",
    "a pool of fewer than 2 lines",
    "has no line in",
    "no requested line matched the synthesis list",
    "Where the population is mostly saturated the deep pool IS this band's graded pool",
    "Refusing to emit a 'graded' product with no graded line in it",
)
# RYA-728: derive refuses an NLTE product when NOT ONE pooled line carries an NLTE label (it
# would be LTE under an NLTE name, RYA-764/RYA-1050). Same fact as _nlte_label_hold, reached
# inside derive for the iSpec GES list, which that pre-dispatch check leaves to derive: a HOLD
# with its reason, not a failure (8 Cr cells FAILED this way in the RYA-728 run).
NLTE_UNLABELLED_POOL_MARKERS = (
    "pooled lines carries an NLTE label",
)


def is_raw(h: dict) -> bool:
    """A ground-based holding with no telluric correction applied. NEVER dispatched.

    RYA-1233, Ryan 2026-10-01/02: every band of every ground-based holding is telluric-
    corrected, and raw spectra are not used any more -- the corrected holding IS the
    data. "Ground-based" is the instrument catalogue's own answer: only a light path with
    no atmosphere in it (`telluric_basis=not_applicable`, e.g. a space telescope) is
    exempt. Read off the registry's `telluric_applied` column, the same field the
    resolver and RYA-1069 read.
    """
    from pipeline import telluric_policy
    if str(h.get("telluric_applied", "")).strip() == "applied":
        return False
    return telluric_policy.basis(h["instrument_id"]) != "not_applicable"


def raw_holdings(star: str) -> list[str]:
    """The star's raw ground-based holdings, which the matrix excludes (named in the report)."""
    return sorted(h["holding_id"] for h in holdings_for(star) if is_raw(h))


#: RYA-1310 (Ryan 2026-10-28): (instrument, band) pairs the matrix never builds. IAG is the
#: near-IR arm; VIS is served by HARPS and Kitt Peak, and the IAG VIS products were not
#: trusted ("I don't trust the VIS IAG at all"). Its red-optical and NIR cells are kept.
EXCLUDED_HOLDING_BANDS = {
    ("iag_fts_solar_atlas", "VIS"): "IAG is the near-IR arm; VIS is HARPS + Kitt Peak "
                                    "(Ryan 2026-10-28, RYA-1310)",
    ("iag_fts_solar_atlas", "violet"): "3780-4200 A lies inside VIS, where IAG is not used "
                                       "(Ryan 2026-10-28, RYA-1310)",
}


def excluded_holding_bands(star: str) -> list[dict]:
    """The star's (holding, band) cells excluded by EXCLUDED_HOLDING_BANDS, named in the report."""
    from config.synth_bands import GAP_BANDS
    return [{"holding": h["holding_id"], "band": band, "reason": why}
            for h in holdings_for(star)
            for (inst, band), why in sorted(EXCLUDED_HOLDING_BANDS.items())
            if h["instrument_id"] == inst and not is_raw(h)
            and band not in GAP_BANDS]          # violet lies inside VIS, which is named already


def unwired_holdings(star: str) -> list[str]:
    """Holdings with NO wired spectrum reader -- e.g. a published line table such as
    `elgueta2026_vizier`. RYA-1233: they own no cell (nothing can be measured from them)
    and are named in the report's `excluded_unwired_holdings` instead of filling it with
    BLOCKED rows. Only answered when the harness itself imported: if it did not, EVERY
    holding would look unwired, so the exclusion is skipped and the resolver blocks each
    cell with the real reason instead.
    """
    p = preflight()
    if p is None or p.harness() is None:
        return []
    return sorted(h["holding_id"] for h in holdings_for(star)
                  if not is_raw(h) and p.holding_spec(h["holding_id"]) is None)


def _bands_for(instrument: str) -> list[tuple[str, float, float]]:
    """(band, lo_A, hi_A) overlaps, from RYA-1069's own function.

    Deliberately NOT re-derived: the matrix and the preflight verdict must be
    keyed on the same (holding, band) pairs, or a NOT_READY row would be looked
    up for a cell that does not exist and every cell would read ready by default.
    """
    p = preflight()
    if p is None:
        raise MatrixError(
            f"the RYA-1069 conductor could not be imported "
            f"({_ADAPTERS.get('preflight_why')}), so the band axis has no source. "
            f"Refusing to substitute one.")
    return p.bands_for(instrument)


def _replaced_bands(symbol: str) -> set[str]:
    from config.synth_bands import replaced_bands
    return replaced_bands(symbol)


def _gap_bands_for(instrument: str, symbol: str) -> list[tuple[str, float, float]]:
    """RYA-730: the element's gap bands this instrument reaches, as `bands_for` does for the
    global ones. Empty for every element config/synth_bands.yaml does not name."""
    from config.synth_bands import GAP_BANDS, bands_for_element
    p = preflight()
    lo_i, hi_i = p._instrument_span_A(instrument)
    return [(n, max(b.lo_A, lo_i), min(b.hi_A, hi_i)) for n, b in bands_for_element(symbol).items()
            if n in GAP_BANDS and min(b.hi_A, hi_i) > max(b.lo_A, lo_i)]


def _clip_to_holding(spec, lo: float, hi: float) -> tuple[float, float]:
    """Narrow the band window to what this HOLDING can serve. Empty means no cell.

    🔴 THIS IS WHY THE MATRIX IS CLIPPED AND NOT FILTERED. `HoldingSpec.covers()`
    demands TOTAL coverage -- a window half inside the product is a truncated
    window and serving it quietly would be worse than refusing. Asking it about
    the whole band therefore DELETED the single most productive holding in the
    repo: `bands_for('harps')` returns VIS as 3780-6910 A from the instrument
    catalogue, `solar_harps` declares its span as 3782.6-6910.0, and 2.4 A of
    disagreement at the blue edge made `covers()` false. Every published HARPS
    VIS product -- the Fe anchor among them -- sat in a cell the expander had
    silently dropped, which is precisely the silent gap this ticket exists to
    close (RYA-1187).

    The instrument axis already works this way: RYA-1069's `bands_for` returns
    the OVERLAP of the band and the instrument's reach rather than testing for
    containment. This applies the same rule one level down, so a cell's window is
    band edges INTERSECT instrument reach INTERSECT holding span. A holding that
    inventories its own coverage (`span_A is None` -- the Kitt Peak segment list,
    the CRIRES+ IDP comb) is left alone: it has no declared span to clip to, and
    the resolver still asks it `covers()` before anything runs.
    """
    if spec is None or getattr(spec, "span_A", None) is None:
        return lo, hi
    return max(lo, spec.span_A[0]), min(hi, spec.span_A[1])


def expand(star: str, element: str, *, ions: list[str] | None = None,
           bands: list[str] | None = None, instruments: list[str] | None = None,
           engines: list[str] | None = None,
           methods: list[str] | None = None,
           pools: list[str] | None = None) -> list[RunDescriptor]:
    """Every applicable (band x holding x ion x deck) cell, in a stable sorted order.

    A cell is omitted ONLY where the wired `HoldingSpec` positively declares a
    span that does not contain the band. That is a declaration, not an absence,
    and the resolver would reach the same verdict -- omitting it here keeps the
    report about cells that could conceivably run. Everything else is kept and
    documented, including a holding with no HoldingSpec at all: "registered and
    unreachable" is the RYA-904 shape and it must not read as "no data".
    """
    element = validate_element(element)
    symbol, pinned_ion = split_symbol(element)

    # RYA-731: an ion with no graded line but an adopted Theoretical Codex set (Ni II on
    # Clear+2026 gf) is measured on that set ONLY -- it gets no lab-pool cell.
    tc_only = [i for i in theoretical_codex_ions(symbol, star) if i not in graded_ions(symbol)]
    want_ions = [pinned_ion] if pinned_ion else (ions or graded_ions(symbol) + tc_only)
    if not want_ions:
        raise MatrixError(
            f"the graded pool in {CANONICAL_GF.name} holds no line of {symbol!r} at any "
            f"ion, so there is no cell to build. This is a POOL finding, not a run "
            f"failure -- grade some lines first (RYA-945).")

    want_decks = list(engines) if engines else list(decks())
    unknown = [d for d in want_decks if d not in DECK_EMITS]
    if unknown:
        raise MatrixError(
            f"unknown engine deck(s) {unknown}; the axis is {sorted(DECK_EMITS)} "
            f"(bound to model_registry.csv by DECK_EMITS).")
    missing_pair = [d for d in want_decks
                    if d in DECK_PAIRS and DECK_PAIRS[d] not in want_decks]
    if missing_pair:
        raise MatrixError(
            f"{missing_pair} selected without its comparand "
            f"{[DECK_PAIRS[d] for d in missing_pair]}. RYA-1040/542: the <3D> decks are a "
            f"MANDATORY PAIR -- the NLTE effect is (<3D>-NLTE minus <3D>-LTE) on ONE "
            f"atmosphere, and differencing the survivor against 1D-LTE would report the "
            f"1D -> mean-3D ATMOSPHERE shift as non-LTE physics.")

    p = preflight()
    unwired = set(unwired_holdings(star))
    out: list[RunDescriptor] = []
    for h in holdings_for(star):
        if is_raw(h):
            continue        # never dispatched; listed in the report's `excluded_raw_holdings`
        if h["holding_id"] in unwired:
            continue        # no reader; listed in the report's `excluded_unwired_holdings`
        inst, hid = h["instrument_id"], h["holding_id"]
        if instruments and inst not in instruments and hid not in instruments:
            continue
        spec = p.holding_spec(hid) if p is not None else None
        for band, lo, hi in _bands_for(inst) + _gap_bands_for(inst, symbol):
            if band in _replaced_bands(symbol):     # RYA-730: Mn's J band stands for J-edge
                continue
            if bands and band not in bands:
                continue
            if (inst, band) in EXCLUDED_HOLDING_BANDS:
                continue                      # listed in the report's `excluded_holding_bands`
            lo, hi = _clip_to_holding(spec, lo, hi)
            if hi <= lo:
                continue                      # declared out of span -- rule 2's one exit
            # RYA-1233: every route the band permits is its own cell (and its own
            # product: `route` PROFILEFIT vs SYNTH). A band with no dispatchable method
            # still gets ONE cell, with the policy's choice left to the resolver, so it
            # is BLOCKED with the reason rather than dropped.
            permitted = permitted_methods(lo, hi, symbol)
            want_m = [m for m in permitted if not methods or m in methods]
            if permitted and not want_m:
                continue                      # filtered out by the caller's --route
            want_m = want_m or [None]
            for ion in want_ions:
                for deck in want_decks:
                    # RYA-1233 (step 7): the published reference sets with a line in
                    # this window -- Asplund's in VIS, Elgueta's / Bergemann's in the IR.
                    sets_here = [SET_POOL_PREFIX + r["set_name"]
                                 for r in line_sets_for(symbol, ion, star)
                                 if any(lo <= w <= hi for w in r.get("coverage_waves", r["waves"]))]
                    for m in want_m:
                        # RYA-1233 (process step 7): every cell measures a GRADED pool,
                        # one cell per pool this route can measure.
                        lab_pools = [k for k, v in POOLS.items()
                                     if (m is None or m in v["methods"])
                                     and ion not in tc_only]
                        set_pools = sets_here if m in (None, "synthesis") else []
                        # RYA-470 (Ryan 2026-11-18): in the IR, a species with a hyperfine
                        # multiplet in the window ALSO gets the free-continuum special case,
                        # as a second cell beside the standard one -- never instead of it.
                        from pipeline import band_policy, free_continuum as _fc
                        conts = [None]
                        if m == "synthesis" and _fc.applies(
                                symbol, ion, band_policy.resolve_window(symbol, lo, hi).name, lo, hi):
                            conts.append(_fc.FREE)
                        for pool in [p for p in set_pools + lab_pools
                                     if not pools or p in pools
                                     or (p.startswith(SET_POOL_PREFIX) and "set" in pools)]:
                            for cont in conts:
                                out.append(RunDescriptor(
                                    element=symbol, ion=ion, instrument=inst, holding=hid,
                                    lo_A=lo, hi_A=hi, engine_deck=deck, method=m, pool=pool,
                                    star=star, continuum=cont))
    out.sort(key=lambda d: (d.lo_A, d.instrument, d.holding, d.ion, d.engine_deck,
                            d.method or "", d.pool or "", d.continuum or ""))
    return out


# ═════════════════════════════════════════════════════════════════════════════
# The idempotency key
# ═════════════════════════════════════════════════════════════════════════════

_HASH_CACHE: dict = {}


def _file_fingerprint(path: Path) -> str:
    """sha256 of the file's bytes, or a NAMED absence. Never silently nothing.

    Content, not mtime: a re-checkout or a `touch` moves the mtime without moving
    the input, and re-running the whole matrix for that is precisely the waste
    this ticket exists to end. Memoised on (path, mtime, size) so a 24 MB pool
    file is read once per run rather than once per cell.
    """
    try:
        st = path.stat()
    except OSError as exc:
        return f"ABSENT:{type(exc).__name__}"
    key = (str(path), st.st_mtime_ns, st.st_size)
    if key not in _HASH_CACHE:
        h = hashlib.sha256()
        with path.open("rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 20), b""):
                h.update(chunk)
        _HASH_CACHE[key] = h.hexdigest()
    return _HASH_CACHE[key]


#: Lines this far outside a cell's window still reach its synthesis (the widest fit window,
#: K band, is 2.58 A; a strong line's wings reach further).
GF_SCOPE_PAD_A = 10.0


def synthesis_lists_for(lo: float, hi: float, element: str | None = None) -> list[Path]:
    """The repo's own band synthesis lists overlapping [lo, hi] (the GES list below 9200 A is
    iSpec's, outside the repo, and is fingerprinted by the engine install)."""
    from config.synth_bands import GAP_BANDS, gap_band_for
    gap = gap_band_for(element, lo, hi)
    if gap is not None:                      # RYA-730: a gap cell reads its own list only
        return [GAP_BANDS[gap].linelist]
    out = []
    for f in sorted((ROOT / "data" / "linelists").glob("ispec_*/atomic_lines.tsv")):
        m = re.search(r"_(\d+)_(\d+)$", f.parent.name)
        if m and float(m.group(1)) <= hi and float(m.group(2)) >= lo:
            out.append(f)
    return out


def _rows_fingerprint(path: Path, col: str, lo: float, hi: float, *, sep: str = ",",
                      for_element: str | None = None, overlay_element: str | None = None) -> str:
    """sha256 of the rows of a table whose `col` lies in [lo, hi] (sorted, so row order and
    rows elsewhere in the file do not move it). Memoised on the file's identity.

    `overlay_element` (RYA-734): canonical rows of lines ANOTHER element added to its own
    element overlay (adjudication_status OVERLAY_STATUS*) are never synthesised outside that
    element's fit, so they do not count in this element's identity.

    `for_element` (RYA-728): rows another element added under the clash guard
    (`published_line_add.read_scoped_additions`) do not count in this element's identity."""
    try:
        st = path.stat()
    except OSError as exc:
        return f"ABSENT:{type(exc).__name__}"
    key = (str(path), st.st_mtime_ns, st.st_size, col, lo, hi, for_element, overlay_element)
    if key not in _HASH_CACHE:
        import pandas as pd
        tkey = (str(path), st.st_mtime_ns, st.st_size)
        if tkey not in _TABLE_CACHE:
            _TABLE_CACHE.clear()
            _TABLE_CACHE[tkey] = pd.read_csv(path, sep=sep, dtype=str, keep_default_na=False)
        d = _TABLE_CACHE[tkey]
        w = pd.to_numeric(d[col], errors="coerce")
        sub = d[(w >= lo) & (w <= hi)]
        if overlay_element is not None and "adjudication_status" in sub:
            from pipeline.element_overlay import OVERLAY_STATUS
            other = (sub.adjudication_status.str.startswith(OVERLAY_STATUS)
                     & (sub.species.str.split().str[0] != overlay_element))
            sub = sub[~other]
        if for_element is not None:
            from pipeline.published_line_add import read_scoped_additions
            scoped = read_scoped_additions(path)
            scoped = scoped[scoped.element != for_element]
            if len(scoped):
                other = set(zip(scoped.ion_element, scoped.wave_A.astype(float).round(4)))
                keep = [(e, round(float(x), 4)) not in other
                        for e, x in zip(sub["element"], sub[col])]
                sub = sub[keep]
        body = "\n".join(sorted(sub.to_csv(index=False, header=False).splitlines()))
        _HASH_CACHE[key] = hashlib.sha256(body.encode()).hexdigest()
    return _HASH_CACHE[key]


_TABLE_CACHE: dict = {}


def input_fingerprints(descriptor: RunDescriptor, resolved, *,
                       manifest_path: str | None) -> list[dict]:
    """Every named input this cell depends on, each with the bytes it was hashed on.

    Returned as a LIST OF NAMED ROWS rather than one opaque digest so that a
    changed hash can be explained -- "it re-ran and I cannot tell you why" is how
    an idempotency layer stops being trusted. What is in here:

      * the descriptor itself (star is not a field of it; the caller's holding is)
      * each ordered stage SCRIPT's own bytes -- this is the `code_commit of the
        stage modules` the spec asks for, done exactly. Repo HEAD would move for
        edits to files this cell never loads, and would not move at all for an
        uncommitted edit that changes the answer.
      * the holding's manifest, which is the registry's own name for this
        holding's input artifact
      * the graded line pool and the three ledgers the axes were read off
    """
    rows: list[dict] = [
        {"kind": "descriptor", "name": "run_descriptor",
         "digest": hashlib.sha256(
             json.dumps(descriptor.as_dict(), sort_keys=True).encode()).hexdigest()},
        {"kind": "method", "name": "resolved_method", "digest": resolved.method},
    ]
    for step in resolved.steps:
        script = ROOT / step["script"]
        rows.append({"kind": "stage_script", "name": step["script"],
                     "digest": _file_fingerprint(script)})
    if manifest_path:
        rows.append({"kind": "holding_manifest", "name": manifest_path,
                     "digest": _file_fingerprint(ROOT / manifest_path)})
    # RYA-1233: a published-set pool's line list is an input like any other -- a corrected
    # set must re-run its cells.
    if descriptor.pool and descriptor.pool.startswith(SET_POOL_PREFIX):
        from pipeline.line_sets import aggregation_for
        rows.append({"kind": "line_set_recipe", "name": "aggregation",
                     "digest": aggregation_for(descriptor.pool[len(SET_POOL_PREFIX):])})
        from pipeline.run_descriptor import line_set
        _row = line_set(descriptor.pool[len(SET_POOL_PREFIX):], descriptor.element,
                        descriptor.ion)
        if _row is not None:
            from pipeline.run_descriptor import star_graded_csv
            _f = star_graded_csv(_row, descriptor.star)
            rows.append({"kind": "line_set", "name": _f, "digest": _file_fingerprint(ROOT / _f)})
    # RYA-1233: the SPECTRUM this cell reads -- the frozen, telluric-corrected product.
    # Named by file name only (the bytes are the identity; a path is a machine fact).
    files, why = holding_source_files(descriptor.holding)
    for f in files:
        rows.append({"kind": "spectrum", "name": f.name, "digest": _file_fingerprint(f)})
    if not files:
        rows.append({"kind": "spectrum", "name": descriptor.holding,
                     "digest": f"UNFINGERPRINTED: {why}"})
    # RYA-1233: the cull registry and the element's NLTE tables are inputs too. Without them a
    # line culled after a build (or an NLTE table extended to more lines) left every affected
    # cell SKIP -- current by its hash, stale in fact.
    _nlte = sorted((ROOT / "data" / "nlte_grids").glob(f"{descriptor.element}_*.csv"))
    from pipeline import solar_nlte_tables
    for path in solar_nlte_tables.input_paths(descriptor.element, descriptor.ion, descriptor.star):
        rows.append({'kind': 'cited_nlte', 'name': str(path.relative_to(ROOT)) if path.is_relative_to(ROOT) else str(path),
                     'digest': _file_fingerprint(path)})
    # RYA-740: a star's declared isotope mix for THIS element (config/stars.yaml). Scoped to
    # the element, so setting the Sun's Li mix re-runs Li cells and no other element's.
    from pipeline import star_isotopes
    _iso = star_isotopes.fingerprint(descriptor.star, descriptor.element)
    if _iso is not None:
        rows.append({"kind": "isotope_mix", "name": f"config/stars.yaml[{descriptor.star}:"
                     f"isotope_fractions.{descriptor.element}]", "digest": _iso})
    # RYA-1233: canonical_gf and the synthesis list, SCOPED to the cell's wavelength range.
    # Hashed whole, one element's gf adoption (Al's six lines) re-ran every cell of every
    # element; not hashed at all, an added line's opacity (Al I 10768) left the NIR cells it
    # touches SKIP -- current by hash, stale in fact. Only rows the synthesis of this window
    # can see belong to its identity.
    lo, hi = float(descriptor.lo_A) - GF_SCOPE_PAD_A, float(descriptor.hi_A) + GF_SCOPE_PAD_A
    rows.append({"kind": "ledger_scoped", "name": f"{CANONICAL_GF.relative_to(ROOT)}[{lo:.0f}-{hi:.0f}]",
                 "digest": _rows_fingerprint(CANONICAL_GF, "wavelength_air_A", lo, hi,
                                             overlay_element=descriptor.element)})
    # RYA-728: the GES list is fingerprinted by the engine install, its sidecar here. Only this
    # element's rows in this window, on NLTE cells: nobody else's identity moves.
    if descriptor.engine_deck in ("gerber-nlte", "gerber-mean3d"):
        from pipeline.nlte_label_sidecar import GES_SIDECAR, fingerprint_rows as _ges_fp
        _fp = _ges_fp(GES_SIDECAR.parent / "atomic_lines.tsv", descriptor.element, lo, hi)
        if _fp is not None:
            rows.append({"kind": "nlte_labels",
                         "name": f"{GES_SIDECAR.relative_to(ROOT)}[{lo:.0f}-{hi:.0f}]",
                         "digest": _fp})
    # RYA-730: the element's hyperfine overlay on the GES list, LTE and NLTE cells alike.
    from pipeline import hfs_overlay
    _hfs = hfs_overlay.fingerprint(descriptor.element, lo, hi)
    if _hfs is not None:
        rows.append({"kind": "hfs_overlay",
                     "name": f"{hfs_overlay.OVERLAY.relative_to(ROOT)}[{descriptor.element} "
                             f"{lo:.0f}-{hi:.0f}]", "digest": _hfs})
    # RYA-734: this element's overlay rows (none -> no row, so no other cell's identity moves).
    from pipeline.element_overlay import fingerprints as _overlay_fps
    rows.extend(_overlay_fps(descriptor.element, lo, hi))
    if descriptor.engine_deck in ("gerber-nlte", "gerber-mean3d"):
        from pipeline.element_overlay import OVERLAY_ROOT as _ORT
        from pipeline.nlte_label_sidecar import fingerprint_rows as _ofr
        for _ol in sorted(_ORT.glob("*/atomic_lines.tsv")):
            if (_fp := _ofr(_ol, descriptor.element, lo, hi)) is not None:
                rows.append({"kind": "nlte_labels", "digest": _fp,
                             "name": f"element_overlays/{_ol.parent.name}/nlte_labels.tsv"
                                     f"[{lo:.0f}-{hi:.0f}]"})
    for _lst in synthesis_lists_for(lo, hi, descriptor.element):
        rows.append({"kind": "synthesis_list", "name": f"{_lst.relative_to(ROOT)}[{lo:.0f}-{hi:.0f}]",
                     "digest": _rows_fingerprint(_lst, "wave_A", lo, hi, sep="\t",
                                                 for_element=descriptor.element)})
        # RYA-1250: the NLTE label sidecar is an input of the element's NLTE cells only;
        # an LTE synthesis never reads a label, so its cells keep their identity.
        if descriptor.engine_deck in ("gerber-nlte", "gerber-mean3d"):
            from pipeline.nlte_label_sidecar import fingerprint_rows, sidecar_path
            _fp = fingerprint_rows(_lst, descriptor.element, lo, hi)
            if _fp is not None:
                rows.append({"kind": "nlte_labels",
                             "name": f"{sidecar_path(_lst).relative_to(ROOT)}[{lo:.0f}-{hi:.0f}]",
                             "digest": _fp})
    # The element's NLTE tables, scoped to the window too: a row added or withdrawn for a
    # red-optical line must not rebuild the VIS cells (RYA-1233 Si: 11 rows withdrawn).
    for _n in _nlte:
        rows.append({"kind": "nlte_scoped", "name": f"{_n.relative_to(ROOT)}[{lo:.0f}-{hi:.0f}]",
                     "digest": _rows_fingerprint(_n, "wave_A", lo, hi)})
    # RYA-728: the model registry SCOPED to the rows that can emit a product (a stored token).
    # Hashed whole, a note on the in-dev Bride row (RYA-1278) re-ran every cell of every element.
    rows.append({"kind": "ledger_scoped", "name": f"{MODEL_REGISTRY.relative_to(ROOT)}[emitting]",
                 "digest": model_registry_fingerprint()})
    for ledger in (HOLDINGS_REGISTRY, ROOT / "data" / "catalog" / "instrument_catalog.csv"):
        rows.append({"kind": "ledger", "name": str(ledger.relative_to(ROOT)),
                     "digest": _file_fingerprint(ledger)})
    # RYA-1250: the cull registry, SCOPED like canonical_gf. Hashed whole, culling one Mg K
    # line (24566.30) re-ran every cell of every element.
    rows.append({"kind": "registry_scoped", "name": f"{PROBLEM_CHILDREN.relative_to(ROOT)}[{lo:.0f}-{hi:.0f}]",
                 "digest": registry_fingerprint(round(lo), round(hi))})
    return rows


PROBLEM_CHILDREN = ROOT / "data" / "registry" / "problem_children.csv"


def model_registry_fingerprint(path: Path | None = None, text: str | None = None) -> str:
    """sha256 over every column of the model-registry rows that carry a stored_token.

    A row with no token (in-dev, not-emitted) can produce no product, so editing it cannot
    change any cell; a row gaining a token enters the hash and re-runs what it touches.
    `text` lets a record be re-derived from the registry as it stood at its own commit."""
    import csv as _csv
    import io as _io
    if text is None:
        path = path or MODEL_REGISTRY
        try:
            text = path.read_text(encoding="utf-8")
        except OSError as exc:
            return f"ABSENT:{type(exc).__name__}"
    rows = [r for r in _csv.DictReader(_io.StringIO(text)) if (r.get("stored_token") or "").strip()]
    return hashlib.sha256(json.dumps(rows, sort_keys=True).encode()).hexdigest()


def registry_fingerprint(lo: float, hi: float, path: Path = PROBLEM_CHILDREN) -> str:
    """sha256 of the cull-registry rows a window can see: every row whose `lambda_or_scope`
    starts with a wavelength in [lo, hi], plus every row with no leading wavelength (a scope
    such as "gf pool" or "bands" may apply anywhere, so it stays in every cell's identity)."""
    try:
        text = path.read_text(encoding="utf-8")
    except OSError as exc:
        return f"ABSENT:{type(exc).__name__}"
    keep = []
    for r in csv.reader(text.splitlines()[1:]):
        if len(r) < 2:
            continue
        m = re.match(r"\s*([0-9]+\.?[0-9]*)", r[1])
        if m is None or lo <= float(m.group(1)) <= hi:
            keep.append(",".join(r))
    return hashlib.sha256("\n".join(sorted(keep)).encode()).hexdigest()


def holding_source_files(holding_id: str) -> tuple[list[Path], str]:
    """The files a holding's reader opens, read off the harness's own constants.

    RYA-1233: what makes "inputs unchanged" mean the SPECTRUM is unchanged -- the
    registry's manifest_path is sometimes a findings note, not the data. One branch per
    reader in `measure_band_ew._reader`; an unmapped reader returns no files and says so,
    and its cells are then fingerprinted without the spectrum (named in the inputs).
    """
    p = preflight()
    h = p.harness() if p is not None else None
    spec = p.holding_spec(holding_id) if p is not None else None
    if h is None or spec is None:
        return [], "the harness or this holding's HoldingSpec is unavailable"
    r = spec.reader
    try:
        # allow_corrupt: this only HASHES the files, it never reads them as flux, so a
        # segment the reader would refuse is still an input whose bytes can be named.
        if r == "kpno":
            return [Path(seg[2]) for seg in h.kp_segments(allow_corrupt=True)], ""
        if r == "kpno_1984_corrected":
            return [Path(b[2]) for b in h.corrected_bands_on_disk()], ""
        if r == "kpno_1984_composite":
            return ([Path(b[2]) for b in h.corrected_bands_on_disk()]
                    + [Path(seg[2]) for seg in h.kp_segments(allow_corrupt=True)]), ""
        if r == "kurucz2005":
            return [Path(str(h.codex_path("data.kurucz2005_residual")))], ""
        if r == "iag":
            return [Path(h.IAG_FITS)], ""
        if r == "iag_reiners":
            return [Path(h.IAG_REINERS)], ""
        if r == "harps":
            return [Path(h.HARPS_CSV)], ""
        if r == "harps_tellcorr":
            return [Path(h.HARPS_TELLCORR_CSV)], ""
        if r == "crires_y":
            return [Path(str(h.codex_path(spec.path_key))) if spec.path_key
                    else Path(h.CRIRES_Y_CSV)], ""
        if r in ("crires_corrected_j", "crires_corrected_k"):
            arm = r.rsplit("_", 1)[-1].upper()
            return sorted((ROOT / "data" / "results" / "rya1219_crires_products" / arm)
                          .glob("*.fits")), ""
    except Exception as exc:                                   # noqa: BLE001
        print(f"WARNING: could not list {holding_id}'s spectrum files "
              f"({type(exc).__name__}: {exc}); its cells are fingerprinted without them.",
              file=sys.stderr)
        return [], f"{type(exc).__name__}: {exc}"
    return [], f"reader {r!r} has no file map in run_matrix.holding_source_files"


def inputs_hash(descriptor: RunDescriptor, resolved, *,
                manifest_path: str | None) -> str:
    rows = input_fingerprints(descriptor, resolved, manifest_path=manifest_path)
    blob = json.dumps(rows, sort_keys=True).encode()
    return hashlib.sha256(blob).hexdigest()


# ═════════════════════════════════════════════════════════════════════════════
# The published feed -- what "already current" means
# ═════════════════════════════════════════════════════════════════════════════

def load_feed(star: str, element: str) -> dict:
    """The published element feed, via the publisher's own loader."""
    return _publisher().load(element, star)


def route_of(descriptor: RunDescriptor) -> str:
    """The feed's `route` token this cell produces under (PROFILEFIT / SYNTH), or '?'."""
    try:
        return ROUTE_TOKEN.get(descriptor.method or method_for(descriptor), "?")
    except Exception:                                          # noqa: BLE001
        return "?"          # the resolver will BLOCK this cell with the real reason


def pool_tier(descriptor: RunDescriptor) -> str:
    """The feed's `tier` / `selector` token for this cell's pool ('' if none). A published
    line set's token is its set name -- the selector its products are published under."""
    from pipeline import free_continuum as _fc
    if descriptor.pool and descriptor.pool.startswith(SET_POOL_PREFIX):
        # The publish path's own token (rya1230 budget assembler `_selector`): SET-<NAME>.
        base = "SET-" + descriptor.pool[len(SET_POOL_PREFIX):]
    else:
        base = POOLS[descriptor.pool]["tier"] if descriptor.pool in POOLS else ""
    # RYA-470: the IR hyperfine special case publishes beside the standard product, under
    # its own selector, so the two can never share an identity, a ledger key or a cell.
    return (_fc.selector(base or None, descriptor.continuum == _fc.FREE) or "")


def theoretical_codex_ions(symbol: str, star: str = "solar") -> list[str]:
    """Ions of this element holding an adopted Theoretical Codex set (RYA-1351 / RYA-731)."""
    from pipeline.line_sets import theoretical_codex
    return [i for i in _ION_ORDER
            if any(theoretical_codex(r["set_name"]) for r in line_sets_for(symbol, i, star))]


def line_sets_for(symbol: str, ion: str, star: str = "solar") -> list[dict]:
    """Published reference line sets for this species (RYA-1233, process step 7), each with
    the wavelengths THIS STAR's graded file holds (its culls removed; the set itself keeps
    every line). From data/reference/line_sets/REGISTRY.csv; none is not an error."""
    from pipeline.run_descriptor import star_graded_csv
    key = ("sets", symbol, ion, star)
    if key not in _ADAPTERS:
        rows = []
        reg = ROOT / LINE_SET_REGISTRY
        if reg.exists():
            with reg.open(newline="", encoding="utf-8") as fh:
                for r in csv.DictReader(fh):
                    if r["element"] == symbol and r["ion"] == ion:
                        # Keep the graded wavelengths for publication diagnostics, but
                        # retain the complete declared selection for derivation.
                        with (ROOT / star_graded_csv(r, star)).open(
                                newline="", encoding="utf-8") as g:
                            r["waves"] = [float(x["wavelength_air_A"]) for x in csv.DictReader(g)]
                        # Incomplete literature sets owe derivation their complete
                        # declared selection. Complete sets retain their star-specific
                        # cull; final publication remains gated by the gf rung.
                        if (str(r.get('solar_literature')).lower() == 'true'
                                and int(r.get('n_graded', 0) or 0) < int(r.get('n_lines', 0) or 0)):
                            with (ROOT / r['csv']).open(newline='', encoding='utf-8') as g:
                                r['coverage_waves'] = [float(x['wavelength_air_A']) for x in csv.DictReader(g)]
                        rows.append(r)
        _ADAPTERS[key] = rows
    return _ADAPTERS[key]


def cell_prefix_key(descriptor: RunDescriptor) -> str:
    """The part of a product's identity a CELL fixes.

    A cell is not one product: a `ts-lte` run emits both a 1D-LTE and an ENGINE-A
    product, and the tier/selector/route the run lands on are OUTPUTS, not inputs.
    So the cell is keyed on the identity fields the descriptor actually pins, and
    the treatment axis is matched separately against the deck's emitted set.
    """
    return "|".join((descriptor.element, descriptor.ion, descriptor.band,
                     descriptor.instrument, descriptor.holding, route_of(descriptor),
                     pool_tier(descriptor)))


def cell_products(feed: dict, descriptor: RunDescriptor, band: str) -> list[dict]:
    """The published products this cell owns, matched on identity + the deck's tokens."""
    emits = set(DECK_EMITS[descriptor.engine_deck])
    return [p for p in feed.get("products", [])
            if str(p.get("element")) == descriptor.element
            and str(p.get("ion")) == descriptor.ion
            and str(p.get("band")) == band
            and str(p.get("instrument")) == descriptor.instrument
            and str(p.get("holding")) == descriptor.holding
            and str(p.get("route")) == route_of(descriptor)
            and str(p.get("selector")) == pool_tier(descriptor)
            and str(p.get("treatment")) in emits]


#: Where the inputs-hash lives.
#:
#: 🔴 DEVIATION FROM THE RYA-1222 SPEC, WITH THE MEASUREMENT THAT FORCED IT. The
#: spec says to store the hash ON the product in `data/products/<star>/<El>.json`.
#: That is refused by the RYA-587 publication contract. `publish_product.write_feed`
#: calls `uncertainty_contract.assert_publication_feed(doc, previous=...)`, which
#: re-validates every product that is not BYTE-IDENTICAL to the row already on
#: disk. All 160 committed solar Fe products are legacy rows with no `uncertainty`
#: block; they pass today only via the identity retention clause. Measured on the
#: real feed: the unchanged document passes, and the same document with ONE
#: `inputs_hash` key added on ONE product is refused with
#:   "Fe|II|VIS|harps|solar_harps_molecfit_corrected|...: star: provenance is required".
#: So writing the hash where the spec asks would either fail every DONE cell or
#: require weakening a science gate to let an orchestrator bookkeeping field in.
#: Neither is acceptable, so the hash lives in this sidecar instead: same key, same
#: comparison, tracked in git, and NOTHING of this layer's writes touches the
#: science feed. The spec's actual requirement -- that a second run does no work --
#: is met exactly.
LEDGER = REPORT_DIR / "inputs_hashes.json"


def _product_key(product: dict) -> str:
    """The publisher's own identity key, or a NAMED fallback -- never an exception.

    `publish_product.key_of` resolves `line_set` through `reference_lineset`, which
    REFUSES to guess when a product carries neither an explicit `line_set` nor a
    recognised `tier`. That refusal is right for a publisher and wrong here: this
    list is bookkeeping recorded AFTER a cell's stages have already succeeded, and
    letting it raise would turn a completed run into a crash and lose the cell.
    The unresolvable case is recorded as what it is.
    """
    try:
        return _publisher().key_of(product)
    except Exception as exc:                                   # noqa: BLE001
        return (f"UNRESOLVED-KEY({type(exc).__name__}): "
                + "|".join(str(product.get(k) or "") for k in
                           ("element", "ion", "band", "instrument", "holding", "treatment")))


def ledger_key(star: str, descriptor: RunDescriptor, band: str) -> str:
    """The cell's identity in the sidecar. Carries the deck, which the product key
    does not: two decks over one window are two runs and two hashes."""
    return "|".join((star, descriptor.element, descriptor.ion, band,
                     descriptor.instrument, descriptor.holding, descriptor.engine_deck,
                     route_of(descriptor), pool_tier(descriptor)))


#: RYA-1250: cells whose graded pool was EMPTY, keyed like the ledger, with the inputs hash
#: they were tried at. A refused pool records no build, so every run re-tried all of them --
#: ~600 Mg cells, most of run 4's 4.5 h. Same inputs, same empty pool: not re-tried.
#: None = beside the ledger, so whatever relocates LEDGER (a test) relocates this too
EMPTY_POOLS: Path | None = None


def _empty_pools_path() -> Path:
    return EMPTY_POOLS or LEDGER.with_name("empty_pools.json")


def load_empty_pools() -> dict:
    try:
        return json.loads(_empty_pools_path().read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def record_empty_pool(key: str, want_hash: str, why: str) -> None:
    # RYA-730: log lines came first and filled the record, so the reason itself was cut off
    why = " | ".join(x for x in why.split(" | ") if "[INFO]" not in x.split("exit 1: ")[-1])  or why
    d = load_empty_pools()
    d[key] = {"inputs_hash": want_hash, "why": why[:300], "at": _utc()}
    _empty_pools_path().write_text(json.dumps(d, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def load_ledger() -> dict:
    if not LEDGER.exists():
        return {}
    try:
        return json.loads(LEDGER.read_text(encoding="utf-8"))
    except (ValueError, OSError) as exc:
        # Loud, and treated as EMPTY rather than as "everything is current": a
        # corrupt ledger must cost a re-run, never a skipped one.
        print(f"WARNING: {LEDGER.name} is unreadable ({type(exc).__name__}: {exc}); "
              f"every cell will be treated as NOT current and re-run.", file=sys.stderr)
        return {}


def record_inputs_hash(key: str, want_hash: str, *, product_keys: list[str],
                       code_commit: str, inputs: list[dict] | None = None,
                       artifacts: list[dict] | None = None, forced: bool = False,
                       patch: dict | None = None) -> None:
    """Record what this cell was built from, after it was built -- published or not.

    RYA-1233 (Ryan, 2026-10-02): unchanged work is not redone. `inputs` names every
    input with its digest (the spectrum included), so a re-run can say WHY it re-ran;
    `artifacts` are the files the run wrote, with their bytes' digests, so an unpublished
    cell is current only while what it built is still on disk unchanged.
    """
    led = load_ledger()
    led[key] = {"inputs_hash": want_hash, "recorded_at": _utc(),
                "code_commit": code_commit, "products": sorted(product_keys),
                "inputs": inputs or [], "artifacts": artifacts or []}
    if forced:
        # RYA-1315: a forced rebuild at an UNCHANGED hash; publish keys a unit's legs on this
        # too, or it would price the rebuilt product from the legs of the build it replaced.
        led[key]["forced_at"] = led[key]["recorded_at"]
    if patch:
        # RYA-1388: built by refitting the listed lines and reusing the rest from the stage;
        # the per-treatment detail is the run's own `<stem>_patch.json` artifact.
        led[key]["patch"] = dict(patch)
    LEDGER.parent.mkdir(parents=True, exist_ok=True)
    LEDGER.write_text(json.dumps(led, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def owns_file(d: RunDescriptor, name: str) -> bool:
    """Is this stage file inside the cell's own window, and in the same (gap) band?

    RYA-730: `artifacts_written` globs lo/hi, so with cells running side by side the Mn VIS
    cell also recorded the violet cell's files and the violet cell the VIS cell's half-written
    one. The VIS window (3780-6910) contains the violet band and the stage clips it to 4200,
    so containment alone is not enough: the file's midpoint must fall in the cell's gap band,
    or in none when the cell is not one.
    """
    from config.synth_bands import gap_band_for
    m = re.match(rf"{re.escape(d.element + d.ion)}_(\d+)_(\d+)_", name)
    if not m:
        return False
    lo, hi = float(m.group(1)), float(m.group(2))          # the stem truncates both to integers
    mid = 0.5 * (lo + hi)
    return (int(d.lo_A) <= lo and hi <= d.hi_A
            and gap_band_for(d.element, mid, mid) == gap_band_for(d.element, d.lo_A, d.hi_A))


def artifacts_written(d: RunDescriptor, since: float) -> list[dict]:
    """Files this cell's derive step wrote, with their digests (RYA-1233).

    Found by the stage's own stem convention in the deck's output directory --
    `{species}_{lo}_{hi}_{instrument}_{holding}_{ROUTE}_*` -- and written at or after the
    cell started. The lo/hi are globbed because a synthesis cell may be clipped to its
    line list (`--clip-to-synthesis-list`), which renames the stem to the real range.
    """
    from pipeline import free_continuum as _fc
    out = ARTIFACT_ROOT / deck_out_dir(d.engine_deck)
    free = d.continuum == _fc.FREE
    tag = _fc.base_selector(pool_tier(d)) or ""
    if tag == "ALL" and free:
        tag = ""                              # no selector: derive writes no selector tag
    if d.pool and d.pool.startswith(SET_POOL_PREFIX):
        tag = tag.upper()                     # derive's stem tag for --lines-from-set: SET-<NAME>
    pat = (f"{d.element}{d.ion}_*_*_{d.instrument}_{d.holding}_{route_of(d)}"
           f"{'_' + tag if tag else ''}_*")
    # RYA-470: the standard cell's glob also matches the special case's `_FREECONT` stem;
    # each cell takes only its own files.
    hits = [f for f in out.glob(pat) if f.is_file() and f.stat().st_mtime >= since - 1
            and _fc.is_free_stem(f.name) == free and owns_file(d, f.name)]
    return [{"path": str(f.relative_to(ARTIFACT_ROOT)), "sha256": _file_fingerprint(f)}
            for f in sorted(hits)]


def _every_line_failed_synthesis(arts: list[dict]) -> str:
    """The first per-line artifact whose EVERY row is excluded as a failed synthesis, or "".

    RYA-1251: the Na NLTE fit probed off its deck's abundance axis, every line came back
    "SYNTHESIS: failed", and 19 cells were recorded as built -- and so current, never re-run
    when the engine was fixed (a library module is not in `inputs_hash`). A synthesis that
    raised measured nothing; it is not a build of anything.
    """
    for a in arts:
        p = ARTIFACT_ROOT / a["path"]
        if not p.name.endswith("_lines.csv") or not p.exists():
            continue
        with p.open(newline="") as fh:
            rows = list(csv.DictReader(fh))
        if rows and all(str(r.get("excluded_reason") or "").startswith("SYNTHESIS: failed")
                        for r in rows):
            return a["path"]
    return ""


def _moved_out_of_reach(d, resolved, rec: dict, published: list[dict], symbol: str,
                        manifest_path, why: str) -> tuple[bool, str]:
    """RYA-724: the dispatcher's 'is this work current' uses the SAME test as the coverage
    report (`coverage_report._staleness`), not the raw hash alone.

    The scoped inputs (canonical_gf, the problem_children registry) are hashed by WAVELENGTH
    window, not by element: an S I quarantine row at 4695 A moved the digest of every
    element's VIS cell, so the next Ti/Fe/... publish would have re-run cells whose lines,
    gf and culls had not changed. Coverage already knows a cull reaches only its own species
    and a gf row only the span a fit reads; the dispatcher did not, so the two disagreed.

    Current here means `_staleness` finds nothing moved that the cell can see: no data input
    AND no stage script (a code change still re-runs, exactly as before). The ledger is not
    rewritten, so the record keeps naming what the products were actually built on.
    """
    try:
        from pipeline import coverage_report as cr
        now = input_fingerprints(d, resolved, manifest_path=manifest_path)
        window = (float(d.lo_A) - GF_SCOPE_PAD_A, float(d.hi_A) + GF_SCOPE_PAD_A)
        for p in published or [{}]:
            status, what = cr._staleness(rec, now, symbol, window, cr._pool_waves(p),
                                         tuple(t for t in [p.get("treatment")] if t), d.ion)
            if status:
                return False, f"{why}; {status}: {what}"
    except Exception as exc:                                   # noqa: BLE001
        return False, f"{why}; scoped re-check unavailable ({type(exc).__name__}: {exc})"
    return True, (f"{len(published)} published product(s) current: the inputs hash moved only on "
                  f"rows this cell cannot see (another species' cull or gf outside its span; "
                  f"coverage_report._staleness). Ledger unchanged.")


def is_current(products: list[dict], want_hash: str,
               recorded: dict | None) -> tuple[bool, str]:
    """(is this cell's work current, why-not).

    BOTH halves are required. The published products must still be there -- a
    ledger entry for a product someone quarantined would skip a cell that no
    longer has an answer -- and the recorded hash must match. A cell with no
    ledger entry is NOT current: it was built before this layer existed, so
    nothing recorded what it was built from, and treating "we cannot tell" as
    "yes" is exactly the silent fallback the permanent rules forbid. It is re-run
    once, and that run records the hash.
    """
    if not recorded:
        if not products:
            return False, "no published product for this cell, and no recorded build"
        return False, (f"{len(products)} published product(s) exist but no inputs_hash was "
                       f"ever recorded for this cell -- built before this layer, so what "
                       f"they were built from is unknown")
    if recorded.get("inputs_hash") != want_hash:
        return False, (f"recorded inputs_hash {str(recorded.get('inputs_hash'))[:12]} != "
                       f"{want_hash[:12]} -- an input or a stage script moved since "
                       f"{recorded.get('recorded_at')}")
    if products:
        return True, (f"{len(products)} published product(s) current at inputs_hash "
                      f"{want_hash[:12]} recorded {recorded.get('recorded_at')}")
    # RYA-1233: built, not published, nothing changed -- current while what it built is
    # still on disk byte for byte. A ledger entry alone is not enough.
    arts = recorded.get("artifacts") or []
    if not arts:
        return False, "no published product for this cell, and no recorded artifact"
    gone = [a["path"] for a in arts
            if _file_fingerprint(ARTIFACT_ROOT / a["path"]) != a.get("sha256")]
    if gone:
        return False, f"recorded artifact(s) missing or changed: {gone}"
    failed = _every_line_failed_synthesis(arts)
    if failed:
        return False, (f"every line in {failed} failed SYNTHESIS -- an engine failure, not a "
                       f"result; re-run (RYA-1251)")
    return True, (f"built {recorded.get('recorded_at')} at inputs_hash {want_hash[:12]}, "
                  f"inputs unchanged, {len(arts)} artifact(s) on disk; NOT YET PUBLISHED "
                  f"({arts[0]['path']})")


# ═════════════════════════════════════════════════════════════════════════════
# The executor
# ═════════════════════════════════════════════════════════════════════════════

@dataclass
class CellResult:
    """One cell's terminal verdict. Every field the report prints comes from here."""
    band: str
    instrument: str
    holding: str
    ion: str
    engine: str
    status: str
    reason: str
    route: str = ""            # RYA-1233: PROFILEFIT / SYNTH -- the feed's own token
    pool: str = ""             # RYA-1233: REFERENCE / GRADED / DEEPGRADED -- the feed's tier
    A: float | None = None
    n_lines: int | None = None
    product_key: str = ""
    inputs_hash: str = ""
    lo_A: float = 0.0
    hi_A: float = 0.0
    steps_run: list[str] = field(default_factory=list)

    @property
    def cell_key(self) -> str:
        return "|".join((self.band, self.instrument, self.holding, self.ion, self.engine,
                         self.route, self.pool))


def _utc() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _code_commit() -> str:
    try:
        out = subprocess.run(["git", "-C", str(ROOT), "rev-parse", "HEAD"],
                             capture_output=True, text=True, timeout=30)
        sha = out.stdout.strip()
        dirty = subprocess.run(["git", "-C", str(ROOT), "status", "--porcelain"],
                               capture_output=True, text=True, timeout=60).stdout.strip()
        return f"{sha}{'-dirty' if dirty else ''}" if sha else "unknown"
    except Exception as exc:                                   # noqa: BLE001
        return f"unknown ({type(exc).__name__})"


def verify_numpy_ceiling(interpreter: str) -> tuple[bool, str]:
    """The RYA-682 ceiling, CHECKED rather than asserted.

    `run_descriptor.resolve` records that the caller pinned an interpreter and says
    in as many words that the EXECUTOR must verify the version. This is that check.
    Above the ceiling iSpec writes a zero-row artifact and exits 0 -- a control run
    that reports success on no data -- so it is checked before dispatch, never
    discovered when a product comes back empty.
    """
    from pipeline.run_descriptor import NUMPY_CEILING
    ceiling = ".".join(map(str, NUMPY_CEILING))
    try:
        out = subprocess.run([interpreter, "-c", "import numpy; print(numpy.__version__)"],
                             capture_output=True, text=True, timeout=120)
    except Exception as exc:                                   # noqa: BLE001
        return False, f"{interpreter} could not be run: {type(exc).__name__}: {exc}"
    if out.returncode != 0:
        return False, (f"{interpreter} cannot import numpy: "
                       f"{(out.stderr or out.stdout).strip().splitlines()[-1:] or ['(silent)']}")
    got = out.stdout.strip()
    try:
        parts = tuple(int(x) for x in got.split(".")[:2])
    except ValueError:
        return False, f"{interpreter} reported an unparseable numpy version {got!r}"
    if parts >= NUMPY_CEILING:
        return False, (f"numpy {got} on {interpreter} is AT OR ABOVE the {ceiling} ceiling "
                       f"(RYA-682): iSpec would write a ZERO-ROW artifact and exit 0, so "
                       f"this refusal is the only thing between us and a silent empty "
                       f"product reported as a success")
    return True, f"numpy {got} < {ceiling} on {interpreter}"


def _readiness_index(star: str, element: str, ion: str | None):
    """{(holding, band): ReadinessRow} from RYA-1069, or (None, why).

    One call per (star, element, ion): the conductor re-reads every manifest and the
    graded pool, so calling it per cell would multiply a ~7 s scan by the matrix.
    """
    p = preflight()
    if p is None:
        return None, (f"the RYA-1069 conductor could not be imported: "
                      f"{_ADAPTERS.get('preflight_why')}")
    key = ("readiness", star, element, ion)
    if key not in _ADAPTERS:
        evidence: dict = {}
        rows = [r for h in p.holdings_for_system(star, None)
                for r in p.assess(h, element, ion, evidence)]
        _ADAPTERS[key] = {(r.holding_id, r.band): r for r in rows}
    return _ADAPTERS[key], ""


def _manifest_paths(star: str) -> dict[str, str]:
    return {h["holding_id"]: h.get("manifest_path", "") for h in holdings_for(star)}


def _accepts_star(script: Path) -> bool:
    """Does this stage script declare a `--star` flag?

    Asked of the script's own source rather than of `--help`, because several
    stage scripts do work at import and `--help` is not a safe probe on them.
    It matters: `derive_band_products.py` takes `--star` and DEFAULTS IT TO
    'solar', while `measure_band_profilefit.py` has no star axis at all -- the
    instrument and holding already pin whose spectrum it is. Passing the flag
    blindly would make every profile-fit step die on an unrecognised argument,
    and omitting it from the derive step would silently measure the Sun for
    whichever star was asked for. Neither is allowed to happen quietly.
    """
    key = ("accepts_star", str(script))
    if key not in _ADAPTERS:
        try:
            _ADAPTERS[key] = '"--star"' in script.read_text(encoding="utf-8")
        except OSError:
            _ADAPTERS[key] = False
    return _ADAPTERS[key]


def _dispatch_signature(step: dict, star: str) -> str:
    """Exactly what this step will execute: interpreter, script, args and env overrides.

    Two steps with this signature equal do the same work on the same inputs, so the
    second one is free. Nothing weaker is safe -- see the reuse check in `run`.
    """
    return json.dumps([step.get("interpreter") or sys.executable, step["script"], star,
                       list(step["args"]), sorted((step.get("env") or {}).items())],
                      sort_keys=True)


def _run_step(step: dict, star: str, *, timeout: int | None) -> tuple[bool, str]:
    """Dispatch one ordered step. Returns (ok, detail). Raises nothing."""
    interp = step.get("interpreter") or sys.executable
    script = ROOT / step["script"]
    cmd = [interp, str(script)]
    if _accepts_star(script):
        cmd += ["--star", star]
    cmd += list(step["args"])
    env = dict(os.environ)
    # One BLAS thread per cell. `pipeline._runtime` pins this too (RYA-514), but a stage script
    # that imports numpy first has already started its thread pool. On Sirius the pools of three
    # processes fought over 4 cores: 11.5 min of setup instead of under 1 (RYA-730).
    from pipeline._runtime import _BLAS_ENV
    env.update({v: "1" for v in _BLAS_ENV})
    env.update({k: v for k, v in (step.get("env") or {}).items() if v})
    try:
        out = subprocess.run(cmd, capture_output=True, text=True, cwd=str(ROOT),
                             env=env, timeout=timeout)
    except subprocess.TimeoutExpired:
        return False, f"{step['name']}: TIMEOUT after {timeout}s"
    except Exception as exc:                                   # noqa: BLE001
        return False, f"{step['name']}: {type(exc).__name__}: {exc}"
    if out.returncode != 0:
        tail = (out.stderr or out.stdout or "").strip().splitlines()[-4:]
        return False, f"{step['name']}: exit {out.returncode}: {' | '.join(tail)}"
    return True, f"{step['name']}: exit 0"


#: Band synthesis lists that are GENERATED, git-ignored and fully regenerable from tracked
#: inputs: list dir -> its canonical build command (argv after the interpreter). A fresh
#: clone or worktree has none, and every cell in the band used to FAIL in derive with
#: "line list missing" (RYA-1251: 12 near-UV Na cells on a new worktree). The run builds
#: them itself before dispatch.
GENERATED_LINELISTS = {
    "ispec_nearuv_3000_3780": ["scripts/rya759_nearuv_synth.py", "--step", "linelist"],
    "gap_bands/violet_3780_4200": ["scripts/rya730_build_gap_lists.py", "--band", "violet"],
}


def ensure_generated_linelists(*, dry_run: bool, echo: bool = True) -> dict:
    """Build any missing GENERATED_LINELISTS entry; returns {list: 'present'|'built'|why}."""
    import subprocess
    import sys
    root = Path(__file__).resolve().parents[1]
    out = {}
    for name, argv in GENERATED_LINELISTS.items():
        path = root / "data" / "linelists" / name / "atomic_lines.tsv"
        if path.exists():
            out[name] = "present"
            continue
        if dry_run:
            out[name] = "missing -- a real run builds it first"
        else:
            py = os.environ.get("CODEX_SYNTH_PYTHON") or sys.executable
            r = subprocess.run([py, *argv], cwd=root, capture_output=True, text=True)
            out[name] = ("built" if r.returncode == 0 and path.exists() else
                         f"BUILD FAILED rc={r.returncode}: {(r.stderr or r.stdout)[-300:]}")
            if out[name] != "built" and path.exists():
                # RYA-730: a build that died half way left an unlabelled list, which the next
                # run found "present" and used. It did not exist before this call: remove it.
                path.unlink()
        if echo:
            print(f"line list {name}: {out[name]}")
    return out


def ensure_nlte_labels(element: str, *, dry_run: bool, echo: bool = True) -> dict:
    """RYA-1251: label `element`'s lines for Gerber NLTE in every VALD-built synthesis list
    (near-UV, NIR, H, K) before dispatch, so a gerber-nlte cell is never held for labels the
    run could have made. Same routes and lists as RYA-1250 (`scripts/rya1250_nlte_label_
    sidecars.py`, `pipeline/nlte_label_sidecar.py`); writes only this element's rows of each
    `nlte_labels.tsv`. A list the element already has sidecar rows in, or that RYA-1094
    labelled in place (Fe IR/H), is left alone. The GES list is `_ensure_ges_labels`.
    Returns {list: 'present'|'labelled n/m'|why}."""
    from pipeline.gerber_nlte import DECKS
    import pandas as pd
    from config.constants import codex_path
    from pipeline import nlte_label_sidecar as nls
    deck = next((v for k, v in DECKS.items() if k.split("@")[0] == element), None)
    if deck is None:
        return {}
    spec = importlib.util.spec_from_file_location(
        "_rya1250_sidecars", ROOT / "scripts" / "rya1250_nlte_label_sidecars.py")
    gen = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(gen)
    out, levels = {}, None
    from pipeline.element_overlay import OVERLAY_ROOT, _symbol, overlay_for
    overlays = {}                                # RYA-730: this element's overlay lists too
    for _o in sorted(OVERLAY_ROOT.glob("*/atomic_lines.tsv")):
        _d = pd.read_csv(_o, sep="\t", usecols=["element"])
        if (_d.element.map(_symbol) == element).any():
            overlays[f"element_overlays/{_o.parent.name}"] = gen.OVERLAY_EXTRACTS
    for name, extracts in {**gen.LISTS, **overlays}.items():
        lst = ROOT / "data" / "linelists" / name / "atomic_lines.tsv"
        if (name, element) in gen.SKIP or not lst.exists():
            continue
        if name.startswith("gap_bands/") and element not in next(
                (g.get("elements") or [] for g in gen._GAPS.values()
                 if g["linelist"].startswith(f"data/linelists/{name}/")), []):
            continue                          # RYA-730: another element's gap band
        side = nls.sidecar_path(lst)
        if side.exists() and (pd.read_csv(side, sep="\t", usecols=["element"]).element
                              .str.split().str[0] == element).any():
            out[name] = "present"
        elif dry_run:
            out[name] = "unlabelled -- a real run labels it first"
        else:
            try:
                if levels is None:
                    from pipeline.model_atom import read_gerber_atom
                    levels = read_gerber_atom(Path(str(codex_path("grids.gerber_ts"))) / deck["atom"])
                raw = Path(str(codex_path("data.vald_raw")))
                # An overlay holds the lines VALD's extracts lack: take their levels' terms from
                # the levels' other transitions (RYA-730).
                rows, st = nls.label_list(lst, element, levels, [raw / e for e in extracts],
                                          level_paths=([raw / e for e in extracts]
                                                       if name.startswith("element_overlays/") else None))
                if len(rows):
                    nls.write_sidecar(lst, [rows])
                out[name] = ", ".join(f"{k} labelled {v['labelled']}/{v['lines']}" for k, v in st.items()) or "no lines"
            except Exception as exc:                                  # noqa: BLE001
                out[name] = f"LABEL FAILED: {type(exc).__name__}: {str(exc)[:200]}"
        if echo:
            print(f"NLTE labels {element} {name}: {out[name]}")
    out["ges_v6"] = _ensure_ges_labels(element, deck, gen, dry_run=dry_run)
    if echo:
        print(f"NLTE labels {element} ges_v6: {out['ges_v6']}")
    return out


def _ensure_ges_labels(element: str, deck: dict, gen, *, dry_run: bool) -> str:
    """RYA-728: VIS and red-optical synthesise from GES. When GES labels too few of the element's
    graded lines for its NLTE cells to mean anything, write the element's GES sidecar. MEASURED,
    not a list of elements; and an element with a published feed is reported, never relabelled
    (that would change finished work: Ryan's call)."""
    import pandas as pd
    from config.constants import codex_path
    from pipeline import nlte_label_sidecar as nls
    from pipeline.abundances_derive import _SYNTH_LINELIST_FILE as ges
    side = nls.GES_SIDECAR
    if side.exists() and (pd.read_csv(side, sep="\t", usecols=["element"]).element
                          .str.split().str[0] == element).any():
        return "present"
    graded = sorted((ROOT / "data" / "reference" / "line_sets").glob(
        f"{element.lower()}_*_{element}*_graded.csv"))
    if not graded:
        return "no graded set: GES labels used as they are"
    lab, n = nls.ges_graded_share(element, ges, graded)
    if not n:
        return f"GES labels {lab}/{n} graded lines: used as they are"
    if lab / n >= nls.GES_MIN_GRADED_SHARE:
        from pipeline.model_atom import read_gerber_atom as _rga
        try:
            wrong = nls.ges_labels_against_j(
                element, ges, _rga(Path(str(codex_path("grids.gerber_ts"))) / deck["atom"]))
        except Exception as exc:                              # noqa: BLE001
            return (f"GES labels {lab}/{n} graded lines: used as they are "
                    f"(J check not possible here: {type(exc).__name__})")
        if not wrong:
            return f"GES labels {lab}/{n} graded lines: used as they are"
        print(f"NLTE labels {element} ges_v6: {wrong} GES label(s) contradict the line's own J")
    if (ROOT / "data" / "products" / "solar" / f"{element}.json").exists():
        return f"GES labels only {lab}/{n} graded lines; feed published, NOT relabelled (Ryan's call)"
    if dry_run:
        return f"GES labels {lab}/{n} graded lines -- a real run writes the sidecar first"
    try:
        from pipeline.model_atom import read_gerber_atom
        levels = read_gerber_atom(Path(str(codex_path("grids.gerber_ts"))) / deck["atom"])
        raw = Path(str(codex_path("data.vald_raw")))
        extracts = sorted({raw / e for v in gen.LISTS.values() for e in v} | {raw / "vald_solar_raw.txt"})
        rows, st = nls.label_list(ges, element, levels, extracts, level_paths=extracts,
                                  term_join=nls.ges_term_join(
                                      element, levels, codex_path("engines.ges_nlte_linelist")))
        if len(rows):
            side.parent.mkdir(parents=True, exist_ok=True)
            nls.write_sidecar(side.parent / "atomic_lines.tsv", [rows])
        return ", ".join(f"{k} labelled {v['labelled']}/{v['lines']} ({v['conflict']} conflicts)"
                         for k, v in st.items()) or "no lines"
    except Exception as exc:                                  # noqa: BLE001
        return f"LABEL FAILED: {type(exc).__name__}: {str(exc)[:200]}"


def ensure_nlte_table(star: str, element: str, *, dry_run: bool, echo: bool = True) -> dict:
    """RYA-1251: extend the element's ENGINE-A table (Amarsi 2020 / PySME) to the lines the
    prepare report's check D lists as `nlte_missing`, before dispatch -- the RYA-1233 method
    (`scripts/extend_nlte_grid.py`) that covered every Si and Al line, run by the orchestrator
    instead of by hand. PySME and the departure grids live on Sirius only: elsewhere the
    lines are reported as owed there, never silently skipped. Returns {ion: outcome}."""
    rep_path = ROOT / "data" / "results" / "orchestrator" / "prepare" / f"{star}_{element}.json"
    if not rep_path.exists():
        return {}
    miss = json.loads(rep_path.read_text()).get("nlte_missing") or []
    by_ion: dict = {}
    for m in miss:
        sp = m.get("species", "")
        if sp.split()[0] == element:
            by_ion.setdefault(sp.split()[1], []).append(m)
    out = {}
    # RYA-728: no departure grid (Cr has none in the Amarsi set) means extending cannot work. The
    # registered per-line table serves ENGINE-A's lines; report it, do not attempt and fail.
    try:
        from config.constants import codex_path as _cp
        _grids = Path(str(_cp("grids.amarsi_galah")))
        if _grids.is_dir() and not list(_grids.glob(f"nlte_{element}_*.grd")):
            return {ion: f"{len(rows)} line(s) not in a PySME table: no {element} departure grid "
                         f"exists; ENGINE-A = the registered table only"
                    for ion, rows in sorted(by_ion.items())}
    except Exception:                                                   # noqa: BLE001
        pass
    try:
        from config.constants import codex_path
        py = Path(str(codex_path("engines.venv_pysme_python")))
    except Exception:                                                   # noqa: BLE001
        py = None
    for ion, rows in sorted(by_ion.items()):
        if py is None or not py.exists():
            out[ion] = (f"{len(rows)} line(s) OWED: the ENGINE-A extension needs PySME "
                        f"(engines.venv_pysme_python) -- run on Sirius")
        elif dry_run:
            out[ion] = f"{len(rows)} line(s) missing -- a real run extends the table first"
        else:
            r = subprocess.run([str(py), "scripts/extend_nlte_grid.py", "--element", element,
                                "--ion", ion, "--star", star, "--write", "--jobs", "2"],
                               cwd=ROOT, capture_output=True, text=True)
            out[ion] = (f"extended ({len(rows)} line(s) asked)" if r.returncode == 0 else
                        f"EXTEND FAILED rc={r.returncode}: {(r.stderr or r.stdout)[-300:]}")
        if echo:
            print(f"ENGINE-A table {element} {ion}: {out[ion]}")
    return out


def run(star: str, element: str, *, ions: list[str] | None = None,
        bands: list[str] | None = None, instruments: list[str] | None = None,
        engines: list[str] | None = None, dry_run: bool = False,
        interpreter: str | None = None, ispec_dir: str | None = None,
        methods: list[str] | None = None, pools: list[str] | None = None,
        step_timeout: int | None = None, report_dir: Path | None = None,
        echo: bool = True, jobs: int = 1, prepare_first: bool = False,
        force: bool = False, lines: str | None = None, patch: bool = False,
        reuse_from: str | None = None) -> dict:
    """Drive the full matrix for one (star, element). Returns the run report.

    `force` (RYA-1315) re-runs every selected cell whatever the ledger says: the one-off for a
    change `inputs_hash` cannot see (a library module such as `local_continuum`). Refused on a
    whole-element run -- narrow it with ions/bands/instruments/engines/pools.

    `lines` + `patch` (RYA-1388) refit only the listed lines of each selected synthesis cell
    and reuse every other line's fit from the element's PUBLISHED stage copies
    (`derive_band_products --refit-lines/--reuse-fits-from`); the result equals a full rerun.

    Loud-fail-CONTINUE is the whole contract: a cell that blocks, is not ready, or
    breaks is recorded with its reason and the next cell is attempted. The only
    thing that raises out of here is a failure to BUILD the matrix at all, which
    is not a cell verdict and must not be reported as one.
    """
    element = validate_element(element)
    symbol, pinned_ion = split_symbol(element)
    _patch_rec = None
    if lines or patch:
        if not (lines and patch):
            raise MatrixError("a line list runs as a PATCH (--lines CSV --patch): refit those "
                              "lines, reuse the rest. A standalone line-list product is not "
                              "wired yet (RYA-1388)")
        if list(methods or []) != ["synthesis"]:
            raise MatrixError("--patch reuses synthesis fits; select --route synthesis only")
        _lp = Path(lines).resolve()
        if not _lp.is_file():
            raise MatrixError(f"--lines {lines}: no such file")
        from pipeline.element_publish import budget_dir
        _stage = budget_dir(star, split_symbol(element)[0]) / "stage"
        _patch_rec = {"refit_lines": str(_lp),
                      "refit_lines_sha256": hashlib.sha256(_lp.read_bytes()).hexdigest(),
                      "reused_from": str(_stage)}
        if reuse_from:
            # RYA-730: finished cells not yet published, from a copy of data/results/band_products
            _root = Path(reuse_from).resolve()
            if not _root.is_dir():
                raise MatrixError(f"--reuse-from {reuse_from}: no such directory")
            if _root == (ROOT / "data" / "results" / "band_products").resolve():
                raise MatrixError("--reuse-from needs a COPY of band_products: a run writes there")
            _patch_rec["reused_from"] = str(_root)
            _patch_rec["reused_per_deck"] = True
    if force and not any((ions, bands, instruments, engines, methods, pools)):
        raise MatrixError("--force re-runs work the ledger calls current; narrow it "
                          "(--band/--instrument/--engine/--ion/--pool), never the whole element")
    from config.constants import ISPEC_DIR, synth_interpreter
    interpreter = interpreter or synth_interpreter()
    ispec_dir = ispec_dir or (str(ISPEC_DIR) if ISPEC_DIR.is_dir() else "")

    # RYA-1251: preparation is the run's own first step, not a separate hand loop. The rule
    # plan (published gf, sigma-only, culls, missing Asplund lines) is applied before any
    # cell is expanded -- an adoption can change which lines are graded. A dry run applies
    # nothing and forecasts as if it had.
    _RULE_PLAN_ASSUMED.clear()
    prepared = None
    if prepare_first:
        from pipeline import element_prepare
        if dry_run:
            prepared = (element_prepare.prepare(star, symbol), {})
            if not element_prepare.has_published_feed(star, symbol):
                _RULE_PLAN_ASSUMED.update(element_prepare.RULE_KINDS)
        else:
            prepared = element_prepare.resolve(star, symbol)
        if echo:
            rep, done = prepared
            print(element_prepare.render(rep))
            if done:
                print(f"prepare applied by rule: {done}")

    if prepare_first:
        ensure_generated_linelists(dry_run=dry_run, echo=echo)
        ensure_nlte_labels(element, dry_run=dry_run, echo=echo)
        ensure_nlte_table(star, element, dry_run=dry_run, echo=echo)

    descriptors = expand(star, element, ions=ions, bands=bands,
                         instruments=instruments, engines=engines, methods=methods,
                         pools=pools)

    # The RYA-682 ceiling once per run, not once per cell -- but its verdict is
    # carried INTO every cell, because a failed check must block dispatch rather
    # than warn beside it.
    numpy_ok, numpy_why = (True, "no interpreter pinned")
    if interpreter:
        numpy_ok, numpy_why = verify_numpy_ceiling(interpreter)

    ready_ix, ready_why = _readiness_index(star, symbol, pinned_ion or (ions[0] if ions else None))
    manifests = _manifest_paths(star)
    ledger = load_ledger()
    empty_pools = load_empty_pools()
    commit = _code_commit()
    #: Artifacts this invocation has already built successfully, by the resolver's own
    #: `produces` path. Scoped to the process on purpose -- see the reuse check below.
    produced_this_run: set[str] = set()
    progress_started = _utc()
    _progress_dir = report_dir or REPORT_DIR
    _progress_path = _progress_dir / f"{star}_{symbol}_progress.json"
    _pending: set[str] = set()

    steps = process_steps(star, symbol, sorted({d.ion for d in descriptors}) or None)
    missing = [r for r in steps if not r["ok"]]

    prep_path = PREPARE_DIR / f"{star}_{symbol}.json"
    scoped_prep = (json.loads(prep_path.read_text()).get('scoped_readiness', False)
                   if prep_path.exists() else False)

    def element_hold_for(ion: str) -> str:
        return "; ".join(f"PROCESS step {r['step']} ({r['name']}): {r['evidence']}"
                         for r in missing if r.get("ion") in (None, ion)
                         and not (r["step"] == 7 and scoped_prep))

    import threading
    _lock = threading.Lock()

    def _execute(cell, d, resolved, want, lkey):
        """Run one planned cell's stages and record the outcome (RYA-1233: called from
        a thread pool when jobs > 1; shared state is touched under `_lock`)."""
        ok, detail = True, ""
        t0 = time.time()
        with _lock:
            _write_progress(_progress_path, star=star, element=element, cells=cells,
                            pending=_pending, started_at=progress_started,
                            current=cell.cell_key)
        for step in resolved.steps:
            if _patch_rec is not None and step["name"] == "derive_products":
                step = {**step, "args": [*step["args"],
                                         "--refit-lines", _patch_rec["refit_lines"],
                                         "--reuse-fits-from",
                                         _patch_rec["reused_from"] if not
                                         _patch_rec.get("reused_per_deck") else
                                         str(Path(_patch_rec["reused_from"]) /
                                             Path(deck_out_dir(d.engine_deck)).relative_to(
                                                 deck_out_dir("ts-lte")))]}
            # 🔴 WITHIN ONE RUN, DO NOT RE-DISPATCH AN IDENTICAL COMMAND.
            # The EW step is DECK-INDEPENDENT: `descriptor.key` carries no deck, so
            # all five decks over one (holding, band) invoke `measure_band_profilefit`
            # with byte-identical arguments. Measured on the first full Si run:
            # `measure_ew` executed 15 times for 3 distinct commands, and the 12 extra
            # runs rewrote bytes that were already correct.
            #
            # Keyed on the COMMAND, not on the step's declared `produces`. Keying on
            # `produces` is what an earlier version of this did and it was WRONG, for
            # a reason worth writing down: `run_descriptor.resolve` builds the derive
            # step's `produces` from `descriptor.key` too, so ALL FIVE DECKS DECLARE
            # THE SAME PRODUCTS ARTIFACT even though each writes a different product.
            # Reusing on that string silently skipped `derive_products` for four decks
            # out of five while the report said they were handled -- a silent gap
            # produced by the thing built to abolish silent gaps. An identical command
            # is identical work by construction; a shared output path is not.
            # (The `produces` collision itself is a defect in the resolver, not here.)
            sig = _dispatch_signature(step, star)
            with _lock:
                _seen = sig in produced_this_run
            if _seen:
                cell.steps_run.append(f"{step['name']}:reused")
                continue
            ok, detail = _run_step(step, star, timeout=step_timeout)
            cell.steps_run.append(f"{step['name']}:{'ok' if ok else 'FAILED'}")
            if not ok:
                break
            with _lock:
                produced_this_run.add(sig)
        if not ok:
            # RYA-1233: derive refusing an EMPTY or too-small pool before any synthesis is a
            # process-step-7 fact about the lines, not a failure of the run.
            if any(k in (detail or "") for k in EMPTY_POOL_MARKERS):
                cell.status = HELD
                cell.reason = f"PROCESS step 7 (graded lines): pool empty or too small -- {detail}"
                with _lock:
                    record_empty_pool(lkey, want, detail or "")
            elif any(k in (detail or "") for k in NLTE_UNLABELLED_POOL_MARKERS):
                cell.status = HELD
                cell.reason = f"NLTE: no pooled line carries an NLTE label -- {detail}"
                with _lock:
                    record_empty_pool(lkey, want, detail or "")
            else:
                cell.status, cell.reason = FAILED, detail
            with _lock:
                _pending.discard(cell.cell_key)
                _write_progress(_progress_path, star=star, element=element, cells=cells,
                                pending=_pending, started_at=progress_started,
                                current=cell.cell_key)
            return
        # RYA-1233: record the build whether or not it is published, so unchanged work
        # is never redone. What it was built from (spectrum included) and what it wrote.
        arts = artifacts_written(d, t0)
        if not arts:
            print(f"WARNING: {cell.cell_key}: stages succeeded but no artifact matching this "
                  f"cell was found in {deck_out_dir(d.engine_deck)}; it will re-run next "
                  f"time.", file=sys.stderr)
        feed = load_feed(star, symbol)
        published = cell_products(feed, d, cell.band)
        rows = input_fingerprints(d, resolved, manifest_path=manifests.get(d.holding))
        with _lock:
          record_inputs_hash(lkey, want, code_commit=commit,
                           product_keys=[_product_key(p) for p in published],
                           inputs=rows, artifacts=arts, forced=force, patch=_patch_rec)
          ledger[lkey] = {"inputs_hash": want, "artifacts": arts}
        if not published:
            cell.status = UNPUBLISHED
            cell.reason = (
                f"built and recorded ({len(arts)} artifact(s) in "
                f"{deck_out_dir(d.engine_deck)}); a re-run with unchanged inputs SKIPs it. "
                f"Not in data/products/{star}/{symbol}.json -- publication is "
                f"`scripts/publish_product.py`, human-gated (RYA-1034/RYA-772).")
            with _lock:
                _pending.discard(cell.cell_key)
                _write_progress(_progress_path, star=star, element=element, cells=cells,
                                pending=_pending, started_at=progress_started,
                                current=cell.cell_key)
            return
        cell.A = published[0].get("A")
        cell.n_lines = published[0].get("n_lines")
        cell.status = DONE
        cell.reason = (f"ran {len(resolved.steps)} step(s); {len(published)} published "
                       f"product(s) recorded at inputs_hash {want[:12]}")
        with _lock:
            _pending.discard(cell.cell_key)
            _write_progress(_progress_path, star=star, element=element, cells=cells,
                            pending=_pending, started_at=progress_started,
                            current=cell.cell_key)

    planned: list = []
    cells: list[CellResult] = []
    for d in descriptors:
        band = _band_of(d, star)
        cell = CellResult(band=band.name_declared, instrument=d.instrument,
                          holding=d.holding, ion=d.ion, engine=d.engine_deck,
                          route=route_of(d), pool=pool_tier(d),
                          status=BLOCKED, reason="", lo_A=d.lo_A, hi_A=d.hi_A,
                          product_key=cell_prefix_key(d))
        cells.append(cell)

        # ── P. Ryan's governing process: steps 1-9 before measurement (RYA-1233) ─
        _eh = element_hold_for(d.ion)
        if _eh:
            cell.status, cell.reason = HELD, _eh
            continue
        _hold = cell_process_hold(d) or deep_policy_hold(d)
        if _hold:
            cell.status, cell.reason = HELD, _hold
            continue

        # ── 0. the two band tables must agree about where this cell IS ───────
        if band.disagreement:
            cell.status, cell.reason = BLOCKED, band.disagreement
            continue

        # ── 1. can this run be expressed at all (RYA-767) ────────────────────
        try:
            resolved = resolve(d, interpreter=interpreter or None,
                               ispec_dir=ispec_dir or None)
        except Exception as exc:                               # noqa: BLE001
            cell.status, cell.reason = BLOCKED, f"resolver raised {type(exc).__name__}: {exc}"
            continue
        if resolved.blocked_reason:
            cell.status, cell.reason = BLOCKED, resolved.blocked_reason
            continue
        unmet = [p for p in resolved.preconditions if not p.satisfied]
        if unmet:
            cell.status = BLOCKED
            cell.reason = "; ".join(f"{p.name}: {p.detail}" for p in unmet)
            continue

        # ── 2. can the reader serve this window (RYA-1069's reader gate ONLY) ──
        # RYA-1233, Ryan 2026-10-02: telluric correction and continuum are done ONCE per
        # holding per band and the corrected spectrum is then frozen for every element.
        # An element run does not re-adjudicate it -- the conductor's evidence /
        # product / normalization / telluric gates read registry LABELS that went stale
        # the moment the data was fixed (both fully-corrected Kitt Peak holdings were
        # refused while raw Kitt Peak passed). Raw holdings never reach this point
        # (`is_raw`). The one question left that a corrected spectrum can still fail
        # is whether the reader actually serves this window.
        if ready_ix is None:
            cell.status, cell.reason = NOT_READY, ready_why
            continue
        row = ready_ix.get((d.holding, cell.band))
        if row is None:
            cell.status, cell.reason = NOT_READY, (
                f"the RYA-1069 conductor returned no row for ({d.holding}, {cell.band}), "
                f"so whether the reader serves this window is unknown.")
            continue
        if not row.reader_wired:
            cell.status, cell.reason = NOT_READY, (
                f"reader: {d.holding} has no wired reader that serves {cell.band}")
            continue
        host_why = deck_host_ready(d)
        if host_why:
            cell.status, cell.reason = NOT_READY, host_why
            continue

        # ── 3. is the work already current (the loop-killer) ─────────────────
        want = inputs_hash(d, resolved, manifest_path=manifests.get(d.holding))
        cell.inputs_hash = want
        feed = load_feed(star, symbol)
        published = cell_products(feed, d, cell.band)
        lkey = ledger_key(star, d, cell.band)
        current, why = is_current(published, want, ledger.get(lkey))
        _rec = ledger.get(lkey) or {}
        if not current and not force and _rec.get("inputs") \
                and str(why).startswith("recorded inputs_hash"):
            current, why = _moved_out_of_reach(d, resolved, _rec, published, symbol,
                                               manifests.get(d.holding), why)
            if current and not published:
                # RYA-730: built with nothing to publish; current while its artifacts are intact
                current, why = is_current(published, _rec["inputs_hash"], _rec)
        if force:
            current, why = False, ("FORCED (--force, RYA-1315): re-run on request; the ledger "
                                   "said: " + why)
        elif (not current and (not _rec or _rec.get("adopted")) and published
                and all(isinstance(p.get("uncertainty"), dict) for p in published)
                # every treatment the deck emits is published: a PARTIAL cell (ENGINE-A lost
                # to an MPIA outage, 2026-10-20) is re-run, not adopted
                and set(DECK_EMITS[d.engine_deck]) <= {str(p_.get("treatment")) for p_ in published}):
            # RYA-1232 (Ryan, 2026-10-19: "why are we redoing ones we already have?"): a cell
            # with no build record whose published products ALL carry a full RYA-587 budget
            # was built by the hand campaign on today's line lists and priced leg by leg -- it
            # is ADOPTED, once, as current: the ledger records it with `adopted` so the next
            # input change re-runs it like any other cell. A legacy row (no budget) is still
            # re-run: nothing on it says what it was built from. An entry that is itself an
            # ADOPTION (never built by the orchestrator) is re-adopted while the products are
            # unchanged and still budgeted: a stage-script edit since then says nothing about
            # products it did not build.
            rows_ = None if dry_run else input_fingerprints(d, resolved,
                                                             manifest_path=manifests.get(d.holding))
            with _lock:
              if not dry_run:
                record_inputs_hash(lkey, want, code_commit=commit,
                                   product_keys=[_product_key(p_) for p_ in published],
                                   inputs=rows_, artifacts=[])
                _led = load_ledger()
                _led[lkey]["adopted"] = ("RYA-1232: published with a full RYA-587 budget by the "
                                         "hand campaign; adopted, not rebuilt")
                LEDGER.write_text(json.dumps(_led, indent=2, sort_keys=True) + "\n", encoding="utf-8")
                ledger[lkey] = {"inputs_hash": want, "artifacts": []}
            current, why = True, (f"ADOPTED: {len(published)} published product(s) carry full "
                                  f"RYA-587 budgets (RYA-1232 hand campaign); recorded at {want[:12]}")
        elif not current and _rec.get("inputs") and published:
            # RYA-717: the window-wide hash moved, but a cell re-runs only when something its
            # own lines can see changed (coverage_report's line-scoped verdict). A one-line gf
            # patch no longer re-runs every cell of every element in the band.
            from pipeline.coverage_report import unchanged_for_its_lines
            _now = input_fingerprints(d, resolved, manifest_path=manifests.get(d.holding))
            _ok, _why = unchanged_for_its_lines(d, published, _rec, _now, symbol)
            if _ok:
                current, why = True, (f"{len(published)} published product(s) current: the "
                                      f"inputs moved only outside the span this cell's lines "
                                      f"read (recorded {str(_rec.get('inputs_hash'))[:12]}, "
                                      f"now {want[:12]})")
        if published:
            cell.A = published[0].get("A")
            cell.n_lines = published[0].get("n_lines")
        if current:
            cell.status, cell.reason = SKIP, why
            continue
        _empty = empty_pools.get(lkey)
        if _empty and _empty.get("inputs_hash") == want and not force:
            cell.status = HELD
            cell.reason = (f"PROCESS step 7 (graded lines): pool empty at these exact inputs "
                           f"(tried {_empty.get('at')}, {want[:12]}); not re-tried until an "
                           f"input changes -- {_empty.get('why')}")
            continue

        # ── 4. execute, loud per cell, never aborting the matrix ─────────────
        if not numpy_ok:
            cell.status, cell.reason = BLOCKED, f"numpy ceiling: {numpy_why}"
            continue
        if dry_run:
            cell.status, cell.reason = WOULD_RUN, f"would execute -- {why}"
            cell.steps_run = [s["name"] for s in resolved.steps]
            continue
        planned.append((cell, d, resolved, want, lkey))

    # RYA-1233: the planned cells execute here, `jobs` at a time. Planning above is
    # serial and decides every hold/skip/dry-run exactly as before; only execution fans out.
    if planned:
        _pending.update(cell.cell_key for cell, *_ in planned)
    _write_progress(_progress_path, star=star, element=element, cells=cells,
                    pending=_pending, started_at=progress_started,
                    state="RUNNING" if _pending else "COMPLETE")
    if planned:
        if jobs and jobs > 1:
            from concurrent.futures import ThreadPoolExecutor
            with ThreadPoolExecutor(max_workers=jobs) as ex:
                list(ex.map(lambda a: _execute(*a), planned))
        else:
            for a in planned:
                _execute(*a)
    _write_progress(_progress_path, star=star, element=element, cells=cells,
                    pending=_pending, started_at=progress_started,
                    state="COMPLETE")

    scope = {k: sorted(v) for k, v in (("ions", ions), ("bands", bands),
                                        ("instruments", instruments), ("engines", engines),
                                        ("methods", methods)) if v}
    report = _report(star, element, cells, dry_run=dry_run, numpy_why=numpy_why,
                     process=steps, scope=scope,
                     prepare=(None if prepared is None else
                              {"ready": prepared[0].get("ready"),
                               "blocking": prepared[0].get("blocking"),
                               "applied_by_rule": prepared[1],
                               "assumed_for_forecast": sorted(_RULE_PLAN_ASSUMED)}),
                     interpreter=interpreter, ispec_dir=ispec_dir,
                     code_commit=commit, report_dir=report_dir)
    # RYA-1234 (governing process steps 12-13): every element run ends with its literature
    # check and problem lines, written into this report. Here, not in the sweep, so the
    # single-element path gets it too. Loud on failure; it never undoes the run above.
    try:
        from pipeline import element_verdict
        if scope:       # RYA-1250: the verdict reads and rewrites the WHOLE element's report
            raise RuntimeError(f"narrowed run {scope}: no element verdict")
        ev = element_verdict.verdict(star, element, report_dir=report_dir)
        report["verdict"], report["problem_lines"] = ev["verdict"], ev["problem_lines"]
    except Exception as exc:                                   # noqa: BLE001
        print(f"WARNING: element verdict for {star} {element} failed: "
              f"{type(exc).__name__}: {exc}", file=sys.stderr)
        report["verdict"] = {"element_verdict": "ERROR",
                             "error": f"{type(exc).__name__}: {exc}"}
    # RYA-1378 (Ryan 2026-11-09): every line the grading holds out goes on the element's
    # future-study list. Loud on failure; it never undoes the run above.
    try:
        from pipeline import gap_register
        symbol, _ = split_symbol(element)
        # a test run's report_dir keeps its register out of the repo's data/audit
        report["gap_register"] = gap_register.write(
            symbol, star, out_dir=None if report_dir is None else Path(report_dir) / "atomic_gap_register")
        print(gap_register.render(report["gap_register"]))
    except Exception as exc:                                   # noqa: BLE001
        print(f"WARNING: gap register for {star} {element} failed: "
              f"{type(exc).__name__}: {exc}", file=sys.stderr)
    if echo:
        print(render(report))
        v = report.get("verdict") or {}
        print(f"verdict: {v.get('element_verdict')}  {v.get('counts', '')}  "
              f"problem lines: {len(report.get('problem_lines') or [])}")
    return report


@dataclass
class _Band:
    name_declared: str
    disagreement: str = ""


def _band_of(d: RunDescriptor, star: str) -> _Band:
    """The cell's band, and a refusal when the repo's two band tables disagree.

    🔴 `config/synth_bands.yaml` and `pipeline/band_policy.py` do NOT share edges.
    synth_bands ends red-optical at 9199 A and band_policy at 10000 A. A holding
    whose reach clips the NIR band to 9199-10650 therefore has a MIDPOINT of
    9924.5 A, which `band_policy.resolve` -- and with it `method_for` -- calls
    red-optical, where profile-fit is permitted. The cell would have been
    dispatched under the wrong regime's method with nothing in the output saying
    so. This layer does not get to pick a winner between two SSOTs, so it names
    the disagreement and blocks the cell (RYA-1187: a documented cell, not a
    silent gap). The fix is a band-edge reconciliation ticket, not a tiebreak here.
    """
    # By CONTAINMENT, not equality: the window was clipped to the holding's span,
    # so it is a sub-interval of the band it belongs to rather than the band itself.
    from config import synth_bands
    gap = synth_bands.gap_band_for(d.element, d.lo_A, d.hi_A)
    if gap is not None:
        return _Band(gap)                    # RYA-730: its policy carries the same name
    declared = ""
    for name, b in sorted(synth_bands.SYNTH_BANDS.items(), key=lambda kv: kv[1].lo_A):
        if b.lo_A <= d.lo_A and d.hi_A <= b.hi_A:
            declared = name
            break
    policy = band_policy.resolve(0.5 * (d.lo_A + d.hi_A)).name
    if declared and declared != policy:
        return _Band(declared, (
            f"BAND-EDGE DISAGREEMENT: config/synth_bands.yaml places "
            f"{d.lo_A:g}-{d.hi_A:g} A in {declared!r}, while band_policy.resolve() on its "
            f"midpoint {0.5 * (d.lo_A + d.hi_A):g} A returns {policy!r} -- and the METHOD "
            f"comes from band_policy. Dispatching would run this cell under the "
            f"{policy!r} regime's rules while every artifact called it {declared!r}. "
            f"Refusing to tiebreak between two source-of-truth tables."))
    return _Band(declared or policy)


# ═════════════════════════════════════════════════════════════════════════════
# The report
# ═════════════════════════════════════════════════════════════════════════════

def _report(star: str, element: str, cells: list[CellResult], *, dry_run: bool,
             process: list[dict] | None = None, prepare: dict | None = None,
             scope: dict | None = None,
            numpy_why: str, interpreter: str, ispec_dir: str, code_commit: str,
            report_dir: Path | None) -> dict:
    counts = {s: sum(c.status == s for c in cells) for s in STATUSES}
    doc = {
        "schema": "codex.orchestrator_run/1",
        "star": star,
        "element": element,
        "generated_at": _utc(),
        "code_commit": code_commit,
        "dry_run": bool(dry_run),
        # RYA-1250: what this run was narrowed to ({} = the whole element). Only a whole-element
        # run is the element's report: publish reads it, and acting on a one-band dry run
        # deleted 132 of 172 Mg units' budget legs.
        "scope": scope or {},
        "environment": {"interpreter": interpreter or None,
                        "ispec_dir": ispec_dir or None,
                        "numpy_ceiling_check": numpy_why},
        "process_steps": process or [],
        "prepare": prepare,
        "cells_total": len(cells),
        "counts": counts,
        "cells": [{"band": c.band, "instrument": c.instrument, "holding": c.holding,
                   "ion": c.ion, "engine": c.engine, "route": c.route, "pool": c.pool,
                   "status": c.status,
                   "reason": c.reason, "A": c.A, "n_lines": c.n_lines,
                   "product_key": c.product_key, "inputs_hash": c.inputs_hash,
                   "lo_A": c.lo_A, "hi_A": c.hi_A, "steps": c.steps_run}
                  for c in cells],
        "resume": [c.cell_key for c in cells if c.status not in TERMINAL_OK],
        # RYA-1233: raw ground-based holdings are never dispatched, so they own no cell;
        # named here so their absence from `cells` is a declaration, not a gap.
        "excluded_raw_holdings": raw_holdings(star),
        "excluded_unwired_holdings": unwired_holdings(star),
        "excluded_holding_bands": excluded_holding_bands(star),
    }
    # Rule 2, checked rather than trusted: the counts must account for every cell
    # and every cell must carry one of the five statuses. A cell that fell through
    # a branch without a verdict is a BUILD DEFECT and says so here, loudly.
    assert sum(counts.values()) == len(cells), "a cell carries no terminal status"
    dest = report_dir or REPORT_DIR
    dest.mkdir(parents=True, exist_ok=True)
    stamp = doc["generated_at"].replace(":", "").replace("-", "")
    safe = element.replace(" ", "")
    (dest / f"{star}_{safe}_{stamp}.json").write_text(
        json.dumps(doc, indent=2) + "\n", encoding="utf-8")
    # A narrowed run never replaces the element's report: it gets its own `_latest_partial`.
    # RYA-1349: nor does a dry run -- it built nothing, and as `_latest` it stood in for the
    # real run on Ti (10-29 WOULD_RUN over 11-06's) and Mg, so coverage read a plan as state.
    latest = dest / (f"{star}_{safe}_latest_partial.json" if doc["scope"]
                     else f"{star}_{safe}_latest_dryrun.json" if doc["dry_run"]
                     else f"{star}_{safe}_latest.json")
    latest.write_text(json.dumps(doc, indent=2) + "\n", encoding="utf-8")
    # Repo-relative where it is inside the repo, absolute where a caller redirected it
    # (a test's tmpdir). RYA-1096: an absolute path is a MACHINE fact, so the committed
    # shape stays relative -- but refusing to report a path at all would be worse.
    try:
        doc["_report_path"] = str(latest.relative_to(ROOT))
    except ValueError:
        doc["_report_path"] = str(latest)
    return doc


def _write_progress(path: Path, *, star: str, element: str, cells: list[CellResult],
                    pending: set[str], started_at: str, current: str = "",
                    state: str = "RUNNING") -> None:
    """Write a small live heartbeat for long matrices.

    The terminal report remains the authority for cell details.  This file is an
    operator-facing heartbeat only: it is replaced atomically after planning and
    after each cell, so a watcher can show progress without reading a half-written
    JSON document or inferring state from log output.
    """
    counts = {s: sum(c.status == s for c in cells) for s in STATUSES}
    total = len(cells)
    completed = total - len(pending)
    doc = {
        "schema": "codex.orchestrator_progress/1",
        "star": star, "element": element, "state": state,
        "started_at": started_at, "updated_at": _utc(),
        "cells_total": total, "cells_completed": completed,
        "percent": round(100.0 * completed / total, 1) if total else 100.0,
        "current_cell": current, "counts": counts,
    }
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(doc, indent=2) + "\n", encoding="utf-8")
    tmp.replace(path)


def render(doc: dict) -> str:
    """The compact ASCII table plus the one-line verdict. ASCII only (Cloudflare WAF)."""
    head = (f"{'band':<12} {'instrument':<24} {'holding':<34} {'ion':<4} "
            f"{'engine':<18} {'route':<10} {'pool':<10} {'status':<10} {'A':>8} {'n':>5}  reason")
    lines = [
        f"ORCHESTRATOR  star={doc['star']}  element={doc['element']}  "
        f"{'DRY-RUN' if doc['dry_run'] else 'EXECUTE'}  commit={doc['code_commit']}",
        f"numpy ceiling: {doc['environment']['numpy_ceiling_check']}",
        # RYA-1233: the governing process, before any cell -- what is done and what is not.
        *[f"process step {r['step']:>2} {r['name']:<22} {'done' if r['ok'] else 'NOT DONE'}"
          f"  {r['evidence']}" for r in doc.get("process_steps", [])],
        "",
        head, "-" * len(head),
    ]
    for c in doc["cells"]:
        a = f"{c['A']:.4f}" if isinstance(c["A"], (int, float)) else "-"
        n = str(c["n_lines"]) if c["n_lines"] is not None else "-"
        reason = (c["reason"] or "").replace("\n", " ")
        if len(reason) > 96:
            reason = reason[:93] + "..."
        lines.append(f"{c['band']:<12} {c['instrument']:<24} {c['holding']:<34} "
                     f"{c['ion']:<4} {c['engine']:<18} {c.get('route', ''):<10} "
                     f"{c.get('pool', ''):<10} "
                     f"{c['status']:<10} {a:>8} {n:>5}  {reason}")
    # Every status in STATUSES, including the zeroes: a verdict line that prints only
    # the non-zero counts cannot be read as "and nothing else happened", which is the
    # one thing an operator needs it to say.
    k = doc["counts"]
    lines += [
        "-" * len(head),
        " / ".join(f"{s} {k[s]}" for s in STATUSES) + f" across {doc['cells_total']} cells",
        f"report: {doc.get('_report_path', '')}",
    ]
    return "\n".join(lines)
