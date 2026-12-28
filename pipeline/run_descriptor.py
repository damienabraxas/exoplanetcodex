"""One object that describes a RUN, and a resolver that says whether it can happen.

RYA-767 Seam 2. Owns: the identity of a run, and the deterministic resolution of
that identity against what data and tooling ACTUALLY exist. Does NOT own: any
science. It runs nothing, measures nothing, and decides no physics -- it answers
"is this run possible, in what order, and under what preconditions", and every
answer it gives is derived from a registry, never from a literal typed here.

WHY THIS EXISTS
---------------
Nothing in the repo represented "a run" as an object. The decisions were spread
across `engine_selection`, `band_policy`, the holdings registry, the drivers'
argparse, and -- mostly -- the operator's head. RYA-933/934 made that concrete:
driving 24 Fe runs by hand needed six pieces of knowledge that live in NO code
path, and getting any of them wrong produced a plausible wrong answer rather
than an error:

  1. which interpreter (numpy must be < 2.3, RYA-682, or iSpec writes a
     zero-row artifact and exits 0);
  2. ISPEC_DIR, or the synthesis resolves its line list beside the repo and dies
     on a file that was never there;
  3. which holdings a band is actually covered by -- two telluric-corrected
     Kitt Peak products were registered and reachable by no loader (RYA-904);
  4. that the EW step must precede the products step, and that the products step
     reads the EW table by a filename convention;
  5. that the filename convention keyed on INSTRUMENT, so two holdings of one
     instrument silently overwrote each other;
  6. that near-UV forbids profile-fit entirely (`band_policy`), so the same
     request means a different method there.

Every one of those is now a PRECONDITION on the descriptor rather than a thing
the operator has to remember. That is the whole point: the judgment moves out of
the operator and into data, so the executor can be something that makes no
judgments at all -- a shell loop, a CI job, or a local model on Sirius.
"""

from __future__ import annotations

from dataclasses import dataclass, field, asdict
from typing import Literal

from pipeline import band_policy
from pipeline import free_continuum as _FC

#: RYA-682. Above this, `ispec/abundances.py:132` fails and synthesis writes a
#: ZERO-ROW artifact while exiting 0 -- a control run reports success on no data.
#: The ceiling is a property of the ENGINE, so it is declared with the engine and
#: checked before dispatch, not discovered when a product comes back empty.
NUMPY_CEILING = (2, 3)

Method = Literal["profile-fit", "synthesis", "interval-integration"]


class RunNotPossible(RuntimeError):
    """A run that cannot happen, carrying WHY.

    Distinct from a failure: this is answered BEFORE anything executes, and the
    reason names which precondition was not met. "We do not hold this" and "we
    hold it in a state we may not measure" are different answers and must not
    collapse into one (RYA-796 / RYA-833).
    """


@dataclass(frozen=True)
class RunDescriptor:
    """The identity of one run. Carries state; decides nothing.

    Ryan's Salesforce analogy taken literally (RYA-767): one trigger that holds
    state, many stateless handlers. Everything downstream is a pure function of
    this object, which is what makes a run serialisable, resumable, diffable --
    and dispatchable by something other than a person.
    """
    element: str
    ion: str
    instrument: str
    holding: str
    lo_A: float
    hi_A: float
    engine_deck: str = "ts-lte"
    #: RYA-1233. The measurement ROUTE this run takes, or None for the policy's first
    #: permitted method (the pre-RYA-1233 behaviour). The orchestrator sets it on every
    #: cell: where a band permits BOTH, they are two products (`route` PROFILEFIT vs
    #: SYNTH in the feed) and the synthesis route is the one that fits the strong lines
    #: the EW route's saturation / width gates drop -- 150 of 160 live solar Fe products
    #: are SYNTH, and the matrix used to run only PROFILEFIT in VIS and red-optical.
    method: str | None = None
    #: RYA-1233, Ryan's governing process step 7: measurement runs on a GRADED pool --
    #: "reference" (every lab-gf line), "codex" (lab lines at/below the depth gate) or
    #: "deep" (lab lines above it) -- never the ungraded all-lines pool. None keeps the
    #: stage's own default (all), which the orchestrator never dispatches.
    pool: str | None = None
    #: RYA-1233. The star this run measures. A published line set keeps EVERY reference
    #: line for every star (a red giant may want the lines the Sun saturates); the lines a
    #: star CULLS live in data/registry/problem_children.csv, and a set pool dispatches that
    #: star's graded file (`star_graded_csv`). Not in `key`: one star per results tree.
    star: str = "solar"
    #: RYA-470 (Ryan 2026-11-18): None = the standard frozen-continuum fit. "free" = the IR
    #: hyperfine special case (`pipeline.free_continuum`), a SECOND cell beside the standard
    #: one, never instead of it. Not in `key`: the stem tag and the published selector suffix
    #: carry it, and a None default leaves every existing cell's identity unchanged.
    continuum: str | None = None

    @property
    def band(self) -> str:
        return band_policy.resolve_window(self.element, self.lo_A, self.hi_A).name

    @property
    def species(self) -> str:
        return f"{self.element}{self.ion}"

    @property
    def key(self) -> str:
        """Stable identity, and the ONLY thing that should name an artifact.

        The holding is in here deliberately. RYA-933/934: the stem keyed on
        instrument, so `solar_harps` and `solar_harps_molecfit_corrected` wrote
        the same file and the second overwrote the first -- two products
        differing precisely by whether tellurics were removed, which is the one
        pair this project must never collapse.
        """
        return (f"{self.species}_{int(self.lo_A)}_{int(self.hi_A)}"
                f"_{self.instrument}_{self.holding}")

    def as_dict(self) -> dict:
        d = asdict(self)
        d.update(band=self.band, key=self.key)
        return d


@dataclass
class Precondition:
    """One thing that must be true, and how to find out. Never assumed."""
    name: str
    satisfied: bool
    detail: str


@dataclass
class ResolvedRun:
    """A descriptor plus the answer: can it run, in what steps, under what checks."""
    descriptor: RunDescriptor
    method: Method
    preconditions: list[Precondition] = field(default_factory=list)
    steps: list[dict] = field(default_factory=list)
    blocked_reason: str | None = None

    @property
    def runnable(self) -> bool:
        return self.blocked_reason is None and all(p.satisfied for p in self.preconditions)

    def as_dict(self) -> dict:
        return {"descriptor": self.descriptor.as_dict(), "method": self.method,
                "runnable": self.runnable, "blocked_reason": self.blocked_reason,
                "preconditions": [asdict(p) for p in self.preconditions],
                "steps": self.steps}


#: Where `derive_band_products` writes when no `--out` is given (its own `OUT`), repo-
#: relative. tests/test_rya1222_run_matrix.py pins it against that script's constant.
BAND_PRODUCTS_DIR = "data/results/band_products"


def deck_out_dir(deck: str) -> str:
    """The directory one engine deck's products land in. RYA-1233.

    🔴 Every deck used to write the SAME `{stem}_products.csv`: the stem carries no deck,
    so each deck's run rewrote the file and threw away the previous deck's row (measured
    on solar Si raw Kitt Peak: five deck runs, one surviving products file). The default
    deck keeps the script's own directory, so the production path is unchanged; every
    other deck gets its own subdirectory, which also gives each deck a distinct
    `produces` path -- the collision RYA-1222 recorded and left to the resolver.
    """
    default = RunDescriptor.__dataclass_fields__["engine_deck"].default
    return BAND_PRODUCTS_DIR if deck == default else f"{BAND_PRODUCTS_DIR}/deck_{deck}"


def gerber_deck_key(element: str, deck: str) -> str | None:
    """The `gerber_nlte.DECKS` key a Gerber engine deck needs, or None for a non-Gerber deck.

    The 1D LTE comparand needs the deck too: it is defined as THAT deck's setup with the
    departures withheld (RYA-1045), and the synthesis route reads the deck to pair depths.
    """
    if deck in ("gerber-mean3d", "gerber-mean3d-lte"):
        return f"{element}@mean3D"
    if deck in ("gerber-nlte", "gerber-1d-lte"):
        return element
    return None


#: RYA-1233. Each graded pool: the derive_band_products flags that select it, the feed's
#: `tier` / `selector` token its products carry, and the routes that can measure it (EW
#: cannot reach the deep lines, and the Reference set includes them).
POOLS = {
    "reference": {"args": ["--lines-tier", "reference"], "tier": "REFERENCE",
                  "methods": ("synthesis",)},
    "codex":     {"args": ["--lines-tier", "graded"], "tier": "GRADED",
                  "methods": ("synthesis", "profile-fit")},
    "deep":      {"args": ["--lines-deep-graded"], "tier": "DEEPGRADED",
                  "methods": ("synthesis",)},
}


#: RYA-1233: published reference line sets (process step 7 -- the best lines, as close to
#: Asplund's as possible). Registry: one row per (element, ion, set); the pool name a cell
#: carries is "set:<SET_NAME>" and it is measured on the synthesis route only.
LINE_SET_REGISTRY = "data/reference/line_sets/REGISTRY.csv"
SET_POOL_PREFIX = "set:"


def star_graded_csv(row: dict, star: str) -> str:
    """The graded file a set pool dispatches for `star`: `<set>_graded_<star>.csv` where
    the builder wrote one (that star culled lines), else the star-agnostic `_graded.csv`
    -- every reference line with a priced gf -- else the full set."""
    from pathlib import Path
    from pipeline.line_sets import theoretical_codex
    # RYA-1351: a Theoretical Codex set's lines are admitted by Ryan's adoption, not by a
    # published gf uncertainty -- its graded file is empty by construction -- so every
    # declared line is measured.
    if theoretical_codex(row["set_name"]):
        return row["csv"]
    base = row.get("graded_csv") or row["csv"]
    if base.endswith("_graded.csv"):
        cand = base[:-len(".csv")] + f"_{star}.csv"
        if (Path(__file__).resolve().parents[1] / cand).exists():
            return cand
    return base


#: RYA-730: an UNGRADED every-line set cell with at least this many lines is fitted in chunk mode
#: (pipeline.synth_cache). A graded set never is: the two modes place the continuum differently
#: (typically 1e-4 of the flux, 6e-3 at worst), and 20 Mn I lines that gained a laboratory gf took
#: MN_GRADED_ALL from 99 to 106 VIS lines and would have changed the method of all of them.
CHUNK_MIN_LINES = 100


def synth_chunks(row: dict, star: str, lo: float, hi: float) -> bool:
    return (int(row.get("n_graded", 0) or 0) == 0
            and _set_lines_in(set_derivation_csv(row, star), lo, hi) >= CHUNK_MIN_LINES)


def _set_lines_in(rel: str, lo: float, hi: float) -> int:
    import csv
    from pathlib import Path
    root = Path(__file__).resolve().parents[1]
    with (root / rel).open(newline="", encoding="utf-8") as fh:
        return sum(lo <= float(r["wavelength_air_A"]) <= hi for r in csv.DictReader(fh))


def set_derivation_csv(row: dict, star: str) -> str:
    """The declared source file used to derive a published reference set.

    Grading is a publication and uncertainty decision, not a prerequisite for
    evaluating the cited line set.  In particular, a literature set can carry
    exact source gf values while its per-line uncertainty audit is incomplete.
    Derivation must still see those declared lines so cited NLTE/3D corrections
    can be emitted; the error budget keeps the resulting product held until the
    gf rung is resolved.
    """
    # A complete graded set keeps its existing star-specific cull.  When the
    # literature selection is only partially gradeable, retain every declared
    # source line so the cited model correction is still evaluated and the
    # unresolved gf term is handled by the final budget.
    if (str(row.get("solar_literature", "")).lower() == "true"
            and int(row.get("n_graded", 0) or 0) < int(row.get("n_lines", 0) or 0)):
        return row["csv"]
    return star_graded_csv(row, star)


def line_set(name: str, element: str, ion: str) -> dict | None:
    """The registry row of a published line set FOR THIS SPECIES, or None.

    A set name is not unique: SI_AGSS21 is one row per ion (9 Si I lines, 1 Si II line).
    Keyed on the name alone, the first row won and every Si II cell was handed the Si I
    file -- 7 of 7 lines "not in the synthesis list" (RYA-1233)."""
    import csv
    from pathlib import Path
    reg = Path(__file__).resolve().parents[1] / LINE_SET_REGISTRY
    if not reg.exists():
        return None
    with reg.open(newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if r["set_name"] == name and r["element"] == element and r["ion"] == ion:
                return r
    return None


#: The feed's `route` token for each dispatchable method (the products' own vocabulary).
ROUTE_TOKEN = {"profile-fit": "PROFILEFIT", "synthesis": "SYNTH"}


def permitted_methods(lo_A: float, hi_A: float, element: str = "") -> list[str]:
    """Every method this layer can dispatch that the band's policy permits, in policy order."""
    policy = band_policy.resolve_window(element, lo_A, hi_A)
    return [m for m in ("profile-fit", "synthesis") if m in policy.permitted_methods]


def method_for(descriptor: RunDescriptor) -> Method:
    """Which measurement method this band PERMITS -- from policy, never from taste.

    near-UV permits synthesis only; asking for a profile fit there is not a
    preference the caller gets to express.
    """
    policy = band_policy.resolve_window(descriptor.element, descriptor.lo_A, descriptor.hi_A)
    if descriptor.method is not None:
        if descriptor.method in permitted_methods(descriptor.lo_A, descriptor.hi_A,
                                                  descriptor.element):
            return descriptor.method
        raise RunNotPossible(
            f"band {policy.name} does not permit method {descriptor.method!r} "
            f"(permitted: {policy.permitted_methods})")
    if "profile-fit" in policy.permitted_methods:
        return "profile-fit"
    if "synthesis" in policy.permitted_methods:
        return "synthesis"
    raise RunNotPossible(
        f"band {policy.name} permits none of the methods this layer can dispatch "
        f"(permitted: {policy.permitted_methods})")


def _holding_spec(descriptor: RunDescriptor):
    """The HoldingSpec this run names, from the harness's own table.

    Read from `measure_band_ew` rather than restated here: a second list of
    holdings would be a second declaration of one fact, which is how RYA-845's
    double-count survived and what `loader_coverage` already refuses to repeat.
    """
    import sys
    from pathlib import Path
    root = Path(__file__).resolve().parents[1]
    if str(root / "scripts") not in sys.path:
        sys.path.insert(0, str(root / "scripts"))
    from measure_band_ew import _INSTRUMENT_HOLDINGS
    for spec in _INSTRUMENT_HOLDINGS.get(descriptor.instrument, ()):
        if spec.holding_id == descriptor.holding:
            return spec
    raise RunNotPossible(
        f"{descriptor.holding!r} is not wired for instrument {descriptor.instrument!r}. "
        f"It may be registered and still unreachable -- that is the RYA-904 shape, and "
        f"an unreachable holding reads to every caller exactly like having no data. "
        f"Wired: {[s.holding_id for s in _INSTRUMENT_HOLDINGS.get(descriptor.instrument, ())]}")


def resolve(descriptor: RunDescriptor, *, interpreter: str | None = None,
            ispec_dir: str | None = None) -> ResolvedRun:
    """Answer whether this run can happen, and emit its ordered steps.

    Every precondition here is one an operator had to hold in their head during
    RYA-933/934. None of them is checked by the drivers themselves, which is why
    each one failed silently or late at least once.
    """
    checks: list[Precondition] = []
    blocked: str | None = None

    try:
        method = method_for(descriptor)
    except RunNotPossible as exc:
        return ResolvedRun(descriptor, "synthesis", blocked_reason=str(exc))

    # ── 1. is the holding reachable at all, and does it cover this band ──────
    try:
        spec = _holding_spec(descriptor)
        covers = spec.covers(0.5 * (descriptor.lo_A + descriptor.hi_A),
                             0.5 * (descriptor.hi_A - descriptor.lo_A))
        checks.append(Precondition(
            "holding_wired", True, f"{descriptor.holding} -> reader {spec.reader!r}"))
        checks.append(Precondition(
            "holding_covers_band", covers,
            f"span {spec.span_A} vs requested {descriptor.lo_A}-{descriptor.hi_A} A"))
        if not covers:
            blocked = (f"{descriptor.holding} declares span {spec.span_A} and does not "
                       f"cover {descriptor.lo_A}-{descriptor.hi_A} A. NOT a failure -- "
                       f"we do not hold this window in this product.")
    except RunNotPossible as exc:
        checks.append(Precondition("holding_wired", False, str(exc)))
        blocked = str(exc)
        spec = None

    # ── 2. the telluric gate is consulted, never inferred from the instrument ─
    try:
        from pipeline.telluric_policy import gate_holding
        may_run, reason = gate_holding(descriptor.holding, descriptor.instrument)
        checks.append(Precondition("telluric_gate", bool(may_run), reason[:200]))
        if not may_run and blocked is None:
            blocked = f"telluric gate refuses {descriptor.holding}: {reason[:200]}"
    except Exception as exc:                                   # noqa: BLE001
        checks.append(Precondition("telluric_gate", False, f"gate could not answer: {exc}"))

    # ── 3. the continuum contract is a property of the HOLDING (RYA-904/713) ─
    if spec is not None:
        checks.append(Precondition(
            "continuum_contract", True,
            f"pre_normalised={spec.pre_normalised} -- "
            + ("the product ships its own continuum and the harness consumes it"
               if spec.pre_normalised else
               "the product ships NO continuum, so the harness must place one")))

    # ── 3b. the engine deck exists for this element (RYA-1233) ──────────────
    # The Gerber decks are registered per element (`gerber_nlte.DECKS`: Al, Fe and their
    # <3D> keys). Asking one for an element it has no deck for used to be discovered
    # inside the stage, after synthesis set-up -- every solar Si gerber cell FAILED that
    # way. It is a fact about the registry, so it is answered here, before dispatch.
    _deck_key = gerber_deck_key(descriptor.element, descriptor.engine_deck)
    if _deck_key is not None:
        try:
            from pipeline import gerber_nlte as _gn
            _have = _deck_key in _gn.DECKS
            _why = (f"Gerber deck {_deck_key!r} registered" if _have else
                    f"no Gerber deck registered for {_deck_key!r} (registered: "
                    f"{sorted(_gn.DECKS)}); --engine-b-deck {descriptor.engine_deck} cannot "
                    f"run for {descriptor.element}")
        except Exception as exc:                               # noqa: BLE001
            _have, _why = False, f"gerber_nlte could not be read: {type(exc).__name__}: {exc}"
        checks.append(Precondition("engine_deck_registered", _have, _why))
        if not _have and blocked is None:
            blocked = _why

    # ── 4. the engine's numpy ceiling, checked BEFORE dispatch (RYA-682) ─────
    if interpreter:
        checks.append(Precondition(
            "numpy_below_ceiling", True,
            f"caller pinned {interpreter}; the executor MUST verify "
            f"numpy < {'.'.join(map(str, NUMPY_CEILING))} before running -- above it "
            f"iSpec writes a zero-row artifact and exits 0"))
    else:
        checks.append(Precondition(
            "numpy_below_ceiling", False,
            f"no interpreter pinned. Synthesis needs numpy < "
            f"{'.'.join(map(str, NUMPY_CEILING))} (RYA-682); the default interpreter is "
            f"NOT guaranteed to satisfy it and the failure mode is a silent empty product."))
        if blocked is None:
            blocked = "no interpreter pinned and the engine has a hard numpy ceiling"

    # ── 5. the engine's environment ─────────────────────────────────────────
    checks.append(Precondition(
        "ispec_dir_set", bool(ispec_dir),
        f"ISPEC_DIR={ispec_dir}" if ispec_dir else
        "ISPEC_DIR unset -- synthesis resolves its line list RELATIVE TO THE REPO and "
        "dies on a path that was never staged there"))
    if not ispec_dir and blocked is None:
        blocked = "ISPEC_DIR unset; the synthesis step cannot find its line list"

    # ── 6. the ordered steps, each with the postcondition that proves it ─────
    env = {"ISPEC_DIR": ispec_dir} if ispec_dir else {}
    common = ["--element", descriptor.element, "--ion", descriptor.ion,
              "--lo", f"{descriptor.lo_A:g}", "--hi", f"{descriptor.hi_A:g}",
              "--instrument", descriptor.instrument, "--holding", descriptor.holding]
    steps: list[dict] = []
    if method == "profile-fit":
        steps.append({
            "name": "measure_ew", "script": "scripts/measure_band_profilefit.py",
            "args": common, "env": env, "interpreter": interpreter,
            "produces": f"data/measured/band_ew/{descriptor.key}_PROFILEFIT_ew.csv",
            "postcondition": "the EW table exists and has at least one row",
            "why_ordered_first": ("derive_band_products READS this table by filename; "
                                  "it does not measure. Reversing the order fails with "
                                  "'no measured EWs', which reads like missing data "
                                  "rather than a missing step."),
        })
    out_dir = deck_out_dir(descriptor.engine_deck)
    pool_args: list[str] = []
    if descriptor.pool and descriptor.pool.startswith(SET_POOL_PREFIX):
        _name = descriptor.pool[len(SET_POOL_PREFIX):]
        _row = line_set(_name, descriptor.element, descriptor.ion)
        if _row is None or method != "synthesis":
            why = (f"line set {_name!r} has no {descriptor.element} {descriptor.ion} row in "
                   f"{LINE_SET_REGISTRY}" if _row is None else
                   f"a published line set is measured on the synthesis route, not {method}")
            checks.append(Precondition("pool_route", False, why))
            if blocked is None:
                blocked = why
        else:
            # The set's declared source lines are the derivation input.  A missing
            # published gf uncertainty is charged by the final budget; it must not
            # suppress cited model corrections before that budget is assembled.
            pool_args = ["--lines-from-set",
                         f"{_name}={set_derivation_csv(_row, descriptor.star)}"]
            # RYA-730: an every-line pass over hundreds of neighbours shares its syntheses.
            if synth_chunks(_row, descriptor.star, descriptor.lo_A, descriptor.hi_A):
                pool_args.append("--synth-chunks")
    elif descriptor.pool is not None:
        spec = POOLS.get(descriptor.pool)
        if spec is None or method not in spec["methods"]:
            why = (f"pool {descriptor.pool!r} cannot be measured on the {method} route "
                   f"(pools: { {k: v['methods'] for k, v in POOLS.items()} })")
            checks.append(Precondition("pool_route", False, why))
            if blocked is None:
                blocked = why
        else:
            pool_args = list(spec["args"])
    steps.append({
        "name": "derive_products", "script": "scripts/derive_band_products.py",
        # RYA-1233: in a band that permits profile-fit the script takes the EW route
        # unless told otherwise, so a synthesis-route cell must say so.
        "args": common + ["--engine-b-deck", descriptor.engine_deck, "--out", out_dir]
                + pool_args
                + (["--force-synthesis"] if method == "synthesis"
                   and "profile-fit" in permitted_methods(descriptor.lo_A, descriptor.hi_A, descriptor.element)
                   else [])
                # A band's synthesis list can start inside the band (VIS: the GES v6 list
                # starts at 4200 A, the band at 3780). Narrow to it, named in the stem and
                # provenance, rather than fail the cell.
                + (["--clip-to-synthesis-list"] if method == "synthesis" else [])
                # RYA-470: the IR hyperfine special case (pipeline.free_continuum).
                + ([_FC.FLAG] if descriptor.continuum == _FC.FREE else []),
        "env": env, "interpreter": interpreter,
        "produces": f"{out_dir}/{descriptor.key}_"
                    f"{ROUTE_TOKEN[method]}_products.csv",
        "postcondition": "the products table exists and every treatment carries a value "
                         "and an ErrorBudget; a zero-row product is a FAILURE, not a null",
    })
    return ResolvedRun(descriptor, method, checks, steps, blocked)
