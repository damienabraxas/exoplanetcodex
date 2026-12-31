"""
run_pipeline.py
===============
Single, honest entry point for the Exoplanet Codex abundance pipeline.

This is a THIN DRIVER (RYA-541): it only orchestrates the REAL stage run()s in
order and surfaces their own loud guards. It does NOT generate data, does NOT
hold star parameters, and does NOT paper over unimplemented stages.

The real, validated sequence (the path that produces the banked solar numbers):

    spectra_normalize.run(star)   → continuum-normalize the FITS spectrum
    lines_fit.run(star)           → measure equivalent widths
   [params_stellar.run(star)]     → CONDITIONAL: only for stars that must SOLVE a
                                     spectroscopic-equilibrium parameter (Teff/logg/ξ);
                                     pinned calibrators (solar/Procyon/αCen) skip it
    abundances_derive.run(star)   → EW → A(X) abundances (params pinned from stars.yaml)
    uncertainty_stack.run(star)   → Type A + Type B uncertainty budget
    ratios_interpret.run(star)    → [X/Fe], Mg/Si, C/O, science outputs

There is NO synthetic-acquire step: the real path reads FITS directly inside
spectra_normalize. Linelist loading is internal to abundances_derive (via
data/linelists/loader.py), so there is no separate lines_load stage in the driver.

Star parameters come ONLY from config/stars.yaml via get_star_params() — the
driver never hardcodes them (RYA-292/298).

RYA-1222 adds a SECOND, independent mode on the same entry point. `--element X`
does not run the whole-star chain above; it delegates to `pipeline.run_matrix`,
which expands (star, element) into the full (band x holding x ion x engine) matrix
and drives the RYA-767 resolver over every cell. The two modes share nothing but
this file: the whole-star path is unchanged and is what runs when `--element` is
absent, so nothing that worked before this ticket behaves differently.

RYA-1233 adds `--all-elements`: every canonical element of the star, Fe first, each
through the same `run_matrix.run()`, with an Fe gate and ONE sweep report
(`data/results/orchestrator/<star>_SWEEP_latest.json`). See `pipeline/run_sweep.py`.
--element / --all-elements is the PRODUCTION path. The whole-star chain is the
pre-RYA-1000 legacy path, kept unchanged and announced by a banner when it runs.

Usage:
    python run_pipeline.py --list-stars
    python run_pipeline.py --star solar
    python run_pipeline.py --star solar --validate-only   # stop after the params stage

    # RYA-1222 -- the (band x holding x ion x engine) matrix for one element
    python run_pipeline.py --star solar --element Si --dry-run
    python run_pipeline.py --star solar --element Si
    python run_pipeline.py --star solar --element Fe --band VIS --engine ts-lte

    # RYA-1233 -- every canonical element, Fe first, one sweep report
    python run_pipeline.py --star solar --all-elements --dry-run
    python run_pipeline.py --star solar --all-elements --interpreter ~/venv_rya1103/bin/python

Naming convention — pipeline scripts use the subject_action pattern:
    spectra_*  lines_*  params_*  abundances_*  uncertainty_*  ratios_*
"""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import sys

from config.constants import get_star_params

# The REAL stages the driver orchestrates. (spectra_acquire / lines_load are NOT
# imported here: acquire's run() is a demo inspector only, and linelist loading is
# internal to abundances_derive — see RYA-541.)
#
# 🔴 RYA-1222 — imported INSIDE the whole-star path, not at module load. They used
# to be top-level, which meant every mode of this driver paid for every stage: on
# Python 3.9 `pipeline/abundances_derive.py:835` evaluates `str | None` at class-body
# time and raises TypeError, so `run_pipeline.py --help` and the new --element matrix
# (which loads NONE of these six) both died on an unrelated stage. One broken stage
# taking down a mode that never calls it is not thin-driver behaviour. The whole-star
# sequence itself is untouched: same six stages, same order, same guards — they are
# just resolved when that path runs instead of when the file is read.
def _whole_star_stages():
    from pipeline.spectra_normalize import run as normalize
    from pipeline.lines_fit         import run as fit_lines
    from pipeline.params_stellar    import run as solve_params
    from pipeline.abundances_derive import run as derive
    from pipeline.uncertainty_stack import run as uncertainty
    from pipeline.ratios_interpret  import run as interpret
    return normalize, fit_lines, solve_params, derive, uncertainty, interpret

# ── The star ladder ───────────────────────────────────────────────────────────
# The observing/analysis ladder, in order. Every id MUST resolve via
# get_star_params (config/stars.yaml is the single source of truth). We validate
# that HERE so a stale or unbacked id is reported at startup rather than crashing
# mid-run — this is what killed the old RYA-42 map (it listed hd89307 / gl581 /
# a bare HD id that no longer resolve). Ids without a stars.yaml record are shown
# as "pending" and are NOT runnable (no fabricated parameters).
_PROGRAM_LADDER = [
    'solar', 'procyon', 'alpha_cen_a', 'alpha_cen_b', 'tau_boo', '55cnc_a',
]
STARS: list[str] = []
UNAVAILABLE: list[str] = []
for _sid in _PROGRAM_LADDER:
    try:
        get_star_params(_sid)
        STARS.append(_sid)
    except KeyError:
        UNAVAILABLE.append(_sid)

# Spectroscopic-equilibrium parameters. A star needs the params_stellar SOLVER
# only when its stars.yaml `solve` set contains one of these; [Fe/H] is always
# an output of abundances_derive itself, not something params_stellar solves.
_EQUILIBRIUM_PARAMS = {'teff', 'logg', 'xi'}


def _needs_param_solve(star_id: str) -> bool:
    """True iff the star must SOLVE a spectroscopic-equilibrium parameter (so the
    params_stellar stage applies). Pinned calibrators (solve = [feh] only) → False."""
    solve = set(get_star_params(star_id).get('solve', []))
    return bool(solve & _EQUILIBRIUM_PARAMS)


def _stage(name: str, fn, star_id: str, ticket: str | None = None):
    """Run a stage, converting an unimplemented-stage NotImplementedError into a
    clear, deliberate STOP (never a bare stub traceback). The stage's own loud
    prerequisite guards (e.g. 'Run spectra_normalize.py first') propagate as-is."""
    print(f"\n▶ {name}")
    try:
        return fn(star_id)
    except NotImplementedError as exc:
        ref = f" — see {ticket}" if ticket else ""
        raise SystemExit(
            f"\nSTOP: pipeline stage '{name}' is not yet implemented{ref}.\n"
            f"run_pipeline.py is a thin driver; it will not fabricate this stage's "
            f"output. Implement the stage, then re-run.\n(underlying: {exc})"
        ) from exc


#: RYA-1222. The matrix-only flags, and the whole-star flags they must not be
#: silently mixed with. `--dry-run` without `--element` would otherwise run the
#: REAL whole-star chain while the operator believed nothing was executing, which
#: is a silent-wrong of the worst kind: it writes.
_MATRIX_ONLY = ('ion', 'band', 'instrument', 'engine', 'route', 'pool', 'dry_run',
                'interpreter', 'ispec_dir')


def _refuse_matrix_flags_without_element(parser, args) -> None:
    given = [f'--{f.replace("_", "-")}' for f in _MATRIX_ONLY if getattr(args, f, None)]
    if given and not (args.element or getattr(args, 'all_elements', False)):
        parser.error(
            f"{', '.join(given)} {'is' if len(given) == 1 else 'are'} matrix-mode "
            f"flag{'' if len(given) == 1 else 's'} and only mean something with "
            f"--element or --all-elements. Without one this driver runs the whole-star "
            f"chain, which would have ignored them and executed for real.")
    # RYA-1233: the sweep derives each element's ion axis itself (the bare `Fe` entry
    # runs Fe I because `Fe II` is its own target). A global --ion would either empty
    # most elements or re-run ions another entry owns, so it is refused, not guessed.
    if getattr(args, 'all_elements', False) and getattr(args, 'ion', None):
        parser.error("--ion is per-element; with --all-elements the ion axis comes from "
                     "elements_master.json and the graded pool. Use --element X --ion I.")


#: RYA-1233: what an element run reads. Roots are listed for the record; the keys must exist.
CHECK_KEYS = ('engines.ispec', 'engines.synth_python', 'data.spectra_kitt_peak', 'data.vald_raw')
CHECK_ROOTS = ('data', 'srv_solar', 'grids')


def check_paths() -> int:
    """Print every path the orchestrator needs on this host; 1 if any is missing."""
    import os
    from config.constants import codex_path, codex_root, _path_register
    reg, bad = _path_register(), 0
    for name in CHECK_ROOTS:
        r = reg['roots'][name]
        p = codex_root(name)
        src = f"${r['env']}" if os.environ.get(r['env']) else 'Sirius default'
        ok = p.is_dir()
        bad += not ok
        print(f"{'ok ' if ok else 'MISSING'}  root {name:<10} {p}  [{src}]")
    for key in CHECK_KEYS:
        e = reg['entries'][key]
        p = codex_path(key)
        src = f"${e['env']}" if e.get('env') and os.environ.get(e['env']) else f"root {e['root']}"
        ok = p.exists()
        bad += not ok
        print(f"{'ok ' if ok else 'MISSING'}  {key:<24} {p}  [{src}]")
    if bad:
        print(f"{bad} missing. On Sirius every default should resolve; elsewhere "
              f"`source config/hosts/<host>.env` first.")
    return int(bool(bad))


#: RYA-1233. Where the synthesis interpreter and the iSpec tree come from when no
#: flag names them, first match wins. CODEX_SYNTH_PYTHON is the ticket's name;
#: CODEX_INTERPRETER is the one `run_matrix.run()` already read before this ticket,
#: kept so an existing Sirius environment does not silently lose its pin.
_INTERPRETER_ENV = ('CODEX_SYNTH_PYTHON', 'CODEX_INTERPRETER')
_ISPEC_ENV = ('ISPEC_DIR',)

#: Printed before the whole-star chain runs. RYA-1233: it is entirely pre-RYA-1000
#: code and is NOT the production path; retiring it is a separate decision.
LEGACY_BANNER = ("LEGACY whole-star chain (pre-RYA-1000 modules). "
                 "Production path is --element / --all-elements.")


def _from_env(names) -> tuple[str, str]:
    import os
    for n in names:
        if os.environ.get(n):
            return os.environ[n], n
    return '', ''


def _resolve_engine_env(args) -> tuple[str, str]:
    """(interpreter, ispec_dir) from flags, else env; ONE loud warning if neither."""
    from config.constants import codex_path, synth_interpreter
    interp, i_src = (args.interpreter, '--interpreter') if args.interpreter \
        else _from_env(_INTERPRETER_ENV)
    ispec, s_src = (args.ispec_dir, '--ispec-dir') if args.ispec_dir \
        else _from_env(_ISPEC_ENV)
    # RYA-1233: no flag, no env -> the path register's host default (Sirius needs none).
    if not interp and synth_interpreter():
        interp, i_src = synth_interpreter(), 'path register engines.synth_python'
    if not ispec and codex_path('engines.ispec').is_dir():
        ispec, s_src = str(codex_path('engines.ispec')), 'path register engines.ispec'
    missing = [what for what, val in
               ((f"interpreter (--interpreter or ${' / $'.join(_INTERPRETER_ENV)})", interp),
                (f"iSpec tree (--ispec-dir or ${' / $'.join(_ISPEC_ENV)})", ispec))
               if not val]
    if missing:
        bar = '!' * 78
        print(f"{bar}\n!!! WARNING: no {' and no '.join(missing)} is set.\n"
              f"!!! Every SYNTHESIS cell will resolve BLOCKED (RYA-682 numpy ceiling / "
              f"ISPEC_DIR precondition).\n!!! Continuing -- the report will show it.\n{bar}",
              file=sys.stderr, flush=True)
    else:
        print(f"engine env: interpreter={interp} [{i_src}]  ispec_dir={ispec} [{s_src}]")
    return interp, ispec


def main() -> None:
    parser = argparse.ArgumentParser(
        description='Exoplanet Codex — stellar abundance pipeline (thin driver)',
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument('--star', choices=STARS,
                        help='Target star id (resolves via config/stars.yaml)')
    parser.add_argument('--validate-only', action='store_true',
                        help='Run only through the stellar-parameter stage, then stop')
    parser.add_argument('--list-stars', action='store_true',
                        help='List runnable star ids and exit')

    # ── RYA-1222: the element matrix ─────────────────────────────────────────
    # Validated against data/config/elements_master.json inside run_matrix, not by
    # an argparse `choices` list here: a second copy of the 27-element vocabulary
    # in this file is exactly the drift RYA-914 sweeps for.
    m = parser.add_argument_group(
        'element matrix (RYA-1222)',
        'Given --element, drive the full (band x holding x ion x engine) matrix for '
        'that element instead of the whole-star chain. Every cell gets a terminal '
        'status and a reason; one cell failing never stops the rest.')
    which = m.add_mutually_exclusive_group()
    which.add_argument('--element',
                       help='Element symbol as data/config/elements_master.json spells '
                            'it (e.g. Si, Fe, "Fe II"). Drives the matrix mode.')
    which.add_argument('--all-elements', action='store_true',
                       help='RYA-1233: every canonical element in elements_master.json, '
                            'Fe first, with the Fe gate; writes <star>_SWEEP_latest.json.')
    m.add_argument('--ion', action='append', metavar='ION',
                   help='Limit to one ion (repeatable). Default: every ion the graded '
                        'pool holds a line for.')
    m.add_argument('--band', action='append', metavar='BAND',
                   help='Limit to one band (repeatable). Default: all.')
    m.add_argument('--instrument', action='append', metavar='ID',
                   help='Limit to one instrument_id or holding_id (repeatable). '
                        'Default: all.')
    m.add_argument('--engine', action='append', metavar='DECK',
                   help='Limit to one engine deck (repeatable). Default: all live decks '
                        'bound to data/catalog/model_registry.csv.')
    m.add_argument('--route', action='append', choices=('profile-fit', 'synthesis'),
                   help='RYA-1233: limit to one measurement route (repeatable). Default: '
                        'every route the band permits, each its own product.')
    m.add_argument('--pool', action='append', choices=('set', 'reference', 'codex', 'deep'),
                   help='RYA-1233: limit to one graded pool (repeatable); `set` = the published '
                        'reference line sets (Asplund, Elgueta, ...). Default: every '
                        'graded pool the route can measure. The ungraded all-lines pool '
                        'is never dispatched (governing process step 7).')
    m.add_argument('--options', action='store_true',
                   help='RYA-1315: with --element, print every value --ion/--band/--instrument/'
                        '--engine/--route/--pool can take (JSON) and exit.')
    m.add_argument('--request', metavar='JSON',
                   help='RYA-1315: run a saved RunRequest (pipeline/run_request.py): mode '
                        '"full" or "select" plus the chosen axes -- what a front end submits.')
    m.add_argument('--force', action='store_true',
                   help='RYA-1315: re-run the selected cells even where the ledger calls them '
                        'current -- the one-off for a change inputs_hash cannot see (a library '
                        'module). Needs a narrowing filter; with --publish, only those cells '
                        'are priced, published and (if held) withdrawn.')
    m.add_argument('--lines', metavar='CSV',
                   help='RYA-1388: a line list (`wavelength_air_A`, optional `species`/`ep_eV`; '
                        'atomic data in it is ignored -- ours is used). With --patch: refit '
                        'only these lines of each selected synthesis cell and reuse every '
                        'other line from the published stage. Each line must be in the pool.')
    m.add_argument('--patch', action='store_true',
                   help='RYA-1388: run --lines as a patch of the published products (needs '
                        '--route synthesis and a narrowing filter).')
    m.add_argument('--reuse-from', metavar='DIR',
                   help='RYA-730: with --lines --patch, reuse the fits of a COPY of '
                        'data/results/band_products (finished, unpublished cells) instead of the '
                        'published stage. Every gate after the fit is applied again.')
    m.add_argument('--publish', action='store_true',
                   help='RYA-1233: after the run, governing-process steps 11-16 -- RYA-587 '
                        'budget legs, assemble, publish through publish_product, literature '
                        'check, coverage report (pipeline/element_publish.py).')
    m.add_argument('--prepare', action='store_true',
                   help='RYA-1233: governing-process steps 1-8 BEFORE measuring -- published '
                        'sets + authors\' gf, gf-source classification, cull candidates, NLTE '
                        'coverage, holdings at rest, literature -- one report to review.')
    m.add_argument('--apply', action='store_true',
                   help='with --prepare: write the reviewed plan (gf adoptions, added lines).')
    m.add_argument('--cull', action='store_true',
                   help='with --prepare --apply: ALSO cull the cull candidates (a human decision; '
                        'the run itself never culls -- RYA-1251).')
    parser.add_argument('--check-paths', action='store_true',
                        help='RYA-1233: resolve every path the orchestrator needs on THIS host '
                             '(path register + config/hosts/<host>.env) and exit 1 if any is missing.')
    m.add_argument('--coverage', action='store_true',
                   help='RYA-1233: print the definition-of-done table (every band x holding x '
                        'ion x grade x treatment: PUBLISHED / HELD / NOT_RUN) and exit.')
    m.add_argument('--asplund-mu1', action='store_true',
                   help='RYA-1350: measure the element\'s Asplund line set the way Asplund does '
                        '(disk-centre intensity, mu=1, Liege atlas) and record it for --coverage.')
    m.add_argument('--gap-register', action='store_true',
                   help='RYA-1378: write the element\'s Atomic Data Gap Register (every line the '
                        'grading keeps out of the reference pool, for future lab/theory study) '
                        'to data/audit/atomic_gap_register/ and exit. Also runs at the end of '
                        'every element run.')
    m.add_argument('--jobs', type=int, default=1, metavar='N',
                   help='RYA-1233: run up to N matrix cells in parallel (planning stays '
                        'serial; only execution fans out). Default 1.')
    m.add_argument('--dry-run', action='store_true',
                   help='Expand, resolve and report intended statuses; execute nothing.')
    m.add_argument('--interpreter', metavar='PATH',
                   help='Synthesis Python (must sit under the RYA-682 numpy ceiling). '
                        'Default: $CODEX_SYNTH_PYTHON, then $CODEX_INTERPRETER.')
    m.add_argument('--ispec-dir', metavar='PATH',
                   help='iSpec source tree. Default: $ISPEC_DIR.')
    args = parser.parse_args()

    if args.check_paths:
        sys.exit(check_paths())

    if args.list_stars:
        print("\nRunnable stars (resolve via config/stars.yaml):")
        for sid in STARS:
            p = get_star_params(sid)
            kind = 'SOLVE ' + ','.join(sorted(set(p.get('solve', [])) & _EQUILIBRIUM_PARAMS)) \
                if _needs_param_solve(sid) else 'pinned'
            print(f"  {sid:<14} Teff={p['teff']:.0f}  ({kind})")
        if UNAVAILABLE:
            print("\nPending (in the program ladder but no stars.yaml record yet — not runnable):")
            for sid in UNAVAILABLE:
                print(f"  {sid:<14} (add a config/stars.yaml entry before running)")
        print()
        sys.exit(0)

    if args.request:
        # RYA-1315: a saved request carries its own star, element and selection; flags on
        # top of it would be a second, silent selection.
        _req = json.loads(Path(args.request).read_text())
        mixed = [f for f in ('ion', 'band', 'instrument', 'engine', 'route', 'pool', 'force',
                             'publish', 'dry_run') if getattr(args, f, None)]
        if mixed or args.element or args.star:
            parser.error(f"--request carries the whole run; drop "
                         f"{['--' + f.replace('_', '-') for f in mixed] or '--star/--element'}")
        args.star, args.element = _req.get('star'), _req.get('element')

    _refuse_matrix_flags_without_element(parser, args)

    if not args.star:
        parser.print_help()
        sys.exit(1)

    star_id = args.star

    # ── RYA-1233: the sweep. Delegates entirely; decides nothing itself. ──────
    if args.all_elements:
        from pipeline import run_sweep
        interp, ispec = _resolve_engine_env(args)
        doc = run_sweep.run_sweep(
            star_id, bands=args.band, instruments=args.instrument,
            engines=args.engine, methods=args.route, pools=args.pool,
            dry_run=args.dry_run,
            interpreter=interp or None, ispec_dir=ispec or None)
        sys.exit(1 if run_sweep.failed(doc) else 0)

    # ── RYA-1222: matrix mode. Delegates entirely; decides nothing itself. ────
    if args.element and args.prepare:
        from pipeline import element_prepare
        rep = element_prepare.prepare(star_id, args.element)
        print(element_prepare.render(rep))
        if args.apply:
            done = element_prepare.apply(star_id, args.element, rep,
                                         cull=getattr(args, 'cull', False))
            print(f"applied: {done}")
            rep = element_prepare.prepare(star_id, args.element)
            print(element_prepare.render(rep))
        sys.exit(0 if rep["ready"] else 3)

    if args.element and args.asplund_mu1:
        import subprocess
        interp, ispec = _resolve_engine_env(args)
        env = {**os.environ, 'CODEX_SYNTH_CACHE': '0'}
        if ispec:
            env['ISPEC_DIR'] = ispec
        sys.exit(subprocess.run([interp or sys.executable, str(Path(__file__).parent / 'scripts/asplund_mu1.py'),
                                 args.element.split()[0]], env=env).returncode)

    if args.element and args.coverage:
        from pipeline import coverage_report
        cov = coverage_report.coverage(star_id, args.element)
        from pipeline import line_coverage
        line_coverage.persist(cov["line_coverage"], star_id, args.element.split()[0])
        print(coverage_report.render(cov))
        sys.exit(0 if cov["done"] else 3)

    if args.element and args.gap_register:
        from pipeline import gap_register
        symbol = args.element.split()[0]
        print(gap_register.render(gap_register.write(symbol, star_id)))
        sys.exit(0)

    if args.element and args.options:
        from pipeline import run_request
        print(json.dumps(run_request.options(star_id, args.element), indent=1))
        sys.exit(0)

    if args.element or args.request:
        # RYA-1315: the CLI builds the same RunRequest a front end would -- mode 'full' (every
        # cell) or 'select' (the chosen axes) -- and runs it through run_request.execute.
        from pipeline import run_matrix, run_request
        interp, ispec = _resolve_engine_env(args)
        if args.request:
            req = run_request.RunRequest.from_json(args.request)
        else:
            sel = dict(ions=args.ion, bands=args.band, instruments=args.instrument,
                       engines=args.engine, routes=args.route, pools=args.pool)
            req = run_request.RunRequest.from_dict(dict(
                star=star_id, element=args.element,
                mode="select" if any(sel.values()) else "full", **sel,
                force=args.force, publish=args.publish and not args.dry_run,
                dry_run=args.dry_run, jobs=args.jobs,
                lines=args.lines or "", patch=args.patch, reuse_from=args.reuse_from or ""))
        try:
            out = run_request.execute(req, interpreter=interp or None,
                                      ispec_dir=ispec or None)
        except run_matrix.MatrixError as exc:
            raise SystemExit(f"\nSTOP: the matrix could not be built.\n{exc}") from exc
        except ValueError as exc:
            raise SystemExit(f"\nSTOP: {exc}") from exc
        report, s = out["report"], out["publish"]
        from pipeline.run_sweep import executed
        print(f"executed: {executed(report)} stage dispatch(es)"
              f"{' (dry-run)' if req.dry_run else ''}")
        if s is not None:
            from pipeline import element_publish
            print(f"publish: {len(s['published'])} published, {len(s['held'])} held, "
                  f"{len(s['dropped'])} dropped -- "
                  f"{element_publish.budget_dir(req.star, req.element)}/publish_summary.json")
        incomplete = s is not None and not s["coverage"]["done"]
        if incomplete:
            # RYA-1349: the element is not complete -- a treatment, instrument or cell is
            # still owed (the Ca ENGINE-A miss). The products written stay; the run says
            # NOT DONE and exits 3, the code `--coverage` uses (a FAILED cell keeps 1).
            owed = s["coverage"]["owed"]
            print(f"\nELEMENT NOT COMPLETE: {len(owed)} cell(s) owed")
            for r in owed[:40]:
                print(f"  {r['outcome']:8} {r['band']:11} {r['holding'][:32]:32} {r['ion']:2} "
                      f"{r['grade'][:16]:16} {r['treatment']:20} {r['reason'][:80]}")
        # A cell that FAILED is a real failure and the exit code must say so, or a
        # CI job reads a green run off a report full of broken cells. BLOCKED and
        # NOT_READY are honest empties and do NOT fail the run -- they are the
        # documented output this layer exists to produce (RYA-1187).
        sys.exit(1 if report["counts"][run_matrix.FAILED] else 3 if incomplete else 0)

    # RYA-1233: the legacy path is announced before anything of it runs.
    print(f"\n{'#'*78}\n# {LEGACY_BANNER}\n{'#'*78}", flush=True)

    (normalize, fit_lines, solve_params,
     derive, uncertainty, interpret) = _whole_star_stages()

    print(f"\n{'='*62}")
    print(f"  Exoplanet Codex Pipeline  |  {star_id}")
    print(f"{'='*62}")

    # 1–2. Normalize the spectrum, then measure EWs. (Both carry their own loud
    #      'run the previous stage first' guards if an upstream output is stale.)
    _stage('spectra_normalize', normalize, star_id)
    _stage('lines_fit', fit_lines, star_id)

    # 3. Stellar parameters — CONDITIONAL. Only stars that must solve an equilibrium
    #    parameter (55 Cnc ξ; synthetic_no_logg) invoke params_stellar; pinned
    #    calibrators skip it entirely. While params_stellar is the RYA-537 stub, a
    #    solve-star STOPS here with a clear message (never a silent proceed).
    #    (When RYA-537 lands, feed its solved params into abundances_derive via
    #    stellar_params_override at the call below.)
    if _needs_param_solve(star_id):
        _stage('params_stellar', solve_params, star_id, ticket='RYA-537')
    else:
        print("\n▶ params_stellar — SKIPPED (parameters pinned in stars.yaml)")

    if args.validate_only:
        print(f"\n✓  --validate-only: stopped after the parameter stage for {star_id}.")
        return

    # 4. Abundances (the validated EW → A(X) stage; params pinned from stars.yaml).
    _stage('abundances_derive', derive, star_id)

    # 5–6. Post-processing stages. Both are currently stubs (flagged in RYA-536);
    #      the driver STOPS with a clear message rather than skipping silently.
    _stage('uncertainty_stack', uncertainty, star_id, ticket='RYA-536')
    _stage('ratios_interpret', interpret, star_id, ticket='RYA-536')

    print(f"\n✓  Pipeline complete for {star_id}.")


if __name__ == '__main__':
    main()
