#!/usr/bin/env python3
"""THE source of truth for published element products — RYA-1034.

WHY THIS EXISTS. A real, current, four-arm 3D-NLTE result (A(Fe I) VIS = 7.511, n=50)
was produced on Sirius and then could not be found: it lived in `~/out_g3d_9e651a/`,
an ad-hoc directory, on the only machine that can run that leg. Meanwhile every Mac
copy of `rya817_3dnlte_products.csv` still held the superseded ungraded 7.604, and
`data/results/band_products/` is GITIGNORED, so nothing about any of it was under
version control. The value existed in a Linear ticket and nowhere else durable.

That is not a one-off. It is the third time this week a result outlived its artifact.

THE RULE THIS FILE ENFORCES: a product is published HERE or it does not exist.

  data/products/solar/<El>.json      <- git-TRACKED, one file per element

Tracked, not ignored: the whole failure above is what a gitignored product directory
buys you. These files are small (values and provenance, never per-line data), so they
cost nothing to version and they diff readably.

FOUR PROPERTIES, each of which was violated at least once this week:

  1. ONE KEY, ONE CURRENT VALUE. A product is identified by
     (element, ion, band, instrument, holding, tier, treatment). Publishing the same key
     twice UPDATES it. No glob decides which of five copies wins.
  2. NOTHING IS EVER DELETED. A changed value moves to `superseded` with the reason and
     the timestamp (RYA-711: quarantined, never culled). You can always answer "what did
     this say yesterday, and why did it change".
  3. A CHANGE NEEDS A STATED REASON. Overwriting a differing value without `--reason`
     is refused. "We only change it when there's a damn good reason" is a check, not an
     aspiration.
  4. PROVENANCE TRAVELS WITH THE NUMBER. host, absolute source path, sha256, and the
     artifact's own mtime. Copying a foreign artifact without this is laundering
     (RYA-772); with it, the row states exactly where it came from and can be re-verified.

Idempotent: re-publishing byte-identical content is a no-op and does NOT bump the
version, so a re-run in a loop cannot inflate the history.
"""
from __future__ import annotations

import argparse
import datetime as _dt
import hashlib
import json
import math
import os
import re
import socket
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from pipeline import error_budget             # noqa: E402  RYA-1212
from pipeline import product_eligibility as pe  # noqa: E402  RYA-1097
from pipeline import treatment_axes            # noqa: E402  RYA-1100
STORE = ROOT / "data" / "products"
SCHEMA = "codex.element_product/1"



def write_feed(out: Path, doc: dict) -> None:
    """Write the feed, REBUILDING the plot grid first (RYA-1102).

    🔴 THE GRID MUST NEVER BE LEFT BEHIND. The defect RYA-1102 fixes was a plot fed by a
    build-time artifact nobody regenerated: its Kitt Peak rows were pre-continuum-fix
    values, repeated three times each, long after the products had moved. Deriving the
    grid on every write is what makes "re-run a product and the site updates" true rather
    than aspirational -- and it is why this is a helper instead of a step someone has to
    remember at three separate call sites.

    ⚠️ `ensure_ascii` stays at its DEFAULT. Every display name contains "·", and writing
    it literally reformats every line carrying one -- a whole-file diff that hides the
    real change and that the next publish immediately reverts.
    """
    from pipeline import molecular_model_form, plot_grid
    from pipeline.uncertainty_contract import (ASPLUND_BASIS, ASPLUND_LEGACY_3DNLTE_BASIS,
                                               asplund_terms, assert_publication_feed,
                                               legacy_3dnlte_asplund_terms, molecule_of)
    for product in doc.get("products") or []:
        if "uncertainty" in product:
            terms = asplund_terms(product["uncertainty"], molecule_of(product),
                                  molecular_model_form.indicator_key(product))
            basis = ASPLUND_BASIS
        else:                                 # legacy: only a 3D-NLTE row with its per-line file
            terms = legacy_3dnlte_asplund_terms(product)
            basis = ASPLUND_LEGACY_3DNLTE_BASIS
            if terms is None:
                continue                      # other legacy rows stay byte-identical
        product["sigma_asplund"] = None if terms is None else math.hypot(*terms)
        product["sigma_asplund_stat"] = None if terms is None else terms[0]
        product["sigma_asplund_syst"] = None if terms is None else terms[1]
        product["sigma_asplund_basis"] = basis
        # RYA-1317: a 1D-LTE CNO result is combined on Asplund's 3D scale. The shift is
        # stamped beside A, never applied to it; the family combiner adds it.
        group = (molecular_model_form.group_terms(molecular_model_form.indicator_key(product))
                 if product.get("treatment") == "1D-LTE" else None)
        product.pop("asplund_3d_shift", None)
        product.pop("asplund_3d_shift_basis", None)
        if group is not None:
            product["asplund_3d_shift"] = group["shift_3d_dex"]
            product["asplund_3d_shift_basis"] = (
                f"{group['source']}: {group['table3_row']} 3D minus 1D MARCS LTE")
    try:
        previous = json.loads(out.read_text()) if out.exists() else None
    except (ValueError, OSError):
        previous = None
    assert_publication_feed(doc, previous=previous)
    doc["plot_grid"] = plot_grid.build(doc.get("products") or [])
    out.write_text(json.dumps(doc, indent=2) + '\n')


def _sha256(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _now() -> str:
    return _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def display_name(treatment: str, *, gf: str | None, route: str | None,
                 model: str | None = None) -> str:
    """The RYA-906 axis name, DERIVED. Never typed here, never assembled from a map.

    🔴 RYA-1100 — THIS FUNCTION USED TO HAND-TYPE A `_DISPLAY` DICT, under a comment
    claiming the name was "derived, never stored by hand". It published two real defects:

      * `"1D-LTE"` and `"ENGINE-B"` both mapped to "Synth · 1D-LTE". They are not a
        collision -- `treatment_axes.LEGACY` declares IDENTICAL axes for the two, so they
        are one product wearing two labels, and 13 of 15 live ENGINE-B rows were
        byte-identical to a 1D-LTE row in the same cell. The map made a duplicate look
        like a naming accident.
      * `"ENGINE-A"` mapped to "EW · 1D-NLTE · Bergemann" unconditionally, so all 22 live
        ENGINE-A products on route=SYNTH were displayed as EW measurements. RYA-1002 had
        already removed the pinned route from `_ROUTE_BY_LABEL` for precisely this reason;
        the publisher's private map kept asserting it.

    The route is passed as a WITNESS (`route_token`), not baked into a special case. The
    old `startswith("PROFILEFIT")` branch only ever rescued `1D-LTE`, which is why
    ENGINE-A stayed wrong -- a per-label patch cannot fix a per-axis defect.

    An unknown treatment RAISES (`UnknownTreatment`) rather than falling back to its own
    label. A label rendered as a name is how a product ships under a token no one owns.
    """
    # 🔴 THE POOL VOCABULARY IS `treatment_axes.GF_POOLS`, NOT A LOCAL SPELLINGS LIST.
    # The first version of this fix kept a set {"lab", "cited lab", "gf scale (cited
    # lab)"} -- and "gf scale (cited lab)" is a value of the `dominant` ERROR-TERM column,
    # not a gf pool at all. A permissive spellings list is what let an error budget be
    # read as a pedigree; reading the declared axis vocabulary makes that impossible, and
    # anything outside it means "not stated" -> the pool LEGACY declares for the label.
    pool = str(gf or "").strip().lower()
    # RYA-1233: the row's own MODEL is a witness too. ENGINE-A's legacy axis is Bergemann
    # (Fe's MPIA grid), but Si's ENGINE-A rows are the Amarsi 2020 grid and their products
    # say `model=amarsi` -- the display read "1D-NLTE · Bergemann" on an Amarsi correction.
    m = str(model or "").strip().lower()
    return treatment_axes.display_for(
        str(treatment), route_token=route,
        gf=(pool if pool in treatment_axes.GF_POOLS else None),
        model=(m if m in treatment_axes.MODELS else None))


#: The route TOKEN a published record carries, from the strongest witness in the row.
#: `treatment_axes.ROUTE_BY_PRODUCT_TOKEN` is the reverse map; this is the forward one and
#: it is derived from that dict so the two cannot drift.
_TOKEN_BY_ROUTE = {"ew": "PROFILEFIT", "synth": "SYNTH"}


def _route_from_row(r) -> str | None:
    """This ROW's route token, or None if the row does not say (RYA-1100).

    Reads `handler` first (RYA-869's authoritative witness), then the row's own `route`
    column. Returns None rather than a default -- the caller falls back to the file-wide
    flag, and a row that says nothing must not be made to look like it said something.
    """
    h = str(r.get("handler") or "").strip()
    own = treatment_axes.ROUTE_BY_HANDLER.get(h)
    if not own:
        own = str(r.get("route") or "").strip().lower() or None
    return _TOKEN_BY_ROUTE.get(own) if own else None


def normalise(df: pd.DataFrame, *, holding: str, tier: str, route: str | None,
              selector: str | None = None) -> list[dict]:
    """Both product schemas -> one row shape.

    🔴 THE TWO ROUTES DISAGREE ON COLUMN NAMES, and that is part of why 3D never joined
    the same picture: the band route writes `A`/`stat_dex`/`syst_dex`, the RYA-817 3D
    route writes `value`/`sigma`. Normalising here -- rather than teaching every reader
    both dialects -- is the single-sourcing rule (RYA-353) applied to a schema.
    """
    out = []
    for _, r in df.iterrows():
        has_A = "A" in df.columns and pd.notna(r.get("A"))
        A = r.get("A") if has_A else r.get("value")
        if pd.isna(A):
            continue                      # a cell with no value is a GAP, not a product
        stat = r.get("stat_dex") if "stat_dex" in df.columns else r.get("sigma")
        syst = r.get("syst_dex") if "syst_dex" in df.columns else None
        treatment = str(r.get("treatment"))
        # 🔴 RYA-1100 — THE ROUTE IS THE ROW'S, NOT THE FILENAME'S.
        # `--route` is a FILE-WIDE flag, and a products CSV is not single-route: the
        # PROFILEFIT-named HARPS and KPNO GRADED files each carry two ProfileFitHandler
        # rows AND one SynthesisHandler row. Stamping the flag over every row published
        # two real synthesis products as EW measurements. RYA-869 put `handler` on the
        # product precisely so this question could be answered from data, and the answer
        # was sitting unread in column 6 of the same file.
        #
        # The flag remains the fallback for rows that predate the column -- stated, not
        # guessed, and `resolve_route` already ranks the witnesses.
        row_route = _route_from_row(r)
        out.append({
            "element": str(r.get("element")), "ion": str(r.get("ion")),
            "band": str(r.get("band")), "instrument": str(r.get("instrument")),
            "holding": holding, "tier": tier, "selector": selector,
            "treatment": treatment,
            # 🔴 RYA-1100 — NO `or r.get("dominant")` FALLBACK. `dominant` is the
            # dominant ERROR TERM and one of its values is the string
            # "gf scale (cited lab)", which the lab-gf test matched: an error budget
            # would have been read as a gf PEDIGREE and stamped `· lab-gf` on a Kurucz
            # product. Measured: it never fired (all 89 committed rows carry
            # gf='kurucz'), so this is a latent conflation, not a live defect -- but an
            # empty `gf` cell was all it needed. An absent gf pool means the pool
            # LEGACY declares, which is what `axes_for` already does.
            "display": display_name(treatment, gf=r.get("gf"),
                                    route=(row_route or route), model=r.get("model")),
            "A": round(float(A), 4),
            "sigma_stat": None if stat is None or pd.isna(stat) else round(float(stat), 4),
            "sigma_syst": None if syst is None or pd.isna(syst) else round(float(syst), 4),
            "n_lines": None if pd.isna(r.get("n_lines")) else int(r.get("n_lines")),
            "n_excluded": None if pd.isna(r.get("n_excluded")) else int(r.get("n_excluded")),
            "dominant_term": (None if pd.isna(r.get("dominant")) else str(r.get("dominant")))
                             if "dominant" in df.columns else None,
            # 🔴 CARRY WHAT `sigma_stat` MEANS, DO NOT MAKE THE READER GUESS (RYA-1095).
            # The band artifacts have always had a `stat_basis` column (`error_budget
            # .stat_basis`) and this function dropped it, so the feed published a number
            # whose construction was unstated -- and the two routes do not agree on it:
            # the band route's `stat_dex` is a standard error, the EW-3D route's `sigma`
            # was a raw per-line standard deviation. RYA-1092's gate had to infer the
            # basis from the ROUTE, which is a lookup that goes stale the moment a route
            # changes what it writes (it did, here). Recorded per product instead.
            "stat_basis": (None if pd.isna(r.get("stat_basis"))
                           else str(r.get("stat_basis")))
                          if "stat_basis" in df.columns else None,
            # 🔴 THE ROW'S ROUTE, NOT THE FLAG'S -- and `route` is in KEY_FIELDS, so this
            # is IDENTITY, not metadata (see the note below). Publishing the file-wide
            # flag put a SynthesisHandler product into a PROFILEFIT cell, where it sat
            # next to a genuinely different measurement and read as its duplicate.
            "route": (row_route or route),
        })
        # JSON columns preserve the canonical budget and the physical pool identity
        # across every element route, including CNO profile-likelihood products.
        for field in ("uncertainty", "uncertainty_indicator_ids", "differential_uncertainty"):
            value = r.get(field)
            if isinstance(value, str) and value.strip():
                out[-1][field] = json.loads(value)
            elif isinstance(value, (dict, list)):
                out[-1][field] = value
        # RYA-1230: C/N/O rows carry `grade` from the publisher, never a one-off stamp.
        from pipeline.cno_grade import grade_for as _cno_grade
        _g = _cno_grade(out[-1])
        if _g is not None:
            out[-1]["grade"] = _g
        reported = r.get("sigma_reported")
        if reported is not None and not pd.isna(reported):
            out[-1]["sigma_reported"] = float(reported)
        for field in ("X_H", "X_Fe", "C_O", "sigma_differential"):
            value = r.get(field)
            if value is not None and not pd.isna(value):
                out[-1][field] = float(value)
    return out


#: 🔴 ROUTE AND SELECTOR ARE PART OF PRODUCT IDENTITY, not metadata. Leaving them out
#: collided the EW and synthesis legs onto one key: IAG VIS GRADED ENGINE-A is 7.481 on
#: n=4 by profile fit and 7.484 on n=37 by synthesis -- two different measurements of two
#: different pools, and the store would have silently kept whichever was written last.
#: RYA-1026 lists `1D-LTE` and `1D-LTE Synth` as SEPARATE rows for exactly this reason,
#: and RYA-984 says two runs differing only in selector are two products. Caught by the
#: overwrite guard on the very first backfill, which is what the guard is for.
#: 🔴 RYA-1127 ADDS `line_set` -- see `pipeline.product_eligibility.KEY_FIELDS` for the
#: full account. In short: RYA-1106's Asplund replication and the our-graded Amarsi
#: leg differ ONLY in the pool of lines they were measured on, and the key did not
#: carry it. The mislabelled `route=EW-3D` was accidentally telling them apart, so
#: correcting the label exposed the latent collision.
KEY_FIELDS = ("element", "ion", "band", "instrument", "holding",
              "tier", "selector", "route", "treatment", "line_set")


def _repo_relative(src: Path) -> str:
    """`copied_to` as a REPO-RELATIVE path, and a refusal if the file is outside the repo.

    🔴 IT WAS STORING AN ABSOLUTE ONE, AND AN ABSOLUTE PATH IS A MACHINE FACT. `srcs` is
    built with `Path(x).resolve()`, so publishing from inside the repo recorded e.g.
    `/Users/<me>/codex/rya1089/data/results/...`. That is inside the repository on the
    machine that published and nowhere else: `feed_repo_reconciliation` reads `copied_to`
    to check the artifact is COMMITTED, and on any other checkout the path is not under
    the repo root, so it reports COPIED_TO_OUTSIDE_REPO. Measured on RYA-1096: eight
    freshly published products passed every check on the Mac and turned that guard red on
    Sirius -- a machine-local pass, which is the shape a skipped test has.

    Every record written before this stored a relative path (the caller happened to pass a
    relative one and an earlier version did not resolve), so this restores the convention
    the feed already follows rather than inventing one.
    """
    try:
        return str(Path(src).resolve().relative_to(ROOT))
    except ValueError:
        raise SystemExit(
            f"--from {src} is outside the repository ({ROOT}). `copied_to` records that "
            f"the artifact is COMMITTED HERE, so publishing from a scratch directory "
            f"would write a path no other checkout can resolve. Copy the artifact into "
            f"data/results/ and publish from there.")


def key_of(row: dict) -> str:
    # `line_set` is RESOLVED, not read: our own rows carry it in `tier` and never as
    # a field, so a plain `.get` would put a blank column in every key. The single
    # resolver lives in `product_eligibility` so the publisher and the gate cannot
    # drift apart about what a product's identity IS.
    from pipeline.product_eligibility import line_set_of
    return "|".join(line_set_of(row) if k == "line_set"
                    else str(row.get(k) or "") for k in KEY_FIELDS)


def load(element: str, star: str) -> dict:
    p = STORE / star / f"{element}.json"
    if p.exists():
        return json.loads(p.read_text())
    return {"schema": SCHEMA, "element": element, "star": star, "version": "1.0",
            "updated_at": None,
            #: CURRENT, publishable. What the tracker and the website read.
            "products": [],
            #: ARCHIVE — prior values of a key that later changed. Answers "what did this
            #: say yesterday, and why did it move".
            "archive": [],
            #: GAPS — cells that CANNOT exist, with the measurement that says so. A gap
            #: is not a missing run and must not be retried as one: red-optical has zero
            #: Fe I lab lines above the depth gate, so its DEEPGRADED tier is empty BY
            #: CONSTRUCTION. Recording it is what stops three jobs being relaunched every
            #: week to rediscover the same emptiness (RYA-833: an absence is a hypothesis
            #: until measured -- these are measured, so they are conclusions).
            "gaps": [],
            #: QUARANTINE — products WITHDRAWN from display but kept in full (RYA-711:
            #: quarantined, never culled). A withdrawn product still has to be defensible
            #: in the appendix, so deleting it destroys the evidence for its own rejection.
            "quarantine": []}


def bump(v: str) -> str:
    major, _, minor = v.partition(".")
    return f"{major}.{int(minor or 0) + 1}"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--from", dest="src", nargs="+",
                    help="one or more *_products.csv to publish. Several files in ONE "
                         "invocation is ONE version bump: a backfill of 23 artifacts is "
                         "a single change to the store, not 23 of them.")
    ap.add_argument("--holding",
                    help="the holding the spectrum came from. REQUIRED and never inferred "
                         "from the filename: RYA-1026 makes two holdings of one instrument "
                         "two different PRODUCTS, and a name containing 'corrected' is not "
                         "evidence that it is.")
    ap.add_argument("--tier",
                    choices=["GRADED", "DEEPGRADED", "REFERENCE", "CONSISTENT",
                             "UNGRADED", "ALL"],
                    help="the line-selection tier. Ryan's three sub-products are GRADED "
                         "(lab gf, at/below the depth gate), DEEPGRADED (lab gf, above "
                         "it) and CONSISTENT (no lab gf, admitted on behaviour). "
                         "🔴 ALL IS NOT A TIER, IT IS THE ABSENCE OF ONE: a run with no "
                         "selector measures the WHOLE pool, lab lines included -- the "
                         "harps EW pool is 247 lines of which 9 ARE lab-graded. Calling "
                         "that UNGRADED made the tiers overlap, and CONSISTENT (a subset "
                         "of the 238 non-lab lines) would then have been double-counted "
                         "against it. UNGRADED means the COMPLEMENT of the lab set and "
                         "nothing else (RYA-946: graded and ungraded are separate "
                         "products, never merged). "
                         "🔴 RYA-1213 adds REFERENCE: the lab pool with the DEPTH GATE "
                         "NOT APPLIED — GRADED and DEEPGRADED together, plus the lab "
                         "lines whose feature depth is unknown and which both "
                         "depth-split selectors drop. It is a claim about gf pedigree "
                         "and nothing else, so it is held to the SAME rung-3 gate as the "
                         "other two tiers that claim laboratory gf.")
    ap.add_argument("--route", default=None, help="PROFILEFIT | SYNTH | EW-3D")
    #: 🔴 RYA-1185 -- THE ONE WAY TO PUBLISH A REPLICATION PRODUCT, AND IT DID NOT EXIST.
    #: RYA-1111/1127 designate a replication as the documented exception that carries an
    #: EXPLICIT `line_set`: our own rows derive theirs from `tier`, but a product measured
    #: on someone else's list has nothing in the record that implies which list. `line_set`
    #: is in KEY_FIELDS, so without this flag the four RYA-1106 Asplund products could only
    #: be published onto the `our-*` axis their tier derives -- colliding with the working
    #: product on the same cell, which is the exact collision RYA-1127 put line_set in the
    #: key to end. RYA-1178 hit this wall and deferred Part 3 rather than hand-append rows
    #: that bypass this publisher; this is the route it named.
    ap.add_argument("--line-set", dest="line_set", default=None,
                    help="explicit `line_set` for a REPLICATION product measured on an "
                         "external line list (e.g. asplund, asplund-al, gbs). Must be in "
                         "model_registry.LINE_SETS. Leave unset for our own products: "
                         "their tier derives it, and storing it twice creates a second "
                         "source of truth free to disagree (RYA-1111).")
    ap.add_argument("--selector", default=None,
                    help="the line-selection variant as the stem records it (GRADED, "
                    "DEEPGRADED, FROMEW, ...). Part of the KEY: RYA-984 makes two "
                    "runs differing only in selector two different products.")
    ap.add_argument("--observed-conditioning", dest="observed_conditioning", default=None,
                    help="required for Al publishing: the measured observed-conditioning "
                         "identity from the product artifact (RYA-1176/1006)")
    ap.add_argument("--star", default="solar")
    ap.add_argument("--host", default=None, help="where the artifact was PRODUCED "
                                                 "(default: this machine's hostname)")
    ap.add_argument("--origin-path", default=None,
                    help="the artifact's path ON THE HOST THAT PRODUCED IT. Required in "
                         "spirit whenever --host is not this machine: recording the path "
                         "of a local COPY would state that a Sirius-only result was "
                         "produced here, which is the laundering RYA-772 names. The "
                         "sha256 is of the bytes actually read, so the copy stays "
                         "verifiable against the origin.")
    ap.add_argument("--reason", default=None,
                    help="why an existing differing value is being replaced. REQUIRED to "
                         "overwrite; a value that changes without a stated reason is the "
                         "thing this store exists to prevent.")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--quarantine-where", default=None, metavar="FIELD=VALUE",
                    action="append",
                    help="withdraw every CURRENT product whose FIELD equals VALUE "
                         "(e.g. holding=solar_kpno). Repeat it to narrow: a row is "
                         "withdrawn only when EVERY condition holds (RYA-724: one field "
                         "could not name a band's cells without taking other bands'). "
                         "Requires --reason. The rows move to "
                         "`quarantine` in full — never deleted — so the appendix can still "
                         "defend why they were withdrawn (RYA-711/844).")
    ap.add_argument("--element", default=None, help="element to act on for --quarantine-where")
    ap.add_argument("--declare-gap", default=None, metavar="BAND:TIER",
                    help="record a cell that CANNOT exist, with --reason carrying the "
                         "measurement that establishes it. Needs --element.")
    #: 🔴 RYA-1203 — ANNOTATION, THE MISSING THIRD VERB.
    #: The store could publish a value and withdraw one, but not SAY SOMETHING ABOUT one
    #: that stays live. RYA-1197 needs the 4 Frankenstein mean-3D rows held from the
    #: headline while remaining in the feed as the NLTE differential, and RYA-1190 needs
    #: the near-UV rows to carry their opacity-deficit caveat. Both are metadata about an
    #: unchanged number. Without this verb the only routes were a hand-edit of the JSON
    #: (the bypass RYA-1178 refused) or quarantine (which removes the row and says the
    #: wrong thing). `--set` REFUSES the key fields and every measured quantity, so this
    #: cannot become a side door for editing a value outside the publish path.
    ap.add_argument("--annotate-where", default=None, metavar="FIELD=VALUE",
                    help="annotate every CURRENT product whose FIELD equals VALUE. "
                         "Pairs with one or more --set and a --reason.")
    ap.add_argument("--set", dest="sets", action="append", default=None, metavar="KEY=VALUE",
                    help="field to set on the matched rows (repeatable). Refused for the "
                         "KEY_FIELDS and for any measured quantity -- annotation states "
                         "something ABOUT a number, it never changes one.")
    ap.add_argument("--quarantine-older-than", default=None, metavar="ISO8601",
                    help="withdraw every CURRENT product whose ARTIFACT was produced "
                         "before this instant. Keyed on `provenance.artifact_mtime` -- "
                         "when the measurement was made -- NOT on ingested_at, which only "
                         "says when it was copied into the store and would mark a "
                         "freshly-backfilled stale result as current.")
    a = ap.parse_args()

    if a.declare_gap:
        if not (a.reason and a.element):
            print("REFUSING: --declare-gap needs --element and --reason. A gap with no "
                  "measurement behind it is just a missing run.", file=sys.stderr)
            return 8
        band, _, tier = a.declare_gap.partition(":")
        doc = load(a.element, a.star)
        doc.setdefault("gaps", [])
        rec = {"band": band, "tier": tier, "reason": a.reason, "declared_at": _now()}
        doc["gaps"] = [g for g in doc["gaps"]
                       if not (g["band"] == band and g["tier"] == tier)] + [rec]
        doc["version"] = bump(doc["version"]); doc["updated_at"] = _now()
        out = STORE / a.star / f"{a.element}.json"
        write_feed(out, doc)
        print(f"{out.relative_to(ROOT)}  ->  v{doc['version']}   GAP DECLARED {band}:{tier}")
        return 0

    if a.annotate_where:
        # Annotation states something ABOUT a live number. Everything that IS the number,
        # or that identifies which number it is, is off limits -- otherwise this verb
        # quietly becomes a second publisher with no provenance and no supersede record.
        PROTECTED = set(KEY_FIELDS) | {
            "A", "n_lines", "n_excluded", "sigma_stat", "sigma_syst", "sigma_reported",
            "sigma_syst_complete", "sigma_xi", "delta_xi_kms", "xi_value_kms",
            "provenance", "wavelength_range_A", "star",
        }
        if not (a.reason and a.element and a.sets):
            print("REFUSING: --annotate-where needs --element, --reason and at least one "
                  "--set. An annotation with no stated reason is an unattributed edit.",
                  file=sys.stderr)
            return 9
        pairs = []
        for kv in a.sets:
            k, _, v = kv.partition("=")
            k = k.strip()
            if not k or "=" not in kv:
                print(f"REFUSING: --set {kv!r} is not KEY=VALUE.", file=sys.stderr)
                return 9
            if k in PROTECTED:
                print(f"REFUSING: --set {k}= is a key or measured field. Annotation never "
                      f"changes a value or the identity of one; publish it or quarantine "
                      f"it (RYA-1203).", file=sys.stderr)
                return 9
            pairs.append((k, v))
        field, _, value = a.annotate_where.partition("=")
        doc = load(a.element, a.star)
        hits = [r for r in doc["products"] if str(r.get(field)) == value]
        if not hits:
            print(f"no current product matches {field}={value}")
            return 0
        for row in hits:
            for k, v in pairs:
                row[k] = v
            row["annotated_at"] = _now()
            row["annotation_reason"] = a.reason
        doc["version"] = bump(doc["version"]); doc["updated_at"] = _now()
        out = STORE / a.star / f"{a.element}.json"
        if a.dry_run:
            print(f"[dry-run] would annotate {len(hits)} row(s) with "
                  + ", ".join(f"{k}={v}" for k, v in pairs))
            return 0
        write_feed(out, doc)
        print(f"{out.relative_to(ROOT)}  ->  v{doc['version']}   ANNOTATED {len(hits)} row(s)")
        for r in hits:
            print(f"    ~ {key_of(r)}")
        print(f"    reason: {a.reason}")
        return 0

    if a.quarantine_where or a.quarantine_older_than:
        if not a.reason:
            print("REFUSING: --quarantine-where needs --reason. A product withdrawn "
                  "without a stated reason cannot be defended in the appendix, and is "
                  "indistinguishable from one that was lost.", file=sys.stderr)
            return 5
        if not a.element:
            print("REFUSING: --quarantine-where needs --element.", file=sys.stderr)
            return 5
        conds = [c.partition("=")[::2] for c in (a.quarantine_where or [])]
        if any(not f for f, _ in conds):
            print("REFUSING: --quarantine-where takes FIELD=VALUE.", file=sys.stderr)
            return 5
        doc = load(a.element, a.star)
        doc.setdefault("archive", []); doc.setdefault("quarantine", [])
        keep, pulled = [], []
        for row in doc["products"]:
            hit = bool(conds) and all(str(row.get(f)) == v for f, v in conds)
            if a.quarantine_older_than:
                mt = (row.get("provenance") or {}).get("artifact_mtime") or ""
                hit = hit or (mt < a.quarantine_older_than)
            if hit:
                r = dict(row)
                r["quarantined_at"] = _now(); r["quarantine_reason"] = a.reason
                doc["quarantine"].append(r); pulled.append(key_of(row))
            else:
                keep.append(row)
        if not pulled:
            print("no current product matches "
                  + "".join(f"{f}={v} " for f, v in conds)
                  + (f"older-than {a.quarantine_older_than}" if a.quarantine_older_than else ""))
            return 0
        doc["products"] = keep
        doc["version"] = bump(doc["version"]); doc["updated_at"] = _now()
        out = STORE / a.star / f"{a.element}.json"
        if a.dry_run:
            print(f"[dry-run] would quarantine {len(pulled)} row(s)")
            return 0
        write_feed(out, doc)
        print(f"{out.relative_to(ROOT)}  ->  v{doc['version']}   "
              f"QUARANTINED {len(pulled)}, {len(doc['products'])} remain current")
        for k in pulled: print(f"    ! {k}")
        print(f"    reason: {a.reason}")
        return 0

    if not (a.src and a.holding and a.tier):
        print("publishing needs --from, --holding and --tier "
              "(or use --quarantine-where)", file=sys.stderr)
        return 2
    srcs = [Path(x).resolve() for x in a.src]
    for src in srcs:
        if not src.exists():
            print(f"no such product file: {src}", file=sys.stderr)
            return 2
    pending = []
    al_conditioning = None
    for src in srcs:
        df = pd.read_csv(src)
        if "element" in df.columns and str(df["element"].dropna().iloc[0]) == "Al":
            from pipeline.al_manifest import load_manifest, require_product_manifest
            if not a.observed_conditioning:
                print("REFUSING: Al product requires --observed-conditioning resolved from "
                      "the observed artifact (RYA-1176).", file=sys.stderr)
                return 10
            try:
                manifest = load_manifest()
                registry = pd.read_csv(ROOT / "data/catalog/holdings_manifest_registry.csv").fillna("")
                hit = registry[registry.holding_id.eq(a.holding)]
                if len(hit) != 1:
                    raise ValueError(f"holding {a.holding!r} is not uniquely registered")
                h = hit.iloc[0].to_dict()
                h["observed_conditioning"] = a.observed_conditioning
                require_product_manifest(manifest, holding=h)
                al_conditioning = a.observed_conditioning
            except ValueError as exc:
                print(f"REFUSING: {exc}", file=sys.stderr)
                return 10
        rows = normalise(df, holding=a.holding, tier=a.tier, route=a.route,
                         selector=a.selector)
        if al_conditioning:
            for row in rows:
                row["observed_conditioning"] = al_conditioning
        if a.line_set:
            # Validated against the ONE vocabulary, and refused rather than defaulted --
            # an unknown value here would sail into the identity key.
            from pipeline.model_registry import LINE_SETS
            if a.line_set not in LINE_SETS:
                print(f"REFUSING: --line-set {a.line_set!r} is not in the vocabulary "
                      f"{LINE_SETS}. Add it to model_registry.LINE_SETS deliberately "
                      f"(RYA-1111), do not widen the writer.", file=sys.stderr)
                return 2
            if a.line_set.startswith("our-"):
                print(f"REFUSING: --line-set {a.line_set!r} is one of OUR pools, which a "
                      f"product states through `tier` and must never store twice "
                      f"(RYA-1111). This flag is for replication products only.",
                      file=sys.stderr)
                return 2
            for r in rows:
                r["line_set"] = a.line_set
        if not rows:
            print(f"REFUSING: {src.name} carries no row with a value. An empty publish "
                  f"would read as a measurement of nothing (RYA-833) — if the cell is a "
                  f"gap, it belongs in the gap list, not here.", file=sys.stderr)
            return 3
        prov = {"host": a.host or socket.gethostname().split(".")[0],
                "path": a.origin_path or str(src),
                "copied_to": _repo_relative(src) if a.origin_path else None,
                "sha256": _sha256(src),
                "artifact_mtime": _dt.datetime.fromtimestamp(
                    src.stat().st_mtime, _dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
                "ingested_at": _now()}
        #: 🔴 THE TIER IS A CLAIM ABOUT THE gf, SO CHECK IT AGAINST THE GRADER'S VERDICT.
        #: The IR band stems a product `SYNTH_GRADED` whose budget reads
        #: `gf rung 1 (gf scale (UNGRADED))` with syst 0.1726 -- the blanket.
        #: `canonical_gf` calls all 29 in-band lines gf_tier=LAB, but the grade decider
        #: re-derives and downgrades 22 to `systematic:K07/SCALE-MISMATCH`, leaving 4 real
        #: laboratory lines. The SELECTOR and the GRADER disagree and the FILENAME follows
        #: the selector, so publishing on the stem would have put a 0.17-blanket, 1-dex-bar
        #: number in the graded tier beside cited-lab cells carrying 0.04. RYA-799/824
        #: already named this: in the IR, SCALE-MISMATCH is a LABELLING defect.
        #:
        #: Read from the BUDGET, which is the decider's own output. NOT from the `gf`
        #: column -- that names the LINELIST SOURCE and reads 'kurucz' on rung-3 and
        #: rung-1 products alike, so keying on it refused a legitimately graded
        #: red-optical cell on my first attempt.
        bud = Path(str(src)[:-len("_products.csv")] + "_budgets.txt")
        if not bud.exists():
            bud = Path(re.sub(r"_ENGINE-[A-Z-]+$", "", str(src)[:-len("_products.csv")])
                       + "_budgets.txt")
        budget_text = bud.read_text() if bud.exists() else ""

        #: 🔴 THE 0.17 BLANKET IS A GATE, NOT A VALUE — RYA-1212.
        #: `UNGRADED_GF_SYSTEMATIC_DEX` is a placeholder for a gf quality nobody measured.
        #: Published, it stops reading as a placeholder: 0.17 dex renders in the same
        #: column and on the same error-bar forest as a cited-lab 0.041 that somebody did
        #: measure, and the reader cannot tell "wide" from "unknown". Ryan, 2026-09-10:
        #: "there is no reason at all why a published product should ever have 0.17
        #: stamped." So the branch that used to emit it refuses instead.
        #:
        #: ⚠️ THE POOL IS USUALLY ALMOST ENTIRELY GRADED. `gf_graded` is a two-branch
        #: switch and cannot say "56 of 57 lines are laboratory", so it returns the
        #: blanket on the strength of the one line that is not — which is why RYA-855
        #: moved 0 of 36 bars. The resolution is therefore rarely "go and measure 57 gf":
        #: it is to drop, re-source or per-line grade the handful that are unresolved.
        #:
        #: Read from the BUDGET for the reason the tier gate below gives — it is the
        #: decider's own output — and the label comes from `error_budget`, not a copy of
        #: its text, so rewording the term cannot silently retire this gate.
        #: RYA-1232 -- a row carrying an RYA-587 `uncertainty` block prices gf per LINE
        #: (transition_data MEASURED from each line's own canonical_gf sigma); the run's
        #: legacy budgets.txt blanket never reaches the published sigma, so there is no
        #: placeholder to refuse. Anything without that block is gated exactly as before.
        def _rya587_prices_gf_per_line(path) -> bool:
            try:
                import pandas as _pd
                _df = _pd.read_csv(path)
                if "uncertainty" not in _df.columns:
                    return False
                _u = json.loads(_df["uncertainty"].iloc[0])
                #: RYA-1315: an Asplund budget records transition_data N/A when a line has no
                #: published gf sigma (atomic data is not in Asplund+2021's sigma), so no gf
                #: placeholder reaches the published sigma either.
                return any(c.get("name") == "transition_data" and (
                               c.get("state") == "MEASURED"
                               or (c.get("state") == "N/A"
                                   and (c.get("evidence") or {}).get("asplund_budget") is True))
                           for c in _u.get("components", []))
            except Exception:                                              # noqa: BLE001
                return False
        if (budget_text and error_budget.carries_ungraded_gf(budget_text)
                and not _rya587_prices_gf_per_line(src)):
            rung = re.search(r"gf rung: (.*)", budget_text)
            print(f"REFUSING: {src.name}\n"
                  f"    its budget rests on the {error_budget.UNGRADED_GF_TERM_LABEL!r} "
                  f"placeholder ({error_budget.UNGRADED_GF_SYSTEMATIC_DEX} dex), which is "
                  f"not a measured uncertainty and is not publishable (RYA-1212).\n"
                  f"    the decider says: {rung.group(1).strip() if rung else '(no rung line)'}\n"
                  f"    resolve the pool by ONE of:\n"
                  f"      * cited lab      — every line carries a published per-line sigma "
                  f"(error_budget.cited_gf_term)\n"
                  f"      * NIST grade     — the pool grades to rung 2\n"
                  f"      * per-line       — RYA-968 empirical grading, then pass "
                  f"empirical_gf_sigma_dex to error_budget.build()\n"
                  f"      * drop/re-source — remove or re-source the unresolved lines, as "
                  f"RYA-1209 did for the near-UV pool (57 -> 55, and its bar left the "
                  f"blanket)\n"
                  f"    publishing a placeholder as a measurement is the one thing this "
                  f"gate exists to stop; it has no override.", file=sys.stderr)
            return 8

        # RYA-1213 — REFERENCE belongs in this gate for the reason the gate exists: it
        # is a tier whose NAME claims laboratory gf, and the stem is not evidence. A
        # Reference pool is built to be pure LAB, so a rung below 3 here means lines in
        # it did not RESOLVE to a lab scale, which is precisely what must block a
        # publication rather than ride along under a grade name (RYA-1212).
        #: RYA-1233 (Ryan, 2026-10-09): Codex/Deep Grade = lines whose gf carries ANY published
        #: uncertainty (pipeline.gf_grades.is_gf_graded), not laboratory gf only. A product with
        #: a RYA-587 budget whose transition_data term prices EVERY line from a published
        #: per-line sigma corroborates its grade claim directly -- stronger evidence than the
        #: legacy `_budgets.txt` rung text, which only knows lab gf. One unpriced line still
        #: refuses; a product without a RYA-587 budget still goes through the rung check.
        def _priced_by_587(rows) -> bool:
            for r in rows:
                u = r.get("uncertainty")
                u = json.loads(u) if isinstance(u, str) else u
                td = next((c for c in (u or {}).get("components", [])
                           if c.get("name") == "transition_data"), None)
                sig = ((td or {}).get("evidence") or {}).get("line_sigma_dex") or []
                if not td or td.get("state") != "MEASURED" or not sig or \
                        any(x is None or not math.isfinite(float(x)) for x in sig):
                    return False
            return bool(rows)
        def _lab_sourced_by_587(rows) -> bool:
            """RYA-1213/1232: REFERENCE claims LABORATORY gf. Corroborated when every line's
            gf source (the budget's own `line_sources`, a DOI per line) is a source canonical_gf
            grades LAB -- the claim itself, per line, not the legacy rung text."""
            import pandas as _pd
            cg = ROOT / "data" / "linelists" / "canonical_gf.csv"
            if not cg.exists():
                return False
            c = _pd.read_csv(cg, usecols=["gf_tier", "gf_source_doi", "loggf_reference"],
                             low_memory=False)
            c = c[c.gf_tier.astype(str) == "LAB"]
            lab = {str(x).strip() for x in c["gf_source_doi"]
                   if str(x).strip() not in ("", "nan")}
            # RYA-731: a LAB source that predates DOIs (Huber & Sandeman 1980, A&A 86, 95 --
            # Ni I 3523.442 / 3674.062) is named by its row's reference, which is what the
            # budget records as that line's source. Only DOI-less LAB rows contribute.
            lab |= {str(r).strip() for d, r in zip(c["gf_source_doi"], c["loggf_reference"])
                    if str(d).strip() in ("", "nan") and str(r).strip() not in ("", "nan")}
            for r in rows:
                u = r.get("uncertainty")
                u = json.loads(u) if isinstance(u, str) else u
                td = next((c_ for c_ in (u or {}).get("components", [])
                           if c_.get("name") == "transition_data"), None)
                srcs = ((td or {}).get("evidence") or {}).get("line_sources") or []
                if not srcs or any(str(x).strip() not in lab for x in srcs):
                    return False
            return bool(rows)
        if a.tier in ("GRADED", "DEEPGRADED") and _priced_by_587(rows):
            pass
        elif a.tier == "REFERENCE" and _priced_by_587(rows) and _lab_sourced_by_587(rows):
            pass
        elif a.tier in ("GRADED", "DEEPGRADED", "REFERENCE"):
            m = re.search(r"gf rung (\d) \(gf scale \(([^)]*)\)", budget_text) \
                if budget_text else None
            if m and int(m.group(1)) != 3:
                print(f"REFUSING: {src.name}\n"
                      f"    tier={a.tier} claims laboratory gf, but the budget's own "
                      f"verdict is gf rung {m.group(1)} ({m.group(2)}).\n"
                      f"    A tier is a claim about the gf SCALE, and the stem is not "
                      f"evidence for it. Publish under the tier the grade supports, or "
                      f"fix the pool.", file=sys.stderr)
                return 7
            if not m:
                print(f"REFUSING: {src.name}\n"
                      f"    tier={a.tier} claims laboratory gf but no budget was found to "
                      f"corroborate it ({bud.name}). An unverifiable grade claim is not "
                      f"published (RYA-833).", file=sys.stderr)
                return 7
        from pipeline.model_registry import adoption_for
        for r in rows:
            r["provenance"] = prov
            r["star"] = a.star
            _ad = adoption_for(r.get("treatment"))
            if _ad:
                r["adoption"] = _ad      # RYA-1232: experimental model, flagged at publication
        pending.extend(rows)

    element = pending[0]["element"]
    doc = load(element, a.star)
    doc.setdefault("archive", []); doc.setdefault("quarantine", [])

    by_key = {key_of(r): i for i, r in enumerate(doc["products"])}
    #: 🔴 REPUBLISHING A QUARANTINED KEY. A fresh run of a product that was withdrawn is
    #: legitimate -- that is how a superseded cell gets replaced -- but leaving the old
    #: entry in `quarantine` while the new one is current makes the key BOTH withdrawn
    #: and published. That is the exact shape of the near-UV 8.529 that "came back": a
    #: quarantine that does not actually withdraw. The withdrawal is now HISTORY, so the
    #: record moves to `archive` where superseded values live, and it still names why it
    #: was withdrawn in the first place.
    q_by_key = {key_of(r): i for i, r in enumerate(doc["quarantine"])}
    # 🔴 RYA-730 -- A WITHDRAWAL MADE BY HAND STANDS UNTIL THE PRODUCT IS RE-MEASURED. A full
    # republish passes one --reason for every cell, so 15 Mn I IAG products withdrawn on
    # 2026-12-26 came back live on 2026-12-28 from byte-identical artifacts. The same bytes
    # are not a fresh run: the row stays in quarantine. (A gate quarantine carries
    # `quarantine_codes` and is re-judged by the gate below, so it is not covered here.)
    def _sha(r):
        return (r.get("provenance") or {}).get("sha256")
    stands = [r for r in pending if key_of(r) in q_by_key
              for q in [doc["quarantine"][q_by_key[key_of(r)]]]
              if not q.get("quarantine_codes") and _sha(q) and _sha(q) == _sha(r)]
    if stands:
        pending = [r for r in pending if not any(r is s for s in stands)]
        print(f"STILL WITHDRAWN {len(stands)} row(s): same artifact as the one withdrawn")
        for r in stands:
            print(f"    ! {key_of(r)}")
    revived = []
    for row in pending:
        k = key_of(row)
        if k in q_by_key:
            revived.append(k)
    if revived and not a.reason:
        print("REFUSING: these keys are QUARANTINED and would be republished as current:\n"
              + "\n".join(f"    {k}" for k in revived)
              + "\nPass --reason saying why the withdrawal no longer applies (a fresh "
                "run, a fixed input). Silently un-quarantining is how a withdrawn "
                "product comes back.", file=sys.stderr)
        return 6
    for k in revived:
        rec = doc["quarantine"][q_by_key[k]]
        rec = dict(rec)
        rec["superseded_at"] = _now()
        rec["superseded_reason"] = (
            f"republished as current: {a.reason} "
            f"(was withdrawn: {rec.get('quarantine_reason','—')})")
        doc["archive"].append(rec)
    if revived:
        keep_q = {k for k in revived}
        doc["quarantine"] = [r for r in doc["quarantine"] if key_of(r) not in keep_q]

    # 🔴 RYA-1097 — PRECEDENCE IS GATED, NOT RECENCY-ONLY. "New takes precedent unless it
    # is bad." A re-run that FAILS the RYA-1092 eligibility gate must NOT supersede a good
    # live product: it goes to quarantine with its reasons and the existing record stays
    # live. Without this, publishing is the last word regardless of quality, and a bad
    # re-run silently replaces a good measurement -- the failure being newer is precisely
    # what makes it look authoritative.
    added, updated, unchanged, refused, backfilled = [], [], [], [], []
    for row in list(pending):
        #: 🔴 RYA-1232 -- WITH PEERS. Called without them, the ANOMALOUS_SCATTER check (which
        #: compares a pool with the other pools of its species/band/holding/tier) never ran at
        #: publish time, so an anomalous pool went live and only the feed-level audit caught it.
        _g = pe.peer_group_of(row)
        _peers = [q for q in list(doc.get("products") or []) + pending
                  if q is not row and key_of(q) != key_of(row) and pe.peer_group_of(q) == _g]
        reasons = pe.evaluate(row, peers=_peers, require_uncertainty=True)
        if not reasons:
            continue
        k = key_of(row)
        stamped = dict(row)
        stamped["quarantined_at"] = _now()
        stamped["quarantine_codes"] = [r.code for r in reasons]
        stamped["quarantine_reason"] = (
            "RYA-1097 gated re-run precedence: this product does NOT pass the RYA-1092 "
            "eligibility gate, so it was published into quarantine and did not supersede "
            + ("the existing live record. " if k in by_key else "anything. ")
            + " ".join(f"[{r.code}] {r.detail}" for r in reasons))
        doc.setdefault("quarantine", []).append(stamped)
        pending.remove(row)
        refused.append((k, [r.code for r in reasons]))

    for row in pending:
        k = key_of(row)
        if k not in by_key:
            doc["products"].append(row); added.append(k); continue
        cur = doc["products"][by_key[k]]
        same = all(cur.get(f) == row.get(f) for f in ("A", "sigma_stat", "sigma_syst",
                                                      "n_lines", "n_excluded",
                                                      "uncertainty", "sigma_reported",
                                                      "uncertainty_indicator_ids", "differential_uncertainty",
                                                      "X_H", "X_Fe", "C_O", "sigma_differential"))
        if same:
            # RYA-1232 -- PROVENANCE BACKFILL, nothing else. A row published from a scratch
            # path carries copied_to=None (MISSING_COPIED_TO, feed_repo_reconciliation).
            # Re-publishing the SAME artifact from its committed copy records where it is
            # committed -- only when every measured field is identical AND the bytes are
            # the same file (sha256), so no value can move through this path.
            cp, npv = cur.get("provenance") or {}, row.get("provenance") or {}
            if (cp.get("copied_to") is None and npv.get("copied_to")
                    and cp.get("sha256") and cp.get("sha256") == npv.get("sha256")):
                cur["provenance"] = {**cp, "copied_to": npv["copied_to"],
                                     "copied_to_backfilled_at": npv.get("ingested_at")}
                backfilled.append(k)
            # RYA-1233 -- DISPLAY BACKFILL, same guard. The display name is DERIVED from the
            # row's axes; when that derivation is corrected (ENGINE-A rows read the row's own
            # model: Si's Amarsi grid was shown as "Bergemann"), the same artifact re-derives a
            # different label. Only the label moves -- every measured field is identical and
            # the bytes are the same file.
            if (row.get("display") and cur.get("display") != row.get("display")
                    and cp.get("sha256") and cp.get("sha256") == npv.get("sha256")):
                cur["display_was"] = cur.get("display")
                cur["display"] = row["display"]
                if k not in backfilled:
                    backfilled.append(k)
            # RYA-1311 -- GRADE BACKFILL, same guard. `grade` is derived from the row's
            # selector (cno_grade); when that derivation is corrected (the lab-gf REFERENCE
            # pool fell through to Codex Grade), only the label moves.
            if (row.get("grade") and cur.get("grade") != row.get("grade")
                    and cp.get("sha256") and cp.get("sha256") == npv.get("sha256")):
                cur["grade_was"] = cur.get("grade")
                cur["grade"] = row["grade"]
                if k not in backfilled:
                    backfilled.append(k)
            # RYA-1233 -- RE-MEASURED, SAME RESULT. A rerun that reproduces every measured
            # field from a NEW artifact must point at that artifact: the old `copied_to` is
            # typically a stage file the rerun itself replaced or deleted. Only provenance
            # moves; the previous record is kept in `provenance_was`.
            if (npv.get("copied_to") and npv.get("sha256")
                    and cp.get("sha256") != npv.get("sha256")):
                cur["provenance_was"] = cp
                cur["provenance"] = npv
                if k not in backfilled:
                    backfilled.append(k)
            if k in backfilled:
                continue
            unchanged.append(k); continue
        if not a.reason:
            print(f"REFUSING to change {k}\n"
                  f"    current {cur['A']} (n={cur['n_lines']}) -> new {row['A']} "
                  f"(n={row['n_lines']})\n"
                  f"    Pass --reason. A published value that moves without a stated "
                  f"reason is exactly what this store exists to prevent.", file=sys.stderr)
            return 4
        old = dict(cur)
        old["superseded_at"] = _now(); old["superseded_reason"] = a.reason
        doc.setdefault("archive", []).append(old)        # RYA-711: never deleted
        doc["products"][by_key[k]] = row
        updated.append(k)

    for k, codes in refused:
        print(f"    ! QUARANTINED not published: {k}\n"
              f"        {', '.join(codes)} -- the existing live record (if any) STANDS",
              file=sys.stderr)
    if backfilled:
        print(f"provenance/display backfilled (same sha256, no value change): "
              f"{len(backfilled)} row(s)")
    if not added and not updated and not refused and not backfilled:
        print(f"no change — {len(unchanged)} row(s) already current at v{doc['version']}")
        return 0

    doc["version"] = bump(doc["version"])
    doc["updated_at"] = _now()
    doc["products"].sort(key=key_of)
    out = STORE / a.star / f"{element}.json"
    if a.dry_run:
        print(f"[dry-run] would write {out} at v{doc['version']}: "
              f"+{len(added)} ~{len(updated)} ={len(unchanged)}")
        return 0
    out.parent.mkdir(parents=True, exist_ok=True)
    write_feed(out, doc)
    print(f"{out.relative_to(ROOT)}  ->  v{doc['version']}   "
          f"added {len(added)}, updated {len(updated)}, unchanged {len(unchanged)}, "
          f"total {len(doc['products'])}")
    for k in added:   print(f"    + {k}")
    for k in updated: print(f"    ~ {k}   ({a.reason})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
