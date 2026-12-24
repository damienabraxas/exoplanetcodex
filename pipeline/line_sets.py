"""The published reference line sets, built from their DECLARATIONS (RYA-1233).

    python -m pipeline.line_sets [--element Si]

Every set in data/reference/line_sets/SOURCES.yaml becomes, per species:
  <set>_<species>.csv              every published line, kept for good (with gf_graded and
                                   culled_in = star:class)
  <set>_<species>_graded.csv       the lines whose gf carries a published uncertainty
                                   (pipeline.gf_grades.is_gf_graded) -- for any star
  <set>_<species>_graded_<star>.csv  that star's problem_children culls removed (written only
                                   where the star culls something)
and one row in REGISTRY.csv, which the orchestrator reads (run_matrix.line_sets_for,
run_descriptor.star_graded_csv). Replaces scripts/rya1233_build_si_line_sets.py, whose sources
were typed into the script -- so Al's published set (RYA-1173) could not be registered
without writing another script.

`match_tol_A` is the window a set line is matched into the synthesis list with: half a unit of
the source's last printed decimal, floored at RYA-1171's 0.005 A dual-key tolerance.
"""
from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path

import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "reference" / "line_sets"
SOURCES = OUT / "SOURCES.yaml"
REGISTRY = OUT / "REGISTRY.csv"
CANONICAL = ROOT / "data" / "linelists" / "canonical_gf.csv"
FLOOR_A = 0.005
EV_PER_CM = 1 / 8065.544
#: problem_children `observed_in` (the literature's name) -> the orchestrator's star id.
STAR_ID = {"Sun": "solar"}


#: RYA-734: a SOURCES.yaml entry with `auto: every_ungraded_canonical_line` is a TEMPLATE,
#: expanded here to one set per element (`{EL}` in its name) holding every canonical_gf line
#: of that element -- every ion, SCIENCE window -- that carries NO published gf uncertainty.
#: Those lines are in no graded pool, so before this they were never fitted at all (K: ~150
#: K I/II/III lines). Their product is Theoretical Codex grade, never Reference or Codex.
AUTO_UNGRADED = "every_ungraded_canonical_line"
#: RYA-730: `auto: every_graded_canonical_line` is the other half: every line WITH a published gf
#: uncertainty, at any depth. The GRADED pool stops at depth 0.60 and drops a line of unknown
#: depth, REFERENCE takes laboratory gf only, and no new Deep product is made, so 119 graded Mn
#: lines were selected by nothing. Expanded only for the elements the template names.
AUTO_GRADED = "every_graded_canonical_line"
AUTO_WINDOW_A = (3000.0, 25000.0)
_SOURCES_CACHE: dict = {}


def load_sources() -> list[dict]:
    key = SOURCES.stat().st_mtime_ns
    if _SOURCES_CACHE.get("key") == key:
        return _SOURCES_CACHE["specs"]
    specs = []
    for spec in yaml.safe_load(SOURCES.read_text())["sets"]:
        if spec.get("auto") in (AUTO_UNGRADED, AUTO_GRADED):
            specs += _expand_auto(spec)
        else:
            specs.append(spec)
    _SOURCES_CACHE.update(key=key, specs=specs)
    return specs


def _auto_mask(canon: pd.DataFrame, kind: str) -> pd.Series:
    """The canonical rows an automatic set holds. A wide hyperfine pattern is one line, listed
    at its strongest row, so its other rows are left out (RYA-730)."""
    from pipeline.gf_grades import is_gf_graded
    g = is_gf_graded(canon)
    return ((g if kind == AUTO_GRADED else ~g) & canon.wavelength_air_A.between(*AUTO_WINDOW_A)
            & canon.species.astype(str).str.match(r"^[A-Z][a-z]? [IVX]+$")
            & ~canon.adjudication_status.astype(str).str.contains("hfs_fragment_of_|duplicate_of_"))


def _expand_auto(tpl: dict) -> list[dict]:
    """One spec per element with at least one such canonical line in the window."""
    canon = pd.read_csv(CANONICAL, low_memory=False, usecols=["species", "wavelength_air_A",
                                                             "gf_tier", "nist_grade", "gf_sigma_dex",
                                                             "lab_source_tag", "adjudication_status",
                                                             "log_gf", "line_id",
                                                             "excitation_potential_eV"])
    ung = canon[_auto_mask(canon, tpl["auto"])]
    named = tpl.get("elements")
    out = []
    for el in sorted({str(sp).split()[0] for sp in ung.species}):
        if named and el not in named:
            continue
        spec = {k: v for k, v in tpl.items() if k not in ("auto", "elements")}
        spec["name"] = tpl["name"].replace("{EL}", el.upper())
        spec["element"] = el
        spec["_auto"] = tpl["auto"]
        out.append(spec)
    return out


def _auto_rows(spec: dict) -> list[dict]:
    canon = pd.read_csv(CANONICAL, low_memory=False)
    m = (_auto_mask(canon, spec["_auto"])
         & canon.species.astype(str).str.match(rf"^{spec['element']} [IVX]+$"))
    rows = []
    for _, r in canon[m].sort_values(["species", "wavelength_air_A"]).iterrows():
        w = float(r.wavelength_air_A)
        rows.append({"species": r.species, "line_id": str(r.line_id),
                     "wavelength_air_A": f"{w:.4f}".rstrip("0").rstrip("."),
                     "ep_eV": f"{float(r.excitation_potential_eV):.4f}",
                     "loggf": f"{float(r.log_gf):.3f}", "band": _band_name(w, spec["element"]),
                     "gf_source": str(r.get("gf_tier") or "")})
    return rows


def _band_name(w: float, element: str | None = None) -> str:
    from config.synth_bands import bands_for_element
    return next((n for n, b in bands_for_element(element).items() if b.lo_A <= w < b.hi_A), "none")


THEORETICAL_CODEX = "THEORETICAL_CODEX"
#: The adoption record a Theoretical Codex set must carry (RYA-1352 approvals 4-6, given by
#: Ryan): without it the set is not adopted, whatever its `grade` says.
ADOPTION_KEYS = ("approved_by", "date", "ticket", "gf_origin", "gf_method", "limitations")


def theoretical_codex(set_name: str) -> dict | None:
    """The adoption record of a Theoretical Codex set (RYA-1351), or None for any other set.

    A Theoretical Codex set's lines carry theoretical gf with no published uncertainty; Ryan
    adopted the set by name. It is never Reference or Codex Grade, and its gf is never called
    laboratory. Raises on a set that declares the grade without a complete adoption."""
    spec = next((s for s in load_sources() if s["name"] == set_name), None)
    if spec is None or spec.get("grade") != THEORETICAL_CODEX:
        return None
    adoption = spec.get("adoption") or {}
    missing = [k for k in ADOPTION_KEYS if not adoption.get(k)]
    if missing:
        raise ValueError(f"{set_name}: grade {THEORETICAL_CODEX} without adoption {missing}")
    if str(adoption["gf_origin"]).lower() != "theoretical":
        raise ValueError(f"{set_name}: a Theoretical Codex set's gf_origin must be "
                         f"'theoretical', not {adoption['gf_origin']!r}")
    return adoption


def aggregation_for(selection: str | None) -> str:
    """The declared line statistic; existing undeclared pools retain their median."""
    if not selection:
        return "median"
    name = selection.split("=", 1)[0].strip().upper()
    spec = next((s for s in load_sources() if s["name"].upper() == name), {})
    method = spec.get("aggregation", "median")
    if method not in ("mean", "median"):
        raise ValueError(f"Unsupported aggregation for {name}: {method}")
    return method


def _tol(text: str) -> float:
    dec = len(text.split(".")[1]) if "." in text else 0
    return max(FLOOR_A, 0.5 * 10 ** (-dec))


def _source_rows(spec: dict) -> list[dict]:
    if spec.get("_auto"):
        return _auto_rows(spec)
    with (ROOT / spec["source"]).open(newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(l for l in fh if not l.startswith("#")))
    for k, v in (spec.get("where") or {}).items():
        rows = [r for r in rows if str(r.get(k, "")).strip() == str(v)]
    lo = spec.get("min_wavelength_A")
    if lo is not None:
        rows = [r for r in rows if float(r[spec["columns"]["wavelength"]]) >= float(lo)]
    return rows


def _species(spec: dict, r: dict) -> str:
    s = spec["species"]
    if isinstance(s, str):
        return s
    v = str(r[s["column"]]).strip()
    return (s.get("map") or {}).get(v, v)


def rows_for(spec: dict, canon: pd.DataFrame) -> list[tuple]:
    """(set, species, wavelength to MATCH on, ep, published log gf, band, published wavelength).

    The match wavelength is the CANONICAL one wherever the transcription already joined the
    line to its canonical id, or the unique canonical row within `canonical_tol_A`: a source
    printed to 0.01 A sits up to 0.012 A from the list (Amarsi's 6741.64 vs 6741.628), which
    a printed-precision window misses. The published wavelength is kept beside it."""
    c, m = spec["columns"], spec.get("match") or {}
    by_id = dict(zip(canon.line_id.astype(str), canon.wavelength_air_A.astype(str)))
    out = []
    for r in _source_rows(spec):
        sp = _species(spec, r)
        pub = str(r[c["wavelength"]]).strip()
        if "canonical_id_col" in m:
            match = by_id.get(str(r.get(m["canonical_id_col"], "")).strip(), pub)
        elif "canonical_tol_A" in m:
            w = float(pub)
            hit = canon[(canon.species == sp) & ((canon.wavelength_air_A - w).abs() <= float(m["canonical_tol_A"]))]
            if len(hit) > 1:
                raise ValueError(f"{spec['name']} {sp} {pub}: {len(hit)} canonical rows within "
                                 f"{m['canonical_tol_A']} A -- refusing a guessed match")
            # NONE: the published line is not in canonical_gf yet (a step-6 gap the prepare
            # report names). Kept at its published wavelength; it cannot be graded until added.
            match = str(hit.wavelength_air_A.iloc[0]) if len(hit) else pub
        else:
            match = pub
        ep = (str(r[c["ep"]]).strip() if "ep" in c
              else f"{float(r[c['elow_cm']]) * EV_PER_CM:.3f}")
        band = c.get("band_value") or str(r[c["band"]]).strip()
        out.append((spec["name"], sp, match, ep, str(r[c["loggf"]]).strip(), band, pub))
    return out


def culled_by_star() -> dict:
    """star -> {(species, wavelength): problem_class}: the registry's `exclude` + `active` rows
    (RYA-807's discriminator). A cull is per star; the set itself keeps every line."""
    out: dict = {}
    with (ROOT / "data/registry/problem_children.csv").open(newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if r["required_treatment"].strip() != "exclude" or r["status"].strip() != "active":
                continue
            mm = re.match(r"\s*([0-9]+\.[0-9]+)", r["lambda_or_scope"])
            if not mm:
                continue
            for obs in r["observed_in"].split(";"):
                star = STAR_ID.get(obs.strip())
                if star:
                    out.setdefault(star, {})[(r["species"].strip(), float(mm.group(1)))] = \
                        r["problem_class"].strip()
    return out


def _cull_of(culled: dict, species: str, wave: float) -> str:
    return next((cl for (sp, w), cl in culled.items() if sp == species and abs(w - wave) < 0.01), "")


def _write(path: Path, head: list, rows: list) -> None:
    with path.open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(head)
        w.writerows(rows)


def build(element: str | None = None, *, quiet: bool = False) -> list[dict]:
    from pipeline.gf_grades import is_gf_graded
    canon = pd.read_csv(CANONICAL, low_memory=False)
    graded_mask = is_gf_graded(canon)
    culled = culled_by_star()
    specs = load_sources()
    groups: dict = {}
    meta = {s["name"]: s for s in specs}
    for spec in specs:
        if element and spec["element"] != element:
            continue
        for row in rows_for(spec, canon):
            groups.setdefault((row[0], row[1]), []).append(row)

    def graded(species: str, wave: float, ep: float) -> bool:
        m = (canon.species == species) & ((canon.wavelength_air_A - wave).abs() < 0.01)
        if m.sum() > 1:
            # RYA-470: a second transition within 0.01 A (V I 5727.6521 vs a K09 line at
            # 5727.6620, 1.89 eV) left the set line ungraded although its own row is LAB. The
            # lower level tells them apart; still no guess when it does not.
            m &= (canon.excitation_potential_eV - ep).abs() <= 0.02
        return bool(m.sum() == 1 and graded_mask[m].iloc[0])

    reg = []
    for (name, species), rows in sorted(groups.items()):
        spec = meta[name]
        tol = min(_tol(r[6]) for r in rows)
        if (spec.get("match") or {}).get("window") == "resolver":
            # RYA-1250. A set whose rows are synthesis FEATURES (components summed onto one
            # canonical row at the cluster centroid, 15765.825) is matched at the window that
            # ties a canonical row to its synthesis cluster, not at its printed precision:
            # at 0.005 A Mg 10811/10965/15765.8/15886/9983/15879 matched no list row and
            # were never measured. Nearest-row matching, so a matched line cannot move.
            from pipeline.gf_resolver import WTOL
            tol = max(tol, WTOL)
        stem = f"{name.lower()}_{species.replace(' ', '')}"
        fn, gfn = OUT / f"{stem}.csv", OUT / f"{stem}_graded.csv"
        head = ["line_set", "species", "wavelength_air_A", "wavelength_published_A", "ep_eV",
                "loggf_published", "band_published", "match_tol_A", "source", "doi",
                "gf_graded", "culled_in"]
        table = []
        for r in sorted(rows, key=lambda r: float(r[2])):
            g = graded(species, float(r[2]), float(r[3]))
            cin = ";".join(f"{st}:{cl}" for st in sorted(culled)
                           if (cl := _cull_of(culled[st], species, float(r[2]))))
            table.append([r[0], r[1], r[2], r[6], r[3], r[4], r[5], tol, spec["citation"],
                          spec["doi"], g, cin])
        _write(fn, head, table)
        gr = [t for t in table if t[10]]
        _write(gfn, head, gr)
        per_star = {}
        for st in sorted(culled):
            keep = [t for t in gr if not _cull_of(culled[st], species, float(t[2]))]
            sf = OUT / f"{stem}_graded_{st}.csv"
            if len(keep) != len(gr):
                _write(sf, head, keep)
                per_star[st] = len(keep)
            elif sf.exists():
                sf.unlink()
        el, ion = species.split()
        ws = [float(r[2]) for r in rows]
        reg.append({"element": el, "ion": ion, "set_name": name, "csv": str(fn.relative_to(ROOT)),
                    "n_lines": len(rows), "graded_csv": str(gfn.relative_to(ROOT)),
                    "n_graded": len(gr), "n_graded_solar": per_star.get("solar", len(gr)),
                    "lo_A": min(ws), "hi_A": max(ws), "bibliography_key": spec["bib"],
                    "doi": spec["doi"], "source": spec["citation"], "gf_basis": spec["gf_basis"],
                    "solar_literature": bool(spec.get("solar_literature")), "ticket": "RYA-1233"})
        if not quiet:
            print(f"  {name:<17} {species:<6} {len(rows):3d} lines ({len(gr)} graded, "
                  f"{per_star.get('solar', len(gr))} for solar)  {min(ws):8.1f}-{max(ws):8.1f} A")
    # The registry carries every element: rebuilding one element keeps the others' rows.
    if element and REGISTRY.exists():
        # RYA-734: a set built by its own script (LI_NIST_ALL) has no SOURCES entry; a
        # per-element rebuild must not delete its row.
        declared = {s["name"] for s in specs}
        with REGISTRY.open(newline="") as fh:
            reg = [r for r in csv.DictReader(fh)
                   if r["element"] != element or r["set_name"] not in declared] + reg
        reg.sort(key=lambda r: (r["element"], r["set_name"], r["ion"]))
    with REGISTRY.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(reg[0]))
        w.writeheader()
        w.writerows(reg)
    return reg


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--element", default=None)
    a = ap.parse_args(argv)
    reg = build(a.element)
    print(f"registry: {REGISTRY.relative_to(ROOT)} ({len(reg)} sets)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())


def reference_lineset_for_selector(selector: str | None) -> str | None:
    """RYA-1232: the explicit `line_set` a product measured on a published set carries, or
    None. SOURCES.yaml entry `reference_lineset` (e.g. FE_AGSS21 -> asplund): such a product is
    a replication of that analysis (pipeline.reference_lineset.line_set_for_product)."""
    sel = str(selector or "")
    if not sel.startswith("SET-"):
        return None
    for spec in load_sources():
        if spec["name"] == sel[4:]:
            return spec.get("reference_lineset")
    return None
