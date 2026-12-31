"""RYA-730: the scatter gate compares measured scatters of the SAME lines, nothing else."""
import glob
import json
from pathlib import Path

import pytest

from pipeline import product_eligibility as pe

ROOT = Path(__file__).resolve().parents[1]
MEASURED = "measured — RMS of the random terms, {s} dex at n_lines={n}"
FLOOR = ("quantiser-floor 0.01 dex (RYA-771) — UNMEASURED: line-to-line scatter at "
         "n_lines=1; the floor STANDS IN")


def _p(selector, n, sigma, treatment="1D-LTE"):
    return dict(element="Mn", ion="I", band="violet", holding="kp", tier="ALL",
                selector=selector, treatment=treatment, route="SYNTH", n_lines=n,
                sigma_stat=sigma,
                stat_basis=FLOOR if n == 1 else MEASURED.format(s=sigma, n=n))


def test_a_floor_is_never_a_peer_scatter():
    graded = _p("SET-MN_GRADED_ALL", 20, 0.0487)
    assert pe.scatter_ratio(graded, [_p("SET-MN_GRADED_ALL", 1, 0.01)] * 11) is None


def test_a_floor_is_never_judged_as_a_scatter():
    one = _p("SET-MN_GRADED_ALL", 1, 0.01)
    assert pe.scatter_ratio(one, [_p("SET-MN_GRADED_ALL", 20, 0.0001)] * 5) is None


def test_the_line_set_separates_peer_groups_and_freecont_does_not():
    g = pe.peer_group_of
    assert g(_p("SET-MN_THEORETICAL", 60, 0.07)) != g(_p("SET-MN_GRADED_ALL", 20, 0.05))
    assert g(_p("SET-MN_THEORETICAL-FREECONT", 9, 0.2)) == g(_p("SET-MN_THEORETICAL", 9, 0.2))


def test_a_real_outlier_among_measured_peers_is_still_flagged():
    peers = [_p("SET-X", 9, 0.03, t) for t in "abcd"]
    assert pe.scatter_ratio(_p("SET-X", 9, 0.15), peers) == pytest.approx(5.0)


def test_two_lines_are_not_a_scatter_and_three_are():
    peers = [_p("SET-X", 2, 0.01, t) for t in "abcd"]
    assert pe.scatter_ratio(_p("SET-X", 2, 0.0535), peers) is None
    assert pe.scatter_ratio(_p("SET-X", 3, 0.0535), peers) > pe.ANOMALY_RATIO


@pytest.mark.parametrize("path", sorted(glob.glob(str(ROOT / "data/products/solar/*.json"))))
def test_the_line_set_key_flags_nothing_the_old_key_passed(path):
    """Null on the published feeds: the correction must not condemn finished products."""
    live = json.loads(Path(path).read_text()).get("products") or []
    if Path(path).stem == "Mn":
        pytest.skip("the element the correction was made on")
    for p in live:
        new = pe.scatter_ratio(p, [q for q in live if q is not p
                                   and pe.peer_group_of(q) == pe.peer_group_of(p)])
        if new is not None and new > pe.ANOMALY_RATIO:
            old = pe.scatter_ratio(p, [q for q in live if q is not p
                                       and pe.peer_group_of(q)[:5] == pe.peer_group_of(p)[:5]])
            assert old is not None and old > pe.ANOMALY_RATIO, pe.key_of(p)
