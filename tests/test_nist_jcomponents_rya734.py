"""RYA-734: a NIST-adopted canonical gf must equal the summed gf of its NIST components."""
import math

import pandas as pd

from pipeline.nist_jcomponents import defects_in_window, total_defects


def _nist(rows):
    return pd.DataFrame(rows, columns=["wavelength_A", "ei_eV", "log_gf", "nist_grade"])


def _canon(rows):
    return pd.DataFrame(rows, columns=["wavelength_air_A", "excitation_potential_eV", "log_gf",
                                       "adjudication_status"])


NIST_PAIR = _nist([(15163.08, 2.670, 0.630, "A"), (15163.08, 2.670, -0.669, "A")])


def test_one_component_is_a_defect_and_the_total_is_not():
    total = math.log10(10 ** 0.630 + 10 ** -0.669)
    bad = total_defects(_canon([(15163.067, 2.67, 0.630, "adopted_rya1268_nist_asd")]), NIST_PAIR)
    assert len(bad) == 1 and abs(bad[0]["nist_total"] - total) < 1e-3
    assert bad[0]["nist_total"] > bad[0]["canonical"]       # the missing component adds opacity
    assert total_defects(_canon([(15163.067, 2.67, round(total, 3), "adopted_rya1268_nist_asd")]),
                         NIST_PAIR) == []


def test_only_nist_adopted_rows_and_only_multi_component_matches_are_judged():
    # a non-NIST adjudication is another ticket's decision; a single NIST row is RYA-1268's own match
    assert total_defects(_canon([(15163.067, 2.67, 0.630, "single_source")]), NIST_PAIR) == []
    one = _nist([(15163.08, 2.670, 0.630, "A")])
    assert total_defects(_canon([(15163.067, 2.67, 0.630, "adopted_rya1268_nist_asd")]), one) == []


def test_a_different_lower_level_is_not_a_component():
    other = _nist([(15163.08, 2.670, 0.630, "A"), (15163.09, 3.500, -0.669, "A")])
    assert total_defects(_canon([(15163.067, 2.67, 0.630, "adopted_rya1268_nist_asd")]), other) == []


def test_two_transitions_from_neighbouring_levels_are_not_one_lines_components():
    # V II 3168.00: lower levels 5.4751 and 5.4803 eV, both inside RYA-1268's 0.02 eV match
    v2 = _nist([(3168.001, 5.47508, -0.757, "C"), (3168.001, 5.48031, -1.06, "C")])
    assert total_defects(_canon([(3167.999, 5.4751, -0.757, "adopted_rya1268_nist_asd")]), v2) == []
    assert defects_in_window("V", "II", 3167.0, 3169.0) == []


def test_potassium_is_clean_after_rya734():
    assert defects_in_window("K", "I", 3000.0, 25000.0) == []


def test_a_waived_defect_does_not_hold_and_an_unwaived_one_still_does():
    # Ryan 2026-12-22: Li I's three one-component rows are waived (canonical untouched, finished
    # elements not re-keyed); the waiver is per line, so Na I's defects still hold.
    from pipeline.nist_jcomponents import waived_waves
    assert {round(w, 2) for w in waived_waves("Li I")} == {4602.87, 6103.65, 6873.07}
    assert defects_in_window("Li", "I", 3000.0, 25000.0) == []
    assert defects_in_window("Na", "I", 3000.0, 25000.0) != []
