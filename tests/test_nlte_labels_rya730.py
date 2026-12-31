"""RYA-730: an NLTE cell must never run on an ion or a level the model atom does not hold."""
import pandas as pd
import pytest

from pipeline import gerber_nlte as G
from pipeline import nlte_label_sidecar as nls


@pytest.mark.parametrize("deck", ["Mn", "Mn@mean3D"])
def test_a_stage_absent_from_a_measured_atom_is_refused(deck):
    assert G.nlte_ion_capability(deck, "I")[0] is True
    assert G.nlte_ion_capability(deck, "II")[0] is True
    for ion in ("III", "IV"):
        ok, why = G.nlte_ion_capability(deck, ion)
        assert ok is False and "Mn" in why
    assert G.nlte_ion_capability("Al", "I")[0] is None        # unmeasured stays unknown


def test_openmulti3d_refuses_the_same_stages():
    from types import SimpleNamespace as NS
    from pipeline import run_matrix as rm
    for ion, held in (("I", False), ("II", False), ("III", True), ("IV", True)):
        why = rm._openmulti3d_hold(NS(element="Mn", star="solar", ion=ion, engine_deck="openmulti3d-nlte",
                                      method="synthesis"))
        assert bool(why) is held, (ion, why)


def test_a_label_too_small_for_the_lines_j_is_counted(tmp_path):
    levels = pd.DataFrame({"index": [17, 18, 74], "g": [12.0, 6.0, 10.0]})
    row = dict(element="Mn 1", lower_j=5.5, upper_j=4.5, nlte_level_up=74,
               nlte_label_low="a", nlte_label_up="b")
    p = tmp_path / "l.tsv"
    for lev, n in ((17, 0), (18, 1)):
        pd.DataFrame([{**row, "nlte_level_low": lev}]).to_csv(p, sep="\t", index=False)
        assert nls.ges_labels_against_j("Mn", p, levels) == n


def test_a_list_with_no_vald_record_in_range_does_not_crash(tmp_path):
    raw = tmp_path / "raw.txt"
    raw.write_text("")
    p = tmp_path / "x" / "atomic_lines.tsv"
    p.parent.mkdir()
    pd.DataFrame([dict(element="Mn 1", wave_A=17500.0, lower_state_eV=1.0, lower_j=1.5,
                       upper_state_eV=2.0, upper_j=1.5)]).to_csv(p, sep="\t", index=False)
    levels = pd.DataFrame({"index": [1], "element": ["Mn"], "ion": [1], "term": ["a4D1"], "g": [4.0],
                           "energy_cm": [0.0], "energy_eV": [0.0], "kind": ["unparsed"]})
    rows, stats = nls.label_list(p, "Mn", levels, [raw])
    assert rows.empty and stats["Mn 1"]["labelled"] == 0


def test_a_line_without_a_level_label_is_held_not_checked():
    from pipeline import line_coverage as lc
    w = 5000.0
    hit = [("P", {"wavelength_air_A": w, "fate": "fitted"})]
    none = dict(wavelength_air_A=w, in_aggregate="False", excluded_reason="NO-NLTE-LABEL: ...")
    ok = dict(wavelength_air_A=w, in_aggregate="True", abundance="5.4", excluded_reason="")
    def f(rows):
        return lc._line_in_treatment("Mn", "I", "VIS", "GERBER-NLTE", w, hit, rows, None, {}, [])[0]
    assert f([("P", [none])]) == lc.HELD
    assert f([("P", [none]), ("Q", [ok])]) == lc.CHECKED      # a real fit elsewhere wins
