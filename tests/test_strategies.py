import numpy as np
import pandas as pd
import pytest

from representative_selection import data, strategies as st
from representative_selection.quality import EM, XRAY

CONFIG = data.load_config()


def table(*rows):
    """Rows of (assembly, current, method, resolution, c_min, fit, score 8)."""
    t = pd.DataFrame(rows, columns=["assembly", "is_current", "method", "resolution", "c_min", "fit_value", "score8_mean"])
    return t.assign(complex_id="c", entry_id=t.assembly.str[:4], g=0.5, has_bound=False, S=lambda v: st.score(v, CONFIG))


def test_score_is_the_published_formula():
    t = table(("1abc_1", True, XRAY, 2.0, 0.9, 0.2, 1.0), ("1abd_1", False, EM, 3.0, 0.6, 0.5, 1.0))
    assert t.S.tolist() == pytest.approx([0.9 / (2 + 1.5 + 3.4), 0.6 / (3 + 1.5 + 3 + 1.5)])


@pytest.mark.parametrize("c_min, kept", [(0.54, True), (0.56, False)])
def test_replacement_needs_a_ten_percent_better_score(c_min, kept):
    t = table(("1abc_1", True, XRAY, 2.0, 0.5, 0.2, 1.0), ("1abd_1", False, XRAY, 2.0, c_min, 0.2, 1.0))
    picks, _ = st.pick_all(t, CONFIG, ["S", st.POLICY_V2])
    assert picks.S["c"] == "1abd_1"
    assert (picks[st.POLICY_V2]["c"] == "1abc_1") == kept


def test_safeguard_removes_a_complete_structure_at_poor_resolution():
    t = table(("1abc_1", True, EM, 3.0, 0.2, 0.5, 1.0), ("1abd_1", False, EM, 6.5, 0.9, 0.3, 1.0))
    picks, state = st.layers(t, CONFIG, pd.Series({"c": "1abc_1"}))
    assert picks.S["c"] == picks["S+fallback"]["c"] == "1abd_1" and picks[st.POLICY_V2]["c"] == "1abc_1"
    assert state.safeguard_changes_selection["c"]


def test_coverage_first_decides_when_an_unscored_candidate_could_win():
    t = table(("1abc_1", True, XRAY, 2.0, 0.5, 0.2, 1.0), ("1abd_1", False, XRAY, 1.5, 0.9, np.nan, 1.0))
    picks, state = st.layers(t, CONFIG, pd.Series({"c": "1abc_1"}))
    assert state.coverage_first_decides["c"] and picks.S["c"] == "1abc_1" and picks[st.POLICY_V2]["c"] == "1abd_1"


def test_score8_keeps_signs_and_prefers_the_less_negative_value():
    t = table(("1abc_1", True, XRAY, 3.0, 1.0, 0.3, -9000.0), ("1abc_2", False, XRAY, 3.0, 0.4, 0.3, -3600.0))
    picks, _ = st.pick_all(t, CONFIG, [st.SCORE8, "S"])
    assert picks[st.SCORE8]["c"] == "1abc_2" and picks.S["c"] == "1abc_1"


def test_matched_set_needs_two_candidates_and_the_current_one_with_both_scores():
    ok = table(("1abc_1", True, XRAY, 2.0, 0.5, 0.2, 1.0), ("1abd_1", False, XRAY, 2.0, 0.6, 0.2, 1.0))
    no_score8 = ok.assign(complex_id="d", score8_mean=[np.nan, 1.0])
    keep, left = st.matched(pd.concat([ok, no_score8], ignore_index=True))
    assert set(keep.complex_id) == {"c"} and left.compared.to_dict() == {"c": True, "d": False}
    assert left.current_without_score8["d"]


def test_unknown_strategy_is_rejected():
    with pytest.raises(ValueError):
        st.pick_all(table(("1abc_1", True, XRAY, 2.0, 0.5, 0.2, 1.0)), CONFIG, ["best"])
