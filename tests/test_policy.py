import json

import numpy as np
import pandas as pd
import pytest

from representative_selection import data, policy, score8
from representative_selection.quality import EM, XRAY

W = {"geometry": 3, "rfree": 17, "q_score": 6, "em_offset": 1.5}
BEST, TIERS = {XRAY: 0.15, EM: 0.75}, (0.85, 0.80)


def rows(**changes):
    base = dict(complex_id="C1", assembly=["1aaa_1", "2bbb_1", "3ccc_1"], method=[XRAY, EM, EM], resolution=[1.8, 3.5, 12.0], is_current=[True, False, False], has_bound=False,
                c_min=[0.1, 0.3, 0.95], g=0.6, fit_value=[0.2, 0.45, 0.05])
    return pd.DataFrame(base | changes)


def pick(t, rule="none", limit=None, fallback=True):
    return policy.select(t, W, BEST, TIERS, 0.5, policy.eligible(t, rule, limit), fallback).iloc[0]


def test_input_problems():
    n = np.nan
    t = rows(resolution=[0.0, np.inf, n], c_min=[1.2, 0.5, 0.5], g=[0.5, n, 0.5], fit_value=[0.2, 2.0, 0.5])
    assert policy.input_problems(t).tolist() == ["resolution not positive;c_min out of range", "resolution infinite;g missing;fit_value out of range", "resolution missing"]
    assert policy.score(t, W).isna().all() and (policy.input_problems(rows()) == "").all()


def test_zero_coverage_scores_zero_and_loses():
    t = rows(c_min=[0.0, 0.3, 0.2])
    assert policy.score(t, W)[0] == 0 and pick(t).selected != "1aaa_1"


def test_safeguard_does_not_change_scores_and_removes_the_extreme_candidate():
    t = rows()
    assert pick(t).selected == "3ccc_1" and pick(t, "conditional", 6).selected == "2bbb_1"
    assert policy.eligible(t, "conditional", 6).tolist() == [True, True, False]


def test_conditional_rule_needs_a_good_alternative_and_absolute_does_not():
    t = rows(resolution=[4.5, 5.0, 12.0])
    assert policy.eligible(t, "conditional", 6).all() and policy.eligible(t, "absolute", 6).tolist() == [True, True, False]


def test_rules_never_leave_a_complex_without_candidates():
    t = rows(resolution=[8.0, 9.0, 12.0])
    assert policy.eligible(t, "absolute", 6).all()
    assert policy.eligible(rows(), "relative", 3).tolist() == [True, True, False]
    with pytest.raises(ValueError):
        policy.eligible(t, "other", 1)


def test_an_unscored_candidate_does_not_count_as_a_scored_one_for_eligibility():
    t = rows(resolution=[np.nan, 8.0, 12.0])
    assert policy.eligible(t, "absolute", 6).all()


def test_fallback_uses_eligible_candidates_only():
    t = rows(fit_value=[np.nan, 0.45, 0.05], c_min=[0.9, 0.3, 0.95])
    p = pick(t, "conditional", 6)
    assert p.used_fallback and p.selected == "1aaa_1"
    assert pick(t, "conditional", 6, fallback=False).selected == "2bbb_1"


def test_nothing_scored_uses_coverage_first_then_the_current_choice():
    n = np.nan
    assert pick(rows(fit_value=n)).selected == "3ccc_1"
    p = pick(rows(fit_value=n, c_min=[0.1, 0.3, 0.4]))
    assert p.used_fallback and p.selected == "1aaa_1"


def test_replacement_rule():
    t = rows(c_min=[0.30, 0.38, 0.95])
    s = pd.Series([0.100, 0.105, 0.130])
    keep = lambda new, m, **k: policy.keep_current(pd.Series([new], index=["C1"]), t, s, m, **k).iloc[0]
    assert keep("2bbb_1", 0.10) == "1aaa_1" and keep("3ccc_1", 0.10) == "3ccc_1" and keep("2bbb_1", 0.0) == "2bbb_1"
    assert keep("2bbb_1", 0.10, ok=pd.Series([False, True, True])) == "2bbb_1"
    assert keep("2bbb_1", 0.10, used_fallback=pd.Series([True], index=["C1"])) == "2bbb_1"


def test_selection_does_not_depend_on_row_order_or_other_complexes():
    t = pd.concat([rows(), rows(complex_id="C2", assembly=["4ddd_1", "5eee_1", "6fff_1"], c_min=0.5)], ignore_index=True)
    run = lambda v: policy.select(v, W, BEST, TIERS, 0.5, policy.eligible(v, "conditional", 6)).selected.to_dict()
    assert run(t) == run(t.sample(frac=1, random_state=1).reset_index(drop=True)) and run(t)["C1"] == run(rows())["C1"]


def test_score8_adaptation_reverses_the_effect_of_coverage_when_negative():
    t = pd.DataFrame(dict(geometry_quality=60.0, data_quality=[45.0, 45.0, np.nan, np.nan], resolution=[2.0, 2.0, 3.0, 3.0], c_min=[0.5, 1.0, 0.5, 1.0]))
    s = score8.assembly_adaptation(t)
    assert s[1] > s[0] > 0 and s[3] < s[2] < 0 and s[0] == pytest.approx((60 + 9 - 60) * 50)


def test_configuration_matches_the_frozen_policy():
    frozen, used = json.loads((data.ROOT / "config/policy_frozen.json").read_text()), data.load_config()["safeguards"]
    assert frozen["policy_version"] == used["policy_version"] and frozen["replacement_margin"] == used["replacement_margin"]
    assert frozen["safeguard"] == used["selected"] | {"good": used["good"]}
