import numpy as np
import pandas as pd
import pytest

from representative_selection.coverage import harmonic_coverage, minimum_coverage
from representative_selection.scoring import EM, XRAY, combined_score, coverage_first, existing_rule, highest_score


def cand(assembly, method=XRAY, resolution=2.0, c_min=0.9, bound=False, current=False, **kw):
    return {"complex_id": "c", "assembly": assembly, "entry_id": assembly.split("_")[0], "method": method,
            "resolution": resolution, "c_min": c_min, "has_bound": bound, "is_current": current, **kw}


def pool(*rows):
    return pd.DataFrame(rows)


def test_score_never_falls_when_quality_or_coverage_rises():
    grid = np.linspace(0, 1, 21)
    s = combined_score(grid[:, None], grid[None, :])
    assert (np.diff(s, axis=0) >= 0).all() and (np.diff(s, axis=1) >= 0).all()


@pytest.mark.parametrize("measure", [minimum_coverage, harmonic_coverage])
def test_raising_one_chain_never_lowers_the_score(measure):
    rng = np.random.default_rng(0)
    for _ in range(300):
        v = rng.random(5)
        w = v.copy()
        w[rng.integers(5)] = 1.0
        assert combined_score(0.4, measure(w)) >= combined_score(0.4, measure(v)) - 1e-12


def test_missing_stays_distinct_from_zero():
    assert np.isnan(combined_score(np.nan, 0.5)) and np.isnan(combined_score(0.5, np.nan))
    assert combined_score(0.0, 0.5) == 0.0


def test_out_of_range_inputs_are_rejected():
    with pytest.raises(ValueError):
        combined_score(74.0, 0.5)
    with pytest.raises(ValueError):
        combined_score(-0.1, 0.5)


def test_score_does_not_depend_on_other_candidates():
    q, c = np.array([0.5, 0.9, 0.1]), np.array([0.8, 0.3, 1.0])
    assert combined_score(q, c)[0] == combined_score(q[:1], c[:1])[0]


def test_existing_rule_bound_preference_is_optional():
    p = pool(cand("1aaa_1", resolution=1.0, bound=True), cand("2bbb_1", resolution=2.0))
    assert existing_rule(p, bound_preference=True) == "2bbb_1"
    assert existing_rule(p, bound_preference=False) == "1aaa_1"
    assert existing_rule(p.iloc[:1], bound_preference=True) == "1aaa_1"


@pytest.mark.parametrize("em_resolution,expected", [(2.5, "2bbb_1"), (2.51, "1aaa_1")])
def test_existing_rule_em_margin_is_inclusive(em_resolution, expected):
    p = pool(cand("1aaa_1", resolution=3.0), cand("2bbb_1", method=EM, resolution=em_resolution))
    assert existing_rule(p, bound_preference=False) == expected


def test_existing_rule_ranks_missing_resolution_last():
    p = pool(cand("1aaa_1", "solution nmr", np.nan), cand("2bbb_1", EM, 8.0))
    assert existing_rule(p, bound_preference=False) == "2bbb_1"


def test_coverage_first_tiers_and_fallback():
    low = cand("1aaa_1", resolution=1.0, c_min=0.3, current=True)
    assert coverage_first(pool(low, cand("2bbb_1", c_min=0.82), cand("3ccc_1", resolution=3.0, c_min=0.85))) == ("3ccc_1", "tier_85")
    assert coverage_first(pool(low, cand("2bbb_1", c_min=0.82))) == ("2bbb_1", "tier_80")
    assert coverage_first(pool(low, cand("2bbb_1", c_min=0.79))) == ("1aaa_1", "fallback_current")


def test_highest_score_ties_and_missing():
    p = pool(cand("1aaa_10", s=0.5), cand("1aaa_2", s=0.5), cand("2bbb_1", s=np.nan))
    assert highest_score(p, "s") == ("1aaa_2", ["1aaa_10", "1aaa_2"])
    assert highest_score(p.iloc[2:], "s") == (None, [])
