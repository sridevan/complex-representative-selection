import json

import numpy as np
import pandas as pd
import pytest

from representative_selection import data, raw_metrics as rm
from representative_selection.quality import EM, XRAY

W = {"geometry": 3, "rfree": 17, "q_score": 6, "em_offset": 1.5, "coverage": 2}
BEST = {XRAY: 0.15, EM: 0.75}


def rows(**changes):
    base = dict(complex_id="C1", assembly=["1aaa_1", "2bbb_1"], method=[XRAY, EM], resolution=[2.0, 3.0], c_min=[0.5, 1.0], g=[0.6, 0.8], fit_value=[0.2, 0.5])
    return pd.DataFrame(base | changes)


def test_effective_resolution_and_scores():
    t = rows()
    assert rm.effective_resolution(t, W).tolist() == pytest.approx([2 + 1.2 + 3.4, 3 + 0.6 + 3 + 1.5])
    assert rm.ratio_score(t, W).tolist() == pytest.approx([0.5 / 6.6, 1 / 8.1])
    assert rm.additive_penalty(t, W).tolist() == pytest.approx([6.6 + 1, 8.1])


def test_score_is_positive_and_improves_with_every_measurement():
    rng = np.random.default_rng(0)
    n = 500
    t = rows(complex_id="C", assembly=[f"a_{i}" for i in range(n)], method=np.where(rng.random(n) < 0.5, XRAY, EM), resolution=rng.uniform(0.5, 30, n), c_min=rng.uniform(0.01, 0.9, n), g=rng.uniform(0, 0.9, n), fit_value=rng.uniform(0.1, 0.6, n))
    s = rm.ratio_score(t, W)
    assert (s > 0).all()
    fit = t.fit_value + np.where(t.method == EM, 0.05, -0.05)
    for better in (t.assign(c_min=t.c_min + 0.05), t.assign(resolution=t.resolution - 0.1), t.assign(g=t.g + 0.05), t.assign(fit_value=fit)):
        assert (rm.ratio_score(better, W) > s).all()


def test_score_does_not_depend_on_other_candidates():
    t = rows()
    assert rm.ratio_score(t, W).tolist() == pytest.approx([rm.ratio_score(t.iloc[[i]], W).iloc[0] for i in range(2)])


def test_missing_and_invalid_values_give_no_score():
    for change in (dict(fit_value=[np.nan, 0.5]), dict(g=[np.nan, 0.8]), dict(resolution=[0.0, 3.0]), dict(method=["solution nmr", EM])):
        s = rm.ratio_score(rows(**change), W)
        assert np.isnan(s[0]) and s[1] > 0


def test_fit_values_and_sources():
    n = np.nan
    t = pd.DataFrame(dict(method=[XRAY, XRAY, XRAY, EM, EM, EM], rfree_validated=[0.2, n, n, n, n, n], rfree_reported=[0.3, 0.3, n, 0.3, n, n], q_score=[n, n, n, 0.5, n, n], q_emdb=[n, n, n, 0.6, 0.6, n]))
    f = rm.fit_values(t)
    assert f.fit_source.tolist() == ["validated", "author_reported", "none", "validation_file", "emdb", "none"]
    assert f.fit_value.fillna(-1).tolist() == [0.2, 0.3, -1, 0.5, 0.6, -1]


def test_choose_breaks_ties_by_resolution_then_assembly_number():
    t = rows(assembly=["1aaa_10", "1aaa_2"], resolution=[2.0, 2.0])
    assert rm.choose(t, pd.Series([0.1, 0.1]))["C1"] == "1aaa_2"
    assert rm.choose(t.assign(resolution=[1.9, 2.0]), pd.Series([0.1, 0.1]))["C1"] == "1aaa_10"
    assert rm.choose(t, pd.Series([np.nan, np.nan])).empty


def test_unreliable_only_if_the_unscored_candidate_could_win():
    def check(**k):
        t = rows(**k)
        return rm.unreliable(t, rm.ratio_score(t, W), rm.ratio_score(rm.best_case(t, BEST), W))["C1"]
    assert not check()
    assert check(fit_value=[np.nan, 0.5], c_min=[1.0, 1.0])
    assert not check(fit_value=[np.nan, 0.5], c_min=[0.05, 1.0])
    assert check(fit_value=[np.nan, np.nan])


def test_calibration_gives_equal_spread_and_equal_typical_fit():
    rng = np.random.default_rng(2)
    n = 400
    t = pd.DataFrame(dict(method=[XRAY] * n + [EM] * n, resolution=rng.uniform(1.5, 4, 2 * n), g=rng.random(2 * n), c_min=rng.random(2 * n), fit_value=np.r_[rng.normal(0.25, 0.03, n), rng.normal(0.5, 0.1, n)]))
    w = rm.calibrate(t, 4.0, [2.5, 3.5])
    assert w["geometry"] * t.g.std() == pytest.approx(t.resolution.std()) and w["rfree"] * t.fit_value[:n].std() == pytest.approx(t.resolution.std())
    near = t[t.resolution.between(2.5, 3.5)]
    p = rm.fit_penalty(near.method, near.fit_value, w)
    assert p[near.method == XRAY].median() == pytest.approx(p[near.method == EM].median())


def test_configuration_matches_the_frozen_formula():
    frozen, used = json.loads((data.ROOT / "config/raw_metrics_frozen.json").read_text()), data.load_config()["raw_metrics"]
    assert all(frozen[k] == used[k] for k in ("scoring_version", "primary", "coefficients", "best_fit"))
