import hashlib
import json

import numpy as np
import pandas as pd
import pytest

from representative_selection import data, large_scale as ls, policy, sampling
from representative_selection.quality import EM, XRAY

FOLDER = data.ROOT / "data/large_scale"
MATERIAL = data.load_config()["final"]["material"]


def test_method_groups():
    assert [sampling.method_group(m) for m in ([XRAY, XRAY], [EM], [XRAY, EM, "solution nmr"], [XRAY, "solution nmr"], [XRAY, None], [None])] == ["xray", "em", "mixed", "other", "other", "other"]


def test_allocation_is_proportional_and_exact():
    n = sampling.allocate(pd.Series({"a": 1000, "b": 500, "c": 33}), 230)
    assert n.sum() == 230 and n["a"] == 150 and n["b"] == 75


def test_small_cells_are_joined():
    d = pd.DataFrame({"kind": "monomer", "method_group": "em", "candidate_class": ["2"] * 80 + ["6+"] * 5, "coverage_varies": "similar"})
    assert sampling.strata(d, 70).value_counts().to_dict() == {"monomer/em/2/similar": 80, "monomer/em/joined": 5}


def frame():
    size = {"a": 400, "b": 100}
    return pd.DataFrame({"complex_id": [f"C{i}" for i in range(50)], "stratum": ["a"] * 40 + ["b"] * 10, "stratum_size": [size["a"]] * 40 + [size["b"]] * 10, "weight": 10.0})


def test_share_matches_the_stratified_formula():
    m = frame()
    flag = pd.Series([True] * 10 + [False] * 30 + [True] * 5 + [False] * 5, index=m.complex_id)
    e = sampling.Design(m).share(flag)
    variance = sum((n_all / 500) ** 2 * (1 - n / n_all) * p * (1 - p) * n / (n - 1) / n for n_all, n, p in ((400, 40, .25), (100, 10, .5)))
    half = 1.96 * np.sqrt(variance) / (.3 * .7)
    assert e["count"] == 15 and e["share"] == pytest.approx(.3) and e["population_estimate"] == pytest.approx(150)
    assert e["low"] == pytest.approx(1 / (1 + np.exp(-(np.log(.3 / .7) - half))))


def test_share_within_a_domain_and_without_cases():
    m = frame()
    d = sampling.Design(m)
    inside = pd.Series(m.stratum.to_numpy() == "b", index=m.complex_id)
    none = d.share(pd.Series(False, index=m.complex_id), inside)
    assert none["of"] == 10 and none["share"] == 0 and none["high"] == pytest.approx(.3)
    assert np.isnan(d.share(inside, pd.Series(False, index=m.complex_id))["share"])


def candidates(**changes):
    base = dict(complex_id="C1", assembly=["1aaa_1", "2bbb_1"], entry_id=["1aaa", "2bbb"], kind="monomer", method=[XRAY, EM], resolution=[1.5, 3.0], c_min=[0.2, 0.9], g=[0.8, 0.5], fit_value=[0.2, 0.5], rfree_validated=[0.2, np.nan], rfree_reported=np.nan,
                q_score=[np.nan, 0.5], S=[0.03, 0.12], score8_mean=[100.0, -900.0])
    return pd.DataFrame(base | changes)


def test_differences_never_compare_rfree_with_q_score():
    p = pd.DataFrame({"x": ["2bbb_1"], "current": ["1aaa_1"]}, index=["C1"])
    d = ls.differences(p, candidates(), "x", "current", MATERIAL)
    m = ls.measures(d).iloc[0]
    assert d[["d_rfree", "d_q_score", "fit_sign"]].isna().all(axis=None) and m.coverage_up_20 and m["resolution_worse_1.0"] and m.xray_to_em and m.gain_with_two_quality_losses and not m.nothing_better


def test_conflict_shows_which_side_is_chosen():
    p = pd.DataFrame({"s": ["2bbb_1"], "r": ["1aaa_1"]}, index=["C1"])
    assert ls.conflicts(candidates(), p, ["s", "r"]).set_index("strategy").near.to_dict() == {"s": "most complete", "r": "best resolved"}


def test_negative_scores_prefer_the_less_complete_assembly_of_an_entry():
    t = candidates(entry_id="1aaa", assembly=["1aaa_1", "1aaa_2"], score8_mean=[-200.0, -900.0])
    r = ls.same_entry_pairs(t, "score8_mean").iloc[0]
    assert r.less_complete and r.sign == "all negative" and not ls.same_entry_pairs(t, "S").iloc[0].less_complete


def test_runner_up_lead():
    r = ls.runner_up(candidates(), "S").iloc[0]
    assert r.lead == pytest.approx(.75) and r.other_entry and r.different


def test_unscored_current_is_kept_unless_the_safeguard_excludes_it():
    t = candidates(is_current=[True, False])
    s, new = pd.Series([np.nan, .1]), pd.Series({"C1": "2bbb_1"})
    assert policy.keep_unscored_current(new, t, s, pd.Series([True, True]))["C1"] == "1aaa_1"
    assert policy.keep_unscored_current(new, t, s, pd.Series([False, True]))["C1"] == "2bbb_1"


def test_frozen_sample():
    text = (FOLDER / "manifest.csv").read_text()
    info, m = json.loads((FOLDER / "manifest.json").read_text()), pd.read_csv(FOLDER / "manifest.csv")
    assert hashlib.sha256(text.encode()).hexdigest() == info["sha256"] and m.complex_id.is_unique and len(m) == 6383
    assert m.groupby("stratum").agg(n=("complex_id", "size"), s=("stratum_sample", "first")).eval("n == s").all()
    size = m.groupby("stratum").agg(kind=("kind", "first"), size=("stratum_size", "first")).groupby("kind")["size"].sum()
    assert size.to_dict() == info["population"] == {"heteromer": 8086, "homomer": 17454, "monomer": 17010}
    c = pd.read_parquet(FOLDER / "candidates.parquet")
    assert set(c.complex_id) == set(m.complex_id) and (m.complex_id.map(c.complex_id.value_counts()) == m.n_candidates).all() and (c.groupby("complex_id").is_current.sum() == 1).all()
    assert (c[c.kind == "monomer"].n_core_chains == 1).all() and (c[c.kind == "homomer"].n_accessions == 1).all() and (c[c.kind == "heteromer"].n_accessions >= 2).all()


def test_monomer_score8_is_the_stored_chain_score():
    s = pd.read_parquet(FOLDER / "score8.parquet").merge(pd.read_parquet(FOLDER / "candidates.parquet")[["assembly", "kind"]], on="assembly")
    v = s[(s.kind == "monomer") & s.score8_mean.notna()]
    assert (v.chains == 1).all() and (v.score8_mean == v.score8_mean.round()).all()
