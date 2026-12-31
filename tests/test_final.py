import gzip

import numpy as np
import pandas as pd
import pytest

from representative_selection import final, quality
from representative_selection.quality import EM, XRAY

REF = final.SimilarResolution([2.0] * 201, np.linspace(0.15, 0.35, 201), np.linspace(100, 0, 201), neighbours=1000, closest=5, minimum=200, max_window=0.25)


def entries(**changes):
    base = dict(method=[XRAY], resolution=[2.0], rfree_rel=[60.0], rsrz_rel=[40.0], q_rel=[np.nan], rfree_reported=[0.25])
    return pd.DataFrame(base | changes)


def test_evidence_cases_and_values():
    get = lambda **k: final.fit_evidence(entries(**k), REF).iloc[0]
    assert get().evidence == "complete" and get().v == pytest.approx(0.48) and get().v_rfree == pytest.approx(0.6)
    a = get(rfree_rel=[np.nan])
    assert a.evidence == "reported_rfree" and a.v == pytest.approx(2 / (1 / 0.5 + 1 / 0.4)) and np.isnan(a.v_complete)
    b = get(rfree_rel=[np.nan], rsrz_rel=[np.nan])
    assert b.evidence == "reported_only" and b.v == pytest.approx(0.5)
    c = get(rfree_rel=[np.nan], rfree_reported=[np.nan])
    assert c.evidence == "rsrz_only" and c.v == pytest.approx(0.4) and c.v_rfree == pytest.approx(0.4)
    d = get(rfree_rel=[np.nan], rsrz_rel=[np.nan], rfree_reported=[np.nan])
    assert d.evidence == "none" and np.isnan(d.v)
    e = get(method=[EM], q_rel=[np.nan])
    assert e.evidence == "none"


def test_reported_rfree_is_not_ranked_without_comparable_entries():
    assert np.isnan(REF.percentile(5.0, 0.3)) and REF.percentile(2.0, 0.10) == 99 and REF.percentile(2.0, 0.9) == 1


def test_parse_tag_ignores_unavailable_values():
    r = final.parse_tag('<Entry percentilebins="all,2.1,xray" attemptedValidationSteps="molprobity,eds" clashscore="-1.00" DCC_Rfree="NotAvailable" PDB-Rfree="0.27" PDB-deposition-date="2006-09-26"/>')
    assert np.isnan(r["clash"]) and np.isnan(r["rfree_validated"]) and r["rfree_reported"] == 0.27
    assert r["deposited"] == 2006 and r["density_step"] and r["xml_method"] == XRAY and final.parse_tag("")["has_report"] is False


def test_entry_tag_from_truncated_file():
    rng = np.random.default_rng(0)
    body = '<x><Entry clashscore="3"/>' + "".join(map(str, rng.integers(0, 9, 50000)))
    assert quality.entry_tag(gzip.compress(body.encode())[:2000]) == '<Entry clashscore="3"/>' and quality.entry_tag(b"") == ""


def candidates(**changes):
    base = dict(complex_id="C1", assembly=["1aaa_1", "2bbb_1"], entry_id=["1aaa", "2bbb"], is_current=[True, False], method=[XRAY, EM], resolution=[3.1, 9.0],
                has_bound=False, c_min=[0.9, 0.9], M_strict=[np.nan, 0.01], M=[np.nan, 0.01], M_rfree=[0.05, 0.01], m_upper_rfree=[0.05, 0.01], m_upper_strict=[0.3, 0.01], m_upper=[0.3, 0.01], Q2=[0.08, 0.01])
    return pd.DataFrame(base | changes)


def test_fallback_prevents_a_win_caused_by_missing_data():
    p = final.policies(candidates(), (0.85, 0.80), 0.5).iloc[0]
    assert p.M_exclude == "2bbb_1" and p.M_partial == "2bbb_1" and p.unreliable_partial
    assert p.M_partial_fallback == "1aaa_1" and p.Q2 == "1aaa_1" and p.M_rfree_fallback == "1aaa_1" and not p.unreliable_rfree


def test_fallback_is_not_used_when_the_unscored_candidate_cannot_win():
    p = final.policies(candidates(m_upper=[0.005, 0.01], m_upper_strict=[0.005, 0.01]), (0.85, 0.80), 0.5).iloc[0]
    assert not p.unreliable_partial and p.M_partial_fallback == "2bbb_1"


def test_score_does_not_depend_on_other_candidates():
    ref = pd.DataFrame({"resolution": [1.0, 2.0, 3.0], "n_entries": [1, 1, 1]})
    t = pd.concat([entries(), entries(resolution=[3.0]), entries(rfree_rel=[5.0])], ignore_index=True).assign(
        geometry_quality=[50.0, 60.0, 70.0], c_min=[0.5, 0.9, 0.2], clash_abs=1.0, rama_abs=1.0, rota_abs=1.0, rna_abs=np.nan)
    whole = final.add_scores(t, REF, ref).M
    alone = pd.concat([final.add_scores(t.iloc[[i]], REF, ref).M for i in range(3)])
    assert whole.tolist() == pytest.approx(alone.tolist())


def test_compare_signs_and_method_limits():
    m = dict(coverage=0.05, resolution=0.3, geometry=10, rfree=0.02, q_score=0.05)
    a = pd.DataFrame(dict(method=[XRAY, EM], c_min=[0.9, 0.9], resolution=[2.0, 3.0], g=[0.5, 0.5], rfree_validated=[0.20, np.nan], rfree_reported=np.nan, q_score=[np.nan, 0.6]))
    b = a.assign(method=[XRAY, XRAY], c_min=[0.85, 0.95], resolution=[1.7, 2.9], g=[0.45, 0.7], rfree_validated=[0.23, 0.2])
    d = final.compare(a, b, m)
    assert d.iloc[0].tolist() == [1, -1, 0, 1] and d.iloc[1, :3].tolist() == [-1, 0, -1] and np.isnan(d.fit[1])


def test_margin_keeps_current_for_small_gains():
    score = pd.Series({"a": 0.100, "b": 0.105, "c": 0.130, "d": np.nan})
    pick = lambda new, old, m: final.with_margin(pd.Series([new], index=["C"]), pd.Series([old], index=["C"]), score, m).iloc[0]
    assert pick("b", "a", 0.10) == "a" and pick("c", "a", 0.10) == "c" and pick("b", "a", 0) == "b" and pick("b", "d", 0.10) == "b"


def test_dominated():
    t = pd.DataFrame(dict(assembly=["a", "b", "c"], method=XRAY, c_min=[0.5, 0.9, 0.9], resolution=[2.0, 2.0, 1.9], g=[0.5, 0.5, 0.2], rfree_validated=0.2, rfree_reported=np.nan, q_score=np.nan))
    m = dict(coverage=0.05, resolution=0.3, geometry=10, rfree=0.02, q_score=0.05)
    assert final.dominated(t, "a", m) == "b" and final.dominated(t, "b", m) is None


def test_emdb_q_score_is_used_only_when_the_report_has_none():
    ref = final.SimilarResolution([3.0] * 201, np.linspace(0.3, 0.7, 201), np.linspace(0, 100, 201), neighbours=1000, closest=5, minimum=200, max_window=0.25)
    t = entries(method=[EM] * 3, resolution=[3.0, 3.0, 1.2], rfree_rel=np.nan, rsrz_rel=np.nan, rfree_reported=np.nan, q_rel=[30.0, np.nan, np.nan]).assign(q_emdb=[0.7, 0.6, 0.6])
    f = final.fit_evidence(t, REF, ref)
    assert f.evidence.tolist() == ["complete", "emdb_q_score", "none"]
    assert f.v[0] == pytest.approx(0.30) and f.v[1] == pytest.approx(0.75, abs=0.01)


def test_missing_reasons():
    t = pd.DataFrame(dict(method=[XRAY] * 5 + [EM] * 2, evidence=["complete", "reported_only", "reported_only", "reported_rfree", "none", "none", "none"], has_report=True,
                          experiment_data_available=["yes", "no", "yes", "yes", "unknown", "unknown", "unknown"], density_step=[True, False, False, True, False, False, False],
                          rsrz=[1, np.nan, np.nan, 2, np.nan, np.nan, np.nan], rfree_validated=[0.2] + [np.nan] * 6, emdb_id=[None] * 5 + [None, "EMD-1"]))
    assert final.missing_reason(t).tolist() == ["", "no experimental data deposited", "data deposited, density step not run", "density step run, no free reflections flagged",
                                                "density step not run, data status unknown", "no EMDB map linked", "map linked, Q-score step not run"]
