import json

import numpy as np
import pandas as pd
import pytest

from representative_selection import data, policy, score8
from representative_selection import raw_metrics as rm
from representative_selection.quality import EM, XRAY

W = {"geometry": 3, "rfree": 17, "q_score": 6, "em_offset": 1.5}
R = data.ROOT / "results"


def segments(*rows):
    return pd.DataFrame(rows, columns=[*score8.KEY, "RANKING_SCORE_8"])


def chains(*rows):
    return pd.DataFrame(rows, columns=["assembly", "score8", "coverage"])


def test_a_chain_with_many_segments_counts_once():
    k = score8.chain_scores(segments(("1abc", "A", "P1", -50), ("1abc", "A", "P1", -50), ("1abc", "A", "P1-2", 0), ("1abc", "B", "P1", 10)))
    assert len(k) == 3 and k.set_index(["source_struct_asym_id", "source_accession"]).score8[("A", "P1")] == -50


def test_conflicting_or_incomplete_segments_have_no_score():
    k = score8.chain_scores(segments(("1abc", "A", "P1", 1), ("1abc", "A", "P1", 2), ("1abc", "B", "P1", 3), ("1abc", "B", "P1", np.nan)))
    assert k.score8.isna().all() and k.conflict.tolist() == [True, False]


def test_export_keeps_a_chain_named_na(tmp_path):
    p = tmp_path / "x.csv"
    p.write_text('"ENTRY_ID","ENTITY_ID","UNIPROT_ACCESSION","STRUCT_ASYM_ID","RANKING_SCORE_8"\n"1abc",1,"P1","NA",-5\n')
    assert score8.read_export(p).source_struct_asym_id.tolist() == ["NA"]


def test_mean_counts_every_copy_and_keeps_signs():
    m = score8.assembly_mean(chains(("a", -300, .5), ("a", -300, .5), ("a", 600, .9))).iloc[0]
    assert m.score8_mean == pytest.approx(0) and m.chains == 3 and m.chains_negative == 2


def test_a_missing_chain_score_makes_the_assembly_unscorable():
    assert np.isnan(score8.assembly_mean(chains(("a", 100, .5), ("a", np.nan, .5))).score8_mean[0])


def test_stored_zero_is_missing_only_if_the_chain_has_coverage():
    t = chains(("a", 0, .5), ("a", 100, .5), ("b", 0, 0.0), ("b", 100, .5))
    assert np.isnan(score8.assembly_mean(t).set_index("assembly").score8_mean["a"]) and score8.assembly_mean(t).set_index("assembly").score8_mean["b"] == 50
    assert score8.assembly_mean(t, zero_is_missing=False).score8_mean.tolist() == [50, 50]


def rows(**changes):
    base = dict(complex_id="C1", assembly=["1aaa_1", "2bbb_1", "3ccc_1"], method=["fiber diffraction", EM, EM], resolution=[3.2, 8.0, 12.0], is_current=[True, False, False], has_bound=False,
                c_min=[0.7, 0.6, 0.5], g=[np.nan, 0.5, 0.5], fit_value=[np.nan, 0.2, 0.1])
    return pd.DataFrame(base | changes)


def allowed(t):
    return policy.eligible(t, "conditional", 6, 4.0, policy.score(t, W).notna())


def test_an_unscored_structure_does_not_trigger_the_corrected_safeguard():
    assert policy.eligible(rows(), "conditional", 6).tolist() == [True, False, False] and allowed(rows()).all()


def test_a_scored_structure_still_triggers_it_and_scores_do_not_change():
    t = rows(method=[XRAY, EM, EM], g=0.5, fit_value=[0.2, 0.2, 0.1])
    assert allowed(t).tolist() == [True, False, False]
    assert policy.score(t, W).equals(policy.score(t.assign(complex_id=["C1", "C2", "C3"]), W))


def test_first_selection_without_a_current_representative():
    t = rows(method=[XRAY, EM, EM], g=0.5, fit_value=[0.2, 0.2, 0.1], is_current=False)
    s, ok = policy.score(t, W), allowed(t)
    p = policy.select(t, W, {XRAY: .15, EM: .75}, (.85, .80), .5, ok)
    assert policy.keep_current(p.selected, t, s, .1, ok, p.used_fallback)["C1"] == "1aaa_1"


def test_an_excluded_representative_is_not_kept_by_the_replacement_rule():
    t = rows(method=[XRAY, EM, EM], g=0.5, fit_value=[0.2, 0.7, 0.7], c_min=[.3, .3, .9], is_current=[False, False, True])
    s, ok = policy.score(t, W), allowed(t)
    p = policy.select(t, W, {XRAY: .15, EM: .75}, (.85, .80), .5, ok)
    assert s[2] > s[0] and policy.keep_current(p.selected, t, s, .1, ok, p.used_fallback)["C1"] == "1aaa_1"


def test_versions_match_the_configuration():
    v2, c = json.loads((data.ROOT / "config/policy_v2.json").read_text()), data.load_config()
    assert v2["policy_version"] == c["reconciliation"]["policy_version"] and v2["replacement_margin"] == c["safeguards"]["replacement_margin"]
    assert {k: v2["safeguard"][k] for k in ("rule", "limit", "good")} == c["safeguards"]["selected"] | {"good": c["safeguards"]["good"]}


def test_saved_selections_agree_with_the_saved_candidates():
    t = pd.read_parquet(R / "reconciliation_candidates.parquet")
    p = pd.read_csv(R / "reconciliation_matched_picks.csv").set_index("complex_id")
    both = t[t.score8_mean.notna() & t.S.notna() & t.complex_id.isin(p.index)]
    assert rm.choose(both, both.score8_mean).reindex(p.index).equals(p.score8_mean.rename("assembly")) and rm.choose(both, both.S).reindex(p.index).equals(p.S.rename("assembly"))
    full = pd.read_csv(R / "reconciliation_full_picks.csv").set_index("complex_id")
    assert full.loc["PDB-CPX-154740", "S+policy_v1"] == "2c0w_1" and full.loc["PDB-CPX-154740", "S+policy_v2"] == "2hi5_1"
