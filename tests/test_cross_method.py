import gzip
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from representative_selection import cqs2
from representative_selection import cross_method as cm
from representative_selection.quality import EM, XRAY


def rows(**changes):
    base = dict(method=[XRAY, EM], resolution=[2.0, 3.0], molprobity=[1.5, 1.5], c_min=[0.9, 0.9], rfree=[0.22, np.nan], rsr=[0.1, np.nan],
                rscc=[0.95, np.nan], q_score=[np.nan, 0.55], inclusion=[np.nan, 0.9])
    return pd.DataFrame(base | changes)


CALIBRATION = {"weights": dict(molprobity=1, unobserved=2, rfree=10, rsr=5, rscc_loss=4, q_loss=6, inclusion_loss=3), "offset": 0.5}


def test_additive_penalty_by_hand():
    p = cm.additive_penalty(rows(), CALIBRATION)
    assert p[0] == pytest.approx(2.0 + 1.5 + 0.2 + 2.2 + 0.5 + 0.2)
    assert p[1] == pytest.approx(3.0 + 1.5 + 0.2 + 6 * 0.45 + 0.3 + 0.5)


def test_missing_fit_is_not_scored_unless_filled():
    t = rows(rsr=[np.nan, np.nan])
    assert np.isnan(cm.additive_penalty(t, CALIBRATION)[0])
    assert cm.additive_penalty(t, CALIBRATION, fill={XRAY: 1.0, EM: 9.0})[0] == pytest.approx(3.7 + 1.0)
    assert np.isnan(cm.additive_penalty(rows(method=["solution nmr", EM]), CALIBRATION)[0])


def test_lower_coverage_always_increases_the_penalty():
    a, b = cm.additive_penalty(rows(), CALIBRATION), cm.additive_penalty(rows(c_min=[0.5, 0.5]), CALIBRATION)
    assert ((b - a) - 0.8).abs().max() < 1e-9


def test_calibration_equalises_spread_and_typical_fit():
    rng, n = np.random.default_rng(1), 400
    make = lambda m: pd.DataFrame(dict(method=m, resolution=rng.uniform(1.5, 4, n), molprobity=rng.normal(2, .5, n), c_min=rng.uniform(.2, 1, n),
                                       rfree=rng.normal(.25, .03, n), rsr=rng.normal(.1, .04, n), rscc=rng.normal(.9, .05, n),
                                       q_score=rng.normal(.5, .1, n), inclusion=rng.normal(.8, .1, n)))
    t = pd.concat([make(XRAY), make(EM)], ignore_index=True)
    t.loc[t.method == XRAY, ["q_score", "inclusion"]] = np.nan
    t.loc[t.method == EM, ["rfree", "rsr", "rscc"]] = np.nan
    c = cm.calibrate(t, (2.5, 3.5))
    p = cm.penalty_parts(t)
    for k, w in c["weights"].items():
        assert w * p[k].std() == pytest.approx(p.resolution.std())
    fit = cm.additive_penalty(t, c) - p.resolution - c["weights"]["molprobity"] * p.molprobity - c["weights"]["unobserved"] * p.unobserved
    near = p.resolution.between(2.5, 3.5)
    assert fit[near & (t.method == XRAY)].median() == pytest.approx(fit[near & (t.method == EM)].median())


def test_shared_resolution_quality_uses_one_reference():
    ref = pd.DataFrame({"resolution": [1.0, 2.0, 3.0, 4.0], "n_entries": [1, 1, 1, 1]})
    t = pd.DataFrame(dict(method=[XRAY, EM, EM], resolution=[3.0, 3.0, 3.0], geometry_quality=[60, 60, 60], rfree_pct_rel=[50, np.nan, np.nan],
                          rsrz_pct_rel=[50, np.nan, np.nan], q_pct_rel=[np.nan, 50, np.nan]))
    q = cm.shared_resolution_quality(t, ref)
    assert q.q_shared[0] == pytest.approx(q.q_shared[1]) and q.shared_r.tolist() == [0.5] * 3
    assert np.isnan(q.q_shared[2])


def test_core_fit_weights_residues_and_ignores_other_chains():
    chains = pd.DataFrame(dict(assembly=["1abc_1"] * 2 + ["1abc_2"], entry_id="1abc", assembly_struct_asym_id=["A", "A-2", "B"]))
    sums = pd.DataFrame(dict(entry_id="1abc", chain=["A", "Z"], measure="rsr", total=[10.0, 900.0], n=[100, 10]))
    f = cm.core_fit(chains, sums)
    assert f.rsr["1abc_1"] == pytest.approx(0.1) and np.isnan(f.rsr["1abc_2"])


def test_parse_validation(tmp_path):
    xml = """<x><Entry clashscore="9" percent-rota-outliers="3" relative-percentile-DCC_Rfree="81.4" DCC_Rfree="0.22"/>
<ModelledSubgroup rama="Favored" rsr="0.2" model="1" said="A" chain="X"/>
<ModelledSubgroup rama="OUTLIER" rsr="0.4" model="1" said="A" chain="X"/>
<ModelledSubgroup rama="Favored" rsr="0.9" model="2" said="A" chain="X"/></x>"""
    path = tmp_path / "1abc.xml.gz"
    path.write_bytes(gzip.compress(xml.encode()))
    row, sums = cm.parse_validation(path)
    assert row["rama_favoured"] == 50 and row["rfree_pct_rel"] == 81.4 and np.isnan(row["q_pct_rel"])
    assert sums.to_dict("records") == [{"chain": "A", "measure": "rsr", "total": pytest.approx(0.6), "n": 2}]
    assert row["molprobity"] == pytest.approx(0.426 * np.log(10) + 0.33 * np.log(3) + 0.25 * np.log(49) + 0.5)


def test_samples_are_separate_and_repeatable():
    n = 40
    c = pd.DataFrame([dict(complex_id=f"C{i:03}", assembly=f"{i:03}{m[0]}_{k}", entry_id=f"{i:03}{m[0]}", method=m, n_core_chains=2, kind="homomer",
                           c_min=0.5 + 0.01 * k, resolution=2.0 + 0.1 * k) for i in range(n) for m in (XRAY, EM) for k in range(2)
                      if i < n / 2 or (i % 2 == 0) == (m == EM)])
    config = dict(max_candidates=40, coverage_range_bins=[.05, .3], resolution_gap_bins=[-.5, .5], candidate_bins=[5, 12])
    s = cm.mixed_strata(c, config, {"C000"})
    assert len(s) == n / 2 - 1
    a, b = cm.sample_cells(s, 5, 7), cm.sample_cells(s, 5, 7)
    assert a.equals(b) and len(a) == 5 and a.weight.sum() == pytest.approx(len(s))
    k = cm.sample_calibration(c, dict(max_resolution=4, per_method=5), {"020x"}, 3)
    assert not set(k.complex_id) & set(s.complex_id) and "020x" not in set(k.entry_id) and k.complex_id.is_unique


def test_cqs2_matches_published_rows():
    t = pd.DataFrame(dict(is_em=[True, True], resolution=[1.55, 3.08], percent_clash=[0.0, 0.0], fraction_unobserved=[1 - 0.991667, 0.0],
                          average_Q_score=[0.732176, np.nan], average_residue_inclusion=[0.981703, np.nan],
                          average_rsr=np.nan, average_rscc=np.nan, rfree=np.nan))
    assert cqs2.cqs2(t)[0] == pytest.approx(6.474331, abs=1e-5)
    assert cqs2.cqs2(t)[1] == pytest.approx(18.38)
    assert cqs2.cqs2(t, "pipeline")[1] == pytest.approx(3.08 + 150 + 141 + 2.8)


def test_cqs2_reproduces_release_examples():
    """Rows of BGSU representative-set release 4.72, 3.0 angstrom table."""
    d = pd.read_csv(Path(__file__).parent / "data/bgsu_rna_4.72_examples.csv").rename(columns={"pdb_resolution": "resolution"})
    d = d.assign(is_em=d.pdb_experimental_technique == "ELECTRON MICROSCOPY", fraction_unobserved=1 - d.ec_fraction_observed)
    assert (cqs2.cqs2(d) - d.ec_cqs2).abs().max() < 1e-3 and (cqs2.cqs(d) - d.ec_cqs).abs().max() < 1e-3
    ranked = d.assign(value=cqs2.cqs2(d, "pipeline")).sort_values(["ec_id", "value"])
    assert (ranked.groupby("ec_id").ec_rank.diff().dropna() == 1).all()


def test_negative_validation_values_are_missing():
    assert np.isnan(cm.molprobity_score(-1, 0, 98)) and cm.molprobity_score(0, 0, 100) == pytest.approx(0.5)
