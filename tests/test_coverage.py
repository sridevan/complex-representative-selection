import math

import numpy as np
import pandas as pd
import pytest

from representative_selection.coverage import aggregate, harmonic_coverage, minimum_coverage, top_sets


def frame(chains, entry="1abc"):
    return pd.DataFrame([{"entry_id": entry, "assembly_id": "1", "accession": a, "coverage": c} for a, c in chains])


def test_known_values():
    assert minimum_coverage([1.0, 0.2]) == 0.2
    assert harmonic_coverage([1.0, 0.2]) == pytest.approx(1 / 3)


def test_zero_is_a_value_and_missing_is_not():
    assert harmonic_coverage([1.0, 0.0]) == 0.0
    assert math.isnan(harmonic_coverage([1.0, np.nan])) and math.isnan(minimum_coverage([1.0, np.nan]))
    assert math.isnan(harmonic_coverage([])) and math.isnan(minimum_coverage([]))


def test_missing_chain_makes_the_assembly_unknown_even_beside_a_zero():
    r = aggregate(frame([("P1", 0.0), ("P2", np.nan)])).iloc[0]
    assert math.isnan(r.c_min) and math.isnan(r.c_harm) and math.isnan(r.c_harm_acc)


@pytest.mark.parametrize("copies", [1, 2, 7, 60])
def test_identical_copies_do_not_change_the_value(copies):
    r = aggregate(frame([("P1", 0.63)] * copies)).iloc[0]
    assert r.c_min == pytest.approx(0.63) and r.c_harm == pytest.approx(0.63)


def test_vectorised_matches_scalar_and_bounds_hold():
    rng = np.random.default_rng(1)
    parts = []
    for i in range(200):
        v = rng.random(rng.integers(1, 9))
        parts.append(frame([(f"P{j % 3}", c) for j, c in enumerate(v)], f"e{i}"))
    chains = pd.concat(parts)
    out = aggregate(chains).set_index("entry_id")
    for e, g in chains.groupby("entry_id"):
        assert out.c_harm[e] == pytest.approx(harmonic_coverage(g.coverage))
        assert out.c_min[e] == pytest.approx(minimum_coverage(g.coverage))
    assert (out.c_min <= out.c_harm + 1e-12).all() and (out.c_harm <= out.c_geom + 1e-12).all()
    assert (out.c_geom <= out.c_mean + 1e-12).all()


def test_accession_balanced_mean_ignores_stoichiometry():
    a = aggregate(frame([("P1", 1.0), ("P2", 0.2)])).iloc[0]
    b = aggregate(frame([("P1", 1.0)] * 4 + [("P2", 0.2)])).iloc[0]
    assert a.c_harm_acc == pytest.approx(b.c_harm_acc) and b.c_harm > a.c_harm


def test_coverage_outside_range_is_rejected():
    with pytest.raises(ValueError):
        aggregate(frame([("P1", 1.2)]))


def test_top_sets_keep_ties():
    f = pd.DataFrame({"complex_id": ["c"] * 3, "assembly": ["a_1", "b_1", "c_1"], "v": [0.9, 0.9, 0.1]})
    assert top_sets(f, "v")["c"] == {"a_1", "b_1"}
