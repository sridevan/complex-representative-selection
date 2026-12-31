import gzip

import numpy as np
import pandas as pd
import pytest

from representative_selection import evaluation, quality
from representative_selection.quality import EM, XRAY, grouped_quality, strict_harmonic

REFERENCE = pd.DataFrame({"resolution": [1.0, 2.0, 3.0], "n_entries": [1, 2, 1]})


def entry(method=XRAY, resolution=2.0, geometry=60.0, data=40.0, q=np.nan, rfree=50.0):
    return {"method": method, "resolution": resolution, "geometry_quality": geometry, "data_quality": data, "em_q_pct_abs": q,
            "clashscore_pct": 60.0, "rama_outliers_pct": 60.0, "rota_outliers_pct": 60.0, "rfree_pct": rfree, "rsrz_outliers_pct": 50.0}


def score(*rows):
    return grouped_quality(pd.DataFrame(rows), REFERENCE)


def test_strict_harmonic():
    assert strict_harmonic(0.5, 1.0) == pytest.approx(2 / 3)
    assert strict_harmonic(0.0, 1.0) == 0.0 and np.isnan(strict_harmonic(np.nan, 1.0)) and np.isnan(strict_harmonic(np.nan, 0.0))
    with pytest.raises(ValueError):
        strict_harmonic(50.0, 0.5)


def test_xray_definition():
    out = score(entry()).iloc[0]
    e = 2 / (1 / 0.40 + 1 / 0.75)
    assert out.e == pytest.approx(e) and out.q_grouped == pytest.approx(2 / (1 / 0.60 + 1 / e))
    assert out.missing == "" and out.incomplete == ""


def test_em_definition_ignores_resolution():
    out = score(entry(EM, 2.0, data=np.nan, q=30.0), entry(EM, 9.0, data=np.nan, q=30.0))
    assert out.q_grouped.tolist() == pytest.approx([2 / (1 / 0.6 + 1 / 0.3)] * 2)
    assert out.missing.tolist() == ["", ""] and out.incomplete.tolist() == ["", ""]


def test_missing_parts_are_flagged_and_never_scored():
    out = score(entry(data=np.nan), entry(resolution=np.nan), entry(EM, data=np.nan), entry(geometry=np.nan), entry("solution nmr", np.nan))
    assert out.q_grouped.isna().all()
    assert out.missing.tolist() == ["data_quality", "resolution", "q_score", "geometry", "method_not_supported"]


def test_partly_calculated_data_quality_is_flagged_but_scored():
    out = score(entry(rfree=np.nan)).iloc[0]
    assert out.incomplete == "rfree" and out.missing == "" and out.q_grouped > 0


@pytest.mark.parametrize("field,values", [("geometry", (10, 50, 90)), ("data", (10, 50, 90)), ("resolution", (3.0, 2.0, 1.0))])
def test_better_xray_input_raises_the_score(field, values):
    assert score(*[entry(**{field: v}) for v in values]).q_grouped.is_monotonic_increasing


def test_score_is_bounded_and_independent_of_other_entries():
    rng = np.random.default_rng(0)
    rows = [entry(resolution=r, geometry=g, data=d) for r, g, d in zip(rng.uniform(1, 3, 50), rng.uniform(0, 100, 50), rng.uniform(0, 100, 50))]
    out = score(*rows).q_grouped
    assert out.between(0, 1).all() and score(rows[7]).q_grouped.iloc[0] == out[7]


def test_upper_bound():
    out = score(entry(data=np.nan), entry(data=100.0), entry())
    assert out.q_upper[0] == pytest.approx(out.q_grouped[1]) and out.q_upper[2] == pytest.approx(out.q_grouped[2])


def test_parse_map_fit(tmp_path):
    path = tmp_path / "x.xml.gz"
    path.write_bytes(gzip.compress(b'<a><Entry absolute-percentile-qrelative="56.4" relative-percentile-qrelative="NotAvailable"/></a>'))
    out = quality.parse_map_fit(path)
    assert out["em_q_pct_abs"] == 56.4 and np.isnan(out["em_q_pct_rel"]) and np.isnan(out["em_contour_level"])
    assert quality.parse_map_fit(tmp_path / "none") == {}


def test_unscored_candidate_that_could_win_is_reported():
    base = {"complex_id": "c", "c_min": 1.0}
    table = pd.DataFrame([{**base, "assembly": "a_1", "N_grouped": 0.5, "q_upper": 0.5}, {**base, "assembly": "b_1", "N_grouped": np.nan, "q_upper": 0.6},
                          {**base, "assembly": "d_1", "N_grouped": np.nan, "q_upper": 0.4}])
    assert evaluation.possible_winners(table) == {"c": ["b_1"]}
