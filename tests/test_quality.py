import json
import gzip

import numpy as np
import pandas as pd
import pytest

from representative_selection import quality

REFERENCE = pd.DataFrame({"resolution": [1.0, 2.0, 3.0], "n_entries": [1, 2, 1]})
PCT = {"clashscore": 65.8, "percent-rama-outliers": 100.0, "percent-rota-outliers": 48.5,
       "DCC_Rfree": 90.0, "percent-RSRZ-outliers": 100.0}


def record(pct=PCT, overall=74.71, method="X-ray diffraction", resolution=1.8):
    return quality.parse_entry({"overall_quality": overall, "geometry_quality": 65.48, "data_quality": None},
                               {k: {"rawvalue": 1.0, "absolute": v} for k, v in pct.items()},
                               [{"experimental_method": method, "resolution": resolution}])


def test_parse_keeps_missing_values_missing():
    row = quality.parse_entry(None, None, None)
    assert row["method"] is None and all(np.isnan(v) for k, v in row.items() if k != "method")
    assert np.isnan(record()["data_quality"]) and record()["method"] == "x-ray diffraction"


def test_overall_quality_is_the_harmonic_mean_of_percentiles():
    assert len(PCT) / sum(1 / v for v in PCT.values()) == pytest.approx(record()["overall_quality"], abs=0.01)


def test_resolution_percentile():
    out = quality.resolution_percentile([1.0, 2.0, 3.0, 9.0, np.nan], REFERENCE)
    assert out[:4].tolist() == [100.0, 75.0, 25.0, 0.0] and np.isnan(out[4])


def test_quality_with_resolution():
    q = quality.quality_with_resolution(pd.DataFrame([record(resolution=2.0), record(resolution=np.nan), record(pct={})]), REFERENCE)
    assert q[0] == pytest.approx(6 / (sum(1 / v for v in PCT.values()) + 1 / 75) / 100)
    assert np.isnan(q[1]) and np.isnan(q[2])


def test_better_resolution_never_lowers_quality():
    q = quality.quality_with_resolution(pd.DataFrame([record(resolution=r) for r in (3.0, 2.0, 1.0)]), REFERENCE)
    assert q.is_monotonic_increasing


def test_zero_percentile_gives_zero_not_missing():
    q = quality.quality_with_resolution(pd.DataFrame([record(pct={**PCT, "clashscore": 0.0})]), REFERENCE)
    assert q[0] == 0.0


def test_cached_records_are_not_requested_again(tmp_path, monkeypatch):
    calls = []
    monkeypatch.setattr(quality, "request", lambda m, u, d=None, attempts=4: calls.append(d) or b'{"1abc": {"overall_quality": 5}}')
    for _ in range(2):
        out = quality.fetch_api(["1abc", "2xyz"], "quality", "https://example.org/", tmp_path, 50)
    assert calls == ["1abc,2xyz"] and out["2xyz"]["raw"] is None and out["1abc"]["source"].endswith("1abc")


def test_parse_xml(tmp_path):
    path = tmp_path / "x.xml.gz"
    path.write_bytes(gzip.compress(b'<a><Entry Q_score="0.51" atom_inclusion_all_atoms="NotAvailable" XMLcreationDate="d"/></a>'))
    out = quality.parse_xml(path)
    assert out["em_q_score"] == 0.51 and np.isnan(out["em_atom_inclusion"]) and quality.parse_xml(tmp_path / "none") == {}


def test_failing_batch_isolates_the_faulty_entry(monkeypatch):
    def fake(method, url, data, attempts):
        if "bad" in data:
            raise RuntimeError("server error")
        return json.dumps({e: {"x": 1} for e in data.split(",")}).encode()
    monkeypatch.setattr(quality, "request", fake)
    found, failed = quality.request_batch("u", ["a", "b", "bad", "c", "d"])
    assert sorted(found) == ["a", "b", "c", "d"] and failed == ["bad"]
