import copy

import pytest

import verify_benchmark as vb
from representative_selection import data


@pytest.mark.parametrize("mode", [vb.quick, vb.full])
def test_saved_values_agree(mode):
    check = vb.Checks()
    mode(check)
    assert check.count > 100 and check.failed == []


@pytest.mark.parametrize("section, key, value", [("coefficients", "rfree", 18), ("replacement_margin", None, 0.0)])
def test_a_changed_setting_is_detected(monkeypatch, section, key, value):
    config = copy.deepcopy(data.load_config())
    if key:
        config["raw_metrics"][section][key] = value
    else:
        config["safeguards"][section] = value
    monkeypatch.setattr(vb.data, "load_config", lambda: config)
    check = vb.Checks()
    vb.quick(check)
    assert check.failed


def test_result_comparison_accepts_rounding_but_not_a_changed_value_or_selection():
    from compare_results import difference
    old = b"assembly,score\n1abc_1,0.123456789012345\n"
    assert difference(old, b"assembly,score\n1abc_1,0.123456789012346\n", "csv") == ""
    assert difference(old, b"assembly,score\n1abc_1,0.1235\n", "csv") and difference(old, b"assembly,score\n1abc_2,0.123456789012345\n", "csv")
