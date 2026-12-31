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
