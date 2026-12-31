"""Calibrate the raw-metric coefficients on entries and complexes that are in no assessment set. Needs no network access."""
import json

import numpy as np
import pandas as pd

from representative_selection import data, raw_metrics
from representative_selection.quality import EM, XRAY


def main():
    config, c = data.load_config()["raw_metrics"], raw_metrics.calibration_sample()
    s = config["calibration"]
    run = lambda t: raw_metrics.calibrate(t, s["max_resolution"], s["matched_resolution"])
    boot = pd.DataFrame([run(c.sample(frac=1, replace=True, random_state=i)) for i in range(500)])
    names, w = ["geometry", "rfree", "q_score", "coverage", "em_offset"], config["coefficients"]
    fitted = run(c)
    near = c[c.resolution.between(*s["matched_resolution"])]
    offset = w["rfree"] * near[near.method == XRAY].fit_value.median() - w["q_score"] * (1 - near[near.method == EM].fit_value.median())
    slope = {m: float(np.polyfit(*x[["resolution", "fit_value"]].to_numpy().T, 1)[0]) for m, x in c[(c.resolution > 0) & (c.resolution <= s["max_resolution"])].dropna(subset=["fit_value"]).groupby("method")}
    out = {"fitted": fitted, "interval_95": {k: boot[k].quantile([.025, .975]).tolist() for k in names}, "used": w, "offset_for_rounded_weights": float(offset),
           "extra_angstrom_per_angstrom_from_fit": {"xray": w["rfree"] * slope[XRAY], "em": -w["q_score"] * slope[EM]},
           "fit_quantiles": {m: c[c.method == m].fit_value.quantile([.05, .5, .95]).round(4).tolist() for m in (XRAY, EM)}}
    rounded = json.loads(json.dumps(out), parse_float=lambda v: round(float(v), 4))
    (data.ROOT / "results/raw_calibration.json").write_text(json.dumps(rounded, indent=2) + "\n")
    print(json.dumps(rounded, indent=2))


if __name__ == "__main__":
    main()
