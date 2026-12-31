"""Compare sample estimates with exact values over all eligible complexes, for measures that need no quality data of the new complexes.

Needs data/processed/candidates.parquet, which is not included in the repository.
"""
import pandas as pd

from representative_selection import data, sampling


def flags(picks, c, name):
    x, top = c.set_index("assembly"), c.groupby("complex_id").c_min.max().reindex(picks.index)
    a, b = picks[name].map(x.c_min), picks.current.map(x.c_min)
    dr = picks[name].map(x.resolution) - picks.current.map(x.resolution)
    out = {"below_50_better_available": (a < .5) & (top >= .5), "more_complete_available_20": (top - a).round(6) >= .2}
    if name != "current":
        out |= {"changed": picks[name] != picks.current, "coverage_up_5": (a - b).round(6) >= .05, "coverage_down_5": (a - b).round(6) <= -.05, "resolution_worse_0.3": dr.round(6) >= .3}
    return out


def main():
    c = pd.read_parquet(data.ROOT / "data/processed/candidates.parquet", columns=["complex_id", "assembly", "c_min", "resolution", "is_current"])
    every = c[c.is_current].set_index("complex_id").assembly.rename("current").to_frame()
    compared = pd.read_parquet(data.ROOT / "results/score8_population_picks.parquet").set_index("complex_id")
    design = sampling.Design(pd.read_csv(data.ROOT / "data/large_scale/manifest.csv"))
    rows = []
    for name, picks in (("current", every), ("coverage_first", compared), ("score8_mean", compared)):
        inside = pd.Series(True, index=picks.index)
        for k, v in flags(picks, c, name).items():
            e = design.share(v, inside)
            rows.append({"strategy": name, "measure": k, "population": len(v), "exact": v.mean(), "estimate": e["share"], "low": e["low"], "high": e["high"], "inside_interval": e["low"] <= v.mean() <= e["high"]})
    t = pd.DataFrame(rows)
    t.round(6).to_csv(data.ROOT / "results/phase3_sampling_check.csv", index=False)
    print(t.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
