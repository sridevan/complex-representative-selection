"""Draw the mixed-method benchmark and the separate calibration sample from the processed population."""
import pandas as pd

from representative_selection import cross_method, data


def main():
    config = data.load_config()["cross_method"]
    c = pd.read_parquet(data.ROOT / "data/processed/candidates.parquet")
    chains = pd.read_parquet(data.ROOT / "data/processed/core_chains.parquet")
    out = data.ROOT / "data/cross_method"
    out.mkdir(parents=True, exist_ok=True)
    earlier = pd.read_csv(data.ROOT / "data/benchmark/benchmark_complexes.csv").complex_id
    both = c.groupby("complex_id").method.agg(lambda x: {cross_method.XRAY, cross_method.EM} <= set(x))
    explored = sorted(set(earlier) & set(both.index[both]))
    strata = cross_method.mixed_strata(c, config, set(earlier))
    new = cross_method.sample_cells(strata, config["per_cell"], config["seed"]).assign(set="new")
    old = pd.DataFrame({"complex_id": explored, "set": "exploratory"})
    benchmark = pd.concat([new, old], ignore_index=True)
    benchmark.to_csv(out / "benchmark_complexes.csv", index=False)
    chosen = c[c.complex_id.isin(benchmark.complex_id)]
    chosen.to_csv(out / "candidates.csv", index=False)
    calibration = cross_method.sample_calibration(c, config["calibration"], set(chosen.entry_id), config["seed"])
    calibration.to_csv(out / "calibration_candidates.csv", index=False)
    wanted = set(chosen.assembly) | set(calibration.assembly)
    chains[chains.assembly.isin(wanted)].to_csv(out / "core_chains.csv", index=False)
    cells = strata.groupby(["coverage_bin", "resolution_bin", "candidate_bin"]).size().rename("available").to_frame()
    cells["sampled"] = new.groupby(["coverage_bin", "resolution_bin", "candidate_bin"]).size()
    cells.fillna(0).astype(int).to_csv(data.ROOT / "results/cross_method_cells.csv")
    print(f"mixed complexes {int(both.sum())}; eligible to sample {len(strata)}; new {len(new)}; exploratory {len(old)}")
    print(f"candidates {len(chosen)}, entries {chosen.entry_id.nunique()}; calibration {calibration.method.value_counts().to_dict()}")
    print(cells.unstack().to_string())


if __name__ == "__main__":
    main()
