"""Build the comparison population, the coverage comparison and the benchmark sample."""
import time

import pandas as pd

from representative_selection import data


def main():
    start, config = time.time(), data.load_config()
    data.verify_inputs(config)
    inputs = data.load_inputs(config)
    print(f"inputs loaded {time.time() - start:.0f}s", flush=True)
    p = data.build_population(inputs)
    print(f"population built {time.time() - start:.0f}s", flush=True)
    summary = data.compare_aggregation(p["candidates"])
    b = config["benchmark"]
    negative = pd.read_csv(data.input_path(config, "negative_score_examples"))
    pools = data.benchmark_pools(p["candidates"], summary, negative, b["max_candidates"])
    benchmark = data.sample_benchmark(pools, b["strata"], b["seed"])

    processed, results, bench = (data.ROOT / d for d in ("data/processed", "results", "data/benchmark"))
    for folder in (processed, results, bench):
        folder.mkdir(parents=True, exist_ok=True)
    p["candidates"].to_parquet(processed / "candidates.parquet", index=False)
    p["chains"].to_parquet(processed / "core_chains.parquet", index=False)
    p["excluded"].to_parquet(processed / "excluded_assemblies.parquet", index=False)
    p["funnel"].to_csv(results / "population_funnel.csv", index=False)
    p["excluded"].groupby("reason", sort=False).agg(
        assemblies=("assembly", "size"), complexes=("complex_id", "nunique"), current_representatives=("is_current", "sum"),
    ).to_csv(results / "exclusions.csv")
    summary.round(6).to_parquet(results / "coverage_by_complex.parquet", index=False, compression="zstd")
    benchmark.to_csv(bench / "benchmark_complexes.csv", index=False)
    ids = set(benchmark.complex_id)
    p["candidates"][p["candidates"].complex_id.isin(ids)].to_csv(bench / "candidates.csv", index=False)
    p["chains"][p["chains"].complex_id.isin(ids)].to_csv(bench / "core_chains.csv", index=False)
    r = inputs["methods"].resolution.dropna().round(2)
    r[r > 0].value_counts().sort_index().rename_axis("resolution").reset_index(name="n_entries").to_csv(
        data.ROOT / "config/resolution_reference.csv", index=False)
    print(p["funnel"].to_string(index=False))
    print({k: len(v) for k, v in pools.items()})
    print(f"done {time.time() - start:.0f}s; benchmark {len(benchmark)} complexes")


if __name__ == "__main__":
    main()
