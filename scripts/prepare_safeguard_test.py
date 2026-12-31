"""List the complexes for the independent test of the resolution safeguard.

They are in no benchmark, assessment or calibration set, and have a candidate worse than `poor` and one at `good` or better.
Only resolution and earlier use decide; no quality value or score is read.
"""
import pandas as pd

from representative_selection import data

COLUMNS = ["complex_id", "assembly", "entry_id", "name", "kind", "is_current", "n_core_chains", "c_min", "c_harm", "method", "resolution", "has_bound"]


def main():
    config = data.load_config()["safeguards"]["test_set"]
    c = pd.read_parquet(data.ROOT / "data/processed/candidates.parquet")
    used = set(pd.read_parquet(data.ROOT / "data/final/candidates.parquet", columns=["complex_id"]).complex_id)
    for name in ("cross_method/calibration_candidates", "cross_method/benchmark_complexes", "benchmark/benchmark_complexes"):
        used |= set(pd.read_csv(data.ROOT / f"data/{name}.csv").complex_id)
    g = c.assign(poor=c.resolution > config["poor"], good=c.resolution.between(0, config["good"], inclusive="right")).groupby("complex_id")
    fits = g.poor.any() & g.good.any()
    chosen = c[c.complex_id.isin(set(fits.index[fits]) - used)]
    folder = data.ROOT / "data/safeguard_test"
    folder.mkdir(parents=True, exist_ok=True)
    chosen[COLUMNS].assign(group="safeguard_test").to_parquet(folder / "candidates.parquet", index=False, compression="zstd")
    print(chosen.complex_id.nunique(), "complexes,", len(chosen), "candidates,", chosen.entry_id.nunique(), "entries;", chosen.drop_duplicates("entry_id").method.value_counts().to_dict())


if __name__ == "__main__":
    main()
