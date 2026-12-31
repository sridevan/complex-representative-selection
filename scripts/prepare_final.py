"""List the complexes of the final assessment: all mixed-method complexes and random samples of single-method ones."""
import pandas as pd

from representative_selection import data
from representative_selection.quality import EM, XRAY


def main():
    config = data.load_config()["final"]
    c = pd.read_parquet(data.ROOT / "data/processed/candidates.parquet")
    methods = c.groupby("complex_id").method.agg(set)
    mixed = methods.index[methods.map({XRAY, EM}.issubset)]
    groups = {"mixed": sorted(mixed)}
    for name, method in (("xray_only", XRAY), ("em_only", EM)):
        pool = pd.Series(sorted(methods.index[methods.map(lambda m: m == {method})]))
        groups[name] = sorted(pool.sample(config["single_method_sample"], random_state=config["seed"]))
        print(f"{name}: {len(groups[name])} of {len(pool)}")
    group = {i: k for k, ids in groups.items() for i in ids}
    out = data.ROOT / "data/final"
    out.mkdir(parents=True, exist_ok=True)
    chosen = c[c.complex_id.isin(group)].assign(group=lambda x: x.complex_id.map(group))
    keep = ["group", "complex_id", "assembly", "entry_id", "name", "kind", "is_current", "n_core_chains", "c_min", "c_harm", "method", "resolution", "has_bound"]
    chosen[keep].to_parquet(out / "candidates.parquet", index=False, compression="zstd")
    print(chosen.groupby("group").agg(complexes=("complex_id", "nunique"), candidates=("assembly", "size"), entries=("entry_id", "nunique")).to_string())


if __name__ == "__main__":
    main()
