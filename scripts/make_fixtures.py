"""Extract the small test set in data/fixtures from the frozen Phase 3 sample, with the selections of the saved results as expected values.

Needs data/processed/core_chains.parquet for the chain coverage. Only needed if the fixtures are to change.
"""
import numpy as np
import pandas as pd

from representative_selection import data

SEED, PER_KIND, LARGEST = 1, 14, 12
INPUTS = ["entry_id", "geometry_quality", "clash_abs", "rama_abs", "rota_abs", "rna_abs", "rfree_validated", "rfree_reported", "q_score", "q_emdb", "xml_method", "xml_resolution"]


def main():
    source, results, out = data.ROOT / "data/large_scale", data.ROOT / "results", data.ROOT / "data/fixtures"
    c, picks = pd.read_parquet(source / "candidates.parquet"), pd.read_csv(results / "phase3_full_picks.csv").set_index("complex_id")
    small = c.groupby("complex_id").agg(kind=("kind", "first"), n=("assembly", "size"), chains=("n_core_chains", "max")).query("n <= @LARGEST and chains <= 12")
    rng, chosen = np.random.default_rng(SEED), set(picks.index[picks.safeguard_changes_selection])
    take = lambda ids, n: chosen.update(rng.choice(sorted(set(ids) - chosen), n, replace=False))
    for kind in ("monomer", "homomer", "heteromer"):
        take(small.index[small.kind == kind], PER_KIND)
    p = picks.reindex(small.index)
    take(p.index[p.coverage_first_decides & ~p.no_scored_candidate], 4)
    take(p.index[p.no_scored_candidate], 2)
    take(p.index[p.replacement_rule_keeps_current], 4)
    take(p.index[p.current_unscored & (p.current != p["S+policy_v2"])], 4)
    c = c[c.complex_id.isin(chosen)].merge(pd.read_parquet(source / "score8.parquet")[["assembly", "score8_mean"]], on="assembly", validate="1:1")
    q = pd.read_parquet(source / "quality_metrics.parquet")[INPUTS]
    chains = pd.read_parquet(data.ROOT / "data/processed/core_chains.parquet")
    matched = pd.read_csv(results / "phase3_matched_picks.csv").set_index("complex_id").score8_mean
    expected = picks.loc[sorted(chosen)].drop(columns="M_simplified").join(matched)
    c[["complex_id", "assembly", "entry_id", "kind", "composition", "is_current", "n_core_chains", "c_min", "method", "resolution", "has_bound", "score8_mean"]].to_csv(out / "candidates.csv", index=False)
    q[q.entry_id.isin(c.entry_id)].to_csv(out / "entries.csv", index=False)
    chains.loc[chains.assembly.isin(c.assembly), ["entry_id", "assembly_id", "assembly_struct_asym_id", "accession", "coverage"]].to_csv(out / "chains.csv", index=False)
    expected.reset_index().to_csv(out / "expected.csv", index=False)
    print(len(chosen), "complexes,", len(c), "candidates")


if __name__ == "__main__":
    main()
