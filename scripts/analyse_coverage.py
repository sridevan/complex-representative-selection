"""Summarise how minimum and harmonic coverage differ across the whole eligible population."""
import pandas as pd

from representative_selection import data


def main():
    results = data.ROOT / "results"
    s = pd.read_parquet(results / "coverage_by_complex.parquet")
    s["gap_min"] = s.min_pick_c_min - s.harm_pick_c_min
    s["gap_harm"] = s.harm_pick_c_harm - s.min_pick_c_harm
    d = s.disagree_min_vs_harm
    tests = {
        "complexes": s.complex_id.notna(),
        "disagree_min_vs_harm": d,
        "disagree_either_gap_ge_0.02": d & ((s.gap_min >= 0.02) | (s.gap_harm >= 0.02)),
        "disagree_either_gap_ge_0.05": d & ((s.gap_min >= 0.05) | (s.gap_harm >= 0.05)),
        "disagree_both_gaps_ge_0.01": d & (s.gap_min >= 0.01) & (s.gap_harm >= 0.01),
        "harmonic_hides": d & (s.harm_pick_c_min < 0.5) & (s.gap_min >= 0.05),
        "minimum_oversensitive": d & (s.gap_harm >= 0.05) & (s.gap_min < 0.02),
        "disagree_harm_physical_vs_accession": s.disagree_harm_vs_harm_acc,
        "disagree_min_vs_mean": s.disagree_min_vs_mean,
        "disagree_min_vs_geom": s.disagree_min_vs_geom,
        "disagree_harm_vs_mean": s.disagree_harm_vs_mean,
        "current_c_min_lt_0.5": s.current_c_min < 0.5,
        "current_c_min_lt_0.5_and_harm_ge_0.7": (s.current_c_min < 0.5) & (s.current_c_harm >= 0.7),
        "current_c_min_lt_0.5_and_best_ge_0.9": (s.current_c_min < 0.5) & (s.min_pick_c_min >= 0.9),
        "current_10pt_below_best_c_min": s.min_pick_c_min - s.current_c_min >= 0.10,
    }
    table = pd.DataFrame({k: m.groupby(s.kind).sum() for k, m in tests.items()}).T
    table["all"] = table.sum(axis=1)
    table.to_csv(results / "coverage_aggregation_summary.csv", index_label="measure")
    keep = ["complex_id", "kind", "composition", "n_candidates", "min_pick_assembly", "min_pick_c_min", "min_pick_c_harm",
            "harm_pick_assembly", "harm_pick_c_min", "harm_pick_c_harm", "gap_min", "gap_harm"]
    examples = [s[tests[k]].nlargest(10, g)[keep].assign(example=k) for k, g in (("harmonic_hides", "gap_min"), ("minimum_oversensitive", "gap_harm"))]
    pd.concat(examples).to_csv(results / "coverage_examples.csv", index=False)
    print(table.astype(int).to_string())


if __name__ == "__main__":
    main()
