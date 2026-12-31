"""Score the benchmark and write the strategy comparison and blinded case tables. Needs no network access."""
import numpy as np
import pandas as pd

from representative_selection import data, evaluation


def choose_cases(s: pd.DataFrame) -> pd.DataFrame:
    """Up to three complexes per category, largest effect first, each complex used once."""
    w = s.set_index(["complex_id", "strategy"]).unstack()
    d = lambda column, name="D_q1_harm": w[(column, name)]
    changed = ~d("change").isin(["retained", "tied_with_current"])
    same_method = d("method_change") == ""
    rules = [
        ("minimum and harmonic scores choose differently", d("selected") != d("selected", "C_q1_min"), (d("c_min") - d("c_min", "C_q1_min")).abs()),
        ("score selects a much more complete structure", changed & (d("d_c_min") >= 0.10) & (d("d_resolution") < 1), d("d_c_min")),
        ("score lowers coverage", changed & (d("d_c_min") <= -0.05), -d("d_c_min")),
        ("score accepts much worse resolution", changed & (d("d_resolution") >= 1), d("d_resolution")),
        ("score switches from X-ray to EM", d("method_change") == "x-ray diffraction > electron microscopy", d("d_resolution")),
        ("adding resolution to quality changes the choice", d("selected") != d("selected", "D2_q2_harm"), (d("resolution") - d("resolution", "D2_q2_harm")).abs()),
        ("score and coverage-first disagree", d("selected") != d("selected", "B_coverage_first"), (d("c_min") - d("c_min", "B_coverage_first")).abs()),
        ("same method, better quality at similar coverage", changed & same_method & (d("d_c_min").abs() < 0.03), d("d_q1")),
        ("current representative retained", ~changed, d("c_min")),
    ]
    used, rows = set(), []
    for label, mask, size in rules:
        for cid in size[mask.to_numpy(dtype=bool)].sort_values(ascending=False, kind="stable").index:
            if sum(r["category"] == label for r in rows) == 2:
                break
            if cid not in used:
                used.add(cid)
                rows.append({"case": f"case_{len(rows) + 1:02d}", "complex_id": cid, "category": label})
    return pd.DataFrame(rows)


def blinded_tables(cases, scored, chains, selections, seed, limit=8):
    """Shuffled candidate tables without scores or selections, and a separate key."""
    rng, tables, key = np.random.default_rng(seed), [], []
    for case in cases.itertuples():
        t = evaluation.inspect_complex(case.complex_id, scored, chains, selections)
        picks = t.index[t.selected_by != ""].tolist()
        others = [i for i in t.index if i not in picks]
        take = picks + rng.permutation(others)[:max(0, limit - len(picks))].tolist()
        t = t.loc[rng.permutation(take)].reset_index(drop=True)
        t.insert(0, "candidate", [chr(65 + i) for i in range(len(t))])
        t.insert(0, "case", case.case)
        key.append(t[["case", "candidate", "assembly", "selected_by"]].assign(complex_id=case.complex_id, category=case.category))
        tables.append(t.drop(columns=[c for c in t if c in ("selected_by", "q1", "q2", *evaluation.SCORES)]).assign(acceptable="", best="", comment=""))
    return pd.concat(tables), pd.concat(key)


def main():
    config, results = data.load_config(), data.ROOT / "results"
    th = config["thresholds"]
    benchmark, candidates, chains, metrics = data.load_benchmark()
    scored = evaluation.add_scores(candidates, metrics, data.archive_resolution())
    s = evaluation.annotate(evaluation.select(scored, th["coverage_first_tiers"], th["em_margin"]), scored, th["severe_incomplete"])
    info = scored.groupby("complex_id").agg(name=("name", "first"), kind=("kind", "first"), composition=("composition", "first"),
                                            methods=("method", lambda x: "+".join(sorted(set(x)))), n_candidates=("assembly", "size"), n_entries=("entry_id", "nunique"))
    s = s.merge(benchmark[["complex_id", "stratum"]], on="complex_id").merge(info, on="complex_id")
    s["scoring_version"] = config["scoring_version"]
    s.to_csv(results / "benchmark_selections.csv", index=False)
    scored.to_csv(results / "benchmark_scored_candidates.csv", index=False)
    groups = [("all", s)] + [(f"kind={k}", g) for k, g in s.groupby("kind")] + [(f"methods={k}", g) for k, g in s.groupby("methods")] \
        + [(f"stratum={k}", g) for k, g in s.groupby("stratum")]
    summary = pd.concat([evaluation.summarise(g).assign(group=k) for k, g in groups])
    summary.insert(0, "group", summary.pop("group"))
    summary.to_csv(results / "strategy_summary.csv", index=False)
    cases = choose_cases(s)
    tables, key = blinded_tables(cases, scored, chains, s, config["benchmark"]["seed"])
    tables.to_csv(results / "case_studies_blinded.csv", index=False)
    key.to_csv(results / "case_studies_key.csv", index=False)
    print(summary[summary.group == "all"].set_index("strategy").drop(columns="group").T.round(3).to_string())


if __name__ == "__main__":
    main()
