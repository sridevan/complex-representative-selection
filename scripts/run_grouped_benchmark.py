"""Score the benchmark with the grouped quality and compare it with the earlier strategies. Needs no network access."""
import numpy as np
import pandas as pd

from representative_selection import data, evaluation, quality

TEXT = {"entry_id": str, "assembly_id": str}
MAIN = ["A_current", "B_coverage_first", "C2_q2_min", "N_grouped"]
BLINDED = ["method", "resolution", "has_bound", "c_min", "geometry_quality", "data_quality", "rfree", "r_gap", "clashscore", "rama_outliers",
           "rsrz_outliers", "em_q_score", "em_q_pct_abs", "em_q_pct_rel", "em_atom_inclusion", "missing", "incomplete", "chain_coverage"]


def benchmark_scores():
    """Benchmark tables with every score, and the annotated selections."""
    config = data.load_config()
    th = config["thresholds"]
    benchmark, candidates, chains, metrics = data.load_benchmark()
    archive = data.archive_resolution()
    xray = pd.read_csv(data.ROOT / "config/resolution_reference_xray.csv")
    evidence = pd.read_csv(data.ROOT / "data/benchmark/evidence_metrics.csv", dtype=TEXT)
    scored = evaluation.add_grouped_scores(evaluation.add_scores(candidates, metrics, archive), evidence, xray, archive)
    picks = evaluation.select(scored, th["coverage_first_tiers"], th["em_margin"], evaluation.PHASE2_SCORES)
    s = evaluation.annotate(picks, scored, th["severe_incomplete"])
    extra = scored.set_index("assembly")[["g", "e", "q_grouped", "r_gap", "em_q_pct_abs", "em_q_pct_rel", "em_atom_inclusion", "missing", "incomplete"]]
    s = s.join(extra, on="selected").join(extra.add_prefix("current_"), on="current")
    s["switch_without_coverage_gain"] = (s.method_change != "") & (s.d_c_min < th["material_coverage"])
    info = scored.groupby("complex_id").agg(name=("name", "first"), kind=("kind", "first"), n_candidates=("assembly", "size"),
                                            methods=("method", lambda x: "+".join(sorted({"X-ray" if m == quality.XRAY else "EM" for m in x}))))
    s = s.merge(benchmark[["complex_id", "stratum"]], on="complex_id").merge(info, on="complex_id")
    s["scoring_version"] = config["grouped_scoring_version"]
    return config, scored, chains, s


def yardsticks(scored, levels=(2.0, 2.5, 3.0, 3.5, 4.0), width=0.25):
    """What the same resolution is worth to each method: reference percentiles for X-ray, observed Q-score percentiles for cryo-EM."""
    xray = pd.read_csv(data.ROOT / "config/resolution_reference_xray.csv")
    archive = data.archive_resolution()
    e = scored.drop_duplicates("entry_id")
    rows = []
    for x in levels:
        near = e[(e.resolution - x).abs() <= width]
        em, xr = near[near.method == quality.EM], near[(near.method == quality.XRAY) & near.e.notna()]
        rows.append({"resolution": x, "xray_resolution_pct": quality.resolution_percentile([x], xray)[0],
                     "archive_resolution_pct": quality.resolution_percentile([x], archive)[0], "n_em": len(em), "median_em_q_pct": em.em_q_pct_abs.median(),
                     "n_xray": len(xr), "median_xray_e": 100 * xr.e.median(), "median_xray_g": 100 * xr.g.median(), "median_em_g": 100 * em.g.median()})
    return pd.DataFrame(rows)


def main():
    results = data.ROOT / "results"
    config, scored, chains, s = benchmark_scores()
    scored.to_csv(results / "grouped_scored_candidates.csv", index=False)
    s.to_csv(results / "grouped_selections.csv", index=False)
    groups = [("all", s)] + [(f"methods={k}", g) for k, g in s.groupby("methods")] + [(f"kind={k}", g) for k, g in s.groupby("kind")]
    summary = pd.concat([evaluation.summarise(g).assign(group=k) for k, g in groups])
    keys = {k: g for k, g in groups}
    summary["switch_without_coverage_gain"] = [int(keys[r.group][keys[r.group].strategy == r.strategy].switch_without_coverage_gain.sum()) for r in summary.itertuples()]
    summary.insert(0, "group", summary.pop("group"))
    summary.to_csv(results / "grouped_strategy_summary.csv", index=False)
    contests = [evaluation.method_contest(scored, score, q).assign(score=score) for score, q in
                (("C2_q2_min", "q2"), ("N_grouped", "q_grouped"), ("N_archive_ref", "q_archive_ref"))]
    pd.concat(contests).to_csv(results / "method_contest.csv", index=False)
    yardsticks(scored).to_csv(results / "evidence_yardsticks.csv", index=False)
    entries = scored.drop_duplicates("entry_id")
    flags = pd.concat([entries.groupby("method")[k].value_counts().rename("entries").reset_index().rename(columns={k: "parts"}).assign(flag=k)
                       for k in ("missing", "incomplete")])
    flags.assign(parts=flags.parts.replace("", "none")).to_csv(results / "grouped_missing_parts.csv", index=False)
    could = evaluation.possible_winners(scored)
    pd.DataFrame([{"complex_id": k, "assembly": a} for k, v in could.items() for a in v], columns=["complex_id", "assembly"]).to_csv(
        results / "grouped_possible_winners.csv", index=False)

    cases = pd.read_csv(results / "case_studies_key.csv").drop_duplicates("case")[["case", "complex_id", "category"]]
    rng, tables, key = np.random.default_rng(config["benchmark"]["seed"] + 1), [], []
    text = (chains.accession + ":" + chains.assembly_struct_asym_id + "=" + chains.coverage.map("{:.2f}".format)).groupby(chains.assembly).agg(" ".join)
    for c in cases.itertuples():
        t = scored[scored.complex_id == c.complex_id].assign(chain_coverage=lambda x: x.assembly.map(text))
        p = s[(s.complex_id == c.complex_id) & s.strategy.isin(MAIN)].groupby("selected").strategy.agg(" ".join)
        t["selected_by"] = t.assembly.map(p).fillna("")
        chosen = t.index[t.selected_by != ""].tolist()
        others = [i for i in t.index if i not in chosen]
        take = chosen + rng.permutation(others)[:max(0, 8 - len(chosen))].tolist()
        t = t.loc[rng.permutation(take)].reset_index(drop=True)
        t.insert(0, "candidate", [chr(65 + i) for i in range(len(t))])
        t.insert(0, "case", c.case)
        key.append(t[["case", "candidate", "assembly", "selected_by"]].assign(complex_id=c.complex_id, category=c.category))
        tables.append(t[["case", "candidate", *BLINDED]].assign(acceptable="", best="", confidence="", comment=""))
    pd.concat(tables).to_csv(results / "grouped_case_studies_blinded.csv", index=False)
    pd.concat(key).to_csv(results / "grouped_case_studies_key.csv", index=False)
    print(summary[summary.group == "all"].set_index("strategy").drop(columns="group").T.round(3).to_string())


if __name__ == "__main__":
    main()
