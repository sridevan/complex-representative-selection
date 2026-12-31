"""Calibrate and compare the cross-method scores on the mixed-method benchmark. Needs no network access."""
import json

import numpy as np
import pandas as pd

from representative_selection import cross_method as cm
from representative_selection import data, evaluation, quality, scoring

TEXT = {"entry_id": str, "assembly_id": str, "assembly_struct_asym_id": str}
MAIN = ["A_current", "B_coverage_first", "C2_q2_min", "N_grouped", "P_additive", "M_shared"]
SENSITIVITY = ["P_coverage_x2", "P_no_offset", "P_imputed", "M_imputed"]
SCORES = MAIN[2:] + SENSITIVITY
QUALITY_ONLY = {"C2_q2_min": "q2", "N_grouped": "q_grouped", "P_additive": "p_quality", "M_shared": "q_shared"}
METRICS = ["molprobity", "rsr", "rscc", "q_score", "inclusion", "rfree_pct_rel", "rsrz_pct_rel", "q_pct_rel", "p_quality"]
BLINDED = ["method", "resolution", "has_bound", "c_min", "molprobity", "clashscore", "rama_outliers", "rota_outliers", "rfree", "rsrz_outliers",
           "rsr", "rscc", "em_q_score", "em_q_pct_rel", "q_score", "inclusion", "missing_fit", "chain_coverage"]


def read(name):
    return pd.read_csv(data.ROOT / "data/cross_method" / name, dtype=TEXT, keep_default_na=False, na_values=["", "nan"])


def add_all_scores(candidates, metrics, fit, archive, xray, calibration=None, config=None):
    t = evaluation.add_scores(candidates, metrics, archive).join(fit, on="assembly")
    t = pd.concat([t, quality.grouped_quality(t, xray)[["g", "e", "q_grouped"]], cm.shared_resolution_quality(t, archive)], axis=1)
    calibration = calibration or cm.calibrate(t, config["matched_resolution"])
    typical = {k: v + (calibration["offset"] if k == quality.EM else 0) for k, v in calibration["typical_fit"].items()}
    t["p_quality"] = -cm.additive_penalty(t.assign(c_min=1.0), calibration)
    t["P_additive"] = -cm.additive_penalty(t, calibration)
    t["P_coverage_x2"] = -cm.additive_penalty(t, calibration, coverage_factor=2)
    t["P_no_offset"] = -cm.additive_penalty(t, calibration, offset_shift=-calibration["offset"])
    t["P_imputed"] = -cm.additive_penalty(t, calibration, fill=typical)
    t["N_grouped"] = scoring.combined_score(t.q_grouped, t.c_min)
    t["M_shared"] = scoring.combined_score(t.q_shared, t.c_min)
    calibration.setdefault("typical_shared_fit", {m: float(t.loc[t.method == m, "shared_v"].median()) for m in cm.FIT})
    filled = t.shared_v.fillna(t.method.map(calibration["typical_shared_fit"]))
    t["M_imputed"] = scoring.combined_score(quality.strict_harmonic(t.shared_g, filled, t.shared_r), t.c_min)
    p = cm.penalty_parts(t)
    t["missing_fit"] = [";".join(k for k in cm.FIT.get(m, ()) if np.isnan(p.at[i, k])) for i, m in t.method.items()]
    return t, calibration


def benchmark_scores():
    config = data.load_config()
    archive = data.archive_resolution()
    xray = pd.read_csv(data.ROOT / "config/resolution_reference_xray.csv")
    metrics, fit = read("quality_metrics.csv"), read("core_fit.csv").set_index("assembly")
    sample, calibration = add_all_scores(read("calibration_candidates.csv"), metrics, fit, archive, xray, config=config["cross_method"]["calibration"])
    scored, _ = add_all_scores(read("candidates.csv"), metrics, fit, archive, xray, calibration)
    return config, read("benchmark_complexes.csv"), read("core_chains.csv"), sample, calibration, scored


def select(scored, config):
    th = config["thresholds"]
    s = evaluation.select(scored, th["coverage_first_tiers"], th["em_margin"], {k: None for k in SCORES})
    s = s[s.strategy.isin(MAIN + SENSITIVITY)]
    s = evaluation.annotate(s, scored, th["severe_incomplete"])
    extra = scored.set_index("assembly")[METRICS]
    s = s.join(extra, on="selected").join(extra.add_prefix("current_"), on="current")
    s["d_molprobity"] = s.molprobity - s.current_molprobity
    b = config["cross_method"]["benefit"]
    quality_gain = (s.d_resolution <= -b["resolution"]) | (s.d_molprobity <= -b["molprobity"])
    changed = s.change.isin(["same_entry", "different_entry"])
    s["changed"] = changed
    s["no_benefit"] = changed & ~quality_gain & (s.d_c_min < b["coverage"])
    s["coverage_loss_no_quality_gain"] = changed & ~quality_gain & (s.d_c_min <= -b["coverage"])
    s["switch_no_benefit"] = s.no_benefit & (s.method_change != "")
    return s


def summarise(s, group):
    rows = []
    for name in MAIN + SENSITIVITY:
        g = s[s.strategy == name]
        ch = g[g.changed]
        rows.append({
            "group": group, "strategy": name, "complexes": len(g), "undecided": int(g.selected.isna().sum()), "changed": len(ch), "picks_em": int((g.method == quality.EM).sum()),
            "xray_to_em": int((g.method_change == f"{quality.XRAY} > {quality.EM}").sum()), "em_to_xray": int((g.method_change == f"{quality.EM} > {quality.XRAY}").sum()),
            "c_min_up_5pt": int((ch.d_c_min >= .05).sum()), "c_min_down_5pt": int((ch.d_c_min <= -.05).sum()),
            "resolution_better_0.5A": int((ch.d_resolution <= -.5).sum()), "resolution_worse_0.5A": int((ch.d_resolution >= .5).sum()),
            "molprobity_better_0.5": int((ch.d_molprobity <= -.5).sum()), "molprobity_worse_0.5": int((ch.d_molprobity >= .5).sum()),
            "no_benefit": int(g.no_benefit.sum()), "switch_no_benefit": int(g.switch_no_benefit.sum()),
            "coverage_loss_no_quality_gain": int(g.coverage_loss_no_quality_gain.sum()),
            "severely_incomplete": int(g.severe_incomplete.sum()), "mean_c_min": g.c_min.mean(), "median_resolution": g.resolution.median(),
            "median_molprobity": g.molprobity.median(), "complexes_with_unscored": int((g.n_unscored > 0).sum())})
    return pd.DataFrame(rows)


def same_resolution_preference(sample, edges=(1.5, 2.0, 2.5, 3.0, 3.5, 4.0)):
    """Chance that a random cryo-EM entry outscores a random X-ray entry of the same resolution band, coverage ignored."""
    t, rows = sample[sample[list(QUALITY_ONLY.values())].notna().all(axis=1)], []
    for low, high in zip(edges[:-1], edges[1:]):
        near = t[(t.resolution > low) & (t.resolution <= high)]
        x, e = near[near.method == quality.XRAY], near[near.method == quality.EM]
        row = {"resolution": f"{low}-{high}", "n_xray": len(x), "n_em": len(e)}
        for name, column in (*QUALITY_ONLY.items(), ("molprobity_only", "molprobity")):
            a, b = e[column].to_numpy()[:, None], x[column].to_numpy()[None, :]
            if name == "molprobity_only":
                a, b = -a, -b
            row[name] = float(((a > b) + 0.5 * (a == b)).mean()) if a.size and b.size else np.nan
        rows.append(row)
    return pd.DataFrame(rows)


def matched_pairs(scored, limits):
    """Per complex, the X-ray and cryo-EM candidates closest in resolution among those with similar coverage and all scores."""
    t, rows = scored[scored[MAIN[2:]].notna().all(axis=1)], []
    for cid, g in t.groupby("complex_id"):
        p = g[g.method == quality.XRAY].merge(g[g.method == quality.EM], on="complex_id", suffixes=("_xray", "_em"))
        p["gap"], p["cov"] = (p.resolution_em - p.resolution_xray).abs().round(3), (p.c_min_em - p.c_min_xray).abs()
        p = p[(p.gap <= limits["resolution"]) & (p["cov"] <= limits["coverage"])].sort_values(["gap", "cov", "assembly_xray", "assembly_em"])
        if len(p):
            r = p.iloc[0]
            rows.append({"complex_id": cid, **{k: r[k] for f in ("assembly", "resolution", "c_min", "molprobity") for k in (f"{f}_xray", f"{f}_em")},
                         **{f"em_preferred_{n}": bool(r[f"{n}_em"] > r[f"{n}_xray"]) for n in MAIN[2:]},
                         "em_better_molprobity": bool(r.molprobity_em < r.molprobity_xray)})
    return pd.DataFrame(rows)


def fit_only_preference(sample, calibration):
    """Same comparison as above for all bands together, using only the parts that differ between methods."""
    t = sample[sample.p_quality.notna() & sample.q_shared.notna()]
    geometry = calibration["weights"]["molprobity"] * t.molprobity
    parts = {"additive: fit": t.p_quality + t.resolution + geometry, "additive: geometry": -t.molprobity, "shared: fit": t.shared_v, "shared: geometry": t.shared_g}
    rows, near = [], t.resolution.between(2.5, 3.5)
    for name, v in parts.items():
        a, b = v[near & (t.method == quality.EM)].to_numpy()[:, None], v[near & (t.method == quality.XRAY)].to_numpy()[None, :]
        rows.append({"part": name, "em_preferred": float(((a > b) + 0.5 * (a == b)).mean()), "n_em": a.size, "n_xray": b.size})
    return pd.DataFrame(rows)


def offset_robustness(sample, scored, calibration, config, n=300):
    """Spread of the calibrated offset over bootstrap samples and matching windows, and the effect of moving it."""
    c, rng = config["cross_method"]["calibration"], np.random.default_rng(config["cross_method"]["seed"])
    draws = [cm.calibrate(sample.iloc[rng.integers(0, len(sample), len(sample))].reset_index(drop=True), c["matched_resolution"]) for _ in range(n)]
    offsets = np.array([d["offset"] for d in draws])
    rows = [{"check": "bootstrap 2.5%", "value": np.quantile(offsets, .025)}, {"check": "bootstrap 97.5%", "value": np.quantile(offsets, .975)}]
    rows += [{"check": f"window {a}-{b}", "value": cm.calibrate(sample, (a, b))["offset"]} for a, b in ((2.0, 3.0), (2.5, 3.0), (3.0, 3.5))]
    base = {g: scoring.highest_score(t, "P_additive")[0] for g, t in scored.groupby("complex_id")}
    method = scored.set_index("assembly").method
    for shift in (-1.0, -0.5, 0.0, 0.5, 1.0):
        t = scored.assign(x=-cm.additive_penalty(scored, calibration, offset_shift=shift))
        pick = {g: scoring.highest_score(v, "x")[0] for g, v in t.groupby("complex_id")}
        rows.append({"check": f"offset {shift:+.1f}", "value": calibration["offset"] + shift, "picks_em": sum(method[a] == quality.EM for a in pick.values() if a),
                     "selection_changed": sum(pick[g] != base[g] for g in pick)})
    return pd.DataFrame(rows)


def agreement(s):
    wide = s.pivot(index="complex_id", columns="strategy", values="selected")
    method = s.pivot(index="complex_id", columns="strategy", values="method")
    rows = [{"first": a, "second": b, "same_assembly": int((wide[a] == wide[b]).sum()), "same_method": int((method[a] == method[b]).sum()), "complexes": len(wide)}
            for i, a in enumerate(MAIN) for b in MAIN[i + 1:]]
    return pd.DataFrame(rows)


def paired_differences(s, seed, n=4000):
    """Difference from M_shared in the number of complexes with each outcome, with a bootstrap interval over complexes."""
    s, rng, rows = s.assign(xray_to_em=s.method_change == f"{quality.XRAY} > {quality.EM}"), np.random.default_rng(seed), []
    for outcome in ("xray_to_em", "switch_no_benefit"):
        wide = s.pivot(index="complex_id", columns="strategy", values=outcome).astype(int)
        for name in ("C2_q2_min", "N_grouped", "P_additive"):
            d = (wide[name] - wide.M_shared).to_numpy()
            low, high = np.quantile(d[rng.integers(0, len(d), (n, len(d)))].sum(axis=1), [.025, .975])
            rows.append({"outcome": outcome, "strategy": name, "minus_M_shared": int(d.sum()), "low": low, "high": high})
    return pd.DataFrame(rows)


def missing_effect(scored, s):
    """Complexes where an unscored candidate could change the choice."""
    top = lambda v: v.fillna(1.0)
    upper = pd.Series(quality.strict_harmonic(top(scored.shared_g), top(scored.shared_v), top(scored.shared_r)), index=scored.index) * scored.c_min
    upper = upper.where(scored.method.isin([quality.XRAY, quality.EM]))
    could = [cid for cid, g in scored.groupby("complex_id") if (upper[g.index][g.M_shared.isna()] > g.M_shared.max()).any() or g.M_shared.isna().all()]
    wide = s.pivot(index="complex_id", columns="strategy", values="selected")
    rows = [{"score": "M_shared", "complexes_with_unscored": int(scored[scored.M_shared.isna()].complex_id.nunique()), "could_change": len(could),
             "basis": "every missing part set to its best value"},
            {"score": "M_shared", "complexes_with_unscored": int(scored[scored.M_shared.isna()].complex_id.nunique()),
             "could_change": int((wide.M_shared != wide.M_imputed).sum()), "basis": "missing fit set to the typical value of its method"},
            {"score": "P_additive", "complexes_with_unscored": int(scored[scored.P_additive.isna()].complex_id.nunique()),
             "could_change": int((wide.P_additive != wide.P_imputed).sum()), "basis": "missing fit set to the typical value of its method"}]
    out = pd.DataFrame(rows)
    current = scored[scored.is_current]
    out["current_unscored"] = [int(current[k].isna().sum()) for k in out.score]
    return out


def case_studies(scored, s, chains, config, results):
    """Blinded table and key. New cases are drawn at random from categories defined by how the approaches differ."""
    main = s[s.strategy.isin(MAIN)]
    m = main.pivot(index="complex_id", columns="strategy", values="method")
    a = main.pivot(index="complex_id", columns="strategy", values="selected")
    flag = main.pivot(index="complex_id", columns="strategy", values="switch_no_benefit").astype(bool)
    imputed = s[s.strategy == "P_imputed"].set_index("complex_id").selected
    em, xray = m == quality.EM, m == quality.XRAY
    fresh = pd.Series(a.index.isin(s[s["set"] == "new"].complex_id), index=a.index)
    size = scored.groupby("complex_id").size()
    fresh &= size.reindex(a.index) <= 20
    categories = {
        "grouped_em_others_xray": (em.N_grouped & xray.P_additive & xray.M_shared, 4),
        "additive_and_shared_choose_different_methods": (((em.P_additive & xray.M_shared) | (xray.P_additive & em.M_shared)), 4),
        "shared_switch_without_listed_benefit": (flag.M_shared, 3),
        "coverage_first_and_shared_choose_different_methods": (((em.B_coverage_first & xray.M_shared) | (xray.B_coverage_first & em.M_shared)), 3),
        "em_replaced_by_xray": (em.A_current & (xray.P_additive | xray.M_shared), 2),
        "all_scores_agree_on_a_change": ((a.C2_q2_min == a.N_grouped) & (a.N_grouped == a.P_additive) & (a.P_additive == a.M_shared) & (a.M_shared != a.A_current), 2),
        "missing_fit_matters": (a.P_additive != imputed.reindex(a.index), 2),
        "current_kept_by_all": (a.nunique(axis=1) == 1, 2)}
    rng, chosen = np.random.default_rng(config["cross_method"]["seed"] + 1), []
    for name, (mask, n) in categories.items():
        pool = [i for i in a.index[mask & fresh] if i not in [c for c, _ in chosen]]
        chosen += [(i, name) for i in sorted(rng.choice(pool, size=min(n, len(pool)), replace=False).tolist())]
    earlier = pd.read_csv(results / "case_studies_key.csv").complex_id.unique()
    chosen += [(i, "earlier_case") for i in sorted(set(earlier) & set(s[s["set"] == "exploratory"].complex_id))]
    chosen = [chosen[i] for i in rng.permutation(len(chosen))]
    text = (chains.accession + ":" + chains.assembly_struct_asym_id + "=" + chains.coverage.map("{:.2f}".format)).groupby(chains.assembly).agg(
        lambda v: " ".join(v) if len(v) <= 12 else f"{len(v)} chains, lowest " + min(v, key=lambda x: float(x.rsplit("=", 1)[1])))
    tables, key = [], []
    for number, (cid, category) in enumerate(chosen, 1):
        t = scored[scored.complex_id == cid].assign(chain_coverage=lambda x: x.assembly.map(text))
        t["selected_by"] = t.assembly.map(main[main.complex_id == cid].groupby("selected").strategy.agg(" ".join)).fillna("")
        picked = t.index[t.selected_by != ""].tolist()
        others = [i for i in t.index if i not in picked]
        t = t.loc[rng.permutation(picked + rng.permutation(others)[:max(0, 8 - len(picked))].tolist())].reset_index(drop=True)
        t.insert(0, "candidate", [chr(65 + i) for i in range(len(t))])
        t.insert(0, "case", f"case_{number:02}")
        key.append(t[["case", "candidate", "assembly", "selected_by"]].assign(complex_id=cid, category=category))
        tables.append(t[["case", "candidate", "assembly", *BLINDED]].assign(acceptable="", best="", confidence="", comment=""))
    pd.concat(tables).round(3).to_csv(results / "cross_method_cases_blinded.csv", index=False)
    pd.concat(key).to_csv(results / "cross_method_cases_key.csv", index=False)
    return len(chosen)


def main():
    results = data.ROOT / "results"
    config, benchmark, chains, sample, calibration, scored = benchmark_scores()
    (results / "cross_method_calibration.json").write_text(json.dumps(calibration, indent=1) + "\n")
    s = select(scored, config).merge(benchmark[["complex_id", "set", "coverage_bin", "resolution_bin", "candidate_bin", "weight"]], on="complex_id")
    s["scoring_version"] = config["cross_method"]["scoring_version"]
    new = s[s["set"] == "new"]
    groups = [("new", new), ("exploratory", s[s["set"] == "exploratory"])]
    groups += [(f"resolution={k}", g) for k, g in new.groupby("resolution_bin")] + [(f"coverage={k}", g) for k, g in new.groupby("coverage_bin")]
    parts = [summarise(g, k) for k, g in groups]
    for label, method in (("xray", quality.XRAY), ("em", quality.EM)):
        one = scored[(scored.method == method) & scored.complex_id.isin(new.complex_id)].copy()
        one = one[one.groupby("complex_id").assembly.transform("size") >= 2]
        for _, g in one.groupby("complex_id"):
            one.loc[g.index, "is_current"] = g.assembly == scoring.existing_rule(g, False)
        parts.append(summarise(select(one, config), f"within_{label}"))
    summary = pd.concat(parts)
    summary.round(4).to_csv(results / "cross_method_summary.csv", index=False)
    w = new.assign(em=new.method == quality.EM)
    flags = ["changed", "em", "no_benefit", "switch_no_benefit"]
    pd.DataFrame({f: (w[f] * w.weight).groupby(w.strategy).sum() / w.groupby("strategy").weight.sum() for f in flags}).round(4).to_csv(
        results / "cross_method_weighted.csv")
    scored.round(6).to_csv(results / "cross_method_scored_candidates.csv", index=False)
    s.round(6).to_csv(results / "cross_method_selections.csv", index=False)
    same_resolution_preference(sample).round(4).to_csv(results / "cross_method_same_resolution.csv", index=False)
    pairs = matched_pairs(scored[scored.complex_id.isin(new.complex_id)], config["cross_method"]["matched_pair"])
    pairs.to_csv(results / "cross_method_matched_pairs.csv", index=False)
    entries = scored.drop_duplicates("entry_id")
    entries.assign(missing_fit=entries.missing_fit.replace("", "none")).groupby(["method", "missing_fit"]).size().rename("entries").to_csv(
        results / "cross_method_missing.csv")
    fit_only_preference(sample, calibration).round(4).to_csv(results / "cross_method_part_preference.csv", index=False)
    recent = scored[scored.complex_id.isin(new.complex_id)]
    offset_robustness(sample, recent, calibration, config).round(4).to_csv(results / "cross_method_offset.csv", index=False)
    paired_differences(new, config["cross_method"]["seed"]).to_csv(results / "cross_method_paired.csv", index=False)
    agreement(new).to_csv(results / "cross_method_agreement.csv", index=False)
    missing_effect(recent, new).to_csv(results / "cross_method_missing_effect.csv", index=False)
    print("cases", case_studies(scored, s, chains, config, results))
    print(summary[summary.group.isin(["new", "exploratory", "within_xray", "within_em"])].set_index(["group", "strategy"]).round(3).T.to_string())
    print(same_resolution_preference(sample).round(2).to_string())
    print(len(pairs), pairs.filter(regex="em_").select_dtypes(bool).mean().round(2).to_dict())


if __name__ == "__main__":
    main()
