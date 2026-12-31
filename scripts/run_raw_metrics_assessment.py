"""Assess the raw-metric score against the current choice, coverage-first, Q2 and simplified M. Needs no network access."""
import numpy as np
import pandas as pd
import run_final_assessment as fa

from representative_selection import data, final, quality, raw_metrics as rm, strategies
from representative_selection.quality import EM, XRAY

M, RAW, ADDITIVE = "M_rfree_fallback", "raw_ratio", "raw_additive"
MAIN = ["coverage_first", "Q2", M, RAW, ADDITIVE]
KEEP = ["changed", "picks_em", "xray_to_em", "em_to_xray", "coverage_better", "coverage_worse", "resolution_better", "resolution_worse", "geometry_better", "geometry_worse",
        "fit_better", "fit_worse", "no_gain", "only_worse", "worse_on_two", "resolution_worse_1A_no_coverage_gain", "mean_d_c_min"]


def load():
    config, results = data.load_config(), data.ROOT / "results"
    t = pd.read_parquet(results / "final_scored_candidates.parquet").drop(columns=["v", "v_rfree", "r", "M_strict", "M", "M_other_source", "Q2_other_source"])
    q = pd.read_parquet(data.ROOT / "data/final/quality_metrics.parquet")
    columns = ["entry_id", "rfree", "rfree_validated", "rfree_reported", "q_score", "q_emdb", "rsrz", "data_quality", "clash_abs", "rama_abs", "rota_abs", "rna_abs", "geometry_quality",
               "rfree_rel", "rsrz_rel", "rfree_rel_api", "rsrz_rel_api"]
    t = t.merge(q[columns], on="entry_id", how="left", validate="m:1")
    t = t.join(rm.fit_values(t))
    t["g_report"] = final.geometry(t.drop(columns=["g", "geometry_source"])).g_report
    info = pd.read_csv(results / "final_selections.csv", usecols=["complex_id", "group", "kind", "earlier"]).drop_duplicates("complex_id").set_index("complex_id")
    picks = pd.read_csv(results / "final_picks.csv").set_index("complex_id")[["current", "coverage_first", "Q2", M, "unreliable_rfree"]]
    return config, t, info, picks


def select(t, picks, score, best=None):
    """Winner of a score, with coverage-first for complexes that cannot be scored reliably if a best case is given."""
    won = rm.choose(t, score).reindex(picks.index)
    if best is None:
        return won.fillna(picks.current), pd.Series(False, index=picks.index)
    fall = rm.unreliable(t, score, best).reindex(picks.index)
    return won.where(~fall, picks.coverage_first), fall


def groups(d, info):
    d = d.join(info, on="complex_id")
    new = d[~d.earlier]
    yield from ((f"holdout/{g}", x) for g, x in new.groupby("group"))
    yield from ((f"holdout/mixed/{k}", x) for k, x in new[new.group == "mixed"].groupby("kind"))
    yield "development", d[d.earlier]
    yield "all/mixed", d[d.group == "mixed"]


def table(d, info, wanted=None):
    rows = [{"group": g, "strategy": s, **final.rates(v)} for g, x in groups(d, info) if wanted is None or g in wanted for s, v in x.groupby("strategy", sort=False)]
    return pd.DataFrame(rows)[["group", "strategy", "complexes", *KEEP]]


def equal_resolution(t, w, edges=(1.5, 2.0, 2.5, 3.0, 3.5, 4.0)):
    """Chance that a random cryo-EM entry is preferred to a random X-ray entry of the same resolution band, coverage ignored."""
    e = t.drop_duplicates("entry_id").assign(quality=lambda x: -rm.effective_resolution(x, w), fit=lambda x: -rm.fit_penalty(x.method, x.fit_value, w), M=lambda x: x.M_rfree / x.c_min.where(x.c_min > 0))
    e, rows = e.dropna(subset=["quality", "M"]), []
    for low, high in zip(edges[:-1], edges[1:]):
        near = e[(e.resolution > low) & (e.resolution <= high)]
        x, m = near[near.method == XRAY], near[near.method == EM]
        row = {"resolution": f"{low}-{high}", "n_xray": len(x), "n_em": len(m)}
        for k, label in (("quality", "raw_score"), ("fit", "raw_fit_only"), ("g", "geometry_only"), ("M", "M_simplified")):
            a = np.sort(x[k].to_numpy())
            row[label] = float((np.searchsorted(a, m[k], "left") + np.searchsorted(a, m[k], "right")).mean() / (2 * len(a)))
        rows.append(row)
    return pd.DataFrame(rows)


def sensitivity(t, picks, info, config):
    """Winners under other coefficients, and under other definitions of the fit term."""
    r = config["raw_metrics"]
    w, best = r["coefficients"], strategies.best_fit(config)
    base = select(t, picks, rm.ratio_score(t, w), rm.ratio_score(rm.best_case(t, best), w))[0]
    c = rm.calibration_sample()
    c = c[(c.resolution > 0) & (c.resolution <= r["calibration"]["max_resolution"])].dropna(subset=["fit_value"])
    slope = {m: np.polyfit(x.resolution, x.fit_value, 1)[0] for m, x in c.groupby("method")}
    trend = t.assign(fit_value=t.fit_value - t.method.map(slope) * (t.resolution - 3.0))
    cases = {"as frozen": (t, w)}
    for k in ("geometry", "rfree", "q_score"):
        cases |= {f"{k} x{f}": (t, w | {k: w[k] * f} | ({"em_offset": offset(c, w | {k: w[k] * f}, r)} if k != "geometry" else {})) for f in (0.5, 2)}
    cases |= {f"cryo-EM offset {s:+}": (t, w | {"em_offset": w["em_offset"] + s}) for s in (-1.5, -1, -0.5, 0.5, 1)}
    cases["published geometry weight (100/30)"] = (t, w | {"geometry": r["published_geometry"]})
    cases["resolution trend removed from fit"] = (trend, w)
    d_cal = c[c.method == XRAY].dropna(subset=["data_quality"])
    wd = float(c.resolution.std() / (d_cal.data_quality / 100).std())
    near = lambda x: x[x.resolution.between(*r["calibration"]["matched_resolution"])]
    od = wd * (1 - near(d_cal).data_quality / 100).median() - w["q_score"] * (1 - near(c[c.method == EM]).fit_value).median()
    fit_d = pd.Series(np.where(t.method == XRAY, wd * (1 - t.data_quality / 100), w["q_score"] * (1 - t.fit_value) + od), index=t.index)
    picked, scores = {}, {}
    for name, (x, k) in cases.items():
        scores[name] = rm.ratio_score(x, k)
        picked[name] = select(t, picks, scores[name], rm.ratio_score(rm.best_case(x, best), k))[0]
    no_fit = t.c_min / (t.resolution.where(t.resolution > 0) + w["geometry"] * (1 - t.g))
    picked["no fit term"] = select(t, picks, no_fit)[0]
    picked["data_quality instead of R-free"] = select(t, picks, t.c_min / (t.resolution.where(t.resolution > 0) + w["geometry"] * (1 - t.g) + fit_d))[0]
    p = pd.DataFrame(picked).assign(current=picks.current)
    s = table(final.describe_changes(p, t, config["final"]["material"], list(picked)), info, ("holdout/mixed", "holdout/xray_only", "holdout/em_only"))
    differs = {(f"holdout/{g}", n): int((p.loc[i, n] != base[i]).sum()) for g, i in info[~info.earlier].groupby("group").groups.items() for n in picked}
    s.insert(3, "different_from_frozen", [differs[(g, n)] for g, n in zip(s.group, s.strategy)])
    return s, {"data_quality_weight": wd, "data_quality_offset": od}


def offset(c, w, r):
    near = c[c.resolution.between(*r["calibration"]["matched_resolution"])]
    return w["rfree"] * near[near.method == XRAY].fit_value.median() - w["q_score"] * (1 - near[near.method == EM].fit_value.median())


def stability(t, info, w):
    """Change of score and winner when a measurement comes from the other official source (PDBe API against wwPDB file)."""
    x = t.method == XRAY
    api = t.fit_value.where(~(x & t.rfree.notna()), t.rfree)
    cases = {"R-free from PDBe API": t.assign(fit_value=api), "geometry from wwPDB file": t.assign(g=t.g_report), "both": t.assign(fit_value=api, g=t.g_report)}
    compare = [("raw score", k, rm.ratio_score(t, w), rm.ratio_score(v, w)) for k, v in cases.items()] + [("simplified M", "both", t.M_rfree, t.M_rfree_other_source)]
    first, rows = ~t.entry_id.duplicated(), []
    for score, changed, a, b in compare:
        ok = a.notna() & b.notna()
        ratio = np.exp(np.abs(np.log((b / a)[ok & first & (a > 0) & (b > 0)]))) - 1
        # Only assemblies that both sources can score are compared.
        one, two = rm.choose(t, a.where(ok)), rm.choose(t, b.where(ok))
        for g, i in info.loc[one.index].groupby("group").groups.items():
            rows.append({"score": score, "source_changed": changed, "group": g, "complexes": len(i), "winner_changes": int((one[i] != two[i]).sum()), "median_change": ratio.median(), "p90_change": ratio.quantile(.9)})
    h = lambda a, b: quality.strict_harmonic(a, b)
    e = t[first & x]
    measures = {"R-free (value x 100)": 100 * (e.rfree - e.rfree_validated), "R-free percentile": e.rfree_rel_api - e.rfree_rel, "RSRZ percentile": e.rsrz_rel_api - e.rsrz_rel,
                "harmonic mean of both percentiles": pd.Series(100 * h(e.rfree_rel_api / 100, e.rsrz_rel_api / 100) - 100 * h(e.rfree_rel / 100, e.rsrz_rel / 100), index=e.index)}
    m = pd.DataFrame([{"measure": k, "entries": int(v.notna().sum()), "median_abs_difference": v.abs().median(), "p90_abs_difference": v.abs().quantile(.9)} for k, v in measures.items()])
    return pd.DataFrame(rows), m


def poor_resolution(picks, t, info, names, limits=(4.5, 6, 10)):
    """Selections with resolution worse than a limit although the current representative is at 4 angstrom or better."""
    x, new = t.set_index("assembly").resolution, info[~info.earlier]
    rows = []
    for s in names:
        a, b = picks[s].map(x), picks.current.map(x)
        for g, i in new.groupby("group").groups.items():
            rows.append({"strategy": s, "group": g, "complexes": len(i), **{f"worse_than_{k}A": int(((a[i] > k) & (b[i] <= 4)).sum()) for k in limits}, "largest_loss": (a[i] - b[i]).max()})
    return pd.DataFrame(rows)


def paired(d, info, first, second, columns=("changed", "xray_to_em", "coverage_better", "coverage_worse", "resolution_worse", "no_gain", "only_worse"), draws=2000):
    """Difference in counts between two strategies on the holdout, with a bootstrap 95% interval over complexes."""
    def flags(name):
        x = d[d.strategy == name].set_index("complex_id")
        return pd.DataFrame({"changed": x.changed, "xray_to_em": x.changed & (x.current_method == XRAY) & (x.method == EM), "no_gain": x.no_gain, "only_worse": x.only_worse,
                             **{f"{k}_{n}": x.changed & (x[k] == v) for k in ("coverage", "resolution") for n, v in (("better", 1), ("worse", -1))}}).astype(int)
    diff, rng, rows = flags(first) - flags(second), np.random.default_rng(1), []
    for g, i in info[~info.earlier].groupby("group").groups.items():
        v = diff.loc[i, list(columns)].to_numpy()
        boot = np.array([v[rng.integers(0, len(v), len(v))].sum(axis=0) for _ in range(draws)])
        low, high = np.quantile(boot, [.025, .975], axis=0)
        rows += [{"group": g, "first": first, "second": second, "measure": c, "difference": int(v[:, k].sum()), "low": low[k], "high": high[k]} for k, c in enumerate(columns)]
    return pd.DataFrame(rows)


def availability(t):
    """Entries for which each measurement exists."""
    e, rows = t.drop_duplicates("entry_id"), []
    any_rfree = e.rfree_validated.fillna(e.rfree_reported)
    for m, columns in ((XRAY, {"data_quality": e.data_quality, "R-free, validated": e.rfree_validated, "R-free, validated or author-reported": any_rfree, "geometry_quality": e.geometry_quality}),
                       (EM, {"data_quality": e.data_quality, "Q-score, wwPDB file": e.q_score, "Q-score, file or EMDB": e.q_score.fillna(e.q_emdb), "geometry_quality": e.geometry_quality})):
        k = e.method == m
        rows += [{"method": m, "measurement": n, "entries": int(k.sum()), "available": int(v[k].notna().sum()), "missing": int(v[k].isna().sum())} for n, v in columns.items()]
    return pd.DataFrame(rows)


def main():
    config, t, info, picks = load()
    r, material = config["raw_metrics"], config["final"]["material"]
    w, best = r["coefficients"], strategies.best_fit(config)
    save = lambda x, name: x.round(6).to_csv(data.ROOT / f"results/raw_{name}.csv", index=False)
    full = rm.best_case(t, best)
    t["E"], t["raw_ratio"], t["raw_additive"] = rm.effective_resolution(t, w), rm.ratio_score(t, w), rm.additive_penalty(t, w)
    picks[RAW], picks["unreliable_raw"] = select(t, picks, t.raw_ratio, rm.ratio_score(full, w))
    picks[ADDITIVE], picks["unreliable_additive"] = select(t, picks, -t.raw_additive, -rm.additive_penalty(full, w))
    official = t.fit_source.isin(["validated", "validation_file"]) & (t.geometry_source == "pdbe")
    picks["raw_official_only"] = select(t, picks, t.raw_ratio.where(official))[0]
    picks["raw_official_fallback"], picks["unreliable_official"] = select(t, picks, t.raw_ratio.where(official), rm.ratio_score(rm.best_case(t.assign(fit_value=t.fit_value.where(official), g=t.g.where(official)), best), w))
    picks["raw_no_fallback"] = select(t, picks, t.raw_ratio)[0]
    policies = ["raw_official_only", "raw_official_fallback", "raw_no_fallback"]
    d = final.describe_changes(picks, t, material, MAIN + policies)
    s = table(d, info)
    save(s[s.strategy.isin(MAIN)], "summary")
    p = s[s.strategy.isin([*policies, RAW]) & s.group.isin(["holdout/mixed", "holdout/xray_only", "holdout/em_only"])]
    save(p, "missing_policies")
    names = {"raw_official_fallback": "unreliable_official", RAW: "unreliable_raw", M: "unreliable_rfree"}
    save(pd.DataFrame({k: picks[v] for k, v in names.items()}).join(info).groupby(["group", "earlier"])[list(names)].sum().reset_index(), "fallback_counts")
    fa.COLUMN |= {RAW: "raw_ratio"}
    fa.UNRELIABLE |= {RAW: "unreliable_raw"}
    h = pd.concat([fa.head_to_head(picks, t, info, material, RAW, other) for other in (M, "Q2")])
    save(h, "head_to_head")
    save(fa.head_summary(h[~h.earlier], info[~info.earlier]), "head_to_head_summary")
    save(fa.neutral_checks(d[d.strategy.isin(MAIN) & ~d.complex_id.map(info.earlier)], t, info, material), "neutral_checks")
    lookup = {g: x for g, x in t[["complex_id", "assembly", "c_min", "resolution", "g", "method", "rfree_validated", "rfree_reported", "q_score"]].groupby("complex_id")}
    dom = pd.DataFrame({k: pd.Series([final.dominated(lookup[c], a, material) for c, a in picks[k].items()], index=picks.index).notna() for k in ("current", *MAIN)})
    save(dom[~info.earlier.reindex(dom.index)].join(info.group).groupby("group").sum().reset_index(), "dominated")
    save(equal_resolution(t, w), "same_resolution")
    sens, extra = sensitivity(t, picks, info, config)
    save(sens, "sensitivity")
    stable, measures = stability(t, info, w)
    save(stable, "stability")
    save(measures, "xray_measure_stability")
    save(availability(t), "availability")
    save(poor_resolution(picks, t, info, ["current", *MAIN]), "poor_resolution")
    save(pd.concat([paired(d, info, RAW, other) for other in (M, "Q2")]), "paired")
    rows, x = [], t.set_index("assembly")
    for name, column, flag in ((RAW, "raw_ratio", "unreliable_raw"), (M, "M_rfree", "unreliable_rfree")):
        for m in config["final"]["improvement_margins"]:
            q, free = picks[["current", name]].copy(), ~picks[flag]
            q.loc[free, name] = final.with_margin(q.loc[free, name], q.loc[free, "current"], x[column], m)
            rows.append(table(final.describe_changes(q, t, material, [name]), info, ("holdout/mixed", "holdout/xray_only", "holdout/em_only")).assign(margin=m))
    save(pd.concat(rows), "margins")
    save(picks.reset_index(), "picks")
    save(d[d.strategy.isin([RAW, ADDITIVE])].join(info, on="complex_id"), "selections")
    keep = ["group", "complex_id", "assembly", "entry_id", "method", "resolution", "deposited", "is_current", "c_min", "g", "geometry_source", "fit_value", "fit_source", "E", "raw_ratio", "raw_additive", "M_rfree", "Q2"]
    t[keep].to_parquet(data.ROOT / "results/raw_scored_candidates.parquet", index=False, compression="zstd")
    print(extra)
    print(s[s.strategy.isin(MAIN) & s.group.isin(["holdout/mixed", "holdout/xray_only", "holdout/em_only"])].set_index(["group", "strategy"]).T.round(3).to_string())


if __name__ == "__main__":
    main()
