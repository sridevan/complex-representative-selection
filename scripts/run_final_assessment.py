"""Final assessment of M and Q2 under alternative missing-data policies. Needs no network access."""
import numpy as np
import pandas as pd

from representative_selection import data, final, quality, scoring

ORIGINAL, SIMPLE = "M_partial_fallback", "M_rfree_fallback"
COLUMN = {ORIGINAL: "M", SIMPLE: "M_rfree", "Q2": "Q2"}
UNRELIABLE = {ORIGINAL: "unreliable_partial", SIMPLE: "unreliable_rfree"}


def load():
    config = data.load_config()
    f, folder = config["final"], data.ROOT / "data/final"
    t = data.load_candidates(folder)
    ref, q_ref = final.references(t, f["similar_resolution"])
    archive = data.archive_resolution()
    t = final.add_scores(t, ref, archive, q_ref)
    t["Q2"] = quality.quality_with_resolution(t, archive).to_numpy() * t.c_min
    t["reason"] = final.missing_reason(t)
    # The same scores from the other available percentile source, as a measure of how reproducible a score is.
    other = t.drop(columns=["g", "g_report", "geometry_source", "v", "v_complete", "evidence", "rfree_recovered_pct", "v_rfree", "r"])
    other["rfree_rel"], other["rsrz_rel"] = other.rfree_rel_api.fillna(other.rfree_rel), other.rsrz_rel_api.fillna(other.rsrz_rel)
    other["geometry_quality"] = 100 * t.g_report
    again = final.add_scores(other[[x for x in other if not x.startswith(("M", "m_upper"))]], ref, archive, q_ref)
    t["M_other_source"], t["M_rfree_other_source"] = again.M, again.M_rfree
    report = t.assign(clashscore_pct=t.clash_abs, rama_outliers_pct=t.rama_abs, rota_outliers_pct=t.rota_abs)
    t["Q2_other_source"] = quality.quality_with_resolution(report, archive).to_numpy() * t.c_min
    return config, t, ref, q_ref


def recovery_check(t, ref, q_ref):
    """Percentiles from our reference against the wwPDB percentiles, where both exist, for validated and author-reported values."""
    e = t.drop_duplicates("entry_id")
    em = e[(e.method == quality.EM) & e.q_rel.notna()]
    e = e[(e.method == quality.XRAY) & e.rfree_rel.notna() & e.rfree_reported.notna()]
    e = e.sample(min(4000, len(e)), random_state=1)
    out = pd.DataFrame({"entry_id": e.entry_id, "deposited": e.deposited, "wwpdb": e.rfree_rel,
                        "from_validated": [ref.percentile(d, r, True) for d, r in zip(e.resolution, e.rfree_validated)],
                        "from_reported": [ref.percentile(d, r) for d, r in zip(e.resolution, e.rfree_reported)]})
    rows = []
    for name, g in (("all", out), ("deposited before 2008", out[out.deposited < 2008])):
        for k in ("from_validated", "from_reported"):
            d = (g[k] - g.wwpdb).dropna()
            rows.append({"entries": name, "source": k, "n": len(d), "median_difference": d.median(), "median_abs_difference": d.abs().median(),
                         "within_10_points": (d.abs() <= 10).mean(), "correlation": g[k].corr(g.wwpdb)})
    own = pd.Series([q_ref.percentile(d, q, True) for d, q in zip(em.resolution, em.q_score)], index=em.index)
    d = (own - em.q_rel).dropna()
    rows.append({"entries": "cryo-EM", "source": "from_q_score", "n": len(d), "median_difference": d.median(), "median_abs_difference": d.abs().median(),
                 "within_10_points": (d.abs() <= 10).mean(), "correlation": own.corr(em.q_rel)})
    return pd.DataFrame(rows)


def missing_tables(t):
    e = t.drop_duplicates("entry_id")
    e = e[e.method.isin([quality.XRAY, quality.EM])]
    reason = e[e.reason != ""].groupby(["method", "reason"]).agg(entries=("entry_id", "size"), median_year=("deposited", "median"),
        reported_rfree=("rfree_reported", lambda x: int(x.notna().sum())), scored_after_recovery=("v", lambda x: int(x.notna().sum())))
    totals = e.method.value_counts()
    reason["share_of_method"] = reason.entries / reason.index.get_level_values(0).map(totals)
    x = e[e.method == quality.XRAY]
    period = pd.cut(x.deposited, [0, 1994, 1999, 2004, 2009, 2014, 2030], labels=["to 1994", "1995-1999", "2000-2004", "2005-2009", "2010-2014", "2015 on"])
    year = x.groupby(period, observed=False).agg(entries=("entry_id", "size"), incomplete=("v_complete", lambda v: v.isna().mean()), unscored_after_recovery=("v", lambda v: v.isna().mean()))
    evidence = e.groupby(["method", "evidence"]).size().rename("entries")
    return reason.reset_index(), year.reset_index(), evidence.reset_index()


def groups(d, info):
    d = d.join(info, on="complex_id")
    yield from ((g, x) for g, x in d.groupby("group"))
    m = d[d.group == "mixed"]
    yield from ((f"mixed/{k}", x) for k, x in m.groupby("kind"))
    yield "mixed/earlier_benchmark", m[m.earlier]
    yield "mixed/not_used_before", m[~m.earlier]


def head_to_head(picks, t, info, material, first, second="Q2"):
    """Two strategies where they select different assemblies. +1 means the first is materially better."""
    ratio = lambda a, b: (a.to_numpy() / b.replace(0, np.nan).to_numpy())
    x, p = t.set_index("assembly"), picks[picks[first] != picks[second]]
    m, q, one, two = x.loc[p[first]], x.loc[p[second]], COLUMN[first], COLUMN[second]
    d = final.compare(m, q, material)
    fallback = p[UNRELIABLE[first]] | (p[UNRELIABLE[second]] if second in UNRELIABLE else False)
    out = pd.DataFrame({"first": first, "second": second, "complex_id": p.index, "first_pick": p[first].to_numpy(), "second_pick": p[second].to_numpy(),
                        "first_method": m.method.to_numpy(), "second_method": q.method.to_numpy(), "used_fallback": fallback.to_numpy(), **{k: d[k].to_numpy() for k in d},
                        "d_c_min": m.c_min.to_numpy() - q.c_min.to_numpy(), "d_resolution": m.resolution.to_numpy() - q.resolution.to_numpy(),
                        "first_only_better": ((d > 0).any(axis=1) & ~(d < 0).any(axis=1)).to_numpy(), "second_only_better": ((d < 0).any(axis=1) & ~(d > 0).any(axis=1)).to_numpy(),
                        "first_ratio": ratio(m[one], q[one]), "second_ratio": ratio(q[two], m[two])})
    return out.join(info, on="complex_id")


def head_summary(h, info):
    rows, totals = [], info.group.value_counts()
    for (a, b, g), x in h.groupby(["first", "second", "group"]):
        em, xray = quality.EM, quality.XRAY
        rows.append({"first": a, "second": b, "group": g, "complexes": int(totals[g]), "different_assembly": len(x), "first_em_second_xray": int(((x.first_method == em) & (x.second_method == xray)).sum()),
                     "first_xray_second_em": int(((x.first_method == xray) & (x.second_method == em)).sum()),
                     **{f"{k}_{w}": int((x[k] == v).sum()) for k in ("coverage", "resolution", "geometry", "fit") for w, v in (("first", 1), ("second", -1))},
                     "first_only_better": int(x.first_only_better.sum()), "second_only_better": int(x.second_only_better.sum()), "used_fallback": int(x.used_fallback.sum())})
    return pd.DataFrame(rows)


def same_resolution(t, edges=(1.5, 2.0, 2.5, 3.0, 3.5, 4.0)):
    """Chance that a random cryo-EM entry has a higher quality than a random X-ray entry of the same resolution band, coverage ignored."""
    e = t.drop_duplicates("entry_id").copy()
    for k in ("M", "M_rfree", "Q2"):
        e[k] = e[k] / e.c_min
    e, rows = e[e.c_min > 0].dropna(subset=["M", "M_rfree", "Q2", "g"]), []
    for low, high in zip(edges[:-1], edges[1:]):
        near = e[(e.resolution > low) & (e.resolution <= high)]
        x, m = near[near.method == quality.XRAY], near[near.method == quality.EM]
        row = {"resolution": f"{low}-{high}", "n_xray": len(x), "n_em": len(m)}
        for k, label in (("M", "M"), ("M_rfree", "M_rfree"), ("Q2", "Q2"), ("v", "fit in M"), ("v_rfree", "fit in M_rfree"), ("g", "geometry")):
            a = np.sort(x[k].to_numpy())
            row[label] = float((np.searchsorted(a, m[k], "left") + np.searchsorted(a, m[k], "right")).mean() / (2 * len(a)))
        rows.append(row)
    return pd.DataFrame(rows)


def margins(picks, t, info, config):
    x, rows = t.set_index("assembly"), []
    for name, column in COLUMN.items():
        for m in config["improvement_margins"]:
            p = picks[["current", name]].copy()
            free = ~picks[UNRELIABLE[name]] if name in UNRELIABLE else pd.Series(True, index=p.index)
            p.loc[free, name] = final.with_margin(p.loc[free, name], p.loc[free, "current"], x[column], m)
            d = final.describe_changes(p, t, config["material"], [name])
            for g, v in d[d.strategy == name].join(info, on="complex_id").groupby("group"):
                r = final.rates(v)
                rows.append({"strategy": name, "margin": m, "group": g, **{k: r[k] for k in ("complexes", "changed", "coverage_better", "coverage_worse", "resolution_better", "resolution_worse",
                             "xray_to_em", "no_gain", "method_switch_no_gain", "only_worse")}})
    return pd.DataFrame(rows)


def winner(t, column):
    x = t.dropna(subset=[column]).assign(rounded=lambda v: v[column].round(6))
    return x.sort_values(["rounded", "resolution", "assembly"], ascending=[False, True, True]).drop_duplicates("complex_id").set_index("complex_id").assembly


def neutral_checks(d, t, info, material):
    """Automated checks repeated with other definitions of fit, because a score does well on a measure that it contains."""
    rsrz = t.set_index("assembly").rsrz
    rows = []
    for s, x in d[d.changed].join(info.group, on="complex_id").groupby("strategy", sort=False):
        same = (x.method == quality.XRAY) & (x.current_method == quality.XRAY)
        local = pd.Series(rsrz.reindex(x.current).to_numpy() - rsrz.reindex(x.selected).to_numpy(), index=x.index).where(same)
        for label, columns in (("without fit", ["coverage", "resolution", "geometry"]), ("RSRZ as X-ray fit", ["coverage", "resolution", "geometry", "local"])):
            v = x.assign(local=np.select([local.isna(), local >= material["rsrz"], local <= -material["rsrz"]], [np.nan, 1, -1], 0))[columns]
            only = ~(v > 0).any(axis=1) & (v < 0).any(axis=1)
            rows += [{"check": label, "strategy": s, "group": g, "changed": int(len(o)), "only_worse": int(o.sum())} for g, o in only.groupby(x.group)]
        rows += [{"check": "RSRZ better / worse", "strategy": s, "group": g, "changed": int((l >= material["rsrz"]).sum()), "only_worse": int((l <= -material["rsrz"]).sum())} for g, l in local.groupby(x.group)]
    return pd.DataFrame(rows)


def reproducibility(t, info):
    """Score change when percentiles come from the other source, and how often the winner changes with it."""
    rows = []
    e = t.drop_duplicates("entry_id")
    for name in ("M", "M_rfree", "Q2"):
        ratio = (e[f"{name}_other_source"] / e[name]).replace([np.inf, -np.inf], np.nan).dropna()
        spread = np.exp(np.abs(np.log(ratio[ratio > 0])))-1
        winners = [winner(t, name), winner(t, f"{name}_other_source")]
        differs = (winners[0] != winners[1].reindex(winners[0].index)).groupby(info.group.reindex(winners[0].index)).agg(["size", "sum"])
        rows += [{"score": name, "group": g, "median_change": spread.median(), "p90_change": spread.quantile(.9), "p95_change": spread.quantile(.95),
                  "complexes": int(r["size"]), "winner_changes": int(r["sum"])} for g, r in differs.iterrows()]
    return pd.DataFrame(rows)


def close_calls(t, limits=(0.05, 0.10, 0.20)):
    rows = []
    for name in ("M", "M_rfree", "Q2"):
        for g, x in t.groupby("group"):
            best = x.dropna(subset=[name]).groupby(["complex_id", "entry_id"])[name].max().sort_values(ascending=False).groupby("complex_id")
            top, second = best.nth(0).droplevel("entry_id"), best.nth(1).droplevel("entry_id")
            gap = (1 - second / top.reindex(second.index)).dropna()
            rows.append({"score": name, "group": g, "complexes_with_two_entries": len(gap), **{f"runner_up_within_{int(100 * k)}pct": float((gap <= k).mean()) for k in limits}})
    return pd.DataFrame(rows)


def low_coverage(d, t, limit):
    top = t.groupby("complex_id").c_min.max()
    d = d[d.strategy.isin([*COLUMN, "coverage_first"])].assign(best=lambda x: x.complex_id.map(top))
    d["bin"] = pd.cut(d.best, [-1, limit, 0.2, 0.5, 1.01], labels=[f"below {limit:.0%}", "5-20%", "20-50%", "50% or more"], right=False)
    return d.groupby(["strategy", "bin"], observed=False).agg(complexes=("changed", "size"), changed=("changed", "mean"), no_gain=("no_gain", "mean"), only_worse=("only_worse", "mean"),
        resolution_worse=("resolution", lambda x: (x == -1).mean()), median_coverage_change=("d_c_min", "median")).reset_index()


def shortlist(t, picks, d, h, info, config):
    """Cases for later manual assessment: a blinded table and a key. Drawn at random within categories defined by the numbers."""
    x = t.set_index("assembly")
    size, chains = t.groupby("complex_id").size(), t.groupby("complex_id").n_core_chains.first()
    top = t.groupby("complex_id").c_min.max()
    easy = set(size.index[(size <= 60) & (chains <= 24) & (top >= config["low_coverage"])])
    r = d[d.strategy == SIMPLE].set_index("complex_id")
    q = d[d.strategy == "Q2"].set_index("complex_id")
    hh = h[(h["first"] == SIMPLE) & (h["second"] == "Q2") & ~h.used_fallback].set_index("complex_id")
    best = t[t.M_rfree.notna()].groupby(["complex_id", "method"]).M_rfree.max().unstack()
    ratio = (best[quality.EM] / best[quality.XRAY]).dropna()
    categories = {
        "M_and_Q2_choose_different_methods": (hh.index[(hh.first_method != hh.second_method) & (hh[["first_ratio", "second_ratio"]].min(axis=1) >= 1.15)], 5),
        "M_and_Q2_differ_within_one_method": (hh.index[(hh.first_method == hh.second_method) & (hh[["first_ratio", "second_ratio"]].min(axis=1) >= 1.10)], 3),
        "coverage_against_resolution": (r.index[(r.d_c_min >= 0.15) & (r.d_resolution >= 0.7) & (r.current_evidence != "none")], 4),
        "xray_and_em_nearly_equal": (ratio.index[(ratio >= 0.95) & (ratio <= 1.05)], 4),
        "missing_data_decides": (picks.index[(picks.M_exclude != picks[SIMPLE]) & picks.current.map(x.evidence).ne("complete")], 4),
        "questionable_by_automated_checks": (r.index[r.only_worse].union(q.index[q.only_worse]), 4)}
    rng, chosen = np.random.default_rng(config["seed"]), []
    for name, (pool, n) in categories.items():
        pool = sorted((set(pool) & easy) - {c for c, _ in chosen})
        chosen += [(i, name) for i in sorted(rng.choice(pool, size=min(n, len(pool)), replace=False))]
    chosen = [chosen[i] for i in rng.permutation(len(chosen))]
    columns = ["method", "resolution", "deposited", "has_bound", "c_min", "clashscore", "rama_outliers", "rota_outliers", "rfree_validated", "rfree_reported", "rsrz", "q_score", "evidence"]
    blind, key = [], []
    for number, (cid, category) in enumerate(chosen, 1):
        p = picks.loc[cid]
        roles = {}
        for role in ("current", "coverage_first", "Q2", "M_exclude", ORIGINAL, SIMPLE):
            roles.setdefault(p[role], []).append(role)
        g = t[(t.complex_id == cid)]
        for m, name in ((quality.XRAY, "best_xray"), (quality.EM, "best_em")):
            pick = scoring.highest_score(g[g.method == m], "M_rfree")[0]
            if pick:
                roles.setdefault(pick, []).append(name)
        for a in rng.permutation(sorted(roles)):
            letter = chr(65 + sum(b["case"] == f"case_{number:02}" for b in blind))
            row = {"case": f"case_{number:02}", "candidate": letter, "complex_id": cid, "assembly": a}
            blind.append({**row, "name": x.at[a, "name"], **{k: x.at[a, k] for k in columns}, "acceptable": "", "best": "", "confidence": "", "comment": ""})
            key.append({**row, "category": category, "selected_by": " ".join(roles[a]), "M_rfree": x.at[a, "M_rfree"], "M": x.at[a, "M"], "Q2": x.at[a, "Q2"]})
    return pd.DataFrame(blind), pd.DataFrame(key)


def main():
    config, t, ref, q_ref = load()
    f, th, results = config["final"], config["thresholds"], data.ROOT / "results"
    save = lambda x, name: x.round(6).to_csv(results / f"final_{name}.csv", index=False)
    earlier = set(pd.read_csv(data.ROOT / "data/cross_method/benchmark_complexes.csv").complex_id) | set(pd.read_csv(data.ROOT / "data/benchmark/benchmark_complexes.csv").complex_id)
    info = t.groupby("complex_id")[["group", "kind"]].first()
    info["earlier"] = info.index.isin(earlier)
    save(recovery_check(t, ref, q_ref), "recovery_check")
    for table, name in zip(missing_tables(t), ("missing_reasons", "missing_by_period", "evidence")):
        save(table, name)
    picks = final.policies(t, th["coverage_first_tiers"], th["em_margin"])
    d = final.describe_changes(picks, t, f["material"])
    summary = pd.DataFrame([{"group": g, "strategy": s, **final.rates(v)} for g, x in groups(d, info) for s, v in x.groupby("strategy", sort=False)])
    lookup = {g: x[["complex_id", "assembly", "c_min", "resolution", "g", "method", "rfree_validated", "rfree_reported", "q_score"]] for g, x in t.groupby("complex_id")}
    dom = {s: [final.dominated(lookup[c], a, f["material"]) for c, a in picks[s].items()] for s in ["current", *final.STRATEGIES]}
    better = pd.DataFrame({s: pd.Series(v, index=picks.index).notna() for s, v in dom.items()}).join(info.group)
    save(better.groupby("group").sum().reset_index(), "dominated")
    save(neutral_checks(d, t, info, f["material"]), "neutral_checks")
    nofit = {g: x.assign(rfree_validated=0.0, q_score=0.0) for g, x in lookup.items()}
    plain = {s: pd.Series([final.dominated(nofit[c], a, f["material"]) for c, a in picks[s].items()], index=picks.index).notna() for s in ("current", *COLUMN)}
    save(pd.DataFrame(plain).join(info.group).groupby("group").sum().reset_index(), "dominated_without_fit")
    save(summary, "policy_summary")
    save(d.join(info, on="complex_id"), "selections")
    save(picks.reset_index(), "picks")
    unreliable = picks[["unreliable_strict", "unreliable_partial", "unreliable_rfree"]].join(info)
    save(unreliable.groupby("group")[["unreliable_strict", "unreliable_partial", "unreliable_rfree"]].sum().reset_index(), "unreliable_counts")
    save(t[t.complex_id.isin(picks.index[picks.unreliable_rfree]) & t.M_rfree.isna()][["group", "complex_id", "assembly", "method", "resolution", "deposited", "c_min", "evidence", "reason", "is_current"]], "unscored_candidates")
    h = pd.concat([head_to_head(picks, t, info, f["material"], a, b) for a, b in ((ORIGINAL, "Q2"), (SIMPLE, "Q2"), (SIMPLE, ORIGINAL))])
    save(h, "head_to_head")
    save(head_summary(h, info), "head_to_head_summary")
    save(margins(picks, t, info, f), "margins")
    save(reproducibility(t, info), "reproducibility")
    save(close_calls(t), "close_calls")
    save(same_resolution(t), "same_resolution")
    save(low_coverage(d, t, f["low_coverage"]), "low_coverage")
    blind, key = shortlist(t, picks, d, h, info, f)
    save(blind, "shortlist_blinded")
    save(key, "shortlist_key")
    keep = ["group", "complex_id", "assembly", "entry_id", "method", "resolution", "deposited", "is_current", "c_min", "g", "geometry_source", "v", "evidence", "reason", "r",
            "v_rfree", "M_strict", "M", "M_rfree", "Q2", "M_other_source", "M_rfree_other_source", "Q2_other_source"]
    t[keep].to_parquet(results / "final_scored_candidates.parquet", index=False, compression="zstd")
    print(summary[summary.group.isin(["mixed", "xray_only", "em_only"])].set_index(["group", "strategy"]).T.round(3).to_string())


if __name__ == "__main__":
    main()
