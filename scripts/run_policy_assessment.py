"""Assess the complete selection policy: score, resolution safeguard, missing-data fallback and replacement rule. Needs no network access."""
import numpy as np
import pandas as pd
import run_final_assessment as fa
import run_raw_metrics_assessment as ra

from representative_selection import data, final, policy, quality, raw_metrics as rm, score8, scoring, strategies
from representative_selection.quality import EM, XRAY

M = strategies.M
NAMED = ["PDB-CPX-149635", "PDB-CPX-142706", "PDB-CPX-226212"]
RULES = {  # score, safeguard, fallback, margin
    "S": (False, False, False), "S+fallback": (False, True, False), "S+safeguard": (True, False, False), "S+safeguard+fallback": (True, True, False),
    "S+margin": (False, False, True), "S+safeguard+fallback+margin": (True, True, True)}
FULL, POLICY = "S+safeguard+fallback", "S+safeguard+fallback+margin"
SHOWN = ["coverage_first", M, "M_simplified+margin", *RULES]


def load():
    """Both sets in one table: the complexes examined before, and the untouched test set."""
    config, _, ref, q_ref = fa.load()
    _, t, info, picks = ra.load()
    bound = pd.read_parquet(data.ROOT / "data/final/candidates.parquet", columns=["complex_id", "assembly", "has_bound", "name", "n_core_chains"])
    t = t.merge(bound, on=["complex_id", "assembly"], validate="1:1")
    folder = data.ROOT / "data/safeguard_test"
    c = data.load_candidates(folder)
    archive = data.archive_resolution()
    c = final.add_scores(c, ref, archive, q_ref).drop(columns=["M", "M_strict"])
    c["Q2"] = quality.quality_with_resolution(c, archive).to_numpy() * c.c_min
    c = c.join(rm.fit_values(c))
    th = config["thresholds"]
    rows = {}
    for cid, g in c.groupby("complex_id"):
        first = scoring.coverage_first(g, th["coverage_first_tiers"], False, th["em_margin"])[0]
        bad = final.unreliable(g, "M_rfree", "m_upper_rfree")
        rows[cid] = {"current": g.assembly[g.is_current].iloc[0], "coverage_first": first, M: first if bad else scoring.highest_score(g, "M_rfree")[0], "M_fallback": bad}
    new = pd.DataFrame.from_dict(rows, orient="index").rename_axis("complex_id")
    picks = picks.rename(columns={"M_rfree_fallback": M, "unreliable_rfree": "M_fallback"})[["current", "coverage_first", M, "M_fallback"]]
    info = pd.concat([info[["group", "kind"]], c.groupby("complex_id")[["group", "kind"]].first()])
    columns = [k for k in t if k in c]
    return config, pd.concat([t[columns], c[columns]], ignore_index=True), info, pd.concat([picks, new])


def run_rules(t, config, s, ok, current=None):
    """Selection of every rule combination, and whether coverage-first decided."""
    r, th = config["raw_metrics"], config["thresholds"]
    best = strategies.best_fit(config)
    base = {(guard, fall): policy.select(t, r["coefficients"], best, th["coverage_first_tiers"], th["em_margin"], ok if guard else None, fall) for guard in (False, True) for fall in (False, True)}
    out, used = {}, {}
    for name, (guard, fall, margin) in RULES.items():
        p = base[(guard, fall)]
        out[name] = policy.keep_current(p.selected, t, s, config["safeguards"]["replacement_margin"], ok if guard else None, p.used_fallback) if margin else p.selected
        used[name] = p.used_fallback
    return pd.DataFrame(out), pd.DataFrame(used)


def sets(d, info):
    d = d.join(info, on="complex_id")
    yield from (d.groupby("group"))
    yield from ((f"mixed/{k}", x) for k, x in d[d.group == "mixed"].groupby("kind"))


def safeguards(t, config, x, info, s):
    """Every rule and limit against the unprotected score with fallback."""
    g, r, th = config["safeguards"], config["raw_metrics"], config["thresholds"]
    best = strategies.best_fit(config)
    pick = lambda ok: policy.select(t, r["coefficients"], best, th["coverage_first_tiers"], th["em_margin"], ok)
    base, rows, cases = pick(None), [], []
    for rule, limit in [("none", None)] + [(k, v) for k in ("absolute", "conditional", "relative") for v in g[k]]:
        ok = policy.eligible(t, rule, limit, g["good"])
        p = pick(ok)
        a, b = x.loc[p.selected].reset_index(), x.loc[base.selected].reset_index()
        e = final.extremes(p.selected, x, t).reset_index(drop=True)
        d = pd.DataFrame({"complex_id": p.index, "rule": rule, "limit": limit, "changed": (a.assembly != b.assembly), "without": b.assembly, "with": a.assembly, "method_without": b.method, "method_with": a.method,
                          "resolution_without": b.resolution, "resolution_with": a.resolution, "c_min_without": b.c_min, "c_min_with": a.c_min, "fallback": p.used_fallback.to_numpy(), "fallback_without": base.used_fallback.to_numpy()})
        # Complexes in which the rule would exclude every candidate with a resolution, so that all stay eligible.
        limit_of = {"none": np.inf, "absolute": limit}.get(rule)
        none_left = (t.groupby("complex_id").resolution.min().reindex(p.index) > limit_of).to_numpy() if rule == "absolute" else np.zeros(len(p), bool)
        d = pd.concat([d, e], axis=1).assign(group=info.group.reindex(p.index).to_numpy(), none_left=none_left)
        lost, gain = d.c_min_without - d.c_min_with, d.resolution_without - d.resolution_with
        for name, i in (("examined", d.group != "safeguard_test"), ("untouched", d.group == "safeguard_test")):
            v, ch = d[i], d[i & d.changed]
            rows.append({"set": name, "rule": rule, "limit": limit, "complexes": len(v), "selections_affected": len(ch), **{k: int(v[k].sum()) for k in e if k.startswith("worse")}, "coverage_lost_5": int((lost[ch.index] >= .05).sum()),
                         "coverage_lost_20": int((lost[ch.index] >= g["large_coverage_gain"]).sum()), "coverage_lost_50": int((lost[ch.index] >= .5).sum()), "ends_below_10pct": int((ch.c_min_with < .1).sum()), "em_to_xray": int(((ch.method_without == EM) & (ch.method_with == XRAY)).sum()),
                         "xray_to_em": int(((ch.method_without == XRAY) & (ch.method_with == EM)).sum()), "median_resolution_gain": gain[ch.index].median(), "small_gain_large_loss": int(((gain[ch.index] < 1.5) & (lost[ch.index] >= .2)).sum()),
                         "no_candidate_within_limit": int(v.none_left.sum()), "coverage_first_decides": int(v.fallback.sum())})
        if d.changed.any():
            cases.append(d[d.changed])
    return pd.DataFrame(rows), pd.concat(cases, ignore_index=True)


def compare_score8(t, x, s, info):
    """One-factor changes of a typical structure, real examples, and candidates that differ in coverage only."""
    base = {"X-ray": dict(method=XRAY, resolution=2.0, geometry_quality=60.0, data_quality=45.0, fit_value=0.23, c_min=0.6), "cryo-EM": dict(method=EM, resolution=3.0, geometry_quality=60.0, data_quality=np.nan, fit_value=0.5, c_min=0.6)}
    grid = {"c_min": [0.2, 0.4, 0.6, 0.8, 1.0], "resolution": [1.5, 2.0, 2.5, 3.0, 3.5, 4.0], "geometry_quality": [20.0, 40.0, 60.0, 80.0]}
    fits = {"X-ray": [0.18, 0.23, 0.28, 0.33], "cryo-EM": [0.3, 0.4, 0.5, 0.6]}
    rows = [{"structure": n, "changed": k, "value": v, **b, k: v} for n, b in base.items() for k, vs in (grid | {"fit_value": fits[n]}).items() for v in vs]
    g = pd.DataFrame(rows)
    g["S"] = rm.ratio_score(g.assign(g=g.geometry_quality / 100), WEIGHTS)
    g["score8_adaptation"] = score8.assembly_adaptation(g)
    t = t.assign(S=s, score8_quality=score8.quality_term(t.geometry_quality, t.data_quality, t.resolution), score8_adaptation=score8.assembly_adaptation(t))
    both = t[t.S.notna()]
    e = both.drop_duplicates("entry_id")
    negative = pd.DataFrame([{"method": m, "divisor": k, "entries": len(v), "negative": int((score8.quality_term(v.geometry_quality, v.data_quality, v.resolution, k) < 0).sum())} for m, v in e.groupby("method") for k in (5, 2)])
    # Assemblies of one entry share every quality value, so coverage alone should decide between them.
    pairs = both.groupby(["complex_id", "entry_id"]).filter(lambda v: v.c_min.max() - v.c_min.min() >= .05)
    out = []
    for (cid, entry), v in pairs.groupby(["complex_id", "entry_id"]):
        a, b = v.loc[v.S.idxmax()], v.loc[v.score8_adaptation.idxmax()]
        out.append({"complex_id": cid, "entry_id": entry, "method": a.method, "resolution": a.resolution, "score8_quality": a.score8_quality, "S_choice": a.assembly, "S_c_min": a.c_min, "score8_choice": b.assembly, "score8_c_min": b.c_min})
    same = pd.DataFrame(out)
    ids = ["PDB-CPX-130154", "PDB-CPX-153346", "PDB-CPX-136316", "PDB-CPX-183009", *NAMED]
    ex = []
    for cid in ids:
        v = both[both.complex_id == cid]
        for name in ("S", "score8_adaptation"):
            b = v.loc[v[name].idxmax()]
            ex.append({"complex_id": cid, "chosen_by": name, **{k: b[k] for k in ("assembly", "method", "resolution", "c_min", "geometry_quality", "data_quality", "fit_value", "S", "score8_quality", "score8_adaptation")}})
    return g, negative, same, pd.DataFrame(ex)


def stability(t, config, s, ok, info):
    """Representatives that change when values come from the other official source, and when entries of later years are added."""
    w, m = config["raw_metrics"]["coefficients"], config["safeguards"]["replacement_margin"]
    seen = t[t.complex_id.map(info.group) != "safeguard_test"].reset_index(drop=True)
    api = seen.fit_value.where(~((seen.method == XRAY) & seen.rfree.notna()), seen.rfree)
    other = seen.assign(fit_value=api, g=seen.g_report.fillna(seen.g))
    def choose(v, current=None, margin=False):
        guard = config["safeguards"]["selected"]
        mask, r, th = policy.eligible(v, guard["rule"], guard["limit"], config["safeguards"]["good"]), config["raw_metrics"], config["thresholds"]
        if current is not None:
            v = v.assign(is_current=v.assembly == v.complex_id.map(current))
        p = policy.select(v, w, strategies.best_fit(config), th["coverage_first_tiers"], th["em_margin"], mask)
        return policy.keep_current(p.selected, v, policy.score(v, w), m, mask, p.used_fallback) if margin else p.selected
    first, rows = choose(other), []
    for margin in (False, True):
        after = choose(seen, first, margin)
        for g, i in info.loc[after.index].groupby("group").groups.items():
            rows.append({"test": "values from the other source", "margin": margin, "group": g, "complexes": len(i), "changes": int((after[i] != first[i]).sum())})
    for margin in (False, True):
        held = None
        for year in range(2021, 2027):
            now = seen[seen.deposited <= year].reset_index(drop=True)
            after = choose(now, held, margin)
            if held is not None:
                both = after.index.intersection(held.index)
                for g, i in info.loc[both].groupby("group").groups.items():
                    rows.append({"test": f"entries of {year} added", "margin": margin, "group": g, "complexes": len(i), "changes": int((after[i] != held[i]).sum())})
            held = after
    return pd.DataFrame(rows)


def shortlist(t, x, picks, d, cases, info, config, used):
    """Cases for manual assessment: the three named extreme cases, then random draws within categories defined by the numbers."""
    a = d[d.strategy == FULL].set_index("complex_id")
    size, chains = t.groupby("complex_id").size(), t.groupby("complex_id").n_core_chains.first()
    easy = set(size.index[(size <= 60) & (chains <= 24)])
    guard = config["safeguards"]["selected"]
    protected = cases[(cases.rule == guard["rule"]) & (cases.limit == guard["limit"])]
    seen = info.group != "safeguard_test"
    m, f = picks[M], picks[FULL]
    methods = lambda p: p.map(x.method)
    pool = {"extreme_resolution_named": (NAMED, 3), "extreme_resolution_other": (protected.complex_id, 4), "poor_resolution_kept": (picks.index[(f.map(x.resolution).between(4.5, 6)) & (t.groupby("complex_id").resolution.min().reindex(picks.index) <= 4)], 2),
            "coverage_against_quality": (a.index[(a.d_c_min >= .25) & (a.d_resolution >= .7)], 4), "S_and_M_choose_different_methods": (picks.index[(methods(m) != methods(f)) & seen.reindex(picks.index)], 4),
            "cryo_em_for_geometry_only": (a.index[(a.current_method == XRAY) & (a.method == EM) & (a.geometry == 1) & (a.coverage != 1) & (a.resolution != 1)], 3),
            "missing_data": (used.index[used[FULL] & (picks.S != f).reindex(used.index)], 2), "replacement_rule_decides": (picks.index[(picks[POLICY] != f) & seen.reindex(picks.index) & (a.reindex(picks.index).n_better >= 1)], 2)}
    rng, chosen = np.random.default_rng(config["safeguards"]["shortlist_seed"]), []
    for name, (ids, n) in pool.items():
        ids = list(ids) if name.endswith("named") else sorted((set(ids) & easy) - {c for c, _ in chosen} - set(NAMED))
        chosen += [(i, name) for i in (ids if name.endswith("named") else sorted(rng.choice(ids, size=min(n, len(ids)), replace=False)))]
    chosen = [chosen[i] for i in rng.permutation(len(chosen))]
    columns = ["method", "resolution", "deposited", "has_bound", "c_min", "geometry_quality", "rfree_validated", "rfree_reported", "q_score"]
    blind, key = [], []
    for number, (cid, category) in enumerate(chosen, 1):
        roles = {}
        for role in ("current", "coverage_first", M, "S", FULL, POLICY):
            roles.setdefault(picks.at[cid, role], []).append(role)
        for letter, a_id in zip("ABCDEFGH", rng.permutation(sorted(roles))):
            row = {"case": f"case_{number:02}", "candidate": letter, "complex_id": cid, "assembly": a_id}
            blind.append({**row, "name": x.at[a_id, "name"], **{k: x.at[a_id, k] for k in columns}, "acceptable": "", "best": "", "confidence": "", "comment": ""})
            key.append({**row, "category": category, "selected_by": " ".join(roles[a_id]), "S": x.at[a_id, "S"], "M_simplified": x.at[a_id, "M_rfree"]})
    return pd.DataFrame(blind), pd.DataFrame(key)


WEIGHTS = data.load_config()["raw_metrics"]["coefficients"]


def main():
    config, t, info, picks = load()
    g, material = config["safeguards"], config["final"]["material"]
    save = lambda v, name: v.round(6).to_csv(data.ROOT / f"results/policy_{name}.csv", index=False)
    s = policy.score(t, WEIGHTS)
    ok = policy.eligible(t, g["selected"]["rule"], g["selected"]["limit"], g["good"])
    t["S"], t["eligible"], t["problem"] = s, ok, policy.input_problems(t)
    x = t.set_index("assembly", drop=False).rename_axis(None)
    chosen, used = run_rules(t, config, s, ok)
    picks = picks.join(chosen)
    picks["M_simplified+margin"] = final.with_margin(picks[M], picks.current, x.M_rfree, g["replacement_margin"]).where(~picks.M_fallback.astype(bool), picks[M])
    d = final.describe_changes(picks, t, material, SHOWN)
    rows = []
    for name, v in sets(d, info):
        for k, y in v.groupby("strategy", sort=False):
            p = picks.loc[y.complex_id, k]
            rows.append({"set": name, "strategy": k, "complexes": len(y), **{c: final.rates(y)[c] for c in ra.KEEP}, **final.extremes(p, x, t).sum().to_dict()})
        p = picks.loc[v.complex_id.unique(), "current"]
        rows.append({"set": name, "strategy": "current", "complexes": len(p), "changed": 0, "picks_em": int((p.map(x.method) == EM).sum()), **final.extremes(p, x, t).sum().to_dict()})
    save(pd.DataFrame(rows), "summary")
    table, cases = safeguards(t, config, x, info, s)
    save(table, "safeguards")
    save(cases, "safeguard_cases")
    grid, negative, same, examples = compare_score8(t, x, s, info)
    for v, name in ((grid, "score8_grid"), (negative, "score8_negative"), (same, "score8_same_entry"), (examples, "score8_examples")):
        save(v, name)
    save(stability(t, config, s, ok, info), "stability")
    problems = t.assign(group=t.complex_id.map(info.group), problem=t.problem.replace("", "none"))
    save(problems.groupby(["group", "problem"]).agg(assemblies=("assembly", "size"), complexes=("complex_id", "nunique")).reset_index(), "input_problems")
    unscored = s.isna().groupby(t.complex_id).all()
    counts = used[["S+fallback", FULL]].assign(nothing_scored=unscored.reindex(used.index)).join(info.group).groupby("group").sum().reset_index()
    save(counts, "fallback_counts")
    save(picks.rename_axis("complex_id").reset_index(), "picks")
    save(d[d.strategy.isin([FULL, POLICY])].join(info, on="complex_id"), "selections")
    blind, key = shortlist(t, x, picks, d, cases, info, config, used)
    save(blind, "shortlist_blinded")
    save(key, "shortlist_key")
    keep = ["complex_id", "assembly", "entry_id", "method", "resolution", "is_current", "c_min", "g", "fit_value", "fit_source", "S", "eligible", "problem", "M_rfree"]
    t[keep].assign(group=t.complex_id.map(info.group)).to_parquet(data.ROOT / "results/policy_scored_candidates.parquet", index=False, compression="zstd")


if __name__ == "__main__":
    main()
