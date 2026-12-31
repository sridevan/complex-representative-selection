"""Phase 3: all strategies on the stratified 15% sample, with population estimates. Needs no network access.

Full set      every sampled complex; all strategies except score 8
Matched set   candidates with both a stored score 8 and S, in complexes with two or more of them and a scored current representative
"""
import hashlib
import json

import numpy as np
import pandas as pd

from representative_selection import data, final, large_scale as ls, policy, raw_metrics as rm, sampling, strategies
from representative_selection.quality import EM, XRAY

S8, M, POLICY, KEEP = strategies.SCORE8, strategies.M, strategies.POLICY_V2, strategies.KEEP_UNSCORED
FULL = ["coverage_first", M, "S", POLICY, KEEP]
MATCHED = ["coverage_first", S8, M, "S", POLICY]
AGAINST = [(S8, "S"), (S8, POLICY), ("coverage_first", POLICY)]
FOLDER = data.ROOT / "data/large_scale"
METHODS = ["xray", "em", "mixed", "other"]


def load():
    config = data.load_config()
    text = (FOLDER / "manifest.csv").read_text()
    if hashlib.sha256(text.encode()).hexdigest() != json.loads((FOLDER / "manifest.json").read_text())["sha256"]:
        raise ValueError("the manifest differs from the frozen sample")
    m = pd.read_csv(FOLDER / "manifest.csv")
    # The similar-resolution percentiles of simplified M use the entries of the earlier assessment.
    ref, q_ref = final.references(data.load_candidates(data.ROOT / "data/final"), config["final"]["similar_resolution"])
    t = final.add_scores(data.load_candidates(FOLDER), ref, data.archive_resolution(), q_ref)
    t = t.join(rm.fit_values(t)).merge(pd.read_parquet(FOLDER / "score8.parquet").drop(columns="complex_id"), on="assembly", how="left", validate="1:1")
    t["S"], t["problem"] = strategies.score(t, config), policy.input_problems(t)
    info = m.set_index("complex_id")[["kind", "method_group", "candidate_class", "coverage_varies", "earlier_use", "n_candidates"]].copy()
    info["history"] = np.where(info.earlier_use == "none", "unseen", "seen before")
    return config, m, t, info


def availability(t):
    """Share of candidates and entries with each input, and the source of the fit value."""
    e = t.drop_duplicates("entry_id").assign(method=lambda v: v.method.where(v.method.isin([XRAY, EM]), "other or unknown"))
    rows = []
    for m, v in e.groupby("method"):
        n = lambda k: int(k.sum())
        rows.append({"method": m, "entries": len(v), "resolution": n(v.resolution > 0), "geometry_pdbe": n(v.geometry_source == "pdbe"), "geometry_validation_file": n(v.geometry_source == "validation_file"), "geometry_missing": n(v.g.isna()),
                     **{f"fit_{k}": n(v.fit_source == k) for k in ("validated", "author_reported", "validation_file", "emdb", "none")}, "scored": n(v.S.notna())})
    return pd.DataFrame(rows)


def stability(t, config, current, info, design):
    """Selections with values from the other official source, then with the values used here."""
    api = t.fit_value.where(~((t.method == XRAY) & t.rfree.notna()), t.rfree)
    first, _ = strategies.layers(t.assign(fit_value=api, g=t.g_report.fillna(t.g)), config, current)
    rows = []
    for name, start, rule in (("always take the best score", first["S+fallback+safeguard"], "S+fallback+safeguard"), ("10% rule", first["S+fallback+safeguard"], POLICY)):
        after, _ = strategies.layers(t.assign(is_current=t.assembly == t.complex_id.map(start)), config, start)
        changed = after[rule] != start.reindex(after.index)
        rows += [{"rule": name, "domain": g, **design.share(changed, i)} for g, i in ls.domains(info, ["kind"]).items()]
    return pd.DataFrame(rows)


def components_text(components):
    c = components.sort_values(["assembly", "accession"])
    pct = lambda v: f"{100 * v:.1f}"
    c = c.assign(text=[f"{a} x{n}: {pct(l)}%" if h - l < .001 else f"{a} x{n}: {pct(l)}-{pct(h)}%" for a, n, l, h in zip(c.accession, c.copies, c.lowest, c.highest)])
    return c.groupby("assembly").text.agg("; ".join)


def poor_component(components):
    """Assemblies in which one core protein is below 50% while another is at 80% or more."""
    g = components.groupby("assembly").agg(low=("lowest", "min"), high=("highest", "max"), proteins=("accession", "nunique"))
    return (g.proteins >= 2) & (g.low < .5) & (g.high >= .8)


def shortlist(t, picks, mp, info, state, poor, texts, config):
    """Cases for structural inspection: random draws within categories defined by numbers, unseen complexes first."""
    x = t.set_index("assembly", drop=False).rename_axis(None)
    size, chains = t.groupby("complex_id").size(), t.groupby("complex_id").n_core_chains.first()
    easy = set(size.index[(size <= 60) & (chains <= 24)])
    mat = config["final"]["material"]
    a, b, c = ls.differences(mp, t, S8, POLICY, mat), ls.differences(picks, t, POLICY, "current", mat), ls.differences(picks, t, "S+fallback+safeguard", "current", mat)
    kind = info.kind
    mono, multi = kind.reindex(a.index) == "monomer", kind.reindex(a.index) != "monomer"
    quality_better = (a[["resolution_sign", "geometry_sign", "fit_sign"]] > 0).sum(axis=1) >= 2
    severe = (a.c_min_a < .5) & (a.best_c_min >= .8) & (a.c_min_b >= .8)
    reasonable = (a.d_c_min.abs() < .05) & quality_better
    pools = {"monomer_strong_disagreement": (a.index[mono & (a.d_c_min.abs() >= .2)], 4), "score8_severely_incomplete_monomer": (a.index[mono & severe], 2), "score8_severely_incomplete_multichain": (a.index[multi & severe], 2),
             "S_gives_up_resolution": (b.index[(b.d_resolution >= 1) & (b.d_c_min >= .05)], 4), "score8_possibly_better_monomer": (a.index[mono & reasonable], 3), "score8_possibly_better_multichain": (a.index[multi & reasonable], 2),
             "heteromer_poor_component": (picks.index[(kind.reindex(picks.index) == "heteromer") & picks.current.map(poor).astype(bool) & (picks[POLICY] != picks.current)], 4),
             "method_disagreement": (b.index[b.changed & (b.method_a != b.method_b) & b.method_a.isin([XRAY, EM]) & b.method_b.isin([XRAY, EM])], 3), "missing_data_fallback": (state.index[state.coverage_first_decides & (picks[POLICY] != picks.S)], 3),
             "safeguard_decides": (state.index[state.safeguard_changes_selection], 3), "kept_by_10_percent_rule": (c.index[state.replacement_rule_keeps_current.reindex(c.index) & (c[["coverage_sign", "resolution_sign", "geometry_sign", "fit_sign"]] > 0).any(axis=1)], 3)}
    rng, chosen, counts = np.random.default_rng(config["large_scale"]["shortlist_seed"]), [], []
    for name, (ids, n) in pools.items():
        free = sorted((set(ids) & easy) - {i for i, _ in chosen})
        new, old = [i for i in free if info.history[i] == "unseen"], [i for i in free if info.history[i] != "unseen"]
        take = sorted(rng.choice(new, min(n, len(new)), replace=False)) if new else []
        if len(take) < n and old:
            take += sorted(rng.choice(old, min(n - len(take), len(old)), replace=False))
        chosen += [(i, name) for i in take]
        counts.append({"category": name, "complexes_in_sample": len(set(ids)), "cases": len(take)})
    chosen = [chosen[i] for i in rng.permutation(len(chosen))]
    columns = ["method", "resolution", "has_bound", "c_min", "geometry_quality", "rfree_validated", "rfree_reported", "q_score"]
    blind, key = [], []
    s8 = rm.choose(t, t[S8])
    for number, (cid, category) in enumerate(chosen, 1):
        roles = {}
        for role in ("current", "coverage_first", M, "S", POLICY):
            roles.setdefault(picks.at[cid, role], []).append(role)
        if cid in s8:
            roles.setdefault(s8[cid], []).append(S8)
        for letter, k in zip("ABCDEFGH", rng.permutation(sorted(roles))):
            row = {"case": f"case_{number:02}", "candidate": letter, "complex_id": cid, "assembly": k}
            blind.append({**row, "kind": info.kind[cid], "name": x.at[k, "name"], "stoichiometry": x.at[k, "composition"], "coverage_by_protein": texts[k], **{v: x.at[k, v] for v in columns}, "acceptable": "", "best": "", "confidence": "", "comment": ""})
            key.append({**row, "category": category, "history": info.history[cid], "candidates_in_complex": int(size[cid]), "selected_by": " ".join(roles[k]), "S": x.at[k, "S"], "M_simplified": x.at[k, "M_rfree"], S8: x.at[k, S8]})
    return pd.DataFrame(blind), pd.DataFrame(key), pd.DataFrame(counts)


def main():
    config, manifest, t, info = load()
    material, design = config["final"]["material"], sampling.Design(manifest)
    save = lambda v, name: v.round(6).to_csv(data.ROOT / f"results/phase3_{name}.csv", index=False)
    current = t[t.is_current].set_index("complex_id").assembly.sort_index()

    # Full set
    picks, state = strategies.layers(t, config, current)
    base, _ = strategies.pick_all(t, config, ["coverage_first", M])
    picks = pd.concat([current.rename("current"), base, picks], axis=1)
    groups = ls.domains(info, ["kind", "method_group", "history", ("kind", "method_group"), ("kind", "candidate_class"), ("history", "method_group")])
    table, rows = [], {}
    for k in ["current", *FULL, "S+fallback", "S+fallback+safeguard"]:
        rows[k] = ls.differences(picks, t, k, "current", material)
        table.append(ls.estimates(design, ls.measures(rows[k]), groups).assign(set="full", strategy=k, against="current"))
    save(availability(t), "availability")
    save(t.assign(problem=t.problem.where(t.problem != "", "none")).groupby(["kind", "group", "problem"]).agg(candidates=("assembly", "size"), complexes=("complex_id", "nunique")).reset_index(), "missing_data")
    save(pd.concat([ls.estimates(design, state, {k: v for k, v in groups.items() if k in ("all", "monomer", "homomer", "heteromer", *METHODS)})]), "policy_states")
    # What each rule changes, one rule at a time
    steps = [("fallback", "S+fallback", "S"), ("safeguard", "S+fallback+safeguard", "S+fallback"), ("replacement rule", POLICY, "S+fallback+safeguard"), ("keep unscored current", KEEP, POLICY)]
    effects, cases = [], []
    few = {k: groups[k] for k in ("all", "monomer", "homomer", "heteromer")}
    for name, a, b in steps:
        d = ls.differences(picks, t, a, b, material)
        effects.append(ls.estimates(design, ls.measures(d), few).assign(rule=name))
        cases.append(d[d.changed].assign(rule=name).reset_index())
    save(pd.concat(effects), "rule_effects")
    save(pd.concat(cases).join(info[["kind", "method_group", "history"]], on="complex_id"), "rule_cases")
    save(stability(t, config, current, info, design), "stability")
    lead = ls.runner_up(t, "S")
    close = pd.concat([ls.estimates(design, pd.DataFrame({f"lead_below_{int(100 * k)}_percent": lead.lead < k, f"lead_below_{int(100 * k)}_percent_and_different": (lead.lead < k) & lead.different}), few) for k in (.01, .05, .10)])
    save(close, "close_scores")

    # Matched set
    mt, left = strategies.matched(t)
    mp, _ = strategies.pick_all(mt, config, MATCHED)
    mp.insert(0, "current", current.reindex(mp.index))
    sign = ls.score8_signs(mt, S8)
    minfo = info.join(sign.rename("score8_signs")).assign(score8_signs=lambda v: v.score8_signs.fillna("not compared"))
    mgroups = ls.domains(minfo, ["kind", "method_group", "history", "score8_signs", ("kind", "method_group"), ("kind", "score8_signs"), ("kind", "history")])
    for k in ["current", *MATCHED]:
        table.append(ls.estimates(design, ls.measures(ls.differences(mp, mt, k, "current", material)), mgroups).assign(set="matched", strategy=k, against="current"))
    for a, b in AGAINST:
        d = ls.differences(mp, mt, a, b, material)
        table.append(ls.estimates(design, ls.measures(d), mgroups).assign(set="matched", strategy=a, against=b))
        if a == S8:
            save(d[d.changed].reset_index().join(minfo, on="complex_id"), "score8_against_" + ("S" if b == "S" else "policy"))
    order = ["set", "strategy", "against", "domain", "measure", "count", "of", "share", "low", "high", "population_estimate"]
    pd.concat(table)[order].round(6).to_csv(data.ROOT / "results/phase3_estimates.csv", index=False)
    left = left.join(info[["kind", "method_group"]])
    reason = np.select([left.compared, left.current_without_score8 & left.current_without_S, left.current_without_score8, left.current_without_S], ["compared", "current without either score", "current without score 8", "current without S"], "fewer than two candidates with both scores")
    save(left.assign(outcome=reason)[reason != "compared"].rename_axis("complex_id").reset_index()[["complex_id", "kind", "method_group", "outcome"]], "matched_exclusions")
    save(left.assign(outcome=reason).groupby(["kind", "outcome"]).agg(complexes=("compared", "size")).reset_index(), "matched_population")
    save(pd.DataFrame([{"kind": k, "candidates": len(v), "with_score8": int(v[S8].notna().sum()), "with_S": int(v.S.notna().sum()), "with_both": int((v[S8].notna() & v.S.notna()).sum()), "ambiguous_zero": int((v.chains_zero > 0).sum()), "not_in_export": int((v.chains_found < v.chains).sum()),
                         "negative_mean": int((v[S8] < 0).sum())} for k, v in [("all", t), *t.groupby("kind")]]), "score8_matching")
    compared = pd.Series(design.index.isin(mp.index), index=design.index)
    agree = [{"domain": g, "first": a, "second": b, **design.share(mp[a] == mp[b], i.reindex(design.index, fill_value=False) & compared)}
             for g, i in mgroups.items() if g in ("all", "monomer", "homomer", "heteromer") or g.startswith("monomer/") for n, a in enumerate(["current", *MATCHED]) for b in ["current", *MATCHED][n + 1:]]
    save(pd.DataFrame(agree), "agreement")
    c = ls.conflicts(mt, mp, ["current", *MATCHED]).join(info[["kind", "method_group"]], on="complex_id")
    save(c.groupby(["kind", "strategy", "near"]).size().rename("complexes").reset_index(), "conflicts")
    pairs = pd.concat([ls.same_entry_pairs(mt, k).assign(score=k) for k in (S8, "S")])
    save(pairs.groupby(["score", "kind", "sign"]).less_complete.agg(cases="size", less_complete="sum").reset_index(), "same_entry")
    equal = ls.equal_evidence(t, "S").join(info[["kind"]], on="complex_id")
    save(equal, "equal_evidence")
    components = pd.read_parquet(FOLDER / "components.parquet")
    poor = poor_component(components)
    het = mp[info.kind.reindex(mp.index) == "heteromer"]
    save(pd.DataFrame([{"strategy": k, **design.share(het[k].map(poor).astype(bool), pd.Series(True, index=het.index))} for k in ["current", *MATCHED]]), "heteromer_poor_component")

    long = [pd.DataFrame({"set": n, "complex_id": p.index, "strategy": k, "assembly": p[k].to_numpy()}) for n, p, ks in (("full", picks, ["current", *FULL]), ("matched", mp, ["current", *MATCHED])) for k in ks]
    long = pd.concat(long, ignore_index=True)
    shown = ["entry_id", "method", "resolution", "c_min", "geometry_quality", "fit_value", "fit_source", "S", "M_rfree", S8]
    long = pd.concat([long, t.set_index("assembly").loc[long.assembly, shown].reset_index(drop=True)], axis=1).join(info[["kind", "method_group", "history"]], on="complex_id")
    long.to_parquet(data.ROOT / "results/phase3_selections.parquet", index=False, compression="zstd")
    changes = pd.concat([rows[k].reset_index().assign(strategy=k) for k in FULL]).query("changed").drop(columns="changed").join(info[["kind", "method_group", "history"]], on="complex_id")
    changes.to_parquet(data.ROOT / "results/phase3_changes.parquet", index=False, compression="zstd")
    keep = ["complex_id", "assembly", "entry_id", "kind", "composition", "n_core_chains", "is_current", "has_bound", "method", "resolution", "c_min", "c_mean", "geometry_quality", "g", "geometry_source", "fit_value", "fit_source", "S", "M_rfree", S8, "chains_negative", "problem", "report_created", "api_retrieved", "header_retrieved", "header_sha256"]
    t[keep].assign(eligible=strategies.guard(t, config)).to_parquet(data.ROOT / "results/phase3_candidates.parquet", index=False, compression="zstd")
    save(picks.join(state).rename_axis("complex_id").reset_index(), "full_picks")
    save(mp.reset_index(), "matched_picks")
    blind, key, counts = shortlist(t, picks, mp, info, state, poor, components_text(components), config)
    save(blind, "shortlist_blinded")
    save(key, "shortlist_key")
    save(counts, "shortlist_categories")


if __name__ == "__main__":
    main()
