"""Final comparison: current rule, coverage-first, mean stored score 8, simplified M, S, and S with the corrected policy. Needs no network access.

Full set      every candidate, all strategies except score 8
Matched set   candidates with both a stored score 8 mean and S, in complexes with two or more of them and a scored current representative
"""
import numpy as np
import pandas as pd
import run_final_assessment as fa
import run_policy_assessment as pa
import run_raw_metrics_assessment as ra

from representative_selection import data, final, policy, quality, raw_metrics as rm, strategies
from representative_selection.quality import EM, XRAY
from representative_selection.strategies import guard, matched, pick_all

S8, V1, V2 = strategies.SCORE8, strategies.POLICY_V1, strategies.POLICY_V2
FULL_SET = ["coverage_first", pa.M, "S", V2]
MATCHED = ["coverage_first", S8, pa.M, "S", V2]
NAMED = [*pa.NAMED, "PDB-CPX-154740"]


def summarise(picks, t, info, config, names):
    x = t.set_index("assembly", drop=False).rename_axis(None)
    big = config["reconciliation"]["substantial_coverage"]
    names = [n for n in names if n in picks]
    d = final.describe_changes(picks, t, config["final"]["material"], names)
    top = t.groupby("complex_id").c_min.max()
    d["short"] = d.complex_id.map(top) - d.selected.map(x.c_min)
    rows = []
    for name, v in pa.sets(d, info):
        for k, y in v.groupby("strategy", sort=False):
            p = picks.loc[y.complex_id, k]
            rows.append({"set": name, "strategy": k, "complexes": len(y), **{c: final.rates(y)[c] for c in ra.KEEP}, "coverage_better_20": int((y.d_c_min >= big).sum()), "coverage_worse_20": int((y.d_c_min <= -big).sum()),
                         "below_best_coverage_by_20": int((y.short >= big).sum()), **final.extremes(p, x, t).sum().to_dict()})
        p = picks.loc[v.complex_id.unique(), "current"]
        rows.append({"set": name, "strategy": "current", "complexes": len(p), "changed": 0, "picks_em": int((p.map(x.method) == EM).sum()), "below_best_coverage_by_20": int((top[p.index] - p.map(x.c_min) >= big).sum()),
                     **final.extremes(p, x, t).sum().to_dict()})
    return pd.DataFrame(rows), d


def head_to_head(picks, t, a, b, info, config):
    """Material differences of selection `a` against selection `b`, where they differ."""
    x = t.set_index("assembly", drop=False).rename_axis(None)
    p = picks[picks[a] != picks[b]]
    n, o = x.loc[p[a]], x.loc[p[b]]
    d = final.compare(n, o, config["final"]["material"])
    out = pd.DataFrame({"complex_id": p.index, a: p[a].to_numpy(), b: p[b].to_numpy(), "same_entry": n.entry_id.to_numpy() == o.entry_id.to_numpy(), f"method_{a}": n.method.to_numpy(), f"method_{b}": o.method.to_numpy(),
                        f"c_min_{a}": n.c_min.to_numpy(), f"c_min_{b}": o.c_min.to_numpy(), f"resolution_{a}": n.resolution.to_numpy(), f"resolution_{b}": o.resolution.to_numpy(), f"{S8}_{a}": n[S8].to_numpy(), f"{S8}_{b}": o[S8].to_numpy(),
                        **{k: d[k].to_numpy() for k in d}}).join(info, on="complex_id")
    rows = []
    for name, i in [("all", out.index)] + [(g, v.index) for g, v in out.groupby("group")] + [(f"mixed/{k}", v.index) for k, v in out[out.group == "mixed"].groupby("kind")]:
        v = out.loc[i]
        total = len(picks) if name == "all" else int((info.group.reindex(picks.index) == name.split("/")[0]).sum()) if "/" not in name else int(((info.group.reindex(picks.index) == "mixed") & (info.kind.reindex(picks.index) == name.split("/")[1])).sum())
        rows.append({"set": name, "complexes": total, "agree": total - len(v), "differ": len(v), "same_entry": int(v.same_entry.sum()), **{f"{k}_{w}": int((v[k] == s).sum()) for k in d for w, s in (("better", 1), ("worse", -1))},
                     "coverage_better_20": int((v[f"c_min_{a}"] - v[f"c_min_{b}"] >= .2).sum()), "coverage_worse_20": int((v[f"c_min_{a}"] - v[f"c_min_{b}"] <= -.2).sum())})
    return out, pd.DataFrame(rows)


def compare_safeguards(t, config, info):
    """Original and corrected safeguard, with and without the replacement rule."""
    m = config["safeguards"]["replacement_margin"]
    s, x = strategies.score(t, config), t.set_index("assembly", drop=False).rename_axis(None)
    masks = {"none": pd.Series(True, index=t.index), "original": guard(t, config, False), "corrected": guard(t, config)}
    p = {k: strategies.select_by_policy(t, config, ok) for k, ok in masks.items()}
    final_ = {k: policy.keep_current(v.selected, t, s, m, masks[k], v.used_fallback) for k, v in p.items()}
    rows, cases = [], []
    for margin, sel in ((False, {k: v.selected for k, v in p.items()}), (True, final_)):
        base, cur = sel["none"], t[t.is_current].set_index("complex_id").assembly
        for k, q in sel.items():
            for name, i in (("examined", info.group.reindex(q.index) != "safeguard_test"), ("safeguard_test", info.group.reindex(q.index) == "safeguard_test")):
                a, b = q[i], base[i]
                ch, dc = a != b, b.map(x.c_min) - a.map(x.c_min)
                e = final.extremes(a, x, t)
                rows.append({"set": name, "replacement_rule": margin, "safeguard": k, "complexes": len(a), "candidates_excluded": int((~masks[k])[t.complex_id.isin(a.index)].sum()), "selections_affected": int(ch.sum()), "worse_than_6A_despite_4A": int(e["worse_than_6A_despite_4A"].sum()),
                             "coverage_lost_5": int((ch & (dc >= .05)).sum()), "coverage_lost_20": int((ch & (dc >= .2)).sum()), "ends_below_10pct": int((ch & (a.map(x.c_min) < .1)).sum()), "em_to_xray": int((ch & (b.map(x.method) == EM) & (a.map(x.method) == XRAY)).sum()),
                             "coverage_gain_vs_current_lost": int((ch & (b.map(x.c_min) - cur[a.index].map(x.c_min) >= .2) & (a.map(x.c_min) - cur[a.index].map(x.c_min) < .2)).sum()), "coverage_first_decides": int(p[k].used_fallback[a.index].sum())})
                if k != "none":
                    j = a.index[ch] if k == "corrected" else a.index[a != sel["corrected"][i]]
                    cases.append(pd.DataFrame({"replacement_rule": margin, "case": "corrected against none" if k == "corrected" else "original against corrected", "complex_id": j, "first": a[j].to_numpy(), "second": (b if k == "corrected" else sel["corrected"])[j].to_numpy()}))
    c = pd.concat(cases, ignore_index=True)
    for w in ("first", "second"):
        for k in ("method", "resolution", "c_min"):
            c[f"{w}_{k}"] = c[w].map(x[k])
    trigger = masks["original"] != masks["corrected"]
    return pd.DataFrame(rows), c.join(info.group, on="complex_id"), t.loc[trigger, ["complex_id", "assembly", "method", "resolution", "c_min", "S"]]


def policy_edges(t, picks, used, config):
    """How often each edge case of the policy occurs, over the full set."""
    x, ok = t.set_index("assembly", drop=False).rename_axis(None), guard(t, config)
    cur, new = picks.current, picks[V2]
    s = lambda p: p.map(x.S)
    free = ~used
    tie = t.assign(r=t.S.round(6))
    top = tie.r == tie.groupby("complex_id").r.transform("max")
    ties = top.groupby(t.complex_id).sum().reindex(picks.index) > 1
    allowed = pd.Series(ok.to_numpy(), index=t.assembly)
    rows = {"current representative kept": cur == new, "best score is tied at six decimals": ties, "no scored candidate": t.S.notna().groupby(t.complex_id).sum().reindex(picks.index) == 0,
            "coverage-first decides": used, "current representative excluded by the safeguard": ~cur.map(allowed).astype(bool), "current representative has no score": s(cur).isna(),
            "current representative has no score and is replaced on score": s(cur).isna() & free & (cur != new),
            "of these, new coverage lower by 5 points or more": s(cur).isna() & free & (cur != new) & (new.map(x.c_min) - cur.map(x.c_min) <= -.05),
            "of these, new resolution worse by 0.3 angstrom or more": s(cur).isna() & free & (cur != new) & (new.map(x.resolution) - cur.map(x.resolution) >= .3)}
    table = pd.DataFrame([{"situation": k, "complexes": int(v.sum())} for k, v in rows.items()])
    i = rows["current representative has no score and is replaced on score"]
    c = pd.DataFrame({"complex_id": picks.index[i], "current": cur[i].to_numpy(), "selected": new[i].to_numpy()})
    for w in ("current", "selected"):
        for k in ("method", "resolution", "c_min", "problem"):
            c[f"{w}_{k}"] = c[w].map(x[k])
    return table, c


def replay(t, config, info, names, first=2021, last=2026):
    """Representatives that change as entries of each deposition year are added. Each strategy starts from its own selection."""
    held, rows = None, []
    for year in range(first, last + 1):
        now = t[t.deposited <= year].reset_index(drop=True)
        after, _ = pick_all(now, config, names, held if held is not None else {n: pd.Series(dtype=object) for n in names})
        if held is not None:
            both = after.index.intersection(held.index)
            for n in names:
                a, b = after.loc[both, n], held.loc[both, n]
                for g, i in info.loc[both].groupby("group").groups.items():
                    rows.append({"year": year, "strategy": n, "group": g, "complexes": len(i), "changes": int((a[i] != b[i]).sum())})
        held = after
    return pd.DataFrame(rows)


def shortlist(t, picks, m_picks, config):
    """The previous 24 cases plus six new ones, with the score 8 choice added. Candidate letters are drawn again."""
    old = pd.read_csv(data.ROOT / "results/policy_shortlist_key.csv").drop_duplicates("case")[["complex_id", "category"]]
    x = t.set_index("assembly", drop=False).rename_axis(None)
    size, chains = t.groupby("complex_id").size(), t.groupby("complex_id").n_core_chains.first()
    easy = size.index[(size <= 60) & (chains <= 24)]
    m = m_picks[m_picks.index.isin(easy) & ~m_picks.index.isin(old.complex_id)]
    dc, dr = m[S8].map(x.c_min) - m[V2].map(x.c_min), m[S8].map(x.resolution) - m[V2].map(x.resolution)
    same = m[S8].map(x.entry_id) == m[V2].map(x.entry_id)
    pools = {"score8_much_less_complete": (m.index[(dc <= -.2) & ~same], 2), "score8_less_complete_same_entry": (m.index[(dc <= -.2) & same], 1), "score8_better_resolution_similar_coverage": (m.index[(dc.abs() < .05) & (dr <= -.3)], 2)}
    rng = np.random.default_rng(config["reconciliation"]["shortlist_seed"])
    new = [("PDB-CPX-154740", "corrected_safeguard")]
    for name, (ids, n) in pools.items():
        new += [(i, name) for i in sorted(rng.choice(sorted(set(ids) - {c for c, _ in new}), size=n, replace=False))]
    cases = list(old.itertuples(index=False, name=None)) + new
    cases = [cases[i] for i in rng.permutation(len(cases))]
    columns = ["method", "resolution", "deposited", "has_bound", "c_min", "geometry_quality", "rfree_validated", "rfree_reported", "q_score"]
    blind, key = [], []
    s8 = rm.choose(t, t[S8])
    for number, (cid, category) in enumerate(cases, 1):
        roles = {}
        for role in ("current", "coverage_first", pa.M, "S", V1, V2):
            roles.setdefault(picks.at[cid, role], []).append(role)
        if cid in s8:
            roles.setdefault(s8[cid], []).append(S8)
        for letter, a in zip("ABCDEFGH", rng.permutation(sorted(roles))):
            row = {"case": f"case_{number:02}", "candidate": letter, "complex_id": cid, "assembly": a}
            blind.append({**row, "name": x.at[a, "name"], **{k: x.at[a, k] for k in columns}, "acceptable": "", "best": "", "confidence": "", "comment": ""})
            key.append({**row, "category": category, "new_in_task7": (cid, category) in new, "selected_by": " ".join(roles[a]), "S": x.at[a, "S"], "M_simplified": x.at[a, "M_rfree"], S8: x.at[a, S8]})
    return pd.DataFrame(blind), pd.DataFrame(key)


def m_upper(t):
    """Best possible simplified M of each candidate, used to decide whether an unscored one could win."""
    _, _, ref, q_ref = fa.load()
    folder = data.ROOT / "data/safeguard_test"
    new = final.add_scores(data.load_candidates(folder), ref, data.archive_resolution(), q_ref)
    v = pd.concat([pd.read_parquet(data.ROOT / "results/final_scored_candidates.parquet"), new])[["assembly", "g", "v_rfree", "r"]].set_index("assembly").reindex(t.assembly).reset_index(drop=True)
    return (quality.strict_harmonic(v.g.fillna(1), v.v_rfree.fillna(1), v.r.fillna(1)) * t.c_min).where(t.method.isin([XRAY, EM]))


def load():
    config, t, info, _ = pa.load()
    t["m_upper_rfree"] = m_upper(t)
    t["S"], t["problem"] = strategies.score(t, config), policy.input_problems(t)
    s8 = pd.read_parquet(data.ROOT / "data/score8/assembly_scores.parquet")
    return config, t.merge(s8.drop(columns="complex_id"), on="assembly", how="left", validate="1:1"), info


def main():
    config, t, info = load()
    save = lambda v, name: v.round(6).to_csv(data.ROOT / f"results/reconciliation_{name}.csv", index=False)
    current = t[t.is_current].set_index("complex_id").assembly.sort_index()

    picks, used = pick_all(t, config, ["coverage_first", pa.M, "S", "S+margin", V1, V2])
    picks.insert(0, "current", current)
    # S leaves a complex without a scored candidate undecided; the current representative is shown there.
    unscored = picks.S.isna()
    for k in ("S", "S+margin"):
        picks[k] = picks[k].fillna(picks.current)
    before = pd.read_csv(data.ROOT / "results/policy_picks.csv").set_index("complex_id").reindex(picks.index)
    for mine, theirs in ((V1, pa.POLICY), ("coverage_first", "coverage_first"), (pa.M, pa.M)):
        if (picks[mine] != before[theirs]).any():
            raise ValueError(f"{mine} does not reproduce the previous assessment")
    summary, d = summarise(picks, t, info, config, FULL_SET)
    save(summary, "full_summary")
    save(picks.assign(undecided_by_S=unscored, fallback_v2=used, group=info.group).reset_index(), "full_picks")

    mt, left = matched(t)
    save(left.join(info.group).groupby("group").agg(complexes=("compared", "size"), compared=("compared", "sum"), current_without_score8=("current_without_score8", "sum"), current_without_S=("current_without_S", "sum"),
                                                   with_candidates_without_score8=("no_s8", lambda v: int((v > 0).sum())), with_candidates_without_S=("no_S", lambda v: int((v > 0).sum())),
                                                   candidates_without_score8=("no_s8", "sum"), candidates_without_S=("no_S", "sum")).reset_index(), "matched_population")
    mp, _ = pick_all(mt, config, MATCHED)
    mp.insert(0, "current", current.reindex(mp.index))
    table, md = summarise(mp, mt, info, config, MATCHED)
    save(table, "matched_summary")
    save(mp.assign(group=info.group.reindex(mp.index)).reset_index(), "matched_picks")
    totals, pairs = [], []
    for a, b in ((S8, "current"), (S8, "coverage_first"), (S8, "S"), (S8, V2)):
        cases, n = head_to_head(mp, mt, a, b, info, config)
        totals.append(n.assign(first=a, second=b))
        pairs.append(cases if b == V2 else None)
    save(pd.concat(totals), "head_to_head")
    save(pairs[-1].sort_values([f"c_min_{S8}", "complex_id"]), "score8_against_policy")
    # Sensitivity: stored zeros accepted as scores, and candidates without S allowed for score 8 and for the fallback.
    rows = []
    for name, v in (("stored zeros used as scores", t.assign(**{S8: t.score8_mean_with_zeros})), ("candidates without S kept", t)):
        w = v[v[S8].notna()] if name.startswith("candidates") else matched(v)[0]
        g = w.groupby("complex_id")
        w = w[(g.assembly.transform("size") >= 2) & g.is_current.transform("any") & g.S.transform("max").notna()].reset_index(drop=True)
        q, _ = pick_all(w, config, [S8, V2])
        q.insert(0, "current", current.reindex(q.index))
        z, _ = summarise(q, w, info, config, [S8, V2])
        rows.append(z.assign(test=name))
    save(pd.concat(rows), "score8_sensitivity")

    table, cases, trigger = compare_safeguards(t, config, info)
    save(table, "safeguard_comparison")
    save(cases, "safeguard_cases")
    save(trigger, "safeguard_changed_eligibility")
    edges, replaced = policy_edges(t, picks, used, config)
    save(edges, "policy_edges")
    save(replaced, "unscored_current_replaced")
    seen = info.group != "safeguard_test"
    save(replay(mt[mt.complex_id.map(seen)], config, info, [*MATCHED, "S+margin"]), "stability")

    x = t.set_index("assembly", drop=False).rename_axis(None)
    measures = ["entry_id", "method", "resolution", "c_min", "geometry_quality", "fit_value", "S", "M_rfree", S8, "chains_negative"]
    long = [pd.DataFrame({"population": name, "complex_id": p.index, "strategy": k, "assembly": p[k].to_numpy()}) for name, p, ks in (("full", picks, ["current", *FULL_SET]), ("matched", mp, ["current", *MATCHED])) for k in ks]
    long = pd.concat(long, ignore_index=True)
    long = pd.concat([long, x.loc[long.assembly, measures].reset_index(drop=True)], axis=1).join(info, on="complex_id")
    long.to_parquet(data.ROOT / "results/reconciliation_selections.parquet", index=False, compression="zstd")
    blind, key = shortlist(t, picks, mp, config)
    save(blind, "shortlist_blinded")
    save(key, "shortlist_key")
    keep = ["complex_id", "assembly", "entry_id", "method", "resolution", "is_current", "c_min", "g", "fit_value", "fit_source", "S", "M_rfree", S8, "chains", "chains_found", "chains_zero", "chains_negative", "problem"]
    t[keep].assign(eligible_v2=guard(t, config), group=t.complex_id.map(info.group)).to_parquet(data.ROOT / "results/reconciliation_candidates.parquet", index=False, compression="zstd")


if __name__ == "__main__":
    main()
