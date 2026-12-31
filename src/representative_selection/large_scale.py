"""Comparison of selections over the stratified sample: differences, yes/no measures and their population estimates."""
import numpy as np
import pandas as pd

from .final import compare
from .quality import EM, XRAY

GAINS = (0.05, 0.10, 0.20)
STEPS = (0.3, 0.5, 1.0)


def differences(picks: pd.DataFrame, t: pd.DataFrame, a: str, b: str, material: dict) -> pd.DataFrame:
    """Selection `a` against selection `b`, one row per complex. R-free is compared between X-ray entries only and Q-score between cryo-EM entries only."""
    x = t.set_index("assembly", drop=False).rename_axis(None)
    n, o = x.loc[picks[a]].reset_index(drop=True), x.loc[picks[b]].reset_index(drop=True)
    d = compare(n, o, material)
    both = lambda m: (n.method == m) & (o.method == m)
    g = t.groupby("complex_id").c_min.max().reindex(picks.index).to_numpy()
    out = pd.DataFrame({"a": n.assembly, "b": o.assembly, "changed": n.assembly != o.assembly, "same_entry": n.entry_id == o.entry_id, "method_a": n.method, "method_b": o.method,
                        "c_min_a": n.c_min, "c_min_b": o.c_min, "resolution_a": n.resolution, "resolution_b": o.resolution, "best_c_min": g,
                        "d_c_min": (n.c_min - o.c_min).round(6), "d_resolution": (n.resolution - o.resolution).round(6), "d_geometry": (100 * (n.g - o.g)).round(6),
                        "d_rfree": (n.fit_value - o.fit_value).where(both(XRAY)).round(6), "d_q_score": (n.fit_value - o.fit_value).where(both(EM)).round(6), **{f"{k}_sign": d[k] for k in d}})
    return out.set_index(picks.index)


def measures(d: pd.DataFrame) -> pd.DataFrame:
    """Yes/no measures of each row of `differences`."""
    c, r, ch = d.d_c_min, d.d_resolution, d.changed
    signs = d[["coverage_sign", "resolution_sign", "geometry_sign", "fit_sign"]]
    better, worse, quality_worse = (signs > 0).sum(axis=1), (signs < 0).sum(axis=1), (signs.iloc[:, 1:] < 0).sum(axis=1)
    out = {"changed": ch, "changed_entry": ch & ~d.same_entry}
    for k in GAINS:
        out |= {f"coverage_up_{round(100 * k)}": c >= k, f"coverage_down_{round(100 * k)}": c <= -k}
    for k in STEPS:
        out |= {f"resolution_better_{k}": r <= -k, f"resolution_worse_{k}": r >= k}
    out |= {"geometry_better": d.geometry_sign > 0, "geometry_worse": d.geometry_sign < 0, "xray_pair_changed": ch & d.d_rfree.notna(), "rfree_better": ch & (d.d_rfree <= -.02), "rfree_worse": ch & (d.d_rfree >= .02),
            "em_pair_changed": ch & d.d_q_score.notna(), "q_score_better": ch & (d.d_q_score >= .05), "q_score_worse": ch & (d.d_q_score <= -.05),
            "xray_to_em": (d.method_b == XRAY) & (d.method_a == EM), "em_to_xray": (d.method_b == EM) & (d.method_a == XRAY), "selected_em": d.method_a == EM,
            "below_50": d.c_min_a < .5, "below_50_better_available": (d.c_min_a < .5) & (d.best_c_min >= .5), "more_complete_available_5": d.best_c_min - d.c_min_a >= .05, "more_complete_available_20": d.best_c_min - d.c_min_a >= .2,
            "nothing_better": ch & (better == 0), "only_worse": ch & (better == 0) & (worse > 0),
            "gain_with_two_quality_losses": (d.coverage_sign > 0) & (quality_worse >= 2), "gain_with_1A_loss": (d.coverage_sign > 0) & (r >= 1), "small_gain_with_1A_loss": (c < .1) & (r >= 1), "worse_1A_without_gain": (c < .05) & (r >= 1)}
    return pd.DataFrame(out).astype(bool)


def domains(info: pd.DataFrame, columns) -> dict[str, pd.Series]:
    """All complexes, each value of each column, and each combination given as a tuple of columns."""
    out = {"all": pd.Series(True, index=info.index)}
    for c in columns:
        key = info[list(c)].astype(str).agg("/".join, axis=1) if isinstance(c, tuple) else info[c].astype(str)
        out |= {v: key == v for v in sorted(key.unique())}
    return out


def estimates(design, m: pd.DataFrame, groups: dict, names=None) -> pd.DataFrame:
    """Population estimate of every measure in every domain. Complexes absent from `m` are outside the comparison."""
    here = pd.Series(True, index=m.index)
    rows = []
    for g, inside in groups.items():
        within = inside.reindex(design.index, fill_value=False) & here.reindex(design.index, fill_value=False)
        rows += [{"domain": g, "measure": k, **design.share(m[k], within)} for k in (names or m.columns)]
    return pd.DataFrame(rows)


def conflicts(t: pd.DataFrame, picks: pd.DataFrame, names, coverage=0.05, resolution=0.3) -> pd.DataFrame:
    """Complexes whose most complete and best-resolved candidates differ on both measures, and which of the two each strategy is close to."""
    v = t[t.resolution > 0]
    best_c = v.sort_values(["c_min", "resolution", "assembly"], ascending=[False, True, True]).drop_duplicates("complex_id").set_index("complex_id")
    best_r = v.sort_values(["resolution", "c_min", "assembly"], ascending=[True, False, True]).drop_duplicates("complex_id").set_index("complex_id")
    gap_c, gap_r = best_c.c_min - best_r.c_min, best_c.resolution - best_r.resolution
    ids = gap_c.index[(gap_c >= coverage) & (gap_r >= resolution)].intersection(picks.index)
    x, rows = t.set_index("assembly"), []
    for k in names:
        p = picks.loc[ids, k]
        near_c = (best_c.c_min[ids] - p.map(x.c_min)).lt(coverage)
        near_r = (p.map(x.resolution) - best_r.resolution[ids]).lt(resolution)
        rows.append(pd.DataFrame({"complex_id": ids, "strategy": k, "gap_c_min": gap_c[ids].to_numpy(), "gap_resolution": gap_r[ids].to_numpy(), "near": np.select([near_c & near_r, near_c, near_r], ["both", "most complete", "best resolved"], "neither")}))
    return pd.concat(rows, ignore_index=True)


def score8_signs(t: pd.DataFrame, column: str) -> pd.Series:
    """Per complex: are its stored scores all negative, all positive, or of both signs?"""
    g = t.dropna(subset=[column]).groupby("complex_id")[column]
    return pd.Series(np.select([g.max() < 0, g.min() > 0], ["all negative", "all positive"], "both signs"), index=g.max().index)


def same_entry_pairs(t: pd.DataFrame, column: str, gap: float = 0.05) -> pd.DataFrame:
    """Assemblies of one entry differ in coverage only. Does the score prefer a less complete one?"""
    v = t.dropna(subset=[column])
    g = v.groupby(["complex_id", "entry_id"])
    v = v[g.c_min.transform("max") - g.c_min.transform("min") >= gap].sort_values([column, "assembly"], ascending=[False, True])
    if v.empty:
        return pd.DataFrame(columns=["complex_id", "entry_id", "kind", "picked", "less_complete", "sign"])
    r = v.groupby(["complex_id", "entry_id"]).agg(kind=("kind", "first"), picked=("assembly", "first"), picked_c_min=("c_min", "first"), best_c_min=("c_min", "max"), top=(column, "max"), low=(column, "min")).reset_index()
    r["less_complete"] = r.best_c_min - r.picked_c_min >= gap
    r["sign"] = np.select([r.top < 0, r.low > 0], ["all negative", "all positive"], "both signs")
    return r


def equal_evidence(t: pd.DataFrame, score: str, coverage=0.05, resolution=0.3) -> pd.DataFrame:
    """X-ray and cryo-EM candidates of one complex with similar coverage and resolution: how often is the cryo-EM one preferred? One row per complex."""
    v = t.dropna(subset=[score])
    a, b = v[v.method == XRAY], v[v.method == EM]
    p = a.merge(b, on="complex_id", suffixes=("_x", "_e"))
    p = p[((p.c_min_x - p.c_min_e).abs() < coverage) & ((p.resolution_x - p.resolution_e).abs() < resolution)]
    p = p.assign(em_preferred=p[f"{score}_e"] > p[f"{score}_x"], em_geometry_better=p.g_e > p.g_x)
    return p.groupby("complex_id").agg(pairs=("em_preferred", "size"), em_preferred=("em_preferred", "mean"), em_geometry_better=("em_geometry_better", "mean")).reset_index()


def runner_up(t: pd.DataFrame, score: str) -> pd.DataFrame:
    """Relative lead of the best over the second-best candidate, and whether the two differ materially."""
    v = t.dropna(subset=[score]).sort_values(["complex_id", score, "resolution", "assembly"], ascending=[True, False, True, True])
    v = v.assign(rank=v.groupby("complex_id").cumcount())
    a, b = (v[v["rank"] == k].set_index("complex_id") for k in (0, 1))
    a = a.loc[b.index]
    return pd.DataFrame({"lead": (a[score] - b[score]) / a[score].where(a[score] > 0), "other_entry": a.entry_id != b.entry_id,
                         "different": ((a.c_min - b.c_min).abs() >= .05) | ((a.resolution - b.resolution).abs() >= .3)})


def show(estimates: pd.DataFrame, measures, domains=("monomer", "homomer", "heteromer"), which="matched", against="current") -> pd.DataFrame:
    """Estimated share (%) with its 95% interval and the number of sampled complexes, one column per strategy."""
    t = estimates[(estimates.set == which) & (estimates.against == against) & estimates.measure.isin(measures) & estimates.domain.isin(domains)].copy()
    t["value"] = [f"{100 * s:.1f} ({100 * a:.1f}-{100 * b:.1f}), n={n}" for s, a, b, n in zip(t.share, t.low, t.high, t["count"])]
    return t.pivot(index=["domain", "measure"], columns="strategy", values="value").reindex(measures, level="measure")


def inspect(complex_id: str, candidates: pd.DataFrame, picks: pd.DataFrame, matched_picks: pd.DataFrame) -> pd.DataFrame:
    """Candidates of one complex, best S first, with the strategies that select each. Score 8 is shown only for complexes in the matched set."""
    t = candidates[candidates.complex_id == complex_id].copy()
    if t.empty:
        raise KeyError(f"{complex_id} is not in the sample")
    chosen = picks.set_index("complex_id").loc[complex_id, ["current", "coverage_first", "M_simplified", "S", "S+policy_v2"]]
    m = matched_picks.set_index("complex_id")
    if complex_id in m.index:
        chosen["score8"] = m.at[complex_id, "score8_mean"]
    t["selected_by"] = [", ".join(chosen.index[chosen == a]) for a in t.assembly]
    columns = ["assembly", "selected_by", "method", "resolution", "c_min", "c_mean", "geometry_quality", "fit_value", "fit_source", "S", "eligible", "M_rfree", "score8_mean", "problem"]
    return t[columns].sort_values("S", ascending=False)
