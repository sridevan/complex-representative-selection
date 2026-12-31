"""Apply the strategies to the benchmark and describe the differences from the current representative."""
import numpy as np
import pandas as pd

from . import quality, scoring

STRATEGIES = {
    "A_current": "Current representative",
    "B_coverage_first": "Coverage-first (85% > 80% > current)",
    "C_q1_min": "Q1 x minimum coverage",
    "D_q1_harm": "Q1 x harmonic coverage",
    "C2_q2_min": "Q2 x minimum coverage",
    "D2_q2_harm": "Q2 x harmonic coverage",
    "N_grouped": "Grouped quality x minimum coverage",
    "N_archive_ref": "Grouped quality with archive-wide resolution percentile x minimum coverage",
    "P_additive": "Additive calibrated penalty (CQS2-inspired)",
    "M_shared": "Shared-resolution quality x minimum coverage",
    "P_coverage_x2": "Sensitivity: additive penalty with double coverage weight",
    "P_no_offset": "Sensitivity: additive penalty without the cryo-EM offset",
    "P_imputed": "Sensitivity: additive penalty with typical fit for missing values",
    "M_imputed": "Sensitivity: shared-resolution score with typical fit for missing values",
    "ref_existing_no_bound": "Reference: existing rule without the bound preference",
    "ref_coverage_first_bound": "Reference: coverage-first with the bound preference",
    "ref_q1_only": "Reference: Q1 alone",
    "ref_q2_only": "Reference: Q2 alone",
    "ref_min_only": "Reference: minimum coverage alone",
}
SCORES = {"C_q1_min": ("q1", "c_min"), "D_q1_harm": ("q1", "c_harm"), "C2_q2_min": ("q2", "c_min"),
          "D2_q2_harm": ("q2", "c_harm"), "ref_q1_only": ("q1", None), "ref_q2_only": ("q2", None), "ref_min_only": (None, "c_min")}
PHASE2_SCORES = {"C2_q2_min": ("q2", "c_min"), "N_grouped": ("q_grouped", "c_min"), "N_archive_ref": ("q_archive_ref", "c_min"),
                 "ref_grouped_only": ("q_grouped", None)}
DESCRIBE = ["entry_id", "method", "resolution", "has_bound", "c_min", "c_harm", "q1", "q2", "rfree", "clashscore", "em_q_score"]


def add_scores(candidates: pd.DataFrame, metrics: pd.DataFrame, reference: pd.DataFrame) -> pd.DataFrame:
    """Join quality to candidates and add one column per score. Method and resolution come from the quality table."""
    out = candidates.drop(columns=["method", "resolution"]).merge(metrics, on="entry_id", how="left", validate="m:1")
    out["q1"] = quality.quality_overall(out)
    out["q2"] = quality.quality_with_resolution(out, reference)
    one = np.ones(len(out))
    for name, (q, c) in SCORES.items():
        out[name] = scoring.combined_score(out[q] if q else one, out[c] if c else one)
    return out


def select(scored: pd.DataFrame, tiers, em_margin: float, scores: dict = SCORES) -> pd.DataFrame:
    """One row per complex and strategy, with the selected assembly and all assemblies tied with it."""
    rows = []
    for cid, g in scored.groupby("complex_id"):
        current = g.loc[g.is_current, "assembly"].iloc[0]
        picks = {"A_current": (current, [current], "")}
        for name, bound in (("B_coverage_first", False), ("ref_coverage_first_bound", True)):
            pick, tier = scoring.coverage_first(g, tiers, bound, em_margin)
            picks[name] = (pick, [pick], tier)
        pick = scoring.existing_rule(g, False, em_margin)
        picks["ref_existing_no_bound"] = (pick, [pick], "")
        for name in scores:
            picks[name] = (*scoring.highest_score(g, name), "")
        rows += [{"complex_id": cid, "strategy": s, "selected": p, "tied": ";".join(t), "n_tied": len(t), "tier": tier,
                  "current": current, "n_unscored": int(g[s].isna().sum()) if s in scores else 0}
                 for s, (p, t, tier) in picks.items()]
    out = pd.DataFrame(rows)
    d = scored.set_index("assembly")[DESCRIBE]
    return out.join(d, on="selected").join(d.add_prefix("current_"), on="current")


def superior_alternatives(scored: pd.DataFrame, assembly: str) -> list[str]:
    """Same-method candidates at least as good on everything measured and clearly better on something.

    At least as good: c_min and c_harm no more than 0.02 lower, resolution and Q1 no worse. Clearly better: c_min
    higher by 0.10, resolution by 0.3 angstrom, or Q1 by 0.15.
    """
    x = scored[scored.assembly == assembly].iloc[0]
    o = scored[(scored.complex_id == x.complex_id) & (scored.method == x.method)]
    ok = (o.c_min >= x.c_min - 0.02) & (o.c_harm >= x.c_harm - 0.02) & (o.resolution <= x.resolution) & (o.q1 >= x.q1)
    better = (o.c_min >= x.c_min + 0.10) | (o.resolution <= x.resolution - 0.3) | (o.q1 >= x.q1 + 0.15)
    return o.loc[ok & better, "assembly"].tolist()


def annotate(selections: pd.DataFrame, scored: pd.DataFrame, severe: float) -> pd.DataFrame:
    """Add the kind of change, differences from the current representative and warning flags."""
    s = selections.copy()
    tied = [c in t.split(";") for c, t in zip(s.current, s.tied)]
    s["change"] = np.select([s.selected.isna(), s.selected == s.current, tied, s.entry_id == s.current_entry_id],
                            ["undecided", "retained", "tied_with_current", "same_entry"], "different_entry")
    for c in ("c_min", "c_harm", "q1", "q2", "resolution"):
        s[f"d_{c}"] = s[c] - s[f"current_{c}"]
    s["method_change"] = np.where(s.method == s.current_method, "", s.current_method + " > " + s.method)
    s["severe_incomplete"] = s.c_min < severe
    s["superior_alternative"] = [";".join(superior_alternatives(scored, a)) if isinstance(a, str) else "" for a in s.selected]
    flags = pd.DataFrame({
        "coverage loss >=10 points": s.d_c_min <= -0.10,
        "resolution worse >=1 A": s.d_resolution >= 1.0,
        "severely incomplete while a candidate has c_min >=0.8":
            s.severe_incomplete & (s.complex_id.map(scored.groupby("complex_id").c_min.max()) >= 0.8),
    })
    s["questionable"] = [";".join(flags.columns[r]) for r in flags.to_numpy()]
    return s


def summarise(s: pd.DataFrame) -> pd.DataFrame:
    """One row per strategy. Medians are over complexes whose representative materially changed."""
    rows = []
    for name in [k for k in STRATEGIES if k in set(s.strategy)]:
        g = s[s.strategy == name]
        ch = g[g.change.isin(["same_entry", "different_entry"])]
        same = ch[ch.method_change == ""]
        rows.append({
            "strategy": name, "complexes": len(g), "changed": len(ch), "to_same_entry": int((ch.change == "same_entry").sum()),
            "to_other_entry": int((ch.change == "different_entry").sum()), "tied_with_current": int((g.change == "tied_with_current").sum()),
            "c_min_up_5pt": int((ch.d_c_min >= 0.05).sum()), "c_min_down_5pt": int((ch.d_c_min <= -0.05).sum()),
            "median_d_c_min": ch.d_c_min.median(), "median_d_c_harm": ch.d_c_harm.median(), "median_d_q1": ch.d_q1.median(),
            "median_d_resolution_same_method": same.d_resolution.median(),
            "resolution_worse_0.5A": int((ch.d_resolution >= 0.5).sum()), "resolution_worse_1A": int((ch.d_resolution >= 1).sum()),
            "xray_to_em": int((ch.method_change == f"{scoring.XRAY} > {scoring.EM}").sum()),
            "em_to_xray": int((ch.method_change == f"{scoring.EM} > {scoring.XRAY}").sum()),
            "unbound_to_bound": int((ch.has_bound.astype(bool) & ~ch.current_has_bound.astype(bool)).sum()),
            "severely_incomplete": int(g.severe_incomplete.sum()), "superior_alternative": int((g.superior_alternative != "").sum()),
            "questionable": int((g.questionable != "").sum()), "mean_c_min": g.c_min.mean(), "mean_c_harm": g.c_harm.mean(),
            "median_resolution": g.resolution.median(), "median_q1": g.q1.median(),
        })
    return pd.DataFrame(rows)


def inspect_complex(complex_id: str, candidates: pd.DataFrame, chains: pd.DataFrame, selections: pd.DataFrame | None = None) -> pd.DataFrame:
    """All eligible candidates of a complex with chain coverage, available quality, scores and the strategies choosing each."""
    c = candidates[candidates.complex_id == complex_id].copy()
    if c.empty:
        raise KeyError(f"{complex_id} is not in the supplied candidate table")
    x = chains[chains.complex_id == complex_id].sort_values(["accession", "assembly_struct_asym_id"])
    text = x.accession + ":" + x.assembly_struct_asym_id + "=" + x.coverage.map("{:.2f}".format)
    c["chain_coverage"] = c.assembly.map(text.groupby(x.assembly).agg(" ".join))
    if selections is not None:
        p = selections[(selections.complex_id == complex_id) & ~selections.strategy.str.startswith("ref_")]
        c["selected_by"] = c.assembly.map(p.groupby("selected").strategy.agg(" ".join)).fillna("")
    keep = ["assembly", "selected_by", "method", "resolution", "has_bound", "c_min", "c_harm", "overall_quality", "geometry_quality",
            "data_quality", "rfree", "clashscore", "em_q_score", "q1", "q2", "C_q1_min", "D_q1_harm", "C2_q2_min", "D2_q2_harm",
            "chain_coverage"]
    if "q_grouped" in c:
        keep[-1:-1] = ["g", "e", "q_grouped", "N_grouped", "em_q_pct_abs", "em_q_pct_rel", "em_atom_inclusion", "r_gap", "missing", "incomplete"]
    return c[[k for k in keep if k in c]].sort_values("c_min", ascending=False, ignore_index=True)


def add_grouped_scores(scored: pd.DataFrame, evidence: pd.DataFrame, xray_reference: pd.DataFrame, archive_reference: pd.DataFrame) -> pd.DataFrame:
    """Join the evidence values and add the grouped quality, its parts and the scores in PHASE2_SCORES."""
    out = scored.merge(evidence, on="entry_id", how="left", validate="m:1")
    out = pd.concat([out, quality.grouped_quality(out, xray_reference)], axis=1)
    out["q_archive_ref"] = quality.grouped_quality(out, archive_reference).q_grouped
    for name, (q, c) in PHASE2_SCORES.items():
        out[name] = scoring.combined_score(out[q], out[c] if c else np.ones(len(out)))
    return out


def possible_winners(scored: pd.DataFrame, score: str = "N_grouped") -> dict[str, list[str]]:
    """Unscored candidates that would win their complex if every missing part had its best possible value."""
    out = {}
    for cid, g in scored.groupby("complex_id"):
        best = g[score].max()
        could = g[g[score].isna() & ~(g.q_upper * g.c_min <= best)]
        if len(could):
            out[cid] = could.assembly.tolist()
    return out


def method_contest(scored: pd.DataFrame, score: str = "N_grouped", quality_column: str = "q_grouped") -> pd.DataFrame:
    """For each complex with both methods, the best-scoring X-ray and cryo-EM candidate side by side."""
    rows = []
    for cid, g in scored.groupby("complex_id"):
        best = {}
        for label, method in (("xray", scoring.XRAY), ("em", scoring.EM)):
            m = g[g.method == method]
            pick = scoring.highest_score(m, score)[0] if len(m) else None
            if pick is not None:
                best[label] = m[m.assembly == pick].iloc[0]
        if len(best) == 2:
            row = {"complex_id": cid, "name": g["name"].iloc[0], "n_xray": int((g.method == scoring.XRAY).sum()), "n_em": int((g.method == scoring.EM).sum())}
            for label, r in best.items():
                row |= {f"{label}_{k}": r[k] for k in ("assembly", "resolution", "c_min", "g", "e")}
                row |= {f"{label}_quality": r[quality_column], f"{label}_score": r[score]}
            rows.append(row | {"em_to_xray_score": row["em_score"] / row["xray_score"], "em_to_xray_quality": row["em_quality"] / row["xray_quality"],
                               "em_to_xray_c_min": row["em_c_min"] / row["xray_c_min"]})
    return pd.DataFrame(rows)
