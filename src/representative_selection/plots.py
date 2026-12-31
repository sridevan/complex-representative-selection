"""Figures used by the notebooks and the report."""
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, MUTED, GRID = "#191919", "#666666", "#e6e6e6"
SEQUENTIAL = LinearSegmentedColormap.from_list("blue", ["#cce3fd", "#6aabf1", "#257de0", "#0e3d7e"])
plt.rcParams.update({"font.family": "sans-serif", "font.size": 10, "text.color": INK, "axes.labelcolor": MUTED, "xtick.color": MUTED,
                     "ytick.color": MUTED, "axes.edgecolor": GRID, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titlesize": 11, "axes.titlelocation": "left", "axes.axisbelow": True, "figure.facecolor": "white"})
SHORT = {"A_current": "A  Current", "B_coverage_first": "B  Coverage-first", "C_q1_min": "C  Q1 x minimum", "D_q1_harm": "D  Q1 x harmonic",
         "C2_q2_min": "C2  Q2 x minimum", "D2_q2_harm": "D2  Q2 x harmonic", "N_grouped": "N  Grouped x minimum",
         "P_additive": "P  Additive penalty", "M_shared": "M  Shared resolution x minimum"}
PHASE1 = ["A_current", "B_coverage_first", "C_q1_min", "D_q1_harm", "C2_q2_min", "D2_q2_harm"]
CROSS_METHOD = ["B_coverage_first", "C2_q2_min", "N_grouped", "P_additive", "M_shared"]
PHASE2 = ["A_current", "B_coverage_first", "C2_q2_min", "N_grouped"]


def _finish(fig, path):
    fig.tight_layout()
    if path:
        fig.savefig(path, dpi=160)
    return fig


def min_vs_harmonic(summary, path=None):
    """Minimum against harmonic coverage of the current representatives of heteromers."""
    d = summary[summary.kind == "heteromer"]
    fig, ax = plt.subplots(figsize=(5.6, 4.8))
    h = ax.hexbin(d.current_c_min, d.current_c_harm, gridsize=38, extent=(0, 1, 0, 1), bins="log", cmap=SEQUENTIAL, mincnt=1, linewidths=0.2)
    ax.plot([0, 1], [0, 1], color=MUTED, lw=1)
    ax.text(0.97, 0.90, "equal", color=MUTED, ha="right", va="top", rotation=40)
    ax.set(xlabel="Minimum core-chain coverage", ylabel="Harmonic mean core-chain coverage", xlim=(0, 1), ylim=(0, 1.01),
           title=f"Current representatives of {len(d):,} heteromers")
    c = fig.colorbar(h, ax=ax, label="Complexes (log scale)")
    c.outline.set_visible(False)
    return _finish(fig, path)


def disagreement_size(summary, path=None):
    """Share of complexes in which the two measures prefer different candidates, by size of the difference."""
    gap = np.maximum(summary.min_pick_c_min - summary.harm_pick_c_min, summary.harm_pick_c_harm - summary.min_pick_c_harm)
    levels = [("any difference", 0), (">= 2 points", 0.02), ("\u2265 5 points", 0.05)]
    fig, ax = plt.subplots(figsize=(6.4, 3.2))
    for k, (kind, color) in enumerate((("heteromer", BLUE), ("homomer", ORANGE))):
        m = summary.kind == kind
        v = [100 * (summary.disagree_min_vs_harm & (gap >= t) & m).sum() / m.sum() for _, t in levels]
        y = np.arange(3) + (k - 0.5) * 0.36
        ax.barh(y, v, height=0.32, color=color, label=f"{kind} ({m.sum():,})")
        for a, b in zip(y, v):
            ax.text(b + 0.06, a, f"{b:.1f}%" if b >= 0.1 else f"{b:.2f}%", va="center")
    ax.set_yticks(range(3), [n for n, _ in levels])
    ax.invert_yaxis()
    ax.grid(axis="x", color=GRID, lw=0.8)
    ax.set(xlabel="Complexes where the measures prefer different candidates (%)", xlim=(0, 6.2))
    ax.legend(frameon=False, loc="lower right")
    return _finish(fig, path)


def quality_by_method(metrics, path=None):
    """overall_quality against resolution for the benchmark entries."""
    fig, ax = plt.subplots(figsize=(6.2, 4.2))
    for method, color, label in (("x-ray diffraction", BLUE, "X-ray"), ("electron microscopy", ORANGE, "Cryo-EM")):
        d = metrics[(metrics.method == method) & metrics.overall_quality.notna()]
        ax.scatter(d.resolution, d.overall_quality, s=34, color=color, edgecolor="white", lw=0.8, label=f"{label} (n={len(d)}, median {d.overall_quality.median():.0f})")
    ax.grid(color=GRID, lw=0.8)
    ax.set(xlabel="Resolution (Å)", ylabel="PDBe overall_quality (0-100)", ylim=(0, 100), xlim=(1, 11.6))
    ax.legend(frameon=False)
    return _finish(fig, path)


def strategy_overview(summary, path=None, names=PHASE1):
    """Four outcome measures per strategy for the whole benchmark."""
    d = summary[summary.group == "all"].set_index("strategy").loc[names]
    panels = [("changed", "Representatives changed", "{:.0f}"), ("mean_c_min", "Mean minimum coverage", "{:.2f}"),
              ("severely_incomplete", "Selections with a chain below 50%", "{:.0f}"), ("resolution_worse_0.5A", "Resolution worse by >= 0.5 Å", "{:.0f}")]
    fig, axes = plt.subplots(1, 4, figsize=(12, 2.9), sharey=True)
    for ax, (column, title, fmt) in zip(axes, panels):
        ax.barh(range(len(d)), d[column], height=0.6, color=BLUE)
        for i, v in enumerate(d[column]):
            ax.text(v + d[column].max() * 0.03, i, fmt.format(v), va="center")
        ax.set_title(title, fontsize=10)
        ax.set_xlim(0, d[column].max() * 1.2)
        ax.set_xticks([])
        ax.spines["bottom"].set_visible(False)
    axes[0].set_yticks(range(len(d)), [SHORT[n] for n in names])
    axes[0].invert_yaxis()
    return _finish(fig, path)


def coverage_resolution_tradeoff(selections, strategies=("B_coverage_first", "C_q1_min", "C2_q2_min"), path=None):
    """Change in minimum coverage and resolution for each complex whose representative changed."""
    fig, axes = plt.subplots(1, len(strategies), figsize=(4 * len(strategies), 3.9), sharex=True, sharey=True)
    for ax, name in zip(np.atleast_1d(axes), strategies):
        d = selections[(selections.strategy == name) & selections.change.isin(["same_entry", "different_entry"])]
        for same, color, label in ((True, BLUE, "same method"), (False, ORANGE, "method changes")):
            g = d[(d.method == d.current_method) == same]
            ax.scatter(g.d_resolution, g.d_c_min, s=40, color=color, edgecolor="white", lw=0.8, label=label)
        ax.axhline(0, color=MUTED, lw=0.8)
        ax.axvline(0, color=MUTED, lw=0.8)
        ax.grid(color=GRID, lw=0.8)
        ax.set_title(f"{SHORT[name]} ({len(d)} changed)")
        ax.set_xlabel("Resolution change (Å), right is worse")
    np.atleast_1d(axes)[0].set_ylabel("Change in minimum coverage")
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.legend(*np.atleast_1d(axes)[0].get_legend_handles_labels(), frameon=False, ncol=2, loc="upper left")
    if path:
        fig.savefig(path, dpi=160)
    return fig


def evidence_by_method(entries, path=None):
    """Experimental-evidence value against resolution for the benchmark entries."""
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    for method, color, label in (("x-ray diffraction", BLUE, "X-ray"), ("electron microscopy", ORANGE, "Cryo-EM")):
        d = entries[(entries.method == method) & entries.e.notna()]
        ax.scatter(d.resolution, d.e, s=34, color=color, edgecolor="white", lw=0.8, label=f"{label} (n={len(d)})")
    ax.grid(color=GRID, lw=0.8)
    ax.set(xlabel="Resolution (Å)", ylabel="Experimental evidence, E", xlim=(1, 11.6), ylim=(0, 1.02))
    ax.legend(frameon=False)
    return _finish(fig, path)


def method_contest(contest, path=None, cap=100):
    """Best cryo-EM score divided by best X-ray score for each complex with both methods, for two scores."""
    order = contest[contest.score == "N_grouped"].sort_values("em_to_xray_score").complex_id.tolist()
    fig, ax = plt.subplots(figsize=(7.4, 4.6))
    for score, color, offset in (("C2_q2_min", BLUE, -0.14), ("N_grouped", ORANGE, 0.14)):
        d = contest[contest.score == score].set_index("complex_id").loc[order].em_to_xray_score
        y = np.arange(len(d)) + offset
        ax.scatter(d.clip(upper=cap), y, s=44, color=color, edgecolor="white", lw=0.8, label=SHORT[score], zorder=3)
        for value, height in zip(d, y):
            if value > cap:
                ax.text(cap * 1.18, height + offset, f"{value:,.0f}", va="center", fontsize=8)
    ax.axvline(1, color=MUTED, lw=1)
    ax.set_xscale("log")
    ax.set_xlim(0.15, cap * 3)
    ax.set_xticks([0.25, 0.5, 1, 2, 5, 10, 100], ["0.25", "0.5", "1", "2", "5", "10", f"{cap}+"])
    ax.minorticks_off()
    ax.set_yticks(range(len(order)), order)
    ax.grid(axis="x", color=GRID, lw=0.8)
    ax.set_xlabel("Best cryo-EM score / best X-ray score (log scale). Above 1, cryo-EM is selected")
    ax.legend(frameon=False, ncol=2, loc="lower left", bbox_to_anchor=(0, 1))
    return _finish(fig, path)


def same_resolution_preference(table, path=None, minimum=20):
    """How often a cryo-EM entry outscores an X-ray entry of the same resolution band, for bands with enough of both."""
    t = table[(table.n_xray >= minimum) & (table.n_em >= minimum)]
    fig, ax = plt.subplots(figsize=(7.2, 3.8))
    x = np.arange(len(t))
    series = (("N_grouped", "N  Grouped", ORANGE, "-"), ("C2_q2_min", "C2  Q2", MUTED, "-"), ("P_additive", "P  Additive", AQUA, "-"),
              ("M_shared", "M  Shared resolution", BLUE, "-"), ("molprobity_only", "MolProbity score only", MUTED, ":"))
    for column, label, color, style in series:
        ax.plot(x, 100 * t[column], color=color, lw=2, ls=style, marker="o", ms=6, label=label)
    ax.axhline(50, color=INK, lw=1)
    ax.text(x[-1] + 0.4, 51, "no preference", ha="right", va="bottom", color=MUTED)
    ax.set_xticks(x, [f"{r.resolution} \u00c5\n{r.n_em} EM, {r.n_xray} X-ray" for r in t.itertuples()])
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.set(ylim=(40, 101), xlim=(-0.2, len(t) - 0.55), ylabel="Cryo-EM entry scores higher (%)", title="Calibration sample, coverage ignored")
    ax.legend(frameon=False, loc="upper left", bbox_to_anchor=(1.01, 1))
    return _finish(fig, path)


def cross_method_overview(summary, group="new", path=None):
    """Outcome counts of each approach in one group of complexes."""
    t = summary[summary.group == group].set_index("strategy").loc[CROSS_METHOD]
    panels = (("xray_to_em", "X-ray replaced by cryo-EM"), ("c_min_up_5pt", "Coverage up \u2265 5 points"),
              ("resolution_worse_0.5A", "Resolution worse \u2265 0.5 \u00c5"), ("switch_no_benefit", "Unsupported method switch"))
    fig, axes = plt.subplots(1, 4, figsize=(12, 2.9), sharey=True)
    for ax, (column, title) in zip(axes, panels):
        ax.barh(range(len(t)), t[column], height=0.62, color=BLUE)
        for y, v in enumerate(t[column]):
            ax.text(v + 1, y, int(v), va="center")
        ax.set(xlim=(0, 88), title=title, xlabel=f"Complexes (of {int(t.complexes.iloc[0])})")
        ax.grid(axis="x", color=GRID, lw=0.8)
    axes[0].set_yticks(range(len(t)), [SHORT[k] for k in t.index])
    axes[0].invert_yaxis()
    return _finish(fig, path)


FINAL = {"Q2": "Q2", "M_partial_fallback": "M original", "M_rfree_fallback": "M simplified"}


def missing_by_period(table, path=None):
    """Share of X-ray entries without complete fit evidence, and without any score after recovery, by deposition period."""
    fig, ax = plt.subplots(figsize=(7, 3.6))
    x = np.arange(len(table))
    for k, (column, label, color) in enumerate((("incomplete", "Incomplete in the official percentiles", ORANGE), ("unscored_after_recovery", "No fit evidence after recovery", BLUE))):
        v = 100 * table[column]
        ax.bar(x + (k - 0.5) * 0.38, v, width=0.34, color=color, label=label)
        for a, b in zip(x, v):
            ax.text(a + (k - 0.5) * 0.38, b + 1.5, f"{b:.0f}" if b >= 1 or b == 0 else "<1", ha="center")
    ax.set_xticks(x, [f"{r.deposited}\nn={r.entries:,}" for r in table.itertuples()])
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.set(ylim=(0, 110), ylabel="X-ray entries (%)", xlabel="Deposition period")
    ax.legend(frameon=False, loc="upper right")
    return _finish(fig, path)


def final_overview(summary, group="mixed", path=None, names=FINAL):
    """Outcome counts of several strategies in one group. `names` maps strategies to labels."""
    t = summary[summary.group == group].set_index("strategy").loc[list(names)]
    panels = (("coverage_better", "Coverage up \u2265 5 points"), ("xray_to_em", "X-ray replaced by cryo-EM"), ("resolution_worse", "Resolution worse \u2265 0.3 \u00c5"),
              ("no_gain", "Changed, nothing better"), ("resolution_worse_1A_no_coverage_gain", "\u2265 1 \u00c5 worse, no coverage gain"))
    fig, axes = plt.subplots(1, len(panels), figsize=(14, 2.3), sharey=True)
    for ax, (column, title) in zip(axes, panels):
        ax.barh(range(len(t)), t[column], height=0.6, color=BLUE)
        for y, v in enumerate(t[column]):
            ax.text(v + t[column].max() * 0.02, y, int(v), va="center")
        ax.set_title(title, fontsize=10)
        ax.set_xlim(0, t[column].max() * 1.18)
        ax.set_xticks([])
        ax.spines["bottom"].set_visible(False)
    axes[0].set_yticks(range(len(t)), list(names.values()))
    axes[0].invert_yaxis()
    return _finish(fig, path)


def margin_effect(table, strategy="M_rfree_fallback", path=None):
    """Effect of a minimum relative improvement, as a share of the value without one."""
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.3), sharey=True)
    for ax, (group, title) in zip(axes, (("mixed", "Both methods"), ("xray_only", "X-ray only (sample)"), ("em_only", "Cryo-EM only (sample)"))):
        t = table[(table.strategy == strategy) & (table.group == group)].sort_values("margin")
        for column, label, color in (("coverage_better", "Coverage gains kept", BLUE), ("changed", "Representatives changed", MUTED), ("no_gain", "Changes with nothing better", ORANGE)):
            ax.plot(100 * t.margin, 100 * t[column] / t[column].iloc[0], color=color, lw=2, marker="o", ms=6, label=label)
        ax.set(title=title, xlabel="Minimum improvement (%)", ylim=(0, 105))
        ax.grid(axis="y", color=GRID, lw=0.8)
    axes[0].set_ylabel("Share of the value\nwithout a minimum (%)")
    axes[2].legend(frameon=False, loc="upper left", bbox_to_anchor=(1.01, 1))
    return _finish(fig, path)


RAW = {"Q2": "Q2", "M_rfree_fallback": "M simplified", "raw_ratio": "Raw score"}


def equal_resolution_preference(table, path=None):
    """Preference for cryo-EM at equal resolution, coverage ignored, for the raw score and simplified M."""
    fig, ax = plt.subplots(figsize=(7, 3.6))
    x = np.arange(len(table))
    ax.axhline(50, color=MUTED, lw=1, ls="--")
    for column, label, color in (("raw_score", "Raw score", BLUE), ("M_simplified", "M simplified", ORANGE), ("raw_fit_only", "Raw score, fit term only", MUTED)):
        ax.plot(x, 100 * table[column], color=color, lw=2, marker="o", ms=6, label=label)
    ax.set_xticks(x, [r.resolution.replace("-", "\u2013") + " \u00c5" for r in table.itertuples()])
    ax.set(ylim=(30, 100), ylabel="Cryo-EM entry preferred (%)", xlabel="Resolution of both entries")
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.legend(frameon=False, loc="upper right")
    return _finish(fig, path)


def score8_response(grid, path=None):
    """Response of the raw score and of the score 8 adaptation to coverage and to resolution, all else equal."""
    fig, axes = plt.subplots(2, 2, figsize=(9, 5.4), sharex="col")
    for col, (changed, label, scale) in enumerate((("c_min", "Lowest core-chain coverage (%)", 100), ("resolution", "Resolution (\u00c5)", 1))):
        for row, (column, title) in enumerate((("S", "Raw score S"), ("score8_adaptation", "Score 8 adaptation"))):
            ax = axes[row, col]
            for name, color in (("X-ray", BLUE), ("cryo-EM", ORANGE)):
                t = grid[(grid.changed == changed) & (grid.structure == name)]
                ax.plot(scale * t.value, t[column], color=color, lw=2, marker="o", ms=6, label={"X-ray": "X-ray, 2.0 \u00c5", "cryo-EM": "Cryo-EM, 3.0 \u00c5"}[name] if col == 0 else name)
            ax.grid(axis="y", color=GRID, lw=0.8)
            ax.set_title(title, fontsize=10)
            if column != "S":
                ax.axhline(0, color=MUTED, lw=1)
                ax.set_xlabel(label)
            else:
                ax.set_ylim(0, grid[grid.changed == changed][column].max() * 1.1)
    axes[0, 0].legend(frameon=False)
    return _finish(fig, path)


RECONCILED = {"current": "Current", "coverage_first": "Coverage-first", "score8_mean": "Mean score 8", "M_simplified": "M simplified", "S": "S alone", "S+policy_v2": "S with policy"}


def reconciled_overview(summary, group="mixed", path=None):
    """Outcome counts on the candidates that every method can rank. The current representative has no change counts."""
    t = summary[summary.set == group].set_index("strategy").loc[list(RECONCILED)]
    panels = (("coverage_better", "Coverage up \u2265 5 points"), ("coverage_worse", "Coverage down \u2265 5 points"), ("below_50pct_despite_50pct", "Below 50% coverage,\nbetter available"),
              ("resolution_worse", "Resolution worse \u2265 0.3 \u00c5"), ("no_gain", "Changed, nothing better"))
    fig, axes = plt.subplots(1, len(panels), figsize=(14, 3.1), sharey=True)
    for ax, (column, title) in zip(axes, panels):
        colors = [BLUE if k == "S+policy_v2" else ORANGE if k == "score8_mean" else "#b8b8b8" for k in t.index]
        ax.barh(range(len(t)), t[column].fillna(0), height=0.6, color=colors)
        for y, v in enumerate(t[column]):
            ax.text((0 if np.isnan(v) else v) + t[column].max() * 0.03, y, "\u2013" if np.isnan(v) else int(v), va="center")
        ax.set_title(title, fontsize=10)
        ax.set_xlim(0, t[column].max() * 1.2)
        ax.set_xticks([])
        ax.spines["bottom"].set_visible(False)
    axes[0].set_yticks(range(len(t)), list(RECONCILED.values()))
    axes[0].invert_yaxis()
    return _finish(fig, path)


def replacement_effect(table, path=None):
    """Representatives of mixed-method complexes that change, with and without the replacement rule."""
    t = table[table.group == "mixed"].pivot(index="test", columns="margin", values="changes")
    t = t.loc[[*[i for i in t.index if i.startswith("entries")], *[i for i in t.index if i.startswith("values")]]]
    fig, ax = plt.subplots(figsize=(8.5, 3.4))
    x = np.arange(len(t))
    for k, (margin, label, color) in enumerate(((False, "Always take the best score", ORANGE), (True, "Replace only if 10% better", BLUE))):
        ax.bar(x + (k - 0.5) * 0.38, t[margin], width=0.34, color=color, label=label)
        for a, b in zip(x, t[margin]):
            ax.text(a + (k - 0.5) * 0.38, b + 2, int(b), ha="center")
    ax.set_xticks(x, [i.replace("entries of ", "").replace(" added", "\nentries added").replace("values from the other source", "other official\nsource") for i in t.index])
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.set(ylabel="Representatives that change", ylim=(0, t.to_numpy().max() * 1.3))
    ax.legend(frameon=False, loc="upper right", ncols=2)
    return _finish(fig, path)


KINDS = ("monomer", "homomer", "heteromer")
LARGE = {"current": "Current", "coverage_first": "Coverage-first", "score8_mean": "Score 8", "M_simplified": "M simplified", "S": "S alone", "S+policy_v2": "S with policy"}
_COLOR = {"score8_mean": ORANGE, "S+policy_v2": BLUE}


def large_overview(estimates, path=None):
    """Estimated share of complexes per type, with 95% intervals, on the matched candidates."""
    t = estimates[(estimates.set == "matched") & (estimates.against == "current")]
    panels = (("below_50_better_available", "Below 50% coverage,\nbetter available"), ("coverage_up_5", "Coverage up\n\u2265 5 points"), ("coverage_down_5", "Coverage down\n\u2265 5 points"), ("resolution_worse_0.3", "Resolution worse\n\u2265 0.3 \u00c5"), ("nothing_better", "Changed,\nnothing better"))
    fig, axes = plt.subplots(3, len(panels), figsize=(13, 7), sharey=True, sharex="col")
    for i, kind in enumerate(KINDS):
        for j, (measure, title) in enumerate(panels):
            ax, v = axes[i, j], t[(t.domain == kind) & (t.measure == measure)].set_index("strategy")
            for y, k in enumerate(LARGE):
                r, color = v.loc[k], _COLOR.get(k, "#8c8c8c")
                if k == "current" and measure != "below_50_better_available":
                    continue
                ax.plot([100 * r.low, 100 * r.high], [y, y], color=color, lw=2)
                ax.plot(100 * r.share, y, "o", color=color, ms=7)
            ax.grid(axis="x", color=GRID, lw=0.8)
            if i == 0:
                ax.set_title(title, fontsize=10)
            top = 100 * t[t.domain.isin(KINDS) & (t.measure == measure) & t.strategy.isin(LARGE)].high.max()
            ax.set_xlim(-0.03 * top, 1.06 * top)
        axes[i, 0].set_ylabel(kind.capitalize() + "s", color=INK, fontsize=11)
    axes[0, 0].set_yticks(range(len(LARGE)), list(LARGE.values()))
    axes[0, 0].invert_yaxis()
    fig.supxlabel("Share of complexes (%), estimate and 95% interval", fontsize=10, color=MUTED)
    return _finish(fig, path)


def monomer_choices(cases, path=None):
    """Coverage of the two choices where stored score 8 and S select different monomer assemblies."""
    t = cases[(cases.kind == "monomer")]
    fig, axes = plt.subplots(1, 2, figsize=(9, 4.4), sharex=True, sharey=True)
    for ax, (sign, color) in zip(axes, (("all negative", ORANGE), ("other", BLUE))):
        v = t[(t.score8_signs == "all negative") == (sign == "all negative")]
        ax.plot([0, 100], [0, 100], color=MUTED, lw=1)
        ax.scatter(100 * v.c_min_b, 100 * v.c_min_a, s=18, color=color, alpha=0.55, linewidths=0)
        ax.set_title(("Every stored score is negative" if sign == "all negative" else "At least one positive score") + f" (n = {len(v)})", fontsize=10)
        ax.set(xlabel="Coverage of the structure S selects (%)", xlim=(-2, 102), ylim=(-2, 102), aspect="equal")
        ax.grid(color=GRID, lw=0.8)
    axes[0].set_ylabel("Coverage of the structure\nscore 8 selects (%)")
    return _finish(fig, path)


def coverage_for_resolution(changes, strategy="S+policy_v2", path=None):
    """Change in coverage and resolution of each replaced representative."""
    t = changes[changes.strategy == strategy].dropna(subset=["d_resolution"])
    fig, axes = plt.subplots(1, 3, figsize=(12, 4), sharex=True, sharey=True)
    for ax, kind in zip(axes, KINDS):
        v = t[t.kind == kind]
        out = int((v.d_resolution.abs() > 6).sum())
        ax.axhline(0, color=MUTED, lw=1)
        ax.axvline(0, color=MUTED, lw=1)
        ax.scatter(v.d_resolution, 100 * v.d_c_min, s=16, color=BLUE, alpha=0.5, linewidths=0)
        ax.set_title(f"{kind.capitalize()}s (n = {len(v)}{f', {out} outside the axis' if out else ''})", fontsize=10)
        ax.set(xlabel="Change in resolution (\u00c5)\n\u2190 better     worse \u2192", xlim=(-6, 6), ylim=(-105, 105))
        ax.grid(color=GRID, lw=0.8)
    axes[0].set_ylabel("Change in lowest\ncore-chain coverage (points)")
    return _finish(fig, path)


def conflict_choices(table, path=None):
    """Which candidate each strategy selects when the most complete and the best-resolved ones differ."""
    parts = (("most complete", "Close to the most complete", BLUE), ("both", "Close to both", "#9fc5f3"), ("neither", "Close to neither", "#d0d0d0"), ("best resolved", "Close to the best resolved", ORANGE))
    fig, axes = plt.subplots(1, 3, figsize=(13, 3.7), sharey=True)
    for ax, kind in zip(axes, KINDS):
        v = table[table.kind == kind].pivot(index="strategy", columns="near", values="complexes").reindex(list(LARGE)).fillna(0)
        n, left = v.sum(axis=1), np.zeros(len(v))
        for k, label, color in parts:
            share = (100 * v.get(k, 0) / n).to_numpy()
            ax.barh(range(len(v)), share, left=left, height=0.62, color=color, edgecolor="white", linewidth=1.5, label=label)
            for y, (s, start) in enumerate(zip(share, left)):
                if s >= 9:
                    ax.text(start + s / 2, y, f"{s:.0f}", ha="center", va="center", color="white" if k in ("most complete",) else INK, fontsize=9)
            left += share
        ax.set_title(f"{kind.capitalize()}s (n = {int(n.iloc[0])})", fontsize=10)
        ax.set(xlim=(0, 100), xlabel="Complexes (%)")
    axes[0].set_yticks(range(len(LARGE)), list(LARGE.values()))
    axes[0].invert_yaxis()
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, frameon=False, loc="upper center", ncols=4)
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    if path:
        fig.savefig(path, dpi=160)
    return fig
