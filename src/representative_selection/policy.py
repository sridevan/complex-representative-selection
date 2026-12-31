"""Selection rules around the raw-metric score. Each rule is separate, and none changes a score.

1. eligible        resolution safeguard: which candidates may be selected
2. select          highest score among eligible candidates, or coverage-first if an unscored candidate could win or nothing is scored
3. keep_current    replacement rule: the current representative stays unless the new score is better by a relative margin

Input rows are candidate assemblies with complex_id, assembly, method, resolution, is_current, has_bound, c_min, g and fit_value.
"""
import numpy as np
import pandas as pd

from . import raw_metrics as rm
from .scoring import coverage_first, existing_rule

LIMITS = {"c_min": (0, 1), "g": (0, 1), "fit_value": (-1, 1)}


def input_problems(t: pd.DataFrame) -> pd.Series:
    """Why a row cannot be scored: missing or impossible measurements, separated by ';'. Empty if it can."""
    out = pd.Series("", index=t.index)
    d = t.resolution
    out = out.mask(d.isna(), out + "resolution missing;").mask(d <= 0, out + "resolution not positive;").mask(np.isinf(d), out + "resolution infinite;")
    for name, (low, high) in LIMITS.items():
        out = out.mask(t[name].isna(), out + f"{name} missing;").mask((t[name] < low) | (t[name] > high), out + f"{name} out of range;")
    return out.str.rstrip(";")


def score(t: pd.DataFrame, w: dict) -> pd.Series:
    """Raw-metric score, missing for rows with an input problem. Zero coverage gives zero."""
    return rm.ratio_score(t, w).where(input_problems(t) == "")


def eligible(t: pd.DataFrame, rule: str, limit: float | None = None, good: float = 4.0, scored: pd.Series | None = None) -> pd.Series:
    """Candidates that may be selected. If a rule leaves none in a complex, all its candidates stay eligible.

    none         every candidate
    absolute     resolution at `limit` or better
    conditional  as absolute, but only in complexes with a candidate at `good` or better
    relative     at most `limit` angstrom worse than the best resolution in the complex
    With `scored`, only candidates marked true count as the good alternative of the conditional rule.
    Candidates without a resolution are never removed; they cannot be scored.
    """
    if rule == "none":
        return pd.Series(True, index=t.index)
    d = t.resolution.where(t.resolution > 0)
    best = d.groupby(t.complex_id).transform("min")
    if rule == "relative":
        ok = ~(d > best + limit)
    elif rule in ("absolute", "conditional"):
        ok = ~(d > limit)
        if rule == "conditional":
            alternative = best if scored is None else d.where(scored).groupby(t.complex_id).transform("min")
            ok |= ~(alternative <= good)
    else:
        raise ValueError(f"unknown rule {rule}")
    scorable = ok & d.notna()
    return ok | ~scorable.groupby(t.complex_id).transform("any")


def _coverage_first(g: pd.DataFrame, tiers, em_margin: float) -> str:
    return coverage_first(g, tiers, False, em_margin)[0] or existing_rule(g, False, em_margin)


def select(t: pd.DataFrame, w: dict, best_fit: dict, tiers, em_margin: float, ok: pd.Series | None = None, fallback: bool = True) -> pd.DataFrame:
    """Selected assembly per complex and whether coverage-first decided."""
    x = t if ok is None else t[ok]
    s = score(x, w)
    won = rm.choose(x, s)
    ids = pd.Index(sorted(t.complex_id.unique()), name="complex_id")
    unsure = rm.unreliable(x, s, rm.ratio_score(rm.best_case(x, best_fit), w)).reindex(ids)
    if not fallback:
        unsure = won.reindex(ids).isna()
    first = pd.Series({c: _coverage_first(g, tiers, em_margin) for c, g in x[x.complex_id.isin(ids[unsure])].groupby("complex_id")}, dtype=object)
    return pd.DataFrame({"selected": won.reindex(ids).where(~unsure, first.reindex(ids)), "used_fallback": unsure})


def keep_current(selected: pd.Series, t: pd.DataFrame, s: pd.Series, margin: float, ok: pd.Series | None = None, used_fallback: pd.Series | None = None) -> pd.Series:
    """Apply the replacement rule. It does not protect a current representative that the safeguard excludes, nor a fallback decision."""
    x = t.assign(s=s, ok=True if ok is None else ok).set_index("assembly")
    current = t[t.is_current].set_index("complex_id").assembly.reindex(selected.index)
    new, old = selected.map(x.s), current.map(x.s)
    keep = current.notna() & current.map(x.ok).eq(True) & new.notna() & old.notna() & (new < old * (1 + margin))
    if used_fallback is not None:
        keep &= ~used_fallback
    return selected.where(~keep, current)


def keep_unscored_current(selected: pd.Series, t: pd.DataFrame, s: pd.Series, ok: pd.Series) -> pd.Series:
    """Sensitivity variant, not part of the policy: a current representative without a score stays, unless the safeguard excludes it."""
    x = t.assign(s=s, ok=ok).set_index("assembly")
    current = t[t.is_current].set_index("complex_id").assembly.reindex(selected.index)
    keep = current.notna() & current.map(x.s).isna() & current.map(x.ok).eq(True)
    return selected.where(~keep, current)
