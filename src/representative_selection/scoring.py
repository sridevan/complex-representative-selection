"""Scores and selection strategies.

Input rows are candidate assemblies with: complex_id, assembly, entry_id, method, resolution, has_bound, is_current,
c_min, c_harm and a 0-1 quality column. A strategy returns one assembly per complex, or None if it cannot decide.
"""
import numpy as np
import pandas as pd

from .quality import EM, XRAY


def combined_score(quality, coverage):
    """Quality x coverage. Both inputs must lie in 0-1; missing input gives a missing score."""
    q, c = np.asarray(quality, dtype=float), np.asarray(coverage, dtype=float)
    for name, v in (("quality", q), ("coverage", c)):
        if ((v < 0) | (v > 1)).any():
            raise ValueError(f"{name} must lie in [0, 1]")
    return q * c


def _assembly_order(assembly: str):
    entry, number = assembly.rsplit("_", 1)
    return entry, int(number) if number.isdigit() else 10**9, number


def _resolution(value, digits: int | None = None) -> float:
    if value is None or pd.isna(value):
        return float("inf")
    return round(float(value), digits) if digits is not None else float(value)


def existing_rule(candidates: pd.DataFrame, bound_preference: bool, em_margin: float = 0.5) -> str:
    """The existing production ranking, with its bound-macromolecule preference optional."""
    rows = candidates.to_dict("records")
    if bound_preference:
        rows = [r for r in rows if not r["has_bound"]] or rows

    def rank(r):
        res = _resolution(r["resolution"], 2)
        return np.isinf(res), not (np.isfinite(res) and r["method"] == XRAY), res, r["assembly"]

    best = min(rows, key=rank)
    if best["method"] == XRAY and np.isfinite(_resolution(best["resolution"])):
        em = [r for r in rows if r["method"] == EM and np.isfinite(_resolution(r["resolution"]))]
        if em:
            top = min(em, key=lambda r: (_resolution(r["resolution"], 2), r["assembly"]))
            if round(_resolution(best["resolution"], 2) - _resolution(top["resolution"], 2), 2) >= em_margin:
                best = top
    return best["assembly"]


def coverage_first(candidates: pd.DataFrame, tiers=(0.85, 0.80), bound_preference: bool = False,
                   em_margin: float = 0.5) -> tuple[str | None, str]:
    """First tier with a candidate whose c_min reaches it, ranked by the existing rule; else the current choice."""
    for tier in tiers:
        pool = candidates[candidates.c_min >= tier]
        if len(pool):
            return existing_rule(pool, bound_preference, em_margin), f"tier_{round(tier * 100)}"
    current = candidates.loc[candidates.is_current, "assembly"]
    return (current.iloc[0] if len(current) else None), "fallback_current"


def highest_score(candidates: pd.DataFrame, column: str, tolerance: float = 1e-6) -> tuple[str | None, list[str]]:
    """Best-scoring assembly and all assemblies tied with it.

    Ties are broken by resolution, then assembly ID. Assemblies without a score cannot be selected.
    """
    scored = candidates[candidates[column].notna()]
    if scored.empty:
        return None, []
    tied = scored[scored[column] >= scored[column].max() - tolerance].to_dict("records")
    best = min(tied, key=lambda r: (_resolution(r["resolution"]), _assembly_order(r["assembly"])))
    return best["assembly"], [r["assembly"] for r in tied]
