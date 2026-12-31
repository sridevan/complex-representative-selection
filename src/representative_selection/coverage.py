"""Assembly-level aggregation of core-chain structural coverage.

Coverage is a fraction (0-1). Zero is a real value; NaN means unknown, and any unknown chain makes the
assembly value unknown.
"""
import numpy as np
import pandas as pd

ASSEMBLY_KEY = ["entry_id", "assembly_id"]


def minimum_coverage(values) -> float:
    """Coverage of the least complete chain."""
    v = np.asarray(values, dtype=float)
    return float("nan") if v.size == 0 or np.isnan(v).any() else float(v.min())


def harmonic_coverage(values) -> float:
    """Harmonic mean of chain coverage; 0 if any chain is 0."""
    v = np.asarray(values, dtype=float)
    if v.size == 0 or np.isnan(v).any():
        return float("nan")
    return 0.0 if (v == 0).any() else float(v.size / (1.0 / v).sum())


def _harmonic_by(frame: pd.DataFrame, keys: list[str], column: str) -> pd.Series:
    x = frame[column].to_numpy(dtype=float)
    with np.errstate(divide="ignore"):
        inverse = 1.0 / x  # 1/0 = inf, so a zero chain gives n/inf = 0
    g = pd.DataFrame({"inv": inverse, "bad": np.isnan(x)}).groupby([frame[k].to_numpy() for k in keys], sort=False)
    out = g.inv.size() / g.inv.sum(min_count=1)
    return out.mask(g.bad.any())


def aggregate(chains: pd.DataFrame) -> pd.DataFrame:
    """One row per assembly from one row per physical core chain (entry_id, assembly_id, accession, coverage).

    c_min and c_harm are the primary measures. c_mean and c_geom are references. c_harm_acc is the
    accession-balanced sensitivity check: the harmonic mean over accessions of each accession's harmonic mean.
    """
    if ((chains.coverage < 0) | (chains.coverage > 1)).any():
        raise ValueError("coverage must lie in [0, 1]")
    keys = [chains[k] for k in ASSEMBLY_KEY]
    g = chains.groupby(ASSEMBLY_KEY, sort=False)
    unknown = chains.coverage.isna().groupby(keys, sort=False).any()
    with np.errstate(divide="ignore"):
        logs = np.log(chains.coverage)
    out = pd.DataFrame({
        "n_core_chains": g.size(),
        "n_accessions": g.accession.nunique(),
        "c_min": g.coverage.min(),
        "c_max": g.coverage.max(),
        "c_mean": g.coverage.mean(),
        "c_geom": np.exp(logs.groupby(keys, sort=False).mean()),
    })
    out["c_harm"] = _harmonic_by(chains, ASSEMBLY_KEY, "coverage")
    by_acc = _harmonic_by(chains, ASSEMBLY_KEY + ["accession"], "coverage").rename("c")
    by_acc = by_acc.rename_axis(ASSEMBLY_KEY + ["accession"]).reset_index()
    out["c_harm_acc"] = _harmonic_by(by_acc, ASSEMBLY_KEY, "c").rename_axis(ASSEMBLY_KEY)
    out.loc[unknown, ["c_min", "c_max", "c_mean", "c_geom", "c_harm", "c_harm_acc"]] = np.nan
    return out.reset_index()


def top_sets(frame: pd.DataFrame, column: str, tolerance: float = 1e-6) -> pd.Series:
    """Set of assemblies per complex whose value is within tolerance of the best."""
    best = frame.groupby("complex_id")[column].transform("max")
    hit = frame[(best - frame[column]) <= tolerance]
    return hit.groupby("complex_id").assembly.agg(frozenset)
