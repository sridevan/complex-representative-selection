"""Stratified random sampling of complexes, and estimates that respect the design."""
import numpy as np
import pandas as pd

from .quality import EM, XRAY


def method_group(methods) -> str:
    """xray, em, mixed (both, possibly with others) or other (any remaining or unknown method)."""
    m = {k for k in methods if isinstance(k, str)}
    if {XRAY, EM} <= m:
        return "mixed"
    known = len(m) == len(set(methods))
    return "xray" if known and m == {XRAY} else "em" if known and m == {EM} else "other"


def describe(candidates: pd.DataFrame, classes, varied: float) -> pd.DataFrame:
    """Properties used for stratification, one row per complex. No quality value or score is read."""
    g = candidates.groupby("complex_id")
    out = g.agg(kind=("kind", "first"), n_candidates=("assembly", "size"), low=("c_min", "min"), high=("c_min", "max"))
    out["method_group"] = g.method.agg(method_group)
    low, high = classes
    out["candidate_class"] = np.select([out.n_candidates <= low, out.n_candidates <= high], [f"{low}", f"{low + 1}-{high}"], f"{high + 1}+")
    out["coverage_varies"] = (out.high - out.low >= varied).map({True: "varied", False: "similar"})
    return out.drop(columns=["low", "high"])


def strata(d: pd.DataFrame, smallest: int) -> pd.Series:
    """Stratum label. Cells smaller than `smallest` are joined within complex type and method group."""
    cell = d.kind + "/" + d.method_group + "/" + d.candidate_class + "/" + d.coverage_varies
    small = cell.map(cell.value_counts()) < smallest
    return cell.where(~small, d.kind + "/" + d.method_group + "/joined")


def allocate(sizes: pd.Series, total: int) -> pd.Series:
    """Proportional allocation with the largest-remainder method; at least one per stratum."""
    exact = sizes * total / sizes.sum()
    n = np.floor(exact).astype(int)
    order = (exact - n).sort_values(ascending=False, kind="stable").index
    n[order[: total - n.sum()]] += 1
    return n.clip(lower=1)


def draw(d: pd.DataFrame, fraction: float, seed: int) -> pd.DataFrame:
    """Sampled complexes with stratum size, sample size and weight. Each complex type gets `fraction` of its complexes."""
    rng, parts = np.random.default_rng(seed), []
    for kind in ("monomer", "homomer", "heteromer"):
        v = d[d.kind == kind]
        sizes = v.stratum.value_counts().sort_index()
        n = allocate(sizes, round(len(v) * fraction + 1e-9))
        for name in sizes.index:
            ids = np.sort(v.index[v.stratum == name].to_numpy(dtype=str))
            chosen = np.sort(rng.choice(ids, size=n[name], replace=False))
            parts.append(d.loc[chosen].assign(stratum_size=sizes[name], stratum_sample=n[name], weight=sizes[name] / n[name]))
    return pd.concat(parts).rename_axis("complex_id").reset_index()


class Design:
    """Estimates for the population from a stratified sample. Complexes are in the order of the manifest."""

    def __init__(self, manifest: pd.DataFrame):
        m = manifest.set_index("complex_id")
        self.index, self.weight = m.index, m.weight.to_numpy(float)
        self.code, names = pd.factorize(m.stratum)
        self.n = np.bincount(self.code).astype(float)
        self.size = m.groupby("stratum").stratum_size.first().reindex(names).to_numpy(float)

    def _values(self, v) -> np.ndarray:
        return v.reindex(self.index, fill_value=False).astype(float).to_numpy()

    def share(self, flag: pd.Series, within: pd.Series | None = None) -> dict:
        """Share of complexes with `flag` among those `within` (default all), with a 95% interval.

        Ratio estimate with linearised, stratified variance and finite-population correction; interval on the logit scale.
        With no or only positive cases the interval uses the rule of three.
        """
        x = np.ones(len(self.index)) if within is None else self._values(within)
        y = self._values(flag) * x
        base, count = int(x.sum()), int(y.sum())
        if base == 0:
            return {"count": 0, "of": 0, "share": np.nan, "low": np.nan, "high": np.nan, "population_estimate": np.nan}
        total = (self.weight * x).sum()
        p = (self.weight * y).sum() / total
        if count in (0, base):
            low, high = (0.0, min(1.0, 3 / base)) if count == 0 else (max(0.0, 1 - 3 / base), 1.0)
        else:
            r = y - p * x
            sums, squares = np.bincount(self.code, r), np.bincount(self.code, r * r)
            spread = np.where(self.n > 1, (squares - sums**2 / self.n) / np.maximum(self.n - 1, 1), 0)
            error = np.sqrt((self.size**2 * (1 - self.n / self.size) * spread / self.n).sum()) / total
            half = 1.96 * error / (p * (1 - p))
            low, high = (float(1 / (1 + np.exp(-(np.log(p / (1 - p)) + k * half)))) for k in (-1, 1))
        return {"count": count, "of": base, "share": float(p), "low": low, "high": high, "population_estimate": float(p * total)}
