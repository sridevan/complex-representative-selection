"""Scores built from reported values, without reference distributions.

effective resolution (angstrom, lower is better)
    E = d + w_geometry * (1 - geometry_quality / 100) + fit
    fit, X-ray     w_rfree * R-free
    fit, cryo-EM   w_q_score * (1 - Q-score) + em_offset

ratio score (higher is better)      S = c_min / E
additive penalty (lower is better)  P = E + w_coverage * (1 - c_min)

E is always positive, so S lies between 0 and c_min / d and more coverage always helps. A missing part gives a missing score.

R-free is the validated value, or the author-reported value if there is none. Q-score is the value of the wwPDB validation file,
or the EMDB value if there is none. `fit_source` names the origin.
"""
import numpy as np
import pandas as pd

from .data import ROOT
from .quality import EM, XRAY

FIT_SOURCES = ("validated", "author_reported", "validation_file", "emdb", "none")


def fit_values(t: pd.DataFrame) -> pd.DataFrame:
    """Raw fit value of each row (R-free or Q-score) and its source."""
    xray, em = t.method == XRAY, t.method == EM
    cases = [(xray & t.rfree_validated.notna(), t.rfree_validated, "validated"), (xray & t.rfree_reported.notna(), t.rfree_reported, "author_reported"),
             (em & t.q_score.notna(), t.q_score, "validation_file"), (em & t.q_emdb.notna(), t.q_emdb, "emdb")]
    masks = [m.to_numpy() for m, _, _ in cases]
    return pd.DataFrame({"fit_value": np.select(masks, [v.to_numpy(dtype=float) for _, v, _ in cases], np.nan),
                         "fit_source": np.select(masks, [n for _, _, n in cases], "none")}, index=t.index)


def fit_penalty(method: pd.Series, value: pd.Series, w: dict) -> pd.Series:
    """Fit term in angstrom."""
    x = np.select([method == XRAY, method == EM], [w["rfree"] * value, w["q_score"] * (1 - value) + w["em_offset"]], np.nan)
    return pd.Series(x, index=method.index)


def effective_resolution(t: pd.DataFrame, w: dict) -> pd.Series:
    """Needs method, resolution, g (geometry quality, 0-1) and fit_value."""
    d = t.resolution.where(t.resolution > 0)
    return d + w["geometry"] * (1 - t.g) + fit_penalty(t.method, t.fit_value, w)


def ratio_score(t: pd.DataFrame, w: dict) -> pd.Series:
    return t.c_min / effective_resolution(t, w)


def additive_penalty(t: pd.DataFrame, w: dict) -> pd.Series:
    return effective_resolution(t, w) + w["coverage"] * (1 - t.c_min)


def best_case(t: pd.DataFrame, best_fit: dict) -> pd.DataFrame:
    """The same rows with missing geometry set to perfect and missing fit set to a very good value for the method."""
    best = t.method.map(best_fit)
    return t.assign(g=t.g.fillna(1.0), fit_value=t.fit_value.fillna(best))


def calibration_sample() -> pd.DataFrame:
    """Entries of the calibration sample that are in no assessment set, with the inputs of the score."""
    c = pd.read_csv(ROOT / "data/cross_method/calibration_candidates.csv")
    q = pd.read_csv(ROOT / "data/cross_method/quality_metrics.csv").drop(columns=["method", "resolution"])
    used = pd.read_parquet(ROOT / "data/final/candidates.parquet", columns=["entry_id", "complex_id"])
    c = c[~c.entry_id.isin(used.entry_id) & ~c.complex_id.isin(used.complex_id)].merge(q, on="entry_id", validate="m:1")
    c = c.assign(g=c.geometry_quality / 100, rfree_validated=c.xml_rfree, rfree_reported=np.nan, q_score=c.em_q_score, q_emdb=np.nan)
    return c.join(fit_values(c))


def calibrate(t: pd.DataFrame, max_resolution: float, matched) -> dict:
    """Coefficients that give each term the same standard deviation as resolution, and the offset that makes the median fit terms equal.

    The offset uses entries within the `matched` resolution window only.
    """
    t = t[(t.resolution > 0) & (t.resolution <= max_resolution)].dropna(subset=["g", "fit_value", "c_min"])
    x, m = t[t.method == XRAY], t[t.method == EM]
    unit = t.resolution.std()
    w = {"geometry": unit / t.g.std(), "rfree": unit / x.fit_value.std(), "q_score": unit / m.fit_value.std(), "coverage": unit / t.c_min.std()}
    near = lambda v: v[v.resolution.between(*matched)].fit_value
    w["em_offset"] = w["rfree"] * near(x).median() - w["q_score"] * (1 - near(m)).median()
    return {k: float(v) for k, v in w.items()} | {"resolution_sd": float(unit), "n_xray": len(x), "n_em": len(m), "n_matched_xray": len(near(x)), "n_matched_em": len(near(m))}


def choose(t: pd.DataFrame, score: pd.Series) -> pd.Series:
    """Highest-scoring assembly per complex. Ties at six decimals are broken by resolution, then entry and assembly number."""
    parts = t.assembly.str.rsplit("_", n=1, expand=True)
    x = pd.DataFrame({"complex_id": t.complex_id, "assembly": t.assembly, "score": score.round(6), "resolution": t.resolution, "entry": parts[0],
                      "number": pd.to_numeric(parts[1], errors="coerce")}).dropna(subset=["score"])
    x = x.sort_values(["score", "resolution", "entry", "number", "assembly"], ascending=[False, True, True, True, True])
    return x.drop_duplicates("complex_id").set_index("complex_id").assembly


def unreliable(t: pd.DataFrame, score: pd.Series, best: pd.Series) -> pd.Series:
    """Per complex: true if nothing is scored, or if a candidate without a score could win in the best case."""
    x = pd.DataFrame({"complex_id": t.complex_id, "score": score, "possible": best.where(score.isna())}).groupby("complex_id")[["score", "possible"]].max()
    return x.score.isna() | (x.possible > x.score)
