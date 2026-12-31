"""Scores that place X-ray and cryo-EM candidates on one scale, and the mixed-method benchmark sample.

additive penalty (lower is better, in angstrom-equivalent units)
    resolution + w * molprobity + w * (1 - c_min) + fit
    fit, X-ray     w * rfree + w * mean RSR + w * (1 - mean RSCC)
    fit, cryo-EM   w * (1 - mean Q-score) + w * (1 - mean residue inclusion) + offset
    Each w gives its term the same standard deviation as resolution in the calibration sample. The offset makes the
    median fit penalty of both methods equal at matched resolution.

shared-resolution score (higher is better)
    c_min * H(geometry, fit for its resolution, resolution)
    geometry       PDBe geometry_quality / 100
    fit            relative percentile / 100: H(R-free, RSRZ) for X-ray, Q-score for cryo-EM
    resolution     percentile among all archive entries / 100, the same reference for both methods

RSR, RSCC, Q-score and residue inclusion are means over the residues of the core chains. The other values describe the entry.
"""
import gzip
import re
from pathlib import Path

import numpy as np
import pandas as pd

from .quality import EM, XRAY, resolution_percentile, strict_harmonic

SHARED = ("molprobity", "unobserved")
FIT = {XRAY: ("rfree", "rsr", "rscc_loss"), EM: ("q_loss", "inclusion_loss")}
RELATIVE = {"relative-percentile-DCC_Rfree": "rfree_pct_rel", "relative-percentile-percent-RSRZ-outliers": "rsrz_pct_rel",
            "relative-percentile-qrelative": "q_pct_rel"}
RESIDUE = {"rsr": "rsr", "rscc": "rscc", "Q_score": "q_score", "residue_inclusion": "inclusion"}
_ATTRIBUTE = re.compile(r'([\w-]+)="([^"]*)"')


def molprobity_score(clashscore, rota_outliers, rama_favoured) -> np.ndarray:
    """MolProbity score. Rotamer outliers and Ramachandran-favoured residues are percentages. Negative input means not calculated."""
    c, o, f = (np.where(np.asarray(v, dtype=float) < 0, np.nan, v) for v in (clashscore, rota_outliers, rama_favoured))
    return 0.426 * np.log(1 + c) + 0.33 * np.log(1 + np.maximum(0, o - 1)) + 0.25 * np.log(1 + np.maximum(0, (100 - f) - 2)) + 0.5


def parse_validation(path: Path) -> tuple[dict, pd.DataFrame]:
    """Entry values and per-chain sums of the residue values in the first model of a wwPDB validation XML file."""
    if not path.exists() or path.stat().st_size == 0:
        return {}, pd.DataFrame(columns=["chain", "measure", "total", "n"])
    text = gzip.decompress(path.read_bytes()).decode("utf-8", "replace")
    tag = re.search(r"<Entry\s[^>]*>", text)
    found = dict(_ATTRIBUTE.findall(tag.group(0))) if tag else {}

    def number(name):
        value = pd.to_numeric(found.get(name, "missing"), errors="coerce")
        return np.nan if value < 0 else value

    residues = [dict(_ATTRIBUTE.findall(t)) for t in re.findall(r"<ModelledSubgroup\s[^>]*>", text)]
    first = min((int(r["model"]) for r in residues), default=1)
    residues = [r for r in residues if int(r["model"]) == first]
    rama = [r["rama"] for r in residues if r.get("rama") in ("Favored", "Allowed", "OUTLIER")]
    row = {new: number(old) for old, new in RELATIVE.items()}
    row["rama_favoured"] = 100 * rama.count("Favored") / len(rama) if rama else np.nan
    row["molprobity"] = float(molprobity_score(number("clashscore"), number("percent-rota-outliers"), row["rama_favoured"]))
    row["rfree"] = number("DCC_Rfree")
    row["xml_created"] = found.get("XMLcreationDate")
    values = [(r["said"], new, pd.to_numeric(r[old], errors="coerce")) for r in residues for old, new in RESIDUE.items() if old in r]
    v = pd.DataFrame(values, columns=["chain", "measure", "value"]).dropna()
    return row, v.groupby(["chain", "measure"]).value.agg(total="sum", n="size").reset_index()


def core_fit(chains: pd.DataFrame, residue_sums: pd.DataFrame) -> pd.DataFrame:
    """Residue-weighted mean of each fit measure over the core chains of each assembly.

    A symmetry copy (label A-2) uses the values of its deposited chain (A). A core chain without any value makes the
    mean missing.
    """
    c = chains[["assembly", "entry_id", "assembly_struct_asym_id"]].assign(chain=chains.assembly_struct_asym_id.str.split("-").str[0])
    out = {}
    for m in RESIDUE.values():
        x = c.merge(residue_sums[residue_sums.measure == m], on=["entry_id", "chain"], how="left")
        x[["total", "n"]] = x[["total", "n"]].astype(float)
        g = x.groupby("assembly")
        out[m] = (g.total.sum() / g.n.sum()).where(g.n.count() == g.size())
    return pd.DataFrame(out)


def penalty_parts(table: pd.DataFrame) -> pd.DataFrame:
    """Unweighted parts of the additive penalty. All are zero for a perfect value except R-free, RSR and molprobity."""
    return pd.DataFrame({"resolution": table.resolution, "molprobity": table.molprobity, "unobserved": 1 - table.c_min,
                         "rfree": table.rfree, "rsr": table.rsr, "rscc_loss": 1 - table.rscc,
                         "q_loss": 1 - table.q_score, "inclusion_loss": 1 - table.inclusion}, index=table.index).astype(float)


def calibrate(table: pd.DataFrame, matched) -> dict:
    """Weights and cryo-EM offset from a calibration sample, using rows with every part present."""
    p, unit = penalty_parts(table), None
    keep = pd.Series(False, index=table.index)
    for method, fit in FIT.items():
        keep |= (table.method == method) & p[["resolution", *SHARED, *fit]].notna().all(axis=1)
    p, method = p[keep], table.method[keep]
    unit = p.resolution.std()
    weights = {k: float(unit / p[k].std()) for k in SHARED}
    weights |= {k: float(unit / p.loc[method == m, k].std()) for m, fit in FIT.items() for k in fit}
    near = p.resolution.between(*matched)
    typical = {m: sum(weights[k] * p.loc[near & (method == m), k] for k in fit).median() for m, fit in FIT.items()}
    return {"weights": weights, "offset": float(typical[XRAY] - typical[EM]), "resolution_sd": float(unit),
            "n": {m: int((method == m).sum()) for m in FIT}, "n_matched": {m: int((near & (method == m)).sum()) for m in FIT},
            "typical_fit": {m: float(sum(weights[k] * p.loc[method == m, k] for k in fit).median()) for m, fit in FIT.items()}}


def additive_penalty(table: pd.DataFrame, calibration: dict, coverage_factor: float = 1.0, fill: dict | None = None,
                     offset_shift: float = 0.0) -> pd.Series:
    """Additive penalty. A missing part gives a missing penalty unless a replacement fit penalty is supplied per method."""
    w, p = calibration["weights"], penalty_parts(table)
    fit = pd.Series(np.nan, index=table.index)
    for m, parts in FIT.items():
        value = sum(w[k] * p[k] for k in parts) + (calibration["offset"] if m == EM else 0)
        if fill:
            value = value.fillna(fill[m])
        fit = fit.where(table.method != m, value + (offset_shift if m == EM else 0))
    return p.resolution + w["molprobity"] * p.molprobity + coverage_factor * w["unobserved"] * p.unobserved + fit


def shared_resolution_quality(table: pd.DataFrame, archive_reference: pd.DataFrame) -> pd.DataFrame:
    """Quality in [0, 1] and its three parts. A missing part gives a missing quality."""
    g = table.geometry_quality.to_numpy(dtype=float) / 100
    xray = strict_harmonic(table.rfree_pct_rel / 100, table.rsrz_pct_rel / 100)
    v = np.where(table.method == XRAY, xray, np.where(table.method == EM, table.q_pct_rel / 100, np.nan))
    r = resolution_percentile(table.resolution, archive_reference) / 100
    return pd.DataFrame({"shared_g": g, "shared_v": v, "shared_r": r, "q_shared": strict_harmonic(g, v, r)}, index=table.index)


def mixed_strata(candidates: pd.DataFrame, config: dict, exclude: set) -> pd.DataFrame:
    """Eligible mixed-method complexes with their cell. Uses coverage, resolution, method and candidate counts only."""
    c = candidates[~candidates.complex_id.isin(exclude) & (candidates.n_core_chains >= 2)]
    g = c.groupby("complex_id")
    best = c[c.resolution > 0].groupby(["complex_id", "method"]).resolution.min().unstack()
    s = pd.DataFrame({"kind": g.kind.first(), "n_candidates": g.size(), "c_min_range": g.c_min.max() - g.c_min.min()})
    s["best_xray"], s["best_em"] = best[XRAY], best[EM]
    s = s[s.best_xray.notna() & s.best_em.notna() & (s.n_candidates <= config["max_candidates"])].copy()
    s["resolution_gap"] = (s.best_em - s.best_xray).round(2)
    low, high = config["coverage_range_bins"]
    s["coverage_bin"] = np.select([s.c_min_range < low, s.c_min_range < high], ["similar", "moderate"], "wide")
    low, high = config["resolution_gap_bins"]
    s["resolution_bin"] = np.select([s.resolution_gap <= low, s.resolution_gap < high], ["em_better", "similar"], "xray_better")
    low, high = config["candidate_bins"]
    s["candidate_bin"] = np.select([s.n_candidates <= low, s.n_candidates <= high], ["few", "medium"], "many")
    s["cell"] = s.coverage_bin + "/" + s.resolution_bin + "/" + s.candidate_bin
    s["cell_size"] = s.groupby("cell").cell.transform("size")
    return s.reset_index()


def sample_cells(strata: pd.DataFrame, per_cell: int, seed: int) -> pd.DataFrame:
    rng, rows = np.random.default_rng(seed), []
    for _, g in strata.sort_values(["cell", "complex_id"]).groupby("cell"):
        ids = g.complex_id.tolist()
        rows += sorted(rng.choice(ids, size=min(per_cell, len(ids)), replace=False).tolist())
    out = strata[strata.complex_id.isin(rows)].copy()
    out["weight"] = out.cell_size / out.groupby("cell").cell.transform("size")
    return out.sort_values(["cell", "complex_id"], ignore_index=True)


def sample_calibration(candidates: pd.DataFrame, config: dict, exclude_entries: set, seed: int) -> pd.DataFrame:
    """One random assembly per complex and a fixed number per method, from complexes solved by one method only."""
    methods = candidates.groupby("complex_id").method.agg(lambda x: {XRAY, EM} <= set(x))
    c = candidates[~candidates.complex_id.map(methods) & (candidates.n_core_chains >= 2) & ~candidates.entry_id.isin(exclude_entries)]
    c = c[(c.resolution > 0) & (c.resolution <= config["max_resolution"])].sort_values("assembly")
    parts = []
    for m in (XRAY, EM):
        x = c[c.method == m].sample(frac=1, random_state=seed).drop_duplicates("complex_id").drop_duplicates("entry_id")
        parts.append(x.head(config["per_method"]))
    return pd.concat(parts).sort_values("assembly", ignore_index=True)
