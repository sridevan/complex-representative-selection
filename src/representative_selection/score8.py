"""PDBe ranking_score_8 at assembly level. For comparison only; neither form below is used in PDBe.

assembly_mean        arithmetic mean of the stored chain scores over the physical core protein chains (experimental)
assembly_adaptation  the formula with the lowest core-chain coverage in place of the chain factors (illustrative)

ranking_score_8 ranks single chains for a UniProt accession:
    (G + D / 5 - 30 * d) * sifts_coverage * 100 * observed_ratio
The adaptation is experimental and is not used anywhere in PDBe. It replaces the two chain factors by the lowest observed coverage of
the core chains:
    (G + D / 5 - 30 * d) * 100 * c_min
Missing or negative G and D count as 0 and a missing resolution as 10.
"""
from pathlib import Path

import pandas as pd

KEY = ["entry_id", "source_struct_asym_id", "source_accession"]


def quality_term(geometry: pd.Series, data_quality: pd.Series, resolution: pd.Series, divisor: float = 5) -> pd.Series:
    clean = lambda v: v.where(v >= 0).fillna(0.0)
    return clean(geometry) + clean(data_quality) / divisor - 30 * resolution.fillna(10.0)


def assembly_adaptation(t: pd.DataFrame, divisor: float = 5) -> pd.Series:
    """Needs geometry_quality, data_quality (0-100), resolution and c_min."""
    return quality_term(t.geometry_quality, t.data_quality, t.resolution, divisor) * 100 * t.c_min


def read_export(path: Path) -> pd.DataFrame:
    """Rows of the observed-segments export. One row is one segment; the score belongs to the chain and accession. A chain named NA is kept."""
    names = {"ENTRY_ID": "entry_id", "STRUCT_ASYM_ID": "source_struct_asym_id", "UNIPROT_ACCESSION": "source_accession"}
    return pd.read_csv(path, dtype=dict.fromkeys(names, str), keep_default_na=False, na_values={"RANKING_SCORE_8": [""], "ENTITY_ID": [""]}).rename(columns=names)


def chain_scores(segments: pd.DataFrame) -> pd.DataFrame:
    """One row per entry, source chain and accession. The score is missing if the segments disagree or any of them lacks it."""
    g = segments.groupby(KEY, sort=False).RANKING_SCORE_8
    out = g.agg(["min", "max", "size", "count"])
    clear = (out["min"] == out["max"]) & (out["size"] == out["count"])
    return pd.DataFrame({"score8": out["min"].where(clear), "conflict": out["min"] != out["max"], "segments": out["size"]}).reset_index()


def assembly_mean(chains: pd.DataFrame, zero_is_missing: bool = True) -> pd.DataFrame:
    """Mean stored score per assembly over its physical core chains, one row per chain copy, signs kept.

    Needs assembly, score8 and coverage. An assembly with any chain without a score has no mean. A stored zero is
    ambiguous: it is written when the SIFTS coverage value is absent, and also when a small score rounds to zero. By default it counts
    as missing if the chain has coverage.
    """
    zero = (chains.score8 == 0) & ~(chains.coverage == 0)
    used = chains.score8.mask(zero) if zero_is_missing else chains.score8
    x = chains.assign(used=used, zero=zero, negative=chains.score8 < 0, found=chains.score8.notna())
    out = x.groupby("assembly").agg(chains=("used", "size"), chains_found=("found", "sum"), chains_zero=("zero", "sum"), chains_negative=("negative", "sum"),
                                    chains_used=("used", "count"), score8_mean=("used", "mean"))
    out["score8_mean"] = out.score8_mean.where(out.chains == out.chains_used)
    return out.reset_index()
