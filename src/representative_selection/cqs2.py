"""BGSU RNA 3D Hub composite quality scores for RNA, reproduced for verification. Not applied to protein complexes.

Definitions: https://rna.bgsu.edu/rna3dhub/nrlist and github.com/BGSU-RNA/RNA-3D-Hub-core, pymotifs/constants.py and
pymotifs/nr/representatives/using_quality.py. Lower is better. fraction_unobserved is relative to the longest observed member of
the equivalence class.
"""
import numpy as np
import pandas as pd

CQS = {"resolution": 1, "percent_clash": 0.6, "fraction_unobserved": 4, "average_rsr": 8, "average_rscc": 8, "rfree": 18}
CQS2 = {"resolution": 1, "percent_clash": 1, "fraction_unobserved": 2.9, "rfree": 21, "average_rsr": 6.4, "average_rscc": 7,
        "average_Q_score": 7.5, "average_residue_inclusion": 5, "constant": 2.8}
MISSING_EM = {"average_Q_score": 150, "average_residue_inclusion": 141}
PLACEHOLDERS = {"resolution": 100, "average_rsr": 40, "average_rscc": -1, "rfree": 1}


def _filled(t: pd.DataFrame) -> pd.DataFrame:
    return t.fillna({k: v for k, v in PLACEHOLDERS.items() if k in t})


def cqs(t: pd.DataFrame) -> pd.Series:
    t, w = _filled(t), CQS
    return (t.resolution + w["percent_clash"] * t.percent_clash + w["fraction_unobserved"] * t.fraction_unobserved
            + w["average_rsr"] * t.average_rsr + w["average_rscc"] * (1 - t.average_rscc) + w["rfree"] * t.rfree)


def cqs2(t: pd.DataFrame, missing_em: str = "zero") -> pd.Series:
    """CQS2 with worst-case placeholders for missing values.

    A missing Q-score or residue inclusion counts as zero, as in the published release tables. With missing_em="pipeline" it
    adds the fixed amounts in MISSING_EM instead, as in the public pipeline code.
    """
    t, w = _filled(t), CQS2
    base = t.resolution + t.percent_clash + w["fraction_unobserved"] * t.fraction_unobserved
    fill = MISSING_EM if missing_em == "pipeline" else {k: w[k] for k in MISSING_EM}
    em = sum((w[k] * (1 - t[k])).fillna(fill[k]) for k in MISSING_EM) + w["constant"]
    other = w["average_rsr"] * t.average_rsr + w["average_rscc"] * (1 - t.average_rscc) + w["rfree"] * t.rfree
    return base + np.where(t.is_em, em, other)
