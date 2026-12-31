"""Selection strategies on a table of candidate assemblies: the methods that are compared, and the current policy rule by rule.

Current candidate method
    S                       highest raw-metric score, no rules
    S+policy_v2             S with the safeguard, the missing-data fallback and the replacement rule
Comparison methods
    current                 the representative in place (is_current)
    coverage_first          coverage tiers, then the existing rule
    score8_mean             stored ranking_score_8: the chain score for a monomer, the mean over the core chains otherwise
    M_simplified            earlier percentile-based score, with coverage-first for complexes it cannot score reliably
Kept to reproduce earlier results
    S+margin                S with the replacement rule only
    S+policy_v1             as policy_v2, but an unscored candidate can trigger the safeguard

Coefficients and limits come from the configuration (sections raw_metrics, safeguards and thresholds). None is defined here.
"""
import pandas as pd

from . import policy, raw_metrics as rm, scoring
from .quality import EM, XRAY

SCORE8, M, POLICY_V1, POLICY_V2 = "score8_mean", "M_simplified", "S+policy_v1", "S+policy_v2"
KEEP_UNSCORED = POLICY_V2 + "+keep_unscored"


def weights(config: dict) -> dict:
    """Coefficients of the raw-metric score."""
    return config["raw_metrics"]["coefficients"]


def best_fit(config: dict) -> dict:
    """Fit value assumed per method when testing whether an unscored candidate could win."""
    b = config["raw_metrics"]["best_fit"]
    return {XRAY: b["rfree"], EM: b["q_score"]}


def score(t: pd.DataFrame, config: dict) -> pd.Series:
    """S of every candidate; missing if an input is missing or impossible."""
    return policy.score(t, weights(config))


def guard(t: pd.DataFrame, config: dict, corrected: bool = True) -> pd.Series:
    """Candidates that the resolution safeguard allows. `corrected`: only a scored good alternative can exclude a poor one."""
    g = config["safeguards"]
    return policy.eligible(t, g["selected"]["rule"], g["selected"]["limit"], g["good"], score(t, config).notna() if corrected else None)


def select_by_policy(t: pd.DataFrame, config: dict, ok: pd.Series | None) -> pd.DataFrame:
    """Highest S among the allowed candidates, or coverage-first where missing data could decide. The replacement rule is not applied."""
    th = config["thresholds"]
    return policy.select(t, weights(config), best_fit(config), th["coverage_first_tiers"], th["em_margin"], ok)


def coverage_first(t: pd.DataFrame, config: dict) -> pd.Series:
    """Coverage-first choice per complex. Without a current representative to fall back on, the existing rule decides."""
    th = config["thresholds"]
    return pd.Series({c: scoring.coverage_first(g, th["coverage_first_tiers"], False, th["em_margin"])[0] or scoring.existing_rule(g, False, th["em_margin"])
                      for c, g in t.groupby("complex_id")}, dtype=object)


def simplified_m(t: pd.DataFrame, config: dict) -> pd.Series:
    """Highest M_rfree, or coverage-first if an unscored candidate could win. Needs M_rfree and m_upper_rfree."""
    unsure = t.complex_id.map(rm.unreliable(t, t.M_rfree, t.m_upper_rfree.where(t.M_rfree.isna())))
    scored = pd.Series({c: scoring.highest_score(g, "M_rfree")[0] for c, g in t[~unsure].groupby("complex_id")}, dtype=object)
    return pd.concat([coverage_first(t[unsure], config), scored]).sort_index()


def pick_all(t: pd.DataFrame, config: dict, names, held: pd.DataFrame | None = None) -> tuple[pd.DataFrame, pd.Series | None]:
    """Selection of each named strategy, and whether coverage-first decided in the last policy.

    `held` gives the representatives in place, one column per strategy; default: is_current.
    """
    s, margin, out, used = score(t, config), config["safeguards"]["replacement_margin"], {}, None
    for name in names:
        v = t if held is None else t.assign(is_current=t.assembly == t.complex_id.map(held[name]))
        if name == "coverage_first":
            out[name] = coverage_first(v, config)
        elif name == M:
            out[name] = simplified_m(v, config)
        elif name == SCORE8:
            out[name] = rm.choose(v, v[SCORE8])
        elif name == "S":
            out[name] = rm.choose(v, s)
        elif name == "S+margin":
            out[name] = policy.keep_current(rm.choose(v, s), v, s, margin)
        elif name in (POLICY_V1, POLICY_V2):
            ok = guard(v, config, name == POLICY_V2)
            p = select_by_policy(v, config, ok)
            out[name], used = policy.keep_current(p.selected, v, s, margin, ok, p.used_fallback), p.used_fallback
        else:
            raise ValueError(f"unknown strategy: {name}")
    return pd.DataFrame(out).rename_axis("complex_id"), used


def layers(t: pd.DataFrame, config: dict, current: pd.Series) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Selections as the policy rules are added one by one, and what each rule did per complex."""
    s, ok = score(t, config), guard(t, config)
    a, b = select_by_policy(t, config, None), select_by_policy(t, config, ok)
    out = pd.DataFrame({"S": rm.choose(t, s).reindex(a.index)})
    undecided = out.S.isna()
    out["S"] = out.S.fillna(current)
    out["S+fallback"], out["S+fallback+safeguard"] = a.selected, b.selected
    out[POLICY_V2] = policy.keep_current(b.selected, t, s, config["safeguards"]["replacement_margin"], ok, b.used_fallback)
    out[KEEP_UNSCORED] = policy.keep_unscored_current(out[POLICY_V2], t, s, ok)
    return out, pd.DataFrame({"no_scored_candidate": undecided, "coverage_first_decides": b.used_fallback, "safeguard_excludes_a_candidate": (~ok).groupby(t.complex_id).any().reindex(a.index),
                              "safeguard_changes_selection": a.selected != b.selected, "replacement_rule_keeps_current": b.selected != out[POLICY_V2],
                              "current_unscored": current.map(pd.Series(s.isna().to_numpy(), index=t.assembly)).astype(bool)})


def matched(t: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Candidates that both score 8 and S can rank, and why complexes are left out.

    A complex is compared if at least two candidates have both scores and the current representative is one of them.
    """
    both = t[t[SCORE8].notna() & t.S.notna()]
    g = both.groupby("complex_id")
    keep = both[(g.assembly.transform("size") >= 2) & g.is_current.transform("any")].reset_index(drop=True)
    left = pd.DataFrame({"no_s8": t[SCORE8].isna().groupby(t.complex_id).sum(), "no_S": t.S.isna().groupby(t.complex_id).sum()})
    cur = t[t.is_current].set_index("complex_id")
    left["current_without_score8"], left["current_without_S"] = cur[SCORE8].isna(), cur.S.isna()
    left["compared"] = left.index.isin(keep.complex_id)
    return keep, left
