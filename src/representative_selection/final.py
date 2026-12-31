"""Evidence rules, missing-data policies and automated checks for the final assessment.

Score M = c_min * H(G, V, R), calculated for each assembly on its own:
    G  geometry_quality / 100
    V  experimental fit compared with entries of similar resolution / 100
    R  resolution percentile among all archive entries / 100

V depends on the evidence that exists, and `evidence` names the case:
    complete         X-ray: R-free and RSRZ percentiles. Cryo-EM: Q-score percentile.
    emdb_q_score     cryo-EM, Q-score from the EMDB analysis because the wwPDB file has none
    reported_rfree   RSRZ percentile, and the R-free reported by the authors
    reported_only    author-reported R-free, no RSRZ
    rsrz_only        RSRZ percentile, no R-free from any source
    validated_rfree_only   validated R-free percentile, no RSRZ
    none             no fit evidence, so no score
The simplified score M_rfree uses one fit measure per method: R-free for X-ray (validated, else author-reported) and Q-score for
cryo-EM. RSRZ is used only when no R-free exists from any source.

Nothing is imputed: a reported R-free or an EMDB Q-score is a recorded value that is placed on the wwPDB
percentile scale by comparison with entries of similar resolution.
"""
import re

import numpy as np
import pandas as pd

from .quality import EM, XRAY, resolution_percentile, strict_harmonic
from .scoring import coverage_first, highest_score

_ATTRIBUTE = re.compile(r'([\w:-]+)="([^"]*)"')
_NUMBERS = {
    "DCC_Rfree": "rfree_validated", "PDB-Rfree": "rfree_reported", "percent-RSRZ-outliers": "rsrz", "Q_score": "q_score",
    "clashscore": "clash", "percent-rama-outliers": "rama", "percent-rota-outliers": "rota", "PDB-resolution": "xml_resolution",
    "relative-percentile-DCC_Rfree": "rfree_rel", "relative-percentile-percent-RSRZ-outliers": "rsrz_rel", "relative-percentile-qrelative": "q_rel",
    "absolute-percentile-clashscore": "clash_abs", "absolute-percentile-percent-rama-outliers": "rama_abs",
    "absolute-percentile-percent-rota-outliers": "rota_abs", "absolute-percentile-percent-RNAsuiteness": "rna_abs", "absolute-percentile-RNAsuiteness": "rna_abs",
}
PARTIAL = ("emdb_q_score", "reported_rfree", "reported_only", "rsrz_only", "validated_rfree_only")


def parse_tag(tag: str) -> dict:
    """Entry-level values of a validation file. Absent, 'NotAvailable' and negative values are missing."""
    found = dict(_ATTRIBUTE.findall(tag))
    row = {name: np.nan for name in _NUMBERS.values()}
    for key, name in _NUMBERS.items():
        value = pd.to_numeric(found.get(key, "x"), errors="coerce")
        if value >= 0:
            row[name] = float(value)
    steps = found.get("attemptedValidationSteps", "").split(",")
    bins = found.get("percentilebins", "").split(",")
    row["deposited"] = pd.to_numeric(found.get("PDB-deposition-date", "x")[:4], errors="coerce")
    row["density_step"] = "eds" in steps or "mapq" in steps
    row["xml_method"] = XRAY if "xray" in bins else EM if "em" in bins else None
    row["emdb_id"] = found.get("emdb_id")
    row["report_created"] = found.get("XMLcreationDate")
    row["has_report"] = bool(found)
    return row


class SimilarResolution:
    """Gives a value the wwPDB relative percentile that comparable entries with nearly the same value have.

    Comparable entries are the nearest in resolution, by the same method. The result is the median wwPDB percentile of those
    closest in value, so it is on the wwPDB scale.
    """

    def __init__(self, resolution, values, percentiles, neighbours: int, closest: int, minimum: int, max_window: float):
        t = pd.DataFrame({"d": np.asarray(resolution, dtype=float), "v": np.asarray(values, dtype=float), "p": np.asarray(percentiles, dtype=float)})
        t = t.dropna().sort_values(["d", "v", "p"])
        self.d, self.v, self.p = t.d.to_numpy(), t.v.to_numpy(), t.p.to_numpy()
        self.n, self.closest, self.minimum, self.window = neighbours, closest, minimum, max_window

    def percentile(self, resolution: float, value: float, skip: bool = False) -> float:
        """Missing if too few comparable entries exist. With skip, one entry with exactly this resolution and value is left out."""
        if np.isnan(resolution) or np.isnan(value):
            return np.nan
        low, high = np.searchsorted(self.d, [resolution - self.window - 1e-9, resolution + self.window + 1e-9])
        index = np.arange(low, high)
        if skip:
            same = index[(self.d[index] == resolution) & (self.v[index] == value)]
            index = index[index != same[0]] if len(same) else index
        if len(index) < self.minimum:
            return np.nan
        near = index[np.argsort(np.abs(self.d[index] - resolution), kind="stable")[:self.n]]
        near = near[np.argsort(np.abs(self.v[near] - value), kind="stable")[:self.closest]]
        return float(np.median(self.p[near]))


def references(t: pd.DataFrame, limits: dict) -> tuple[SimilarResolution, SimilarResolution]:
    """R-free and Q-score percentiles of the entries in `t`, for comparison at similar resolution."""
    e = t.drop_duplicates("entry_id")
    x, m = e[(e.method == XRAY) & e.rfree_rel.notna()], e[(e.method == EM) & e.q_rel.notna()]
    return SimilarResolution(x.resolution, x.rfree_validated, x.rfree_rel, **limits), SimilarResolution(m.resolution, m.q_score, m.q_rel, **limits)


def fit_evidence(t: pd.DataFrame, reference: SimilarResolution, q_reference: SimilarResolution | None = None) -> pd.DataFrame:
    """Columns v (0-1), v_complete (only complete evidence) and evidence."""
    xray, em = (t.method == XRAY).to_numpy(), (t.method == EM).to_numpy()
    need = xray & t.rfree_rel.isna().to_numpy()
    recovered = np.array([reference.percentile(d, r) if n else np.nan for n, d, r in zip(need, t.resolution, t.rfree_reported)])
    need_q = em & t.q_rel.isna().to_numpy() if q_reference else np.zeros(len(t), dtype=bool)
    emdb = np.array([q_reference.percentile(d, q) if n else np.nan for n, d, q in zip(need_q, t.resolution, t.q_emdb if q_reference else t.q_rel)])
    rfree, rsrz = t.rfree_rel.to_numpy(), t.rsrz_rel.to_numpy()
    has = lambda v: ~np.isnan(v)
    cases = [("complete", xray & has(rfree) & has(rsrz), strict_harmonic(rfree / 100, rsrz / 100)),
             ("complete", em & t.q_rel.notna().to_numpy(), t.q_rel.to_numpy() / 100),
             ("emdb_q_score", has(emdb), emdb / 100),
             ("reported_rfree", xray & ~has(rfree) & has(recovered) & has(rsrz), strict_harmonic(recovered / 100, rsrz / 100)),
             ("reported_only", xray & ~has(rfree) & has(recovered) & ~has(rsrz), recovered / 100),
             ("rsrz_only", xray & ~has(rfree) & ~has(recovered) & has(rsrz), rsrz / 100),
             ("validated_rfree_only", xray & has(rfree) & ~has(rsrz), rfree / 100)]
    masks, values = [m for _, m, _ in cases], [v for _, _, v in cases]
    label = np.select(masks, [n for n, _, _ in cases], "none")
    v = np.select(masks, values, np.nan)
    return pd.DataFrame({"v": v, "v_complete": np.where(label == "complete", v, np.nan), "evidence": label, "rfree_recovered_pct": recovered,
                         "v_rfree": np.where(xray, np.where(has(rfree), rfree, np.where(has(recovered), recovered, rsrz)) / 100, v)}, index=t.index)


def geometry(t: pd.DataFrame) -> pd.DataFrame:
    """PDBe geometry_quality, or the harmonic mean of the validation-file percentiles when PDBe has none."""
    p = t[["clash_abs", "rama_abs", "rota_abs", "rna_abs"]].to_numpy(dtype=float)
    n = (~np.isnan(p)).sum(axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        own = np.where(n > 0, n / np.nansum(1 / p, axis=1), np.nan)
    return pd.DataFrame({"g": t.geometry_quality.fillna(pd.Series(own, index=t.index)) / 100, "g_report": own / 100,
                         "geometry_source": np.select([t.geometry_quality.notna(), n > 0], ["pdbe", "validation_file"], "none")}, index=t.index)


def add_scores(t: pd.DataFrame, reference: SimilarResolution, archive: pd.DataFrame, q_reference: SimilarResolution | None = None) -> pd.DataFrame:
    """M_strict (complete evidence only), M (all evidence cases) and m_upper (value if missing parts were perfect)."""
    t = pd.concat([t, geometry(t), fit_evidence(t, reference, q_reference)], axis=1)
    t["r"] = resolution_percentile(t.resolution, archive) / 100
    t["M_strict"] = strict_harmonic(t.g, t.v_complete, t.r) * t.c_min
    t["M"] = strict_harmonic(t.g, t.v, t.r) * t.c_min
    t["M_rfree"] = strict_harmonic(t.g, t.v_rfree, t.r) * t.c_min
    known = t.method.isin([XRAY, EM])
    for name, v in (("m_upper_strict", t.v_complete), ("m_upper", t.v), ("m_upper_rfree", t.v_rfree)):
        t[name] = (strict_harmonic(t.g.fillna(1), v.fillna(1), t.r.fillna(1)) * t.c_min).where(known)
    return t


def unreliable(g: pd.DataFrame, score: str, upper: str) -> bool:
    """True if a candidate without a score could win with perfect missing parts, or if nothing is scored."""
    best = g[score].max()
    return bool(np.isnan(best) or (g.loc[g[score].isna(), upper] > best).any())


def policies(t: pd.DataFrame, tiers, em_margin: float) -> pd.DataFrame:
    """Selected assembly per complex for the current choice, coverage-first, Q2 and M under each missing-data policy."""
    rows = []
    for cid, g in t.groupby("complex_id"):
        current = g.assembly[g.is_current].iloc[0]
        first = coverage_first(g, tiers, False, em_margin)[0]
        q2 = highest_score(g, "Q2")[0]
        strict, partial = highest_score(g, "M_strict")[0], highest_score(g, "M")[0]
        simple, u_simple = highest_score(g, "M_rfree")[0], unreliable(g, "M_rfree", "m_upper_rfree")
        u_strict, u_partial = unreliable(g, "M_strict", "m_upper_strict"), unreliable(g, "M", "m_upper")
        rows.append({"complex_id": cid, "current": current, "coverage_first": first, "Q2": q2 or current,
                     "M_exclude": strict or current, "M_exclude_fallback": first if u_strict else strict,
                     "M_partial": partial or current, "M_partial_fallback": first if u_partial else partial,
                     "M_rfree_fallback": first if u_simple else simple, "unreliable_rfree": u_simple,
                     "unreliable_strict": u_strict, "unreliable_partial": u_partial, "q2_unscored": int(g.Q2.isna().sum())})
    return pd.DataFrame(rows).set_index("complex_id")


STRATEGIES = ["coverage_first", "Q2", "M_exclude", "M_exclude_fallback", "M_partial", "M_partial_fallback", "M_rfree_fallback"]


def compare(a: pd.DataFrame, b: pd.DataFrame, material: dict) -> pd.DataFrame:
    """Material differences of rows a against rows b (aligned): +1 better, -1 worse, 0 similar, missing if not comparable.

    Fit is compared within one method only: R-free (validated, else reported) or Q-score.
    """
    a, b = a.reset_index(drop=True), b.reset_index(drop=True)

    def sign(difference, limit):
        d = difference.round(6)
        return pd.Series(np.select([d.isna(), d >= limit, d <= -limit], [np.nan, 1, -1], 0), index=d.index)

    rfree = lambda x: x.rfree_validated.fillna(x.rfree_reported)
    both = lambda m: (a.method == m) & (b.method == m)
    fit = sign(rfree(b) - rfree(a), material["rfree"]).where(both(XRAY), sign(a.q_score - b.q_score, material["q_score"]).where(both(EM)))
    return pd.DataFrame({"coverage": sign(a.c_min - b.c_min, material["coverage"]), "resolution": sign(b.resolution - a.resolution, material["resolution"]),
                         "geometry": sign(100 * (a.g - b.g), material["geometry"]), "fit": fit})


def describe_changes(picks: pd.DataFrame, t: pd.DataFrame, material: dict, strategies=STRATEGIES) -> pd.DataFrame:
    """One row per complex and strategy, with material differences from the current representative and automated flags."""
    x, rows = t.set_index("assembly"), []
    for s in strategies:
        new, old = x.loc[picks[s]], x.loc[picks.current]
        d = compare(new, old, material)
        better, worse = (d > 0).sum(axis=1), (d < 0).sum(axis=1)
        changed = picks[s].to_numpy() != picks.current.to_numpy()
        rows.append(pd.DataFrame({
            "complex_id": picks.index, "strategy": s, "selected": picks[s].to_numpy(), "current": picks.current.to_numpy(), "changed": changed,
            "same_entry": changed & (new.entry_id.to_numpy() == old.entry_id.to_numpy()),
            "method": new.method.to_numpy(), "current_method": old.method.to_numpy(), "d_c_min": new.c_min.to_numpy() - old.c_min.to_numpy(),
            "d_resolution": new.resolution.to_numpy() - old.resolution.to_numpy(), "d_geometry": 100 * (new.g.to_numpy() - old.g.to_numpy()),
            **{k: d[k].to_numpy() for k in d}, "n_better": better.to_numpy(), "n_worse": worse.to_numpy(),
            "no_gain": changed & (better == 0).to_numpy(), "only_worse": changed & ((better == 0) & (worse >= 1)).to_numpy(),
            "worse_on_two": changed & ((better == 0) & (worse >= 2)).to_numpy(),
            "evidence": new.evidence.to_numpy(), "current_evidence": old.evidence.to_numpy()}))
    return pd.concat(rows, ignore_index=True)


def rates(d: pd.DataFrame) -> dict:
    """Counts over the rows of describe_changes."""
    ch = d[d.changed]
    switch = ch[ch.method != ch.current_method]
    return {"complexes": len(d), "changed": len(ch), "same_entry": int(ch.same_entry.sum()), "picks_em": int((d.method == EM).sum()),
            "xray_to_em": int(((ch.current_method == XRAY) & (ch.method == EM)).sum()),
            "em_to_xray": int(((ch.current_method == EM) & (ch.method == XRAY)).sum()),
            **{f"{k}_{word}": int((ch[k] == v).sum()) for k in ("coverage", "resolution", "geometry", "fit") for word, v in (("better", 1), ("worse", -1))},
            "no_gain": int(ch.no_gain.sum()), "method_switch_no_gain": int(switch.no_gain.sum()), "only_worse": int(ch.only_worse.sum()), "worse_on_two": int(ch.worse_on_two.sum()),
            "resolution_worse_1A_no_coverage_gain": int(((ch.d_resolution >= 1) & ~(ch.coverage == 1)).sum()), "mean_d_c_min": d.d_c_min.mean()}


def extremes(p: pd.Series, x: pd.DataFrame, t: pd.DataFrame) -> pd.DataFrame:
    """Selections that are extreme although a clearly better option on that measure exists."""
    d, c, best, top = p.map(x.resolution), p.map(x.c_min), t.groupby("complex_id").resolution.min().reindex(p.index), t.groupby("complex_id").c_min.max().reindex(p.index)
    return pd.DataFrame({"worse_than_4.5A_despite_4A": (d > 4.5) & (best <= 4), "worse_than_6A_despite_4A": (d > 6) & (best <= 4), "worse_than_10A_despite_4A": (d > 10) & (best <= 4),
                         "below_50pct_despite_50pct": (c < .5) & (top >= .5), "below_10pct_despite_50pct": (c < .1) & (top >= .5)})


def dominated(t: pd.DataFrame, assembly: str, material: dict) -> str | None:
    """A same-method candidate that is no worse on coverage, resolution, geometry and fit, and materially better on one."""
    x = t[t.assembly == assembly]
    o = t[(t.method == x.method.iloc[0]) & (t.assembly != assembly)]
    if o.empty:
        return None
    base = x.iloc[[0] * len(o)]
    rfree = lambda v: v.rfree_validated.fillna(v.rfree_reported).to_numpy()
    fit = o.q_score.to_numpy() - base.q_score.to_numpy() if x.method.iloc[0] == EM else rfree(base) - rfree(o)
    no_worse = (o.c_min.to_numpy() >= base.c_min.to_numpy()) & (o.resolution.to_numpy() <= base.resolution.to_numpy()) & (o.g.to_numpy() >= base.g.to_numpy()) & (fit >= 0)
    better = (compare(o, base, material) > 0).any(axis=1).to_numpy()
    hit = o.assembly[no_worse & better]
    return hit.iloc[0] if len(hit) else None


def with_margin(picks: pd.Series, current: pd.Series, score: pd.Series, margin: float) -> pd.Series:
    """Keep the current representative unless the new score exceeds its score by the relative margin."""
    new, old = score.reindex(picks).to_numpy(), score.reindex(current).to_numpy()
    keep = ~np.isnan(old) & ~np.isnan(new) & (new < old * (1 + margin))
    return pd.Series(np.where(keep, current, picks), index=picks.index)


def missing_reason(t: pd.DataFrame) -> pd.Series:
    """Why an X-ray or cryo-EM entry has no complete fit evidence; empty if it is complete."""
    xray, em, gap = t.method == XRAY, t.method == EM, t.evidence != "complete"
    ran = t.density_step.astype(bool)
    return pd.Series(np.select(
        [~gap, ~(xray | em), ~t.has_report.astype(bool), xray & ~ran & (t.experiment_data_available == "no"), xray & ~ran & (t.experiment_data_available == "yes"), xray & ~ran, xray & t.rsrz.notna() & t.rfree_validated.isna(),
         xray & t.rsrz.notna() & t.rfree_validated.notna(), xray, em & t.emdb_id.isna(), em & ~ran, em],
        ["", "method not supported", "no validation file", "no experimental data deposited", "data deposited, density step not run", "density step not run, data status unknown",
         "density step run, no free reflections flagged", "values present, percentile absent", "density step run, no result", "no EMDB map linked",
         "map linked, Q-score step not run", "Q-score step run, no result"], ""), index=t.index)
