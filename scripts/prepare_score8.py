"""Audit the ranking_score_8 export, match it to physical core chains and compare selections over all eligible complexes.

Needs the export and the source snapshots (see config/benchmark.yaml). Writes data/score8/assembly_scores.parquet, which the later steps use.
"""
import hashlib
import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from representative_selection import data, raw_metrics as rm, score8
from representative_selection.quality import EM, XRAY
from representative_selection.scoring import coverage_first

KEY = data.CHAIN_KEY + ["copy_index"]


def load(config):
    spec = config["reconciliation"]["ranking_export"]
    path = Path(os.environ.get("RS_INPUT_DIR", data.ROOT.parent)) / spec["path"]
    with path.open("rb") as handle:
        if hashlib.file_digest(handle, "sha256").hexdigest() != spec["sha256"]:
            raise ValueError(f"{path} does not match the recorded checksum")
    z = data.input_path(config, "coverage_zip")
    with ThreadPoolExecutor(3) as pool:
        a = pool.submit(score8.read_export, path)
        b = pool.submit(data._read_zip, z, "assembly_chains.csv", KEY + ["entity_id", "source_struct_asym_id", "component_role"])
        c = pool.submit(data._read_zip, z, "assembly_chain_mappings.csv", KEY + ["accession", "source_accession", "coverage"])
        return a.result(), b.result(), c.result()


def audit(segments, keys):
    iso = keys.source_accession.str.contains("-", regex=False)
    rows = {"segment rows": len(segments), "fully repeated rows": int(segments.duplicated().sum()), "entries": keys.entry_id.nunique(), "source chain and accession pairs": len(keys),
            "pairs with conflicting scores": int(keys.conflict.sum()), "rows without a score": int(segments.RANKING_SCORE_8.isna().sum()),
            "pairs with more than one entity": int((segments.groupby(score8.KEY).ENTITY_ID.nunique() > 1).sum()),
            "pairs, isoform accession": int(iso.sum())}
    for name, m in (("isoform", iso), ("canonical", ~iso)):
        rows |= {f"{name} pairs, {k}": int(v) for k, v in (("negative", (keys.score8[m] < 0).sum()), ("zero", (keys.score8[m] == 0).sum()), ("positive", (keys.score8[m] > 0).sum()))}
    return pd.DataFrame({"item": rows.keys(), "value": rows.values()})


def match(candidates, keys, chains, maps):
    """One row per physical core chain copy, with its stored score and the reason when there is none."""
    core = chains[chains.component_role == "core"].merge(candidates[data.ASSEMBLY_KEY + ["assembly", "complex_id"]], on=data.ASSEMBLY_KEY)
    # Chimeric chains have several mappings; they are not in the candidate table, so the remaining keys must be unique.
    x = core.merge(maps[maps.entry_id.isin(set(core.entry_id))].merge(core[KEY], on=KEY), on=KEY, how="left", validate="1:1")
    if len(x) != candidates.n_core_chains.sum():
        raise ValueError("core chain copies do not match the candidate table")
    x["coverage"] = pd.to_numeric(x.coverage, errors="coerce")
    x = x.merge(keys[score8.KEY + ["score8"]], on=score8.KEY, how="left", validate="m:1")
    known = set(keys.entry_id)
    pairs = set(zip(keys.entry_id, keys.source_struct_asym_id))
    present = [p in pairs for p in zip(x.entry_id, x.source_struct_asym_id)]
    x["match"] = np.select([x.score8.notna() & ((x.score8 != 0) | (x.coverage == 0)), x.score8 == 0, ~x.entry_id.isin(known), present], ["matched", "stored zero although the chain has coverage", "entry not in export", "chain has another accession in export"], "chain not in export")
    x["wrong_id_match"] = x.assembly_struct_asym_id.ne(x.source_struct_asym_id)
    return x


def divisor(segments, candidates):
    """Entries whose quality term changes sign between /5 and /2: the sign of the stored score shows which one was used."""
    q = pd.read_parquet(data.ROOT / "data/final/quality_metrics.parquet")
    d = candidates.drop_duplicates("entry_id").set_index("entry_id").resolution
    q = q.assign(resolution=q.entry_id.map(d))
    q = q[(q.geometry_quality >= 0) & (q.data_quality >= 0) & (q.resolution > 0)]
    five, two = (score8.quality_term(q.geometry_quality, q.data_quality, q.resolution, k) for k in (5, 2))
    e = segments[segments.RANKING_SCORE_8 != 0].groupby("entry_id").RANKING_SCORE_8.agg(["min", "max"])
    y = q.assign(five=five, two=two).join(e, on="entry_id").dropna(subset=["min"])
    y = y[(y.five < -2) & (y.two > 2)]
    return pd.DataFrame([{"entries_with_different_sign": len(y), "stored_sign_as_div5": int((y["max"] < 0).sum()), "stored_sign_as_div2": int((y["min"] > 0).sum())}])


def freshness(x, candidates):
    """Stored scores against the formula with today's quality values and our chain coverage."""
    q = pd.read_parquet(data.ROOT / "data/final/quality_metrics.parquet")[["entry_id", "geometry_quality", "data_quality"]]
    u = x.dropna(subset=["score8"]).drop_duplicates(score8.KEY).merge(q, on="entry_id").merge(candidates.drop_duplicates("entry_id")[["entry_id", "resolution", "method"]], on="entry_id")
    u = u[u.resolution > 0]
    u["quality"] = score8.quality_term(u.geometry_quality, u.data_quality, u.resolution)
    u["expected"] = u.quality * 100 * u.coverage
    n = u[(u.score8 != 0) & (u.expected.abs() > 100)]
    z = u[(u.score8 == 0) & (u.coverage > 0)]
    ratio = n.score8 / n.expected
    return pd.DataFrame([{"chains_checked": len(n), "same_sign": (ratio > 0).mean(), "within_2_percent": ratio.between(.98, 1.02).mean(), "within_10_percent": ratio.between(.9, 1.1).mean(),
                          "zero_chains_checked": len(z), "zero_chains_with_expected_score_beyond_1": int((z.expected.abs() > 1).sum())}])


def population(c, config):
    """Current, coverage-first and mean score 8 over every complex that can be compared. Uses no quality values of our own."""
    th = config["thresholds"]
    x = c.dropna(subset=["score8_mean"])
    g = x.groupby("complex_id")
    x = x[(g.assembly.transform("size") >= 2) & g.is_current.transform("any")]
    s8 = rm.choose(x, x.score8_mean)
    current = x[x.is_current].set_index("complex_id").assembly
    # Coverage-first differs from the current rule only where some candidate reaches a tier, so all complexes are evaluated.
    first = pd.Series({cid: coverage_first(v, th["coverage_first_tiers"], False, th["em_margin"])[0] for cid, v in x.groupby("complex_id")})
    picks = pd.DataFrame({"current": current, "coverage_first": first, "score8_mean": s8})
    a = x.set_index("assembly")
    sets = x.groupby("complex_id").method.agg(set)
    group = sets.map(lambda m: "mixed" if {XRAY, EM} <= m else "xray_only" if m == {XRAY} else "em_only" if m == {EM} else "other")
    kind, top = x.groupby("complex_id").kind.first(), x.groupby("complex_id").c_min.max()
    rows = []
    for name in picks:
        p = picks[name]
        dc, dr = p.map(a.c_min) - current.map(a.c_min), p.map(a.resolution) - current.map(a.resolution)
        m0, m1, short = current.map(a.method), p.map(a.method), top - p.map(a.c_min)
        d = pd.DataFrame({"changed": p != current, "coverage_better": dc >= .05, "coverage_worse": dc <= -.05, "coverage_worse_20": dc <= -.2, "resolution_better": dr <= -.3, "resolution_worse": dr >= .3,
                          "picks_em": m1 == EM, "xray_to_em": (m0 == XRAY) & (m1 == EM), "em_to_xray": (m0 == EM) & (m1 == XRAY), "below_best_coverage_by_20": short >= .2,
                          "below_50pct_despite_50pct": (p.map(a.c_min) < .5) & (top >= .5), "selected_score8_negative": p.map(a.score8_mean) < 0})
        for by, label in ((group, "group"), (kind, "kind")):
            for k, v in d.groupby(by):
                rows.append({"set": k, "by": label, "strategy": name, "complexes": len(v), **v.sum().to_dict()})
        rows.append({"set": "all", "by": "all", "strategy": name, "complexes": len(d), **d.sum().to_dict()})
    # Assemblies of one entry share every quality value, so only coverage differs.
    pairs = x.groupby(["complex_id", "entry_id"])
    y = x[pairs.c_min.transform("max") - pairs.c_min.transform("min") >= .05]
    y = y.assign(low=y.score8_mean < 0).sort_values(["score8_mean", "assembly"], ascending=[False, True])
    best = y.groupby(["complex_id", "entry_id"]).agg(picked=("assembly", "first"), picked_c_min=("c_min", "first"), best_c_min=("c_min", "max"), negative=("low", "all"), method=("method", "first"), resolution=("resolution", "first")).reset_index()
    best["less_complete"] = best.best_c_min - best.picked_c_min >= .05
    return picks, pd.DataFrame(rows), best


def main():
    config = data.load_config()
    save = lambda v, name: v.round(6).to_csv(data.ROOT / f"results/score8_{name}.csv", index=False)
    candidates = pd.read_parquet(data.ROOT / "data/processed/candidates.parquet")
    segments, chains, maps = load(config)
    keys = score8.chain_scores(segments)
    save(audit(segments, keys), "audit")
    save(divisor(segments, candidates), "divisor")
    x = match(candidates, keys, chains, maps)
    save(freshness(x, candidates), "freshness")
    means = score8.assembly_mean(x).merge(score8.assembly_mean(x, False)[["assembly", "score8_mean"]].rename(columns={"score8_mean": "score8_mean_with_zeros"}), on="assembly")
    c = candidates.merge(means, on="assembly", validate="1:1")
    save(x.groupby("match").agg(chain_copies=("assembly", "size"), assemblies=("assembly", "nunique"), entries=("entry_id", "nunique"), complexes=("complex_id", "nunique")).reset_index(), "chain_matches")
    ok = c.score8_mean.notna()
    g = c.assign(ok=ok, cur=c.is_current & ok).groupby("complex_id").agg(n=("assembly", "size"), ok=("ok", "sum"), cur=("cur", "any"))
    save(pd.DataFrame([{"item": k, "matched": int(a), "total": int(b)} for k, a, b in (
        ("physical core chain copies", (x.match == "matched").sum(), len(x)), ("assemblies with every core chain scored", ok.sum(), len(c)), ("complexes with two or more scored candidates", (g.ok >= 2).sum(), len(g)),
        ("current representatives scored", g.cur.sum(), len(g)), ("complexes compared (both conditions)", ((g.ok >= 2) & g.cur).sum(), len(g)), ("complexes with every candidate scored", (g.ok == g.n).sum(), len(g)),
        ("assembly chain identifiers that differ from the source chain", x.wrong_id_match.sum(), len(x)))]), "matching")
    unmatched = x[x.match.isin(["chain has another accession in export", "chain not in export"])].drop_duplicates(score8.KEY)
    other = keys.groupby(["entry_id", "source_struct_asym_id"]).source_accession.agg(" ".join).rename("accessions_in_export")
    save(unmatched[score8.KEY + ["complex_id"]].join(other, on=score8.KEY[:2]), "remapped_chains")
    method = c.method.where(c.method.isin([XRAY, EM]), "other")
    save(c[ok].assign(method=method, neg=c.score8_mean < 0).groupby("method").agg(assemblies=("assembly", "size"), negative=("neg", "sum")).reset_index(), "negative")
    picks, table, pairs = population(c, config)
    save(table, "population_summary")
    save(pairs, "same_entry")
    folder = data.ROOT / "data/score8"
    folder.mkdir(exist_ok=True)
    used = set(pd.concat([pd.read_parquet(data.ROOT / f"data/{n}/candidates.parquet", columns=["complex_id"]) for n in ("final", "safeguard_test")]).complex_id)
    keep = ["complex_id", "assembly", "chains", "chains_found", "chains_zero", "chains_negative", "score8_mean", "score8_mean_with_zeros"]
    c.loc[c.complex_id.isin(used), keep].to_parquet(folder / "assembly_scores.parquet", index=False, compression="zstd")
    sample = data.ROOT / "data/large_scale/manifest.csv"
    if sample.exists():
        ids = set(pd.read_csv(sample).complex_id)
        c.loc[c.complex_id.isin(ids), keep].to_parquet(sample.parent / "score8.parquet", index=False, compression="zstd")
        v = x[x.complex_id.isin(ids)]
        save(v.groupby("match").agg(chain_copies=("assembly", "size"), assemblies=("assembly", "nunique"), entries=("entry_id", "nunique"), complexes=("complex_id", "nunique")).reset_index(), "sample_chain_matches")
    picks.rename_axis("complex_id").reset_index().to_parquet(data.ROOT / "results/score8_population_picks.parquet", index=False, compression="zstd")


if __name__ == "__main__":
    main()
