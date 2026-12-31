"""Retrieve entry-level quality values for the final assessment and build its metrics table.

Usage: fetch_final.py [api|headers|emdb|build] [--folder data/final]. Without a part all four run. Cached records are reused.
The folder holds candidates.parquet and receives quality_metrics.parquet.
"""
import argparse
import gzip
import hashlib
import json

import pandas as pd

from representative_selection import data, final, quality


def read_headers(cache):
    return {r["entry_id"]: r for r in map(json.loads, (cache / "entry_headers.jsonl").read_text().splitlines())}


def maps_without_qscore(cache, entries):
    """EMDB map of each cryo-EM entry whose validation file has no relative Q-score percentile."""
    headers, out = read_headers(cache), {}
    for e in entries:
        r = final.parse_tag(headers[e]["tag"])
        if r["emdb_id"] and pd.isna(r["q_rel"]):
            out[e] = r["emdb_id"]
    return out


def build(entries, cache, folder):
    """One row per entry with the PDBe values, the validation-file values and their provenance."""
    api = {k: json.loads(gzip.decompress((cache / f"{k}.json.gz").read_bytes())) for k in ("quality", "percentiles")}
    headers, emdb = read_headers(cache), json.loads((cache / "emdb_qscores.json").read_text())
    rows = []
    for e in entries:
        q, p, h = api["quality"][e], api["percentiles"][e], headers[e]
        row = {k: v for k, v in quality.parse_entry(q["raw"], p["raw"], None).items() if k not in ("method", "resolution")}
        relative = lambda k: ((p["raw"] or {}).get(k) or {}).get("relative")
        rows.append({"entry_id": e, **row, "experiment_data_available": {True: "yes", False: "no"}.get((q["raw"] or {}).get("experiment_data_available"), "unknown"),
                     "rfree_rel_api": relative("DCC_Rfree"), "rsrz_rel_api": relative("percent-RSRZ-outliers"), **final.parse_tag(h["tag"]),
                     "q_emdb": (emdb.get(e) or {}).get("q_score"), "pdbe_error": bool(q.get("error") or p.get("error")),
                     "api_retrieved": q["retrieved"], "header_source": h["source"], "header_retrieved": h["retrieved"], "header_status": h["status"],
                     "header_sha256": hashlib.sha256(h["tag"].encode()).hexdigest()})
    table = pd.DataFrame(rows).astype({"rfree_rel_api": float, "rsrz_rel_api": float, "q_emdb": float})
    table.to_parquet(folder / "quality_metrics.parquet", index=False, compression="zstd")
    print(len(table), "entries;", int((~table.has_report).sum()), "without a validation file")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("part", nargs="?", default="all", choices=["all", "api", "headers", "emdb", "build"])
    parser.add_argument("--folder", default="data/final")
    args = parser.parse_args()
    part, folder, config = args.part, data.ROOT / args.folder, data.load_config()
    q, f, cache = config["quality"], config["final"], data.ROOT / "data/cache"
    c = pd.read_parquet(folder / "candidates.parquet")
    c = c[c.method.isin([quality.XRAY, quality.EM]) | c.method.isna()]
    entries = list(dict.fromkeys(c.sort_values("group", key=lambda g: g != "mixed", kind="stable").entry_id))
    if part in ("api", "all"):
        for k in ("quality", "percentiles"):
            quality.fetch_api(entries, k, f"{q['api']}/{q['endpoints'][k]}", cache, f["batch_size"])
            print(k, "ready", flush=True)
    if part in ("headers", "all"):
        quality.fetch_headers(entries, q["validation_xml"], cache, f["header_bytes"], f["workers"])
        print("headers ready", flush=True)
    if part in ("emdb", "all"):
        store = quality.fetch_emdb_qscores(maps_without_qscore(cache, entries), q["emdb_analysis"], cache)
        print("EMDB:", len(store), "entries asked,", sum(r["q_score"] is not None for r in store.values()), "with a Q-score", flush=True)
    if part in ("build", "all"):
        build(sorted(entries), cache, folder)


if __name__ == "__main__":
    main()
