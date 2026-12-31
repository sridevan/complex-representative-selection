"""Retrieve quality data for the benchmark entries only. Cached records are reused."""
import pandas as pd

from representative_selection import data, quality


def main():
    q = data.load_config()["quality"]
    bench, cache = data.ROOT / "data/benchmark", data.ROOT / "data/cache"
    cache.mkdir(parents=True, exist_ok=True)
    candidates = pd.read_csv(bench / "candidates.csv", dtype={"entry_id": str, "assembly_id": str}, keep_default_na=False)
    entries = sorted(candidates.entry_id.unique())
    raw = {k: quality.fetch_api(entries, k, f"{q['api']}/{path}", cache, q["batch_size"]) for k, path in q["endpoints"].items()}
    rows = [{"entry_id": e, **quality.parse_entry(*(raw[k][e]["raw"] for k in ("quality", "percentiles", "experiment"))),
             "retrieved": raw["quality"][e]["retrieved"]} for e in entries]
    table = pd.DataFrame(rows)
    em = table.loc[table.method == "electron microscopy", "entry_id"].tolist()
    quality.fetch_xml(em, q["validation_xml"], cache)
    extra = pd.DataFrame([{"entry_id": e, **quality.parse_xml(cache / "validation_xml" / f"{e}.xml.gz")} for e in em],
                         columns=["entry_id", *quality.XML_FIELDS.values()])
    table = table.merge(extra, on="entry_id", how="left")
    table.to_csv(bench / "quality_metrics.csv", index=False)
    fields = [c for c in table if c not in ("entry_id", "retrieved")]
    missing = table.assign(method=table.method.fillna("unknown")).groupby("method")[fields[1:]].agg(lambda x: x.isna().sum())
    missing.insert(0, "entries", table.method.fillna("unknown").value_counts())
    missing.to_csv(data.ROOT / "results/quality_missing_by_method.csv")
    print(missing.T.to_string())


if __name__ == "__main__":
    main()
