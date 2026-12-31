"""Retrieve quality data for the mixed-method benchmark and its calibration sample. Cached files are reused."""
import hashlib
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone

import pandas as pd

from representative_selection import cross_method, data, quality

TEXT = {"entry_id": str, "assembly_id": str, "assembly_struct_asym_id": str, "chain": str}


def main():
    config = data.load_config()
    q, folder, cache = config["quality"], data.ROOT / "data/cross_method", data.ROOT / "data/cache"
    read = lambda name: pd.read_csv(folder / name, dtype=TEXT, keep_default_na=False, na_values={"resolution": [""], "coverage": [""]})
    entries = sorted(set(read("candidates.csv").entry_id) | set(read("calibration_candidates.csv").entry_id))
    raw = {k: quality.fetch_api(entries, k, f"{q['api']}/{path}", cache, q["batch_size"]) for k, path in q["endpoints"].items()}
    print("API records ready", flush=True)
    quality.fetch_xml(entries, q["validation_xml"], cache, config["cross_method"]["workers"])
    print("validation files ready", flush=True)
    paths = [cache / "validation_xml" / f"{e}.xml.gz" for e in entries]
    with ProcessPoolExecutor(4) as pool:
        parsed = list(pool.map(cross_method.parse_validation, paths, chunksize=20))
    rows, sums = [], []
    for e, path, (row, residue) in zip(entries, paths, parsed):
        api = quality.parse_entry(*(raw[k][e]["raw"] for k in ("quality", "percentiles", "experiment")))
        row = {f"xml_{k}" if k == "rfree" else k: v for k, v in row.items()}
        rows.append({"entry_id": e, **api, **quality.parse_xml(path), **quality.parse_map_fit(path), **row,
                     "api_retrieved": raw["quality"][e]["retrieved"], "xml_source": q["validation_xml"].format(mid=e[-3:-1], entry=e),
                     "xml_retrieved": datetime.fromtimestamp(path.stat().st_mtime, timezone.utc).isoformat(timespec="seconds"),
                     "xml_sha256": hashlib.sha256(path.read_bytes()).hexdigest() if path.stat().st_size else ""})
        sums.append(residue.assign(entry_id=e))
    table = pd.DataFrame(rows)
    table.to_csv(folder / "quality_metrics.csv", index=False)
    fit = cross_method.core_fit(read("core_chains.csv"), pd.concat([x for x in sums if len(x)]))
    fit.round(5).to_csv(folder / "core_fit.csv")
    print(table.groupby("method").agg(lambda x: x.isna().sum()).T.to_string())
    print(len(fit), fit.notna().sum().to_dict())


if __name__ == "__main__":
    main()
