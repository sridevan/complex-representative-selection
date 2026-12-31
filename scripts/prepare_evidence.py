"""Build the X-ray resolution reference and the extra evidence and diagnostic values from cached records. No network access."""
import gzip
import hashlib
import json
from datetime import datetime, timezone

import pandas as pd

from representative_selection import data, quality


def main():
    config = data.load_config()
    path = data.input_path(config, "entry_methods")
    if hashlib.sha256(path.read_bytes()).hexdigest() != config["inputs"]["entry_methods"]["sha256"]:
        raise SystemExit(f"{path.name} does not match its checksum")
    archive = pd.read_csv(path, dtype=str, keep_default_na=False)
    resolution = pd.to_numeric(archive.loc[archive.METHOD == quality.XRAY, "RESOLUTION"], errors="coerce").dropna()
    counts = resolution[resolution > 0].round(2).value_counts().sort_index()
    counts.rename_axis("resolution").rename("n_entries").to_csv(data.ROOT / "config/resolution_reference_xray.csv")

    cache = data.ROOT / "data/cache"
    experiment = json.loads(gzip.decompress((cache / "experiment.json.gz").read_bytes()))
    metrics = pd.read_csv(data.ROOT / "data/benchmark/quality_metrics.csv", dtype={"entry_id": str})
    rows = []
    for entry, method in zip(metrics.entry_id, metrics.method):
        first = (experiment[entry]["raw"] or [{}])[0]
        row = {"entry_id": entry, "r_work": first.get("r_work"), "r_free_reported": first.get("r_free")}
        xml = cache / "validation_xml" / f"{entry}.xml.gz"
        if method == quality.EM:
            row |= quality.parse_map_fit(xml)
            row |= {"xml_source": config["quality"]["validation_xml"].format(mid=entry[-3:-1], entry=entry),
                    "xml_retrieved": datetime.fromtimestamp(xml.stat().st_mtime, timezone.utc).isoformat(timespec="seconds"),
                    "xml_sha256": hashlib.sha256(xml.read_bytes()).hexdigest()}
        rows.append(row)
    table = pd.DataFrame(rows)
    table.insert(3, "r_gap", (table.r_free_reported.astype(float) - table.r_work.astype(float)).round(4))
    table.to_csv(data.ROOT / "data/benchmark/evidence_metrics.csv", index=False)
    print(f"{counts.sum():,} X-ray reference entries; {len(table)} benchmark entries")
    print(table.drop(columns="entry_id").notna().sum().to_string())


if __name__ == "__main__":
    main()
