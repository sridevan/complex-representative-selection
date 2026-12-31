"""List or check the data files of the project: category, size, SHA-256 and how each one is obtained.

    data_manifest.py --check   compare the files that are present with data/MANIFEST.csv (files that are not in the repository may be absent)
    data_manifest.py --write   rebuild data/MANIFEST.csv; run it only where every file is present
"""
import argparse
import hashlib
import sys
from pathlib import Path

import pandas as pd

from representative_selection import data

LOCAL = {   # not in the repository
    "data/processed": ("processed", "scripts/prepare_benchmark.py"),
    "data/cache/quality.json.gz": ("retrieved", "scripts/fetch_final.py api"),
    "data/cache/percentiles.json.gz": ("retrieved", "scripts/fetch_final.py api"),
    "data/cache/experiment.json.gz": ("retrieved", "scripts/fetch_quality_metrics.py"),
    "data/cache/entry_headers.jsonl": ("retrieved", "scripts/fetch_final.py headers"),
    "data/cache/emdb_qscores.json": ("retrieved", "scripts/fetch_final.py emdb"),
    "data/cache/validation_xml": ("retrieved", "scripts/fetch_cross_method.py"),
}
BUNDLED = {
    "data/fixtures": ("fixture", "scripts/make_fixtures.py"),
    "data/benchmark": ("frozen benchmark", "scripts/prepare_benchmark.py, fetch_quality_metrics.py, prepare_evidence.py"),
    "data/cross_method": ("frozen benchmark", "scripts/prepare_cross_method.py, fetch_cross_method.py"),
    "data/final": ("frozen benchmark", "scripts/prepare_final.py, fetch_final.py"),
    "data/safeguard_test": ("frozen benchmark", "scripts/prepare_safeguard_test.py, fetch_final.py --folder data/safeguard_test"),
    "data/score8": ("frozen benchmark", "scripts/prepare_score8.py"),
    "data/large_scale": ("frozen benchmark", "scripts/prepare_large_scale.py, prepare_score8.py, fetch_final.py --folder data/large_scale"),
}


def digest(path: Path) -> tuple[int, str]:
    """Size and SHA-256 of a file. For a folder: of the sorted list of its file names and checksums."""
    if path.is_dir():
        parts = [(p.name, *digest(p)) for p in sorted(path.iterdir()) if p.is_file() and not p.name.startswith(".")]
        return sum(n for _, n, _ in parts), hashlib.sha256("\n".join(f"{name} {h}" for name, _, h in parts).encode()).hexdigest()
    with open(path, "rb") as f:
        return path.stat().st_size, hashlib.file_digest(f, "sha256").hexdigest()


def listing(config: dict) -> list[dict]:
    rows = [{"path": f"RS_INPUT_DIR/{v['path']}", "file": data.input_path(config, k), "category": "source snapshot", "in_repository": "no", "obtained_from": "see data/README.md"} for k, v in config["inputs"].items()]
    export = config["reconciliation"]["ranking_export"]["path"]
    rows.append({"path": f"RS_INPUT_DIR/{export}", "file": data.input_path(config, "coverage_zip").parent / export, "category": "source snapshot", "in_repository": "no", "obtained_from": "see data/README.md"})
    for where, included in ((LOCAL, "no"), (BUNDLED, "yes")):
        for name, (category, how) in where.items():
            p = data.ROOT / name
            files = sorted(x for x in p.iterdir() if x.is_file() and not x.name.startswith(".")) if p.is_dir() and name != "data/cache/validation_xml" else [p]
            rows += [{"path": x.relative_to(data.ROOT).as_posix(), "file": x, "category": category, "in_repository": included, "obtained_from": how} for x in files]
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--check", action="store_true")
    args, target = parser.parse_args(), data.ROOT / "data/MANIFEST.csv"
    rows = listing(data.load_config())
    if args.write:
        missing = [r["path"] for r in rows if not r["file"].exists()]
        if missing:
            sys.exit("missing: " + ", ".join(missing))
        t = pd.DataFrame([{**{k: r[k] for k in ("path", "category", "in_repository")}, **dict(zip(("bytes", "sha256"), digest(r["file"]))), "obtained_from": r["obtained_from"]} for r in rows])
        t.to_csv(target, index=False)
        print(t.groupby(["category", "in_repository"]).bytes.agg(["size", "sum"]).to_string())
        return
    known, files = pd.read_csv(target).set_index("path"), {r["path"]: r["file"] for r in rows}
    state = {p: "absent" if p not in files or not files[p].exists() else "same" if digest(files[p])[1] == h else "different" for p, h in known.sha256.items()}
    bad = [p for p, s in state.items() if s == "different" or (s == "absent" and known.in_repository[p] == "yes")]
    print("\n".join(f"{state[p]}: {p}" for p in bad) or "every bundled file matches the manifest")
    absent = sum(s == "absent" for s in state.values())
    print(f"{sum(s == 'same' for s in state.values())} files match, {absent} absent, {sum(s == 'different' for s in state.values())} different")
    sys.exit(bool(bad))


if __name__ == "__main__":
    main()
