"""Draw and freeze the 15% sample of eligible complexes. Uses type, method, candidate count and coverage only; no quality value or score.

Writes data/large_scale/: manifest.csv, manifest.json, candidates.parquet and components.parquet. A frozen manifest is not replaced
unless --redraw is given; without it the draw is repeated and compared.
"""
import argparse
import hashlib
import json
from datetime import datetime, timezone

import pandas as pd

from representative_selection import data, sampling


def earlier_use():
    """Complexes whose quality values or scores were examined in Phase 1 or 2, including the calibration sample."""
    used = {}
    for name in ("benchmark/benchmark_complexes", "cross_method/benchmark_complexes", "cross_method/calibration_candidates"):
        used.update(dict.fromkeys(pd.read_csv(data.ROOT / f"data/{name}.csv").complex_id, name.split("/")[0] if "calibration" not in name else "calibration"))
    for name in ("safeguard_test", "final"):
        used.update(dict.fromkeys(pd.read_parquet(data.ROOT / f"data/{name}/candidates.parquet", columns=["complex_id"]).complex_id, name))
    return used


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--redraw", action="store_true")
    args = parser.parse_args()
    config = data.load_config()
    k = config["large_scale"]
    c = pd.read_parquet(data.ROOT / "data/processed/candidates.parquet")
    d = sampling.describe(c, k["candidate_classes"], k["varied_coverage"])
    d["stratum"] = sampling.strata(d, k["smallest_stratum"])
    m = sampling.draw(d, k["fraction"], k["seed"])
    used = earlier_use()
    m["earlier_use"] = m.complex_id.map(used).fillna("none")
    m["weight"] = m.weight.round(6)
    folder = data.ROOT / "data/large_scale"
    folder.mkdir(parents=True, exist_ok=True)
    text = m.to_csv(index=False)
    path = folder / "manifest.csv"
    if path.exists() and not args.redraw:
        if path.read_text() != text:
            raise ValueError("the draw differs from the frozen manifest")
        print("frozen manifest reproduced")
    else:
        path.write_text(text)
        (folder / "manifest.json").write_text(json.dumps({"frozen_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"), "sha256": hashlib.sha256(text.encode()).hexdigest(), "seed": k["seed"], "fraction": k["fraction"],
            "population": d.kind.value_counts().to_dict(), "sample": m.kind.value_counts().to_dict(), "strata": int(m.stratum.nunique()), "score": "phase2-raw-v1", "policy": "phase2-policy-v2",
            "inputs": {n: v["sha256"] for n, v in config["inputs"].items()}, "note": "written before any quality value of the new complexes was retrieved"}, indent=2) + "\n")
    sizes = d.groupby(["kind", "method_group", "stratum"]).size().rename("population").reset_index().merge(m.groupby("stratum").size().rename("sampled").reset_index(), on="stratum")
    sizes.to_csv(data.ROOT / "results/phase3_strata.csv", index=False)
    d.groupby(["kind", "method_group"]).size().rename("population").reset_index().merge(m.groupby(["kind", "method_group"]).agg(sampled=("complex_id", "size"), seen_before=("earlier_use", lambda v: int((v != "none").sum()))).reset_index()).to_csv(data.ROOT / "results/phase3_population.csv", index=False)
    x = c[c.complex_id.isin(m.complex_id)].assign(group=lambda v: v.complex_id.map(m.set_index("complex_id").method_group))
    keep = ["group", "complex_id", "assembly", "entry_id", "name", "composition", "kind", "is_current", "n_core_chains", "n_accessions", "c_min", "c_max", "c_mean", "c_harm", "method", "resolution", "has_bound"]
    x[keep].to_parquet(folder / "candidates.parquet", index=False, compression="zstd")
    ch = pd.read_parquet(data.ROOT / "data/processed/core_chains.parquet")
    ch[ch.assembly.isin(set(x.assembly))].groupby(["complex_id", "assembly", "accession"]).coverage.agg(copies="size", lowest="min", highest="max").reset_index().to_parquet(folder / "components.parquet", index=False, compression="zstd")
    print(m.groupby("kind").size().to_dict(), m.stratum.nunique(), "strata, smallest sample", m.groupby("stratum").size().min(), "|", len(x), "candidates,", x.entry_id.nunique(), "entries | seen before", int((m.earlier_use != "none").sum()))


if __name__ == "__main__":
    main()
