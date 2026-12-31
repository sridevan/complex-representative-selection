"""Check the score, the policy and the Phase 3 results against fixed reference values. Needs no network access.

    verify_benchmark.py quick   select representatives for the 58 complexes in data/fixtures and compare with the expected ones (a few seconds)
    verify_benchmark.py full    compare the tables written by run_large_scale.py with config/phase3_reference.json

The exit code is 1 if a check fails.
"""
import argparse
import hashlib
import json
import sys

import numpy as np
import pandas as pd

from representative_selection import coverage, data, final, raw_metrics as rm, strategies
from representative_selection.quality import EM, XRAY


class Checks:
    def __init__(self):
        self.count, self.failed = 0, []

    def equal(self, name, found, expected):
        self.count += 1
        if found != expected:
            self.failed.append(f"{name}: found {found}, expected {expected}")

    def same(self, name, found: pd.Series, expected: pd.Series):
        """Compare selections by complex; each complex is one check."""
        found = found.reindex(expected.index)
        self.count += len(expected)
        wrong = expected.index[~((found == expected) | (found.isna() & expected.isna()))]
        self.failed += [f"{name}, {i}: found {found[i]}, expected {expected[i]}" for i in wrong]

    def close(self, name, found, expected, tolerance=1e-9):
        self.count += 1
        if not np.allclose(found, expected, atol=tolerance, rtol=0, equal_nan=True):
            self.failed.append(f"{name}: values differ")


def score_by_hand(t: pd.DataFrame) -> np.ndarray:
    """S written out with the published numbers, independent of the package and the configuration."""
    fit = np.where(t.method == XRAY, 17 * t.fit_value, np.where(t.method == EM, 6 * (1 - t.fit_value) + 1.5, np.nan))
    return (t.c_min / (t.resolution + 3 * (1 - t.g) + fit)).to_numpy()


def quick(check: Checks):
    folder, config = data.ROOT / "data/fixtures", data.load_config()
    text = {"entry_id": str, "assembly_id": str, "assembly_struct_asym_id": str}
    t = pd.read_csv(folder / "candidates.csv", dtype=text).merge(pd.read_csv(folder / "entries.csv", dtype=text), on="entry_id", how="left", validate="m:1")
    t["method"], t["resolution"] = t.method.fillna(t.xml_method), t.resolution.fillna(t.xml_resolution)
    chains = pd.read_csv(folder / "chains.csv", dtype=text, keep_default_na=False).astype({"coverage": float})
    lowest = coverage.aggregate(chains).assign(assembly=lambda v: v.entry_id + "_" + v.assembly_id).set_index("assembly").c_min
    check.close("lowest core-chain coverage", lowest[t.assembly], t.c_min)
    t = t.join(final.geometry(t)).join(rm.fit_values(t))
    t["S"] = strategies.score(t, config)
    check.close("S", t.S, np.where(t.S.notna(), score_by_hand(t), np.nan))
    expected = pd.read_csv(folder / "expected.csv").set_index("complex_id")
    current = t[t.is_current].set_index("complex_id").assembly
    picks, state = strategies.layers(t, config, current)
    picks["current"], picks["coverage_first"] = current, strategies.coverage_first(t, config)
    same, _ = strategies.pick_all(strategies.matched(t)[0], config, [strategies.SCORE8])
    picks[strategies.SCORE8] = same[strategies.SCORE8].reindex(picks.index)
    for k in picks:
        check.same(k, picks[k], expected[k])
    for k in state:
        check.same(k, state[k], expected[k])
    shuffled = strategies.layers(t.sample(frac=1, random_state=0).reset_index(drop=True), config, current)[0]
    check.same("row order", shuffled[strategies.POLICY_V2], picks[strategies.POLICY_V2])


def full(check: Checks):
    folder, r = data.ROOT / "data/large_scale", json.loads((data.ROOT / "config/phase3_reference.json").read_text())
    read = lambda name: pd.read_csv(data.ROOT / f"results/phase3_{name}.csv")
    check.equal("frozen manifest", hashlib.sha256((folder / "manifest.csv").read_bytes()).hexdigest(), r["manifest_sha256"])
    m, population = pd.read_csv(folder / "manifest.csv"), read("population").groupby("kind").population.sum()
    table = read("matched_population").query("outcome == 'compared'").set_index("kind").complexes
    for name, found in (("population", population), ("sample", m.kind.value_counts()), ("matched", table)):
        check.equal(f"{name}, all", int(found.sum()), r[name]["all"])
        for kind in ("monomer", "homomer", "heteromer"):
            check.equal(f"{name}, {kind}", int(found[kind]), r[name][kind])
    check.equal("examined before", int((m.earlier_use != "none").sum()), r["seen_before"])
    e = read("estimates").set_index(["set", "against", "strategy", "domain", "measure"])
    for which in ("matched", "full"):
        for domain, strategies_ in r[f"{which}_set"].items():
            denominator = r["matched" if which == "matched" else "sample"][domain]
            for strategy, values in strategies_.items():
                for measure, expected in values.items():
                    row = e.loc[(which, "current", strategy, domain, measure)]
                    check.equal(f"{which} set, {domain}, {strategy}, {measure}", (int(row["count"]), int(row["of"])), (expected, denominator))
    for measure, expected in r["monomer_score8_against_S"].items():
        check.equal(f"monomers, score 8 against S, {measure}", int(e.loc[("matched", "S", "score8_mean", "monomer", measure), "count"]), expected)
    states = read("policy_states").query("domain == 'all'").set_index("measure")["count"]
    for measure, expected in r["policy_states"].items():
        check.equal(f"policy, {measure}", int(states[measure]), expected)
    digest = lambda s: hashlib.sha256("\n".join(f"{i} {v}" for i, v in s.sort_index().items()).encode()).hexdigest()
    for which, name in (("full", "full_picks"), ("matched", "matched_picks")):
        picks = read(name).set_index("complex_id")
        for strategy, expected in r["selections_sha256"][which].items():
            check.equal(f"selections, {which} set, {strategy}", digest(picks[strategy]), expected)
    t = pd.read_parquet(data.ROOT / "results/phase3_candidates.parquet")
    check.equal("candidates", len(t), r["candidates"])
    check.equal("entries", t.entry_id.nunique(), r["entries"])
    check.close("S", t.S, np.where(t.S.notna(), score_by_hand(t), np.nan))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("mode", nargs="?", default="quick", choices=["quick", "full"])
    mode, check = parser.parse_args().mode, Checks()
    {"quick": quick, "full": full}[mode](check)
    for line in check.failed[:50]:
        print("FAILED", line)
    print(f"{mode}: {check.count - len(check.failed)} of {check.count} checks passed")
    sys.exit(bool(check.failed))


if __name__ == "__main__":
    main()
