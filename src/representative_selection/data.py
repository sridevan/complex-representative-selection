"""Input loading, eligibility rules and benchmark sampling."""
import hashlib
import io
import os
import re
import zipfile
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from .coverage import ASSEMBLY_KEY, aggregate, top_sets

ROOT = Path(__file__).resolve().parents[2]
CHAIN_KEY = ASSEMBLY_KEY + ["assembly_struct_asym_id"]
_ACCESSION = r"(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-\d+)?"
_COMPONENT = re.compile(rf"^{_ACCESSION}(?:::{_ACCESSION})*_\d+$")


def load_config(path: Path | None = None) -> dict:
    return yaml.safe_load((path or ROOT / "config/benchmark.yaml").read_text())


def input_path(config: dict, name: str) -> Path:
    base = Path(os.environ.get("RS_INPUT_DIR", ROOT.parent))
    return base / config["inputs"][name]["path"]


def verify_inputs(config: dict) -> None:
    """Raise if an input is missing or differs from the recorded snapshot."""
    for name, spec in config["inputs"].items():
        path = input_path(config, name)
        with path.open("rb") as handle:
            digest = hashlib.file_digest(handle, "sha256").hexdigest()
        if digest != spec["sha256"]:
            raise ValueError(f"{path} does not match the recorded checksum")


def _read_zip(path: Path, member: str, columns: list[str]) -> pd.DataFrame:
    """Read text columns of a CSV inside a zip. Empty strings are kept, so a chain named NA is not lost."""
    with zipfile.ZipFile(path) as z:
        name = next(n for n in z.namelist() if n.endswith("/" + member) and not n.startswith("__MACOSX"))
        return pd.read_csv(io.BytesIO(z.read(name)), usecols=columns, dtype=str, keep_default_na=False,
                           engine="pyarrow")[columns]


def load_inputs(config: dict) -> dict[str, pd.DataFrame]:
    cov, cpx = input_path(config, "coverage_zip"), input_path(config, "complexes_zip")
    jobs = {
        "complexes": (cpx, "assemblies_data_111226.csv",
                      ["PDB_COMPLEX_ID", "ASSEMBLIES", "ASSEMBLY_STRING", "ASSEMBLY_NAME", "IS_REPRESENTATIVE"]),
        "coverage": (cov, "assembly_coverage.csv", ASSEMBLY_KEY + ["min_core_protein_coverage"]),
        "chains": (cov, "assembly_chains.csv",
                   CHAIN_KEY + ["entity_id", "assembly_auth_asym_id", "component_type", "component_role",
                                "is_chimeric", "coverage"]),
        "mappings": (cov, "assembly_chain_mappings.csv", CHAIN_KEY + ["accession"]),
    }
    with ThreadPoolExecutor(len(jobs)) as pool:
        out = dict(zip(jobs, pool.map(lambda a: _read_zip(*a), jobs.values())))
    m = pd.read_csv(input_path(config, "entry_methods"), dtype={"ID": str}, keep_default_na=False, na_values={"RESOLUTION": [""]})
    out["methods"] = pd.DataFrame({"entry_id": m.ID, "method": m.METHOD.str.lower(), "resolution": m.RESOLUTION})
    return out


def archive_resolution() -> pd.DataFrame:
    """Number of PDB entries per resolution value, all methods."""
    return pd.read_csv(ROOT / "config/resolution_reference.csv")


def load_candidates(folder: Path) -> pd.DataFrame:
    """Candidate assemblies of one set with the quality values of their entries.

    Method and resolution are filled from the validation file if the assembly data have none.
    """
    t = pd.read_parquet(folder / "candidates.parquet").merge(pd.read_parquet(folder / "quality_metrics.parquet"), on="entry_id", how="left", validate="m:1")
    t["method_from_report"] = t.method.isna() & t.xml_method.notna()
    t["method"], t["resolution"] = t.method.fillna(t.xml_method), t.resolution.fillna(t.xml_resolution)
    return t


def load_benchmark() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """The first benchmark (60 complexes): complexes, candidates, core chains and quality values."""
    bench, text = ROOT / "data/benchmark", {"entry_id": str, "assembly_id": str}
    return (pd.read_csv(bench / "benchmark_complexes.csv"), pd.read_csv(bench / "candidates.csv", dtype=text, keep_default_na=False,
            na_values={"resolution": [""], "method": [""]}), pd.read_csv(bench / "core_chains.csv", dtype=str, keep_default_na=False).astype({"coverage": float}),
            pd.read_csv(bench / "quality_metrics.csv", dtype=text))


def is_uniprot_string(assembly_string: str) -> bool:
    return all(_COMPONENT.match(t) for t in assembly_string.split(","))


def composition(assembly_string: str) -> frozenset:
    """Copies per label. Repeated labels are summed."""
    total = Counter()
    for token in assembly_string.split(","):
        label, copies = token.rsplit("_", 1)
        total[label] += int(copies)
    return frozenset(total.items())


def build_population(inputs: dict) -> dict[str, pd.DataFrame]:
    """Apply the eligibility rules. Returns candidates, core chains, excluded assemblies and the funnel."""
    ad = inputs["complexes"].rename(columns={"PDB_COMPLEX_ID": "complex_id", "ASSEMBLIES": "assembly"})
    ad[ASSEMBLY_KEY] = ad.assembly.str.rsplit("_", n=1, expand=True)
    ad["is_current"] = ad.IS_REPRESENTATIVE == "1"
    current = ad[ad.is_current].set_index("complex_id").assembly
    funnel, excluded = [], []

    def step(name, frame):
        n = frame.groupby("complex_id").size()
        funnel.append({"step": name, "assemblies": len(frame), "complexes": len(n), "complexes_ge2": int((n >= 2).sum())})

    def drop(frame, mask, reason):
        excluded.append(frame.loc[mask, ["complex_id", "assembly", "is_current"]].assign(reason=reason))
        return frame[~mask]

    step("complexes snapshot", ad)
    a = drop(ad, ~ad.assembly.isin(inputs["coverage"].entry_id + "_" + inputs["coverage"].assembly_id), "not_in_coverage_snapshot")
    step("in both snapshots", a)
    strings = pd.Series(a.ASSEMBLY_STRING.unique())
    a = drop(a, ~a.ASSEMBLY_STRING.isin(strings[strings.map(is_uniprot_string)]), "core_not_all_uniprot")
    step("all core components UniProt-mapped", a)

    chains = inputs["chains"].merge(a[ASSEMBLY_KEY + ["assembly", "complex_id"]], on=ASSEMBLY_KEY)
    bound = set(chains.loc[chains.component_role == "bound", "assembly"])
    no_role = set(chains.loc[~chains.component_role.isin(["core", "bound"]), "assembly"])
    core = chains[chains.component_role == "core"].copy()
    maps = inputs["mappings"].drop_duplicates().groupby(CHAIN_KEY, sort=False).accession.agg(["nunique", "first"]).reset_index()
    core = core.merge(maps.rename(columns={"nunique": "n_acc", "first": "accession"}), on=CHAIN_KEY, how="left")
    core["coverage"] = pd.to_numeric(core.coverage, errors="coerce")

    chimeric = set(core.loc[(core.is_chimeric == "1") | (core.n_acc > 1), "complex_id"])
    chimeric |= set(a.loc[a.ASSEMBLY_STRING.str.contains("::", regex=False), "complex_id"])
    a = drop(a, a.complex_id.isin(chimeric), "chimeric_core_complex")
    step("no chimeric core protein in the complex", a)

    core = core[core.assembly.isin(a.assembly)]
    unclear = no_role | set(core.loc[(core.component_type != "mapped_protein") | core.n_acc.isna()
                                     | ~core.is_chimeric.isin(["0"]), "assembly"])
    a = drop(a, a.assembly.isin(unclear), "ambiguous_core_mapping")
    core = core[core.assembly.isin(a.assembly)]
    counts = core.groupby(["assembly", "accession"]).size().reset_index(name="n")
    counts["item"] = list(zip(counts.accession, counts.n))
    observed = counts.groupby("assembly").item.agg(frozenset)
    expected = {s: composition(s) for s in a.ASSEMBLY_STRING.unique()}
    same = pd.Series([observed.get(x) == expected[s] for x, s in zip(a.assembly, a.ASSEMBLY_STRING)], index=a.index, dtype=bool)
    a = drop(a, ~same, "composition_mismatch")
    step("core mapping clear and composition verified", a)
    a = drop(a, a.assembly.isin(set(core.loc[core.coverage.isna(), "assembly"])), "unknown_chain_coverage")
    step("coverage known for every core chain", a)
    if (a.groupby("complex_id").ASSEMBLY_STRING.nunique() > 1).any():
        raise ValueError("a complex has more than one core composition")
    a = drop(a, a.groupby("complex_id").assembly.transform("size") < 2, "single_candidate")
    step("at least two candidates", a)
    a = drop(a, ~a.complex_id.map(current).isin(set(a.assembly)), "current_representative_not_eligible")
    step("current representative eligible", a)

    core = core[core.assembly.isin(a.assembly)][ASSEMBLY_KEY + [
        "assembly", "complex_id", "entity_id", "assembly_struct_asym_id", "assembly_auth_asym_id", "accession", "coverage"]]
    c = a.merge(aggregate(core), on=ASSEMBLY_KEY, validate="1:1").merge(inputs["methods"], on="entry_id", how="left")
    c["has_bound"] = c.assembly.isin(bound)
    c["kind"] = np.where(c.n_core_chains == 1, "monomer", np.where(c.n_accessions == 1, "homomer", "heteromer"))
    c = c.rename(columns={"ASSEMBLY_STRING": "composition", "ASSEMBLY_NAME": "name"}).drop(columns="IS_REPRESENTATIVE")
    return {"candidates": c.sort_values(["complex_id", "assembly"], ignore_index=True), "chains": core.reset_index(drop=True),
            "excluded": pd.concat(excluded, ignore_index=True), "funnel": pd.DataFrame(funnel)}


def compare_aggregation(c: pd.DataFrame) -> pd.DataFrame:
    """Per complex: the most complete candidate by minimum and by harmonic mean, and whether they can agree."""
    g = c.groupby("complex_id")
    out = g.agg(kind=("kind", "first"), composition=("composition", "first"), n_candidates=("assembly", "size"),
                n_entries=("entry_id", "nunique"), n_core_chains=("n_core_chains", "first"), n_accessions=("n_accessions", "first"))
    for name, order in (("min", ["c_min", "c_harm"]), ("harm", ["c_harm", "c_min"]), ("harm_acc", ["c_harm_acc", "c_min"])):
        pick = c.sort_values(order + ["assembly"], ascending=[False, False, True]).drop_duplicates("complex_id").set_index("complex_id")
        for column in ("assembly", "c_min", "c_max", "c_harm", "c_mean"):
            out[f"{name}_pick_{column}"] = pick[column]
    tops = {k: top_sets(c, k) for k in ("c_min", "c_harm", "c_harm_acc", "c_mean", "c_geom")}
    for name, x, y in (("min_vs_harm", "c_min", "c_harm"), ("harm_vs_harm_acc", "c_harm", "c_harm_acc"),
                       ("min_vs_mean", "c_min", "c_mean"), ("harm_vs_mean", "c_harm", "c_mean"), ("min_vs_geom", "c_min", "c_geom")):
        out[f"disagree_{name}"] = [not (tops[x][i] & tops[y][i]) for i in out.index]
    cur = c[c.is_current].set_index("complex_id")
    for column in ("assembly", "c_min", "c_harm"):
        out[f"current_{column}"] = cur[column]
    out["c_min_range"] = g.c_min.max() - g.c_min.min()
    out["c_harm_range"] = g.c_harm.max() - g.c_harm.min()
    return out.reset_index()


def benchmark_pools(c: pd.DataFrame, summary: pd.DataFrame, negative: pd.DataFrame, max_candidates: int) -> dict[str, list[str]]:
    """Eligible complexes per stratum. Uses coverage, method and entry counts only; no quality value or new score."""
    s = summary.set_index("complex_id")
    s = s[(s.n_core_chains >= 2) & (s.n_candidates <= max_candidates)]
    het, hom = s.kind == "heteromer", s.kind == "homomer"
    imbalanced = set(c.loc[(c.c_min < 0.5) & (c.c_max - c.c_min >= 0.5), "complex_id"])
    methods = c.groupby("complex_id").method.agg(set)
    mixed = {i for i, m in methods.items() if {"x-ray diffraction", "electron microscopy"} <= m}
    known = c.groupby("complex_id").assembly.agg(set)
    neg = {r.pdb_complex_id for r in negative.itertuples()
           if r.pdb_complex_id in known.index and {r.assembly_1, r.assembly_2} <= known[r.pdb_complex_id]}
    gap_min = s.min_pick_c_min - s.harm_pick_c_min
    gap_harm = s.harm_pick_c_harm - s.min_pick_c_harm
    masks = {
        "heteromer_min_harmonic_disagree": het & s.disagree_min_vs_harm & (gap_min >= 0.01) & (gap_harm >= 0.01),
        "heteromer_imbalanced": het & s.index.isin(imbalanced) & (s.c_min_range >= 0.05),
        "incomplete_representative": (s.current_c_min < 0.5) & (s.min_pick_c_min >= 0.9),
        "negative_score_case": s.index.isin(neg),
        "xray_and_em": s.index.isin(mixed),
        "homomer_multi_entry": hom & (s.n_entries >= 2),
        "homomer_same_entry": hom & (s.n_entries == 1) & (s.c_min_range >= 0.05),
        "control_similar_coverage": (s.n_entries >= 2) & (s.c_min_range <= 0.02) & (s.c_harm_range <= 0.02),
    }
    return {k: sorted(s.index[m]) for k, m in masks.items()}


def sample_benchmark(pools: dict[str, list[str]], sizes: dict[str, int], seed: int) -> pd.DataFrame:
    """Random draw per stratum, in the configured order and without reusing a complex."""
    rng, used, rows = np.random.default_rng(seed), set(), []
    for name, size in sizes.items():
        available = [i for i in pools[name] if i not in used]
        if len(available) < size:
            raise ValueError(f"stratum {name} has only {len(available)} complexes")
        chosen = sorted(rng.choice(available, size=size, replace=False).tolist())
        used.update(chosen)
        rows += [{"complex_id": i, "stratum": name, "pool_size": len(pools[name])} for i in chosen]
    return pd.DataFrame(rows)
