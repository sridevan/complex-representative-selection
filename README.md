# Representative selection for PDBe-KB Complexes

A research benchmark of methods for choosing the representative structure of a PDB-CPX complex. It compares today's choice with methods that also consider **how much of each protein is observed**.

> **Status: exploratory research.** This is not PDBe's production method or an official PDBe product, and it changes no PDBe assignment. **Manual structural validation is still pending**, so the results show measured differences, not proof of better choices.

- **Main report:** [Phase 3 large-scale benchmark](reports/phase3_large_scale_benchmark.md)
- **One-page summary:** [for discussion](reports/phase3_summary.md)
- **Main notebook:** [08_large_scale_benchmark.ipynb](notebooks/08_large_scale_benchmark.ipynb)

## Why coverage matters

A PDB-CPX complex groups assemblies with the same protein composition, and one of them represents it. Today's rule uses experimental method and resolution, but not coverage. A high-resolution fragment can therefore represent a complex that also has a nearly complete structure. In 1,079 of 42,550 eligible complexes, the representative covers less than half of a core protein although a structure covering at least half exists.

## Scope

- **Compared:** assemblies of the same PDB-CPX complex. Different complexes are never compared.
- **Included:** monomers, homomers and heteromers whose core proteins are all mapped to UniProt.
- **Excluded:** complexes with chimeric core proteins. Bound macromolecules do not affect the score.

## Method

There are two separate parts: a **score** for each assembly, and **rules** that use the scores to choose a representative.

### 1. Score (`phase2-raw-v1`)

```
S = C_min / E
E = d + 3 × (1 − G/100) + F
F = 17 × R-free               X-ray
F = 6 × (1 − Q) + 1.5         cryo-EM
```

| Symbol | Meaning |
|---|---|
| `C_min` | lowest observed coverage (0–1) of any core protein chain, so one poorly covered chain cannot be hidden by the others |
| `d` | resolution in Å |
| `G` | PDBe `geometry_quality` (0–100) |
| `R-free` | wwPDB-recalculated value, or the author-reported one if there is none |
| `Q` | cryo-EM Q-score from the wwPDB validation file, or from EMDB if there is none |

`E` acts as an effective resolution in Å: poor geometry or fit makes it larger. Higher `S` is better. The score of an assembly does not depend on the other candidates. If an input is missing, there is no score; missing values are never treated as zero.

### 2. Selection rules (`phase2-policy-v2`)

The highest `S` wins, with three rules that never change a score:

1. **Safeguard:** nothing worse than 6 Å is selected if a scored structure at 4 Å or better exists.
2. **Missing data:** if a structure without a score could win, or nothing has a score, the coverage-first rule decides. It applies today's rule to structures with at least 85% coverage, then 80%, and otherwise keeps the current representative.
3. **Replacement (provisional):** the current representative stays unless the new score is at least 10% better.

The definitions are frozen in `config/raw_metrics_frozen.json` and `config/policy_v2.json`. The code is in `raw_metrics.py`, `policy.py` and `strategies.py`.

### Comparison with `ranking_score_8`

PDBe's stored `ranking_score_8` ranks single chains for a UniProt accession. For monomers it is used here directly. For other complexes we take its mean over the core chains, **an experiment that PDBe does not use**. Its values are often negative, and then higher coverage lowers the score.

## Benchmark

A random 15% sample of the 42,550 eligible complexes, frozen before scoring: **6,383 complexes** (2,552 monomers, 2,618 homomers, 1,213 heteromers). All methods can be compared on 5,962 of them:

| | Today | Coverage-first | `ranking_score_8` | S with rules |
|---|---:|---:|---:|---:|
| Below 50% coverage, better available | 168 | 117 | 167 | **34** |
| Coverage up / down by ≥ 5 points | – | 132 / 0 | 105 / 156 | 307 / 4 |
| Resolution worse by ≥ 0.3 Å | – | 118 | 415 | 299 |
| Representative changed | – | 233 | 2,520 | 846 |

Coverage is part of `S`, so better coverage was expected. Whether it is worth the loss of resolution is a scientific decision that is still open.

## Limitations

- **Manual structural validation is not complete.** No independent measure of the right representative exists.
- **X-ray and cryo-EM quality are not perfectly comparable.** At similar coverage and resolution, `S` prefers cryo-EM in 71% of pairs, mainly because of geometry values.
- **The coefficients are empirical.** They were calibrated on a sample of PDB entries.
- **The method favours completeness more strongly than today's selection.** Resolution becomes at least 1 Å worse in about 1% of complexes.
- **NMR structures have no score.**
- **Very low coverage:** the 10% rule can allow changes with no real benefit.
- **Quality values describe the whole PDB entry**, including bound macromolecules.

## Installation

Python 3.11:

```bash
python3.11 -m venv .venv && source .venv/bin/activate
pip install -r requirements.lock
pip install -e . --no-deps
```

`requirements.lock` has the exact versions. To let pip choose compatible versions of indirect dependencies, use `pip install -e ".[dev,notebooks]"` instead. The project must be installed with `-e`, because it reads its data from this folder.

## Reproducing the results

### Quick check (seconds, no downloads)

```bash
pytest
python scripts/verify_benchmark.py quick
```

This selects representatives for 58 real complexes in `data/fixtures/` and compares them with the expected ones.

### Full Phase 3 benchmark (about one minute, no downloads)

```bash
python scripts/data_manifest.py --check       # the frozen data are unchanged
python scripts/run_large_scale.py             # writes results/phase3_*
python scripts/verify_benchmark.py full       # compares them with the published numbers
jupyter nbconvert --to notebook --execute --inplace notebooks/08_large_scale_benchmark.ipynb
```

The frozen sample and its quality data are included. To rebuild them from the original exports, or to reproduce Phases 1 and 2, see [data/README.md](data/README.md) and [scripts/README.md](scripts/README.md).

## Where things are

| Path | Content |
|---|---|
| `src/representative_selection/` | reusable code (table below) |
| `scripts/` | command-line steps, [listed by phase](scripts/README.md) |
| `notebooks/` | the main notebook; earlier ones are in [`history/`](notebooks/README.md) |
| `reports/` | all reports, [with their status](reports/README.md) |
| `data/` | frozen benchmark data, [with sources and checksums](data/README.md) |
| `results/` | generated tables, [listed by prefix](results/README.md) |
| `config/` | thresholds, seeds, frozen definitions and reference values |
| `tests/` | unit tests |

| Task | Module |
|---|---|
| Load and check assemblies, chains and UniProt mappings | `data` |
| Coverage per assembly | `coverage` |
| Retrieve and read quality data | `quality` |
| **Current score** | `raw_metrics` |
| **Selection rules** | `policy` |
| Stored `ranking_score_8` per assembly | `score8` |
| All compared methods in one place | `strategies` |
| Sampling, comparison and statistics | `sampling`, `large_scale` |
| Figures | `plots` |
| Earlier scores, kept to reproduce Phases 1 and 2 | `scoring`, `evaluation`, `cross_method`, `final`, `cqs2` |

`scoring` also holds today's rule and the coverage-first rule. `final` also holds the geometry value and the comparison of two selections. The current method uses both.

## Data sources

This work analyses public structural data. Please cite and credit the original resources:

| Source | Used for | Terms |
|---|---|---|
| [PDB / wwPDB](https://www.wwpdb.org) | structures and validation reports | [CC0 1.0](https://www.wwpdb.org/about/usage-policies) |
| [PDBe and PDBe-KB](https://www.ebi.ac.uk/pdbe/pdbe-kb) | complexes, quality scores, `ranking_score_8`, UniProt mappings (SIFTS) | [PDBe-KB files](https://ftp.ebi.ac.uk/pub/databases/pdbe-kb/README.txt): CC BY 4.0 |
| [UniProt](https://www.uniprot.org) | protein accessions and lengths | [CC BY 4.0](https://www.uniprot.org/help/license) |
| [EMDB](https://www.ebi.ac.uk/emdb) | Q-scores where the validation file has none | see EMDB |
| [BGSU RNA 3D Hub](https://rna.bgsu.edu/rna3dhub/nrlist) | published CQS2 formula and a small test table | see BGSU |

**Changes made:** the tables in `data/` and `results/` are selected, combined and recalculated from these sources. They are not official releases of any of them. PDBe-KB reference: [10.1093/nar/gkab988](https://doi.org/10.1093/nar/gkab988).

## Licence and citation

**No software licence has been chosen yet.** The code can be read here, but no permission to reuse it is given until a licence is added. The terms of the data sources are listed above.
