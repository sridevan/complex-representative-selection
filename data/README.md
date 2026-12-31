# Data

`MANIFEST.csv` lists every data file with its category, size, SHA-256 and the script that makes it. To check your copy:

```bash
python scripts/data_manifest.py --check
```

## What is included

| Folder | Content | Used by |
|---|---|---|
| `fixtures/` | 58 complexes from the Phase 3 sample, with the expected selections | quick check and tests |
| `large_scale/` | **the frozen 15% sample**, its candidates, quality values and stored score 8 | Phase 3 |
| `final/`, `safeguard_test/`, `score8/` | the final Phase 2 assessments; `final/` also gives Phase 3 its reference for the earlier score M | Phases 2 and 3 |
| `cross_method/` | the mixed-method benchmark and calibration sample | Phase 2 |
| `benchmark/` | the first 60 complexes | Phases 1 and 2 |

`large_scale/manifest.json` identifies the sample: seed 20270401, SHA-256 `684c60d0…`, and the checksums of its inputs.

## What is not included

| Files | Size | Why | How to get them |
|---|---:|---|---|
| Source exports (5 files) | 299 MB | large; the values used here are in the frozen tables | see below |
| `processed/` | 24 MB | intermediate | `python scripts/prepare_benchmark.py` |
| `cache/` | 379 MB | downloaded API and validation records | the `fetch_*` scripts, or a copy from the project owner |

These folders are ignored by Git.

### Source exports

Put them in one folder and set `RS_INPUT_DIR` to it. By default, the scripts look in the folder that contains this repository. Names and checksums are in `config/benchmark.yaml`, and `prepare_benchmark.py` checks its four files before use.

| File | Content | Date | Availability |
|---|---|---|---|
| `data_files_latest 2.zip` | PDB-CPX complexes and their assemblies | 11–12 Dec 2026 | A newer weekly version is public: [assemblies_data.csv](https://ftp.ebi.ac.uk/pub/databases/pdbe-kb/complexes/). This snapshot is not. |
| `assemblies_structural_coverage.zip` | observed coverage per chain and assembly | 15 Dec 2026 | PDBe export; calculated from public PDB and UniProt mapping data |
| `entry_exp_method.csv` | method and resolution per PDB entry | Oct 2026 | PDBe export of public PDB values |
| `score8_negative_examples.csv` | examples used to choose the first benchmark | Dec 2026 | earlier analysis in this project |
| `observed_segments_with_ranking.csv` | stored `ranking_score_8` per chain | 20 Nov 2026 | PDBe export. Current values are public as `rankingScore` in the [PDBe API](https://www.ebi.ac.uk/pdbe/aggregated-api/uniprot/unipdb/P29373) |

**The public file cannot reproduce this benchmark exactly**, because complexes and representatives change every week. The API also gives current values, not those of the snapshot date. For the exact snapshots, ask the project owner.

## Rebuilding the frozen data

Run in this order. With the original exports and cache, every file is reproduced exactly.

```bash
python scripts/prepare_benchmark.py             # eligible complexes and the first benchmark
python scripts/fetch_quality_metrics.py
python scripts/prepare_evidence.py
python scripts/prepare_cross_method.py
python scripts/fetch_cross_method.py
python scripts/prepare_final.py
python scripts/fetch_final.py
python scripts/prepare_safeguard_test.py
python scripts/fetch_final.py --folder data/safeguard_test
python scripts/prepare_large_scale.py           # confirms the frozen sample
python scripts/prepare_score8.py
python scripts/fetch_final.py --folder data/large_scale
python scripts/data_manifest.py --check
```

With the cache this takes about three minutes. **Without it, the `fetch_*` steps download about 60,000 entries (roughly one hour), and values can differ**, because PDBe and wwPDB recalculate percentiles as the archive grows. The score itself uses few percentile values, but `geometry_quality` is one of them. Cached records are never requested again.

## Sources of the quality values

- **PDBe REST API:** geometry and other quality scores.
- **wwPDB validation files:** R-free, Q-score, and method or resolution if missing.
- **EMDB API:** Q-score where the validation file has none.

Retrieved on 30–31 December 2026. Each `quality_metrics` file gives the retrieval time per entry, and for validation files also the address and checksum.
