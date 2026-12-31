# Scripts

Run them from the repository folder. Only the `fetch_*` scripts use the network.

## Current benchmark (Phase 3)

| Script | Purpose |
|---|---|
| `verify_benchmark.py quick` | check the method on 58 included complexes |
| **`run_large_scale.py`** | compare all methods on the 15% sample; writes `results/phase3_*` |
| `verify_benchmark.py full` | compare those tables with the published numbers |
| `compare_results.py` | compare regenerated tables with the committed ones, allowing for rounding |
| `data_manifest.py` | check or list the data files |
| `prepare_large_scale.py` | draw the sample, or confirm the frozen one (needs `data/processed/`) |
| `prepare_score8.py` | match stored `ranking_score_8` values to assemblies (needs the exports) |
| `fetch_final.py` | retrieve quality values for a set of complexes |
| `check_large_scale_sample.py` | compare sample estimates with exact values (needs `data/processed/`) |
| `make_fixtures.py` | rebuild the quick-check data (needs `data/processed/`) |

## Earlier phases

Kept so that the earlier reports can be reproduced. They work offline with the included data. **Run them in this order**, because later ones read earlier results.

| Script | Report |
|---|---|
| `analyse_coverage.py`, `run_benchmark.py` | Phase 1 |
| `run_grouped_benchmark.py` | Phase 2: grouped quality score |
| `run_cross_method_benchmark.py` | Phase 2: cross-method benchmark |
| `run_final_assessment.py` | Phase 2: final computational assessment |
| `calibrate_raw_score.py`, `run_raw_metrics_assessment.py` | Phase 2: score from reported values |
| `run_policy_assessment.py` | Phase 2: safeguards and policy |
| `run_reconciliation.py` | Phase 2: final reconciliation |

The other `prepare_*` and `fetch_*` scripts build the data of these phases; see [data/README.md](../data/README.md).
