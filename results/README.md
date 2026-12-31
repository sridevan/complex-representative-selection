# Results

Generated tables. Do not edit them; rerun the script instead.

| Prefix | Script | Phase |
|---|---|---|
| **`phase3_`** | `run_large_scale.py` (`phase3_population` and `phase3_strata`: `prepare_large_scale.py`; `phase3_sampling_check`: `check_large_scale_sample.py`) | **3, current** |
| `score8_` | `prepare_score8.py` | 2 |
| `reconciliation_` | `run_reconciliation.py` | 2 |
| `policy_` | `run_policy_assessment.py` | 2 |
| `raw_` | `run_raw_metrics_assessment.py`; `raw_calibration.json`: `calibrate_raw_score.py` | 2 |
| `final_` | `run_final_assessment.py` | 2 |
| `cross_method_` | `run_cross_method_benchmark.py` | 2 |
| `grouped_`, `method_contest`, `evidence_yardsticks` | `run_grouped_benchmark.py` | 2 |
| others | `prepare_benchmark.py`, `analyse_coverage.py`, `run_benchmark.py`, `fetch_quality_metrics.py` | 1 |

## Main Phase 3 tables

| File | Content |
|---|---|
| `phase3_estimates.csv` | every count, share and 95% interval, by set, method and complex type |
| `phase3_full_picks.csv` | selected assembly per method, all 6,383 complexes |
| `phase3_matched_picks.csv` | the same with score 8, for the 5,962 comparable complexes |
| `phase3_matched_exclusions.csv` | why the other 421 were not compared |
| `phase3_candidates.parquet` | all candidates with their measurements and scores |
| `phase3_shortlist_blinded.csv` | 31 cases for manual review; `phase3_shortlist_key.csv` is the key |

**The two sets have different denominators.** In `phase3_estimates.csv`, `set` is `full` (6,383) or `matched` (5,962), and `of` gives the denominator of each row.
