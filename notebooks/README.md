# Notebooks

**Start with [08_large_scale_benchmark.ipynb](08_large_scale_benchmark.ipynb).** It covers the Phase 3 sample, all methods, each complex type, and the balance between coverage and quality. It can also show any sampled `PDB_COMPLEX_ID` and export cases. It needs no other notebook.

The number shows the order in which the notebooks were written. Those in `history/` belong to earlier phases and still run.

| Notebook | Topic | Status |
|---|---|---|
| `history/01_coverage_analysis` | lowest chain or harmonic mean | still the basis for using the lowest chain |
| `history/02_scoring_comparison` | first scores | superseded scores |
| `history/03_case_studies` | cases from the first 60 complexes | superseded scores |
| `history/04_final_assessment` | score M and missing data | superseded score |
| `history/05_raw_metrics` | how the current score was developed | supports the current score |
| `history/06_selection_policy` | safeguard, fallback and 10% rule | policy v1; v2 changes one word |
| `history/07_reconciliation` | stored `ranking_score_8` and policy v2 | supports the current policy |

Notebooks read saved tables from `results/`. The calculations are in `src/representative_selection/`.
