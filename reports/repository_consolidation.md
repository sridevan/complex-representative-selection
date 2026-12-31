# Repository consolidation

Phase 4, 31 December 2026. No formula, coefficient, policy, sample or scientific conclusion was changed.

## Summary

- **Prepared for public release.** Internal software details were removed (section 9). A licence is still to be chosen.
- **All results are unchanged.** After the code changes, every table in `results/` is identical to the version before.
- **The frozen data can be rebuilt exactly.** Starting from the original exports and the saved downloads, all 40 data files came out identical.
- **The Phase 3 benchmark runs in about one minute** from the included data, without downloads.

## Commands to reproduce Phase 3

```bash
python3.11 -m venv .venv && source .venv/bin/activate
pip install -r requirements.lock && pip install -e . --no-deps
python scripts/verify_benchmark.py quick      # quick check, seconds
python scripts/data_manifest.py --check       # frozen data unchanged
python scripts/run_large_scale.py             # full benchmark, about one minute
python scripts/verify_benchmark.py full       # compare with the published numbers
jupyter nbconvert --to notebook --execute --inplace notebooks/08_large_scale_benchmark.ipynb
```

## 1. Initial audit

| Item | Found |
|---|---|
| Git | branch `main`, no commits, no remote, 272 staged files, 55 MB |
| Code | 15 modules, 21 scripts, 11 test files (120 tests) |
| Notebooks | 8, all in one folder with no marked starting point |
| Reports | 10 (Phases 1–3); Phase 0 notes were outside the repository |
| Largest tracked file | 5.4 MB |
| Ignored local data | cache 379 MB, processed tables 24 MB |

**Problems:**

- **The Phase 3 script depended on three older scripts.** The code that selects representatives was in `run_reconciliation.py`, not in the package.
- **Repeated code:** loading candidates with their quality values (4 places), the resolution reference (many places) and the best-case fit values (8 places).
- **No quick check** that the method still gives the published results.
- **No list of data files** with checksums and sources, and no guide to which reports are current.

**Not problems:** every function is used by a script, notebook or test. The four validation-file readers look alike, but each reads different fields for a different phase.

## 2. Changes

**Code**

- **New module `strategies.py`:** all compared methods and each policy rule, in one place. Phase 2 and Phase 3 use the same code.
- **The Phase 3 script now needs only the package**, no other script.
- **Shared functions moved into the package:** loading candidates, percentile references, comparison counts, the calibration sample and the notebook helpers.

**New checks**

- `verify_benchmark.py`, `data_manifest.py` and `data/fixtures/`.
- `config/phase3_reference.json`, with numbers taken from the Phase 3 report.
- 13 new tests.

**Organisation**

- Notebooks 01–07 moved to `notebooks/history/`. Notebook 08 is the only one at the top level.
- The Phase 0 notes stay outside this repository.
- A new main README, and one each for `data`, `scripts`, `notebooks`, `results` and `reports`.
- Three reports: only the path to a notebook was updated.

**Left as it was**

- **Reports, scripts and results stay in flat folders.** Moving them would break many references, and the new READMEs show what is current.
- **Three Phase 2 scripts still build on each other.** They only reproduce earlier reports, so separating them would add risk without benefit.
- **Nothing was deleted.**

## 3. Final structure

```text
complex-representative-selection/
├── README.md
├── pyproject.toml, requirements.lock
├── config/        settings, frozen definitions, reference values
├── src/representative_selection/
├── scripts/       current and earlier steps, see its README
├── notebooks/
│   ├── 08_large_scale_benchmark.ipynb
│   └── history/   01–07
├── tests/
├── data/          MANIFEST.csv, frozen benchmark data
│   └── fixtures/  quick-check data
├── results/       generated tables
├── reports/       current and earlier reports, figures/
└── .github/workflows/tests.yml
```

## 4. Main scripts and notebook

| File | Purpose |
|---|---|
| `scripts/run_large_scale.py` | Phase 3 benchmark |
| `scripts/verify_benchmark.py` | quick and full checks |
| `scripts/data_manifest.py` | data checksums |
| `notebooks/08_large_scale_benchmark.ipynb` | explore the results, inspect a complex, export cases |

## 5. Canonical files

| Topic | File |
|---|---|
| Score `phase2-raw-v1` | `config/raw_metrics_frozen.json`, `raw_metrics.py` |
| Policy `phase2-policy-v2` | `config/policy_v2.json`, `policy.py`, `strategies.py` |
| Frozen sample | `data/large_scale/manifest.csv` and `manifest.json` |
| Quality values and stored score 8 | `data/large_scale/quality_metrics.parquet`, `score8.parquet` |
| Phase 3 numbers | `results/phase3_estimates.csv` |
| Selected structures | `results/phase3_full_picks.csv`, `phase3_matched_picks.csv` |
| Report and summary | `reports/phase3_large_scale_benchmark.md`, `phase3_summary.md` |

## 6. Two ways to reproduce

| | Quick | Full |
|---|---|---|
| Uses | 58 included complexes | the frozen 15% sample, included |
| Checks | coverage, score, every rule, every selection except simplified M | all populations, 119 published counts, all selections |
| Time | seconds | about one minute |
| Downloads | none | none |

Rebuilding the frozen data from the original exports is a third option for anyone who has them. It is described in `data/README.md`.

## 7. Dependencies and tests

- **Dependencies:** one unused direct dependency (`nbformat`) was removed from `pyproject.toml`. The locked versions are unchanged.
- **A fresh installation** from a clean copy works (Python 3.11, macOS).
- **Tests:** 133 of 133 pass. They cover every item requested in the brief.
- **Changes are detected:** tests confirm that the quick check fails if the R-free coefficient or the 10% rule is changed.
- **Notebooks:** all 8 run without errors.
- **GitHub Actions:** three jobs on Linux (quick check, Phase 3, earlier phases), all without data downloads.
- **Difference between macOS and Linux:** some Phase 2 numbers differ in the last digit. In the two Phase 1 case lists (`case_studies_*.csv`), the extra examples shown differ when candidates have equal coverage. The automated comparison allows for rounding and leaves out these two lists. No Phase 3 table is affected.

## 8. Scientific regression checks

**Every result file was compared before and after the changes. None differs**, for Phase 3 and for Phases 1 and 2.

| Check | Expected | Found |
|---|---:|---:|
| Eligible complexes | 42,550 | 42,550 |
| Frozen sample | 6,383 | 6,383 |
| Monomers / homomers / heteromers | 2,552 / 2,618 / 1,213 | same |
| Comparable complexes | 5,962 | 5,962 |
| Coverage up / down, S with rules (of 5,962) | 307 / 4 | 307 / 4 |
| Coverage up / down, score 8 (of 5,962) | 105 / 156 | 105 / 156 |
| Resolution worse, S with rules (of 5,962) | 299 | 299 |
| Representatives changed, S with rules (of 6,383) | 893 | 893 |
| Selections of every method | saved checksums | same |

In total, 150 of 150 full checks and 872 of 872 quick checks pass. Each count is checked with its denominator, so the full set (6,383) and the comparable set (5,962) cannot be mixed up. `S` is also recalculated with the formula written out separately from the package.

**What this does not show:** these checks prove that the results are reproducible, not that the method is right.

## 9. Git status and publication readiness

| Check | Result |
|---|---|
| History | starts with the first public commit, so it holds no earlier files |
| Passwords, tokens, connection strings, email addresses | none found in tracked files |
| Personal paths in code | none |
| Large files | none above 5.4 MB; 55 MB in total |

**Data.** The tables come from public PDB, UniProt, wwPDB and PDBe information. In a check of 80 random proteins, 384 of 389 `ranking_score_8` values matched the public PDBe API; the others may have been updated since the export.

**Removed from the public version**, because they describe PDBe software that is not public:
- the review of PDBe's ranking code and the Phase 0 planning notes;
- parts of three Phase 2 reports about database tables, code files and tickets.

No result, formula or conclusion of this project was removed.

**Still open:**
1. **Licence.** Suggestion to confirm with EMBL-EBI: Apache 2.0 for the code.
2. **Citation.** Add a `CITATION.cff` once authors, title and licence are agreed.

## 10. Large data

| Category | Size | In the repository |
|---|---:|---|
| Source exports | 299 MB | no: checksums and instructions only |
| Downloaded records (cache) | 379 MB | no: checksums only |
| Processed tables | 24 MB | no: rebuilt by a script |
| Frozen benchmark data | 15 MB | yes |
| Quick-check data | 0.1 MB | yes |
| Results | 37 MB | yes |

`data/MANIFEST.csv` gives the size, checksum and source of each data file. The results are included so that reports and notebooks can be checked without rerunning anything.

## 11. Remaining issues

- **The source exports and cache exist only on one computer, as far as I know.** If they are lost, the frozen data can no longer be rebuilt exactly, because PDBe and wwPDB values change over time. The benchmark itself would still run.
- **The public PDB-CPX file is not our snapshot.** It is updated weekly, so it cannot reproduce the sample.
- **Licence and citation** (section 9).
- **The scientific decisions** in `reports/README.md`.

## 12. Next steps

1. Back up the source exports and `data/cache/`.
2. Choose a licence, after confirming the requirements of EMBL-EBI, and add a citation file.
3. Consider an archived release with a DOI.
4. Discuss `phase3_summary.md` with the team.
