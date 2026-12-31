# Final computational assessment of representative-selection scores

Phase 2, Task 4. This is a computational recommendation, **before manual validation**. It changes nothing in production. No result here shows that a structure is biologically the better choice.

## 1. Executive summary

**Recommended score, calculated for each assembly on its own:**

```
score = C_min × H(geometry, fit, resolution)
```

| Part | X-ray | Cryo-EM |
|---|---|---|
| `C_min` | lowest coverage of any core protein chain | same |
| geometry | PDBe `geometry_quality` / 100 | same |
| fit | R-free percentile among structures of similar resolution | Q-score percentile among structures of similar resolution |
| resolution | percentile in the whole PDB archive | same |

`H` is the harmonic mean. This is **a simplified form of M**: it leaves out RSRZ, a second X-ray fit measure that the original M included.

**Two rules, kept separate from the score:**
1. **Fallback:** if a candidate without a score could still win, the coverage-first rule decides for that complex. This affects 13 of 1,243 mixed-method complexes.
2. **Minimum improvement:** replace a representative only if the score improves by at least 10%. This is a suggestion for discussion.

**Results for all 1,243 complexes with both X-ray and cryo-EM candidates, without the minimum-improvement rule:**

| | Coverage-first | Q2 | M original | **M simplified** |
|---|---:|---:|---:|---:|
| Coverage up by ≥5 points | 201 | 301 | 281 | **275** |
| Coverage down by ≥5 points | 0 | 51 | 37 | **35** |
| X-ray replaced by cryo-EM | 155 | 490 | 417 | **359** |
| Worse on something, better on nothing | 11 | 74 | 70 | **39** |
| ≥1 Å worse with no coverage gain | 2 | 32 | 18 | **10** |

- **The missing-data problem is largely solved.** Most missing values can be replaced by recorded ones, and both known failures are fixed.
- **Original M against Q2 is close to a draw.** M is better on resolution and fit, Q2 on geometry. M was also less reproducible, because RSRZ is unstable.
- **The simplified M is the best of the three for choosing between methods.** For X-ray-only and cryo-EM-only complexes, the evidence does not separate it clearly from Q2.
- **Coverage-first remains the cautious option.** It makes the fewest questionable changes, but finds 74 fewer coverage gains.

## 2. Missing validation data

Based on 30,352 entries: 20,304 X-ray and 10,048 cryo-EM.

**X-ray: 1,539 entries (7.6%) lack a complete set of official fit percentiles.**

| Reason | Entries | Kind of problem | Can be scored after recovery |
|---|---:|---|---:|
| No experimental data deposited | 809 | data do not exist | 511 |
| Data deposited, no free reflections flagged | 701 | R-free cannot be recalculated | 701 |
| Fit step ran but gave no result | 16 | incomplete report | 14 |
| Data deposited, fit step not run | 9 | incomplete report | 9 |
| No validation file | 4 | no report found | 0 |

**Cryo-EM: 109 entries (1.1%)**, mostly because the Q-score step gave no result (78). Others have no linked map (16), no validation file (8) or a step that did not run (7).

**Retrieval was not the cause.** Two entries failed in the PDBe percentile service (`1qmn`, `1w7u`) and are recorded as errors. Separately, PDBe has no quality summary for some recent entries, while the wwPDB file has the values.

### Older X-ray structures are at a clear disadvantage

![Missing evidence by period](figures/final_missing_by_period.png)

Scoring only complete entries would exclude 84% of X-ray structures from 1995–1999, and under 1% of those from 2010 onwards.

### What was recovered

| Source | Entries |
|---|---:|
| R-free reported by the authors, with official RSRZ | 488 |
| R-free reported by the authors, no RSRZ | 534 |
| RSRZ only, no R-free from any source | 213 |
| Q-score from EMDB | 60 |

**Nothing is imputed.** These are recorded values. Each is placed on the wwPDB scale using the 25 entries with the closest value among those of similar resolution.

**How accurate is this?** Tested on entries that also have an official percentile:

| Input | Median difference | Within 10 points |
|---|---:|---:|
| Official R-free | 0.0 | 99% |
| Author-reported R-free | 0.0 | 72% |
| Author-reported R-free, deposited before 2008 | 0.0 | 58% |
| Q-score | 0.0 | 98% |

Author-reported values are unbiased on average but less precise, so these entries are flagged.

## 3. Missing-data policies

Compared on the original M, 1,243 mixed-method complexes:

| Policy | Cannot be scored reliably | X-ray to cryo-EM | Coverage gains | Only worse | ≥1 Å worse, no coverage gain |
|---|---:|---:|---:|---:|---:|
| Exclude incomplete entries | 59 (ignored) | 440 | 282 | 81 | 30 |
| Exclude, with fallback | 59 (use fallback) | 410 | 274 | 65 | 17 |
| Recover evidence | 13 (ignored) | 422 | 281 | 72 | 19 |
| **Recover evidence, with fallback** | **13 (use fallback)** | 417 | 281 | 70 | 18 |

**Recommended: recover, then fall back.**
- Excluding entries is the worst policy: it creates the failures seen in Task 3.
- Fallback alone does about as well on these flags. But it leaves 59 complexes without a score-based choice, and the current representative has no score in 103, against 17 after recovery.
- **When does fallback apply?** When an unscored candidate would win if its missing parts were perfect. It is a strict test that needs no judgement.

**The two known failures:**

| Complex | Entries excluded | Evidence recovered |
|---|---|---|
| PDB-CPX-111695 | cryo-EM `2w6d` at 9.0 Å | X-ray `2j68` at 3.1 Å |
| PDB-CPX-136316 | cryo-EM `8iow` at 3.2 Å, 3% coverage | X-ray `1n26` at 2.4 Å, 64% coverage |

With the simplified M, recovery and fallback change the choice in 37 mixed complexes. In 23 of these, an X-ray structure is kept instead of a cryo-EM one.

## 4. M against Q2

### How they differ

For X-ray, original M and Q2 use the same measures. M doubles the weight of resolution, reduces that of geometry, and ranks fit against structures of similar resolution. For cryo-EM, **Q2 has no fit measure at all**: three of its four terms are geometry.

### Where they disagree

Number of complexes in which each score picks the materially better candidate:

| | Mixed (317 of 1,243) | X-ray only (162 of 1,000) | Cryo-EM only (151 of 1,000) |
|---|---:|---:|---:|
| Coverage: M / Q2 | 33 / 37 | 4 / 3 | 10 / 16 |
| Resolution: M / Q2 | 113 / 50 | 38 / 30 | 20 / 21 |
| Geometry: M / Q2 | 58 / 141 | 20 / 40 | 15 / 66 |
| Fit (same method only): M / Q2 | 43 / 23 | 51 / 21 | 65 / 0 |
| Better on something, worse on nothing: M / Q2 | 50 / 64 | 55 / 51 | 26 / 36 |

"Material" means 5 points of coverage, 0.3 Å, 10 geometry points, 0.02 in R-free or 0.05 in Q-score.

**Neither wins overall.** Each does better on what it weights most. In mixed complexes, Q2 picks cryo-EM where M picks X-ray in 104 cases; the reverse happens in 27.

### Why M was simplified

The original M has a demonstrable weakness: **RSRZ is not stable between official sources.** The wwPDB reports we read were generated on different dates, about two-thirds of them in March 2026. The PDBe API holds different values.

| Percentile, PDBe against wwPDB | Median difference | 90th percentile |
|---|---:|---:|
| R-free | 1.3 | 9.5 |
| RSRZ | **9.0** | **40.1** |

Changing only the source changes the winner in this many mixed complexes:

| M original | Q2 | M simplified |
|---:|---:|---:|
| 191 (15%) | 101 (8%) | 99 (8%) |

RSRZ alone accounts for most of this. A low RSRZ percentile can also dominate the score. In PDB-CPX-176552, original M chose a 7.9 Å cryo-EM model over a 3.5 Å crystal structure for that reason; the simplified M does not.

**This was decided after seeing the results of original M**, so it is not an independent test. It removes a term, adds no coefficient, and gives each method one fit measure.

## 5. Results by experimental method

### Both methods (all 1,243 complexes)

![Outcomes](figures/final_overview.png)

| | Q2 | M original | M simplified |
|---|---:|---:|---:|
| Representative changed | 823 | 758 | 708 |
| Selects cryo-EM (currently 164) | 638 | 561 | 503 |
| Resolution worse by ≥0.3 Å | 411 | 357 | 303 |
| Geometry better / worse | 500 / 113 | 429 / 119 | 413 / 105 |
| Changed, nothing materially better | 151 | 157 | 123 |

**Preference for cryo-EM at equal resolution** (2.5–3.0 Å, coverage ignored, 50% means none): Q2 79%, original M 71%, simplified M 65%. In the simplified M, the fit part is neutral (50%). The remaining preference comes from geometry (79%).

### One method only (random samples of 1,000)

| | X-ray: Q2 | X-ray: M simplified | Cryo-EM: Q2 | Cryo-EM: M simplified |
|---|---:|---:|---:|---:|
| Changed | 421 | 420 | 259 | 224 |
| Coverage up / down | 24 / 6 | 24 / 6 | 76 / 7 | 70 / 7 |
| Resolution worse | 120 | 100 | 44 | 41 |
| Changed, nothing better | 231 | 234 | 65 | 59 |
| Only worse | 60 | 54 | 18 | 19 |

**For X-ray-only complexes, every score changes about 42% of representatives, yet only 2–3% gain coverage.** Over half of the changes improve nothing materially. A minimum improvement matters most here.

### A fairer check

A score looks good on measures it contains. Here is the "only worse" count with fit left out, or with RSRZ as the X-ray fit measure:

| | Q2 | M original | M simplified |
|---|---:|---:|---:|
| Mixed, without fit | 77 | 78 | **49** |
| Mixed, RSRZ as fit | 55 | 41 | **38** |
| X-ray only, without fit | **64** | 75 | 69 |
| X-ray only, RSRZ as fit | 25 | **24** | 38 |
| Cryo-EM only, without fit | **12** | 27 | 27 |

**The simplified M's advantage holds for mixed complexes and not elsewhere.** With fit left out, Q2 does better for cryo-EM-only complexes. Whether that matters depends on how far Q-score is trusted.

## 6. Expanded benchmark

- **Coverage:** every eligible mixed-method complex (1,243), with 29,065 candidates from 23,616 entries. Only 147 had been used before.
- **New complexes agree with earlier ones.** In the 1,096 not used before, X-ray is replaced by cryo-EM in 435 with Q2 and 319 with simplified M; only-worse changes number 67 and 34.
- **Results are similar** for heteromers, homomers and monomers (`results/final_policy_summary.csv`).
- **Consistent with Task 3.** All 1,340 assemblies scored in both runs have the same original-M score. Four more can now be scored, and one of 147 winners differs.
- **Data volume:** about 120 MB. Only the first 4 KB of each validation file was read.
- **Newer entries:** 1,354 candidates in 95 complexes had no method in our October 2026 file. Method and resolution were taken from the validation files. A complex whose only cryo-EM candidates are that new may be missing from the 1,243.

**The wider population was sampled, not fully scored.** It has 34,072 X-ray-only and 3,176 cryo-EM-only complexes. A full run is feasible: about 128,000 more entries, roughly 2 hours of retrieval at the rate we observed. We did not do it because the samples already answer the question.

## 7. Problematic or unstable rankings

**Small differences decide many cases.** With simplified M, the best two entries are within 5% in 19% of mixed complexes, and within 10% in 32%.

![Effect of a minimum improvement](figures/final_margin.png)

| Simplified M, mixed complexes | No minimum | 5% | **10%** | 20% |
|---|---:|---:|---:|---:|
| Changed | 708 | 631 | **583** | 537 |
| Coverage gains kept | 275 | 272 | **264** | 256 |
| Changed, nothing better | 123 | 69 | **53** | 38 |

A 10% minimum keeps 96% of the coverage gains and removes more than half of the changes that improve nothing. In the X-ray-only sample, those fall from 234 to 74. The score itself varies by a median of 2% between official sources, and by 16% at the 90th percentile, so 10% is a reasonable size but not a precise one.

**Very low coverage does not need its own rule.** In 167 of the 3,243 complexes assessed, no candidate reaches 5% coverage. Problem rates there are similar to those elsewhere. These complexes should be flagged, since a representative showing under 5% of a chain says little about the complex.

**Cases that remain questionable with simplified M:**

| Complex | Change | Why |
|---|---|---|
| PDB-CPX-122427 | cryo-EM 3.65 Å to 6.30 Å, lower coverage | The 3.65 Å entry has a very low Q-score for its resolution. |
| PDB-CPX-153346 | X-ray 1.8 Å, 5% coverage, to cryo-EM 3.98 Å, 54% | A real trade-off between completeness and quality. |
| PDB-CPX-135212 | cryo-EM, 1.0 Å worse, 18 points less coverage | The X-ray entry has author-reported R-free only. |

The first shows a limit of the harmonic mean: **one very poor part can outweigh everything else**. A fit percentile below 1 does this even when the alternative is worse in absolute terms.

## 8. Advantages and limitations

| | Advantages | Limitations |
|---|---|---|
| **Q2** | Simplest. PDBe API only. Reproducible. Most coverage gains. | No cryo-EM fit measure. Mostly geometry. Strongest cryo-EM preference. No score for 180 entries that M can score. |
| **M original** | Uses Q-score. Shared resolution scale. | Depends on unstable RSRZ. Winner changes with the data source in 15% of mixed complexes. |
| **M simplified** | One fit measure per method. Fewest questionable choices between methods. As reproducible as Q2. | Ignores local fit problems in X-ray. Needs validation files. Chosen after seeing results. Slightly fewer coverage gains. |
| **Coverage-first** | Very few questionable changes. Easy to explain. | Ignores fit and geometry. Never acts below 80% coverage. |

## 9. Recommendation

1. **Score:** simplified M, as defined in section 1.
2. **Evidence:** validated R-free; then author-reported R-free; then RSRZ alone. For cryo-EM, the wwPDB Q-score, then EMDB. Always store which was used.
3. **Fallback:** coverage-first, when an unscored candidate could win.
4. **Minimum improvement:** 10%, to be confirmed.
5. **One dated source:** do not mix percentiles from different report versions. Store the report date with each score.

**Does the score depend on competing candidates?** No. A test confirms that an assembly gets the same score alone or in a group. It does depend on archive percentiles, which drift as the PDB grows.

**If a simpler option is preferred,** Q2 is a reasonable choice for complexes solved by one method. We do not recommend it for choosing between X-ray and cryo-EM.

## 10. Remaining uncertainties

- **No independent ground truth exists.** The checks count measured differences. They cannot show which representative is right.
- **Equal resolution is assumed to mean equal support** for X-ray and cryo-EM.
- **Cryo-EM's better geometry** may reflect tighter restraints and not better models. It drives most of the remaining preference.
- **The equal weights are a convention**, not a fitted result.
- **The thresholds for "material" differences are our choices.** They are in `config/benchmark.yaml`.
- **Quality describes the whole entry,** including bound macromolecules. Core-chain fit was used only in Task 3, because it needs full validation files.
- **NMR and other methods** cannot be scored.

## 11. Shortlist for manual validation

24 cases, drawn at random within categories set by the numbers:

| Category | Cases |
|---|---:|
| Simplified M and Q2 choose different methods | 5 |
| Coverage and resolution favour different candidates | 4 |
| X-ray and cryo-EM nearly equal | 4 |
| Missing data affects the choice | 4 |
| Questionable by the automated checks | 4 |
| Simplified M and Q2 differ within one method | 3 |

- **For reviewers:** `results/final_shortlist_blinded.csv`. It gives assembly IDs and measured values, with empty columns for the assessment.
- **Key:** `results/final_shortlist_key.csv` shows which approach chose each candidate. Open it afterwards.

No assessments have been entered. The complexes named in sections 3, 4 and 7 can be added as open, unblinded examples.

## Reproducing this

```bash
python scripts/run_final_assessment.py   # offline, about 90 seconds
pytest
```

The notebook is `notebooks/history/04_final_assessment.ipynb`, which can also show any assessed complex. Definitions, thresholds and seeds are in `config/benchmark.yaml` (`phase2-final-v1`, seed 20270101). Source, retrieval time and checksum for each entry are in `data/final/quality_metrics.parquet`. `scripts/prepare_final.py` and `scripts/fetch_final.py` rebuild the inputs.
