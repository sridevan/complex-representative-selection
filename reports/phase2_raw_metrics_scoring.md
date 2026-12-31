# A simpler score from reported values

Phase 2, Task 5. This is a computational result, **before manual validation**. It changes nothing in production. No result here shows that a structure is biologically the better choice.

## Summary for discussion

**Proposed score:** coverage divided by an "effective resolution" in ångströms.

```
S = C_min / E                          higher is better
E = resolution + geometry + fit        lower is better

geometry      = 3 × (1 − geometry_quality/100)
fit, X-ray    = 17 × R-free
fit, cryo-EM  = 6 × (1 − Q-score) + 1.5
```

- **It is simpler to run than simplified M.** We calculate no percentiles. For X-ray, every input is a value that PDBe or wwPDB already reports.
- **It performs comparably.** It finds more coverage gains and makes fewer changes that improve nothing. The price is more losses in resolution, and more X-ray structures replaced by cryo-EM.
- **It has one clear weakness.** A very low-resolution model can win on coverage alone. This needs a separate rule.

**Decisions needed:**
1. Is it acceptable to give up some resolution for coverage?
2. What is the worst acceptable resolution when a better-resolved structure exists?
3. Can Q-score be made available to the weekly process?

## 1. Executive summary

Results on 1,096 mixed-method complexes that were not used to develop the score:

| | Coverage-first | Q2 | Simplified M | **Raw score S** |
|---|---:|---:|---:|---:|
| Representative changed | 208 | 724 | 623 | **671** |
| Coverage up by ≥5 points | 174 | 266 | 243 | **318** |
| Coverage down by ≥5 points | 0 | 43 | 31 | **14** |
| Resolution worse by ≥0.3 Å | 143 | 374 | 276 | **357** |
| X-ray replaced by cryo-EM | 136 | 435 | 319 | **417** |
| Changed, nothing better | 15 | 135 | 110 | **80** |
| Worse on something, better on nothing | 10 | 67 | 34 | **20** |
| ≥1 Å worse with no coverage gain | 0 | 28 | 9 | **17** |

**Recommendation: adopt S as the leading candidate in place of simplified M,** subject to a rule for very poor resolution and to manual validation. The case rests on comparable results and simpler operation, not on better science.

## 2. Existing metrics suitable for direct reuse

| Measurement | Use? | Reason |
|---|---|---|
| `C_min` | Yes | Established in Phase 1. |
| Resolution (Å) | Yes | Used as reported. |
| `geometry_quality` | Yes | Already combines clashes, backbone and side chains. It is built from archive percentiles, so it can drift slowly. |
| R-free | **Yes, for X-ray** | See below. |
| `data_quality` | No | See below. |
| Q-score | Yes, for cryo-EM | The only reported fit measure we have for nearly all cryo-EM entries. |

### R-free or `data_quality`?

`data_quality` is exactly the harmonic mean of the R-free and RSRZ percentiles, confirmed on 18,290 entries. **R-free is the better choice:**

| | R-free | `data_quality` |
|---|---|---|
| X-ray entries without a value (of 20,304) | 509, using author-reported values where needed | 1,074 |
| Typical difference between PDBe and wwPDB | 0.0003 | about 5 points* |
| Difference at the 90th percentile | 0.006 | about 26 points* |
| Changes as the archive grows? | No | Yes |

\* Measured on the same combination of relative percentiles, because our wwPDB table does not hold the absolute ones.

Using `data_quality` instead would change 200 of the 1,096 selections. Changes that are only worse would rise from 20 to 46, although that check itself uses R-free. **What R-free misses:** it describes the whole entry and does not show local problems, which RSRZ does.

## 3. Proposed method

**How to read E.** A structure with perfect geometry and fit would have E close to its resolution. Real structures are higher:

| Resolution | Typical E, X-ray | Typical E, cryo-EM |
|---|---:|---:|
| about 2 Å | 7.4 | 6.2 |
| about 3 Å | 9.6 | 8.7 |
| about 4 Å | 11.3 | 11.0 |

**What it trades.** A typical 4 Å X-ray structure needs about 1.5 times the coverage of a typical 2 Å one to win.

**Example, PDB-CPX-130154:** X-ray at 2.0 Å with 18% coverage, against cryo-EM at 2.9 Å with 94%. S selects the cryo-EM structure.

**Properties, all tested:**
- Always positive, so it avoids the sign reversal of `ranking_score_8`.
- Better coverage, resolution, geometry or fit always raises the score.
- Each assembly is scored on its own.

### Why not a simple sum of penalties?

We tested the additive form too: `P = E + 2 × (1 − C_min)`, with the coverage weight calibrated like the others.

| New mixed complexes | Raw score S | Additive P |
|---|---:|---:|
| Coverage up / down | 318 / 14 | 120 / 54 |
| Resolution worse | 357 | 162 |
| X-ray replaced by cryo-EM | 417 | 273 |
| Only worse | 20 | 12 |

**P protects resolution but neglects coverage.** Missing coverage can cost at most 2 Å. In PDB-CPX-136316, a development example, it chose a model with 3% coverage over one with 64%. A larger weight would fix this, but we found no evidence to set it. Dividing by E needs no coverage weight.

If resolution matters more to PDBe than completeness, P is the better starting point. No formula can settle that.

## 4. Rationale for the coefficients

**The rule comes from BGSU:** each term should vary as much as resolution does. We calculated our own values for proteins and rounded them.

| Term | Calculated | 95% interval | Used |
|---|---:|---|---:|
| Geometry | 2.8 | 2.6–2.9 | 3 |
| R-free | 16.6 | 14.8–18.8 | 17 |
| Q-score | 5.7 | 5.1–6.6 | 6 |
| Cryo-EM offset | 1.4 | 0.8–2.0 | 1.5 |

- **Calibration data:** 430 X-ray and 358 cryo-EM entries at 4 Å or better. None is in any set used for evaluation.
- **Independent support for geometry:** the published PDBe formula implies 3.3. Using it changes 19 of 1,096 selections.
- **The offset** makes the typical fit term equal for both methods at 2.5–3.5 Å. This assumes that such structures are equally well supported, which the data cannot prove.

**Development and freezing.** The form and coefficients were chosen on 152 complexes from earlier phases, then recorded in `config/raw_metrics_frozen.json` before scoring the rest. They were not changed afterwards. Two tables, on very poor resolution and on paired differences, were added after seeing the results. The other complexes had already been used to assess Q2 and M, including the decision to simplify M, so they are new only for S.

### Sensitivity

| Change | Selections that differ (of 1,096) | X-ray replaced by cryo-EM (417) |
|---|---:|---:|
| Geometry halved / doubled | 146 / 155 | 379 / 465 |
| R-free halved / doubled* | 108 / 123 | 448 / 416 |
| Q-score halved / doubled* | 61 / 112 | 421 / 447 |
| Offset −0.5 / +0.5 | 69 / 72 | 478 / 353 |
| Offset removed | 201 | 604 |

\* Offset recalculated to match.

Large changes in the weights alter 6–14% of selections. **The offset matters most:** within its uncertainty, the number of switches to cryo-EM ranges from roughly 350 to 480.

## 5. Comparison with simplified M

Difference on the new complexes, S minus M, with 95% bootstrap intervals:

| | Mixed (1,096) | X-ray only (999) | Cryo-EM only (996) |
|---|---:|---:|---:|
| Coverage up | **+75** (57 to 92) | **+6** (2 to 11) | **+38** (26 to 51) |
| Coverage down | **−17** (−26 to −9) | **−6** (−11 to −2) | **−6** (−11 to −2) |
| Resolution worse | **+81** (54 to 106) | **−37** (−53 to −22) | **+50** (33 to 67) |
| Changed, nothing better | **−30** (−46 to −14) | **−64** (−81 to −48) | +15 (−2 to 32) |
| Only worse | **−14** (−25 to −3) | **−43** (−57 to −30) | −4 (−13 to 5) |

- **X-ray only:** S is better on every line.
- **Mixed and cryo-EM only:** S gains coverage and loses resolution.
- **Where they disagree in mixed complexes** (314): S is better on something and worse on nothing in 47, and M in 20.

**These checks favour S.** They use coverage, resolution, geometry and R-free, which are also what S contains. RSRZ is not in S, and M uses it only when no R-free exists. On RSRZ there is **no clear difference**. When one X-ray structure replaces another in the mixed group, RSRZ improves and worsens materially in 77 and 28 cases with S, and in 107 and 39 with M.

## 6. Results by experimental method

![Outcomes for new mixed-method complexes](figures/raw_overview.png)

| Raw score S | Mixed | X-ray only | Cryo-EM only |
|---|---:|---:|---:|
| Complexes | 1,096 | 999 | 996 |
| Changed | 671 | 361 | 324 |
| Coverage up / down | 318 / 14 | 29 / 0 | 106 / 1 |
| Resolution better / worse | 60 / 357 | 12 / 62 | 30 / 90 |
| Geometry better / worse | 386 / 120 | 130 / 20 | 144 / 40 |
| Fit better / worse (same method) | 65 / 47 | 97 / 25 | 57 / 84 |
| Changed, nothing better | 80 | 170 | 74 |

Heteromers, homomers and monomers show the same pattern, and so do the development complexes.

### A minimum improvement helps

With a rule that S must improve by at least 10%:

| | Mixed | X-ray only | Cryo-EM only |
|---|---:|---:|---:|
| Changed | 671 → 496 | 361 → 124 | 324 → 152 |
| Coverage up | 318 → 299 | 29 → 24 | 106 → 88 |
| Changed, nothing better | 80 → 18 | 170 → 13 | 74 → 8 |

This works better than with M, where the same rule leaves 49, 74 and 22 changes with nothing better. The rule stays separate from the score.

## 7. Cross-method bias

![Preference at equal resolution](figures/raw_same_resolution.png)

*50% means no preference. Coverage is ignored.*

- **S prefers cryo-EM at equal resolution,** in 71% of pairs at 2.5–3.0 Å, against 65% for M.
- **Geometry is the main cause near 3 Å.** On geometry alone, cryo-EM is preferred in 79% of pairs. This may reflect tighter restraints and not better models.
- **The fit terms match only near 3 Å.** Better than 2.5 Å they favour cryo-EM; worse than 3 Å they favour X-ray. A single offset cannot remove this.

**Are the 417 switches to cryo-EM justified?** 240 bring a material coverage gain. In 118, geometry is the only listed gain apart from fit, which cannot be compared between methods. In 26, nothing listed improves. The 118 deserve most attention in manual validation.

### Is resolution counted twice?

Yes, but to a similar degree for both methods. One ångström of resolution also adds about 0.8 Å through R-free and about 1.1 Å through Q-score.

**This is acceptable, and even useful.** When we removed the resolution trend from the fit terms, resolution losses rose from 357 to 463.

## 8. Missing data

The Task 4 approach is reused: recorded values only, with their source, and nothing imputed.

| Source of the fit value | Status |
|---|---|
| R-free, wwPDB validation | official |
| R-free, author-reported | used only if the official value is missing |
| Q-score, wwPDB validation file | official |
| Q-score, EMDB | used only if the file has none |
| None | no score |

**Fallback:** if an unscored candidate could win, coverage-first decides. For this test only, its missing R-free is taken as 0.15, or its Q-score as 0.75. These are deliberately good values.

| New mixed complexes | Use fallback | Only worse | ≥1 Å worse, no coverage gain |
|---|---:|---:|---:|
| Official values only, no fallback | – | 32 | 30 |
| Official values only, with fallback | 208 | 22 | 12 |
| All recorded values, no fallback | – | 22 | 19 |
| **All recorded values, with fallback** | **26** | **20** | **17** |

- **Recommended:** the last row. It scores nearly all complexes with few poor choices.
- **M needs the fallback less often** (9 complexes), partly because it can use RSRZ alone.
- **Both earlier failures stay fixed.** PDB-CPX-111695 and PDB-CPX-136316 keep their X-ray structures.
- **No percentile reconstruction is needed.** M needs it for author-reported R-free.

## 9. Weekly processing

*Details of PDBe's internal software are not included in this public version.*

| Question | Raw score S | Simplified M |
|---|---|---|
| External API calls? | None for X-ray. Q-score to be confirmed; EMDB is a rare backup (22 of 10,048 entries). | Same Q-score question |
| Archive-wide reference to maintain? | **No** | Yes: resolution, and R-free for older entries |
| Each assembly scored on its own? | Yes | Yes |
| Changes when new entries are deposited? | Only through `geometry_quality` | Through every part except coverage |
| Changes when validation is rerun? | Yes, slightly | Yes, more |
| Can be calculated by hand? | Yes | No |

**Stability.** We had no two dated releases to compare, so we swapped the source between PDBe and wwPDB files, which were produced at different times:

| | Raw score S | Simplified M |
|---|---:|---:|
| Typical change in score | 0.9% | 2.1% |
| Change at the 90th percentile | 3.8% | 16% |
| Winners that change, mixed (1,243) | 86 | 96 |
| Winners that change, X-ray only | 44 | 63 |
| Winners that change, cryo-EM only | 38 | 22 |

Scores are clearly more stable. Winners are not consistently so: S changes less than M for X-ray and slightly less for mixed complexes, but more for cryo-EM. Many candidates are nearly tied. Nearly all remaining change comes from `geometry_quality`. The 10% minimum improvement would absorb most of it.

## 10. Limitations and unresolved issues

**1. Very low-resolution models can win.** This is the most important weakness.

| Complex | Current | Selected by S |
|---|---|---|
| PDB-CPX-149635 | X-ray 1.75 Å, 4% coverage | cryo-EM **28 Å**, 38% |
| PDB-CPX-142706 | X-ray 1.28 Å, 16% | cryo-EM **12 Å**, 96% |
| PDB-CPX-226212 | cryo-EM 3.0 Å, 20% | cryo-EM **10 Å**, 55% |

In 16 of 1,096 mixed complexes, S replaces a structure at 4 Å or better with one worse than 4.5 Å. Coverage-first does this in 15, M in 2 and P in none. **A resolution limit, kept outside the score, would prevent it.** We did not choose or test one, because the examples come from the holdout.

**2. Other limits**
- **No independent ground truth.** The checks count measured differences.
- **The balance between coverage and quality is a policy choice.** S leans towards coverage.
- **Very low coverage:** when every candidate covers little, small gains count for a lot. In PDB-CPX-134334, coverage rises from 1% to 6% while resolution worsens by 1.3 Å.
- **Quality describes the whole entry,** including bound macromolecules.
- **NMR** cannot be scored.
- **Author-reported R-free** is less certain than the validated value.

## 11. Recommendation

**Adopt the simpler approach as the leading candidate.** It is scientifically reasonable, performs comparably to simplified M, and is easier to run and explain.

| Part | Proposal | Status |
|---|---|---|
| Score | `S = C_min / E`, version `phase2-raw-v1` | tested on new complexes |
| Missing data | recorded values, then coverage-first | tested |
| Minimum improvement | 10% | tested; value to be agreed |
| Resolution limit | needed | **not yet defined or tested** |

**Keep simplified M if** protecting resolution matters more than gaining coverage in mixed-method complexes.

**Before any production use:** confirm where Q-score is stored, agree the resolution limit, then carry out the manual validation. The shortlist from Task 4 still applies, but was drawn without S. Some of the 118 geometry-only switches should be added.

## Reproducing this

```bash
python scripts/calibrate_raw_score.py
python scripts/run_raw_metrics_assessment.py   # offline, about 30 seconds
pytest
```

- **Notebook:** `notebooks/history/05_raw_metrics.ipynb`, which also compares all scores for any assessed complex.
- **Definition:** `config/raw_metrics_frozen.json` and the `raw_metrics` section of `config/benchmark.yaml`.
- **Tables:** `results/raw_*`.
- **Inputs:** those of Task 4, with source, retrieval time and checksum per entry in `data/final/quality_metrics.parquet`. Nothing new was downloaded.
- **Software versions:** `requirements.lock`.
