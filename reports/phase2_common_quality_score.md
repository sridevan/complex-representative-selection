# Phase 2, Task 2: a common assembly-level quality score

Scoring version `phase2-v1`, 30 December 2026. Exploratory work on the 60-complex Phase 1 benchmark. No production code or representative was changed. The benchmark is enriched for difficult cases, so its rates do not describe the archive.

## Summary

1. **The grouped score works within X-ray.** In the 36 X-ray-only complexes it makes 14 changes, and only 1 loses 0.5 Å or more. Phase 1's `Q2 × C_min` makes 17 changes, of which 4 do. It gives one fewer coverage gain (6 against 7).
2. **Within cryo-EM it performs like `Q2`.** Both change 7 of 12 complexes and give the same 7 coverage gains.
3. **It is not fair between methods.** At 3 Å, typical experimental evidence is 0.73 for cryo-EM and 0.13 for X-ray. In all 12 mixed complexes the new score moves the balance towards cryo-EM compared with `Q2`. Cryo-EM wins 8 of 12, against 5 with `Q2`.
4. **The formula is common, but its values are not.** The two evidence terms measure different things against different reference populations.
5. **Recommendation:** suitable for broader benchmarking **within one method**, after expert review. **Not suitable for choosing between X-ray and cryo-EM.** This is not a production recommendation.

## 1. Definition and justification

```
S = C_min × H(G, E)          H(a, b) = 2 / (1/a + 1/b)
```

| Part | Definition | Range |
|---|---|---|
| `C_min` | lowest observed coverage of any physical core protein chain | 0–1 |
| `G` | PDBe `geometry_quality` / 100: harmonic mean of the absolute percentiles for clashscore, Ramachandran, side chains and, where present, RNA suiteness | 0–1 |
| `E` | experimental evidence, section 2 | 0–1 |

- **Two equal groups.** Geometry and evidence have equal weight, as in the published PDBe formula. Three geometry percentiles cannot outvote two data percentiles.
- **Harmonic mean.** A poor part cannot be hidden by a good one.
- **Never negative.** More coverage can only help, unlike `ranking_score_8`.
- **Independent.** The score depends only on the entry and fixed references, not on the other candidates.

No weights were tuned. The definitions and one sensitivity version were fixed before any selection was calculated.

## 2. Experimental evidence

| Method | `E` | Reference population |
|---|---|---|
| X-ray | `H(data_quality / 100, resolution percentile / 100)` | R-free and RSRZ: wwPDB X-ray archive. Resolution: 207,416 X-ray entries (`config/resolution_reference_xray.csv`) |
| Cryo-EM | absolute Q-score percentile / 100 | wwPDB cryo-EM archive |
| NMR and others | none | not scored |

- **Resolution percentile:** the share of X-ray entries with the same or worse resolution.
- **Resolution is not added for cryo-EM.** Q-score already follows it closely (correlation −0.93 in these entries), so adding it would count it twice.
- **Sensitivity version:** X-ray resolution is ranked against all methods instead. It selects the same assembly in 55 of 60 complexes.
- **NMR is excluded** because it has no comparable evidence measure. The benchmark contains no NMR entries, so nothing was lost here. A broader study would leave NMR complexes unscored.

## 3. Comparability and missing data

### The scales do not match

![Evidence against resolution](figures/evidence_by_method.png)

| Resolution (±0.25 Å) | X-ray: resolution percentile | X-ray: median `E` (n) | Cryo-EM: median `E` (n) |
|---|---:|---:|---:|
| 2.0 Å | 54 | 0.42 (67) | 0.98 (6) |
| 2.5 Å | 24 | 0.24 (57) | 0.84 (11) |
| 3.0 Å | 8 | 0.13 (30) | 0.73 (19) |
| 3.5 Å | 2 | 0.03 (11) | 0.40 (21) |

Each entry is ranked against its own method. A 3 Å cryo-EM map is better than most cryo-EM maps, while a 3 Å crystal structure is among the worst 8% of crystal structures. Both statements are correct, but they do not show that the cryo-EM model is better supported.

This table does not prove that cryo-EM structures are over-valued, because resolution is defined differently in the two methods. It shows that the scales cannot be assumed equal. Ranking resolution against the whole archive only raises the 3 Å X-ray percentile from 8 to 17.

### Missing parts

| Situation | Entries | Treatment |
|---|---:|---|
| X-ray without `data_quality` | 28 | flagged, no score |
| X-ray without geometry and `data_quality` | 2 | flagged, no score |
| X-ray `data_quality` calculated without R-free | 12 | scored, flagged `incomplete` |
| X-ray `data_quality` calculated without RSRZ | 3 | scored, flagged `incomplete` |
| Geometry calculated without some percentiles | 15 | scored, flagged `incomplete` |

- **Effect of unscored entries.** 34 candidates in 6 complexes have no score. Only 3 of them, in 2 complexes (PDB-CPX-153332 and PDB-CPX-175456), could win even with the best possible missing values.
- **One current representative cannot be scored:** `1az3_1` in PDB-CPX-133700. It could not win with the best possible values.
- **This works against older entries.** Structures deposited without structure factors can never be selected. That is defensible as a preference for verifiable evidence, but it is a policy choice.
- **Incomplete parts are a remaining weakness.** PDBe leaves missing percentiles out of its values. Six of the 60 grouped-score selections rely on such a value.

## 4. Results against Phase 1 methods

A = current, B = coverage-first (85%, then 80%), C2 = `Q2 × C_min`, N = grouped score.

![Overview](figures/grouped_overview.png)

| All 60 complexes | A | B | C2 | N |
|---|---:|---:|---:|---:|
| Representatives changed | 0 | 15 | 31 | 30 |
| `C_min` up by 5 points or more | 0 | 12 | 17 | 17 |
| `C_min` down by 5 points or more | 0 | 0 | 1 | 1 |
| Mean `C_min` | 0.59 | 0.69 | 0.70 | 0.70 |
| Selections with a chain below 50% | 27 | 18 | 17 | 17 |
| Resolution worse by 0.5 Å or more | 0 | 5 | 5 | 5 |
| X-ray replaced by cryo-EM | 0 | 2 | 3 | **6** |
| Method switched without a 5-point coverage gain | 0 | 0 | 2 | **4** |
| Clearly superior alternative unselected | 5 | 4 | 0 | 0 |
| Flagged as questionable | 9 | 1 | 2 | 2 |

The last two rows use the Phase 1 rules, which overlap with the inputs of C2 and N. Zeros there are not independent support. C2 and N agree in 47 of 60 complexes.

### Single-method complexes

| | X-ray only (36): B | C2 | N | Cryo-EM only (12): B | C2 | N |
|---|---:|---:|---:|---:|---:|---:|
| Changed | 8 | 17 | **14** | 4 | 7 | 7 |
| `C_min` up / down by 5 points | 5 / 0 | 7 / 1 | 6 / 0 | 4 / 0 | 7 / 0 | 7 / 0 |
| Median resolution change (Å) | +0.22 | +0.10 | +0.09 | +0.06 | +0.12 | +0.20 |
| Resolution worse by 0.5 Å or more | 3 | 4 | **1** | 0 | 1 | 1 |

- **X-ray:** resolution has more influence in N than in `Q2`, where it is one percentile among up to six. This avoids several of the resolution losses.
- **Small differences still cause changes.** 12 of the 30 changes made by N alter coverage by less than 5 points. In 5 the winning score is less than 10% above the current one.

### Metrics outside the scores

For changes to another entry of the same method:

| | B | C2 | N |
|---|---:|---:|---:|
| X-ray: smaller gap between R-free and R-work | 4 of 6 | 12 of 16 | 10 of 13 |
| Cryo-EM: higher atom inclusion | 1 of 4 | 5 of 9 | 5 of 9 |

These are supporting checks only. The R gap is related to R-free, which is in the scores, and atom inclusion depends on the chosen contour level. The numbers are too small to separate C2 from N.

## 5. Mixed X-ray and cryo-EM complexes

![Method contest](figures/method_contest.png)

| 12 complexes | B | C2 | N |
|---|---:|---:|---:|
| Changed | 3 | 7 | 9 |
| X-ray replaced by cryo-EM | 2 | 3 | 6 |
| Cryo-EM replaced by X-ray | 1 | 0 | 0 |
| `C_min` up by 5 points or more | 3 | 3 | 4 |
| Resolution worse by 0.5 Å or more | 2 | 0 | 3 |

**The shift is systematic.** N raises the cryo-EM score relative to X-ray in every one of the 12 complexes.

The 8 cryo-EM selections by N fall into three groups:

| Group | Complexes | Reading |
|---|---|---|
| Cryo-EM is no worse on coverage **and** resolution | 103915, 128714, 136901, 137490 | reasonable by any strategy |
| Trade-off or near tie | 192504, 107900 | needs judgement |
| Cryo-EM is **worse** on resolution with no coverage gain | **132518, 183009** | caused by the evidence scale |

- **PDB-CPX-183009** is the clearest failure. N replaces a 2.10 Å crystal structure (`6lb7_1`, coverage 0.64) with a 3.10 Å cryo-EM structure (`6xqo_1`, coverage 0.58). Geometry is almost equal (0.35 and 0.37). The evidence values, 0.44 and 0.65, decide it.
- **PDB-CPX-132518** replaces a 2.40 Å crystal structure with a 3.00 Å cryo-EM structure at identical coverage. Here cryo-EM geometry is also better.

`Q2` is not a neutral reference either. It ranks both methods on one resolution scale, which tends to favour X-ray.

## 6. Case studies

The 17 Phase 1 cases were reused without change. **No expert has judged them. The comments describe numbers only.** N keeps the current representative in cases 02, 06, 11, 16 and 17.

| Case | Complex | N selects | Compared with | Point to consider |
|---|---|---|---|---|
| 01 | 227566 | `9yb0_1`: EM 3.76 Å, `C_min` 0.94, `E` 0.07 | current `9nah_1`: 3.64 Å, 0.36, `E` 0.18 | **More complete, poorer support.** Coverage outweighs very weak map fit |
| 03 | 187149 | `3cw2_3`: 2.80 Å, 0.99, `G` 0.05 | current `2qn6_1`: 2.15 Å, 0.13 | **More complete, poorer support.** Clashscore 26 |
| 04 | 180446 | `6u60_1`: 2.10 Å, 0.97 | current `5v0s_1`: 2.01 Å, 0.18 | B, C2 and N agree |
| 05 | 150162 | `2a8d_2`: 2.20 Å, 0.97 | C2 `4waj_1`: 2.70 Å, 0.81 | N avoids the doubtful Phase 1 choice, but clashscore rises from 4.7 (current) to 10.9 |
| 07 | 192504 | `9o7f_1`: EM 3.70 Å, 0.91 | current and C2 `9r1p_1`: X-ray 2.29 Å, 0.41 | **Methods compete.** Completeness against resolution. Q-score is low for its resolution (13th percentile) |
| 08 | 132518 | `8b7v_1`: EM 3.00 Å, 0.94 | current, B and C2 `1af6_1`: X-ray 2.40 Å, 0.94 | **Unexpected.** Method switch without coverage gain |
| 09 | 107900 | `8k9e_1`: EM 3.33 Å, 0.71 | C2 `8k9f_1`: EM 2.90 Å, 0.71 | **Quality and resolution disagree.** N prefers better geometry and Q-score over 0.4 Å |
| 10 | 123965 | `9ejg_1`: 2.20 Å, 0.71 | current `6mff_1`: 2.60 Å, 0.71 | Better on resolution and quality, but has a bound macromolecule |
| 12 | 223987 | `9yrp_1`: EM 4.13 Å, 0.78 | current and B `9yqp_1`: 4.10 Å, 0.26 | Large gain that B misses |
| 13 | 149647 | `7pec_1`: EM 4.24 Å, 0.78 | current and B `7peb_1`: 3.67 Å, 0.26 | Completeness against resolution |
| 14 | 137490 | `9zp4_1`: EM 2.42 Å, 0.69 | current `7mkp_1`: 3.41 Å, 0.70 | Better quality and map fit; has a bound macromolecule |
| 15 | 175456 | `6u1d_1`: 1.90 Å, 1.00 | C2 `6u1f_1`: 2.30 Å; current 1.67 Å | A smaller resolution loss than C2. R-free improves from 0.254 (current) to 0.196 |

**One important result outside the 17 cases.** In PDB-CPX-138163, N keeps `3twd_3` (1.90 Å, `C_min` 0.48) over `2oi7_3` (2.54 Å, 0.99). The scores are 0.290 and 0.281. B and C2 choose a more complete structure. Quality can still outweigh a doubling of coverage.

**Expert review files**
- `results/grouped_case_studies_blinded.csv`: up to 8 candidates per case, shuffled, without scores, assembly IDs or selections. It should be completed before reading this section.
- `results/grouped_case_studies_key.csv`: the key.

## 7. Strengths, weaknesses and limitations

**Strengths**
- simple, bounded, reproducible and based on published PDBe values
- gives evidence for cryo-EM that geometry-only scores lack
- resolution has a clearer role for X-ray, with fewer large losses
- missing evidence is visible instead of being filled in

**Weaknesses**
- not comparable between methods
- does not remove trade-offs between coverage and quality (PDB-CPX-138163)
- sensitive to small quality differences when coverage is equal
- X-ray entries without structure factors cannot be scored
- very low percentiles have a strong effect, because harmonic means follow the lowest value

**Limits of the evidence**
- 12 cryo-EM-only and 12 mixed complexes are too few for firm conclusions. Differences of one or two complexes are not meaningful.
- There is no expert reference answer.
- Quality describes the whole entry, including bound molecules, and cannot separate assemblies of one entry.
- wwPDB percentiles are recalculated as the archive grows, so scores need a retrieval date.
- `Q2` was kept exactly as in Phase 1, including its omission of RNA suiteness, so that the comparison is fair. `G` includes it.

## 8. Is the score suitable for broader benchmarking?

| Use | Suitable? | Reason |
|---|---|---|
| X-ray candidates only | **Yes**, after expert review | fewer changes and fewer resolution losses than `Q2`, similar coverage gains |
| Cryo-EM candidates only | **Tentatively** | behaves like `Q2`; only 12 complexes |
| Choosing between X-ray and cryo-EM | **No** | the evidence scales are not comparable |
| Production | **Not assessed** | outside this task |

A next step could be to score each method separately and settle the choice between methods by an explicit rule. This was not tested.

## 9. Questions for discussion

1. **Must one number compare X-ray and cryo-EM?** If so, what should count as equal evidence? Archive percentiles cannot answer this.
2. If not, which rule should choose between the best X-ray and the best cryo-EM structure?
3. How much coverage may be given up for quality (PDB-CPX-138163), and how much quality for coverage (cases 01, 03 and 07)?
4. Should a representative change when scores differ only slightly?
5. Is it acceptable that X-ray entries without structure factors are never selected?
6. Should the preference for assemblies without bound macromolecules remain (cases 10 and 14)?

## Reproducing the results

```bash
python scripts/prepare_evidence.py       # needs the cached records and entry_exp_method.csv
python scripts/run_grouped_benchmark.py  # needs only files in the repository
```

- Notebook `02_scoring_comparison.ipynb` shows these results and inspects any benchmark `PDB_COMPLEX_ID`.
- **Provenance:** `data/benchmark/quality_metrics.csv` holds retrieval times. `evidence_metrics.csv` holds the source, retrieval time and SHA-256 of each cryo-EM validation file. The retrieval time of those files is taken from the cached file's date.
- **No new data were downloaded.** Everything comes from the Phase 1 cache.
- **Checks:** all 51 tests pass, all three notebooks run, repeated runs give identical results, and every Phase 1 result file is unchanged.
