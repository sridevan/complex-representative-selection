# Representative selection, Phase 1: findings

Scoring version `phase1-v1`. Quality data retrieved 30 December 2026. Exploratory work: no production code or assignment was changed.

## Executive summary

1. **A better-covered alternative exists for about 1 in 20 complexes.** In 2,278 of 42,550 eligible complexes (5.4%), some candidate has a minimum core-chain coverage at least 10 points higher than the current representative. Low coverage is otherwise mostly a limit of the available structures: 5,304 of 8,086 heteromer representatives have a chain below 50%, but only 22 of those have an alternative at 90% or more.
2. **Minimum and harmonic coverage nearly always agree.** They prefer different candidates in 1,023 complexes (2.4%), and in only 38 is either difference 5 points or more. Minimum coverage is simpler and cannot hide an incomplete chain, so it is the better default.
3. **`overall_quality x coverage` is not ready to use as the single score.** It fixes most coverage problems, but in the benchmark it changed 38 of 60 representatives. Half of those changes (19) moved minimum coverage by less than 5 points. Quality varies far more between candidates than coverage does, so it decides most close cases, and it ignores resolution.
4. **Adding resolution to the quality term helps.** With minimum coverage it gives the same number of coverage gains (17), fewer changes (31) and less resolution loss. It is the best single score tested here, but it has not been judged by an expert.
5. **Coverage-first is the most conservative option.** It made 15 changes, 12 of them coverage gains of 5 points or more. It does little for heteromers, where often no candidate reaches 80%.

**Preliminary recommendation:** take `Q2 x C_min` and coverage-first forward to expert review of the blinded cases. Do not score the archive yet.

## 1. Objective and methodology

The question is whether one score per assembly can combine completeness and experimental quality well enough to select representatives.

| Term | Definition |
|---|---|
| `C_min` | lowest coverage of any physical core protein chain |
| `C_harm` | harmonic mean coverage over physical core protein chains; 0 if any chain is 0 |
| `Q1` | PDBe `overall_quality` / 100 |
| `Q2` | harmonic mean of the available wwPDB absolute percentiles and a resolution percentile, / 100 |

`overall_quality` is a harmonic mean of the available wwPDB percentiles: clashscore, Ramachandran and side-chain outliers, plus R-free and RSRZ outliers for X-ray. The resolution percentile in `Q2` uses a fixed archive distribution, so a score never depends on the other candidates.

| Strategy | Rule |
|---|---|
| A | current representative |
| B | coverage-first: candidates with `C_min` of at least 85%; if none, at least 80%; if none, keep the current representative |
| C | `Q1 x C_min` |
| D | `Q1 x C_harm` |
| C2, D2 | the same with `Q2` |

Within a tier, B uses the existing order: has a resolution, X-ray first, best resolution to two decimals, then assembly ID, with EM replacing X-ray when its resolution is at least 0.5 Å better. B, C and D ignore bound macromolecules. Score ties are broken by resolution, then assembly ID.

Unit tests check the five required properties: the score rises with coverage and with quality, missing differs from zero, other candidates have no effect, and identical homomer copies do not change coverage.

## 2. Snapshot intersection and final population

| Step | Assemblies | Complexes | With 2 or more candidates |
|---|---:|---:|---:|
| Complexes snapshot | 374,998 | 109,830 | 48,831 |
| Also in the coverage snapshot | 374,666 | 109,655 | 48,768 |
| All core chains mapped to UniProt | 335,930 | 81,338 | 43,508 |
| No chimeric core protein in the complex | 331,213 | 79,206 | 42,593 |
| One clear mapping per chain, composition verified | 331,046 | 79,132 | 42,558 |
| At least 2 candidates | 294,472 | 42,558 | 42,558 |
| **Current representative is eligible** | **294,431** | **42,550** | **42,550** |

The final population has 17,454 homomers, 17,010 monomers and 8,086 heteromers. Phase 0 reported 43,470 comparable complexes, of which 8,411 were heteromers. The reduction is mainly the chimera exclusion. For monomers the two coverage measures are identical, so they are not in the benchmark.

Eight complexes with 41 assemblies were set aside because their current representative is not eligible. The 332 assemblies missing from the coverage snapshot are a snapshot gap, not a biological judgement.

## 3. Excluded chimeric complexes

A complex was excluded if any candidate had a chimeric core protein. This removed **2,132 complexes and 4,717 assemblies**, including 915 complexes that otherwise had at least two candidates. A chimeric *bound* chain was not a reason to exclude.

Ambiguous mappings were counted separately (28 complexes, 47 assemblies), as were composition mismatches (65 complexes, 120 assemblies). All reasons are in `results/exclusions.csv`.

## 4. Coverage aggregation

![Minimum against harmonic coverage](figures/min_vs_harmonic.png)

| Measure | Heteromers (8,086) | Homomers (17,454) |
|---|---:|---:|
| Prefer different candidates | 428 (5.3%) | 595 (3.4%) |
| ... with either difference at least 2 points | 85 | 73 |
| ... with either difference at least 5 points | 22 | 16 |
| Harmonic choice hides an incomplete chain | 7 | 5 |
| Minimum choice is over-sensitive to one chain | 8 | 8 |
| Current `C_min` below 50% but `C_harm` at least 70% | 121 | 6 |

*Hides*: the harmonic choice has a chain below 50% and `C_min` is at least 5 points lower than the alternative. *Over-sensitive*: the minimum choice gains under 2 points of `C_min` but loses at least 5 of `C_harm`.

- **Imbalance.** Four chains at 100% and one at 20% give a harmonic mean of 56% and a minimum of 20%. The harmonic mean becomes more forgiving as more complete copies are added.
- **Homomers.** Identical copies with identical coverage have no effect. Disagreements arise only when copies differ in observed residues.
- **Stoichiometry.** Weighting proteins equally instead of chains changes the harmonic choice in 42 heteromers (0.5%).
- **Other means.** The arithmetic mean disagrees with the minimum in 1,014 heteromers and the geometric mean in 598. Neither offers an advantage.

The two failure modes are about equally rare, so the choice rests on clarity. `C_min` has a direct meaning: every core chain is at least this complete.

## 5. Quality-data availability

Data were retrieved for all 280 entries of the benchmark (203 X-ray, 77 cryo-EM). There are no NMR entries in it.

| Measure | X-ray (203) | Cryo-EM (77) |
|---|---:|---:|
| Resolution | 203 | 77 |
| `overall_quality` | 201 | 77 |
| `data_quality` | 173 | 0 |
| R-free | 161 | 0 |
| Q-score and atom inclusion | not applicable | 77 |

![Quality against resolution](figures/quality_by_method.png)

- **The quality value is not comparable between methods.** For cryo-EM it contains model geometry only. Its median is 54 for cryo-EM and 27 for X-ray, although the cryo-EM entries have worse median resolution (3.33 against 2.30 Å). A direct comparison therefore favours cryo-EM.
- Older X-ray entries without deposited structure factors also lack the data component.
- Three candidates from two entries (`21gj`, `6u1h`) have no quality value and were left unscored. None is a current representative.
- All quality values describe the whole entry, including any bound macromolecules, and cannot separate assemblies of the same entry.

## 6. Combined scoring results

The benchmark has 60 complexes (32 homomers, 28 heteromers) and 368 candidates. It was fixed before any quality data was retrieved and is **enriched for difficult cases, so these rates are not archive estimates**.

![Strategy overview](figures/strategy_overview.png)

| | A | B | C | D | C2 | D2 |
|---|---:|---:|---:|---:|---:|---:|
| Representatives changed | 0 | 15 | 38 | 39 | 31 | 31 |
| `C_min` up by 5 points or more | 0 | 12 | 17 | 16 | 17 | 15 |
| `C_min` down by 5 points or more | 0 | 0 | 2 | 2 | 1 | 1 |
| Mean `C_min` | 0.59 | 0.69 | 0.71 | 0.70 | 0.70 | 0.69 |
| Mean `C_harm` | 0.67 | 0.75 | 0.77 | 0.77 | 0.77 | 0.76 |
| Selections with a chain below 50% | 27 | 18 | 16 | 17 | 17 | 18 |
| Median resolution (Å) | 2.35 | 2.50 | 2.57 | 2.57 | 2.44 | 2.44 |
| Resolution worse by 0.5 Å or more | 0 | 5 | 8 | 8 | 5 | 4 |
| Switched from X-ray to cryo-EM | 0 | 2 | 5 | 5 | 3 | 3 |
| Clearly superior alternative left unselected | 5 | 4 | 0 | 0 | 0 | 0 |
| Flagged as questionable | 9 | 1 | 2 | 3 | 2 | 2 |

*Clearly superior*: same method, no worse on resolution or `Q1`, coverage within 2 points or better, and one large gain (10 points of `C_min`, 0.3 Å, or 0.15 of `Q1`). *Questionable*: `C_min` lower by 10 points or more, resolution worse by 1 Å or more, or a chain below 50% when a candidate with `C_min` of at least 80% exists. Both rules partly reuse the inputs of the scores, so good results for C and D are expected and are not independent support.

C and D select the same assembly in 54 of 60 complexes. The choice of quality term matters more: C and C2 agree in 47.

**Why quality dominates.** Within a complex, the best `Q1` is typically 1.8 times the worst, against 1.1 times for `C_min`. A product follows the term that varies more.

## 7. Representative changes and trade-offs

![Coverage and resolution trade-off](figures/tradeoff.png)

- **Homomers and heteromers.** B changes 10 of 32 homomers but only 5 of 28 heteromers, because it keeps the current representative when no candidate reaches 80%. This happened in 26 of 60 complexes. C and C2 change 17 and 14 heteromers.
- **Same method.** Among the 36 X-ray-only complexes, B, C and C2 change 8, 20 and 17. The median resolution change is +0.23, +0.29 and +0.10 Å. This is the most reliable comparison.
- **Mixed methods.** Among the 12 complexes with both methods, C changes 11 and moves 5 from X-ray to cryo-EM. Three of those five gain no coverage. C2 changes 7 and moves 3.
- **Same or different entry.** Nearly all changes go to another entry. Only 2 of 38 (C) and 2 of 31 (C2) stay in the same entry, and there only coverage can decide.
- **Controls.** C changes 3 of the 8 control complexes, where coverage is similar throughout, and C2 changes 2. These are pure quality decisions.
- **Evidence outside the score.** For cryo-EM entries, Q-score measures fit to the map and is not part of `Q1`. In the 9 changes made by C between cryo-EM entries, Q-score was better in 3 and worse in 6. The numbers are small, but they give no sign that `Q1` selects better-supported cryo-EM models.
- **Bound macromolecules.** The current rule prefers assemblies without them. Dropping only that preference changes 7 of 60 representatives. C and C2 move 6 and 5 representatives from unbound to bound, so part of their difference from A is a policy difference, not a quality finding.

## 8. Case studies

These 17 cases were selected by rule, largest effect first in each category. The comments describe the numbers. **No expert judgement has been made.**

| Case | Complex | Current | Alternative | Point to consider |
|---|---|---|---|---|
| 01 | PDB-CPX-227566 | `9nah_1`: 3.64 Å, `C_min` 0.36 | `9yb0_1`: 3.76 Å, 0.94 | D alone keeps the incomplete structure. The alternative has a poor Q-score (0.15) |
| 02 | PDB-CPX-157276 | `8j57_1`: 2.85 Å, 0.93 | `8jr1_1`: 3.17 Å, 0.88 | Only D changes, for 2 points of `C_harm` |
| 03 | PDB-CPX-187149 | `2qn6_1`: 2.15 Å, 0.13 | `3cw2_3`: 2.80 Å, 0.99 | Much more complete, but clashscore 26 and `Q1` 0.07 |
| 04 | PDB-CPX-180446 | `5v0s_1`: 2.01 Å, 0.18 | `6u60_1`: 2.10 Å, 0.97 | All new strategies agree; a clear improvement |
| 05 | PDB-CPX-150162 | `3e3i_1`: 2.00 Å, 0.91 | `4waj_1`: 2.70 Å, 0.81 | All scores accept lower coverage and resolution for better percentiles; doubtful |
| 06 | PDB-CPX-129964 | `6zbb_1`: 3.61 Å, 0.32 | `9w2t_1`: 4.10 Å, 0.26 | C and D choose a structure worse on both; `Q2` avoids it |
| 07 | PDB-CPX-192504 | `9r1p_1`: X-ray 2.29 Å, 0.41 | `9o7f_1`: EM 3.70 Å, 0.91 | Fragment at high resolution or fuller structure at low resolution? `Q2` keeps the fragment |
| 08 | PDB-CPX-132518 | `1af6_1`: X-ray 2.40 Å, 0.94 | `8b7v_1`: EM 3.00 Å, 0.94 | C and D switch method with no coverage gain |
| 09 | PDB-CPX-107900 | `9ilt_1`: X-ray 3.25 Å, 0.71 | `8k9f_1`: EM 2.90 Å, 0.71 | `Q2` finds better resolution at equal coverage; C prefers `8k9e_1` at 3.33 Å |
| 10 | PDB-CPX-123965 | `6mff_1`: 2.60 Å, 0.71 | `9ejg_1`: 2.20 Å, 0.71 | `Q2` improves resolution, but the assembly has a bound macromolecule. C chooses 3.00 Å |
| 11 | PDB-CPX-141431 | `4u0a_1`: 2.05 Å, 0.03 | `4u0b_2`: 2.80 Å, 0.03 | One protein is only 2.5% covered in both, so coverage cannot separate them |
| 12 | PDB-CPX-223987 | `9yqp_1`: 4.10 Å, 0.26 | `9yrp_1`: 4.13 Å, 0.78 | A large gain that B misses because it is below 80% |
| 13 | PDB-CPX-149647 | `7peb_1`: 3.67 Å, 0.26 | `7pec_1`: 4.24 Å, 0.78 | B misses it; D2 also keeps the current one |
| 14 | PDB-CPX-137490 | `7mkp_1`: 3.41 Å, 0.70 | `9zp4_1`: 2.42 Å, 0.69 | Better on resolution, geometry and Q-score; the current rule avoids it because of a bound macromolecule |
| 15 | PDB-CPX-175456 | `6u1k_1`: 1.67 Å, 1.00 | `6u1f_1`: 2.30 Å, 1.00 | All scores give up 0.6 Å for better percentiles; doubtful |
| 16 | PDB-CPX-120588 | `7cvw_1`: 1.54 Å, 0.99 | none | All strategies agree |
| 17 | PDB-CPX-141727 | `3thr_1`: 2.00 Å, 0.97 | none | All strategies agree |

For review without knowing the strategies, use `results/case_studies_blinded.csv` before opening this table or `results/case_studies_key.csv`.

## 9. Limitations

- The benchmark is small and enriched. Differences of one or two complexes between strategies are not meaningful.
- There is no reference answer. Until experts have reviewed cases, the results show how strategies *differ*, not which is right.
- Coverage counts observed residues against the full UniProt sequence. It does not consider signal peptides, processed chains or peptides that are naturally short (case 11).
- Percentiles are recalculated as the archive grows, so a stored score needs its retrieval date.
- One stratum was adjusted during sampling. Only 8 heteromers had minimum and harmonic differences of 2 points or more on both measures, so the threshold was lowered to 1 point. This was done before quality data were retrieved.
- Complexes with more than 40 candidates were not sampled, so very well-studied proteins are not represented.
- `Q2` is one simple way to include resolution. No weights were tuned.

## 10. Preliminary recommendation and points for discussion

1. **Use `C_min`** as the coverage measure.
2. **Do not use `Q1 x C` as it stands**, particularly across methods.
3. **Compare `Q2 x C_min` with coverage-first** in a blinded expert review of the 17 cases.
4. **Decide on the archive only after that review.**

Questions for discussion:

- Must the score compare X-ray and cryo-EM directly, or can method be handled separately?
- At similar coverage, should better percentiles outweigh better resolution (cases 05 and 15)?
- How much resolution is a more complete structure worth (cases 07 and 13)?
- Should the preference for assemblies without bound macromolecules remain (cases 10 and 14)?
- Is a change worthwhile when coverage is almost equal? A minimum improvement before replacing a representative would prevent many small changes. This was not tested.
