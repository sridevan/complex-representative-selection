# Final scoring safeguards, feasibility and computational validation

Phase 2, Task 6. This concludes the computational work. It changes nothing in production, and **no structure has been manually assessed**. No result here shows that a structure is biologically the better choice.

## Summary for discussion

**The problem.** The current rule ignores structural coverage, so a small high-resolution fragment can represent a complex that has a nearly complete structure.

**The proposal.** Give each assembly one score, then apply three separate rules.

```
S = C_min / E                                          higher is better
E = resolution + 3 × (1 − geometry_quality/100) + fit
fit = 17 × R-free (X-ray)   or   6 × (1 − Q-score) + 1.5 (cryo-EM)
```

`C_min` is the lowest coverage of any core protein chain. `E` works like a resolution in Å, made worse by poor geometry or poor fit.

| Rule | What it does |
|---|---|
| Resolution safeguard | Never select a structure worse than 6 Å if one at 4 Å or better exists |
| Missing data | If a structure without a score could win, use the coverage-first rule |
| Replacement | Keep the current representative unless the new score is at least 10% better |

**What it achieves** in the 1,243 complexes solved by both X-ray and cryo-EM:

| | Coverage-first | Simplified M | **Proposed policy** |
|---|---:|---:|---:|
| Coverage up by ≥5 points | 201 | 275 | **340** |
| Coverage down by ≥5 points | 0 | 35 | **12** |
| Resolution worse by ≥0.3 Å | 164 | 303 | **317** |
| X-ray replaced by cryo-EM | 155 | 359 | **389** |
| Changed, nothing better | 16 | 123 | **19** |
| Below 50% coverage when ≥50% was available (224 today) | 101 | 71 | **22** |

**Why not use `ranking_score_8`?** It ranks single chains. Its quality term is negative for 90% of the cryo-EM and half of the X-ray entries we checked. When it is negative, more coverage gives a *lower* score.

**What it costs to run.** Very little: under a second for 321,000 assemblies, with no archive-wide statistics.

**What we need from you:**
1. **Q-score.** Can it be made available to the weekly process? It is in the public wwPDB validation files.
2. **Coverage against resolution.** Is this balance acceptable? In mixed complexes, about a quarter of representatives would have clearly worse resolution than now.
3. **The 6 Å and 10% values.** Both are reasonable policy choices, not measured constants.

## 1. Executive summary

- **Score:** unchanged since Task 5 (`phase2-raw-v1`). No new formula was needed.
- **Safeguard:** a conditional 6 Å limit. It affects 7 of the 3,243 complexes examined earlier. In a new test on 270 complexes **not used before**, it removed all 11 selections worse than 6 Å.
- **Replacement rule:** the most useful addition. It cuts pointless changes and makes representatives stable when validation data are updated.
- **Q-score:** public PDBe services do not provide it. It is available in the public wwPDB validation files.
- **Status:** ready for team discussion and manual validation, not for production.

## 2. Resolution safeguards

### What was tested

| Rule | Meaning |
|---|---|
| Absolute | Exclude candidates worse than 4.5, 6 or 10 Å. If none remain, keep all. |
| Conditional | The same limits, but only if a candidate at 4 Å or better exists. |
| Relative | Exclude candidates more than 2, 3 or 5 Å worse than the best available. |

A safeguard decides which candidates may be selected. It never changes a score.

### Results on the 3,243 complexes examined before (exploratory)

| Rule | Selections affected | Still worse than 6 Å* | Lose ≥20 points of coverage | End below 10% coverage | Cryo-EM to X-ray |
|---|---:|---:|---:|---:|---:|
| None | – | 7 | – | – | – |
| Absolute 4.5 Å | 25 | 0 | 17 | 7 | 16 |
| Absolute 6 Å | 9 | 0 | 7 | 4 | 5 |
| Absolute 10 Å | 3 | 4 | 3 | 2 | 3 |
| Conditional 4.5 Å | 21 | 0 | 16 | 6 | 15 |
| **Conditional 6 Å** | **7** | **0** | **7** | **3** | **5** |
| Conditional 10 Å | 3 | 4 | 3 | 2 | 3 |
| Relative 2 Å | 55 | 0 | 39 | 22 | 40 |
| Relative 3 Å | 17 | 1 | 12 | 7 | 13 |
| Relative 5 Å | 5 | 2 | 5 | 3 | 4 |

\* Although a candidate at 4 Å or better exists.

**Fallback.** In 67, 44 and 15 complexes, every candidate is worse than the absolute 4.5, 6 and 10 Å limits, so all stay eligible. The number decided by coverage-first is 63 under every rule.

**Why conditional 6 Å:**
- It is the least intrusive rule here that leaves no selection worse than 6 Å when a well-resolved structure exists. This includes your three examples.
- **10 Å is too loose.** It misses PDB-CPX-226212, which is exactly 10.0 Å.
- **4.5 Å is too strict.** It would replace a 4.7 Å model covering 85% with a 2.0 Å fragment covering 6% (PDB-CPX-127731).
- **Relative rules are harder to explain** and depend on the best resolution available, so adding one small high-resolution fragment can exclude other structures.

### Results on untouched complexes

We froze the rule, then tested it on 270 complexes never used in any phase. Each has a candidate worse than 4.5 Å and one at 4 Å or better, so the set is deliberately difficult. Each was solved by X-ray or cryo-EM alone, apart from a few NMR or diffraction entries of other kinds; **no untouched mixed-method complexes exist**.

| | No safeguard | Conditional 6 Å |
|---|---:|---:|
| Selected structure worse than 6 Å | 11 | **0** |
| Worse than 10 Å | 1 | **0** |
| Coverage lost, ≥20 points | – | 7 of 11 affected |
| Median resolution gained | – | 3.9 Å |

### Where the safeguard is questionable

**It can swap one extreme for another:**

| Complex | Without | With |
|---|---|---|
| PDB-CPX-149635 | 28 Å, 38% coverage | 1.55 Å, 4% |
| PDB-CPX-142706 | 12 Å, 96% | 1.28 Å, 16% |
| PDB-CPX-226212 | 10 Å, 55% | 3.0 Å, 20% |
| PDB-CPX-212968 | **6.06 Å, 94%** | 1.61 Å, 16% |
| PDB-CPX-149794 | 9.6 Å, 75% | 2.6 Å, **0.4%** |
| PDB-CPX-150728 (untouched) | 30.6 Å, 87% | 2.83 Å, **0.9%** |

In the last two, neither choice represents the complex well. Such cases could be flagged for users.

**One flaw was found in the untouched set.** In PDB-CPX-154740, the "good" structure is a fiber-diffraction entry that cannot be scored, so it should not have triggered the rule. **We recommend counting only scored structures as good alternatives.** That changes this one selection among all 3,513. The results here use the original, frozen rule.

## 3. Comparison with `ranking_score_8`

| | `ranking_score_8` | S |
|---|---|---|
| Ranks | chains mapped to a UniProt accession | assemblies of a complex |
| Completeness | mapped coverage × observed ratio of one chain | lowest coverage over all core chains |
| Quality | geometry + data/5 − 30 × resolution | effective resolution in Å |
| Cryo-EM fit | not used | Q-score |
| Can be negative | yes | no |

**Score 8 is not designed for assemblies.** To illustrate its behaviour, we made an **experimental** assembly form: `(G + D/5 − 30d) × 100 × C_min`. PDBe does not use it.

![Response to coverage and resolution](figures/policy_score8.png)

*A typical structure with one value changed at a time: geometry 60, coverage 60%, R-free 0.23 or Q-score 0.5.*

| Question | Score 8 form | S |
|---|---|---|
| More coverage? | Better if the quality term is positive, **worse if negative** | Always better |
| Worse resolution? | Large effect; turns negative near 2.3 Å for this X-ray example and 2.0 Å for cryo-EM | Gradual effect |
| Better geometry? | Large effect | Moderate effect |
| Better R-free? | Only through `data_quality`, at one fifth of the weight | Direct effect |
| Better Q-score? | **No effect** | Direct effect |

**How often is the quality term negative?** In 9,791 of 10,843 cryo-EM entries (90%) and 10,146 of 20,384 X-ray entries (50%). With `/2` instead of `/5`, X-ray falls to 42% and cryo-EM does not change. Either reading leaves the problem.

**Does it change choices?** The cleanest test uses assemblies of the same PDB entry: all quality values are equal, so only coverage differs. In 136 complexes this difference is at least 5 points. **The score 8 form prefers the less complete assembly in 88 of them,** all with a negative quality term. In PDB-CPX-145074, that means 4% coverage instead of 87%.

**Real examples:**

| Complex | S selects | Score 8 form selects |
|---|---|---|
| PDB-CPX-130154 | cryo-EM 2.9 Å, 94% | X-ray 2.0 Å, 18% |
| PDB-CPX-136316 | X-ray 2.4 Å, 64% | cryo-EM 3.2 Å, 3% |
| PDB-CPX-142706 | cryo-EM 12 Å, 96% | X-ray 1.28 Å, 16% |

In the last one, the score 8 form makes the more sensible choice, and S needs the safeguard.

**Conclusion:** score 8 answers a different question. An assembly needs a measure that covers all its chains, uses cryo-EM evidence, and never rewards missing structure. This does not show that score 8 is wrong for its own purpose.

## 4. Q-score availability

| Place | Q-score? | Evidence |
|---|---|---|
| wwPDB validation XML | **Yes** | in 9,952 of 10,048 cryo-EM entries (99%) in Task 4 |
| wwPDB validation mmCIF | **Yes** | field `_pdbx_vrpt_summary_em.Q_score`, checked for one entry (`8oq3`) |
| EMDB | **Yes** | filled 22 of the 96 gaps |
| PDBe public API | **Not found** | no mention in its published description; absent from three responses checked |

**Do not call the EMDB API weekly.** It is a small backup: leaving it out changes 5 of 3,513 selections.

*Details of PDBe's internal software are not included in this public version.*

### If Q-score were missing

We removed every Q-score to see the effect on the policy without the 10% rule:

| | Coverage-first decides | Selections that differ |
|---|---:|---:|
| Mixed (1,243) | 828 (now 32) | 504 |
| Cryo-EM only (1,000) | 1,000 (now 19) | 302 |
| X-ray only (1,000) | 12 (unchanged) | 0 |

**Q-score is therefore essential.** Without it, the policy falls back to coverage-first for most complexes with cryo-EM structures. That is safe, but loses most of the benefit. Normal gaps are small: under 1% of cryo-EM entries have no Q-score from either source.

## 5. Complete scoring evaluation

**Status of the data.** All 3,243 complexes below had been examined in earlier phases. The score was frozen before most were scored, but the safeguard was chosen on them. Only the 270 complexes in the last part are untouched.

### Which part does what? (1,243 mixed-method complexes)

| | Changed | Coverage up / down | Resolution worse | Nothing better | Only worse | Worse than 6 Å* |
|---|---:|---:|---:|---:|---:|---:|
| A. Current | – | – | – | – | – | 3 |
| B. Coverage-first | 241 | 201 / 0 | 164 | 16 | 11 | 11 |
| C. Simplified M | 708 | 275 / 35 | 303 | 123 | 39 | 1 |
| D. S alone | 781 | 364 / 18 | 408 | 93 | 26 | 6 |
| S + missing-data fallback | 762 | 364 / 15 | 399 | 89 | 23 | 6 |
| S + safeguard | 781 | 360 / 20 | 404 | 93 | 26 | 0 |
| **E. S + safeguard + fallback** | 762 | 360 / 17 | 395 | 89 | 23 | 0 |
| S + 10% rule only | 581 | 342 / 13 | 328 | 22 | 13 | 6 |
| **E + 10% rule (proposed)** | **565** | **340 / 12** | **317** | **19** | **10** | **0** |
| C + 10% rule | 583 | 264 / 29 | 272 | 53 | 30 | 1 |

\* Although a candidate at 4 Å or better exists.

- **The score** brings the coverage gains.
- **The 10% rule** removes most pointless changes.
- **The safeguard** stops rare extremes and does little else.
- **The fallback** has a small effect, but prevents known failures (section 6).

### By experimental method (proposed policy)

| | Mixed | X-ray only | Cryo-EM only |
|---|---:|---:|---:|
| Complexes | 1,243 | 1,000 | 1,000 |
| Changed | 565 | 125 | 152 |
| Coverage up / down | 340 / 12 | 25 / 0 | 88 / 0 |
| Resolution better / worse | 71 / 317 | 9 / 38 | 20 / 52 |
| Geometry better / worse | 353 / 115 | 81 / 14 | 73 / 25 |
| R-free or Q-score better / worse | 52 / 42 | 68 / 10 | 38 / **56** |
| X-ray to cryo-EM / reverse | 389 / 16 | – | – |
| Worse on several, better on nothing | 3 | 4 | 3 |
| ≥1 Å worse with no coverage gain | 11 | 1 | 1 |

- **Cryo-EM only:** Q-score gets worse more often than better, because coverage gains often come with poorer maps.
- **X-ray to cryo-EM:** 250 of the 389 switches bring a coverage gain of at least 5 points.

### By complex type (mixed-method, proposed policy)

| | Heteromers (293) | Homomers (663) | Monomers (287) |
|---|---:|---:|---:|
| Changed | 120 | 294 | 151 |
| Coverage up / down | 68 / 1 | 156 / 6 | 116 / 5 |
| Resolution worse | 49 | 162 | 106 |
| Changed, nothing better | 4 | 11 | 4 |

### Severely incomplete representatives

These have a core chain below 50% although an assembly with every chain at 50% or more exists. Counts are for mixed complexes: **224 today**, 101 with coverage-first, 71 with M and **22** with the proposed policy.

### Untouched complexes (270, difficult by design)

| | Coverage-first | Simplified M | S alone | **Proposed policy** |
|---|---:|---:|---:|---:|
| Changed | 33 | 92 | 116 | **67** |
| Coverage up / down | 28 / 0 | 28 / 5 | 51 / 3 | **39 / 1** |
| Resolution worse | 24 | 31 | 50 | **30** |
| Changed, nothing better | 1 | 20 | 20 | **3** |
| Only worse | 0 | 11 | 8 | **2** |
| Worse than 6 Å* | 10 | 2 | 12 | **0** |

The pattern matches the earlier sets. **These checks partly favour S,** because they use the measurements it contains.

## 6. Missing-data handling

| Order | X-ray | Cryo-EM |
|---|---|---|
| 1 | validated R-free | Q-score, wwPDB file |
| 2 | R-free reported by the authors | Q-score, EMDB |
| 3 | no score | no score |

The source is stored with each value. Nothing is set to zero or estimated.

**When does coverage-first decide?** When an unscored candidate would win with a very good fit value (R-free 0.15 or Q-score 0.75), or when nothing is scored. It chooses only among candidates the safeguard allows.

| | Mixed | X-ray only | Cryo-EM only | Untouched |
|---|---:|---:|---:|---:|
| Coverage-first decides | 32 | 12 | 19 | 10 |
| No candidate has a score | 0 | 4 | 4 | 1 |

- **If nothing can be scored,** coverage-first is applied: 85%, then 80%, then the current representative stays.
- **Both earlier failures stay fixed.** PDB-CPX-111695 and PDB-CPX-136316 keep their X-ray structures.
- **Author-reported R-free matters.** Without it, coverage-first would decide in 95 mixed complexes instead of 32, and 33 selections would differ.
- **Invalid values:** missing or impossible inputs, such as a resolution of zero, give no score, and the reason is recorded. We found missing values but no impossible ones.
- **Zero coverage** gives a score of zero. It occurs in 62 assemblies of the 3,243 complexes.
- **Division is safe,** because E is always larger than the resolution.
- **Remaining gap:** NMR and other methods cannot be scored.

## 7. Score stability

![Effect of the 10% rule](figures/policy_stability.png)

*Mixed-method complexes.*

**When validation data are updated.** We swapped values between the PDBe API and the wwPDB files, which were produced at different times:

| Representatives that change | Without the 10% rule | With it |
|---|---:|---:|
| Mixed (1,243) | 86 | **4** |
| X-ray only (1,000) | 44 | **4** |
| Cryo-EM only (1,000) | 37 | **2** |

**When new entries arrive.** We replayed 2022 to 2026 by adding entries by deposition year. The 10% rule reduces changes in mixed complexes by 23–39% per year, for example from 124 to 83 in 2025. The remaining changes come from clearly better-scoring structures. This replay uses today's validation values throughout and deposition, not release, dates.

**The cost of the 10% rule:** 20 of 360 coverage gains are lost in mixed complexes. It also makes the result depend on history: two runs with different starting representatives can end differently. The current representative must therefore be an explicit, stored input.

The rule does not protect a representative that the safeguard excludes, and it does not apply when the fallback decides.

## 8. Implementation considerations

**No production code was changed.** *Details of PDBe's internal software are not included in this public version.*

| Topic | Finding |
|---|---|
| Cost | 321,000 assemblies in 0.8 s, about 0.5 GB of memory, on a laptop. Reading the inputs will take longer. |
| Each assembly scored on its own | Yes |
| Effect of new candidates on existing scores | None. They can change which assembly is selected. |
| Archive-wide statistics | None calculated. `geometry_quality` contains percentiles that PDBe already produces. |
| Ties | Score to six decimals, then resolution, then entry ID and assembly number. Row order has no effect. |
| Stale or incomplete data | A new entry without validation values gets no score. If it could win, coverage-first decides that week. |
| A failed Q-score load | Would silently shift many complexes to coverage-first. **The task should stop if the share of cryo-EM entries with a Q-score falls well below its usual 99%.** |

**What to store with each representative:** score and policy version, S and E, each input value and its source, validation report date, whether the safeguard, fallback or 10% rule decided, and the previous representative.

## 9. Recommended methodology

| Part | Recommendation | Evidence |
|---|---|---|
| **Formula** | `S = C_min / E`, `phase2-raw-v1` | tested in Tasks 5 and 6 |
| **Resolution safeguard** | none worse than 6 Å if a *scored* structure at 4 Å or better exists | chosen on examined data; effect confirmed on 270 untouched complexes, without the word "scored" |
| **Missing data** | recorded values, then coverage-first | tested |
| **Replacement rule** | at least 10% better; provisional | tested on examined data; same pattern on untouched |

**Unresolved policy decisions**
1. Is this balance between coverage and resolution right for PDBe-KB users?
2. Are 6 Å, 4 Å and 10% acceptable?
3. Should the 10% rule apply at first launch? Applying it keeps more of today's representatives: 565 mixed complexes change instead of 762.
4. Should complexes without a good representative be flagged?
5. Which step of the pipeline should make the decision?

## 10. Limitations

- **No expert judgement.** All checks count measured differences. Whether the selected structures are better is unknown until manual validation.
- **X-ray and cryo-EM are not strictly comparable.** The 1.5 offset assumes equal support at about 3 Å. Within its uncertainty, switches to cryo-EM vary considerably (Task 5).
- **The coefficients are empirical.** They follow a stated rule but are not physical constants.
- **S prefers cryo-EM slightly at equal resolution,** mainly through geometry.
- **No untouched mixed-method data remain.** All 1,243 have been examined.
- **The stability tests are approximations.** We had no two dated releases.
- **Quality describes the whole entry,** including bound macromolecules.
- **Very low coverage** can still be selected when nothing better exists, or because of the safeguard.

## 11. Summary for discussion

At the start of this report, written to stand alone.

## 12. Manual-validation shortlist

24 cases. The three named examples are included on purpose. The rest are random draws within categories set by the numbers.

| Category | Cases |
|---|---:|
| Extreme resolution, named examples | 3 |
| Extreme resolution, others | 4 |
| Coverage against quality | 4 |
| S and simplified M choose different methods | 4 |
| Cryo-EM selected for geometry only | 3 |
| Missing data affects the choice | 2 |
| The 10% rule decides | 2 |
| 4.5–6 Å structure kept despite a better-resolved one | 2 |

- **For reviewers:** `results/policy_shortlist_blinded.csv`, with empty columns for the assessment.
- **Key:** `results/policy_shortlist_key.csv`. Open it afterwards.

This replaces the Task 4 shortlist, which was drawn without S. Reviewers should not read section 2 first, because it reveals some selections. No assessments have been entered.

## Reproducing this

```bash
python scripts/run_policy_assessment.py   # offline, about 10 seconds
pytest
```

- **Notebook:** `notebooks/history/06_selection_policy.ipynb`, which can also inspect any assessed complex.
- **Frozen definitions:** `config/raw_metrics_frozen.json` and `config/policy_frozen.json`.
- **Untouched set:** `data/safeguard_test/`, with source, retrieval time and checksum per entry. `scripts/prepare_safeguard_test.py` defines it.
- **Tables:** `results/policy_*`.
