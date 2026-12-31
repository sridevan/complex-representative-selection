# Final benchmark reconciliation and production readiness

Phase 2, Task 7. No formula, coefficient or threshold was changed, and nothing in production was touched. **No structure has been manually assessed**, so no result here shows that a structure is biologically the better choice.

## 1. Executive summary

- **Actual `ranking_score_8` values were used.** They match 99.3% of the physical core chains and 99.4% of the assemblies.
- **As an assembly score, mean `ranking_score_8` does not fix the coverage problem.** In complexes with both X-ray and cryo-EM structures, it leaves 214 representatives below 50% coverage although a more complete structure exists. Today there are 222; the proposed method leaves 23.
- **The reason is the sign of the score, not the averaging.** When the scores are negative, more coverage makes them lower.
- **The proposed method has a real cost:** resolution is clearly worse than today in about a quarter of those complexes.
- **The safeguard was corrected as requested.** It changes one selection of 3,513, and **that new selection is arguably worse** (section 6).
- **Q-score** is available from public wwPDB validation files (section 7).
- **Recommendation:** S with the three selection rules, version `phase2-policy-v2`, ready for scientific discussion and manual validation.

## 2. Historical `ranking_score_8` data audit

**Source:** `observed_segments_with_ranking.csv`, exported 20 November 2026 (207 MB). The file and the supplied ZIP are identical.

| Check | Result |
|---|---:|
| Segment rows | 4,541,002 |
| Distinct source chain and accession pairs | 1,367,743 |
| PDB entries | 246,086 |
| Pairs with conflicting scores | **0** |
| Rows without a score | 0 |
| Fully repeated rows | 40 (no effect) |

Both earlier figures are confirmed.

**Weighting is `/5`.** For 1,180 entries, `/5` and `/2` give scores of opposite sign. The stored sign matches `/5` in all of them.

**Signs of the scores:**

| | Negative | Zero | Positive |
|---|---:|---:|---:|
| Canonical accession | 776,421 (76%) | 5,623 | 235,956 |
| Isoform accession | 10,058 | 335,922 (96%) | 3,763 |

**A stored zero is ambiguous.** Zero is stored when the SIFTS coverage value is missing, and a very small score also rounds to zero. Among 54 zero-scored core chains we could check, 30 should have had a clearly non-zero score. A false zero would beat every negative score, so we treat zeros as missing if the chain has coverage. Section 5 shows that this choice does not matter.

**Age.** The export is about three weeks older than the assembly data. For 116,409 chains, we recalculated the score from the quality values we hold: the sign always agrees, and 93% are within 10%. The rest can come from updated values or from small differences in how coverage is defined.

## 3. Assembly-level aggregation

```
mean score 8 = sum of the stored scores of all physical core protein chains / number of those chains
```

**This is an experiment for comparison. PDBe does not use it.**

- **Matching key:** PDB entry, `source_struct_asym_id` and `source_accession`. The assembly chain identifier must not be used, because it differs from the source chain for 36% of the core chains.
- **Segments:** each chain and accession counts once.
- **Symmetry copies:** each copy receives the score of its source chain and counts once.
- **Signs** are kept.
- **Missing or ambiguous score in any core chain:** the assembly is not scored.
- **Left out:** bound macromolecules and complexes with chimeric core proteins.

## 4. Matched-population statistics

| All eligible complexes | Matched | Total | |
|---|---:|---:|---:|
| Physical core chains | 938,248 | 944,889 | 99.3% |
| Assemblies with every core chain scored | 292,633 | 294,431 | 99.4% |
| Complexes with two or more scored candidates | 42,307 | 42,550 | 99.4% |
| Current representatives scored | 42,246 | 42,550 | 99.3% |
| **Complexes compared** (both conditions) | **42,224** | 42,550 | 99.2% |

**Why chains do not match:**

| Reason | Chains | Entries |
|---|---:|---:|
| Stored zero although the chain has coverage | 3,909 | 698 |
| Entry not in the export, mostly newer entries | 2,664 | 554 |
| UniProt accession has changed | 68 | 31 |

These assemblies are left out of the comparison, not treated as poor. The remapped chains are listed in `results/score8_remapped_chains.csv`.

**For the head-to-head benchmark,** a candidate must have both scores, so every method chooses from the same list:

| | Complexes | Compared |
|---|---:|---:|
| Mixed X-ray and cryo-EM | 1,243 | 1,207 |
| X-ray only (sample) | 1,000 | 987 |
| Cryo-EM only (sample) | 1,000 | 983 |
| Task 6 test set | 270 | 256 |

## 5. Direct comparison of actual score 8 and the proposed score

**This is not a fully contemporaneous comparison:** score 8 uses November values and S uses December values. Neither score is a ground truth, and their numerical values are not comparable. Only the selected assemblies are compared.

### Mixed-method complexes (1,207)

![Outcomes in mixed-method complexes](figures/reconciliation_overview.png)

*Orange: mean score 8. Blue: proposed method. Changes are measured against the current representative.*

| | Coverage-first | **Mean score 8** | S alone | **S with policy** |
|---|---:|---:|---:|---:|
| Representatives changed | 235 | 652 | 748 | 551 |
| Coverage up / down by ≥5 points | 196 / 0 | **109 / 89** | 357 / 12 | **331 / 9** |
| Coverage up / down by ≥20 points | 147 / 0 | **57 / 44** | 256 / 0 | **249 / 2** |
| Below 50% although ≥50% is available (222 today) | 101 | **214** | 19 | **23** |
| Resolution better / worse by ≥0.3 Å | 23 / 164 | 81 / **221** | 72 / 392 | 66 / **309** |
| Geometry better / worse | 90 / 95 | **488 / 14** | 437 / 133 | 351 / 110 |
| R-free or Q-score better / worse | 7 / 36 | 72 / 69 | 76 / 47 | 52 / 38 |
| X-ray to cryo-EM / reverse | 154 / 19 | 289 / 20 | 469 / 19 | 387 / 13 |
| Changed, nothing better | 15 | 114 | 85 | 15 |

### Direct disagreements

Mean score 8 and the proposed policy choose the same assembly in 637 of the 1,207 mixed complexes. In the other 570, the score 8 choice has:

| Compared with the proposed choice | Better | Worse |
|---|---:|---:|
| Coverage (≥5 points) | 4 | **313** |
| Coverage (≥20 points) | 0 | **241** |
| Resolution (≥0.3 Å) | **237** | 121 |
| Geometry (≥10 points) | **313** | 77 |
| R-free or Q-score | 65 | 66 |

**So the trade-off is clear:** score 8 favours geometry and resolution; S favours completeness.

**In 33 disagreements** outside the test set, the proposed choice is worse on at least two quality measures without a coverage gain of 5 points. These often involve very small fragments, where a small absolute gain is a large relative one. For example, in PDB-CPX-134334 S prefers 5% coverage at 2.8 Å to 1% at 1.5 Å.

### Other groups

| | Coverage up / down, score 8 | Coverage up / down, proposed | Resolution worse, score 8 / proposed |
|---|---:|---:|---:|
| X-ray only (987) | 13 / 21 | 25 / 0 | 67 / 38 |
| Cryo-EM only (983) | 21 / 44 | 88 / 0 | 77 / 52 |
| Mixed: heteromers (283) | 27 / 22 | 65 / 1 | 40 / 46 |
| Mixed: homomers (645) | 51 / 40 | 152 / 6 | 129 / 159 |
| Mixed: monomers (279) | 31 / 27 | 114 / 2 | 52 / 104 |

- **Heteromers:** mean score 8 leaves 31 of 283 below 50% (27 today). The proposed method leaves 2.
- **Single-method complexes:** mean score 8 also makes many small changes. In X-ray-only complexes it changes 430 of 987 representatives, 247 of them with nothing better.

### All 42,224 comparable complexes

This uses no quality values of our own, so S is not included.

| | Coverage-first | Mean score 8 |
|---|---:|---:|
| Changed | 1,896 | 17,930 (42%) |
| Coverage up / down by ≥5 points | 1,068 / 17 | **792 / 1,287** |
| Coverage down by ≥20 points | 0 | 373 |
| Below 50% although ≥50% is available (1,069 today) | 679 | **1,183** |

Across the archive, mean score 8 would therefore lower coverage more often than raise it.

### Why this happens

**Negative means are common:** 91% of cryo-EM and 54% of X-ray assemblies.

**The clearest test** uses assemblies of the same PDB entry. Resolution and quality are identical, so only coverage differs. We found 1,834 such cases with a difference of at least 5 points:

| Mean scores | Cases | Less complete assembly selected |
|---|---:|---:|
| All negative | 1,348 | **1,335 (99%)** |
| Not all negative | 486 | 1 |

This confirms, with the stored values, what the illustrative form suggested in Task 6. **Score 8 may still be suitable for its own purpose,** ranking single chains for a UniProt accession; that was not tested.

**Largest differences:**

| Complex | Mean score 8 selects | Proposed method selects |
|---|---|---|
| PDB-CPX-169822 | X-ray 2.80 Å, 3% | X-ray 2.85 Å, 94% |
| PDB-CPX-129157 | X-ray 3.0 Å, 3% | cryo-EM 2.6 Å, 94% |
| PDB-CPX-120969 | X-ray 1.35 Å, 5% | cryo-EM 3.4 Å, 96% |
| PDB-CPX-130126 | X-ray 2.3 Å, 7% | cryo-EM **5.2 Å**, 95% |

The last is debatable, and a good case for expert review.

**Robustness.** Using stored zeros as scores changes the mixed result only slightly (coverage 110 up, 90 down). Keeping candidates without S also makes little difference (109 up, 98 down).

## 6. Corrected resolution safeguard

**Corrected rule:** if at least one candidate **with a valid score** has a resolution of 4 Å or better, candidates worse than 6 Å cannot be selected. This was changed after seeing the earlier results, so **it is exploratory, not independently validated**.

| | 3,243 examined complexes | | 270 test complexes | |
|---|---:|---:|---:|---:|
| | Original | Corrected | Original | Corrected |
| Selections affected | 7 | 7 | 11 | 10 |
| Selections worse than 6 Å despite one at ≤4 Å | 0 | 0 | 0 | **1** |
| Coverage lost, ≥20 points | 7 | 7 | 7 | 7 |
| End below 10% coverage | 3 | 3 | 3 | 3 |
| Cryo-EM changed to X-ray | 5 | 5 | 0 | 0 |

Values are before the 10% rule. Without any safeguard, 7 and 11 selections are worse than 6 Å.

**Effect of the correction:**
- It returns 10 candidates in 4 complexes to the comparison.
- It changes **one** selection, PDB-CPX-154740.
- The three named extreme examples stay prevented.

**That one change needs attention:**

| PDB-CPX-154740 | Method | Resolution | Coverage |
|---|---|---:|---:|
| Original rule: current representative kept | fiber diffraction | 3.2 Å | 68% |
| Corrected rule | cryo-EM | **8.0 Å** | **58%** |

The rule now works as intended, but the outcome is worse on both measures. **The safeguard is not the real cause.** The current structure uses a method that S cannot score, so it cannot compete, and the fallback has no "best possible" value for that method.

**How common is this?** In 18 of 3,513 complexes, a current representative without a score is replaced on score alone. Coverage falls by at least 5 points in 6 of them, and resolution is worse by at least 0.3 Å in 6. All 18 are in `results/reconciliation_unscored_current_replaced.csv`.

**Suggested policy question, not implemented:** should a current representative without a score be replaced automatically, or only after review?

**Other questionable results remain** from Task 6: PDB-CPX-149794 still goes from 9.6 Å with 75% coverage to 2.6 Å with 0.4%.

## 7. Q-score availability

| Place | Q-score | Status |
|---|---|---|
| wwPDB validation XML | yes, 99% of cryo-EM entries | verified |
| wwPDB validation mmCIF | yes, `_pdbx_vrpt_summary_em.Q_score` | verified for one entry |
| EMDB | yes, as a backup | verified |

**No weekly EMDB calls are needed.** They would change only 5 of 3,513 selections. *Details of PDBe's internal software are not included in this public version.*

## 8. Consolidated representative-selection results

### Full benchmark

All candidates are included. Score 8 is not shown because it is not available for all of them.

| | Coverage-first | Simplified M | S alone | **S with policy** |
|---|---:|---:|---:|---:|
| **Mixed (1,243)** | | | | |
| Changed | 241 | 708 | 781 | 565 |
| Coverage up / down ≥5 points | 201 / 0 | 275 / 35 | 364 / 18 | 340 / 12 |
| Coverage up / down ≥20 points | 150 / 0 | 200 / 9 | 259 / 2 | 253 / 3 |
| Resolution worse | 164 | 303 | 408 | 317 |
| Below 50% although ≥50% is available (224 today) | 101 | 71 | 20 | 22 |
| Changed, nothing better | 16 | 123 | 93 | 19 |
| **X-ray only (1,000)** | | | | |
| Changed | 49 | 420 | 365 | 125 |
| Coverage up / down | 21 / 1 | 24 / 6 | 30 / 1 | 25 / 0 |
| Resolution worse | 17 | 100 | 66 | 38 |
| **Cryo-EM only (1,000)** | | | | |
| Changed | 67 | 224 | 335 | 152 |
| Coverage up / down | 38 / 0 | 70 / 7 | 108 / 1 | 88 / 0 |
| Resolution worse | 31 | 41 | 94 | 52 |
| Q-score worse | 31 | 32 | 85 | 56 |

"S with policy" gives the same results as in Task 6 for these three groups. The matched results are in section 5; there, simplified M has 268 coverage gains and 30 losses.

### Stability as entries are added

Representatives that change in mixed-method complexes, matched set, adding entries by deposition year:

| | 2022 | 2023 | 2024 | 2025 | 2026 |
|---|---:|---:|---:|---:|---:|
| Coverage-first | 43 | 50 | 54 | 48 | 10 |
| Mean score 8 | 90 | 123 | 129 | 105 | 17 |
| S alone | 120 | 139 | 145 | 118 | 25 |
| **S with policy** | 87 | 105 | 109 | 79 | 15 |

**Part of this comes from the 10% rule, not from S.** That rule cannot be applied to score 8, because "10% better" has no clear meaning for negative numbers. The replay uses today's quality values.

### Where the proposed method is better and worse

| Better | Worse |
|---|---|
| Rarely leaves a very incomplete representative when a better one exists | Resolution is clearly worse in 317 of 1,243 mixed complexes |
| Rarely loses coverage | Moves 389 of them from X-ray to cryo-EM |
| Few pointless changes | In cryo-EM-only complexes, Q-score falls more often than it rises (56 against 38) |
| Uses cryo-EM fit | Depends on Q-score being available |
| Always prefers more coverage, all else equal | Can favour tiny coverage gains between very small fragments |

**Sensitivity to missing evidence:** coverage-first decides in 72 of 3,513 complexes. Without any Q-score, it would decide 828 of the 1,243 mixed complexes (Task 6).

## 9. Proposed final scoring and selection methodology

**Assembly score** (`phase2-raw-v1`, unchanged):

```
S = C_min / E
E = resolution + 3 × (1 − geometry_quality/100) + F
F = 17 × R-free (X-ray)   or   6 × (1 − Q-score) + 1.5 (cryo-EM)
```

The score of an assembly depends only on its own values, never on other candidates.

**Selection policy** (`phase2-policy-v2`, exploratory), in this order:

1. **Score** every candidate that has valid values. Others get no score.
2. **Safeguard.** If a scored candidate at 4 Å or better exists, exclude candidates worse than 6 Å, scored or not. Candidates without a resolution are not excluded.
3. **Select.** Take the highest S. If an unscored candidate could win with a very good fit value, or if nothing is scored, use coverage-first among the remaining candidates.
4. **Replace.** Keep the current representative unless the new score is at least 10% higher.

**Special situations** (3,513 complexes):

| Situation | What happens | Complexes |
|---|---|---:|
| No previous representative | Steps 1–3 only; the 10% rule is skipped | – |
| Tied best score | Better resolution, then entry ID, then assembly number | 375 |
| Current representative excluded by the safeguard | It is replaced; the 10% rule cannot keep it | 5 |
| Coverage-first decides | The 10% rule is skipped | 72 |
| – of which no candidate has a score | 85% coverage, then 80%, then the current representative stays; if there is none, the existing rule | 9 |
| Current representative has no score | If coverage-first does not decide, it is replaced by the best-scored candidate | 55, of which 18 replaced on score |
| Current representative no longer exists | Treated as no previous representative | – |

**Release-to-release consistency:** the same inputs always give the same result, and row order has no effect. However, the 10% rule makes the result depend on the previous representative, which must be stored. A small improvement below 10% each week will not replace it, but the comparison is always with the current representative, so gains add up over time.

## 10. Operational requirements

*Details of PDBe's internal software are not included in this public version.*

- **Cost:** under a second for all assemblies, about 0.5 GB of memory, no archive-wide statistics.
- **Stop condition:** halt if the share of cryo-EM entries with a Q-score falls well below 99%. Otherwise many complexes would silently move to coverage-first.
- **Store per representative:** score and policy version, S, E, inputs with their sources, which rule decided, and the previous representative.
- **Main design question:** the representative is chosen today before coverage is known.

## 11. Limitations and remaining scientific decisions

**Limitations**
- **No expert assessment.** All results count measured differences.
- **The measures partly favour S,** because it contains coverage, resolution, geometry and fit. Score 8 was not designed for assemblies.
- **The mean is our choice.** It can hide one poorly covered chain. The sign problem would remain with other averages.
- **Different dates:** November for score 8, December for S.
- **The benchmarks are not archive-wide rates.** Mixed complexes are a small share of the archive.
- **No unused data remain** for testing the corrected safeguard or mixed complexes.
- **X-ray and cryo-EM fit are not strictly comparable.** The 1.5 offset is an assumption.

**Decisions needed**
1. Is the balance between coverage and resolution right?
2. Are 6 Å, 4 Å and 10% acceptable?
3. Should a representative without a score be replaced automatically?
4. Should the 10% rule apply at first launch?
5. Which pipeline step should choose the representative?

**Manual validation shortlist: 30 cases.** The 24 earlier cases stay, now with the score 8 choice added where available. Six are new:

| New cases | Number |
|---|---:|
| Corrected safeguard (PDB-CPX-154740) | 1 |
| Score 8 selects a much less complete assembly | 2 |
| The same, within one PDB entry | 1 |
| Score 8 has better resolution at similar coverage | 2 |

Reviewers use `results/reconciliation_shortlist_blinded.csv`; the key is `results/reconciliation_shortlist_key.csv`. They should not read this report first. This list replaces the Task 6 list.

## 12. Summary for discussion

**Problem.** The current rule ignores coverage. In 1,069 of 42,224 complexes, the representative has a chain below 50% coverage although a more complete structure exists.

**Can we reuse `ranking_score_8`?** We averaged the actual stored scores over the core chains of each assembly. This does not solve the problem: 1,183 such complexes would remain, slightly more than today. The scores are negative for 91% of cryo-EM and 54% of X-ray assemblies, and a negative score gets *worse* with more coverage. Between assemblies of the same entry with negative scores, it chose the less complete one in 99% of cases.

**Proposal.** One simple score per assembly, `S = coverage of the least complete chain / effective resolution`, plus three rules:
1. Nothing worse than 6 Å if a scored structure at 4 Å or better exists.
2. Coverage-first if missing data make the score unreliable.
3. Replace a representative only for a gain of at least 10%.

**Result** in 1,207 complexes with both X-ray and cryo-EM structures:

| | Today | Mean score 8 | Proposed |
|---|---:|---:|---:|
| Below 50% coverage, better available | 222 | 214 | **23** |
| Coverage up / down | – | 109 / 89 | **331 / 9** |
| Resolution clearly worse | – | 221 | **309** |

**The price** is resolution: about one in four of these complexes would get a clearly less well-resolved representative, mostly in exchange for coverage.

**What we need:**
1. **Q-score:** can it be made available to the weekly process? It is in the public wwPDB validation files.
2. **Agreement** on the balance between coverage and resolution, and on 6 Å, 4 Å and 10%.
3. **Expert review** of 30 selected cases before any production work.

## Reproducing this

```bash
python scripts/run_reconciliation.py   # offline, about 45 seconds
pytest
```

- **Notebooks:** 07 shows all comparisons. 06 and 07 can inspect any of the 3,513 assessed complexes: set `PDB_COMPLEX_ID`.
- **Optional input:** `scripts/prepare_score8.py` needs the 207 MB export, which is not included. Its small result is in `data/score8/`.
- **Machine-readable selections and measurements:** `results/reconciliation_selections.parquet`, one row per complex and method. Tables are in `results/reconciliation_*.csv` and `results/score8_*.csv`.
- **Policy definition:** `config/policy_v2.json`.
