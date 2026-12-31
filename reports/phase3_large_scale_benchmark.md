# Large-scale representative selection benchmark

Phase 3. The formula, coefficients and selection rules were not changed (`phase2-raw-v1`, `phase2-policy-v2`), and nothing in production was touched. **No structure has been manually assessed**, so no result here shows that a structure is biologically the better choice.

## 1. Executive summary

We applied six selection methods to a random 15% sample: **6,383 of 42,550 eligible complexes** (2,552 monomers, 2,618 homomers, 1,213 heteromers).

- **The proposed method (S with its rules) selects more complete structures for all three types.** Coverage rises by at least 5 points in 307 of 5,962 comparable complexes and falls in 4. Score 8 raises it in 105 and lowers it in 156.
- **Score 8 does not solve the coverage problem, even for monomers**, where its stored value is used directly. It leaves 76 of 2,267 monomers below 50% coverage although a more complete structure exists. Today there are 75; the proposed method leaves 15.
- **The gain has a price.** With the proposed method, resolution is at least 0.3 Å worse than today in 5.0% of complexes, and at least 1 Å worse in 1.2%.
- **Score 8 is better than S in one respect:** where they disagree on a monomer, its choice more often has clearly better geometry (180 against 20).
- **The rules matter.** S alone would change 35% of representatives, often for no clear benefit. With the rules, 14% change.
- **One rule has a weak spot.** At very low coverage, a 10% better score can mean less than one point of coverage. This causes needless changes, mostly in heteromers (section 12).

**These comparisons partly favour S by design.** Coverage, resolution, geometry and fit are inputs of S, so better coverage was expected. The results show how large the gains and costs are, not that the balance is right. That needs expert judgement.

## 2. Eligible population and sampling methodology

**Eligible complexes** have at least two candidate assemblies, UniProt-mapped core proteins, known coverage for every core chain, no chimeric core protein and an eligible current representative. The steps are in `results/population_funnel.csv`. There is no minimum coverage, and bound macromolecules are ignored.

**Sample:** random within 56 strata, defined by complex type, experimental methods, number of candidates (2, 3–5, 6 or more) and whether coverage varies by at least 5 points. Every stratum was sampled at about 15%, so no group is enriched. The seed is 20270401.

**The sample was frozen before we retrieved quality values for the new complexes.** Its checksum is in `data/large_scale/manifest.json`.

**Uncertainty:** ranges in this report are 95% intervals that account for the strata and the finite population.

**Check against exact values.** Some measures need no quality data, so we could compute them for all complexes. The sample agrees in 11 of 14 comparisons. The three misses are the same measure, for three methods whose choices overlap:

| Below 50% although a better one is available | All eligible complexes | Sample estimate |
|---|---:|---:|
| Current | 2.5% | 3.0% (2.6–3.4) |
| Coverage-first | 1.6% | 2.1% (1.8–2.4) |
| Score 8 | 2.8% | 3.2% (2.8–3.6) |

The sample contains slightly too many such complexes, by chance. **Differences between methods are more reliable than the absolute rate for this measure.** We kept the frozen sample.

## 3. Exact complex counts by type

| Type | Eligible | Sampled | X-ray only | Cryo-EM only | Both | Includes NMR or other | Examined before |
|---|---:|---:|---:|---:|---:|---:|---:|
| Monomer | 17,010 | 2,552 | 2,010 | 41 | 43 | 458 | 123 |
| Homomer | 17,454 | 2,618 | 2,243 | 177 | 100 | 98 | 306 |
| Heteromer | 8,086 | 1,213 | 857 | 257 | 44 | 55 | 238 |
| **All** | **42,550** | **6,383** | 5,110 | 475 | 187 | 611 | **667** |

The sample has 48,326 candidate assemblies from 33,398 PDB entries.

**Two sets are used below:**

- **Full set (6,383):** every sampled complex. Score 8 is not shown.
- **Comparable set (5,962):** the current representative and at least one other candidate have both score 8 and S. All methods choose from the same candidates.

The comparable set has 2,267 monomers, 2,534 homomers and 1,161 heteromers. The 421 complexes left out are listed with reasons in `results/phase3_matched_exclusions.csv`. The main reason is a current representative without S (287), often an NMR structure.

## 4. Experimental-quality data availability

| Method | Entries | With geometry | With R-free or Q-score | With S |
|---|---:|---:|---:|---:|
| X-ray | 28,233 | 28,227 | 27,433 | 27,427 |
| Cryo-EM | 3,838 | 3,828 | 3,805 | 3,797 |
| NMR, other or unknown | 1,327 | 3 | 0 | 0 |

- **R-free** is the wwPDB-recalculated value for 25,747 entries and the author-reported value for 1,686.
- **Q-score** comes from wwPDB validation files (3,795) or EMDB (10).
- **One implausible value:** 4xnc has a recalculated R-free of 1.792. It is treated as missing.
- **Missing values stay missing.** Candidates without S remain in the full set and are handled by the missing-data rule.

**Score 8:** 48,098 of 48,326 candidates have one. For 139, a stored zero is ambiguous, because zero is also stored when coverage is missing; these count as missing. The mean is negative for 45% of monomer, 64% of homomer and 76% of heteromer assemblies.

## 5. Overall strategy comparison

Comparable set, 5,962 complexes. Changes are relative to the current representative.

| | Current | Coverage-first | Score 8 | Simplified M | S alone | S with rules |
|---|---:|---:|---:|---:|---:|---:|
| Representative changed | – | 233 (3.9%) | 2,520 (42.3%) | 2,393 (40.1%) | 2,165 (36.3%) | 846 (14.2%) |
| Below 50%, better available | 168 (2.8%) | 117 (2.0%) | 167 (2.8%) | 56 (0.9%) | 18 (0.3%) | 34 (0.6%) |
| Coverage up ≥ 5 points | – | 132 | 105 | 287 | 373 | 307 |
| Coverage down ≥ 5 points | – | 0 | 156 | 31 | 7 | 4 |
| Resolution worse ≥ 0.3 Å | – | 118 (2.0%) | 415 (7.0%) | 694 (11.6%) | 508 (8.5%) | 299 (5.0%) |
| Resolution better ≥ 0.3 Å | – | 24 | 61 | 61 | 63 | 54 |
| Changed, nothing clearly better | – | 62 (1.0%) | 1,344 (22.5%) | 1,159 (19.4%) | 867 (14.5%) | 69 (1.2%) |

"Clearly" means at least 5 points of coverage, 0.3 Å, 10 points of geometry, 0.02 R-free or 0.05 Q-score.

![Results by type](figures/phase3_overview.png)

**Estimated effect of S with rules on all 42,550 complexes** (from the full set): about 5,950 representatives would change. Coverage would rise by at least 5 points in about 2,150, and resolution would worsen by at least 0.3 Å in about 2,030.

**The coverage-first rule is a serious alternative.** It changes far fewer representatives and never lowers coverage by 5 points in the sample, but it leaves over three times as many incomplete ones as S with rules (117 against 34).

## 6. Monomers: comparison with the actual `ranking_score_8`

A monomer has one core chain, so its stored score is used directly, without averaging. Two cautions remain:

- **Score 8 was designed to rank chains for one UniProt accession.** Here it ranks assemblies of one PDB-CPX complex.
- **The candidates differ.** A UniProt ranking also includes chains from homomers and heteromers; a monomer complex does not.

This is therefore a test of its usefulness here, not of its original purpose.

### Against the current representative (2,267 monomers)

| | Current | Coverage-first | Score 8 | S alone | S with rules |
|---|---:|---:|---:|---:|---:|
| Representative changed | – | 84 | 1,027 | 883 | 340 |
| Below 50%, better available | 75 | 55 | 76 | 8 | 15 |
| Coverage up / down ≥ 5 points | – | 48 / 0 | 49 / 64 | 153 / 4 | 131 / 2 |
| Resolution worse ≥ 0.3 Å / ≥ 1 Å | – | 44 / 20 | 167 / 6 | 192 / 45 | 130 / 37 |
| Geometry better / worse | – | 15 / 35 | 421 / 6 | 330 / 65 | 217 / 50 |
| R-free better / worse (X-ray to X-ray) | – | 11 / 34 | 134 / 140 | 186 / 91 | 129 / 61 |

Score 8 improves geometry most and rarely loses 1 Å or more. It does not improve coverage overall.

### Score 8 directly against S

They choose the same assembly for 1,451 monomers (64%) and differ for 816 (36%). In 412 of the 816, both choices come from the same PDB entry.

| Score 8's choice, compared with that of S | Better | Worse |
|---|---:|---:|
| Coverage, ≥ 5 points | 0 | 162 |
| Coverage, ≥ 20 points | 0 | 76 |
| Resolution, ≥ 0.3 Å | 100 | 64 |
| Resolution, ≥ 1 Å | 36 | 3 |
| Geometry, ≥ 10 points | 180 | 20 |
| R-free, ≥ 0.02 (781 X-ray pairs) | 53 | 157 |
| Q-score, ≥ 0.05 (17 cryo-EM pairs) | 2 | 8 |

![Monomers: score 8 and S](figures/phase3_monomer.png)

### Negative and positive scores

| Stored scores of the candidates | Monomers | Different choice | Score 8's choice ≥ 5 points less complete |
|---|---:|---:|---:|
| All negative | 840 | 483 (58%) | 90 (10.7%) |
| Both signs | 743 | 224 (30%) | 67 (9.0%) |
| All positive | 684 | 109 (16%) | 5 (0.7%) |

**Two separate effects cause the losses:**

1. **Negative scores reverse the role of coverage.** Score 8 multiplies quality by coverage, so if quality is negative, more coverage lowers the score. The clearest test is one PDB entry whose assemblies differ by at least 5 points. When all scores were negative, score 8 chose a less complete one in **127 of 127** entries. When all were positive, it did so in 0 of 42. S did so in 0 of 169.
2. **With both signs, a fragment with a positive score beats a nearly complete structure with a negative one.** For PDB-CPX-135322, score 8 keeps 8gdy (23% coverage, 2.05 Å, score 6). S selects 4ekz (89%, 2.51 Å, score −4,566).

### Cost of the extra coverage

In the 162 monomers where S gains at least 5 points over score 8:

- 84 have no clear loss of resolution.
- 78 are at least 0.3 Å worse, and 35 of these at least 1 Å worse.

### Where score 8 may be the more reasonable choice

- **Similar coverage, better evidence.** In 654 of the 816, coverage differs by less than 5 points. Score 8's choice is clearly better on something and worse on nothing in 22, and the reverse is true in 66. The other 566 have no clear difference (460) or a mixed one (106).
- **Resolution given up for a modest gain.** In 3 monomers, S gives up at least 1 Å for less than 10 points of coverage. For PDB-CPX-110283, S selects 8v5p (26%, 4.33 Å) over 8v5l (19%, 3.09 Å). This choice is questionable.
- **Geometry.** S gives geometry limited weight: 10 points count as much as 0.3 Å.

**Does S introduce new problems for monomers?** Yes, three: larger resolution losses than score 8, less improvement in geometry, and no score for NMR structures.

**Conclusion for monomers:** score 8 is not a suitable replacement for selecting complete monomer representatives. S fixes the coverage problem, but whether it gives up too much resolution in some cases needs manual review.

## 7. Homomers and heteromers: comparison with mean score 8

The assembly value is the plain mean of the stored scores of all physical core chains. **This is an experiment; PDBe does not use score 8 this way.**

| | Homomers (2,534) | | | Heteromers (1,161) | | |
|---|---:|---:|---:|---:|---:|---:|
| | **Current** | **Score 8** | **S with rules** | **Current** | **Score 8** | **S with rules** |
| Representative changed | – | 1,004 | 322 | – | 489 | 184 |
| Below 50%, better available | 65 | 62 | 16 | 28 | 29 | 3 |
| Coverage up / down ≥ 5 points | – | 43 / 64 | 114 / 2 | – | 13 / 28 | 62 / 0 |
| Resolution worse ≥ 0.3 Å | – | 189 | 108 | – | 59 | 61 |
| Geometry better / worse | – | 444 / 11 | 216 / 34 | – | 172 / 2 | 76 / 25 |

**The mean penalises complete assemblies when scores are negative, as in monomers.** Among entries whose assemblies differ in coverage and have only negative scores, it chose a less complete one in 81 of 81 homomer and 18 of 18 heteromer cases.

**For heteromers, using the lowest chain helps only a little with uneven coverage.** The representative has one core protein below 50% while another is at 80% or more in 374 heteromers today, 375 with score 8 and 357 with S and its rules. Usually no better structure exists.

## 8. Coverage improvements and losses

Full set, 6,383 complexes.

| Change in lowest core-chain coverage | Coverage-first | S alone | S with rules |
|---|---:|---:|---:|
| Up ≥ 5 points | 146 | 387 | 323 |
| Up ≥ 10 points | 119 | 276 | 257 |
| Up ≥ 20 points | 91 | 192 | 190 |
| Down ≥ 5 points | 0 | 21 | 12 |
| Down ≥ 20 points | 0 | 3 | 3 |
| A choice ≥ 20 points more complete remains (218 today) | 125 | 28 | 31 |

- **The gains of S with rules are usually large:** the median is 24 points among the 323.
- **Most of its losses come from missing data.** In 8 of the 12, the current representative has no S, usually because it is an NMR structure, and a less complete one replaces it (section 11).

## 9. Resolution and validation trade-offs

**What the 305 complexes with clearly worse resolution gain** (S with rules, full set):

| | Complexes |
|---|---:|
| Coverage up ≥ 5 points | 204 |
| of these, up ≥ 20 points | 137 |
| No clear coverage gain, but better geometry or fit | 82 |
| No clear gain at all | 19 |

- **At least 1 Å worse:** 73 complexes, with a median coverage gain of 37 points. In 9, the gain is below 10 points.
- **More coverage does not always cost resolution:** of the 323 with a clear gain, 109 have no clear loss. In 10, resolution cannot be compared because one structure has none.
- **Same-method comparisons:** R-free improves in 281 X-ray pairs and worsens in 108. Q-score improves in 28 cryo-EM pairs and worsens in 32. R-free and Q-score are never compared with each other.

![Coverage and resolution changes](figures/phase3_tradeoff.png)

**When the most complete and the best-resolved candidate clearly differ** (331 comparable complexes), the current rule almost always takes the best-resolved one:

![Which side each method takes](figures/phase3_conflicts.png)

S with rules takes the more complete one in 67% of these monomers, 50% of homomers and 61% of heteromers. This is a deliberate preference for coverage, and it is the main decision for reviewers.

## 10. Cross-method behaviour

- **S with rules replaces an X-ray representative with a cryo-EM one in 69 complexes** (1.1%); the reverse happens in 2. In 45 of the 69, coverage rises by at least 5 points.
- **At similar coverage and resolution, S prefers cryo-EM in 71% of pairs** (73 complexes). Cryo-EM geometry is better in 76% of these pairs. The typical advantage is 0.70 Å from geometry and 0.11 Å from fit.
- **This is not proof of bias, but it needs attention.** Cryo-EM models are often refined with strong geometry restraints, so good geometry may not mean equally good evidence. In 14 of the 69 changes, geometry is the only clear improvement.
- **All 187 sampled complexes with both methods had been examined in earlier phases.** This section is not an independent test.

## 11. Safeguard and missing-data effects

**Safeguard** (nothing worse than 6 Å if a scored structure at 4 Å or better exists): it excludes a candidate in 57 complexes but **changes only 2 selections**. In PDB-CPX-105356 it replaces a 98% complete structure at 6.8 Å with a 35% complete one at 2.8 Å. It protects against extremes but is hardly needed in practice, and its effect can be debatable.

**Missing-data rule:** coverage-first decides in 289 complexes, including 216 with no scored candidate. It changes the choice of S in 55. Resolution is clearly better in 19 of these, but geometry is worse in 26 and better in 6.

**Current representative without S** (288 complexes): the 10% rule cannot protect it, because there is no score to compare. As a sensitivity test, we kept such representatives:

| | S with rules | Keeping unscored representatives |
|---|---:|---:|
| Representative changed | 893 | 852 |
| Coverage up / down ≥ 5 points | 323 / 12 | 312 / 4 |
| Changed, nothing clearly better | 92 | 70 |

The 41 affected complexes are mostly monomers with NMR structures. Keeping them avoids 8 losses of coverage but misses 11 gains. This is a policy decision and has not been adopted.

## 12. Effects of the 10% threshold

**It prevents many unnecessary changes.** The rule keeps the current representative in 1,316 complexes. In 1,047 of these (80%), the higher-scoring structure was not clearly better on any measure.

**Its cost:** 63 of the 1,316 miss a coverage gain of at least 5 points, and 4 miss at least 20.

**It makes selections stable.** We replaced R-free and geometry values with those from the other official source. Without the rule, 307 selections change (4.8%); with it, 18 (0.3%).

**Small score differences are common but usually harmless.** The best two candidates are within 1% in 39% of complexes. In only 1.1% are they within 1% and also clearly different in coverage or resolution.

**A weakness at very low coverage.** S is proportional to coverage, so a change from 5.2% to 6.0% counts as a 15% improvement. In the full set, 92 replacements bring no clear benefit. In 70 of these, both structures cover less than 20%; 51 of the 70 are heteromers, and 33 are changes between assemblies of the same entry. A minimum absolute coverage gain might prevent them, but the policy is frozen, so this was not tested.

**Dependence on the number of candidates.** S with rules changes 4% of monomers with two candidates and 28% of those with six or more. The figures are 4% and 28% for homomers, and 10% and 30% for heteromers.

## 13. Previously seen versus unseen complexes

"Seen" means examined in Phases 0–2. **The formula was developed with some of the 667 seen complexes, so only the 5,716 unseen ones count as new evidence.** The earlier score 8 comparison did cover all complexes, but it did not use S or quality values.

| S with rules, full set | Seen (667) | Unseen (5,716) |
|---|---:|---:|
| Representative changed | 26.8% | 12.5% |
| Coverage up ≥ 5 points | 13.1% | 4.1% |
| Coverage down ≥ 5 points | 0% | 0.2% |
| Resolution worse ≥ 0.3 Å | 11.7% | 4.0% |
| Below 50%, better available (today) | 1.3% (8.9%) | 0.7% (2.3%) |

The seen group contains many mixed-method and other difficult complexes, so the groups are not directly comparable.

**The main result holds in unseen complexes** (5,312 comparable): 111 are below 50% with a better option today, 111 with score 8 and 26 with S and its rules. The same pattern appears in all three types.

## 14. Informative cases and problematic rankings

`results/phase3_shortlist_blinded.csv` lists **31 complexes** for later review, without showing which method chose what. The key is in `results/phase3_shortlist_key.csv`. Thirty are unseen. One complex can fit several categories but is listed once.

| Why it matters | Complex | Choice today → S with rules |
|---|---|---|
| Large coverage gain at little cost | PDB-CPX-188433 | 1o7f (42%, 2.5 Å) → 4f7z (94%, 2.6 Å) |
| Large gain, large resolution cost | PDB-CPX-101663 | 7o4c (16%, 1.51 Å) → 7o4b (67%, 2.59 Å) |
| **Questionable:** small gain for 1.55 Å | PDB-CPX-138958 | 4czx (16%, 1.85 Å) → 4czy (25%, 3.40 Å) |
| **Questionable:** small gain for 1.24 Å | PDB-CPX-110283 | 8v5l (19%, 3.09 Å) → 8v5p (26%, 4.33 Å) |
| **Questionable:** small gain for 1.47 Å | PDB-CPX-175904 | 6l5h (4%, 1.30 Å) → 6l5j (10%, 2.77 Å) |
| Change of method | PDB-CPX-129285 | 1a3a (23%, X-ray, 1.8 Å) → 22xr (96%, cryo-EM, 2.88 Å) |
| Kept by the 10% rule | PDB-CPX-149047 | 3l5i kept (32%, 1.9 Å); S alone prefers 3l5h (64%, 3.6 Å) |

These labels come from the numbers only. They are not expert judgements.

## 15. Reproducibility and limitations

**Reproducing:** `python scripts/run_large_scale.py` rebuilds all tables from the included data in about 45 seconds, without network access. Notebook `08_large_scale_benchmark.ipynb` recreates the figures and can inspect any sampled complex.

- **Consistency:** for the 527 complexes also assessed in Task 7, every choice is identical.
- **Provenance:** each quality value has a source, retrieval time and checksum in `data/large_scale/quality_metrics.parquet`. Quality data were retrieved on 30–31 December 2026. Score 8 comes from the export of 20 November 2026.

**Limitations:**

- No independent measure of the "right" representative exists. S is judged partly on its own inputs.
- Quality values describe the whole PDB entry, including bound macromolecules, not only the core proteins.
- The score 8 export is older than the assembly data.
- Chimeric core proteins, complexes with one candidate and unmapped proteins are not covered.
- The sample has few cryo-EM-only monomers (41) and safeguard cases (2), so conclusions about them are weak.

## 16. Overall assessment

| Question | Answer |
|---|---|
| When is coverage favoured over resolution? | In 50–67% of clear conflicts, depending on type. Today this almost never happens. |
| Reasonable for all three types? | The pattern is the same in all three. Needless changes are more common in heteromers. |
| Do heteromers benefit from using the lowest chain? | Yes for overall completeness, but only slightly for uneven coverage. |
| Do monomers behave similarly? | Yes, but missing data matters more because of NMR structures. |
| Is cryo-EM systematically favoured? | It is preferred in 71% of similar pairs, mainly because of geometry. Not settled. |
| Does the safeguard remove extremes? | Yes, but it rarely matters: 2 selections. |
| Does the 10% rule prevent unnecessary changes? | Yes, except at very low coverage. |
| Do small score differences cause instability? | Without the 10% rule, yes. With it, 0.3% change. |
| Does mean score 8 penalise complete assemblies with negative scores? | Yes, in all 99 homomer and heteromer tests within one entry. |

**The benchmark supports taking S with its rules forward to manual review.** It does not support score 8 as an assembly-level replacement. It does not show that S is ready for production: its balance between coverage and resolution is a scientific choice that these numbers cannot validate.

## 17. Remaining questions for discussion

1. **Is the balance right?** Is at least 0.3 Å worse resolution in about 5% of complexes acceptable for the coverage gained?
2. **Should there be a limit on small gains?** For example, should losing 1 Å or more require a minimum coverage gain?
3. **Should the 10% rule also require a minimum absolute gain in coverage?**
4. **Should a current NMR structure be kept when S cannot be calculated?**
5. **Is geometry comparable enough between X-ray and cryo-EM** to influence a change of method?
6. **Is the coverage-first rule enough?** It is simpler and changes fewer representatives, but leaves more incomplete ones.
7. **Who will review the 31 cases**, and with what criteria?
