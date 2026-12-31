# Cross-method representative selection: BGSU CQS2 and a mixed-method benchmark

Phase 2, Task 3. Exploratory: nothing here changes production, and no formula is recommended for production.

## 1. Executive summary

**CQS2 offers a practical principle, not a formula we can copy.** BGSU keeps resolution in ångströms for both methods, adds method-specific fit penalties, and adds a constant for cryo-EM. We reproduced all 10,997 published scores that we checked. The coefficients are set for RNA, and the reason for the constant is not documented.

**Applying that principle removes most of the bias in our grouped score.** At 2.5–3.0 Å, a cryo-EM entry beats an X-ray entry in this share of comparisons, ignoring coverage:

| Grouped score (Task 2) | Phase 1 `Q2` | Additive penalty (new) | Shared-resolution score (new) | MolProbity score alone |
|---:|---:|---:|---:|---:|
| 97% | 82% | 69% | 73% | 75% |

**On 135 new mixed-method complexes:**

| | Coverage-first | `Q2` | Grouped | Additive **P** | Shared-resolution **M** |
|---|---:|---:|---:|---:|---:|
| X-ray replaced by cryo-EM | 17 | 51 | 75 | 41 | 47 |
| Coverage up by ≥5 points | 24 | 32 | 33 | 19 | 31 |
| Coverage down by ≥5 points | 0 | 8 | 12 | 8 | 5 |
| Resolution worse by ≥0.5 Å | 15 | 26 | 43 | 15 | 22 |
| Method switched with no listed benefit | 1 | 13 | 28 | 16 | 11 |

- **The grouped score should not be used across methods.** Its bias persists in the new complexes.
- **`M = C_min × H(geometry, fit for its resolution, resolution)` is the best candidate to discuss.** It keeps the coverage gains and is clearly better than the grouped score. Its advantage over `Q2` is small and could be chance.
- **The additive penalty P protects resolution but gives coverage too little weight.** It keeps a crystal structure with 18% minimum coverage over a 2.9 Å cryo-EM structure with 94%.
- **Missing data is the most urgent problem.** X-ray entries without fit data get no score, so a 9 Å cryo-EM model can replace a 3.1 Å crystal structure.
- **Neither new score is ready.** Both need a rule for missing data and expert review of the cases.

## 2. BGSU CQS and CQS2

Sources, read on 30 December 2026: the [representative-set page](https://rna.bgsu.edu/rna3dhub/nrlist) (current release 4.72), the [API page](https://www.bgsu.edu/research/rna/APIs), and the public pipeline [RNA-3D-Hub-core](https://github.com/BGSU-RNA/RNA-3D-Hub-core) at commit `041fc50` (5 August 2026).

### Formulas

Lower is better. Both formulas in the brief match the web page and the code (`pymotifs/constants.py`, `pymotifs/nr/representatives/using_quality.py`).

| Term | CQS (2017) | CQS2, X-ray | CQS2, cryo-EM |
|---|---:|---:|---:|
| Resolution (Å) | 1 | 1 | 1 |
| Percent clash | 0.6 | 1 | 1 |
| Fraction unobserved | 4 | 2.9 | 2.9 |
| R-free | 18 | 21 | – |
| Mean RSR | 8 | 6.4 | – |
| 1 − mean RSCC | 8 | 7 | – |
| 1 − mean Q-score | – | – | 7.5 |
| 1 − mean residue inclusion | – | – | 5 |
| Constant | – | – | 2.8 |

The original CQS had no cryo-EM terms. It gave cryo-EM entries worst-case X-ray values, so they ranked below nearly all X-ray entries.

### Answers to the review questions

| Question | Finding | Basis |
|---|---|---|
| Why these coefficients? | "Making each quality indicator contribute equally to the standard deviation of the composite quality score", set in August 2017 and August 2025. The data set and calculation are not given. | Code comment |
| How are the methods aligned? | The Q-score and inclusion coefficients are "set so that CQS2 scores for EM and X-ray are on similar scales". | Web page |
| Why the constant 2.8? | Not explained. It fits our measurement: without resolution, the median penalty is 7.26 for X-ray and 7.23 for cryo-EM (3 Å table). | Our inference |
| Why both resolution and Q-score? | Not explained. Resolution describes the map and Q-score how well atoms are resolved in it. The two correlate strongly (−0.93 in our earlier data), so resolution partly counts twice. R-free and RSCC have a milder form of the same issue. | Our inference |
| Residue inclusion | Per-nucleotide value from the wwPDB validation report, averaged over the IFE. | API page, code |
| Fraction unobserved | 1 − observed nucleotides ÷ the **largest observed count in the equivalence class**. | Code |
| Level of measurement | Clash, RSR, RSCC, Q-score and inclusion: nucleotides of the IFE. Resolution and R-free: whole entry. | Code |
| Percent clash | 100 × clashes between non-hydrogen atoms within the IFE ÷ its C, N, O and P atoms. It is not clashscore. | Code |
| Missing values | Worst-case placeholders: resolution 100, R-free 1, RSR 40, RSCC −1. | Code |
| Public and reproducible? | The code and all inputs are public. Running the pipeline needs BGSU's database, but the score can be recalculated from the release table. | Checked |
| Peer-reviewed description? | We found none for CQS2 in a brief search. | Not exhaustive |

### Reproduction

From release 4.72 (3.0 Å table), CQS and CQS2 match for all 10,997 rows tested. The download was cut off by a time limit, so this is the first part of the table, not all of it.

**The published CQS2 value is not always the value used for ranking.** For cryo-EM entries without a Q-score or inclusion value, the table counts them as zero, but the pipeline adds 150 and 141. For example, `7ZJW` shows 15.6 but ranks below `3HL2` at 28.6. The pipeline version explains the order in all 1,196 classes with several members; the table value explains 1,176.

### Are the mixed rankings reasonable?

| Class | What CQS2 does |
|---|---|
| *E. coli* small subunit rRNA (242 cryo-EM, 36 X-ray) | Cryo-EM `8B0X` at 1.55 Å is first. The best X-ray entry is 77th. |
| Selenocysteine tRNA | X-ray `8G9Z` at 2.07 Å is first; the 2.80 Å cryo-EM entry is last. |
| `27PM` against `5X2G` | A complete cryo-EM structure at 2.61 Å (8.66) narrowly beats X-ray at 2.40 Å with 80% observed (8.71). |
| `4WRT` against `7R0E` | X-ray at 2.70 Å with **57% observed** (9.74) narrowly beats complete cryo-EM at 2.51 Å (9.85). |

In 44 mixed classes the methods are interleaved. The rankings look plausible, but we found no expert validation. The last example shows that completeness carries limited weight.

**The class reference matters.** In the *E. coli* large subunit class, the first-ranked structure counts as only 62% observed, because another member has far more nucleotides. BGSU describes this problem for joined or "stapled" ribosomes. `C_min` avoids it, since each chain is compared with its own UniProt length.

## 3. Comparison of three approaches

| | BGSU CQS2 | PDBe `ranking_score_8` | Grouped score (Task 2) |
|---|---|---|---|
| Form | Sum of penalties | (geometry + data/5 − 30 × resolution) × coverage × observed ratio | Coverage × harmonic mean |
| Resolution | Ångströms, same weight for both methods | Ångströms, same weight | Percentile, X-ray only |
| Cryo-EM evidence | Q-score, inclusion, constant | None | Q-score percentile |
| Can become negative? | No practical effect | Yes, which reverses the coverage effect | No |
| Poor coverage | Fixed maximum cost (2.9) | Multiplies | Multiplies |
| Depends on other candidates? | Yes, through the longest member | No | No, but percentiles change as the archive grows |
| Main weakness here | RNA-specific; low weight for completeness | Sign reversal | Strong cryo-EM bias |

## 4. Lessons for protein complexes

**Use:**
1. **One resolution scale for both methods.** This matters most, and the grouped score lacked it.
2. **Fit measured on the relevant chains.** Validation files give RSR, RSCC, Q-score and inclusion per residue, so bound macromolecules can be ignored.
3. **Different fit inputs for each method, aligned on purpose** and calibrated on data outside the benchmark.
4. **An explicit rule for missing data.**

**Do not use:**
1. **The RNA coefficients.** Equal-spread weights for protein entries differ a lot, for example 27 against 6.4 for RSR.
2. **Completeness relative to the best candidate.** `C_min` does not change when an assembly is added.
3. **Percent clash alone.** The MolProbity score is an established measure for proteins and covers clashes, rotamers and the backbone.

**The alignment is an assumption.** Both CQS2 and our new scores treat typical X-ray and cryo-EM structures at the same resolution as equally well supported. The data cannot prove that. It is a policy choice.

## 5. Benchmark

- **Population:** 1,243 eligible complexes have candidates from both methods. All earlier scope rules apply, with no coverage threshold.
- **Eligible for sampling:** 878, after removing monomers, complexes with more than 40 candidates, those without a resolution for both methods, and all 60 earlier benchmark complexes.
- **Sample:** 135 complexes, five drawn at random from each of 27 cells. The cells combine coverage spread, the resolution difference between methods, and candidate count.
- **Exploratory set:** the 12 mixed complexes used earlier, always reported separately.
- **Size:** 1,482 candidates from 1,350 entries (763 cryo-EM, 578 X-ray, 9 other).
- **Calibration sample:** 500 X-ray and 500 cryo-EM entries at 4 Å or better. They share no entry or complex with the benchmark.

The sample over-represents difficult cases. Weighted back to the 878 complexes, `M` changes 68% of representatives, `Q2` 70%, the grouped score 82%, `P` 58% and coverage-first 16%.

## 6. Scoring formulations

The rules and thresholds were written to `config/benchmark.yaml` before any selection was calculated, and were not changed afterwards. The sensitivity version of `M` for missing data was added after seeing the cases. Version: `phase2-cm-v1`.

### P: additive penalty (lower is better)

```
P = resolution + 1.22 × MolProbity + 2.06 × (1 − C_min) + fit
fit, X-ray    = 16.5 × R-free + 27.2 × RSR + 17.9 × (1 − RSCC)
fit, cryo-EM  = 6.03 × (1 − Q-score) + 5.21 × (1 − residue inclusion) + 4.41
```

Each weight follows BGSU's stated rule: the term varies as much as resolution does. The constant 4.41 makes the typical fit penalty equal for both methods at 2.5–3.5 Å. RSR, RSCC, Q-score and inclusion are averages over the core chains.

### M: shared-resolution score (higher is better)

```
M = C_min × H(G, V, R)
```

- **G:** PDBe `geometry_quality` / 100.
- **V:** fit **compared with structures of similar resolution**. X-ray: H(R-free, RSRZ) relative percentiles. Cryo-EM: relative Q-score percentile.
- **R:** resolution percentile in the whole archive, the same reference for both methods.

`M` has no fitted coefficients. Because V is relative to resolution, resolution is counted once.

## 7. Results

![Outcomes](figures/cross_method_overview.png)

A **benefit** means at least one of: coverage up by 5 points, resolution better by 0.5 Å, or MolProbity score better by 0.5. A switch without one is not necessarily wrong, but nothing measured here supports it.

| 135 new complexes | Current | Coverage-first | `Q2` | Grouped | P | M |
|---|---:|---:|---:|---:|---:|---:|
| Representative changed | – | 30 | 92 | 108 | 78 | 89 |
| Selects cryo-EM | 47 | 54 | 95 | 120 | 80 | 89 |
| Cryo-EM replaced by X-ray | – | 10 | 3 | 2 | 8 | 5 |
| MolProbity better by ≥0.5 | – | 12 | 37 | 41 | 37 | 37 |
| MolProbity worse by ≥0.5 | – | 6 | 6 | 14 | 4 | 9 |
| Changed with no listed benefit | – | 1 | 35 | 47 | 35 | 32 |
| Lower coverage and no quality gain | – | 0 | 5 | 6 | 3 | 1 |
| Mean `C_min` | 0.58 | 0.66 | 0.67 | 0.67 | 0.63 | 0.67 |

**How certain are the differences?** Compared complex by complex, with bootstrap 95% intervals:

- **Grouped against M:** 28 more X-ray to cryo-EM switches (19 to 38) and 17 more unsupported switches (9 to 26). This is a clear difference.
- **`Q2` against M:** 4 more switches (−3 to 11) and 2 more unsupported ones (−3 to 8). **Not distinguishable.**
- **P against M:** 6 fewer switches and 5 more unsupported ones. Both intervals include zero, the second only just (0 to 11).

`M` and `Q2` choose the same assembly in 100 of 135 complexes.

**Changes without a listed benefit are common** for every score, about a third of all changes. Many are swaps between similar structures. A minimum improvement before replacing a representative would avoid them; we did not test one.

### Within one method

Compared with the existing rule applied to one method's candidates:

| | `Q2` | Grouped | P | M |
|---|---:|---:|---:|---:|
| **X-ray (98 complexes):** changed | 42 | 39 | 32 | 38 |
| coverage up / resolution worse | 6 / 8 | 6 / 6 | 2 / 5 | 6 / 9 |
| **Cryo-EM (95 complexes):** changed | 29 | 48 | 29 | 27 |
| coverage up / resolution worse | 7 / 1 | 9 / 9 | 5 / 2 | 8 / 2 |

For cryo-EM, `M` and `Q2` avoid the grouped score's resolution losses. For X-ray, no score stands out.

### Do the results hold outside the development examples?

Yes, in direction. In the 12 exploratory complexes, X-ray was replaced by cryo-EM in 6 with the grouped score and in 2 with both P and M. The new complexes show the same order: 75, 41 and 47. P and M were designed after seeing those 12, so only the new set is a fair test.

## 8. Bias and calibration

![Preference at equal resolution](figures/cross_method_same_resolution.png)

*Share of X-ray and cryo-EM pairs in the calibration sample where the cryo-EM entry scores higher.*

**The remaining preference for cryo-EM comes mainly from geometry.** At 2.5–3.5 Å:

| Part | Cryo-EM preferred |
|---|---:|
| P, fit only | 50% (set by calibration) |
| P, MolProbity score | 75% |
| M, fit only | 60% |
| M, geometry | 80% |

- **Geometry:** cryo-EM entries have better geometry scores at the same resolution. This may be real, or may reflect newer software and tighter restraints. We cannot tell which, so it should not be read as proof of better structures.
- **Fit in M:** the 60% probably arises because X-ray combines two percentiles with a harmonic mean, which pulls the result down.

In 55 benchmark complexes with a closely matched pair (within 0.3 Å and 5 points of coverage), cryo-EM is preferred in 96% with the grouped score, 91% with `Q2`, 82% with M and 76% with P. MolProbity alone gives 75%.

**When X-ray has clearly better resolution** (by ≥0.5 Å, 45 complexes), cryo-EM is still selected in 33 with the grouped score, 18 with `Q2`, 15 with M and 9 with P. Current representatives: 2.

**The constant in P is uncertain, but the choices are fairly stable.** Its bootstrap interval is 3.4 to 5.3. Moving it by 1 Å in either direction changes 9 or 10 of 135 selections. Leaving it out raises X-ray to cryo-EM switches from 41 to 75, so it is essential.

**Doubling the coverage weight in P changes little:** complexes gaining at least 5 points of coverage rise from 19 to 21, against 31 for M. We did not try further weights.

### Missing data

| | P | M |
|---|---:|---:|
| Complexes with an unscored candidate | 55 | 40 |
| Current representative has no score | 20 | 16 |
| X-ray to cryo-EM switches where the current X-ray entry has no score | 15 of 41 | 13 of 47 |
| Selections that change if missing fit gets a typical value | 6 | 6 |

- **X-ray:** 95 of 578 entries lack R-free, and 46 of those also lack RSR and RSCC. Older entries often have no deposited data.
- **Cryo-EM:** 42 of 763 entries have no MolProbity score, mostly because clashscore was not calculated. This affects P only.
- With typical values filled in, `M` makes 41 switches instead of 47, and unsupported ones fall from 11 to 8.

Typical values are generous to entries with no evidence. BGSU's large fixed penalty has the opposite problem and would keep the failures below. A moderate penalty between the two needs a decision.

## 9. Case studies

**These examples reveal selections. Complete the blinded review before reading on.**

27 cases are in `results/cross_method_cases_blinded.csv`: 22 new and 5 from earlier phases. Assembly IDs are shown so that structures can be opened. Which approach chose each candidate is only in `cross_method_cases_key.csv`. No expert judgements have been entered. The comments below describe the numbers only.

| Complex | Options | What it shows |
|---|---|---|
| PDB-CPX-183009 | X-ray 2.10 Å, 64% / EM 3.10 Å, 58% | The clearest Task 2 failure. P and M keep the X-ray structure. |
| PDB-CPX-132518 | X-ray 2.4 Å / EM 3.0 Å, equal coverage | Only the grouped score switches to cryo-EM. |
| PDB-CPX-113731 | X-ray 3.1 Å, 83% / EM 2.8 Å, 86% | All scores choose cryo-EM, with better geometry too. |
| PDB-CPX-130154 | X-ray 2.0 Å, **18%** / EM 2.9 Å, **94%** | M chooses cryo-EM. P keeps the fragment. |
| PDB-CPX-153346 | X-ray 1.8 Å, 5% / EM 3.98 Å, 54% | M and P disagree. A policy question. |
| PDB-CPX-140099 | X-ray 1.45 Å, 0.1% / EM 2.49 Å, 0.2% | Multiplying by near-zero coverage lets a trivial gain outweigh 1 Å. |
| PDB-CPX-111695 | X-ray 3.1 Å / EM **9.0 Å**, equal coverage | X-ray has no fit data, so P, M and the grouped score choose the 9 Å model. |
| PDB-CPX-136316 | X-ray 2.4 Å, **64%** / EM 3.2 Å, **3%** | The same missing-data failure, with a large coverage loss. |

In the last two, `Q2` keeps the X-ray structure, because it uses whatever measures are available.

## 10. Limitations and open questions

- **There is no ground truth.** The results show how scores behave, not which representative is right.
- **"No listed benefit" partly favours scores built on the same measures.** MolProbity is an input to P, and resolution to both P and M.
- **Equal resolution means equal support** is assumed in P and M. X-ray and cryo-EM resolution are also defined differently.
- **The offset rests on 112 X-ray entries** at 2.5–3.5 Å. X-ray entries are scarce at low resolution and cryo-EM entries at high resolution.
- **Mixed levels of measurement.** Fit in P is for core chains. Geometry, R-free, resolution and all parts of M describe the whole entry.
- **Percentiles will drift** as the archive grows, so M needs dated references. P needs dated weights.
- **Very low coverage:** in 7 of the 147 complexes, no candidate reaches 5% minimum coverage. Ratios are not meaningful there.
- **NMR** entries cannot be scored.

## 11. For the next discussion

**Suggested position:** stop using the grouped score across methods, and take `M` forward as the leading candidate with `Q2` as the baseline to beat. `Q2` is simpler and performs almost as well, so `M` must earn its place in the expert review. The main reason to prefer `M` is that it uses Q-score and handles both methods explicitly.

**Decisions needed:**
1. Do we accept that X-ray and cryo-EM structures at the same resolution are equally well supported, on average?
2. What should happen to entries without fit data: a typical value, a moderate penalty, or exclusion?
3. How much resolution may be given up for coverage? PDB-CPX-130154 and PDB-CPX-153346 are good test cases.
4. Should a representative change only when the improvement passes a minimum size?
5. Should very low coverage be treated separately, since ratios fail there?

**Proposed order:** expert review of the 27 cases, then the missing-data rule, then a decision between `M` and `Q2`. No new formulas before that.

## Reproducing this

```bash
python scripts/run_cross_method_benchmark.py   # offline, about 15 seconds
pytest
```

Quality values, source addresses, retrieval times and checksums are in `data/cross_method/quality_metrics.csv`. One entry (`21gj`) had no validation file. `src/representative_selection/cqs2.py` is a test-only copy of the BGSU formulas. `scripts/prepare_cross_method.py` and `scripts/fetch_cross_method.py` rebuild the inputs.
