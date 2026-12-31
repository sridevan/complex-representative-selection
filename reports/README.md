# Reports

## Current

| Report | Role |
|---|---|
| **[phase3_large_scale_benchmark.md](phase3_large_scale_benchmark.md)** | the reference for all Phase 3 numbers |
| **[phase3_summary.md](phase3_summary.md)** | one-page summary, with the decisions needed |
| [repository_consolidation.md](repository_consolidation.md) | state of this repository and what is needed before publication |

## Support for the current method

| Report | What still applies |
|---|---|
| [phase2_raw_metrics_scoring.md](phase2_raw_metrics_scoring.md) | origin and calibration of the score S (`phase2-raw-v1`) |
| [phase2_final_scoring_safeguards.md](phase2_final_scoring_safeguards.md) | safeguard, missing-data rule and 10% rule. It describes policy v1 |
| [phase2_task7_final_reconciliation.md](phase2_task7_final_reconciliation.md) | policy v2 and the first use of stored `ranking_score_8` |

## Historical

Their data and observations remain valid, but **the scores they recommend are superseded**.

| Report | Score | Replaced because |
|---|---|---|
| [phase1_findings.md](phase1_findings.md) | Q1 × C, Q2 × C | both use only geometry for cryo-EM, and Q1 was not recommended. The choice of the lowest chain coverage still applies |
| [phase2_common_quality_score.md](phase2_common_quality_score.md) | C × H(G, E) | favours cryo-EM in complexes with both methods |
| [phase2_cross_method_benchmark.md](phase2_cross_method_benchmark.md) | M and additive P | missing data limited both |
| [phase2_final_computational_assessment.md](phase2_final_computational_assessment.md) | simplified M | needs percentile reference data; S uses reported values |

**Not in this repository:** the planning notes of Phase 0 and a review of PDBe's ranking code, because they describe internal software. Sections about internal software were also shortened in three Phase 2 reports. No result was changed.

## Open scientific decisions

1. Is the balance between coverage and resolution acceptable?
2. Should large resolution losses need a minimum coverage gain?
3. Should the 10% rule also need a minimum absolute coverage gain?
4. Should a current NMR structure be kept when it cannot be scored?
5. Is geometry comparable enough between X-ray and cryo-EM?
6. Would the simpler coverage-first rule be enough?
7. Who reviews the 31 selected cases, and with what criteria?

Details are in section 17 of the Phase 3 report.
