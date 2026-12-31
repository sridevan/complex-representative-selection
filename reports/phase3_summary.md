# Choosing representatives for PDBe-KB Complexes: summary

**Request:** please review the proposed method and the decisions at the end. Nothing in production has changed, and no structure has been manually assessed yet.

## The problem

Today's rule uses experimental method and resolution, but not coverage. A high-resolution fragment can therefore represent a complex that also has a nearly complete structure. This affects about 1,080 of 42,550 eligible complexes (2.5%): their representative covers less than half of a core protein, although a structure covering at least half exists.

## The proposed method

```
S = lowest core-chain coverage / E
E = resolution + 3 × (1 − geometry quality/100) + fit
fit = 17 × R-free (X-ray)   or   6 × (1 − Q-score) + 1.5 (cryo-EM)
```

The highest S wins, with three rules:

1. **Safeguard:** nothing worse than 6 Å if a scored structure at 4 Å or better exists.
2. **Missing data:** the coverage-first rule decides if a structure without a score could win.
3. **Replacement:** the current representative stays unless the new one scores at least 10% better.

## The test

We used a random 15% sample: 6,383 complexes (2,552 monomers, 2,618 homomers, 1,213 heteromers). The formula was fixed beforehand, and 5,716 of the complexes had not been used to develop or test it. All methods could be compared directly on 5,962.

| | Today | Coverage-first | Score 8 | **Proposed** |
|---|---:|---:|---:|---:|
| **Below 50% coverage, better available** | | | | |
| Monomers (2,267) | 75 | 55 | 76 | **15** |
| Homomers (2,534) | 65 | 44 | 62 | **16** |
| Heteromers (1,161) | 28 | 18 | 29 | **3** |
| **All 5,962, compared with today** | | | | |
| Coverage up / down by ≥ 5 points | – | 132 / 0 | 105 / 156 | **307 / 4** |
| Resolution worse by ≥ 0.3 Å | – | 118 | 415 | **299** |
| Representative changed | – | 233 | 2,520 | **846** |

- **Monomers:** we used the stored `ranking_score_8` directly. It improves geometry more than the proposed method, but not coverage. Its values are often negative, and then more coverage lowers the score.
- **Homomers and heteromers:** we averaged score 8 over the core chains, as an experiment. The same problem appears.
- **A caution:** score 8 was designed to rank chains for a UniProt accession, not assemblies of a complex.

## Strengths and limitations

**Strengths:** far fewer incomplete representatives in all three types, a similar pattern in complexes not used before, and stable choices when quality values change slightly.

**Limitations:**

- **Resolution:** it is at least 1 Å worse in about 1% of complexes, occasionally for a small coverage gain.
- **Very low coverage:** some changes bring no real benefit, mainly in heteromers.
- **Cryo-EM:** it is preferred in 71% of otherwise similar pairs, mostly because of better geometry values.
- **NMR structures** have no score.
- **Coverage is part of the formula**, so better coverage was expected. Only expert review can tell whether the balance is right.

## Decisions needed

1. Is this balance between coverage and resolution acceptable?
2. Should small coverage gains be ignored, especially if resolution gets much worse?
3. Should a current NMR structure be kept if it cannot be scored?
4. Can geometry be compared between X-ray and cryo-EM?
5. Would the simpler coverage-first rule be enough?
6. Who will review the 31 selected cases?

Full report: [phase3_large_scale_benchmark.md](phase3_large_scale_benchmark.md)
