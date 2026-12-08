# Project 9 -- Analysis Plan (written before any case-control effect size was computed)

Written: 2026-12-07. Status when written: all three cohorts parsed and aligned,
probe mask built. NO cohort comparison (case minus control) has been run.
Any change after this point goes in the "Deviations" section at the bottom, dated.

## Question
Project 8 found a large interferon-gene hypomethylation signature in lupus blood.
Is that signature shared with another autoimmune disease (RA) or with breast cancer
in blood, and if so, does it survive adjustment for blood cell composition?

## Cohorts
| Cohort | Role | Disease | Tissue | n (case / control) | Array |
|---|---|---|---|---|---|
| GSE82218 | discovery (defines signature) | SLE | PBMC | 30 / 25 | 450K |
| GSE42861 | test | RA (ACPA+) | blood leukocytes (PBL) | 354 / 335 | 450K |
| GSE148663 | test | sporadic breast cancer | blood leukocytes | 22 / 10 | 450K |

GSE82218 selected the signature using all its samples, so it is NOT used for any
primary or secondary test of the signature.

## Probe handling
- Shared probes: 485,512 (the 65 rs control probes in GSE42861/GSE82218 are dropped).
- Mask: Zhou et al. 2017 MASK_general (hg38 HM450 manifest, 2018 release).
  Masked: 64,144 (13.2%). Unmasked probe universe: 421,368.
- Signature: Project 8 stable probes passing the mask.
  Hypomethylated in SLE: 106 of 116. Hypermethylated in SLE: 296 of 344.

## Primary tests (two, declared in advance)
Effect size per probe within a cohort: mean beta(cases) minus mean beta(controls).
Statistic: fraction of the 106 signature-hypo probes with effect < 0 (lower in cases).
Test: one-sided (concordant = larger fraction) against a null from permuting
case/control labels within the cohort, 10,000 draws, seed 42.
p = (1 + number of null values >= observed) / (10,000 + 1).
Permuting labels keeps the correlation among probes intact, so the null is valid
for correlated CpGs (a binomial test is not).
Tests: P1 = RA (GSE42861); P2 = breast cancer (GSE148663).
Significance: alpha = 0.025 each (two primary tests). The primary tests are
UNADJUSTED for cell composition, because they ask what is observed in bulk blood.

## Secondary tests (declared, labelled secondary)
S1. Same statistic for the 296 signature-hyper probes (fraction with effect > 0).
S2. Spearman correlation between effect sizes at all 402 signature probes
    (lupus delta beta vs. test-cohort effect), label-permutation null.
S3. Discordance: lower tail of the P1/P2 permutation null (fraction significantly
    BELOW chance), reported separately and labelled exploratory.
S4. Composition-adjusted versions of P1, P2, S1, S2. Cell fractions estimated with
    EpiDISH (RPC, centDHSbloodDMC reference, which includes granulocytes). Adjusted
    effect = coefficient for case status in a per-probe linear model with the cell
    fractions as covariates. Plus age, sex and smoking in GSE42861 (not available
    in GSE148663). If EpiDISH is not installed, S4 is delayed; P1/P2 do not depend on it.
S5. GSE42861 only: repeat P1 in never + ex smokers, and with age, sex, smoking
    adjustment. Also check whether array chip (parsed from IDAT names) is
    confounded with disease status.
S6. Sensitivity: P1/P2 with the 10 masked hypo probes included (116 probes).

## Exploratory (no inference claimed)
E1. Does the signature survive composition adjustment in GSE82218 itself?
    (Signature selected on the same samples; descriptive only.)
E2. Hallmark interferon-near probes versus the rest of the signature.
E3. STRING module test on genes at concordant probes, only if P1 or P2 is significant.
E4. Power check for GSE148663: add a synthetic shift to the case samples at the
    signature probes and report the smallest shift detected at 80% power.

## What each outcome will mean (declared before results)
| Pattern | Reading |
|---|---|
| P1 and P2 significant, and still concordant after adjustment (S4) | Shared interferon-axis hypomethylation not explained by composition |
| Concordant unadjusted, gone after adjustment | Composition-driven, consistent with Li et al. 2014 (BJC) |
| P1 significant, P2 not | Autoimmune-specific is possible; P2 has low power (n=32), so absence in cancer is NOT concluded |
| Neither significant | The lupus signature does not generalize to these cohorts |
| S3 shows discordance in cancer | Consistent with reported reduced interferon signaling in cancer lymphocytes; exploratory only |

## Known limitations (written in advance)
- GSE42861 and GSE82218 have no real patient IDs; duplicates checked only by
  profile similarity (max residual correlation 0.74 in GSE42861).
- GSE148663 has no age, sex or smoking data, and n = 32.
- Tissue differs: PBMC (GSE82218) versus blood leukocytes with granulocytes (others).
- Normalization differs (GSE148663: ssNoob; others: minfi, details unknown for two).
- Populations differ (Swedish, Uruguayan, US); the SNP mask uses global frequency.
- GSE42861 includes ACPA-positive RA only.
- No correction across the full set of secondary and exploratory tests.

## Reproducibility
Seed 42, 10,000 permutations, scripts numbered in run order, results saved as JSON.

## Deviations
(none yet)
