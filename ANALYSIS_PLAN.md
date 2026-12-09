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
### 2026-12-08 -- E5 added (exploratory), AFTER seeing the primary results
Why: in RA, S1 (293/296 hyper probes concordant) and S2 (rho +0.80) were far stronger
than P1 (p = 0.090). Blood cell composition is a candidate explanation (Li et al. 2014,
Br J Cancer). This entry was written after P1/P2 were known, so E5 is exploratory:
no alpha, and it does not change how P1 and P2 are reported.

Reference: GSE35069 (Reinius et al. 2012), sorted leukocyte populations, 450K.
Grouping (PROVISIONAL until the sample labels are inspected after download):
  myeloid = granulocytes + CD14+ monocytes
  lymphoid = CD4+ T, CD8+ T, CD56+ NK, CD19+ B
Per probe: D = mean over myeloid cell types of the cell-type mean beta
            minus mean over lymphoid cell types of the cell-type mean beta.
E5a: among the 296 mask-passing lupus-hyper probes, the fraction with D > 0, next to the
     same fraction among all probes in the unmasked universe.
E5b: Spearman correlation between the RA effect (cases minus controls, GSE42861) and D
     over the 402 signature probes. Predicted sign if composition drives it: positive
     (cancer and inflammatory disease are reported to raise myeloid and lower lymphoid).
E5c: Spearman correlation between the lupus delta beta (Project 8) and D over the same
     402 probes.
Baseline for E5b and E5c: the same statistics over 1,000 random sets of 402 unmasked
probes (seed 42).
Declared readings: if E5b is large and positive and well above the random-set baseline,
composition is a sufficient explanation for the broad RA concordance (not proof it is
the cause). If E5c is also large, part of the Project 8 hyper arm may be composition,
which Project 8 flagged as untested. E5 does not replace the EpiDISH-adjusted S4 tests.

### 2026-12-08 (later) -- E5 grouping finalized after inspecting GSE35069 labels
GSE35069 has 60 samples, 6 donors each of: Whole blood, PBMC, Granulocytes, CD4+ T cells,
CD8+ T cells, CD14+ Monocytes, CD19+ B cells, CD56+ NK cells, Neutrophils, Eosinophils.
All donors are male. Whole blood and PBMC are mixtures and are excluded.
Primary E5 grouping (as written above): myeloid = Granulocytes + CD14+ Monocytes;
lymphoid = CD4+ T, CD8+ T, CD56+ NK, CD19+ B.
Sensitivity grouping (added now, labelled sensitivity): myeloid = Neutrophils + Eosinophils
+ CD14+ Monocytes. The Granulocytes fraction is a mixture of neutrophils and eosinophils, so
it is not combined with them.
NaN handling: per-cell-type means use nanmean over the 6 donors; probes with NaN in D,
in the RA effect or in the lupus effect are excluded and counted.
Baseline sets: 1,000 random sets drawn (seed 42) from probes that are non-NaN in every
quantity used; set size equals the number of signature probes actually used.
Lupus effect for baseline sets is recomputed from GSE82218 as mean(SLE + SLE+LN) minus
mean(NC). The signature's own lupus delta beta comes from Project 8's file; the agreement
between the two is printed.

### 2026-12-08 (later still) -- E5d added (exploratory), AFTER seeing E5 results
Why: E5 showed the RA effect and the lupus HYPER arm track the myeloid-lymphoid axis. E5 did
not test the lupus HYPO arm (the 106 mask-passing probes the primary tests use). E5d is
exploratory: no alpha, and it does not change how P1 and P2 are reported.
Direction: D = myeloid minus lymphoid (as in E5). For a hypo probe, D < 0 means higher
methylation in lymphoid than myeloid reference cells; if lupus samples carry relatively more
myeloid cells, such a probe reads as lower methylation in bulk. D < 0 is therefore the
composition-aligned direction for the hypo arm.
E5d-a: fraction of the 106 hypo probes with D < 0, versus 1,000 random sets of 106 probes
       drawn (seed 42) from valid unmasked probes.
E5d-b: the same fraction at locus level. Loci = hypo probes merged when on the same chromosome
       with a gap <= 2,000 bp between consecutive probes (hg38 CpG_beg from the Project 8
       manifest); locus D = mean D of its probes; baseline = random sets of n_loci single
       probes (approximate: random probes are treated as independent loci). The locus count
       at a 10 kb gap is reported descriptively.
E5d-c: Spearman(RA effect, D) over the 106 hypo probes versus random sets of 106.
Both groupings are reported (plan wording and the sensitivity grouping from E5).
Declared readings: E5d-a/b above the baseline 97.5th percentile = hypo arm aligned with the
composition direction (part of the signature, and of the primary-test result, could be
composition). Inside the baseline = no detectable alignment with the myeloid-lymphoid axis,
consistent with (not proof of) interferon specificity. Below the 2.5th percentile = aligned
in the opposite direction. E5d-c above the baseline = RA effect at hypo probes tracks
composition. E5d does not replace the EpiDISH-adjusted S4 tests.
