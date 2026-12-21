# ADR 0003 — Left-censored imputation in-fold; repeated CV and permutation tests

Status: accepted (2026-12-21)

## Context
DIA-MS missing values are mostly below the detection limit (MNAR). Median
imputation places them mid-distribution. The previous feature filter used
all samples' detection pattern, and a single 5-fold split gave one AUROC.

## Decision
- Half-minimum imputation (training-fold minimum minus 1 log2 unit) and the
  >= 50% detection filter are fitted inside each training fold.
- Panel models add per-protein detection indicators.
- Differential abundance adds Fisher's exact test on detection.
- Every model reports AUROC over 10 repeated fold partitions; proteome
  models also get a label-permutation test of the whole pipeline.

## Consequences
Results differ from the first version (the isolated-TBI neat proteome AUROC
moves from 0.845 with median imputation to about 0.95), which is expected:
non-detection carries group information. The permutation null shows the
pipeline itself does not leak.
