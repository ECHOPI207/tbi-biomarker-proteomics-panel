# Model card — TBI biomarker panel (GFAP + S100B + UCHL1)

**Research only — not for clinical diagnosis, triage, or any patient-facing
use.**

## PXD079127 plasma models

**Task.** Separate TBI from polytrauma-without-TBI in severely injured adults
(ISS ≥ 16). Primary contrast: polytrauma with TBI (n = 29) vs polytrauma
without TBI (n = 30), where both groups carry extracranial injury. Secondary:
any TBI (n = 52 neat / 53 EV) vs polytrauma-no-TBI. The isolated-TBI contrast
(n = 23 / 24 vs 30) is reported but confounded by design (absence vs
presence of extracranial injury). Healthy volunteers are excluded from every
model: they were prepared on a separate plate.

**Models.** (a) panel logistic regression with detection indicators;
(b) depth only and depth + run order (technical baselines); (c) full-proteome
elastic-net (C = 0.1, l1_ratio = 0.5, fixed); (d) the same after
residualising every protein on depth and run order inside each training
fold; (e) majority-class baseline. In-fold detection filter (≥ 50%),
half-minimum imputation and scaling. Stratified 5-fold patient-level CV;
bootstrap CI; 10 repeated CV partitions; label-permutation test (100
permutations) for (c) and (d).

**Panel status.** GFAP and UCHL1: zero identifications in both fractions —
untestable. S100B: EV fraction only, quantified from one peptide (AMVALIDVFHQYSGR);
single-protein model with a detection indicator; any-TBI AUROC 0.504 (0.364–0.642), TBI_PT vs PT 0.629
(0.476–0.767).

**Performance** (out-of-fold AUROC, 95% CI, permutation p):

| Fraction / contrast | Technical baseline (depth + run order) | Full proteome | Proteome beyond depth + run order |
|---|---|---|---|
| Neat, TBI_PT vs PT | 0.838 | 0.771 (0.644–0.879), p 0.01 | 0.706 (0.564–0.835), p 0.03 |
| Neat, any TBI vs PT | 0.786 | 0.770 (0.658–0.878), p 0.01 | 0.618 (0.488–0.738), p 0.14 |
| Neat, isolated TBI vs PT | 0.893 | 0.951 (0.894–0.991), p 0.01 | 0.762 (0.612–0.893), p 0.02 |
| EV, TBI_PT vs PT | 0.818 | 0.633 (0.487–0.773), p 0.09 | 0.660 (0.515–0.793), p 0.07 |
| EV, any TBI vs PT | 0.698 | 0.753 (0.633–0.870), p 0.01 | 0.764 (0.657–0.864), p 0.01 |
| EV, isolated TBI vs PT | 0.756 | 0.962 (0.913–0.995), p 0.01 | 0.847 (0.731–0.947), p 0.01 |

Interpretation: where a technical baseline matches or beats the proteome
model, the model is not evidence of brain-injury biology. In the matched
contrast no proteome model clearly beats the baselines. The isolated-TBI
models mostly detect the absence of extracranial tissue damage.

**Changes from v0.1.** Median imputation and a whole-sample detection
filter were replaced by in-fold half-minimum imputation and filtering; the
isolated-TBI neat proteome AUROC moved from 0.845 to 0.951 and the EV S100B
any-TBI AUROC from 0.608 to 0.504. The v0.1 note that the S100B model
"uses the missingness pattern" was wrong: its univariate AUROC of 0.379 is
the same information as 0.621 with the direction reversed (S100B lower in
TBI).

## PXD035289 CSF analysis

**Task.** Kinetics of GFAP, S100B and UCHL1 in ventricular CSF after severe
TBI (21 patient IDs, 80 samples, days 0–10) vs 11 neurosurgical controls.

**Methods.** Pooled-reference ratio normalisation; day 0 vs control within
TMT Sets 1–3 with set as covariate; decay-to-control model
A·exp(−k·day) per protein with patient-cluster bootstrap; day-0 logistic
classifier within Sets 1–3 (20 repeated 5-fold CV).

**Results.** Day-0 AUROC: UCHL1 0.989, panel 0.965, GFAP 0.963, S100B 0.954.
Half-life: S100B 3.7 days, GFAP 2.9, UCHL1 1.8; GFAP slower than UCHL1
(Δk −0.144, CI −0.326 to −0.001), not different from S100B.

**Limits.** Control CSF comes from a different source than drain CSF;
controls sit only in Sets 1–3; small n; ratio compression in TMT
understates fold changes. See `LIMITATIONS.md`.

## Intended use

Quantifying, with uncertainty and against technical baselines, how well the
three thesis biomarkers and the measurable proteome separate TBI in public
human proteomics cohorts, and testing the thesis persistence prediction in
CSF.
