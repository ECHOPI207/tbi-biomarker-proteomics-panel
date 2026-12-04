# Model card — TBI biomarker panel (GFAP + S100B + UCHL1)

Two datasets, two model families. **Research only — not for clinical
diagnosis, triage, or any patient-facing use.**

## PXD079127 plasma models (trained)

**Task.** Separate TBI from polytrauma-without-TBI in severely injured
adults (ISS ≥ 16): primary contrast any-TBI (isolated + polytrauma-TBI,
n = 52) vs polytrauma-no-TBI (n = 30); secondary isolated-TBI (n = 23) vs
polytrauma-no-TBI. Healthy volunteers are excluded from the classifier —
separating injured patients from healthy people is not the clinical task.

**Models.** (a) GFAP+S100B+UCHL1 panel logistic regression; (b) single
markers; (c) full-proteome elastic-net logistic regression; (d)
majority-class baseline. Median imputation and scaling inside training
folds; patient-level stratified 5-fold CV; AUROC CIs by patient bootstrap;
ECE calibration.

**Panel status by fraction.**
- *Neat plasma:* GFAP, S100B and UCHL1 have **zero identifications** in the
  DIA-NN report. The panel and single-marker models are therefore
  **untestable in neat plasma** — reported as such, not imputed into
  existence. Only the full-proteome model is evaluated there.
- *EV-enriched plasma:* GFAP and UCHL1 again have zero identifications.
  S100B is detected (healthy 0/23; PT 21/30; TBI 10/24; TBI_PT 22/29), so
  the pre-registered adaptation rule reduces the panel to S100B alone,
  labelled `panel_single_usable_S100B` in outputs. S100B is not
  differentially abundant for TBI vs no-TBI (padj 0.48; rank 853/2,884 by
  |log2FC|) — in this cohort it marks severe trauma, not brain injury
  specifically.

**Performance** (out-of-fold; majority-class AUROC 0.500 throughout):

| Fraction / contrast | Model | AUROC (95% CI) | Sens / Spec @0.5 | ECE |
|---|---|---|---|---|
| Neat, any TBI vs PT-no-TBI | Full proteome | 0.690 (0.569–0.800) | 0.81 / 0.43 | 0.082 |
| Neat, isolated TBI vs PT-no-TBI | Full proteome | 0.845 (0.723–0.944) | 0.91 / 0.80 | 0.194 |
| EV, any TBI vs PT-no-TBI | S100B only | 0.608 (0.476–0.743) | 0.98 / 0.10 | 0.077 |
| EV, any TBI vs PT-no-TBI | Full proteome | 0.770 (0.649–0.879) | 0.87 / 0.57 | 0.095 |
| EV, isolated TBI vs PT-no-TBI | S100B only | 0.409 (0.263–0.563) | 0.00 / 0.97 | 0.026 |
| EV, isolated TBI vs PT-no-TBI | Full proteome | 0.972 (0.930–0.999) | 1.00 / 0.83 | 0.175 |

The S100B any-TBI AUROC (0.608) exceeds its univariate AUROC on detected
values (0.379) because the model also uses the missingness pattern after
median imputation — detection itself differs by group. The EV
isolated-TBI proteome AUROC of 0.972 is likely optimistic (n = 54, 2,647
candidate features, ECE 0.175) and needs external validation before any
claim is made from it.

Interpretation: neat-plasma proteomics carries moderate TBI signal inside
polytrauma, stronger when the brain injury is isolated; the discriminative
proteins are dominated by systemic injury/stress biology, not the
brain-specific panel. GFAP+UCHL-1 remain the FDA-cleared blood pair for TBI
assessment in appropriate settings — this cohort tests the harder
polytrauma-discrimination setting, where targeted immunoassays (far more
sensitive than discovery DIA-MS for these analytes) are the relevant
measurement, not untargeted plasma proteomics.

**Limits.** 82 trauma patients (53 in the secondary contrast); single
centre; severe trauma only; no per-patient sex/age deposited, so subgroup
performance is unknown; grouping lists carry 29 TBI_PT samples vs 22 in the
paper abstract (deposited lists used as-is); discovery DIA-MS depth
(984 genes neat) limits low-abundance brain proteins.

## PXD035289 CSF model — Research in Progress (not yet trainable)

Logistic regression on log2 TMT intensities of GFAP, S100B, UCHL1 in CSF,
patient-grouped CV — implemented in `src/analysis.py` but blocked: no
public TMT channel-to-sample map exists for PXD035289, so no labelled
training data can be built without circular label inference. Performance
fields will be filled from `results/analysis_summary.json` if a channel
map becomes available. No CSF performance is claimed today.

## Intended use
Quantifying, honestly and with uncertainty, how well the three thesis
biomarkers and the measurable proteome separate TBI in public human
proteomics cohorts, and benchmarking panel vs single markers vs full
proteome vs trivial baselines.
