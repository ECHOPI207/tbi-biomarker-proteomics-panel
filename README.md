# TBI Biomarker Panel — GFAP · S100B · UCHL1 in Human Proteomics

[![CI](https://github.com/ECHOPI207/tbi-biomarker-proteomics-panel/actions/workflows/ci.yml/badge.svg)](https://github.com/ECHOPI207/tbi-biomarker-proteomics-panel/actions/workflows/ci.yml)

**Question.** How well do the three traumatic-brain-injury biomarkers GFAP,
S100B and UCHL1 — characterised structurally in a published M.Sc. thesis —
separate TBI from non-TBI in real human proteomics, and does GFAP persist
longer after injury than S100B and UCHL1, as the thesis predicted?

| Dataset | Biofluid | Question | Status |
|---|---|---|---|
| PXD079127 (Leppik et al. 2026) | Plasma + EV-enriched plasma | Is there a brain-specific blood signal inside severe polytrauma? | Analysed, confound-aware |
| PXD035289 (Shultz et al. 2022) | CSF, days 0–10 | Does GFAP decay more slowly than S100B and UCHL1? | Analysed with the study's TMT channel map |

## Findings in one paragraph

In blood, discovery DIA-MS never identifies GFAP or UCHL1, and S100B does
not separate TBI from other severe trauma. The strong blood AUROCs come from
comparing isolated TBI with polytrauma, which by design compares the
absence of extracranial injury with its presence: the number of proteins
quantified per sample alone separates those groups, and the top proteins
are liver, muscle and intracellular enzymes. When both groups carry
extracranial injury (polytrauma with vs without TBI), almost no protein
differs. In CSF, all three panel proteins rise 7–16× on day 0; GFAP decays
with a half-life of about 2.9 days, more slowly than UCHL1 (about 1.8 days)
and at a rate not distinguishable from S100B (about 3.7 days).

![Neat plasma: genes quantified per sample against acquisition number, coloured by group](results/pxd079127/neat/figures/depth_vs_run_order.png)

*Blood, neat plasma.* Each point is one patient. Polytrauma without TBI
(orange) has the most proteins quantified per sample, isolated TBI (green)
fewer, and polytrauma with TBI (red) was acquired mostly early in the run.
Depth and run order alone separate the groups about as well as the full
proteome, which is why they are modelled as covariates.

![CSF: GFAP, S100B and UCHL1 by day after injury against the control range](results/pxd035289/figures/panel_trajectories_reference_ratio.png)

*CSF.* Group means with 95% CIs (pooled-reference ratio); grey band is the
control mean ± 95% CI. UCHL1 is back in the control range by day 4, GFAP
and S100B stay above it longer.

## PXD079127 — plasma polytrauma

Severely injured adults (ISS ≥ 16), blood at admission (< 3 h): isolated
severe TBI (AIS head ≥ 4, other AIS ≤ 1), polytrauma with TBI (AIS head ≥ 4),
polytrauma without TBI (AIS head = 0), plus healthy volunteers. DIA-PASEF,
timsTOF Pro 2, DIA-NN 1.8.1 library-free with match-between-runs.
Leppik L et al. *Med Sci* 2026;14:429 (DOI 10.3390/medsci14040429).

**Cohort as deposited** (grouping lists, one sample per patient): neat plasma
106 — TBI 23, TBI_PT 29, PT 30, Healthy 24; EV fraction 106 — 24/29/30/23.
The paper reports 22 PT-TBI patients; the deposited lists carry 29 TBI_PT
runs and are used as-is (`results/pxd079127/prepare_report.json`).

**Matrix.** DIA-NN report filtered at precursor Q < 0.01 and PG.Q < 0.01
(run-specific); gene-level `Genes.MaxLFQ`, log2. Neat 984 genes (median 452
per patient); EV 4,528 genes (median 2,405).

### The panel is not measurable by discovery DIA-MS

GFAP and UCHL1 have zero identifications (exact gene match) in both
fractions; S100B only in the EV fraction (healthy 0/23, PT 21/30, TBI 10/24,
TBI_PT 22/29). The healthy volunteers were all prepared on plate S2 and every
patient on S1, so "absent in healthy volunteers" cannot be separated from a
plate effect.

An audit of the full raw DIA-NN reports (`results/pxd079127/panel_audit.json`;
run with `src/pxd079127_panel_audit.py`) confirms this:

- **GFAP:** no row in either report carries GFAP as its gene, alone or in a
  multi-gene group. The GFAP accession P14136 appears in `Protein.Ids` only
  through two peptides shared with keratins (LALDIEIATYR, FLEQQNK); DIA-NN
  assigns those rows to KRT8-containing protein groups, none of them
  proteotypic for GFAP. That is keratin signal, not GFAP evidence.
- **UCHL1:** no row and no accession match in either report.
- **S100B:** EV fraction only, from a **single proteotypic peptide**
  (AMVALIDVFHQYSGR) in 74 runs (108 rows at q < 0.01). Every S100B value in
  this repository rests on that one peptide, with match-between-runs on, so
  S100B quantification here is low-confidence.

### Design: which contrast can show a brain signal

| Contrast | What differs by design | Role here |
|---|---|---|
| TBI_PT vs PT | head injury only (both have extracranial injury) | **primary** |
| any TBI vs PT | head injury, and half the positives lack body injury | secondary |
| isolated TBI vs PT | head injury **and** absence vs presence of body injury | confounded by design |

Two technical covariates are read from the deposited run names: **depth**
(genes quantified per sample) and **run order** (the acquisition number).
Polytrauma-with-TBI samples were acquired mostly early (run-order AUROC 0.83
vs polytrauma), and within the polytrauma group alone 84 neat-plasma proteins
correlate with run order (|ρ| > 0.4) against about 20 expected by chance.

### Results

Out-of-fold AUROC with 95% bootstrap CI; label-permutation p from 100
permutations of the whole pipeline; repeated CV = mean over 10 fold
partitions.

**Neat plasma**

| Contrast | Depth + run order only | Full proteome | Proteome beyond depth + run order | FDR < 0.05 proteins (Welch / covariate-adjusted) |
|---|---|---|---|---|
| TBI_PT vs PT (29 vs 30) | 0.838 (0.703–0.945) | 0.771 (0.644–0.879), p 0.01 | 0.706 (0.564–0.835), p 0.03; repeated CV 0.625 | 2 / 3 |
| any TBI vs PT (52 vs 30) | 0.786 (0.671–0.897) | 0.770 (0.658–0.878), p 0.01 | 0.618 (0.488–0.738), p 0.14 | 27 / 1 |
| isolated TBI vs PT (23 vs 30) | 0.893; depth alone 0.903 | 0.951 (0.894–0.991), p 0.01 | 0.762 (0.612–0.893), p 0.02 | 90 / 3 |

**EV-enriched plasma**

| Contrast | Depth + run order only | Full proteome | Proteome beyond depth + run order | FDR < 0.05 (Welch / adjusted) | S100B (detection-aware) |
|---|---|---|---|---|---|
| TBI_PT vs PT (29 vs 30) | 0.818 | 0.633 (0.487–0.773), p 0.09 | 0.660 (0.515–0.793), p 0.07 | 0 / 135 | 0.629 (0.476–0.767) |
| any TBI vs PT (53 vs 30) | 0.698 | 0.753 (0.633–0.870), p 0.01 | 0.764 (0.657–0.864), p 0.01 | 470 / 675 | 0.504 (0.364–0.642) |
| isolated TBI vs PT (24 vs 30) | 0.756; depth alone 0.782 | 0.962 (0.913–0.995), p 0.01 | 0.847 (0.731–0.947), p 0.01 | 824 / 521 | 0.586 (0.432–0.743) |

Reading the tables:

- **Matched injury (primary).** In neat plasma two proteins reach FDR < 0.05
  (PON1, and the keratins KRT10/KRT2, which are usual handling
  contaminants); in the EV fraction none. Depth and run order separate the
  groups better than any proteome model. In the EV fraction, adjusting for
  run order makes 135 proteins significant, almost all intracellular or
  nuclear proteins lower in TBI_PT (SAE1, UBA2, lamins, histones), but run
  order and group overlap so strongly here that this adjustment is not
  trustworthy in either direction.
- **Isolated TBI vs PT** is mostly extracranial tissue damage: the top
  proteins are LDHA, PGK1, GPI, HSPA8 (neat) and the liver enzymes
  ADH1A/ADH1B (EV, about 15-fold lower in isolated TBI), and in neat plasma
  depth alone (0.903) nearly matches the full proteome. In the EV fraction
  a signal remains after removing depth and run order (0.847), but it still
  compares "no body injury" with "body injury".
- **Candidates from the paper** are directionally consistent in EV:
  MASP1 log2FC +0.38 (Welch padj 0.025; 0.082 after covariate adjustment),
  NRCAM +0.27 and AQR +0.40 (not significant here).
- **S100B** in the EV fraction does not separate TBI from polytrauma once
  non-detection is modelled explicitly (any-TBI AUROC 0.504). The earlier
  0.608 came from median imputation placing non-detected samples mid-range.

Bottom line for the thesis panel in blood: discovery DIA-MS of plasma, even
EV-enriched, cannot evaluate GFAP or UCHL1, and this cohort shows no robust
brain-specific proteome signal once extracranial injury is matched. That is a
measurement-depth and design result, not evidence against the FDA-cleared
targeted GFAP/UCH-L1 immunoassays, which work far below DIA-MS detection
limits.

## PXD035289 — CSF after severe TBI

PRIDE PXD035289 — Shultz SR et al. *J Neuroinflammation* 2022;19:291. CSF
from external ventricular drains of severe-TBI patients on days 0, 1, 2, 4, 7
and 10, and from 11 controls undergoing elective neurosurgery (for example
shunt procedures). TMT-11plex, 10 sets, channel 126 of each set a pooled
internal reference; deposited MaxQuant proteinGroups, 1,414 proteins after
filters; all three panel proteins quantified in 103–108 of 110 channels.

**Channel map.** The public deposition has no channel-to-sample map. The
study team provided the TMT annotation on request; it is kept out of this
repository because it lists study IDs with per-patient sex (see
`docs/adr/0005-channel-map-kept-private.md`), and only aggregate results are
committed. It gives 91 samples (80 TBI from 21 patient IDs, 11 controls),
10 pooled references, 4 blanks and 5 channels marked `D10_T`. The paper
reports 16 TBI patients; five IDs in the map have a day-0 sample only.

**Design constraint.** All controls and the day-0 samples sit in Sets 1–3;
days 1–10 sit in Sets 4–10, which have no controls. Day 0 vs control is
therefore tested within Sets 1–3 (set as covariate). Later days are
cross-set comparisons and use the pooled-reference ratio (each channel minus
its set's channel 126), which is the primary normalisation; channel-median
centring is a sensitivity analysis.

### Results (reference-ratio normalisation)

Day 0 vs control (13 vs 11, within Sets 1–3, set-adjusted log2FC):
**GFAP +3.87, S100B +3.98, UCHL1 +2.74**, all FDR < 1e-4. Day-0 AUROC
(20 repeated 5-fold CV): UCHL1 0.989, panel 0.965, GFAP 0.963, S100B 0.954;
the panel adds nothing over the best single protein.

Day vs control, log2FC (Mann-Whitney, BH over 18 tests; days ≥ 1 are
cross-set; *** padj < 0.001, ** < 0.01, * < 0.05, ns not significant):

| Protein | D0 | D1 | D2 | D4 | D7 | D10 |
|---|---|---|---|---|---|---|
| GFAP | +3.81 *** | +2.95 ** | +2.12 ** | +1.39 ns (padj 0.12) | +0.92 ns | +0.15 ns |
| S100B | +4.01 *** | +3.15 ** | +2.73 ** | +2.07 ** (padj 0.009) | +0.99 ns | +0.27 ns |
| UCHL1 | +2.75 *** | +2.09 ** | +1.37 * | +0.30 ns | +0.24 ns | +0.91 ns |

**Decay rate (the thesis question).** Excess over the control mean fitted as
A·exp(−k·day), patient-cluster bootstrap (2,000 resamples):

| Protein | k per day (95% CI) | Half-life (days) |
|---|---|---|
| GFAP | 0.243 (0.153–0.406) | 2.9 |
| S100B | 0.190 (0.126–0.276) | 3.7 |
| UCHL1 | 0.388 (0.205–0.639) | 1.8 |

k(GFAP) − k(UCHL1) = −0.144 (CI −0.326 to −0.001): GFAP decays more slowly
than UCHL1. k(GFAP) − k(S100B) = +0.053 (CI −0.038 to +0.184): no
difference. Channel-median centring gives the same ordering (GFAP vs UCHL1
−0.182, CI −0.302 to −0.064).

A straight-line mixed-model slope gives the opposite impression for UCHL1
(−0.24 log2/day vs GFAP −0.39) because UCHL1 starts lower and is back at
control level by day 4, which flattens a straight line; the decay model
removes that floor effect (`tests/test_pxd035289_longitudinal.py` shows it
on synthetic data).

**Verdict on the thesis hypothesis.** GFAP outlasts UCHL1 in CSF, both in
time above control and in decay rate, but it does not outlast S100B. The
proposed mechanism, burial of GFAP residues in the monomer, did not
reproduce in the companion structural reanalysis
([tbi-biomarker-structural-reanalysis](https://github.com/ECHOPI207/tbi-biomarker-structural-reanalysis):
0.23% buried by coordinate SASA vs 63.89% predicted), so the slower decay is
not explained by monomer burial. The day-0 proteome comparison flags 695 of
1,082 proteins at FDR < 0.05, which mostly reflects the different CSF
sources (ventricular drain vs neurosurgical controls) rather than injury
biology.

## Methods summary

- One sample per patient in blood; patient-level folds by construction
  (asserted). CSF resampling and bootstraps are by patient.
- In-fold: ≥ 50% detection filter, half-minimum imputation (left-censored),
  scaling, and covariate residualisation. Panel models add detection
  indicators.
- Differential abundance: Welch on detected values, covariate-adjusted OLS
  (group + depth + run order), Fisher's exact test on detection; BH-FDR.
- Validation: bootstrap CI, 10 repeated CV partitions, label-permutation
  test of the whole pipeline for proteome models, majority-class baseline.
- No per-patient sex or age is deposited for PXD079127; the paper's Table 1
  reports group means (controls about 39 years vs about 62 in TBI), so age
  is a known uncontrolled confounder for any comparison with controls.
- Design decisions are recorded in `docs/adr/`.

See `LIMITATIONS.md` and `MODEL_CARD.md`.

## Reproduce

```
pip install -r requirements-dev.txt
pytest --cov                 # offline, on the committed matrices
python run_all.py            # full pipeline; downloads about 5.7 GB from PRIDE
```

CSF longitudinal results need the channel map at
`data/private/PXD035289_TMT_channel_map_clean.csv` (or `TBI_CSF_CHANNEL_MAP`).
`TBI_N_PERM` and `TBI_N_REPEATS` set the permutation and repeated-CV counts
(defaults 100 and 10). A `Dockerfile` runs the offline checks.

CI runs ruff, mypy and pytest with an 80% coverage gate. Tests recompute the
key design checks from the committed matrices (depth and run-order
separation, the 90/824 Welch counts and their covariate-adjusted
counterparts, the matched-contrast result) and test the CSF kinetics code on
synthetic data with a known answer.

Code licence: MIT (see `LICENSE`). Data: PRIDE PXD079127 (cite Leppik et al.
2026) and PXD035289 (cite Shultz et al. 2022). The PXD035289 TMT annotation
was provided by Bridgette Semple and Sandy Shultz (Monash University), with
thanks.
