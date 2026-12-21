# ADR 0004 — CSF kinetics use reference-channel ratios and a decay-to-control model

Status: accepted (2026-12-21)

## Context
In PXD035289 all 11 controls and the day-0 samples sit in TMT Sets 1-3.
Days 1-10 sit in Sets 4-10 with no controls. Channel-median centring
removes channel loading but not protein-specific set effects. The thesis
question is whether GFAP is degraded more slowly than S100B and UCHL1. A
straight-line slope over days 0-10 is biased once a protein reaches the
control level: UCHL1 starts lower and is back at control by day 4, which
flattens its slope.

## Decision
- Primary normalisation: each channel minus its set's pooled reference
  (channel 126), then channel-median centring. Channel-median centring is
  kept as a sensitivity analysis.
- Day-0 vs control is tested within Sets 1-3 with set as a covariate.
  Later days are flagged as cross-set comparisons.
- Persistence is a rate: excess over the control mean is fitted as
  A·exp(−k·day); half-life = ln2/k; CIs and between-protein differences
  in k come from a patient-cluster bootstrap. The linear mixed-model slope
  is kept for comparison only.

## Consequences
On this model GFAP decays more slowly than UCHL1 and at a rate not
distinguishable from S100B, while the linear slopes suggested the reverse
for GFAP vs UCHL1.
