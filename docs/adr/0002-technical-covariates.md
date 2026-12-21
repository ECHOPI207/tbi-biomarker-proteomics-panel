# ADR 0002 — Sample depth, run order and plate are modelled, not ignored

Status: accepted (2026-12-21)

## Context
Run names carry the plate (S1/S2) and an acquisition number. All healthy
volunteers are on plate S2 and all patients on S1. Polytrauma-with-TBI
samples were acquired mostly early (run-number AUROC vs polytrauma about
0.83), although the paper describes randomised acquisition. Within the
polytrauma group alone, neat-plasma proteins correlate with run order more
than a shuffled-order null predicts (drift). Depth differs by group.

## Decision
- Report, per contrast, how well depth and run order alone separate the
  groups, as baseline models next to the proteome models.
- Differential abundance adds a covariate-adjusted test (group + depth +
  run order).
- A proteome model is also fitted on features with depth and run order
  regressed out inside each training fold.
- Healthy volunteers never enter a model; plate makes them inseparable from
  a batch effect.

## Consequences
Depth adjustment may also remove biology (tissue damage raises the number
of leaked proteins), so adjusted results are a lower bound and unadjusted
ones an upper bound; both are shown.
