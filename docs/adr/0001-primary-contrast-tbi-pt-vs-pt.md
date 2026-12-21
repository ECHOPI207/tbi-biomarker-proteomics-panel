# ADR 0001 — Primary blood contrast is polytrauma-with-TBI vs polytrauma-without-TBI

Status: accepted (2026-12-21)

## Context
PXD079127 defines its groups by injury pattern: isolated TBI (AIS head >= 4,
every other AIS <= 1), polytrauma with TBI (AIS head >= 4) and polytrauma
without TBI (AIS head = 0), all with ISS >= 16. Isolated TBI vs polytrauma
without TBI therefore compares "no extracranial injury" with "extracranial
injury". Its top proteins (LDHA, PGK1, GPI, HSPA8; ADH1A/B in the EV
fraction) are intracellular and liver/muscle proteins, and the number of
proteins quantified per sample alone separates the two groups (oriented
AUROC about 0.90 in neat plasma).

## Decision
The brain-specific question is asked with polytrauma-with-TBI vs
polytrauma-without-TBI, where both groups carry extracranial injury. The
other two contrasts are still reported, labelled as mixed or confounded by
design.

## Consequences
The headline becomes the matched contrast, which shows almost no
differential protein at FDR < 0.05 in either fraction. High AUROCs in the
isolated-TBI contrast are no longer presented as TBI signal.
