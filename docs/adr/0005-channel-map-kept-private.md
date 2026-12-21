# ADR 0005 — The PXD035289 channel map stays out of the repository

Status: accepted (2026-12-21)

## Context
The deposited PXD035289 data have no channel-to-sample map. The study team
provided one on request. It lists study IDs per channel together with
per-patient sex.

## Decision
The map is read from data/private/ (git-ignored) or a path in
TBI_CSF_CHANNEL_MAP. Only aggregate results (per-day summaries, model
estimates, figures of group means) are committed. No per-sample output is
written. Tests that need the real map skip when it is absent; the analysis
code is tested on synthetic data with a known answer.

## Consequences
The CSF results are reproducible by anyone who obtains the map from the
study team, and the repository redistributes no per-patient metadata.
