# TBI Biomarker Panel — GFAP · S100B · UCHL1 in Human Proteomics

[![CI](https://github.com/ECHOPI207/tbi-biomarker-proteomics-panel/actions/workflows/ci.yml/badge.svg)](https://github.com/ECHOPI207/tbi-biomarker-proteomics-panel/actions/workflows/ci.yml)

**Question.** How well do the three traumatic-brain-injury biomarkers GFAP,
S100B and UCHL1 — characterised structurally in a published M.Sc. thesis —
separate TBI from non-TBI in real human proteomics, and where do they rank
among all discriminative proteins?

Two public datasets, two different questions:

| Dataset | Biofluid | Question | Status |
|---|---|---|---|
| PXD079127 (Leppik et al. 2026) | Plasma + EV-enriched plasma | Does the blood panel signal brain injury inside severe polytrauma? | **Analysis complete — modelled** |
| PXD035289 (Shultz et al. 2022) | CSF | Does GFAP persist longer in CSF over days 0–10? (Persistence-pattern test — see the framing note under PXD035289.) | Research in Progress — prepared; blocked on missing sample/channel map |

## PXD079127 — plasma polytrauma (labelled, modelled)

Severely injured adult trauma patients (ISS ≥ 16): isolated severe TBI
(AIShead ≥ 4, other AIS ≤ 1), polytrauma with TBI (AIShead ≥ 4), polytrauma
without TBI (AIShead = 0), plus healthy volunteers. DIA-PASEF, DIA-NN 1.8.1.
Leppik L et al. *Med Sci* 2026;14:429 (DOI 10.3390/medsci14040429).

**Cohort as deposited** (grouping lists, one sample per patient):
neat plasma 106 patients — TBI 23, TBI_PT 29, PT 30, Healthy 24. The paper
abstract reports 22 PT-TBI patients; the deposited grouping lists carry 29
TBI_PT runs and are used as-is, with the difference recorded in
`results/pxd079127/prepare_report.json`. Fourteen further runs in the DIA-NN
report have no grouping entry and are excluded from labelled analysis.

**Matrix.** DIA-NN report filtered at precursor Q < 0.01 and PG.Q < 0.01;
gene-level MaxLFQ (`Genes.MaxLFQ`), log2. Neat plasma: 984 genes, median 452
quantified per patient.

### Headline finding: the panel is invisible in neat plasma

GFAP, S100B and UCHL1 have **zero identifications** in the neat-plasma
DIA-NN report — not filtered out, never detected. In unfractionated plasma
the high-abundance plasma proteome crowds out low-abundance brain proteins.
Any claim that this dataset "tests the GFAP/S100B/UCHL1 panel" in neat
plasma would be false, so the panel model is reported as untestable there
and the EV-enriched fraction (below) carries the panel question.

What neat plasma does support — full-proteome elastic-net, patient-level
5-fold CV, bootstrap 95% CIs:

| Contrast | n | AUROC (95% CI) | Sens / Spec @0.5 | ECE |
|---|---|---|---|---|
| Any TBI (52) vs polytrauma-no-TBI (30) | 82 | 0.690 (0.569–0.800) | 0.81 / 0.43 | 0.082 |
| Isolated TBI (23) vs polytrauma-no-TBI (30) | 53 | 0.845 (0.723–0.944) | 0.91 / 0.80 | 0.194 |

Differential abundance (Welch, BH-FDR): 27 proteins at FDR < 0.05 for any-TBI
(top: HSPA1A/B, MSN, TKT, HIST1H4A — all lower in TBI) and 90 for isolated
TBI. The signal is dominated by systemic-injury and cellular-stress proteins,
not brain-specific markers — consistent with the paper's own conclusion that
most neat-plasma changes reflect polytrauma rather than TBI specifically.

### EV-enriched fraction: deeper, but GFAP/UCHL1 still absent

The bead-treated (MagNet) fraction yields 4,528 genes (median 2,405 per
patient) and far stronger proteome-wide signal — yet **GFAP and UCHL1 have
zero identifications there too**. Only S100B is measurable, and it behaves
as a trauma marker rather than a TBI marker: detected in 0/23 healthy
volunteers but 70% of polytrauma-no-TBI, 42% of isolated-TBI and 76% of
polytrauma-TBI patients; not differentially abundant for TBI vs no-TBI
(padj 0.48), ranked 853 of 2,884 tested proteins by |log2 fold change|.

| EV contrast | S100B AUROC (95% CI) | Full-proteome AUROC (95% CI) | FDR<0.05 proteins |
|---|---|---|---|
| Any TBI (53) vs PT-no-TBI (30) | 0.608 (0.476–0.743) | 0.770 (0.649–0.879) | 470 / 2,884 |
| Isolated TBI (24) vs PT-no-TBI (30) | 0.409 (0.263–0.563) | 0.972 (0.930–0.999) | 824 / 2,647 |

The paper's EV candidates are directionally consistent in this reanalysis
(NRCAM log2FC +0.27, AQR +0.40, MASP1 +0.38 with padj 0.025). The
near-perfect isolated-TBI proteome AUROC comes with ECE 0.175 on n = 54
with 2,647 candidate features — treat as optimistic until externally
validated. Bottom line for the thesis panel: in this cohort, discovery
DIA-MS of plasma — even EV-enriched — cannot evaluate GFAP or UCHL1 at
all, and S100B does not separate TBI from other severe trauma. That is a
measurement-depth result, not evidence against the FDA-cleared targeted
GFAP/UCHL-1 immunoassays, which operate orders of magnitude below DIA-MS
detection limits for these analytes.

## PXD035289 — CSF (prepared, blocked)

PRIDE PXD035289 — Shultz SR et al. *J Neuroinflammation* 2022;19:291. 91 CSF
samples (16 severe-TBI patients, days 0–10; 11 controls), TMT-11plex. The
processed archive yields 1,414 proteins over 110 channels after the paper's
filters; all three panel proteins are quantified (GFAP 108/110 channels,
S100B 103, UCHL1 107).

**The blocker:** no public source maps the 110 TMT channels to the 91
samples (checked: archive contents, paper full text and supplements, PRIDE
metadata/SDRF, community SDRF). Inferring labels from expression would make
classifier evaluation circular, so supervised CSF results are not reported.
Supply `data/processed/sample_annotation.csv` (format in `src/analysis.py`)
and `python run_all.py` executes differential abundance, the panel classifier
under patient-grouped CV, and the day 0–10 persistence test.

**Framing note (updated after the structural reanalysis).** The thesis-era
buried fractions (GFAP 63.89%, S100B 66.30%, UCHL-1 57.40%) came from
PredictProtein sequence-predicted accessibility classes. Coordinate-based
SASA in the companion structural reanalysis
([tbi-biomarker-structural-reanalysis](https://github.com/ECHOPI207/tbi-biomarker-structural-reanalysis))
does not reproduce the GFAP burial inference (0.23% buried by coordinate
SASA), so the monomer-burial mechanism is not carried forward as a standing
prediction. This test therefore examines the persistence pattern itself;
any burial mechanism would operate at filament-assembly interfaces, not in
the monomer. The thesis-era percentages above are kept only as the
historical record of what was originally predicted.

## Methods (PXD079127)

- Patient-level stratified 5-fold CV (one sample per patient, asserted);
  AUROC CIs by patient bootstrap (2,000 resamples); ECE calibration with
  quantile-bin curve data; majority-class baseline next to every model.
- Median imputation and scaling fitted inside training folds only.
- Panel adaptation rule, stated before modelling: a panel protein detected
  in <30% of patients in both contrast groups is dropped from the panel
  model and reported as effectively unmeasured in that fraction.
- Differential abundance requires ≥50% detection in ≥1 group and ≥5
  observations per group; BH-FDR across tested proteins.
- No per-patient sex/age is deposited, so fairness slices are not computed —
  stated, not worked around.

## Limitations

See `LIMITATIONS.md` and `MODEL_CARD.md`. In short: polytrauma cohort
(severe trauma only), plasma not CSF, single centre, panel proteins
undetected in neat plasma, and the CSF persistence question still awaits
its channel map.

## Reproduce

```
pip install -r requirements.txt
python run_all.py        # both datasets end-to-end
pytest tests/ -q
```

`run_all.py` downloads ≈5.7 GB of processed PRIDE archives; `pytest` runs
offline from the committed processed matrices.

Code licence: MIT (see `LICENSE`). Data: PRIDE PXD079127 (cite Leppik et al.
2026) and PXD035289 (cite Shultz et al. 2022).
