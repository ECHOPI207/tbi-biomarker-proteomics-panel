# Limitations

## PXD079127 (plasma polytrauma)

- **Panel proteins undetected in neat plasma:** GFAP, S100B and UCHL1 have
  zero identifications in the neat-plasma DIA-NN report (984 genes total;
  median 452 quantified per patient). Discovery DIA-MS of unfractionated
  plasma does not reach these low-abundance brain proteins.
- **GFAP/UCHL1 undetected even in the EV fraction:** the EV-enriched
  report (4,528 genes; median 2,405 per patient) also contains zero GFAP
  and zero UCHL1 identifications. Only S100B is measurable there, and it
  tracks severe trauma rather than TBI specifically (0% detection in
  healthy volunteers, 70% in polytrauma without TBI). The 3-protein panel
  therefore cannot be evaluated as a panel in this dataset at all; the
  S100B-only model is reported under the pre-registered adaptation rule.
  Targeted immunoassays remain the sensitive measurement for GFAP/UCHL-1
  in blood — absence here is a DIA-MS depth limit, not evidence about the
  analytes' clinical performance.
- **Cohort scope:** severely injured adults (ISS ≥ 16) at one centre;
  isolated-TBI patients still have AIShead ≥ 4. No mild TBI, no
  non-trauma neurological controls. Discrimination estimates do not
  transfer to emergency-department head-injury triage populations.
- **Grouping vs paper counts:** deposited grouping lists carry 29 TBI_PT
  samples vs 22 PT-TBI patients in the paper abstract (all other groups
  match). Fourteen DIA-NN runs have no grouping entry and were excluded.
  Analyses use the deposited lists; if 7 TBI_PT samples were excluded by
  the authors for QC reasons not deposited, estimates could shift.
- **Small n, wide intervals:** 82 patients in the primary contrast, 53 in
  the secondary. AUROC CIs are wide; the full-proteome model in particular
  is at risk of optimism despite nested imputation/scaling, because
  feature filtering (≥50% detection) uses all samples' detection patterns
  (unsupervised, but still a mild information leak across folds).
- **No demographics:** grouping lists contain no sex or age, so fairness
  slices and confounder adjustment (age, sex, ISS, sampling time) are
  impossible from deposited data. TBI vs polytrauma groups may differ in
  injury severity and timing in ways this analysis cannot adjust for.
- **Missingness:** DIA-MS missing values are abundance-dependent (MNAR).
  Differential testing requires ≥50% detection in ≥1 group; classification
  imputes medians within training folds. Proteins near the detection limit
  are evaluated less fairly than abundant ones.
- **Reanalysis of processed data:** starts from deposited DIA-NN reports,
  not from reprocessing raw files; search parameters are the original
  study's (DIA-NN 1.8.1, library-free, 1% precursor FDR).

## PXD035289 (CSF)

- **Missing sample annotation (blocking):** no TMT channel-to-sample
  mapping in the SEARCH archive, the paper, PRIDE metadata or community
  SDRF collections. The 91 samples cannot be assigned to the 110 channels
  from public sources; supervised CSF results are therefore not reported,
  and labels were not inferred from expression data (that would make
  classifier evaluation circular).
- **Small cohort, repeated measures:** 16 severe-TBI patients (days 0–10)
  and 11 controls; effective n = 27 subjects. Patient-grouped CV is used
  wherever classification runs.
- **CSF, not blood:** CSF abundance does not establish blood-test
  performance. The PXD079127 plasma results and any future PXD035289 CSF
  results answer different questions and are not pooled.
- **Persistence inference:** CSF trajectories reflect production, release,
  clearance and dilution jointly. A slower decay would be consistent with,
  but would not prove, proteolytic resistance from structural burial.
- **Reanalysis of processed data:** starts from deposited MaxQuant SEARCH
  outputs, not from reprocessing the 99 RAW files.
