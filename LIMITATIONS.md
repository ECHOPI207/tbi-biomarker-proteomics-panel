# Limitations

## PXD079127 (plasma polytrauma)

- **Panel not measurable:** GFAP and UCHL1 have no identification in
  either fraction, confirmed on the full raw reports
  (`results/pxd079127/panel_audit.json`): GFAP's accession appears only via
  keratin-shared peptides assigned to keratin groups. S100B is quantified in
  the EV fraction from a single peptide, with match-between-runs on.
- **FDR level:** the matrices use run-specific precursor and protein-group
  q-values. With 106+ runs and match-between-runs, experiment-wide filters
  (Lib.* / Global.* / GG.Q.Value) would be stricter; the audit script reports
  both, but the matrices were not rebuilt.
- **Design confounding:** isolated TBI vs polytrauma-no-TBI compares the
  absence with the presence of extracranial injury. Results from that
  contrast describe body injury as much as brain injury.
- **Technical confounding:** polytrauma-with-TBI samples were acquired
  mostly early in the run sequence (run-order AUROC 0.83 vs polytrauma), and
  neat-plasma proteins drift with run order within a single group. In the
  matched contrast group and run order overlap so much that adjusting for
  run order is unstable (EV: 0 Welch hits, 135 adjusted hits). The paper
  states randomised acquisition; the run numbers in the file names suggest
  otherwise, and this was not confirmed with the authors.
- **Plate:** all healthy volunteers are on plate S2, all patients on S1.
  Any healthy-vs-patient difference (including "S100B absent in healthy
  volunteers") is inseparable from plate.
- **Depth adjustment cuts both ways:** extracranial tissue damage raises the
  number of leaked proteins, so removing depth may also remove biology.
  Adjusted and unadjusted results bracket the truth.
- **Grouping vs paper counts:** 29 TBI_PT samples deposited vs 22 PT-TBI in
  the paper; 14 neat and 19 EV runs have no grouping entry.
- **No per-patient covariates:** no age, sex, ISS, time to sampling or
  outcome per patient. The paper's Table 1 shows controls much younger than
  patients (about 39 vs 62 years).
- **Small n:** 59 patients in the primary contrast; wide CIs.
- **Processed data only:** starts from the deposited DIA-NN reports, not
  from re-searching raw files.

## PXD035289 (CSF)

- **Channel map:** provided by the study team, not public; kept out of the
  repository. It lists 21 TBI patient IDs where the paper reports 16; five
  IDs have a day-0 sample only. Five channels are labelled `D10_T` without
  an explanation and are excluded; one of them (Set 10, 127C) carries a full
  signal (about 1.2× the median channel), so a real sample of unknown
  identity is excluded. One channel the map marks blank (Set 9, 128C) has
  about 2% of the median channel intensity.
- **Batch design:** controls and day-0 samples sit only in Sets 1–3; days
  1–10 only in Sets 4–10. Only day 0 vs control is a within-set comparison.
  Later-day comparisons rely on the pooled reference being identical across
  sets.
- **Control CSF differs in source:** controls are elective neurosurgery
  patients, TBI CSF comes from ventricular drains collected over 24 h. Many
  proteins differ between the two for reasons unrelated to injury (695 of
  1,082 at FDR < 0.05 on day 0).
- **Uneven input:** the facility sheet lists different peptide amounts per
  sample and channel totals vary from about 0.16× to 5× the median channel;
  channel-median centring corrects global loading only.
- **Sampling is not random over time:** which patients have a sample on a
  given day depends on how long their drain stayed in, so day-wise groups
  differ in composition. The decay model and patient-cluster bootstrap
  account for repeated measures, not for this selection.
- **Decay model:** a single exponential towards the control mean, pooled
  across patients; patient-level variation in peak height is not modelled.
- **TMT ratio compression:** fold changes are underestimates.
- **CSF is not blood:** CSF kinetics do not establish blood-test
  performance.
- **Persistence vs mechanism:** a slower decay is consistent with, but
  does not show, resistance to proteolysis; clearance and release also
  shape CSF levels.
- **Processed data only:** starts from the deposited MaxQuant tables.
