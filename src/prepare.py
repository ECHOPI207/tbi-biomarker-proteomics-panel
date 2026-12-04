"""Prepare the PXD035289 MaxQuant TMT proteinGroups table.

What the deposited SEARCH archive actually contains (verified by inspection):
- proteinGroups.csv (comma-separated), 1,644 protein rows, MaxQuant 1.6.5.0
- TMT-11plex quantification: 10 plexes (Set1-Set10) x 11 reporter channels
  = 110 channel columns ("Reporter intensity corrected <ch> Set<n>")
- summary.txt: 120 raw files (10 sets x 12 fractions)
- NO channel-to-sample annotation anywhere in the archive, the paper, its
  (non-existent) supplements, PRIDE metadata, or community SDRF collections.
  The 91 study samples (80 TBI + 11 controls) therefore cannot be assigned
  to channels from public sources. This script characterises the channels
  from the data and stops short of inventing labels; supervised analysis in
  analysis.py requires data/processed/sample_annotation.csv, whose required
  format is documented in README.md.

Filters follow the paper's stated practice: remove reverse hits, potential
contaminants, only-identified-by-site rows, and single-peptide proteins.
Normalisation: log2 reporter intensity, then per-plex median centring
(standard TMT practice to remove plex loading differences). No imputation.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

PROJECT_DIR = Path(__file__).resolve().parents[1]
RAW_TXT = PROJECT_DIR / "data" / "raw" / "txt"
PROC_DIR = PROJECT_DIR / "data" / "processed"
RESULTS = PROJECT_DIR / "results"
PANEL = ["GFAP", "S100B", "UCHL1"]


def main() -> int:
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    pg = RAW_TXT / "proteinGroups.csv"
    df = pd.read_csv(pg, low_memory=False)
    report: dict = {"protein_groups_file": "data/raw/txt/proteinGroups.csv",
                    "rows_raw": int(len(df))}

    for col, key in [("Reverse", "reverse"), ("Potential contaminant", "contaminant"),
                     ("Only identified by site", "only_by_site")]:
        mask = df[col].astype(str).str.strip() == "+"
        report[f"removed_{key}"] = int(mask.sum())
        df = df[~mask]
    if "Peptides" in df.columns:
        mask = pd.to_numeric(df["Peptides"], errors="coerce") < 2
        report["removed_single_peptide"] = int(mask.sum())
        df = df[~mask]
    report["rows_after_filters"] = int(len(df))

    rep = [c for c in df.columns
           if c.startswith("Reporter intensity corrected") and "Set" in c]
    report["n_channels"] = len(rep)
    M = df[rep].apply(pd.to_numeric, errors="coerce").replace(0, np.nan)

    # channel QC
    qc = pd.DataFrame({
        "column": rep,
        "plex": [c.split()[-1] for c in rep],
        "channel": [int(c.split()[3]) for c in rep],
        "total_intensity": M.sum().values,
        "n_proteins_quantified": M.notna().sum().values,
    })
    med_total = qc["total_intensity"].median()
    qc["near_empty_lt1pct_median_total"] = qc["total_intensity"] < 0.01 * med_total
    qc.to_csv(RESULTS / "channel_qc.csv", index=False)
    report["near_empty_channels"] = qc.loc[qc["near_empty_lt1pct_median_total"],
                                           "column"].tolist()
    report["n_channels_not_near_empty"] = int((~qc["near_empty_lt1pct_median_total"]).sum())

    # bridge-channel hypothesis: is channel 1 a pooled reference in every plex?
    log2 = np.log2(M)
    ch1 = [c for c in rep if c.split()[3] == "1"]
    corr = log2[ch1].corr()
    iu = np.triu_indices(len(ch1), k=1)
    report["channel1_cross_plex_median_correlation"] = float(np.median(corr.values[iu]))
    allcorr = log2.corr()
    iu_all = np.triu_indices(len(rep), k=1)
    report["all_channel_pairs_median_correlation"] = float(np.median(allcorr.values[iu_all]))

    # per-plex median centring on log2 scale
    norm = log2.copy()
    for plex in qc["plex"].unique():
        cols = qc.loc[qc.plex == plex, "column"].tolist()
        norm[cols] = norm[cols] - norm[cols].median()

    meta = pd.DataFrame({
        "protein_ids": df["Protein IDs"].astype(str).str.split(";").str[0],
        "gene": df["Gene names"].astype(str).str.split(";").str[0],
        "protein_names": df["Protein names"].astype(str).str.split(";").str[0],
    })
    out = pd.concat([meta.reset_index(drop=True), norm.reset_index(drop=True)], axis=1)
    out.to_csv(PROC_DIR / "log2_tmt_normalised.csv", index=False)

    genes = set(meta["gene"].str.upper())
    report["panel_genes_present"] = {g: bool(g in genes) for g in PANEL}
    for g in PANEL:
        row = norm.loc[meta["gene"].str.upper() == g]
        if len(row):
            report[f"{g}_channels_quantified"] = int(row.iloc[0].notna().sum())
    report["study_expected"] = {"samples": 91, "tbi_samples": 80,
                                "tbi_patients": 16, "controls": 11,
                                "channels_total": 110}
    report["annotation_status"] = (
        "BLOCKED: no channel-to-sample mapping in archive/paper/PRIDE/SDRF; "
        "91 samples cannot be assigned to 110 channels from public sources")

    (RESULTS / "prepare_report.json").write_text(json.dumps(report, indent=2))
    print(json.dumps(report, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
