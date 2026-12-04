"""Prepare PXD079127 DIA-NN reports into sample x protein matrices.

Dataset: PRIDE PXD079127 — plasma and extracellular-vesicle proteomic
signatures of traumatic brain injury in polytrauma (Leppik et al., Med Sci
2026;14:429, DOI 10.3390/medsci14040429, PMID 42646564). Severely injured
adult trauma patients (ISS >= 16) in three groups — isolated severe TBI
(AIShead >= 4, all other AIS <= 1), polytrauma with TBI (AIShead >= 4),
polytrauma without TBI (AIShead = 0) — plus age- and sex-matched healthy
volunteers. DIA-PASEF on a timsTOF Pro 2, DIA-NN 1.8.1 library-free search
against UniProt human UP000005640, precursor FDR 1%.

Two fractions are deposited: neat plasma ("conventional" report) and an
EV-enriched bead-treated fraction ("MagNet" report). Both are prepared the
same way; the EV matrix is built when its report file is present.

Matrix construction (documented choices, identical for both fractions):
- Row filters: precursor Q.Value < 0.01 and protein-group PG.Q.Value < 0.01.
- Quantification: Genes.MaxLFQ, DIA-NN's MaxLFQ intensity aggregated to gene
  level. Gene level is used because the panel question is gene-defined
  (GFAP/S100B/UCHL1) and it avoids isoform-group ambiguity; PG.MaxLFQ is
  carried through the same filters and its per-gene agreement with
  Genes.MaxLFQ is reported as a sanity check. MaxLFQ is already normalised
  across runs by DIA-NN, so no further run-wise normalisation is applied;
  values are log2-transformed (0 -> missing).
- Sample identity: the p-number embedded in each run name
  (e.g. ..._conv_p42_S1-...). Grouping lists give one row per p-number;
  p-numbers are unique within each fraction, so each row is one patient
  (verified in the prepare report). Runs present in a DIA-NN report but
  absent from that fraction's grouping list are excluded from the labelled
  matrix and counted.
"""
from __future__ import annotations

import hashlib
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

PROJECT_DIR = Path(__file__).resolve().parents[1]
RAW = PROJECT_DIR / "data" / "raw" / "pxd079127"
PROC_DIR = PROJECT_DIR / "data" / "processed"
RESULTS = PROJECT_DIR / "results" / "pxd079127"
PANEL = ["GFAP", "S100B", "UCHL1"]
REPORT_NEAT = RAW / "report_conventional_final_analysis.tsv"
REPORT_EV = RAW / "report_MagNet_final_analysis.tsv"
GROUP_NEAT = RAW / "GroupingList_NeatPlasma_Analysis.txt"
GROUP_BEAD = RAW / "GroupingList_BeadTreated_Plasma_Analysis.txt"
EXPECTED_BYTES = {"report_conventional_final_analysis.tsv": 993_108_342,
                  "report_MagNet_final_analysis.tsv": 2_919_058_391}

USECOLS = ["Run", "Protein.Group", "Protein.Ids", "Genes", "PG.Q.Value",
           "Q.Value", "PG.MaxLFQ", "Genes.MaxLFQ", "Genes.Normalised",
           "PG.Normalised"]


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def patient_of(run: str) -> int | None:
    m = re.search(r"_p(\d+)_", str(run))
    return int(m.group(1)) if m else None


def parse_grouping(path: Path) -> pd.DataFrame:
    d = pd.read_csv(path, sep="\t")
    d = d.rename(columns={"Sample name": "run", "Group": "group"})
    d["patient"] = d["run"].map(patient_of)
    d["run_key"] = d["run"].str.removeprefix("Norm_")
    return d


def build_fraction(report_path: Path, grouping: pd.DataFrame, tag: str) -> dict:
    """Build one fraction's log2 gene matrix; returns its report section."""
    res_dir = RESULTS / tag
    res_dir.mkdir(parents=True, exist_ok=True)
    rep: dict = {"report_file": report_path.name,
                 "report_bytes": report_path.stat().st_size,
                 "size_matches_pride": report_path.stat().st_size
                 == EXPECTED_BYTES[report_path.name]}

    head = pd.read_csv(report_path, sep="\t", nrows=5)
    missing = [c for c in USECOLS if c not in head.columns]
    if missing:
        rep["blocker"] = f"expected columns absent: {missing}"
        return rep

    df = pd.read_csv(report_path, sep="\t", usecols=USECOLS, low_memory=False)
    rep["report_rows_raw"] = int(len(df))
    rep["report_runs_raw"] = int(df["Run"].nunique())
    # panel presence in the unfiltered report (distinguishes "never
    # identified" from "removed by FDR filters")
    genes_raw = set(df["Genes"].dropna().astype(str))
    rep["panel_rows_in_unfiltered_report"] = {
        g: int((df["Genes"] == g).sum()) for g in PANEL}
    df = df[(df["Q.Value"] < 0.01) & (df["PG.Q.Value"] < 0.01)]
    rep["rows_after_fdr_filters"] = int(len(df))

    df["patient"] = df["Run"].map(patient_of)
    df["run_key"] = df["Run"].str.removeprefix("Norm_")
    labelled = df.merge(grouping[["run_key", "group"]], on="run_key",
                        how="inner")
    rep["runs_in_report_not_in_grouping"] = int(
        df.loc[~df["run_key"].isin(grouping["run_key"]), "Run"].nunique())
    rep["unlabelled_run_names"] = sorted(
        df.loc[~df["run_key"].isin(grouping["run_key"]), "Run"].unique().tolist())
    rep["grouping_runs_absent_from_report"] = sorted(
        set(grouping["run_key"]) - set(df["run_key"].unique()))
    rep["rows_labelled"] = int(len(labelled))

    g = (labelled.dropna(subset=["Genes"])
         .groupby(["patient", "group", "Genes"], as_index=False)["Genes.MaxLFQ"]
         .max())
    rep["multi_gene_groups_collapsed_by_max"] = int(
        labelled["Genes"].astype(str).str.contains(";").sum())
    mat = g.pivot_table(index=["patient", "group"], columns="Genes",
                        values="Genes.MaxLFQ", aggfunc="max")
    mat = mat.replace(0, np.nan)
    rep["matrix_patients"] = int(mat.shape[0])
    rep["matrix_genes"] = int(mat.shape[1])
    rep["one_sample_per_patient"] = bool(
        mat.index.get_level_values("patient").is_unique)

    pg = (labelled[labelled["Genes"].isin(PANEL)]
          .groupby(["patient", "Genes"], as_index=False)[["PG.MaxLFQ", "Genes.MaxLFQ"]]
          .max())
    agree = {}
    for gene in PANEL:
        s = pg[pg["Genes"] == gene].dropna()
        s = s[(s["PG.MaxLFQ"] > 0) & (s["Genes.MaxLFQ"] > 0)]
        agree[gene] = (float(np.corrcoef(np.log2(s["PG.MaxLFQ"]),
                                         np.log2(s["Genes.MaxLFQ"]))[0, 1])
                       if len(s) > 3 else None)
    rep["pg_vs_genes_maxlfq_log2_correlation"] = agree

    log2 = np.log2(mat)
    log2.to_csv(PROC_DIR / f"pxd079127_{tag}_log2_maxlfq.csv")

    det_rows = []
    flat = log2.reset_index()
    for gene in PANEL:
        if gene not in flat.columns:
            det_rows.append({"gene": gene, "present_in_matrix": False,
                             "rows_in_unfiltered_report":
                             rep["panel_rows_in_unfiltered_report"][gene]})
            continue
        for grp, sub in flat.groupby("group"):
            det_rows.append({
                "gene": gene, "present_in_matrix": True, "group": grp,
                "n_patients": int(len(sub)),
                "n_detected": int(sub[gene].notna().sum()),
                "detection_rate": float(sub[gene].notna().mean()),
                "median_log2_maxlfq": (float(sub[gene].median())
                                       if sub[gene].notna().any() else None)})
    pd.DataFrame(det_rows).to_csv(res_dir / "panel_detection_by_group.csv",
                                  index=False)
    rep["panel_detection"] = det_rows

    depth = flat.set_index(["patient", "group"]).notna().sum(axis=1)
    depth.rename("n_genes_quantified").reset_index().to_csv(
        res_dir / "sample_depth.csv", index=False)
    rep["median_genes_quantified_per_patient"] = float(depth.median())
    return rep


def main() -> int:
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    report: dict = {"dataset": "PXD079127",
                    "publication": "Leppik et al. Med Sci 2026;14:429 "
                                   "(DOI 10.3390/medsci14040429, PMID 42646564)"}

    prov = {"accession": "PXD079127",
            "source": "PRIDE archive, https://ftp.pride.ebi.ac.uk/pride/data/"
                      "archive/2026/09/PXD079127/",
            "files": {}}
    for f in [GROUP_NEAT, GROUP_BEAD, REPORT_NEAT, REPORT_EV,
              RAW / "report_conventional_final_analysis.log.txt"]:
        if f.exists():
            entry = {"bytes": f.stat().st_size, "sha256": sha256(f)}
            if f.name in EXPECTED_BYTES:
                entry["expected_bytes_from_pride_api"] = EXPECTED_BYTES[f.name]
                entry["size_matches_pride"] = (
                    f.stat().st_size == EXPECTED_BYTES[f.name])
            prov["files"][f.name] = entry
    (RAW / "provenance.json").write_text(json.dumps(prov, indent=2))

    neat = parse_grouping(GROUP_NEAT)
    bead = parse_grouping(GROUP_BEAD)
    report["neat_group_counts"] = neat["group"].value_counts().to_dict()
    report["bead_group_counts"] = bead["group"].value_counts().to_dict()
    report["one_sample_per_patient_neat"] = bool(
        neat["patient"].nunique() == len(neat))
    report["one_sample_per_patient_bead"] = bool(
        bead["patient"].nunique() == len(bead))
    merged = neat[["patient", "group"]].merge(
        bead[["patient", "group"]], on="patient", suffixes=("_neat", "_bead"))
    report["group_disagreements_between_fractions"] = int(
        (merged["group_neat"] != merged["group_bead"]).sum())
    report["patients_neat_only"] = sorted(set(neat["patient"]) - set(bead["patient"]))
    report["patients_bead_only"] = sorted(set(bead["patient"]) - set(neat["patient"]))
    report["paper_cohort_counts"] = {"TBI": 23, "TBI_PT": 22, "PT": 30,
                                     "Healthy": 24}
    report["grouping_vs_paper_note"] = (
        "Grouping lists carry 29 TBI_PT samples vs 22 PT-TBI patients in the "
        "paper abstract; all other groups match exactly. The deposited "
        "grouping lists are used as-is (they define the analysed runs); the "
        "difference is recorded, not silently reconciled.")
    report["demographics_available"] = False
    report["demographics_note"] = (
        "Grouping lists contain only run name and group; no per-patient sex "
        "or age is deposited, so fairness slices cannot be computed.")

    report["fractions"] = {"neat": build_fraction(REPORT_NEAT, neat, "neat")}
    if REPORT_EV.exists() and REPORT_EV.stat().st_size == EXPECTED_BYTES[REPORT_EV.name]:
        report["fractions"]["ev"] = build_fraction(REPORT_EV, bead, "ev")
    else:
        report["fractions"]["ev"] = {
            "status": "report file absent or incomplete; EV matrix not built"}

    (RESULTS / "prepare_report.json").write_text(json.dumps(report, indent=2))
    print(json.dumps(report, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
