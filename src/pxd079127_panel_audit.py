"""Audit the raw PXD079127 DIA-NN reports for any trace of the panel proteins.

The prepared matrices count a panel protein only when DIA-NN's ``Genes``
field is exactly GFAP, S100B or UCHL1. This audit streams each full report
and records, per protein:

- rows where the gene appears alone or inside a multi-gene group
  (e.g. ``GFAP;INA``), with q < 0.01 counts, runs, protein groups, peptides
  and positive Genes.MaxLFQ values;
- rows where only the UniProt accession (P14136, P09936, P04271) appears in
  ``Protein.Ids``, with the gene annotation, protein group, peptides and
  proteotypicity DIA-NN gave those rows.

Usage: python src/pxd079127_panel_audit.py [RAW_DIR]
RAW_DIR defaults to data/raw/pxd079127 (filled by src/pxd079127_download.py).
Writes results/pxd079127/panel_audit.json.
"""
from __future__ import annotations

import json
import sys
from collections import Counter
from pathlib import Path
from typing import Any

import pandas as pd

PROJECT_DIR = Path(__file__).resolve().parents[1]
RAW = PROJECT_DIR / "data" / "raw" / "pxd079127"
OUT = PROJECT_DIR / "results" / "pxd079127" / "panel_audit.json"
TARGETS = ["GFAP", "UCHL1", "S100B"]
ACC = {"GFAP": "P14136", "UCHL1": "P09936", "S100B": "P04271"}
FILES = {"neat_plasma": "report_conventional_final_analysis.tsv",
         "magnet_ev": "report_MagNet_final_analysis.tsv"}
COLS = ["Run", "Protein.Group", "Protein.Ids", "Genes", "PG.Q.Value",
        "Q.Value", "PG.MaxLFQ", "Genes.MaxLFQ", "Stripped.Sequence", "Proteotypic"]


def _empty() -> dict[str, Any]:
    return {"rows_total": 0, "rows_single_gene": 0, "rows_multi_gene": 0,
            "rows_multi_gene_q01": 0, "rows_single_gene_q01": 0,
            "runs_multi": set(), "runs_single": set(),
            "protein_groups_multi": Counter(), "protein_groups_single": Counter(),
            "genes_strings_multi": Counter(), "peptides_multi": set(),
            "peptides_single": set(), "maxlfq_positive_multi": 0,
            "maxlfq_positive_single": 0, "proteotypic_multi": 0, "acc_rows": 0,
            "acc_runs": set(), "acc_genes": Counter(), "acc_groups": Counter(),
            "acc_peptides": set(), "acc_q01": 0, "acc_proteotypic": 0,
            "acc_in_protein_group": 0}


def _update(chunk: pd.DataFrame, stats: dict[str, dict[str, Any]]) -> None:
    genes = chunk["Genes"].fillna("")
    ids = chunk["Protein.Ids"].fillna("").str.split(";")
    for g in TARGETS:
        acc = ACC[g]
        s = stats[g]
        am = ids.map(lambda xs, acc=acc: any(x.strip().split("-")[0] == acc for x in xs))
        if am.any():
            part = chunk[am]
            s["acc_rows"] += len(part)
            s["acc_runs"].update(part["Run"].unique())
            s["acc_genes"].update(part["Genes"].value_counts().to_dict())
            s["acc_groups"].update(part["Protein.Group"].value_counts().to_dict())
            s["acc_peptides"].update(part["Stripped.Sequence"].unique())
            s["acc_q01"] += int(((part["Q.Value"] < 0.01) & (part["PG.Q.Value"] < 0.01)).sum())
            s["acc_proteotypic"] += int((part["Proteotypic"] == 1).sum())
            s["acc_in_protein_group"] += int(
                part["Protein.Group"].fillna("").str.contains(acc).sum())
        mask = genes.str.split(";").map(lambda xs, g=g: g in [x.strip() for x in xs])
        if not mask.any():
            continue
        sub = chunk[mask].copy()
        sub["n_genes"] = genes[mask].str.split(";").map(len)
        s["rows_total"] += len(sub)
        for kind, part in [("multi", sub[sub.n_genes > 1]), ("single", sub[sub.n_genes == 1])]:
            if part.empty:
                continue
            q01 = (part["Q.Value"] < 0.01) & (part["PG.Q.Value"] < 0.01)
            s[f"rows_{kind}_gene"] += len(part)
            s[f"rows_{kind}_gene_q01"] += int(q01.sum())
            s[f"runs_{kind}"].update(part["Run"].unique())
            s[f"protein_groups_{kind}"].update(part["Protein.Group"].value_counts().to_dict())
            s[f"peptides_{kind}"].update(part["Stripped.Sequence"].unique())
            s[f"maxlfq_positive_{kind}"] += int((part["Genes.MaxLFQ"] > 0).sum())
            if kind == "multi":
                s["genes_strings_multi"].update(part["Genes"].value_counts().to_dict())
                s["proteotypic_multi"] += int((part["Proteotypic"] == 1).sum())


def _summarise(g: str, s: dict[str, Any]) -> dict[str, Any]:
    return {
        "rows_total": s["rows_total"],
        "rows_single_gene": s["rows_single_gene"],
        "rows_multi_gene": s["rows_multi_gene"],
        "rows_single_gene_q01": s["rows_single_gene_q01"],
        "rows_multi_gene_q01": s["rows_multi_gene_q01"],
        "n_runs_single": len(s["runs_single"]),
        "n_runs_multi": len(s["runs_multi"]),
        "protein_groups_single": dict(s["protein_groups_single"].most_common(10)),
        "protein_groups_multi": dict(s["protein_groups_multi"].most_common(10)),
        "genes_strings_multi": dict(s["genes_strings_multi"].most_common(10)),
        "n_peptides_single": len(s["peptides_single"]),
        "n_peptides_multi": len(s["peptides_multi"]),
        "genes_maxlfq_positive_single": s["maxlfq_positive_single"],
        "genes_maxlfq_positive_multi": s["maxlfq_positive_multi"],
        "proteotypic_rows_multi": s["proteotypic_multi"],
        "accession": ACC[g],
        "accession_in_protein_ids_rows": s["acc_rows"],
        "accession_in_protein_ids_runs": len(s["acc_runs"]),
        "accession_rows_q01": s["acc_q01"],
        "accession_proteotypic_rows": s["acc_proteotypic"],
        "accession_in_protein_group_rows": s["acc_in_protein_group"],
        "accession_genes_annotation": dict(s["acc_genes"].most_common(10)),
        "accession_protein_groups": dict(s["acc_groups"].most_common(10)),
        "accession_peptides": sorted(s["acc_peptides"])[:20],
    }


def audit_report(path: Path, chunksize: int = 400_000) -> dict[str, Any]:
    stats = {g: _empty() for g in TARGETS}
    total_rows = 0
    for chunk in pd.read_csv(path, sep="\t", usecols=COLS, chunksize=chunksize,
                             dtype={"Genes": str, "Protein.Group": str, "Run": str}):
        total_rows += len(chunk)
        _update(chunk, stats)
    return {"file": path.name, "file_bytes": path.stat().st_size, "total_rows": total_rows,
            "genes": {g: _summarise(g, s) for g, s in stats.items()}}


def main(argv: list[str]) -> int:
    raw = Path(argv[0]) if argv else RAW
    result: dict[str, Any] = {"dataset": "PXD079127", "targets": TARGETS, "fractions": {}}
    for frac, fname in FILES.items():
        path = raw / fname
        if not path.exists():
            print(f"missing: {path}")
            return 1
        result["fractions"][frac] = audit_report(path)
        print(frac, "done", result["fractions"][frac]["total_rows"], flush=True)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(result, indent=2))
    print("wrote", OUT)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
