"""Audit the PXD079127 DIA-NN reports for any trace of the panel proteins.

The prepared matrices count a panel protein only when DIA-NN's ``Genes``
field is exactly GFAP, S100B or UCHL1. This script streams a full report
and also counts rows where a panel protein appears

- inside a multi-gene protein group (e.g. ``GFAP;INA``), or
- only by UniProt accession in ``Protein.Ids`` (P14136, P04271, P09936),

and reports how many of those rows pass run-specific (Q.Value, PG.Q.Value)
and experiment-wide (Lib.Q.Value / Lib.PG.Q.Value, Global.Q.Value /
Global.PG.Q.Value, GG.Q.Value) filters, whichever columns the report has.

Usage: python src/pxd079127_panel_audit.py data/raw/pxd079127/report_*.tsv
Writes results/pxd079127/panel_audit_<report>.json. Needs the raw reports
(about 1 GB and 2.9 GB, downloaded by src/pxd079127_download.py).
"""
from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

import pandas as pd

PROJECT_DIR = Path(__file__).resolve().parents[1]
OUT_DIR = PROJECT_DIR / "results" / "pxd079127"
PANEL_ACCESSIONS = {"GFAP": "P14136", "S100B": "P04271", "UCHL1": "P09936"}
FILTERS = {
    "run_specific": ["Q.Value", "PG.Q.Value"],
    "library": ["Lib.Q.Value", "Lib.PG.Q.Value"],
    "global": ["Global.Q.Value", "Global.PG.Q.Value"],
    "gene_group": ["Q.Value", "GG.Q.Value"],
}


def _hits(chunk: pd.DataFrame, gene: str, acc: str) -> pd.DataFrame:
    genes = chunk["Genes"].fillna("").astype(str).str.split(";")
    ids = chunk["Protein.Ids"].fillna("").astype(str).str.split(";")
    in_genes = genes.map(lambda g: gene in g)
    in_ids = ids.map(lambda i: any(x.split("-")[0] == acc for x in i))
    out = chunk[in_genes | in_ids].copy()
    out["exact_gene"] = out["Genes"].astype(str) == gene
    return out


def audit(report: Path, chunksize: int = 500_000) -> dict:
    header = pd.read_csv(report, sep="\t", nrows=0).columns.tolist()
    use = [c for c in ["Run", "Genes", "Protein.Ids", "Protein.Group"]
           + sorted({c for cols in FILTERS.values() for c in cols}) if c in header]
    result: dict = {"report": report.name, "columns_present": use,
                    "filters_available": {k: all(c in header for c in v)
                                          for k, v in FILTERS.items()},
                    "panel": {}}
    hits: dict[str, list[pd.DataFrame]] = {g: [] for g in PANEL_ACCESSIONS}
    for chunk in pd.read_csv(report, sep="\t", usecols=use, chunksize=chunksize,
                             low_memory=False):
        for gene, acc in PANEL_ACCESSIONS.items():
            h = _hits(chunk, gene, acc)
            if len(h):
                hits[gene].append(h)
    for gene, parts in hits.items():
        h = pd.concat(parts) if parts else pd.DataFrame(columns=use + ["exact_gene"])
        entry: dict[str, Any] = {"rows_any_mention": int(len(h)),
                 "rows_exact_gene": int(h["exact_gene"].sum()) if len(h) else 0,
                 "rows_in_multi_gene_groups": int((~h["exact_gene"]).sum()) if len(h) else 0,
                 "protein_groups": sorted(h["Protein.Group"].astype(str).unique().tolist())
                 if "Protein.Group" in h else [],
                 "runs_any_mention": int(h["Run"].nunique()) if len(h) else 0,
                 "rows_passing": {}}
        for name, cols in FILTERS.items():
            if all(c in h.columns for c in cols):
                ok = (h[cols] < 0.01).all(axis=1) if len(h) else pd.Series(dtype=bool)
                entry["rows_passing"][name] = int(ok.sum())
                entry.setdefault("runs_passing", {})[name] = (
                    int(h.loc[ok, "Run"].nunique()) if len(h) else 0)
        result["panel"][gene] = entry
    return result


def main(argv: list[str]) -> int:
    if not argv:
        print(__doc__)
        return 2
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for arg in argv:
        report = Path(arg)
        res = audit(report)
        out = OUT_DIR / f"panel_audit_{report.stem}.json"
        out.write_text(json.dumps(res, indent=2))
        print(json.dumps(res, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
