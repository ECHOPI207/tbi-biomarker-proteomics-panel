import json
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import pxd079127_panel_audit as audit  # noqa: E402


def _row(run, genes, ids, pep, proteotypic, q=0.001):
    return {"Run": run, "Protein.Group": ids, "Protein.Ids": ids, "Genes": genes,
            "PG.Q.Value": q, "Q.Value": q, "PG.MaxLFQ": 1e5, "Genes.MaxLFQ": 1e5,
            "Stripped.Sequence": pep, "Proteotypic": proteotypic}


def test_audit_separates_gene_hits_from_shared_accession_hits(tmp_path):
    rows = [
        _row("r1", "KRT8", "P05787;P14136", "LALDIEIATYR", 0),  # GFAP only by accession
        _row("r2", "GFAP;INA", "P14136;Q16352", "AAAAAAAK", 0),  # GFAP in a multi-gene group
        _row("r1", "S100B", "P04271", "AMVALIDVFHQYSGR", 1),
        _row("r2", "S100B", "P04271", "AMVALIDVFHQYSGR", 1, q=0.5),
        _row("r1", "ALB", "P02768", "LVNEVTEFAK", 1),
    ]
    p = tmp_path / "report.tsv"
    pd.DataFrame(rows).to_csv(p, sep="\t", index=False)
    res = audit.audit_report(p, chunksize=2)["genes"]
    g = res["GFAP"]
    assert g["rows_single_gene"] == 0 and g["rows_multi_gene"] == 1
    assert g["accession_in_protein_ids_rows"] == 2
    assert g["accession_genes_annotation"] == {"KRT8": 1, "GFAP;INA": 1}
    assert g["accession_proteotypic_rows"] == 0
    s = res["S100B"]
    assert s["rows_single_gene"] == 2 and s["rows_single_gene_q01"] == 1
    assert s["n_peptides_single"] == 1
    assert res["UCHL1"]["rows_total"] == 0 and res["UCHL1"]["accession_in_protein_ids_rows"] == 0


def test_main_reports_missing_reports(tmp_path):
    assert audit.main([str(tmp_path)]) == 1


def test_committed_audit_matches_documented_findings():
    r = json.loads((ROOT / "results/pxd079127/panel_audit.json").read_text())
    for frac in ("neat_plasma", "magnet_ev"):
        genes = r["fractions"][frac]["genes"]
        assert genes["GFAP"]["rows_total"] == 0
        assert genes["GFAP"]["accession_proteotypic_rows"] == 0
        assert genes["UCHL1"]["rows_total"] == 0
        assert genes["UCHL1"]["accession_in_protein_ids_rows"] == 0
    ev_s100b = r["fractions"]["magnet_ev"]["genes"]["S100B"]
    assert ev_s100b["n_peptides_single"] == 1 and ev_s100b["n_runs_single"] == 74
    assert r["fractions"]["neat_plasma"]["genes"]["S100B"]["rows_total"] == 0
