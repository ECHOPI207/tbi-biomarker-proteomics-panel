import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from pxd079127_panel_audit import audit  # noqa: E402


def test_audit_finds_multi_gene_and_accession_only_rows(tmp_path):
    rows = [
        {"Run": "r1", "Genes": "GFAP;INA", "Protein.Ids": "P14136;Q16352",
         "Protein.Group": "P14136;Q16352", "Q.Value": 0.001, "PG.Q.Value": 0.001,
         "Lib.Q.Value": 0.001, "Lib.PG.Q.Value": 0.02},
        {"Run": "r2", "Genes": "", "Protein.Ids": "P09936-2", "Protein.Group": "P09936-2",
         "Q.Value": 0.001, "PG.Q.Value": 0.001, "Lib.Q.Value": 0.001,
         "Lib.PG.Q.Value": 0.001},
        {"Run": "r1", "Genes": "ALB", "Protein.Ids": "P02768", "Protein.Group": "P02768",
         "Q.Value": 0.001, "PG.Q.Value": 0.001, "Lib.Q.Value": 0.001,
         "Lib.PG.Q.Value": 0.001},
    ]
    p = tmp_path / "report.tsv"
    pd.DataFrame(rows).to_csv(p, sep="\t", index=False)
    res = audit(p, chunksize=2)
    gfap, uchl1, s100b = (res["panel"][g] for g in ("GFAP", "UCHL1", "S100B"))
    assert gfap["rows_in_multi_gene_groups"] == 1 and gfap["rows_exact_gene"] == 0
    assert gfap["rows_passing"]["run_specific"] == 1
    assert gfap["rows_passing"]["library"] == 0
    assert uchl1["rows_any_mention"] == 1
    assert s100b["rows_any_mention"] == 0
    assert res["filters_available"]["global"] is False
