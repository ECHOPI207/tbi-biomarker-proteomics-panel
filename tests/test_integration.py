"""End-to-end runs of each pipeline stage, writing into a temporary folder.

The PXD079127 contrast runs on the committed neat-plasma matrix with few
repeats and no permutations; the CSF stage runs on the committed TMT matrix
with a synthetic channel map (the real map is not in the repository), so
these tests check the code paths, not the published numbers.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import analysis  # noqa: E402
import pxd035289_longitudinal as L  # noqa: E402
import pxd079127_analysis as A  # noqa: E402
import pxd079127_prepare as P  # noqa: E402


def test_pxd079127_contrast_end_to_end(tmp_path, monkeypatch):
    monkeypatch.setattr(A, "N_REPEATS", 2)
    monkeypatch.setattr(A, "N_PERM", 2)
    monkeypatch.setattr(A, "BASE", tmp_path)
    out = A.analyse_fraction("neat", "neat plasma")
    c = out["contrasts"]["tbi_pt_vs_pt"]
    assert c["n_pos"] == 29 and c["n_neg"] == 30
    assert c["n_significant_fdr05_welch"] == 2
    for name in ["depth_only", "depth_and_run_order", "full_proteome_elasticnet",
                 "full_proteome_beyond_depth_run_order", "majority_class"]:
        assert name in c["models"]
    assert "permutation" in c["models"]["full_proteome_elasticnet"]
    assert (tmp_path / "neat" / "figures" / "depth_vs_run_order.png").exists()
    perf = pd.read_csv(tmp_path / "neat" / "model_performance_tbi_pt_vs_pt.csv")
    assert perf["auroc"].between(0, 1).all()


def _synthetic_map(path: Path) -> None:
    """Controls and day 0 in Sets 1-3, later days in Sets 4-10, like the study."""
    rows = []
    pid = 0
    for s in range(1, 11):
        rows.append({"set": f"Set {s}", "channel": "126", "label": "pool", "sample_id": "",
                     "group": "", "day": "", "sex_pt_info": "",
                     "role": "pooled_internal_reference"})
        for ch in list(L.CHANNEL_INDEX)[1:]:
            if s <= 3:
                grp, day = ("Control", "") if pid % 2 == 0 else ("TBI", "D0")
            else:
                grp, day = "TBI", f"D{[1, 2, 4, 7, 10][(s + pid) % 5]}"
            rows.append({"set": f"Set {s}", "channel": ch, "label": "",
                         "sample_id": str(pid % 25), "group": grp, "day": day,
                         "sex_pt_info": "", "role": "sample"})
            pid += 1
    pd.DataFrame(rows).to_csv(path, index=False)


def test_csf_longitudinal_end_to_end(tmp_path):
    m = tmp_path / "map.csv"
    _synthetic_map(m)
    s = L.run(m, out_dir=tmp_path / "out", n_boot=20)
    assert set(s["normalisations"]) == {"reference_ratio", "channel_median_centred"}
    rr = s["normalisations"]["reference_ratio"]
    assert len(rr["panel_day_vs_control"]) == 18
    assert set(rr["decay_to_control"]["fits"]) == set(L.PANEL)
    assert (tmp_path / "out" / "figures" / "panel_trajectories_reference_ratio.png").exists()
    # nothing per-sample is written
    for f in (tmp_path / "out").glob("*.csv"):
        assert "patient" not in pd.read_csv(f).columns


def test_csf_descriptive_and_skip_without_map(tmp_path, monkeypatch):
    monkeypatch.setattr(analysis, "RESULTS", tmp_path)
    monkeypatch.setattr(analysis, "FIGURES", tmp_path / "figures")
    monkeypatch.setenv("TBI_CSF_CHANNEL_MAP", str(tmp_path / "absent.csv"))
    (tmp_path / "channel_qc.csv").write_text(
        (ROOT / "results/channel_qc.csv").read_text())
    assert analysis.main() == 0
    summary = (tmp_path / "analysis_summary.json").read_text()
    assert "SKIPPED" in summary


def test_dia_nn_report_to_matrix(tmp_path, monkeypatch):
    monkeypatch.setattr(P, "RESULTS", tmp_path / "res")
    monkeypatch.setattr(P, "PROC_DIR", tmp_path)
    runs = [f"20250919_SP_60SPD_X_conv_p{p}_S1-A{p}_1_{8800 + p}" for p in (1, 2, 3, 4)]
    rng = np.random.default_rng(0)
    rows = []
    for r in runs:
        for gene in ["ALB", "APOA1", "S100B"]:
            for _prec in range(2):
                q = 0.001 if not (gene == "S100B" and r.endswith("8804")) else 0.5
                v = float(rng.uniform(1e5, 1e6))
                rows.append({"Run": r, "Protein.Group": gene, "Protein.Ids": gene,
                             "Genes": gene, "PG.Q.Value": q, "Q.Value": q,
                             "PG.MaxLFQ": v, "Genes.MaxLFQ": v, "Genes.Normalised": v,
                             "PG.Normalised": v})
    rep = tmp_path / "report_conventional_final_analysis.tsv"
    pd.DataFrame(rows).to_csv(rep, sep="\t", index=False)
    grouping = pd.DataFrame({"Sample name": ["Norm_" + r for r in runs[:3]],
                             "Group": ["TBI", "PT", "TBI_PT"]})
    gfile = tmp_path / "grouping.txt"
    grouping.to_csv(gfile, sep="\t", index=False)
    section = P.build_fraction(rep, P.parse_grouping(gfile), "neat")
    assert section["matrix_patients"] == 3
    assert section["runs_in_report_not_in_grouping"] == 1
    assert section["panel_rows_in_unfiltered_report"]["S100B"] == 8
    mat = pd.read_csv(tmp_path / "pxd079127_neat_log2_maxlfq.csv")
    assert {"ALB", "APOA1", "S100B"} <= set(mat.columns)


@pytest.mark.parametrize("bad", ["no_pattern_here"])
def test_run_metadata_rejects_unexpected_names(tmp_path, bad):
    f = tmp_path / "g.txt"
    pd.DataFrame({"Sample name": [bad], "Group": ["PT"]}).to_csv(f, sep="\t", index=False)
    with pytest.raises(ValueError):
        A.run_metadata(f)


def test_tmt_prepare_from_protein_groups(tmp_path, monkeypatch):
    import prepare

    raw = tmp_path / "txt"
    raw.mkdir()
    rng = np.random.default_rng(1)
    cols = [f"Reporter intensity corrected {c} Set{s}" for s in (1, 2) for c in range(1, 12)]
    rows = []
    for i, gene in enumerate(["GFAP", "S100B", "UCHL1", "ALB", "REV", "CON"]):
        row = {"Protein IDs": f"P{i}", "Gene names": gene, "Protein names": gene,
               "Reverse": "+" if gene == "REV" else "",
               "Potential contaminant": "+" if gene == "CON" else "",
               "Only identified by site": "", "Peptides": 3}
        row.update({c: float(rng.uniform(1e4, 1e6)) for c in cols})
        rows.append(row)
    pd.DataFrame(rows).to_csv(raw / "proteinGroups.csv", index=False)
    monkeypatch.setattr(prepare, "RAW_TXT", raw)
    monkeypatch.setattr(prepare, "PROC_DIR", tmp_path / "proc")
    monkeypatch.setattr(prepare, "RESULTS", tmp_path / "res")
    assert prepare.main() == 0
    out = pd.read_csv(tmp_path / "proc" / "log2_tmt_normalised.csv")
    assert set(out["gene"]) == {"GFAP", "S100B", "UCHL1", "ALB"}
    reps = [c for c in out.columns if c.startswith("Reporter")]
    assert np.allclose(out[reps].median(), 0.0)  # per-channel median centring
