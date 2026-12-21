import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from sklearn.linear_model import LogisticRegression  # noqa: E402
from sklearn.model_selection import GroupKFold  # noqa: E402
from sklearn.pipeline import Pipeline  # noqa: E402
from sklearn.preprocessing import StandardScaler  # noqa: E402

from analysis import bh_fdr, evaluate_model  # noqa: E402


@pytest.fixture(scope="module")
def mat():
    return pd.read_csv(ROOT / "data/processed/log2_tmt_normalised.csv")


@pytest.fixture(scope="module")
def qc():
    return pd.read_csv(ROOT / "results/channel_qc.csv")


@pytest.fixture(scope="module")
def prep():
    return json.loads((ROOT / "results/prepare_report.json").read_text())


def test_channel_count_is_110(qc):
    assert len(qc) == 110


def test_ten_plexes_eleven_channels(qc):
    assert qc["plex"].nunique() == 10
    assert set(qc["channel"].unique()) == set(range(1, 12))


def test_filters_removed_rows(prep):
    assert prep["rows_after_filters"] < prep["rows_raw"]
    assert prep["removed_reverse"] > 0


def test_panel_genes_present(mat):
    genes = set(mat["gene"].astype(str).str.upper())
    for g in ["GFAP", "S100B", "UCHL1"]:
        assert g in genes


def test_panel_quantified_in_most_channels(prep):
    for g in ["GFAP", "S100B", "UCHL1"]:
        assert prep[f"{g}_channels_quantified"] >= 100


def test_near_empty_channels_flagged(qc):
    assert qc["near_empty_lt1pct_median_total"].sum() >= 5


def test_log2_values_plausible(mat):
    vals = mat.drop(columns=["protein_ids", "gene", "protein_names"]).values
    finite = vals[np.isfinite(vals)]
    assert finite.min() > -30 and finite.max() < 40


def test_plex_centring_applied(mat):
    cols = [c for c in mat.columns if c.startswith("Reporter")]
    # channel-median centring leaves each TMT set block centred near 0
    for plex in ["Set1", "Set5", "Set10"]:
        pc = [c for c in cols if c.endswith(plex)]
        assert abs(mat[pc].median().median()) < 1.5


def test_bh_fdr_monotone_and_bounded():
    p = np.array([0.001, 0.01, 0.04, 0.2, 0.9])
    q = bh_fdr(p)
    assert np.all((q >= 0) & (q <= 1))
    assert np.all(np.diff(q) >= -1e-12)


def test_groupkfold_no_patient_leakage():
    rng = np.random.default_rng(0)
    groups = np.repeat(np.arange(27), 3)
    y = (groups % 2).astype(int)
    X = rng.normal(size=(len(y), 3))
    for tr, te in GroupKFold(5).split(X, y, groups):
        assert not (set(groups[tr]) & set(groups[te]))


def test_evaluate_model_auroc_bounds():
    rng = np.random.default_rng(1)
    groups = np.repeat(np.arange(20), 4)
    y = (groups % 2).astype(int)
    X = rng.normal(size=(len(y), 3)) + y[:, None]
    res = evaluate_model(X, y, groups,
                         lambda: Pipeline([("sc", StandardScaler()),
                                           ("lr", LogisticRegression(max_iter=1000))]))
    assert 0.0 <= res["auroc"] <= 1.0
    lo, hi = res["auroc_ci95"]
    assert 0.0 <= lo <= hi <= 1.0


def test_supervised_status_recorded():
    summary = json.loads((ROOT / "results/analysis_summary.json").read_text())
    assert summary["supervised"]["status"] in {"run"} or \
        summary["supervised"]["status"].startswith("SKIPPED")


def test_channel_map_is_not_committed():
    tracked = (ROOT / ".gitignore").read_text()
    assert "data/private/" in tracked
