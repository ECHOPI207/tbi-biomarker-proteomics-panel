"""Re-derives the PXD079127 design checks from the committed matrices."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import pxd079127_analysis as A  # noqa: E402


@pytest.fixture(scope="module", params=["neat", "ev"])
def frac(request):
    tag = request.param
    mat = pd.read_csv(ROOT / f"data/processed/pxd079127_{tag}_log2_maxlfq.csv")
    cov = A.add_covariates(mat, A.run_metadata(A.GROUPING[tag]))
    return tag, mat, cov


def test_run_metadata_parses_every_run():
    meta = A.run_metadata(A.GROUPING["neat"])
    assert len(meta) == 106 and meta["patient"].is_unique
    assert set(meta["plate"]) == {"S1", "S2"}
    assert meta["run_number"].between(8000, 9000).all()


def test_healthy_fully_confounded_with_plate(frac):
    _, _, cov = frac
    tab = pd.crosstab(cov["group"], cov["plate"])
    assert tab.loc["Healthy", "S1"] == 0
    assert (tab.drop("Healthy")["S2"] == 0).all()


def _sub(mat, cov, pos, neg):
    keep = mat["group"].isin(pos + neg).values
    m, c = mat[keep].reset_index(drop=True), cov[keep].reset_index(drop=True)
    return m, c, m["group"].isin(pos).astype(int).values


def test_depth_alone_separates_isolated_tbi_from_polytrauma(frac):
    tag, mat, cov = frac
    _, c, y = _sub(mat, cov, ["TBI"], ["PT"])
    floor = {"neat": 0.85, "ev": 0.75}[tag]
    assert A.oriented_auroc(y, c["depth"].values) >= floor
    assert np.median(c.loc[y == 1, "depth"]) < np.median(c.loc[y == 0, "depth"])


def test_run_order_separates_tbi_pt_from_pt(frac):
    _, mat, cov = frac
    _, c, y = _sub(mat, cov, ["TBI_PT"], ["PT"])
    assert A.oriented_auroc(y, c["run_number"].values) > 0.8


def test_welch_counts_reproduce_and_covariates_remove_most(frac):
    tag, mat, cov = frac
    m, c, y = _sub(mat, cov, ["TBI"], ["PT"])
    X = m.drop(columns=["patient", "group"])
    da = A.differential(X, y, c[["depth", "run_order_rank"]].values.astype(float))
    welch = int((da["padj_welch_bh"] < 0.05).sum())
    adjusted = int((da["padj_adjusted_bh"] < 0.05).sum())
    assert welch == {"neat": 90, "ev": 824}[tag]
    assert adjusted == {"neat": 3, "ev": 521}[tag]


def test_matched_injury_contrast_has_almost_no_signal(frac):
    tag, mat, cov = frac
    m, c, y = _sub(mat, cov, ["TBI_PT"], ["PT"])
    da = A.differential(m.drop(columns=["patient", "group"]), y,
                        c[["depth", "run_order_rank"]].values.astype(float))
    assert (da["padj_welch_bh"] < 0.05).sum() <= 5


def test_ols_group_p_recovers_effect():
    rng = np.random.default_rng(0)
    g = np.repeat([0.0, 1.0], 40)
    C = rng.normal(size=(80, 2))
    v = 2 * g + C[:, 0] + rng.normal(scale=0.5, size=80)
    beta, p = A._ols_group_p(v, g, C)
    assert abs(beta - 2) < 0.4 and p < 1e-6
