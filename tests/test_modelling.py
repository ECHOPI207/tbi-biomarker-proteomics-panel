import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from sklearn.linear_model import LogisticRegression  # noqa: E402
from sklearn.pipeline import Pipeline  # noqa: E402
from sklearn.preprocessing import StandardScaler  # noqa: E402

from modelling import (  # noqa: E402
    CovariateResidualizer,
    DetectionFilter,
    DetectionIndicator,
    HalfMinImputer,
    oriented_auroc,
    permutation_test_auroc,
    repeated_cv_auroc,
)


def test_halfmin_learns_from_training_rows_only():
    train = np.array([[4.0, np.nan], [6.0, 2.0]])
    test = np.array([[np.nan, np.nan], [1.0, 9.0]])
    imp = HalfMinImputer(shift=1.0).fit(train)
    out = imp.transform(test)
    assert out[0, 0] == 3.0 and out[0, 1] == 1.0
    assert out[1, 0] == 1.0 and out[1, 1] == 9.0


def test_halfmin_unseen_feature_gets_global_min():
    train = np.array([[4.0, np.nan], [6.0, np.nan]])
    out = HalfMinImputer().fit(train).transform(np.array([[np.nan, np.nan]]))
    assert out[0, 1] == 3.0


def test_detection_indicator_appends_flags():
    X = np.array([[1.0, np.nan]])
    out = DetectionIndicator().fit_transform(X)
    assert out.shape == (1, 4)
    assert list(out[0, 2:]) == [1.0, 0.0]


def test_detection_filter_keeps_complete_covariates_first():
    X = np.array([[1.0, np.nan, 2.0], [2.0, np.nan, np.nan], [3.0, 1.0, 1.0]])
    f = DetectionFilter(0.5).fit(X)
    assert list(f.keep_) == [True, False, True]


def test_residualizer_removes_linear_covariate_effect():
    rng = np.random.default_rng(0)
    c = rng.normal(size=200)
    f = 3 * c + rng.normal(scale=0.01, size=200)
    r = CovariateResidualizer(1).fit_transform(np.column_stack([c, f]))
    assert r.shape == (200, 1)
    assert abs(np.corrcoef(c, r[:, 0])[0, 1]) < 0.05


def test_oriented_auroc_is_direction_free():
    y = np.array([0, 0, 1, 1])
    assert oriented_auroc(y, np.array([4, 3, 2, 1])) == 1.0


def _lr():
    return Pipeline([("sc", StandardScaler()), ("lr", LogisticRegression(max_iter=500))])


def test_permutation_null_centred_near_half_for_noise():
    rng = np.random.default_rng(1)
    X = rng.normal(size=(60, 5))
    y = np.repeat([0, 1], 30)
    res = permutation_test_auroc(X, y, _lr, observed=0.5, n_perm=30, n_jobs=1)
    assert 0.35 < res["null_mean"] < 0.65
    assert 0 < res["p_value"] <= 1


def test_permutation_detects_real_signal():
    rng = np.random.default_rng(2)
    y = np.repeat([0, 1], 30)
    X = rng.normal(size=(60, 3)) + 1.5 * y[:, None]
    res = permutation_test_auroc(X, y, _lr, observed=0.95, n_perm=30, n_jobs=1)
    assert res["p_value"] < 0.05


def test_repeated_cv_reports_spread():
    rng = np.random.default_rng(3)
    y = np.repeat([0, 1], 25)
    X = rng.normal(size=(50, 2)) + y[:, None]
    res = repeated_cv_auroc(X, y, _lr, n_repeats=3, n_jobs=1)
    assert res["n_repeats"] == 3 and res["min"] <= res["mean"] <= res["max"]


@pytest.mark.parametrize("shift", [0.5, 1.0, 2.0])
def test_halfmin_shift_is_applied(shift):
    out = HalfMinImputer(shift=shift).fit(np.array([[5.0], [7.0]])).transform(
        np.array([[np.nan]]))
    assert out[0, 0] == 5.0 - shift
