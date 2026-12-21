"""Shared modelling pieces: in-fold transformers, cross-validation, AUROC.

Everything that learns from data (imputation values, scaling, covariate
regression) is a scikit-learn transformer, so it is fitted on the training
fold only and applied to the held-out fold.
"""
from __future__ import annotations

from collections.abc import Callable

import numpy as np
from joblib import Parallel, delayed
from sklearn.base import BaseEstimator, TransformerMixin
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold


class HalfMinImputer(BaseEstimator, TransformerMixin):
    """Left-censored imputation for MNAR proteomics data.

    A protein that was not detected in a run is most often below the
    detection limit, so the missing value is replaced by the protein's
    minimum observed value minus ``shift`` (log2 scale; 1.0 = half the
    minimum intensity). The minimum is learnt on the training fold.
    Features never observed in training get the global training minimum
    minus ``shift``.
    """

    def __init__(self, shift: float = 1.0):
        self.shift = shift

    def fit(self, X, y=None):
        X = np.asarray(X, dtype=float)
        col_min = np.nanmin(np.where(np.isnan(X), np.inf, X), axis=0)
        global_min = np.nanmin(X) if np.isfinite(np.nanmin(X)) else 0.0
        col_min = np.where(np.isfinite(col_min), col_min, global_min)
        self.fill_ = col_min - self.shift
        return self

    def transform(self, X):
        X = np.array(X, dtype=float, copy=True)
        rows, cols = np.where(np.isnan(X))
        X[rows, cols] = self.fill_[cols]
        return X


class DetectionIndicator(BaseEstimator, TransformerMixin):
    """Append one 0/1 column per feature: 1 if the value was observed."""

    def fit(self, X, y=None):
        return self

    def transform(self, X):
        X = np.asarray(X, dtype=float)
        return np.hstack([X, (~np.isnan(X)).astype(float)])


class CovariateResidualizer(BaseEstimator, TransformerMixin):
    """Remove covariate effects from every feature, fitted in-fold.

    The first ``n_covariates`` columns of X are covariates (for example
    sample depth and run order). On the training fold each remaining
    feature is regressed on them by least squares; the transform returns
    the residuals and drops the covariates, so a downstream classifier only
    sees what the covariates do not explain. Expects no missing values
    (put an imputer first).
    """

    def __init__(self, n_covariates: int = 1):
        self.n_covariates = n_covariates

    def _design(self, C):
        return np.hstack([np.ones((C.shape[0], 1)), C])

    def fit(self, X, y=None):
        X = np.asarray(X, dtype=float)
        C, F = X[:, : self.n_covariates], X[:, self.n_covariates :]
        self.coef_, *_ = np.linalg.lstsq(self._design(C), F, rcond=None)
        return self

    def transform(self, X):
        X = np.asarray(X, dtype=float)
        C, F = X[:, : self.n_covariates], X[:, self.n_covariates :]
        return F - self._design(C) @ self.coef_


def auroc(y, s) -> float:
    return float(roc_auc_score(y, s))


def oriented_auroc(y, s) -> float:
    """Discrimination regardless of direction: max(AUROC, 1 - AUROC)."""
    a = auroc(y, s)
    return max(a, 1.0 - a)


def oof_scores(X, y, make_model: Callable, n_splits: int = 5, seed: int = 0):
    skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=seed)
    oof = np.full(len(y), np.nan)
    for tr, te in skf.split(X, y):
        model = make_model()
        model.fit(X[tr], y[tr])
        oof[te] = model.predict_proba(X[te])[:, 1]
    return oof


def repeated_cv_auroc(X, y, make_model: Callable, n_repeats: int = 10,
                      n_splits: int = 5, seed: int = 20261221,
                      n_jobs: int = -1) -> dict:
    """Out-of-fold AUROC over several random fold partitions."""
    aucs = Parallel(n_jobs=n_jobs)(
        delayed(lambda r: auroc(y, oof_scores(X, y, make_model, n_splits, seed + r)))(r)
        for r in range(n_repeats))
    return {"mean": float(np.mean(aucs)), "sd": float(np.std(aucs, ddof=1))
            if n_repeats > 1 else 0.0, "min": float(np.min(aucs)),
            "max": float(np.max(aucs)), "n_repeats": n_repeats}


def permutation_test_auroc(X, y, make_model: Callable, observed: float,
                           n_perm: int = 200, n_splits: int = 5,
                           seed: int = 20261221, n_jobs: int = -1) -> dict:
    """Label-permutation null for the whole CV pipeline.

    Each permutation reruns the full pipeline (imputation, scaling,
    covariate removal, model) on shuffled labels, so any leakage in the
    pipeline would show up as a null distribution centred above 0.5.
    """
    rng = np.random.default_rng(seed)
    perms = [rng.permutation(y) for _ in range(n_perm)]

    def one(i: int) -> float:
        return auroc(perms[i], oof_scores(X, perms[i], make_model, n_splits, seed + i))

    null_arr = np.array(Parallel(n_jobs=n_jobs)(delayed(one)(i) for i in range(n_perm)))
    return {"n_perm": n_perm, "null_mean": float(null_arr.mean()),
            "null_95th": float(np.percentile(null_arr, 95)),
            "p_value": float((1 + (null_arr >= observed).sum()) / (n_perm + 1))}


def bootstrap_auroc_ci(y, s, n_boot: int = 2000, seed: int = 20261221):
    rng = np.random.default_rng(seed)
    idx = np.arange(len(y))
    aucs = []
    for _ in range(n_boot):
        draw = rng.choice(idx, size=len(idx), replace=True)
        if len(np.unique(y[draw])) < 2:
            continue
        aucs.append(roc_auc_score(y[draw], s[draw]))
    return float(np.percentile(aucs, 2.5)), float(np.percentile(aucs, 97.5))


class DetectionFilter(BaseEstimator, TransformerMixin):
    """Keep features observed in at least ``min_frac`` of training rows.

    Fitted in-fold, so the feature set never sees held-out samples.
    Fully observed columns (such as covariates placed first) always pass
    and keep their position.
    """

    def __init__(self, min_frac: float = 0.5):
        self.min_frac = min_frac

    def fit(self, X, y=None):
        X = np.asarray(X, dtype=float)
        self.keep_ = (~np.isnan(X)).mean(axis=0) >= self.min_frac
        return self

    def transform(self, X):
        return np.asarray(X, dtype=float)[:, self.keep_]
