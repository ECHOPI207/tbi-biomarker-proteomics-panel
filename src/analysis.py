"""Analysis for PXD035289.

Two layers:
1. Descriptive (needs no sample labels): channel PCA, panel-protein
   distributions across channels, quantification completeness.
2. Supervised (src/pxd035289_longitudinal.py): runs when the TMT channel
   map is present locally (data/private/, not committed). Labels are never
   inferred from expression data.

Also holds small shared helpers (BH-FDR, ECE, grouped evaluation).
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold

PROJECT_DIR = Path(__file__).resolve().parents[1]
PROC_DIR = PROJECT_DIR / "data" / "processed"
RESULTS = PROJECT_DIR / "results"
FIGURES = RESULTS / "figures"
PANEL = ["GFAP", "S100B", "UCHL1"]
RNG = np.random.default_rng(20261203)
DEFAULT_MAP = PROJECT_DIR / "data" / "private" / "PXD035289_TMT_channel_map_clean.csv"


def bh_fdr(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order] * n / (np.arange(n) + 1)
    q = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.clip(q, 0, 1)
    return out


def descriptive(mat: pd.DataFrame, qc: pd.DataFrame) -> dict:
    channels = [c for c in mat.columns if c.startswith("Reporter")]
    X = mat.set_index(["protein_ids", "gene"])[channels]
    # PCA on proteins quantified in >=90% of channels; remaining gaps median-
    # imputed per protein (descriptive visualisation only, never for testing)
    keep = X.notna().mean(axis=1) >= 0.9
    complete = X.loc[keep].T.fillna(X.loc[keep].median(axis=1)).T
    pca = PCA(n_components=5, random_state=0).fit(complete.T.values)
    scores = pca.transform(complete.T.values)
    pc = pd.DataFrame({"column": channels,
                       "PC1": scores[:, 0], "PC2": scores[:, 1]})
    pc = pc.merge(qc[["column", "plex", "channel", "near_empty_lt1pct_median_total"]],
                  on="column")
    pc.to_csv(RESULTS / "channel_pca.csv", index=False)

    fig, ax = plt.subplots(figsize=(7, 5))
    for plex, g in pc.groupby("plex"):
        ax.scatter(g["PC1"], g["PC2"], label=plex, s=45)
    ax.set_xlabel(f"PC1 ({pca.explained_variance_ratio_[0]:.1%} variance)")
    ax.set_ylabel(f"PC2 ({pca.explained_variance_ratio_[1]:.1%} variance)")
    ax.set_title("PXD035289 TMT channels (unannotated; colour = TMT set)")
    ax.legend(fontsize=7, ncol=2)
    fig.tight_layout()
    fig.savefig(FIGURES / "channel_pca.png", dpi=200)
    plt.close(fig)

    panel_rows = []
    for g in PANEL:
        sub = X.loc[X.index.get_level_values("gene").str.upper() == g]
        if sub.empty:
            panel_rows.append({"gene": g, "present": False})
            continue
        v = sub.iloc[0].dropna()
        panel_rows.append({"gene": g, "present": True,
                           "channels_quantified": int(len(v)),
                           "median_log2_norm": float(v.median()),
                           "iqr_log2_norm": float(v.quantile(0.75) - v.quantile(0.25)),
                           "min_log2_norm": float(v.min()),
                           "max_log2_norm": float(v.max())})
    pd.DataFrame(panel_rows).to_csv(RESULTS / "panel_descriptive.csv", index=False)

    fig, axes = plt.subplots(1, 3, figsize=(11, 3.6), sharey=True)
    for ax, g in zip(axes, PANEL, strict=True):
        sub = X.loc[X.index.get_level_values("gene").str.upper() == g]
        if not sub.empty:
            v = sub.iloc[0].dropna().values
            ax.hist(v, bins=20, color="#5e17eb", alpha=0.8)
        ax.set_title(g)
        ax.set_xlabel("log2 TMT intensity (channel-median centred)")
    fig.tight_layout()
    fig.savefig(FIGURES / "panel_distributions.png", dpi=200)
    plt.close(fig)

    return {"n_proteins_complete_case_pca": int(len(complete)),
            "pc1_variance": float(pca.explained_variance_ratio_[0]),
            "pc2_variance": float(pca.explained_variance_ratio_[1]),
            "panel": panel_rows}


def cluster_bootstrap_auroc(y, s, groups, n_boot=1000):
    patients = np.unique(groups)
    idx_by_pat = {p: np.where(groups == p)[0] for p in patients}
    aucs = []
    for _ in range(n_boot):
        draw = RNG.choice(patients, size=len(patients), replace=True)
        idx = np.concatenate([idx_by_pat[p] for p in draw])
        if len(np.unique(y[idx])) < 2:
            continue
        aucs.append(roc_auc_score(y[idx], s[idx]))
    aucs = np.array(aucs)
    return float(np.percentile(aucs, 2.5)), float(np.percentile(aucs, 97.5))


def ece(y, p, bins=10):
    edges = np.linspace(0, 1, bins + 1)
    total = 0.0
    for i in range(bins):
        m = (p >= edges[i]) & (p <= edges[i + 1] if i == bins - 1 else p < edges[i + 1])
        if m.sum():
            total += m.mean() * abs(y[m].mean() - p[m].mean())
    return float(total)


def evaluate_model(X, y, groups, make_model, n_splits=5):
    gkf = GroupKFold(n_splits=n_splits)
    oof = np.full(len(y), np.nan)
    for tr, te in gkf.split(X, y, groups):
        model = make_model()
        model.fit(X[tr], y[tr])
        oof[te] = model.predict_proba(X[te])[:, 1]
    auc = roc_auc_score(y, oof)
    lo, hi = cluster_bootstrap_auroc(y, oof, groups)
    pred = (oof >= 0.5).astype(int)
    sens = float(((pred == 1) & (y == 1)).sum() / max((y == 1).sum(), 1))
    spec = float(((pred == 0) & (y == 0)).sum() / max((y == 0).sum(), 1))
    return {"auroc": float(auc), "auroc_ci95": [lo, hi], "sensitivity@0.5": sens,
            "specificity@0.5": spec, "ece": ece(y, oof), "oof": oof}


def main() -> int:
    FIGURES.mkdir(parents=True, exist_ok=True)
    mat = pd.read_csv(PROC_DIR / "log2_tmt_normalised.csv")
    qc = pd.read_csv(RESULTS / "channel_qc.csv")
    out = {"descriptive": descriptive(mat, qc)}
    map_path = Path(os.environ.get("TBI_CSF_CHANNEL_MAP", DEFAULT_MAP))
    if map_path.exists():
        import pxd035289_longitudinal

        pxd035289_longitudinal.run(map_path)
        out["supervised"] = {"status": "run",
                             "results": "results/pxd035289/analysis_summary.json"}
    else:
        out["supervised"] = {
            "status": "SKIPPED: channel map not present on this machine",
            "reason": ("The TMT channel-to-sample map for PXD035289 is not in the "
                       "public deposition. It was provided by the study team on "
                       "request and holds per-patient study IDs, so it is kept out "
                       "of this repository. Aggregate results computed with it are "
                       "committed under results/pxd035289/."),
            "unblock": ("Place the map at data/private/PXD035289_TMT_channel_map_clean.csv "
                        "(or set TBI_CSF_CHANNEL_MAP) and rerun run_all.py."),
        }
    (RESULTS / "analysis_summary.json").write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
