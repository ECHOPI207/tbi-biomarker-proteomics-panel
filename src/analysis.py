"""Analysis for PXD035289.

Two layers:
1. Descriptive (runs now): channel PCA, panel-protein distributions across
   channels, quantification completeness. These need no sample labels.
2. Supervised (differential abundance, GFAP/S100B/UCHL1 panel classifier with
   patient-grouped CV, persistence test): requires
   data/processed/sample_annotation.csv with columns
   column,patient,group,day  (group in {TBI, control}; day in {0,1,2,4,7,10}
   for TBI rows). That mapping is not published for PXD035289; until a
   channel map becomes available, this layer stops with an explicit message
   rather than inferring labels from the expression data (which would make
   any classifier evaluation circular).
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.decomposition import PCA
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score, roc_curve
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

PROJECT_DIR = Path(__file__).resolve().parents[1]
PROC_DIR = PROJECT_DIR / "data" / "processed"
RESULTS = PROJECT_DIR / "results"
FIGURES = RESULTS / "figures"
PANEL = ["GFAP", "S100B", "UCHL1"]
RNG = np.random.default_rng(20261203)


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
    ax.set_title("PXD035289 TMT channels (unannotated; colour = plex)")
    ax.legend(fontsize=7, ncol=2)
    fig.tight_layout(); fig.savefig(FIGURES / "channel_pca.png", dpi=200); plt.close(fig)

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
    for ax, g in zip(axes, PANEL):
        sub = X.loc[X.index.get_level_values("gene").str.upper() == g]
        if not sub.empty:
            v = sub.iloc[0].dropna().values
            ax.hist(v, bins=20, color="#5e17eb", alpha=0.8)
        ax.set_title(g); ax.set_xlabel("log2 TMT intensity (plex-centred)")
    fig.tight_layout(); fig.savefig(FIGURES / "panel_distributions.png", dpi=200)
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


def supervised(mat: pd.DataFrame, ann: pd.DataFrame) -> dict:
    samples = ann["column"].tolist()
    y = (ann["group"] == "TBI").astype(int).values
    groups = ann["patient"].astype(str).values
    Xall = mat.set_index("gene")[samples]

    # differential abundance
    tbi = ann.loc[ann.group == "TBI", "column"].tolist()
    ctl = ann.loc[ann.group == "control", "column"].tolist()
    rows = []
    for gene, row in Xall.iterrows():
        a, b = row[tbi].dropna().values, row[ctl].dropna().values
        if max(len(a) / len(tbi), len(b) / len(ctl)) < 0.7 or len(a) < 3 or len(b) < 3:
            continue
        t, p = stats.ttest_ind(a, b, equal_var=False)
        rows.append({"gene": gene, "n_tbi": len(a), "n_control": len(b),
                     "log2fc": float(a.mean() - b.mean()), "p_value": float(p)})
    da = pd.DataFrame(rows)
    da["padj_bh"] = bh_fdr(da["p_value"].values)
    da.sort_values("padj_bh").to_csv(RESULTS / "differential_abundance.csv", index=False)

    # trajectories + persistence
    traj_rows, persist = [], []
    for g in PANEL:
        sub = Xall.loc[Xall.index.str.upper() == g]
        if sub.empty:
            continue
        vals = sub.iloc[0]
        for _, a in ann[ann.group == "TBI"].iterrows():
            v = vals.get(a["column"], np.nan)
            if pd.notna(v) and pd.notna(a["day"]):
                traj_rows.append({"gene": g, "patient": a["patient"],
                                  "day": int(a["day"]), "log2_norm": float(v)})
    traj = pd.DataFrame(traj_rows)
    traj.to_csv(RESULTS / "panel_trajectories.csv", index=False)
    for g in PANEL:
        t = traj[traj.gene == g]
        if len(t) < 10:
            persist.append({"gene": g, "n_obs": int(len(t))})
            continue
        slope, _, _, p, se = stats.linregress(t["day"], t["log2_norm"])
        persist.append({"gene": g, "n_obs": int(len(t)),
                        "slope_log2_per_day": float(slope), "slope_se": float(se),
                        "slope_p": float(p),
                        "late_minus_early_log2": float(
                            t.loc[t.day >= 7, "log2_norm"].mean()
                            - t.loc[t.day <= 1, "log2_norm"].mean())})
    pd.DataFrame(persist).to_csv(RESULTS / "persistence_test.csv", index=False)

    # classification
    def feats(genes):
        sub = Xall.loc[Xall.index.str.upper().isin(genes)]
        return sub.T.values.astype(float)

    lr = lambda: Pipeline([("imp", SimpleImputer(strategy="median")),
                           ("sc", StandardScaler()),
                           ("lr", LogisticRegression(C=1.0, max_iter=2000))])
    models = {}
    Xp = feats(PANEL)
    if Xp.shape[1] == 3:
        models["panel_GFAP_S100B_UCHL1"] = evaluate_model(Xp, y, groups, lr)
    for g in PANEL:
        Xg = feats([g])
        if Xg.shape[1] == 1:
            models[f"single_{g}"] = evaluate_model(Xg, y, groups, lr)
    comp = Xall.notna().mean(axis=1)
    Xf = Xall.loc[comp >= 0.7].T.values.astype(float)
    models["full_proteome_elasticnet"] = evaluate_model(
        Xf, y, groups,
        lambda: Pipeline([("imp", SimpleImputer(strategy="median")),
                          ("sc", StandardScaler()),
                          ("lr", LogisticRegression(penalty="elasticnet", C=0.1,
                                                    l1_ratio=0.5, solver="saga",
                                                    max_iter=3000))]))
    models["majority_class"] = {"auroc": 0.5, "auroc_ci95": [0.5, 0.5],
                                "sensitivity@0.5": 1.0, "specificity@0.5": 0.0,
                                "ece": float(abs(y.mean() - 1.0)),
                                "oof": np.ones(len(y))}
    fig, ax = plt.subplots(figsize=(6, 5))
    summary = {}
    for name, res in models.items():
        summary[name] = {k: v for k, v in res.items() if k != "oof"}
        fpr, tpr, _ = roc_curve(y, res["oof"])
        ax.plot(fpr, tpr, label=f"{name} (AUROC {res['auroc']:.3f})")
    ax.plot([0, 1], [0, 1], ls="--", color="grey")
    ax.set_xlabel("false positive rate"); ax.set_ylabel("true positive rate")
    ax.legend(fontsize=8); ax.set_title("TBI vs control — patient-grouped CV")
    fig.tight_layout(); fig.savefig(FIGURES / "roc_curves.png", dpi=200); plt.close(fig)
    return {"n_proteins_tested": int(len(da)),
            "n_significant_fdr05": int((da["padj_bh"] < 0.05).sum()),
            "models": summary, "persistence": persist}


def main() -> int:
    FIGURES.mkdir(parents=True, exist_ok=True)
    mat = pd.read_csv(PROC_DIR / "log2_tmt_normalised.csv")
    qc = pd.read_csv(RESULTS / "channel_qc.csv")
    out = {"descriptive": descriptive(mat, qc)}

    ann_path = PROC_DIR / "sample_annotation.csv"
    if ann_path.exists():
        ann = pd.read_csv(ann_path)
        out["supervised"] = supervised(mat, ann)
    else:
        out["supervised"] = {
            "status": "BLOCKED — sample_annotation.csv absent",
            "reason": ("PXD035289 deposits no TMT channel-to-sample mapping "
                       "(checked: SEARCH archive contents, paper full text and "
                       "supplements, PRIDE project metadata and SDRF endpoints, "
                       "community SDRF repository). 91 samples cannot be "
                       "assigned to 110 channels from public sources, and "
                       "inferring labels from expression would make classifier "
                       "evaluation circular."),
            "unblock": ("If a TMT channel-to-sample map becomes available, "
                        "save it as data/processed/sample_annotation.csv "
                        "with columns column,patient,group,day; then rerun "
                        "run_all.py."),
        }
    (RESULTS / "analysis_summary.json").write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
