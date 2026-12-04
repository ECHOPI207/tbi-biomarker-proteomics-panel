"""Supervised analysis of PXD079127 neat plasma: TBI vs polytrauma-no-TBI.

Primary contrast: any TBI (isolated TBI + polytrauma-with-TBI) vs
polytrauma without TBI — the clinically hard question this cohort was
designed for (does a blood marker still signal brain injury when the rest
of the body is also injured?). Secondary contrast: isolated TBI vs
polytrauma-no-TBI. Healthy volunteers are described but excluded from the
primary classifier, because separating injured patients from healthy
volunteers is not the clinical task and would flatter every model.

Models (all under patient-level cross-validation; one sample per patient,
so folds are patient folds by construction — asserted):
  a. 3-protein panel GFAP+S100B+UCHL1 logistic regression
  b. each single marker
  c. full-proteome elastic-net logistic regression
  d. majority-class baseline
AUROC with patient bootstrap 95% CIs (resampling patients, refitting is not
repeated inside the bootstrap — intervals are for the out-of-fold scores),
sensitivity/specificity at the 0.5 threshold, ECE calibration and
calibration-curve data. Median imputation happens inside training folds.

Differential abundance: Welch t-test on log2 MaxLFQ with Benjamini-Hochberg
FDR; proteins need >=50% detection in at least one contrast group and >=5
observations per group to be tested. Panel proteins are additionally
ranked by |log2 fold change| and by univariate AUROC among all tested
proteins, so their discriminative standing is stated, not assumed.

Panel adaptation rule (pre-registered here, applied transparently): a panel
protein detected in <30% of patients in both contrast groups is dropped
from the panel model and reported as effectively unmeasured in neat
plasma; the reduced panel is then modelled and labelled as such.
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
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score, roc_curve
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, str(Path(__file__).resolve().parent))
from analysis import bh_fdr, ece  # noqa: E402

PROJECT_DIR = Path(__file__).resolve().parents[1]
PROC_DIR = PROJECT_DIR / "data" / "processed"
BASE = PROJECT_DIR / "results" / "pxd079127"
RESULTS = BASE  # set per fraction in main()
FIGURES = BASE / "figures"
PANEL = ["GFAP", "S100B", "UCHL1"]
RNG = np.random.default_rng(20261203)
DETECT_MIN = 0.30


def bootstrap_auroc(y: np.ndarray, s: np.ndarray, n_boot: int = 2000):
    idx = np.arange(len(y))
    aucs = []
    for _ in range(n_boot):
        draw = RNG.choice(idx, size=len(idx), replace=True)
        if len(np.unique(y[draw])) < 2:
            continue
        aucs.append(roc_auc_score(y[draw], s[draw]))
    aucs = np.array(aucs)
    return float(np.percentile(aucs, 2.5)), float(np.percentile(aucs, 97.5))


def calibration_curve(y: np.ndarray, p: np.ndarray, bins: int = 8):
    edges = np.quantile(p, np.linspace(0, 1, bins + 1))
    edges[0], edges[-1] = -1e-9, 1 + 1e-9
    rows = []
    for i in range(bins):
        m = (p > edges[i]) & (p <= edges[i + 1])
        if m.sum():
            rows.append({"bin": i, "n": int(m.sum()),
                         "mean_predicted": float(p[m].mean()),
                         "observed_rate": float(y[m].mean())})
    return rows


def evaluate(X: np.ndarray, y: np.ndarray, make_model, n_splits: int = 5):
    skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=20261203)
    oof = np.full(len(y), np.nan)
    for tr, te in skf.split(X, y):
        model = make_model()
        model.fit(X[tr], y[tr])
        oof[te] = model.predict_proba(X[te])[:, 1]
    lo, hi = bootstrap_auroc(y, oof)
    pred = (oof >= 0.5).astype(int)
    sens = float(((pred == 1) & (y == 1)).sum() / max((y == 1).sum(), 1))
    spec = float(((pred == 0) & (y == 0)).sum() / max((y == 0).sum(), 1))
    return {"auroc": float(roc_auc_score(y, oof)), "auroc_ci95": [lo, hi],
            "sensitivity@0.5": sens, "specificity@0.5": spec,
            "ece": ece(y, oof), "calibration": calibration_curve(y, oof),
            "oof": oof}


def lr_model():
    return Pipeline([("imp", SimpleImputer(strategy="median")),
                     ("sc", StandardScaler()),
                     ("lr", LogisticRegression(C=1.0, max_iter=2000))])


def en_model():
    return Pipeline([("imp", SimpleImputer(strategy="median")),
                     ("sc", StandardScaler()),
                     ("lr", LogisticRegression(penalty="elasticnet", C=0.1,
                                               l1_ratio=0.5, solver="saga",
                                               max_iter=3000))])


def differential(X: pd.DataFrame, y: np.ndarray, label: str, res_dir: Path) -> pd.DataFrame:
    rows = []
    for gene in X.columns:
        a = X.loc[y == 1, gene].dropna().values
        b = X.loc[y == 0, gene].dropna().values
        n1, n0 = int((y == 1).sum()), int((y == 0).sum())
        if max(len(a) / n1, len(b) / n0) < 0.5 or len(a) < 5 or len(b) < 5:
            continue
        t, p = stats.ttest_ind(a, b, equal_var=False)
        auc = roc_auc_score(
            np.concatenate([np.ones(len(a)), np.zeros(len(b))]),
            np.concatenate([a, b]))
        rows.append({"gene": gene, "n_tbi": len(a), "n_no_tbi": len(b),
                     "log2fc": float(a.mean() - b.mean()),
                     "p_value": float(p), "univariate_auroc": float(auc)})
    da = pd.DataFrame(rows)
    da["padj_bh"] = bh_fdr(da["p_value"].values)
    da = da.sort_values("padj_bh")
    da.to_csv(res_dir / f"differential_abundance_{label}.csv", index=False)
    return da


def panel_ranks(da: pd.DataFrame) -> dict:
    ranks = {}
    by_fc = da.reindex(da["log2fc"].abs().sort_values(ascending=False).index)
    by_auc = da.reindex((da["univariate_auroc"] - 0.5).abs()
                        .sort_values(ascending=False).index)
    for g in PANEL:
        if g not in set(da["gene"]):
            ranks[g] = {"tested": False}
            continue
        row = da.loc[da["gene"] == g].iloc[0]
        ranks[g] = {
            "tested": True,
            "rank_by_abs_log2fc": int(list(by_fc["gene"]).index(g)) + 1,
            "rank_by_abs_auroc_deviation": int(list(by_auc["gene"]).index(g)) + 1,
            "of_n_tested": int(len(da)),
            "log2fc": float(row["log2fc"]), "padj_bh": float(row["padj_bh"]),
            "univariate_auroc": float(row["univariate_auroc"]),
            "n_tbi_detected": int(row["n_tbi"]),
            "n_no_tbi_detected": int(row["n_no_tbi"]),
        }
    return ranks


def run_contrast(mat: pd.DataFrame, pos_groups, neg_groups, label: str,
                 title: str, res_dir: Path, fig_dir: Path) -> dict:
    sub = mat[mat["group"].isin(pos_groups + neg_groups)].copy()
    assert sub["patient"].is_unique, "patient-level CV requires one row/patient"
    y = sub["group"].isin(pos_groups).astype(int).values
    genes = [c for c in sub.columns if c not in ("patient", "group")]
    X = sub[genes]
    out = {"contrast": label, "n_pos": int(y.sum()), "n_neg": int((1 - y).sum()),
           "pos_groups": pos_groups, "neg_groups": neg_groups}

    da = differential(X, y, label, res_dir)
    out["n_proteins_tested"] = int(len(da))
    out["n_significant_fdr05"] = int((da["padj_bh"] < 0.05).sum())
    out["panel_ranks"] = panel_ranks(da)
    out["top10_by_padj"] = da.head(10)[["gene", "log2fc", "padj_bh",
                                        "univariate_auroc"]].to_dict("records")

    # volcano
    fig, ax = plt.subplots(figsize=(7, 5))
    sig = da["padj_bh"] < 0.05
    ax.scatter(da.loc[~sig, "log2fc"], -np.log10(da.loc[~sig, "p_value"]),
               s=8, color="grey", alpha=0.5)
    ax.scatter(da.loc[sig, "log2fc"], -np.log10(da.loc[sig, "p_value"]),
               s=12, color="#5e17eb", alpha=0.8)
    for g in PANEL:
        r = da[da["gene"] == g]
        if len(r):
            ax.annotate(g, (r["log2fc"].iloc[0], -np.log10(r["p_value"].iloc[0])),
                        fontsize=9, color="#b91c1c")
            ax.scatter(r["log2fc"], -np.log10(r["p_value"]), s=45,
                       color="#b91c1c")
    ax.set_xlabel("log2 fold change (TBI - no TBI)")
    ax.set_ylabel("-log10 p")
    ax.set_title(f"PXD079127 neat plasma — {title}")
    fig.tight_layout(); fig.savefig(fig_dir / f"volcano_{label}.png", dpi=200)
    plt.close(fig)

    # panel adaptation by detection
    det = {g: (float(sub.loc[y == 1, g].notna().mean()),
               float(sub.loc[y == 0, g].notna().mean()))
           if g in sub.columns else (0.0, 0.0) for g in PANEL}
    usable = [g for g in PANEL if max(det[g]) >= DETECT_MIN]
    dropped = [g for g in PANEL if g not in usable]
    out["panel_detection_in_contrast"] = {
        g: {"tbi": det[g][0], "no_tbi": det[g][1]} for g in PANEL}
    out["panel_usable"] = usable
    out["panel_dropped_below_30pct_detection"] = dropped

    models = {}
    if len(usable) >= 2:
        name = "panel_" + "_".join(usable)
        models[name] = evaluate(sub[usable].values.astype(float), y, lr_model)
    elif len(usable) == 1:
        models[f"panel_single_usable_{usable[0]}"] = evaluate(
            sub[usable].values.astype(float), y, lr_model)
    for g in usable:
        models[f"single_{g}"] = evaluate(
            sub[[g]].values.astype(float), y, lr_model)
    comp = X.notna().mean()
    Xf = X.loc[:, comp >= 0.5]
    out["full_proteome_features_ge50pct_detection"] = int(Xf.shape[1])
    models["full_proteome_elasticnet"] = evaluate(
        Xf.values.astype(float), y, en_model)
    models["majority_class"] = {"auroc": 0.5, "auroc_ci95": [0.5, 0.5],
                                "sensitivity@0.5": 1.0, "specificity@0.5": 0.0,
                                "ece": float(abs(y.mean() - 1.0)),
                                "calibration": [], "oof": np.ones(len(y))}

    summary = {}
    fig, ax = plt.subplots(figsize=(6.5, 5))
    cal_rows = []
    for name, res in models.items():
        summary[name] = {k: v for k, v in res.items() if k != "oof"}
        for c in res["calibration"]:
            cal_rows.append({"model": name, **c})
        fpr, tpr, _ = roc_curve(y, res["oof"])
        ax.plot(fpr, tpr, label=f"{name} ({res['auroc']:.3f})")
    ax.plot([0, 1], [0, 1], ls="--", color="grey")
    ax.set_xlabel("false positive rate"); ax.set_ylabel("true positive rate")
    ax.set_title(f"PXD079127 — {title} (patient-level CV)")
    ax.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(fig_dir / f"roc_{label}.png", dpi=200)
    plt.close(fig)
    pd.DataFrame(cal_rows).to_csv(res_dir / f"calibration_{label}.csv",
                                  index=False)
    pd.DataFrame([{"model": k, "auroc": v["auroc"],
                   "ci_lo": v["auroc_ci95"][0], "ci_hi": v["auroc_ci95"][1],
                   "sensitivity@0.5": v["sensitivity@0.5"],
                   "specificity@0.5": v["specificity@0.5"], "ece": v["ece"]}
                  for k, v in summary.items()]).to_csv(
        res_dir / f"model_performance_{label}.csv", index=False)
    out["models"] = summary
    return out


def analyse_fraction(tag: str, label: str) -> dict:
    res_dir = BASE / tag
    fig_dir = res_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    mat = pd.read_csv(PROC_DIR / f"pxd079127_{tag}_log2_maxlfq.csv")

    fig, axes = plt.subplots(1, 3, figsize=(12, 4), sharey=True)
    order = ["Healthy", "PT", "TBI_PT", "TBI"]
    for ax, g in zip(axes, PANEL):
        if g in mat.columns:
            data = [mat.loc[mat.group == grp, g].dropna().values for grp in order]
            ax.boxplot(data, tick_labels=order)
            for i, d in enumerate(data, 1):
                ax.scatter(np.random.default_rng(1).normal(i, 0.06, len(d)), d,
                           s=10, alpha=0.6)
        else:
            ax.text(0.5, 0.5, "not identified\nin this fraction",
                    ha="center", va="center", transform=ax.transAxes)
        ax.set_title(g); ax.set_ylabel("log2 MaxLFQ")
    fig.tight_layout(); fig.savefig(fig_dir / "panel_by_group.png", dpi=200)
    plt.close(fig)

    out = {"fraction": tag, "fraction_label": label,
           "n_patients": int(mat["patient"].nunique()),
           "group_counts": mat["group"].value_counts().to_dict(),
           "panel_present": {g: bool(g in mat.columns) for g in PANEL},
           "contrasts": {}}
    out["contrasts"]["any_tbi_vs_pt_no_tbi"] = run_contrast(
        mat, ["TBI", "TBI_PT"], ["PT"], "any_tbi_vs_pt_no_tbi",
        "any TBI vs polytrauma without TBI", res_dir, fig_dir)
    out["contrasts"]["isolated_tbi_vs_pt_no_tbi"] = run_contrast(
        mat, ["TBI"], ["PT"], "isolated_tbi_vs_pt_no_tbi",
        "isolated TBI vs polytrauma without TBI", res_dir, fig_dir)
    (res_dir / "analysis_summary.json").write_text(json.dumps(out, indent=2))
    return out


def main() -> int:
    BASE.mkdir(parents=True, exist_ok=True)
    out = {"dataset": "PXD079127",
           "fairness": ("Not computed: the deposited grouping lists contain "
                        "no per-patient sex or age."),
           "framing": (
               "This tests blood-panel discrimination of TBI within severe "
               "trauma (polytrauma context). It does not test the thesis CSF "
               "persistence hypothesis, which remains with PXD035289 pending "
               "its TMT channel map. GFAP+UCHL-1 are the FDA-cleared blood "
               "pair for TBI assessment; S100B is included because the "
               "thesis characterised it."),
           "fractions": {}}
    out["fractions"]["neat"] = analyse_fraction("neat", "neat plasma")
    if (PROC_DIR / "pxd079127_ev_log2_maxlfq.csv").exists():
        out["fractions"]["ev"] = analyse_fraction(
            "ev", "EV-enriched bead-treated plasma")
    else:
        out["fractions"]["ev"] = {"status": "EV matrix not built yet"}
    (BASE / "analysis_summary.json").write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
