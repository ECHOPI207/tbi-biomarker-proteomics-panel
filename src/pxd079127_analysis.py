"""Supervised analysis of PXD079127 plasma (neat and EV-enriched fractions).

Three contrasts, ordered by what they can say about the brain:

1. ``tbi_pt_vs_pt`` (primary). Polytrauma with TBI vs polytrauma without
   TBI. Both groups carry severe extracranial injury (ISS >= 16), so the
   only designed difference is the head injury. This is the contrast that
   can show a brain-specific blood signal.
2. ``any_tbi_vs_pt_no_tbi``. Isolated TBI + polytrauma-TBI vs polytrauma
   without TBI. Mixes (1) and (3).
3. ``isolated_tbi_vs_pt_no_tbi``. Confounded by design: isolated TBI is
   defined by the absence of extracranial injury (other AIS <= 1) and
   polytrauma-no-TBI by its presence, so this contrast mostly measures
   extracranial tissue damage, not brain injury. Reported, not headlined.

Technical covariates, read from the deposited run names:
- depth: number of genes quantified in the sample (its own row, so no
  label information is used);
- run order: the acquisition number at the end of each run name;
- plate: S1/S2 in the run name. All healthy volunteers sit on plate S2 and
  all patients on S1, so healthy-vs-patient comparisons are fully
  confounded with plate; healthy volunteers are kept out of every model.

For every contrast the analysis reports how well depth and run order alone
separate the groups, and fits the proteome model both as is and after
removing what depth and run order explain (fitted in-fold).

Missing values are treated as left-censored (MNAR): half-minimum
imputation fitted on the training fold, plus detection indicators for the
panel models. Feature filtering (>= 50% detection) also happens in-fold.

Differential abundance per protein: Welch t-test on detected values,
covariate-adjusted linear model (group + depth + run order) on detected
values, and Fisher's exact test on detection itself; each with BH-FDR.

Model evaluation: stratified 5-fold out-of-fold AUROC with bootstrap CI,
repeated fold partitions, and a label-permutation test of the whole
pipeline for the proteome models.
"""
from __future__ import annotations

import json
import os
import re
import sys
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402
from sklearn.linear_model import LogisticRegression  # noqa: E402
from sklearn.metrics import roc_curve  # noqa: E402
from sklearn.pipeline import Pipeline  # noqa: E402
from sklearn.preprocessing import StandardScaler  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from analysis import bh_fdr, ece  # noqa: E402
from modelling import (  # noqa: E402
    CovariateResidualizer,
    DetectionFilter,
    DetectionIndicator,
    HalfMinImputer,
    auroc,
    bootstrap_auroc_ci,
    oof_scores,
    oriented_auroc,
    permutation_test_auroc,
    repeated_cv_auroc,
)

PROJECT_DIR = Path(__file__).resolve().parents[1]
PROC_DIR = PROJECT_DIR / "data" / "processed"
RAW = PROJECT_DIR / "data" / "raw" / "pxd079127"
BASE = PROJECT_DIR / "results" / "pxd079127"
PANEL = ["GFAP", "S100B", "UCHL1"]
DETECT_MIN = 0.30
SEED = 20261221
N_PERM = int(os.environ.get("TBI_N_PERM", "100"))
N_REPEATS = int(os.environ.get("TBI_N_REPEATS", "10"))

GROUPING = {"neat": RAW / "GroupingList_NeatPlasma_Analysis.txt",
            "ev": RAW / "GroupingList_BeadTreated_Plasma_Analysis.txt"}

CONTRASTS = [
    ("tbi_pt_vs_pt", ["TBI_PT"], ["PT"],
     "polytrauma with TBI vs polytrauma without TBI",
     "primary: both groups carry extracranial injury; the designed "
     "difference is the head injury"),
    ("any_tbi_vs_pt_no_tbi", ["TBI", "TBI_PT"], ["PT"],
     "any TBI vs polytrauma without TBI",
     "mixed: about half of the positive class has no extracranial injury"),
    ("isolated_tbi_vs_pt_no_tbi", ["TBI"], ["PT"],
     "isolated TBI vs polytrauma without TBI",
     "confounded by design: groups are defined by presence vs absence of "
     "extracranial injury"),
]

RUN_RE = re.compile(r"_p(\d+)_(S\d)-([A-H]\d{1,2})_\d+_(\d+)$")


# ---------------------------------------------------------------- metadata
def run_metadata(grouping_file: Path) -> pd.DataFrame:
    """Patient, plate, well and acquisition number from deposited run names."""
    d = pd.read_csv(grouping_file, sep="\t")
    d.columns = ["run", "group"]
    parts = d["run"].str.extract(RUN_RE)
    if parts.isna().any().any():
        bad = d.loc[parts.isna().any(axis=1), "run"].tolist()
        raise ValueError(f"run names not in the expected pattern: {bad[:3]}")
    out = pd.DataFrame({
        "patient": parts[0].astype(int),
        "plate": parts[1],
        "well": parts[2],
        "run_number": parts[3].astype(int),
        "group": d["group"],
    })
    out["run_order_rank"] = out["run_number"].rank().astype(int)
    return out


def add_covariates(mat: pd.DataFrame, meta: pd.DataFrame) -> pd.DataFrame:
    genes = [c for c in mat.columns if c not in ("patient", "group")]
    depth = mat[genes].notna().sum(axis=1).rename("depth")
    cov = pd.concat([mat[["patient", "group"]], depth], axis=1)
    cov = cov.merge(meta[["patient", "plate", "run_number", "run_order_rank"]],
                    on="patient", how="left", validate="one_to_one")
    if cov["run_number"].isna().any():
        raise ValueError("every patient in the matrix needs a run number")
    return cov


# --------------------------------------------------------- differential
def _ols_group_p(v: np.ndarray, g: np.ndarray, C: np.ndarray) -> tuple[float, float]:
    """Group coefficient and two-sided p from OLS v ~ 1 + g + C."""
    D = np.column_stack([np.ones(len(v)), g, C])
    dof = len(v) - D.shape[1]
    if dof < 3:
        return float("nan"), float("nan")
    beta, *_ = np.linalg.lstsq(D, v, rcond=None)
    resid = v - D @ beta
    sigma2 = resid @ resid / dof
    cov = sigma2 * np.linalg.pinv(D.T @ D)
    se = float(np.sqrt(cov[1, 1]))
    if se == 0:
        return float(beta[1]), float("nan")
    t = beta[1] / se
    return float(beta[1]), float(2 * stats.t.sf(abs(t), dof))


def differential(X: pd.DataFrame, y: np.ndarray, C: np.ndarray) -> pd.DataFrame:
    """Welch, covariate-adjusted OLS and detection (Fisher) tests per protein."""
    n1, n0 = int((y == 1).sum()), int((y == 0).sum())
    Cz = (C - C.mean(axis=0)) / C.std(axis=0)
    rows = []
    for gene in X.columns:
        v = X[gene].values.astype(float)
        obs = ~np.isnan(v)
        a, b = v[obs & (y == 1)], v[obs & (y == 0)]
        det1, det0 = len(a), len(b)
        _, p_det = stats.fisher_exact([[det1, n1 - det1], [det0, n0 - det0]])
        row = {"gene": gene, "n_pos_detected": det1, "n_neg_detected": det0,
               "detection_pos": det1 / n1, "detection_neg": det0 / n0,
               "p_detection_fisher": float(p_det),
               "log2fc": np.nan, "p_welch": np.nan, "univariate_auroc": np.nan,
               "log2fc_adjusted": np.nan, "p_adjusted": np.nan}
        if max(det1 / n1, det0 / n0) >= 0.5 and det1 >= 5 and det0 >= 5:
            _, p = stats.ttest_ind(a, b, equal_var=False)
            s = np.concatenate([a, b])
            lab = np.concatenate([np.ones(len(a)), np.zeros(len(b))])
            beta, p_adj = _ols_group_p(v[obs], y[obs].astype(float), Cz[obs])
            row.update({"log2fc": float(a.mean() - b.mean()), "p_welch": float(p),
                        "univariate_auroc": auroc(lab, s),
                        "log2fc_adjusted": beta, "p_adjusted": p_adj})
        rows.append(row)
    da = pd.DataFrame(rows)
    da["padj_detection_bh"] = bh_fdr(da["p_detection_fisher"].values)
    for col, out in [("p_welch", "padj_welch_bh"), ("p_adjusted", "padj_adjusted_bh")]:
        da[out] = np.nan
        ok = da[col].notna()
        if ok.any():
            da.loc[ok, out] = bh_fdr(da.loc[ok, col].values)
    return da.sort_values(["padj_welch_bh", "padj_detection_bh"]).reset_index(drop=True)


# ---------------------------------------------------------------- models
def en_pipeline(prefix: list | None = None) -> Pipeline:
    steps = (prefix or []) + [
        ("sc", StandardScaler()),
        ("lr", LogisticRegression(C=0.1, l1_ratio=0.5,
                                  solver="saga", max_iter=5000))]
    return Pipeline(steps)


def make_proteome() -> Pipeline:
    return en_pipeline([("filter", DetectionFilter(0.5)), ("imp", HalfMinImputer())])


def make_proteome_beyond_covariates() -> Pipeline:
    return en_pipeline([("filter", DetectionFilter(0.5)), ("imp", HalfMinImputer()),
                        ("resid", CovariateResidualizer(n_covariates=2))])


def make_covariates_only() -> Pipeline:
    return Pipeline([("sc", StandardScaler()), ("lr", LogisticRegression(max_iter=2000))])


def make_panel() -> Pipeline:
    return Pipeline([("ind", DetectionIndicator()), ("imp", HalfMinImputer()),
                     ("sc", StandardScaler()), ("lr", LogisticRegression(max_iter=2000))])


def calibration_curve(y: np.ndarray, p: np.ndarray, bins: int = 8) -> list[dict]:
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


def evaluate(X: np.ndarray, y: np.ndarray, make_model, permute: bool = False,
             n_repeats: int | None = None, n_perm: int | None = None) -> dict:
    n_repeats = N_REPEATS if n_repeats is None else n_repeats
    n_perm = N_PERM if n_perm is None else n_perm
    oof = oof_scores(X, y, make_model, seed=SEED)
    a = auroc(y, oof)
    lo, hi = bootstrap_auroc_ci(y, oof, seed=SEED)
    pred = (oof >= 0.5).astype(int)
    res = {"auroc": a, "auroc_ci95": [lo, hi],
           "sensitivity@0.5": float(((pred == 1) & (y == 1)).sum() / max((y == 1).sum(), 1)),
           "specificity@0.5": float(((pred == 0) & (y == 0)).sum() / max((y == 0).sum(), 1)),
           "ece": ece(y, oof), "calibration": calibration_curve(y, oof), "oof": oof}
    if n_repeats > 1:
        res["repeated_cv"] = repeated_cv_auroc(X, y, make_model, n_repeats=n_repeats)
    if permute and n_perm > 0:
        res["permutation"] = permutation_test_auroc(X, y, make_model, a, n_perm=n_perm)
    return res


# ---------------------------------------------------------------- contrast
def run_contrast(mat: pd.DataFrame, cov: pd.DataFrame, spec, res_dir: Path,
                 fig_dir: Path, fraction_label: str) -> dict:
    label, pos, neg, title, role = spec
    keep = mat["group"].isin(pos + neg).values
    sub = mat[keep].reset_index(drop=True)
    c = cov[keep].reset_index(drop=True)
    if not sub["patient"].is_unique:
        raise ValueError("patient-level CV requires one row per patient")
    y = sub["group"].isin(pos).astype(int).values
    genes = [g for g in sub.columns if g not in ("patient", "group")]
    X = sub[genes]
    C = c[["depth", "run_order_rank"]].values.astype(float)
    out: dict = {"contrast": label, "title": title, "role": role,
                 "n_pos": int(y.sum()), "n_neg": int((1 - y).sum()),
                 "pos_groups": pos, "neg_groups": neg}

    out["covariate_separation"] = {
        "depth_auroc": auroc(y, c["depth"].values),
        "depth_auroc_oriented": oriented_auroc(y, c["depth"].values),
        "run_order_auroc": auroc(y, c["run_number"].values),
        "run_order_auroc_oriented": oriented_auroc(y, c["run_number"].values),
        "median_depth_pos": float(np.median(c.loc[y == 1, "depth"])),
        "median_depth_neg": float(np.median(c.loc[y == 0, "depth"])),
    }

    da = differential(X, y, C)
    da.to_csv(res_dir / f"differential_abundance_{label}.csv", index=False)
    tested = da["padj_welch_bh"].notna()
    out["n_proteins_tested"] = int(tested.sum())
    out["n_significant_fdr05_welch"] = int((da["padj_welch_bh"] < 0.05).sum())
    out["n_significant_fdr05_adjusted"] = int((da["padj_adjusted_bh"] < 0.05).sum())
    out["n_significant_fdr05_detection"] = int((da["padj_detection_bh"] < 0.05).sum())
    cols = ["gene", "log2fc", "padj_welch_bh", "log2fc_adjusted", "padj_adjusted_bh"]
    out["top10_by_padj_welch"] = da[tested].head(10)[cols].to_dict("records")
    out["top10_by_padj_adjusted"] = (da[tested].sort_values("padj_adjusted_bh")
                                     .head(10)[cols].to_dict("records"))
    panel_rows = da[da["gene"].isin(PANEL)].astype(object)
    out["panel_differential"] = panel_rows.where(panel_rows.notna(), None).to_dict("records")

    t = da[tested]
    sig = t["padj_welch_bh"] < 0.05
    fig, ax = plt.subplots(figsize=(7, 5))
    ax.scatter(t.loc[~sig, "log2fc"], -np.log10(t.loc[~sig, "p_welch"]), s=8,
               color="grey", alpha=0.5)
    ax.scatter(t.loc[sig, "log2fc"], -np.log10(t.loc[sig, "p_welch"]), s=12,
               color="#5e17eb", alpha=0.8)
    for g in PANEL:
        r = t[t["gene"] == g]
        if len(r):
            ax.scatter(r["log2fc"], -np.log10(r["p_welch"]), s=45, color="#b91c1c")
            ax.annotate(g, (r["log2fc"].iloc[0], -np.log10(r["p_welch"].iloc[0])),
                        fontsize=9, color="#b91c1c")
    ax.set_xlabel("log2 fold change (positive - negative group)")
    ax.set_ylabel("-log10 p (Welch)")
    ax.set_title(f"PXD079127 {fraction_label} — {title}", fontsize=9)
    fig.tight_layout()
    fig.savefig(fig_dir / f"volcano_{label}.png", dpi=200)
    plt.close(fig)

    det = {g: (float(sub.loc[y == 1, g].notna().mean()),
               float(sub.loc[y == 0, g].notna().mean()))
           if g in sub.columns else (0.0, 0.0) for g in PANEL}
    usable = [g for g in PANEL if max(det[g]) >= DETECT_MIN]
    out["panel_detection_in_contrast"] = {g: {"pos": det[g][0], "neg": det[g][1]}
                                          for g in PANEL}
    out["panel_usable"] = usable
    out["panel_dropped_below_30pct_detection"] = [g for g in PANEL if g not in usable]

    models: dict = {}
    if usable:
        name = ("panel_" + "_".join(usable)) if len(usable) > 1 else \
            f"panel_single_usable_{usable[0]}"
        models[name] = evaluate(sub[usable].values.astype(float), y, make_panel)
    models["depth_only"] = evaluate(C[:, :1], y, make_covariates_only)
    models["depth_and_run_order"] = evaluate(C, y, make_covariates_only)
    Xp = X.values.astype(float)
    models["full_proteome_elasticnet"] = evaluate(Xp, y, make_proteome, permute=True)
    models["full_proteome_beyond_depth_run_order"] = evaluate(
        np.hstack([C, Xp]), y, make_proteome_beyond_covariates, permute=True)
    models["majority_class"] = {"auroc": 0.5, "auroc_ci95": [0.5, 0.5],
                                "sensitivity@0.5": 1.0, "specificity@0.5": 0.0,
                                "ece": float(abs(y.mean() - 1.0)),
                                "calibration": [], "oof": np.ones(len(y))}

    fig, ax = plt.subplots(figsize=(6.5, 5))
    cal_rows: list[dict] = []
    perf_rows: list[dict] = []
    summary: dict = {}
    for name, res in models.items():
        summary[name] = {k: v for k, v in res.items() if k != "oof"}
        cal_rows += [{"model": name, **row} for row in res["calibration"]]
        fpr, tpr, _ = roc_curve(y, res["oof"])
        ax.plot(fpr, tpr, label=f"{name} ({res['auroc']:.3f})")
        rc = res.get("repeated_cv", {})
        perm = res.get("permutation", {})
        perf_rows.append({"model": name, "auroc": res["auroc"],
                          "ci_lo": res["auroc_ci95"][0], "ci_hi": res["auroc_ci95"][1],
                          "repeated_cv_mean": rc.get("mean"),
                          "repeated_cv_sd": rc.get("sd"),
                          "permutation_p": perm.get("p_value"),
                          "permutation_null_95th": perm.get("null_95th"),
                          "sensitivity@0.5": res["sensitivity@0.5"],
                          "specificity@0.5": res["specificity@0.5"], "ece": res["ece"]})
    ax.plot([0, 1], [0, 1], ls="--", color="grey")
    ax.set_xlabel("false positive rate")
    ax.set_ylabel("true positive rate")
    ax.set_title(f"PXD079127 {fraction_label} — {title}", fontsize=9)
    ax.legend(fontsize=6)
    fig.tight_layout()
    fig.savefig(fig_dir / f"roc_{label}.png", dpi=200)
    plt.close(fig)
    pd.DataFrame(cal_rows).to_csv(res_dir / f"calibration_{label}.csv", index=False)
    pd.DataFrame(perf_rows).to_csv(res_dir / f"model_performance_{label}.csv", index=False)
    out["models"] = summary
    return out


def analyse_fraction(tag: str, label: str) -> dict:
    res_dir = BASE / tag
    fig_dir = res_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    mat = pd.read_csv(PROC_DIR / f"pxd079127_{tag}_log2_maxlfq.csv")
    cov = add_covariates(mat, run_metadata(GROUPING[tag]))
    cov.to_csv(res_dir / "sample_covariates.csv", index=False)

    fig, axes = plt.subplots(1, 3, figsize=(12, 4), sharey=True)
    order = ["Healthy", "PT", "TBI_PT", "TBI"]
    for ax, g in zip(axes, PANEL, strict=True):
        if g in mat.columns:
            data = [mat.loc[mat.group == grp, g].dropna().values for grp in order]
            ax.boxplot(data, tick_labels=order)
        else:
            ax.text(0.5, 0.5, "not identified\nin this fraction", ha="center",
                    va="center", transform=ax.transAxes)
        ax.set_title(g)
        ax.set_ylabel("log2 MaxLFQ")
    fig.tight_layout()
    fig.savefig(fig_dir / "panel_by_group.png", dpi=200)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7, 4))
    for grp, d in cov.groupby("group"):
        ax.scatter(d["run_number"], d["depth"], label=grp, s=18)
    ax.set_xlabel("acquisition number (from run name)")
    ax.set_ylabel("genes quantified")
    ax.set_title(f"PXD079127 {label}: depth and run order by group")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(fig_dir / "depth_vs_run_order.png", dpi=200)
    plt.close(fig)

    out = {"fraction": tag, "fraction_label": label,
           "n_patients": int(mat["patient"].nunique()),
           "group_counts": mat["group"].value_counts().to_dict(),
           "panel_present": {g: bool(g in mat.columns) for g in PANEL},
           "plate_by_group": {str(k): v for k, v in
                              pd.crosstab(cov["group"], cov["plate"]).to_dict("index").items()},
           "median_depth_by_group": cov.groupby("group")["depth"].median().to_dict(),
           "contrasts": {}}
    for spec in CONTRASTS:
        print(f"  {tag}: {spec[0]}", flush=True)
        out["contrasts"][spec[0]] = run_contrast(mat, cov, spec, res_dir, fig_dir, label)
    (res_dir / "analysis_summary.json").write_text(json.dumps(out, indent=2))
    return out


def main() -> int:
    BASE.mkdir(parents=True, exist_ok=True)
    out: dict[str, Any] = {"dataset": "PXD079127",
           "settings": {"seed": SEED, "n_permutations": N_PERM, "n_repeated_cv": N_REPEATS},
           "fairness": ("Not computed: the deposited grouping lists contain no "
                        "per-patient sex or age."),
           "framing": ("Blood-panel and proteome discrimination of TBI within severe "
                       "trauma. The brain-specific question is tbi_pt_vs_pt, where "
                       "both groups carry extracranial injury."),
           "fractions": {}}
    out["fractions"]["neat"] = analyse_fraction("neat", "neat plasma")
    if (PROC_DIR / "pxd079127_ev_log2_maxlfq.csv").exists():
        out["fractions"]["ev"] = analyse_fraction("ev", "EV-enriched plasma")
    (BASE / "analysis_summary.json").write_text(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
