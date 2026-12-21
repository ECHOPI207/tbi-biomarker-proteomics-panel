"""PXD035289 CSF: panel kinetics after severe TBI, with the TMT design respected.

Inputs
- data/processed/log2_tmt_normalised.csv (committed; built by prepare.py
  from the deposited MaxQuant proteinGroups table).
- A TMT channel map (set, channel, sample_id, group, day, role) kept
  outside the repository. Default path data/private/
  PXD035289_TMT_channel_map_clean.csv, or set TBI_CSF_CHANNEL_MAP. The map
  holds per-patient study IDs and is not redistributed here; only
  aggregate results are written.

Design facts that drive the methods
- 10 TMT-11plex sets; channel 126 of every set is a pooled internal
  reference.
- All 11 controls sit in Sets 1-3, together with the day-0 samples. Every
  later day (1, 2, 4, 7, 10) sits mostly or only in Sets 4-10, which carry
  no controls. So:
  * day 0 vs control is a within-set comparison (Sets 1-3, set as a
    covariate) and is the cleanest result;
  * any later-day vs control comparison crosses sets and is only
    interpretable after reference-channel normalisation (each channel
    minus its set's pooled reference), which is the primary
    normalisation here. Plain channel-median centring is kept as a
    sensitivity analysis because it cannot remove protein-specific set
    effects.

Persistence (the thesis question: does GFAP decay more slowly?)
- The question is a decay rate, not how long a protein stays above
  controls: a protein that starts higher stays above baseline longer even
  at the same rate. Each panel protein's excess over the control mean is
  modelled as A * exp(-k * day) (decay towards the control level, which
  also removes the floor effect that flattens a straight-line slope once
  a protein is back at baseline). k and half-life ln2/k come with
  patient-cluster bootstrap CIs; differences in k between proteins are
  bootstrapped on the same resampled patients.
- A linear mixed model (value ~ day + (1 | patient)) is reported for
  comparison with earlier versions.

Day-wise comparisons, mixed models and classifiers use patients, not
samples, as the unit of resampling, so repeated samples from one patient
are never treated as independent.
"""
from __future__ import annotations

import json
import os
import sys
import warnings
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import optimize, stats  # noqa: E402
from sklearn.linear_model import LogisticRegression  # noqa: E402
from sklearn.model_selection import StratifiedKFold  # noqa: E402
from sklearn.pipeline import Pipeline  # noqa: E402
from sklearn.preprocessing import StandardScaler  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from analysis import bh_fdr  # noqa: E402
from modelling import HalfMinImputer, auroc  # noqa: E402

PROJECT_DIR = Path(__file__).resolve().parents[1]
PROC_DIR = PROJECT_DIR / "data" / "processed"
RESULTS = PROJECT_DIR / "results" / "pxd035289"
DEFAULT_MAP = PROJECT_DIR / "data" / "private" / "PXD035289_TMT_channel_map_clean.csv"
PANEL = ["GFAP", "S100B", "UCHL1"]
DAYS = [0, 1, 2, 4, 7, 10]
SEED = 20261221
N_BOOT = int(os.environ.get("TBI_CSF_N_BOOT", "2000"))
CHANNEL_INDEX = {"126": 1, "127N": 2, "127C": 3, "128N": 4, "128C": 5, "129N": 6,
                 "129C": 7, "130N": 8, "130C": 9, "131N": 10, "131C": 11}


# ------------------------------------------------------------ inputs
def column_name(set_label: str, channel: str) -> str:
    n = int(str(set_label).replace("Set", "").strip())
    return f"Reporter intensity corrected {CHANNEL_INDEX[str(channel).strip()]} Set{n}"


def load_channel_map(path: Path) -> pd.DataFrame:
    """Channel map -> one row per study sample (references and blanks dropped)."""
    m = pd.read_csv(path, dtype=str)
    m["column"] = [column_name(s, c) for s, c in zip(m["set"], m["channel"], strict=True)]
    m["set_n"] = m["set"].str.replace("Set", "").str.strip().astype(int)
    s = m[m["role"] == "sample"].copy()
    s["group"] = s["group"].str.lower()
    s["patient"] = s["sample_id"].astype(str)
    s["day"] = pd.to_numeric(s["day"].str.replace("D", "", regex=False), errors="coerce")
    bad = s[(s["group"] == "tbi") & s["day"].isna()]
    if len(bad):
        raise ValueError(f"TBI samples without a day: {bad['column'].tolist()[:3]}")
    return s[["column", "set_n", "patient", "group", "day"]].reset_index(drop=True)


def reference_ratio(mat: pd.DataFrame) -> pd.DataFrame:
    """Each channel minus its set's pooled reference (channel 1), then
    re-centred on the channel median. Works on the committed matrix, which
    is already log2 and channel-median centred (a per-channel constant that
    the final centring absorbs)."""
    rep = [c for c in mat.columns if c.startswith("Reporter intensity corrected")]
    out = mat[rep].copy()
    for set_n in sorted({int(c.split("Set")[-1]) for c in rep}):
        ref = f"Reporter intensity corrected 1 Set{set_n}"
        cols = [c for c in rep if c.endswith(f" Set{set_n}") and c != ref]
        out[cols] = mat[cols].sub(mat[ref], axis=0)
        out[ref] = np.nan
    return out.sub(out.median(axis=0), axis=1)


def matrices(mat: pd.DataFrame) -> dict[str, pd.DataFrame]:
    rep = [c for c in mat.columns if c.startswith("Reporter intensity corrected")]
    channel = mat[rep].copy()
    ratio = reference_ratio(mat)
    for m in (channel, ratio):
        m.index = mat["gene"].astype(str)
    return {"reference_ratio": ratio, "channel_median_centred": channel}


# ------------------------------------------------------------ day 0
def _ols_group(v, g, sets):
    """Group effect from v ~ 1 + g + set dummies (OLS)."""
    dummies = pd.get_dummies(sets, drop_first=True).values.astype(float)
    D = np.column_stack([np.ones(len(v)), g, dummies])
    dof = len(v) - np.linalg.matrix_rank(D)
    if dof < 3:
        return np.nan, np.nan
    beta, *_ = np.linalg.lstsq(D, v, rcond=None)
    resid = v - D @ beta
    cov = (resid @ resid / dof) * np.linalg.pinv(D.T @ D)
    se = np.sqrt(cov[1, 1])
    return float(beta[1]), float(2 * stats.t.sf(abs(beta[1] / se), dof))


def day0_vs_control(X: pd.DataFrame, ann: pd.DataFrame) -> pd.DataFrame:
    """Within Sets 1-3: day-0 TBI vs controls, set as covariate, BH over proteins."""
    sub = ann[((ann["group"] == "control") | (ann["day"] == 0)) & (ann["set_n"] <= 3)]
    g = (sub["group"] == "tbi").astype(float).values
    rows = []
    for gene, row in X[sub["column"]].iterrows():
        v = row.values.astype(float)
        ok = ~np.isnan(v)
        a, b = v[ok & (g == 1)], v[ok & (g == 0)]
        if len(a) < 5 or len(b) < 5:
            continue
        beta, p = _ols_group(v[ok], g[ok], sub["set_n"].values[ok])
        rows.append({"gene": gene, "n_day0": len(a), "n_control": len(b),
                     "log2fc": float(a.mean() - b.mean()), "log2fc_set_adjusted": beta,
                     "p_set_adjusted": p,
                     "p_mannwhitney": float(stats.mannwhitneyu(a, b).pvalue),
                     "auroc": auroc(np.r_[np.ones(len(a)), np.zeros(len(b))], np.r_[a, b])})
    d = pd.DataFrame(rows)
    d["padj_bh"] = bh_fdr(d["p_set_adjusted"].values)
    return d.sort_values("padj_bh").reset_index(drop=True)


def panel_day_vs_control(X: pd.DataFrame, ann: pd.DataFrame) -> pd.DataFrame:
    ctl_cols = ann.loc[ann["group"] == "control", "column"]
    rows = []
    for gene in PANEL:
        v = X.loc[gene]
        ctl = v[ctl_cols].dropna().values
        for day in DAYS:
            t = ann[(ann["group"] == "tbi") & (ann["day"] == day)]
            tv = v[t["column"]].dropna().values
            within = int((t["set_n"] <= 3).sum())
            rows.append({"gene": gene, "day": day, "n_tbi": len(tv), "n_control": len(ctl),
                         "n_tbi_in_control_sets": within,
                         "cross_set_comparison": within < len(t),
                         "log2fc_mean": float(tv.mean() - ctl.mean()),
                         "log2fc_median": float(np.median(tv) - np.median(ctl)),
                         "auroc": auroc(np.r_[np.ones(len(tv)), np.zeros(len(ctl))],
                                        np.r_[tv, ctl]),
                         "p_mannwhitney": float(stats.mannwhitneyu(tv, ctl).pvalue)})
    d = pd.DataFrame(rows)
    d["padj_bh"] = bh_fdr(d["p_mannwhitney"].values)
    return d


# ------------------------------------------------------------ kinetics
def long_panel(X: pd.DataFrame, ann: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for gene in PANEL:
        v = X.loc[gene]
        for r in ann.itertuples():
            rows.append({"gene": gene, "patient": r.patient, "group": r.group,
                         "day": r.day, "set_n": r.set_n, "value": float(v[r.column])})
    return pd.DataFrame(rows).dropna(subset=["value"])


def _exp_decay(t, A, k):
    return A * np.exp(-k * t)


def fit_decay(day: np.ndarray, excess: np.ndarray) -> tuple[float, float]:
    """Least-squares fit of excess = A exp(-k day); returns (A, k)."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        A0 = max(float(np.mean(excess[day == day.min()])), 0.1)
        (A, k), _ = optimize.curve_fit(_exp_decay, day, excess, p0=[A0, 0.3],
                                       bounds=([0, 0], [50, 10]), maxfev=20000)
    return float(A), float(k)


def decay_analysis(L: pd.DataFrame, n_boot: int = N_BOOT, seed: int = SEED) -> dict:
    """Decay-to-control model per panel protein with patient-cluster bootstrap."""
    ctl_mean = L[L["group"] == "control"].groupby("gene")["value"].mean()
    T = L[L["group"] == "tbi"].copy()
    T["excess"] = T["value"] - T["gene"].map(ctl_mean)
    fits: dict[str, dict[str, Any]] = {}
    for gene in PANEL:
        t = T[T["gene"] == gene]
        A, k = fit_decay(t["day"].values.astype(float), t["excess"].values)
        fits[gene] = {"A_log2_excess_day0": A, "k_per_day": k,
                      "half_life_days": float(np.log(2) / k) if k > 0 else None}
    patients = T["patient"].unique()
    by_pat = {p: T[T["patient"] == p] for p in patients}
    rng = np.random.default_rng(seed)
    boot: dict[str, list[float]] = {g: [] for g in PANEL}
    for _ in range(n_boot):
        draw = pd.concat([by_pat[p] for p in rng.choice(patients, len(patients))])
        for gene in PANEL:
            t = draw[draw["gene"] == gene]
            try:
                boot[gene].append(fit_decay(t["day"].values.astype(float),
                                            t["excess"].values)[1])
            except RuntimeError:
                boot[gene].append(np.nan)
    for gene in PANEL:
        kb = np.array(boot[gene])
        fits[gene]["k_ci95"] = [float(np.nanpercentile(kb, 2.5)),
                                float(np.nanpercentile(kb, 97.5))]
    diffs: dict[str, dict[str, Any]] = {}
    for a, b in [("GFAP", "S100B"), ("GFAP", "UCHL1"), ("S100B", "UCHL1")]:
        d = np.array(boot[a]) - np.array(boot[b])
        diffs[f"k_{a}_minus_k_{b}"] = {
            "estimate": fits[a]["k_per_day"] - fits[b]["k_per_day"],
            "ci95": [float(np.nanpercentile(d, 2.5)), float(np.nanpercentile(d, 97.5))],
            "share_of_bootstrap_below_0": float(np.nanmean(d < 0))}
    return {"control_mean_log2": ctl_mean.to_dict(), "fits": fits, "differences": diffs,
            "n_boot": n_boot,
            "reading": ("smaller k = slower decay towards the control level; "
                        "the thesis hypothesis predicts k_GFAP < k_S100B and k_UCHL1")}


def mixed_slopes(L: pd.DataFrame) -> list[dict]:
    import statsmodels.formula.api as smf

    out = []
    for gene in PANEL:
        t = L[(L["gene"] == gene) & (L["group"] == "tbi")]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            fit = smf.mixedlm("value ~ day", t, groups=t["patient"]).fit(reml=False)
        ci = fit.conf_int().loc["day"]
        out.append({"gene": gene, "n_samples": int(len(t)),
                    "n_patients": int(t["patient"].nunique()),
                    "slope_log2_per_day": float(fit.params["day"]),
                    "ci95": [float(ci[0]), float(ci[1])], "p": float(fit.pvalues["day"])})
    return out


# ------------------------------------------------------------ classifier
def day0_classifier(X: pd.DataFrame, ann: pd.DataFrame) -> dict:
    """Day-0 vs control inside Sets 1-3; one sample per person, so plain
    stratified folds are patient folds. Repeated 20 times."""
    sub = ann[((ann["group"] == "control") | (ann["day"] == 0)) & (ann["set_n"] <= 3)]
    y = (sub["group"] == "tbi").astype(int).values
    out: dict[str, Any] = {"n_day0": int(y.sum()), "n_control": int((1 - y).sum())}
    for name, genes in [("panel", PANEL)] + [(g, [g]) for g in PANEL]:
        Xf = X.loc[genes, sub["column"]].T.values.astype(float)
        aucs = []
        for r in range(20):
            oof = np.full(len(y), np.nan)
            for tr, te in StratifiedKFold(5, shuffle=True, random_state=SEED + r).split(Xf, y):
                m = Pipeline([("imp", HalfMinImputer()), ("sc", StandardScaler()),
                              ("lr", LogisticRegression(max_iter=2000))])
                m.fit(Xf[tr], y[tr])
                oof[te] = m.predict_proba(Xf[te])[:, 1]
            aucs.append(auroc(y, oof))
        out[name] = {"auroc_mean": float(np.mean(aucs)),
                     "auroc_range": [float(np.min(aucs)), float(np.max(aucs))]}
    return out


# ------------------------------------------------------------ main
def trajectory_figure(L: pd.DataFrame, label: str, path: Path) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(12, 4), sharey=True)
    for ax, gene in zip(axes, PANEL, strict=True):
        t = L[(L["gene"] == gene) & (L["group"] == "tbi")]
        agg = t.groupby("day")["value"].agg(["mean", "sem"])
        ctl = L[(L["gene"] == gene) & (L["group"] == "control")]["value"]
        ax.axhspan(ctl.mean() - 1.96 * ctl.sem(), ctl.mean() + 1.96 * ctl.sem(),
                   color="grey", alpha=0.25, label="control mean ± 95% CI")
        ax.errorbar(agg.index, agg["mean"], yerr=1.96 * agg["sem"], marker="o",
                    color="#5e17eb", lw=2, label="TBI mean ± 95% CI")
        ax.set_title(gene)
        ax.set_xticks(DAYS)
        ax.set_xlabel("day after injury")
    axes[0].set_ylabel("log2 abundance")
    axes[0].legend(fontsize=7)
    fig.suptitle(f"PXD035289 CSF panel ({label})")
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def run(map_path: Path, out_dir: Path = RESULTS, n_boot: int = N_BOOT) -> dict:
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "figures").mkdir(exist_ok=True)
    mat = pd.read_csv(PROC_DIR / "log2_tmt_normalised.csv")
    ann = load_channel_map(map_path)
    cell = np.where(ann["group"] == "control", "control",
                    "tbi_day" + ann["day"].fillna(-1).astype(int).astype(str))
    design = pd.crosstab(ann["set_n"], pd.Series(cell, name="group_day"))
    design.to_csv(out_dir / "design_set_by_group_day.csv")
    summary: dict = {"n_samples": int(len(ann)),
                     "n_tbi_patients": int(ann.loc[ann["group"] == "tbi", "patient"].nunique()),
                     "n_controls": int((ann["group"] == "control").sum()),
                     "samples_per_day": ann[ann["group"] == "tbi"]["day"].value_counts()
                     .sort_index().to_dict(),
                     "normalisations": {}}
    for label, X in matrices(mat).items():
        res: dict = {}
        d0 = day0_vs_control(X, ann)
        d0.to_csv(out_dir / f"day0_vs_control_proteome_{label}.csv", index=False)
        res["day0_proteome"] = {"tested": int(len(d0)),
                                "fdr05": int((d0["padj_bh"] < 0.05).sum()),
                                "panel": d0[d0["gene"].isin(PANEL)].to_dict("records")}
        dv = panel_day_vs_control(X, ann)
        dv.to_csv(out_dir / f"panel_day_vs_control_{label}.csv", index=False)
        res["panel_day_vs_control"] = dv.to_dict("records")
        L = long_panel(X, ann)
        res["decay_to_control"] = decay_analysis(L, n_boot=n_boot)
        res["mixed_model_linear_slopes"] = mixed_slopes(L)
        res["day0_classifier_within_sets_1_3"] = day0_classifier(X, ann)
        trajectory_figure(L, label, out_dir / "figures" / f"panel_trajectories_{label}.png")
        summary["normalisations"][label] = res
    summary["primary_normalisation"] = "reference_ratio"
    (out_dir / "analysis_summary.json").write_text(json.dumps(summary, indent=2,
                                                              default=float))
    return summary


def main() -> int:
    path = Path(os.environ.get("TBI_CSF_CHANNEL_MAP", DEFAULT_MAP))
    if not path.exists():
        print(f"No channel map at {path}; CSF supervised analysis skipped.")
        return 0
    s = run(path)
    print(json.dumps({k: v["decay_to_control"]["differences"]
                      for k, v in s["normalisations"].items()}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
