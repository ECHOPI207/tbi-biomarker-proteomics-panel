import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from sklearn.linear_model import LogisticRegression  # noqa: E402
from sklearn.pipeline import Pipeline  # noqa: E402
from sklearn.preprocessing import StandardScaler  # noqa: E402

from modelling import bootstrap_auroc_ci as bootstrap_auroc  # noqa: E402
from pxd079127_analysis import calibration_curve, evaluate  # noqa: E402
from pxd079127_prepare import parse_grouping, patient_of  # noqa: E402

RAW = ROOT / "data" / "raw" / "pxd079127"
RES = ROOT / "results" / "pxd079127"


@pytest.fixture(scope="module")
def prep():
    return json.loads((RES / "prepare_report.json").read_text())


@pytest.fixture(scope="module")
def neat():
    return pd.read_csv(ROOT / "data/processed/pxd079127_neat_log2_maxlfq.csv")


@pytest.fixture(scope="module")
def summary():
    return json.loads((RES / "analysis_summary.json").read_text())


def test_patient_of_parses_p_number():
    assert patient_of("20250919_SP_60SPD_ZauckeCoopWithHC_conv_p42_S1-D6_1_8828") == 42
    assert patient_of("no_patient_here") is None


def test_grouping_one_row_per_patient():
    for f in ["GroupingList_NeatPlasma_Analysis.txt",
              "GroupingList_BeadTreated_Plasma_Analysis.txt"]:
        d = parse_grouping(RAW / f)
        assert d["patient"].is_unique
        assert set(d["group"]) == {"TBI", "TBI_PT", "PT", "Healthy"}


def test_neat_group_counts(prep):
    assert prep["neat_group_counts"] == {"PT": 30, "TBI_PT": 29,
                                         "Healthy": 24, "TBI": 23}


def test_groups_consistent_between_fractions(prep):
    assert prep["group_disagreements_between_fractions"] == 0
    assert prep["patients_neat_only"] == [109]
    assert prep["patients_bead_only"] == [96]


def test_neat_matrix_shape_and_uniqueness(neat, prep):
    assert neat["patient"].is_unique
    assert len(neat) == 106
    assert prep["fractions"]["neat"]["matrix_genes"] == neat.shape[1] - 2


def test_neat_report_size_matches_pride(prep):
    assert prep["fractions"]["neat"]["size_matches_pride"] is True


def test_all_grouping_runs_labelled(prep):
    n = prep["fractions"]["neat"]
    assert n["grouping_runs_absent_from_report"] == []
    assert n["runs_in_report_not_in_grouping"] == 14


def test_panel_absent_in_neat_is_documented(prep, neat):
    # GFAP/S100B/UCHL1 have zero identifications in the neat-plasma report;
    # the pipeline must record that, not silently drop the panel question.
    n = prep["fractions"]["neat"]
    assert n["panel_rows_in_unfiltered_report"] == {
        "GFAP": 0, "S100B": 0, "UCHL1": 0}
    for g in ["GFAP", "S100B", "UCHL1"]:
        assert g not in neat.columns


def test_log2_values_plausible(neat):
    vals = neat.drop(columns=["patient", "group"]).values
    finite = vals[np.isfinite(vals)]
    assert finite.min() > 0 and finite.max() < 40


def test_bootstrap_auroc_bounds():
    rng = np.random.default_rng(0)
    y = (rng.random(60) > 0.5).astype(int)
    s = rng.random(60) + y
    lo, hi = bootstrap_auroc(y, s, n_boot=200)
    assert 0.0 <= lo <= hi <= 1.0


def test_calibration_curve_rows_sum_to_n():
    rng = np.random.default_rng(1)
    y = (rng.random(50) > 0.5).astype(int)
    p = rng.random(50)
    rows = calibration_curve(y, p)
    assert sum(r["n"] for r in rows) == 50


def test_evaluate_returns_oof_for_all():
    rng = np.random.default_rng(2)
    y = np.repeat([0, 1], 25)
    X = rng.normal(size=(50, 3)) + y[:, None]
    res = evaluate(X, y, lambda: Pipeline(
        [("sc", StandardScaler()), ("lr", LogisticRegression(max_iter=1000))]))
    assert len(res["oof"]) == 50 and not np.isnan(res["oof"]).any()
    assert 0.0 <= res["auroc"] <= 1.0


def test_neat_models_reported(summary):
    c = summary["fractions"]["neat"]["contrasts"]["any_tbi_vs_pt_no_tbi"]
    assert c["n_pos"] == 52 and c["n_neg"] == 30
    assert "full_proteome_elasticnet" in c["models"]
    assert "depth_only" in c["models"]
    primary = summary["fractions"]["neat"]["contrasts"]["tbi_pt_vs_pt"]
    assert primary["n_pos"] == 29 and primary["n_neg"] == 30
    assert "majority_class" in c["models"]
    assert c["panel_usable"] == []
    assert set(c["panel_dropped_below_30pct_detection"]) == {
        "GFAP", "S100B", "UCHL1"}


def test_ev_fraction_when_built(summary):
    ev = summary["fractions"].get("ev", {})
    if "contrasts" not in ev:
        pytest.skip("EV matrix not built yet")
    mat = pd.read_csv(ROOT / "data/processed/pxd079127_ev_log2_maxlfq.csv")
    assert mat["patient"].is_unique
    assert ev["n_patients"] == len(mat)
    c = ev["contrasts"]["any_tbi_vs_pt_no_tbi"]
    assert "full_proteome_elasticnet" in c["models"]
    panel = {r["gene"] for r in c["panel_differential"]}
    assert panel == {"S100B"}  # GFAP and UCHL1 are never identified in EV
    assert "full_proteome_beyond_depth_run_order" in c["models"]
