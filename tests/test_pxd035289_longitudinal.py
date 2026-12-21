"""CSF kinetics code, tested on synthetic data with a known answer.

The real channel map is not in the repository; a test that uses it runs
only where the file is present locally.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import pxd035289_longitudinal as L  # noqa: E402


def test_channel_names():
    assert L.column_name("Set 1", "126") == "Reporter intensity corrected 1 Set1"
    assert L.column_name("Set 10", "131C") == "Reporter intensity corrected 11 Set10"


def test_reference_ratio_removes_set_offset():
    cols = [f"Reporter intensity corrected {i} Set{s}" for s in (1, 2) for i in (1, 2, 3)]
    base = np.array([[10.0], [12.0], [8.0], [11.0]])
    vals = np.repeat(base, 6, axis=1)
    vals[:, 3:] += np.array([[3.0], [-1.0], [0.5], [2.0]])  # protein-specific set-2 effect
    mat = pd.DataFrame(vals, columns=cols)
    r = L.reference_ratio(mat)
    sample_cols = [c for c in cols if not c.startswith("Reporter intensity corrected 1 ")]
    assert np.allclose(r[sample_cols].values, 0.0)
    assert r["Reporter intensity corrected 1 Set1"].isna().all()


def _synthetic_long(k_by_gene, n_pat=30, seed=0, a_by_gene=None):
    rng = np.random.default_rng(seed)
    rows = []
    for gene, k in k_by_gene.items():
        a0 = (a_by_gene or {}).get(gene, 4.0)
        for i in range(12):
            rows.append({"gene": gene, "patient": f"c{i}", "group": "control",
                         "day": np.nan, "set_n": 1, "value": rng.normal(0, 0.2)})
        for p in range(n_pat):
            A = a0 + rng.normal(0, 0.3)
            for d in L.DAYS:
                rows.append({"gene": gene, "patient": f"p{p}", "group": "tbi", "day": d,
                             "set_n": 2, "value": A * np.exp(-k * d) + rng.normal(0, 0.2)})
    return pd.DataFrame(rows)


def test_decay_model_recovers_rates_and_their_order():
    Ldf = _synthetic_long({"GFAP": 0.2, "S100B": 0.2, "UCHL1": 0.6})
    res = L.decay_analysis(Ldf, n_boot=100)
    assert abs(res["fits"]["GFAP"]["k_per_day"] - 0.2) < 0.05
    assert abs(res["fits"]["UCHL1"]["k_per_day"] - 0.6) < 0.12
    d = res["differences"]["k_GFAP_minus_k_UCHL1"]
    assert d["ci95"][1] < 0
    same = res["differences"]["k_GFAP_minus_k_S100B"]
    assert same["ci95"][0] < 0 < same["ci95"][1]


def test_linear_slope_is_biased_by_baseline_floor():
    """Why the decay model is needed: a fast protein that starts lower and
    reaches baseline early gets a shallower straight-line slope than a slow
    one (the pattern seen for UCHL1 vs GFAP in the real data)."""
    Ldf = _synthetic_long({"GFAP": 0.25, "S100B": 0.25, "UCHL1": 0.5},
                          a_by_gene={"GFAP": 4.0, "S100B": 4.0, "UCHL1": 2.5})
    t = Ldf[Ldf.group == "tbi"]
    slope = {g: np.polyfit(t[t.gene == g].day, t[t.gene == g].value, 1)[0]
             for g in ("GFAP", "UCHL1")}
    assert slope["UCHL1"] > slope["GFAP"]  # UCHL1 looks slower by slope ...
    res = L.decay_analysis(Ldf, n_boot=50)
    assert res["fits"]["UCHL1"]["k_per_day"] > res["fits"]["GFAP"]["k_per_day"]  # ... but is faster


def test_load_channel_map_drops_references_and_blanks(tmp_path):
    p = tmp_path / "map.csv"
    pd.DataFrame([
        {"set": "Set 1", "channel": "126", "label": "pool", "sample_id": "", "group": "",
         "day": "", "sex_pt_info": "", "role": "pooled_internal_reference"},
        {"set": "Set 1", "channel": "127N", "label": "61_ctr", "sample_id": "61",
         "group": "Control", "day": "", "sex_pt_info": "", "role": "sample"},
        {"set": "Set 1", "channel": "127C", "label": "25_D0", "sample_id": "25",
         "group": "TBI", "day": "D0", "sex_pt_info": "", "role": "sample"},
        {"set": "Set 3", "channel": "128N", "label": "", "sample_id": "", "group": "",
         "day": "", "sex_pt_info": "", "role": "blank"},
    ]).to_csv(p, index=False)
    ann = L.load_channel_map(p)
    assert len(ann) == 2
    assert set(ann["group"]) == {"control", "tbi"}
    assert ann.loc[ann.group == "tbi", "day"].iloc[0] == 0
    assert "sex_pt_info" not in ann.columns


def test_committed_results_match_design():
    p = ROOT / "results/pxd035289/analysis_summary.json"
    s = json.loads(p.read_text())
    assert s["n_samples"] == 91 and s["n_controls"] == 11
    assert s["primary_normalisation"] == "reference_ratio"
    rr = s["normalisations"]["reference_ratio"]
    rows = {(r["gene"], r["day"]): r for r in rr["panel_day_vs_control"]}
    assert rows[("GFAP", 0)]["cross_set_comparison"] is False
    assert rows[("GFAP", 4)]["cross_set_comparison"] is True


@pytest.mark.skipif(not L.DEFAULT_MAP.exists(), reason="private channel map not present")
def test_real_map_counts():
    ann = L.load_channel_map(L.DEFAULT_MAP)
    assert len(ann) == 91
    assert ann.loc[ann.group == "control", "set_n"].max() == 3
    assert ann.loc[ann.group == "tbi", "patient"].nunique() == 21
