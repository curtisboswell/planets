import numpy as np
import pandas as pd
import pytest

from qpcr_pipeline import analysis


def test_quantity_from_ct_basic():
    # efficiency=2: one extra cycle halves the starting quantity ratio
    q1 = analysis.quantity_from_ct(20, efficiency=2.0)
    q2 = analysis.quantity_from_ct(21, efficiency=2.0)
    assert q1 / q2 == pytest.approx(2.0)


def test_average_technical_replicates_excludes_undetermined():
    df = pd.DataFrame({
        "sample_name": ["s1"] * 3,
        "target_name": ["t1"] * 3,
        "ct": [20.0, 20.4, np.nan],
        "ct_undetermined": [False, False, True],
    })
    out = analysis.average_technical_replicates(df, group_cols=["sample_name", "target_name"])
    assert out.loc[0, "n_wells"] == 3
    assert out.loc[0, "n_detected"] == 2
    assert out.loc[0, "ct"] == pytest.approx(20.2)


def test_delta_ct():
    df = pd.DataFrame({
        "sample_name": ["s1", "s1"],
        "target_name": ["MYC", "GAPDH"],
        "ct": [25.0, 20.0],
    })
    out = analysis.delta_ct(df, reference_target="GAPDH", group_cols=["sample_name"])
    myc_row = out[out["target_name"] == "MYC"].iloc[0]
    assert myc_row["delta_ct"] == pytest.approx(5.0)


def test_delta_delta_ct_reference_sample_is_zero():
    df = pd.DataFrame({
        "sample_name": ["ctrl", "ctrl", "treat", "treat"],
        "target_name": ["MYC", "GAPDH", "MYC", "GAPDH"],
        "ct": [25.0, 20.0, 22.0, 20.1],
    })
    out = analysis.delta_delta_ct(df, reference_target="GAPDH", reference_sample="ctrl",
                                    group_cols=["sample_name"])
    ctrl_myc = out[(out.sample_name == "ctrl") & (out.target_name == "MYC")].iloc[0]
    assert ctrl_myc["delta_delta_ct"] == pytest.approx(0.0)
    assert ctrl_myc["fold_change"] == pytest.approx(1.0)

    treat_myc = out[(out.sample_name == "treat") & (out.target_name == "MYC")].iloc[0]
    # delta_ct(treat) = 22.0-20.1=1.9; delta_ct(ctrl)=5.0; ddct=1.9-5.0=-3.1
    assert treat_myc["delta_delta_ct"] == pytest.approx(-3.1)
    assert treat_myc["fold_change"] == pytest.approx(2 ** 3.1)


def test_compute_activity_matches_hand_calculation():
    # 2 constructs x 2 replicates, exact Ct chosen so activity is a round number
    df = pd.DataFrame({
        "construct": ["A", "A", "A", "A", "B", "B", "B", "B"],
        "replicate": [1, 1, 2, 2, 1, 1, 2, 2],
        "nucleic_acid": ["DNA", "RNA", "DNA", "RNA", "DNA", "RNA", "DNA", "RNA"],
        # A: ct_dna - ct_rna = 1 cycle -> activity = 2**1 = 2
        # B: ct_dna - ct_rna = 3 cycles -> activity = 2**3 = 8
        "ct": [24.0, 23.0, 24.0, 23.0, 24.0, 21.0, 24.0, 21.0],
    })
    act = analysis.compute_activity(df, group_cols=["construct", "replicate"])
    a_vals = act[act.construct == "A"]["activity"].tolist()
    b_vals = act[act.construct == "B"]["activity"].tolist()
    assert a_vals == pytest.approx([2.0, 2.0])
    assert b_vals == pytest.approx([8.0, 8.0])


def test_compute_activity_with_reference_target_normalization():
    # DNA and RNA each have a spike-in reference target with different recovery
    # efficiency; activity should be computed on the double-normalized value.
    df = pd.DataFrame({
        "construct": ["A"] * 4,
        "replicate": [1] * 4,
        "nucleic_acid": ["DNA", "DNA", "RNA", "RNA"],
        "target_name": ["Reporter", "Spike", "Reporter", "Spike"],
        "ct": [24.0, 20.0, 21.0, 20.0],
    })
    act = analysis.compute_activity(df, group_cols=["construct", "replicate"],
                                     reference_target="Spike")
    # delta_ct_dna = 24-20 = 4; delta_ct_rna = 21-20 = 1; activity = 2**(4-1) = 8
    assert act["activity"].iloc[0] == pytest.approx(8.0)


def test_compute_activity_drops_unmatched_and_warns():
    df = pd.DataFrame({
        "construct": ["A", "A", "B"],
        "replicate": [1, 1, 1],
        "nucleic_acid": ["DNA", "RNA", "DNA"],  # B has no RNA row
        "ct": [24.0, 23.0, 24.0],
    })
    with pytest.warns(UserWarning):
        act = analysis.compute_activity(df, group_cols=["construct", "replicate"])
    assert list(act["construct"]) == ["A"]


def test_summarize_and_compare_to_reference():
    log2_df = pd.DataFrame({
        "construct": ["ref", "ref", "ref", "hit", "hit", "hit"],
        "log2_activity": [0.0, 0.1, -0.1, 3.0, 2.9, 3.1],
    })
    summary = analysis.summarize_activity(log2_df, group_col="construct")
    assert summary.iloc[0]["construct"] == "hit"  # sorted descending by mean
    assert summary[summary.construct == "ref"]["mean_log2_activity"].iloc[0] == pytest.approx(0.0, abs=1e-9)

    comp = analysis.compare_to_reference(log2_df, group_col="construct", reference="ref")
    assert comp.iloc[0]["construct"] == "hit"
    assert comp.iloc[0]["delta_log2"] == pytest.approx(3.0, abs=1e-9)
    assert comp.iloc[0]["p_value"] < 0.01


def test_estimate_efficiency_perfect_curve():
    # Perfect doubling: Ct decreases by log2(10)=3.32 per 10x quantity increase
    quantities = [1, 10, 100, 1000]
    cts = [30 - 3.3219 * np.log10(q) for q in quantities]
    df = pd.DataFrame({
        "target_name": ["T"] * 4,
        "task": ["STANDARD"] * 4,
        "ct": cts,
        "quantity": quantities,
    })
    eff, slope, intercept, r2 = analysis.estimate_efficiency(df, "T")
    assert eff == pytest.approx(2.0, rel=1e-3)
    assert r2 == pytest.approx(1.0, abs=1e-6)
