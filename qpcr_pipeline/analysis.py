"""Ct -> quantity -> activity math.

Conventions (kept consistent with the lab's hexstarrseq-activity NGS
pipeline where the concepts overlap):

- Activity = RNA / DNA, computed per biological replicate.
- Averaging and error bars are computed in log2 space, since ratios are
  multiplicative/right-skewed and log2 symmetrizes them so mean +/- SD/SEM
  and t-based CIs are valid at small n.
- Condition/construct comparisons use a per-group Welch t-test on log2
  values with Benjamini-Hochberg FDR across the comparisons made.

Core relative-quantification identity (efficiency E, default 2.0 i.e. Ct
doubles quantity every cycle): quantity = E^(-Ct), so for a target measured
in two conditions,

    ratio = quantity_2 / quantity_1 = E^(-(Ct_2 - Ct_1)) = E^(-delta_Ct)

Activity is this ratio applied to RNA vs DNA Ct of the *same* reporter
target/construct. If a reference/normalizer target is supplied (e.g. a
spike-in or amplicon that controls for extraction/RT efficiency), Ct is
first expressed as delta_Ct against that reference within each DNA/RNA
sample (standard ddCt), and activity uses the double-normalized value.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats

DEFAULT_EFFICIENCY = 2.0


def average_technical_replicates(df: pd.DataFrame, group_cols) -> pd.DataFrame:
    """Collapse technical replicate wells (same group_cols) to one row with
    mean Ct, Ct SD across wells, and n_wells. Wells with ct_undetermined are
    excluded from the mean but counted."""
    group_cols = list(group_cols)
    df = df.copy()
    df["_undet"] = df.get("ct_undetermined", False)
    rows = []
    for keys, g in df.groupby(group_cols, dropna=False):
        keys = keys if isinstance(keys, tuple) else (keys,)
        detected = g.loc[~g["_undet"], "ct"]
        rows.append(
            dict(zip(group_cols, keys),
                 ct=detected.mean() if len(detected) else np.nan,
                 ct_sd=detected.std(ddof=1) if len(detected) > 1 else np.nan,
                 n_wells=len(g),
                 n_detected=len(detected))
        )
    return pd.DataFrame(rows)


def quantity_from_ct(ct, efficiency: float = DEFAULT_EFFICIENCY):
    """Relative quantity = efficiency ** (-Ct)."""
    return np.power(efficiency, -np.asarray(ct, dtype=float))


def estimate_efficiency(df: pd.DataFrame, target_name: str, task_label: str = "STANDARD",
                         quantity_col: str = "quantity"):
    """Fit a standard curve (Ct vs log10 quantity) for one target and return
    (efficiency, slope, intercept, r_squared).

    efficiency = 10 ** (-1 / slope); slope = -3.32 (i.e. efficiency = 2.0)
    is a perfectly efficient reaction. Requires the sheet to include wells
    with Task == task_label and a numeric quantity_col (starting quantity /
    copy number of the standard).
    """
    std = df[(df["target_name"] == target_name) & (df.get("task") == task_label)]
    if quantity_col not in std.columns:
        raise ValueError(f"No '{quantity_col}' column found for standard curve wells.")
    std = std.dropna(subset=["ct", quantity_col])
    if len(std) < 2:
        raise ValueError(f"Need >=2 standard wells for target '{target_name}' to fit a curve.")
    x = np.log10(std[quantity_col].astype(float))
    y = std["ct"].astype(float)
    slope, intercept, r, _, _ = stats.linregress(x, y)
    efficiency = 10 ** (-1 / slope)
    return efficiency, slope, intercept, r ** 2


def delta_ct(df: pd.DataFrame, reference_target: str, group_cols) -> pd.DataFrame:
    """delta_Ct = Ct(target) - Ct(reference_target), joined within group_cols
    (e.g. sample_name, or construct+nucleic_acid+replicate). df must have one
    row per (group_cols, target_name) with a `ct` column (average technical
    replicates first if needed)."""
    group_cols = list(group_cols)
    ref = df[df["target_name"] == reference_target][group_cols + ["ct"]].rename(
        columns={"ct": "ct_ref"})
    out = df.merge(ref, on=group_cols, how="left", suffixes=("", "_ref"))
    out["delta_ct"] = out["ct"] - out["ct_ref"]
    return out


def delta_delta_ct(df: pd.DataFrame, reference_target: str, reference_sample: str,
                    group_cols, sample_col: str = "sample_name",
                    efficiency: float = DEFAULT_EFFICIENCY) -> pd.DataFrame:
    """Standard ddCt relative quantification: fold change of each sample
    relative to `reference_sample`, both first normalized to
    `reference_target` within the same sample. Returns df with delta_ct,
    delta_delta_ct, fold_change columns."""
    dct = delta_ct(df, reference_target, group_cols)
    ref_row = dct[dct[sample_col] == reference_sample][["target_name", "delta_ct"]].rename(
        columns={"delta_ct": "delta_ct_ref_sample"})
    out = dct.merge(ref_row, on="target_name", how="left")
    out["delta_delta_ct"] = out["delta_ct"] - out["delta_ct_ref_sample"]
    out["fold_change"] = np.power(efficiency, -out["delta_delta_ct"])
    return out


def compute_activity(
    df: pd.DataFrame,
    dna_task: str = "DNA",
    rna_task: str = "RNA",
    group_cols=("construct", "replicate"),
    nucleic_acid_col: str = "nucleic_acid",
    reference_target: str | None = None,
    efficiency: float = DEFAULT_EFFICIENCY,
) -> pd.DataFrame:
    """Per-replicate activity = RNA quantity / DNA quantity for matched
    DNA/RNA samples of the same construct+replicate.

    df must already carry `nucleic_acid` ("DNA"/"RNA"), have one row per
    (group_cols, nucleic_acid[, target_name]) with a `ct` column (run
    average_technical_replicates first), and dna_task/rna_task select which
    rows are which (pass values found in nucleic_acid_col; the task/task
    label names are historical - nucleic_acid_col is what's actually used).

    If reference_target is given, Ct is first expressed as delta_Ct against
    that target within each DNA/RNA sample (controls for extraction/RT
    efficiency); activity is then computed from the double-normalized value
    (standard ddCt), equivalent to (RNA/RNA_ref) / (DNA/DNA_ref).
    """
    group_cols = list(group_cols)
    work = df.copy()
    if reference_target is not None:
        work = delta_ct(work, reference_target, group_cols + [nucleic_acid_col])
        work = work[work["target_name"] != reference_target]
        ct_col = "delta_ct"
    else:
        ct_col = "ct"

    dna = work[work[nucleic_acid_col] == dna_task][group_cols + [ct_col]].rename(
        columns={ct_col: "ct_dna"})
    rna = work[work[nucleic_acid_col] == rna_task][group_cols + [ct_col]].rename(
        columns={ct_col: "ct_rna"})
    merged = dna.merge(rna, on=group_cols, how="inner")

    n_dna, n_rna, n_merged = len(dna), len(rna), len(merged)
    if n_merged < max(n_dna, n_rna):
        dropped = max(n_dna, n_rna) - n_merged
        import warnings
        warnings.warn(
            f"{dropped} sample(s) had DNA and/or RNA Ct but not both matched on "
            f"{group_cols}; they were dropped from activity calculation."
        )

    merged["activity"] = np.power(efficiency, merged["ct_dna"] - merged["ct_rna"])
    return merged


def log2_activity(activity_df: pd.DataFrame, activity_col: str = "activity") -> pd.DataFrame:
    out = activity_df.copy()
    out["log2_activity"] = np.log2(out[activity_col])
    return out


def summarize_activity(log2_df: pd.DataFrame, group_col="construct",
                        value_col: str = "log2_activity", ci: float = 0.95) -> pd.DataFrame:
    """Per-group mean/SD/SEM/t-based CI of log2 activity across replicates."""
    rows = []
    for key, g in log2_df.groupby(group_col, dropna=False):
        vals = g[value_col].dropna()
        n = len(vals)
        mean = vals.mean()
        sd = vals.std(ddof=1) if n > 1 else np.nan
        sem = sd / np.sqrt(n) if n > 1 else np.nan
        if n > 1:
            tcrit = stats.t.ppf(0.5 + ci / 2, df=n - 1)
            lo, hi = mean - tcrit * sem, mean + tcrit * sem
        else:
            lo = hi = np.nan
        rows.append({
            group_col: key, "n": n, "mean_log2_activity": mean,
            "SD": sd, "SEM": sem,
            f"CI{int(ci * 100)}_lo": lo, f"CI{int(ci * 100)}_hi": hi,
            "mean_activity": 2 ** mean if pd.notna(mean) else np.nan,
        })
    return pd.DataFrame(rows).sort_values("mean_log2_activity", ascending=False).reset_index(drop=True)


def compare_to_reference(log2_df: pd.DataFrame, group_col: str, reference: str,
                          value_col: str = "log2_activity") -> pd.DataFrame:
    """Welch t-test of each group's log2 activity vs a named reference group
    (e.g. minimal-promoter-only construct), with BH-FDR across all
    comparisons made. delta_log2 > 0 means more active than the reference."""
    ref_vals = log2_df.loc[log2_df[group_col] == reference, value_col].dropna()
    if len(ref_vals) < 2:
        raise ValueError(f"Reference group '{reference}' needs >=2 replicates for a t-test.")
    rows = []
    for key, g in log2_df.groupby(group_col, dropna=False):
        if key == reference:
            continue
        vals = g[value_col].dropna()
        if len(vals) < 2:
            rows.append({group_col: key, "n": len(vals), "delta_log2": np.nan,
                         "t_stat": np.nan, "p_value": np.nan})
            continue
        t, p = stats.ttest_ind(vals, ref_vals, equal_var=False)
        rows.append({
            group_col: key, "n": len(vals),
            "mean_log2_activity": vals.mean(),
            "reference_mean_log2_activity": ref_vals.mean(),
            "delta_log2": vals.mean() - ref_vals.mean(),
            "t_stat": t, "p_value": p,
        })
    out = pd.DataFrame(rows)
    out["q_value"] = stats.false_discovery_control(out["p_value"].fillna(1.0), method="bh")
    return out.sort_values("delta_log2", ascending=False).reset_index(drop=True)
