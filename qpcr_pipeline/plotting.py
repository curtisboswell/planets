"""Plots for construct activity summaries (summarize_activity() output)."""
from __future__ import annotations

import numpy as np
import matplotlib.pyplot as plt


def plot_activity_bar(summary, group_col="construct", figsize=(8, 5), title=None,
                       reference: str | None = None, color="#4C72B0", ref_color="#888888"):
    """Bar plot of mean log2 activity +/- 95% CI per group, sorted descending.
    `summary` is analysis.summarize_activity() output."""
    d = summary.sort_values("mean_log2_activity", ascending=False).reset_index(drop=True)
    x = np.arange(len(d))
    err = (d["CI95_hi"] - d["CI95_lo"]) / 2 if "CI95_hi" in d.columns else d["SEM"]
    colors = [ref_color if reference is not None and g == reference else color for g in d[group_col]]

    fig, ax = plt.subplots(figsize=figsize)
    ax.bar(x, d["mean_log2_activity"], yerr=err, color=colors, capsize=3, edgecolor="none")
    ax.axhline(0, color="black", lw=1)
    ax.set_xticks(x)
    ax.set_xticklabels(d[group_col], rotation=45, ha="right")
    ax.set_ylabel("Activity (log2 RNA/DNA)")
    ax.set_title(title or "Reporter activity by construct")
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    fig.tight_layout()
    return fig, ax


def plot_activity_replicates(log2_df, group_col="construct", value_col="log2_activity",
                              summary=None, figsize=(8, 5), title=None):
    """Strip plot of individual replicate log2 activity values per group,
    with the group mean +/- 95% CI overlaid (pass summarize_activity()
    output as `summary` to draw it; otherwise computed from log2_df)."""
    from . import analysis as _analysis

    if summary is None:
        summary = _analysis.summarize_activity(log2_df, group_col=group_col, value_col=value_col)
    order = summary.sort_values("mean_log2_activity", ascending=False)[group_col].tolist()
    pos = {g: i for i, g in enumerate(order)}

    fig, ax = plt.subplots(figsize=figsize)
    rng = np.random.default_rng(0)
    for _, row in log2_df.iterrows():
        g = row[group_col]
        if g not in pos:
            continue
        jitter = rng.uniform(-0.12, 0.12)
        ax.scatter(pos[g] + jitter, row[value_col], color="#4C72B0", s=25, alpha=0.7, zorder=2)

    for _, row in summary.iterrows():
        i = pos[row[group_col]]
        ax.errorbar(i, row["mean_log2_activity"],
                     yerr=(row["CI95_hi"] - row["CI95_lo"]) / 2 if "CI95_hi" in row else None,
                     fmt="_", color="black", markersize=20, markeredgewidth=2, capsize=4, zorder=3)

    ax.axhline(0, color="black", lw=1, ls="--")
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(order, rotation=45, ha="right")
    ax.set_ylabel("Activity (log2 RNA/DNA)")
    ax.set_title(title or "Reporter activity: replicates + mean 95% CI")
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    fig.tight_layout()
    return fig, ax
