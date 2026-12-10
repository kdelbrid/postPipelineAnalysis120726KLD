#!/usr/bin/env python3

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import pearsonr

# ------------------------------------------------------------------
# File paths
# ------------------------------------------------------------------

file_a = "/Users/kdelbrid/Documents/computationalWork/postPipelineAnalysis120726KLD/data/5UTRCountsInputAndIP_A.txt"
file_b = "/Users/kdelbrid/Documents/computationalWork/postPipelineAnalysis120726KLD/data/5UTRCountsInputAndIP_B.txt"

# ------------------------------------------------------------------
# Load data
# ------------------------------------------------------------------

df_a = pd.read_csv(file_a, sep="\t")
df_b = pd.read_csv(file_b, sep="\t")

# ------------------------------------------------------------------
# Merge on matching 5'UTR values
# ------------------------------------------------------------------

merged = pd.merge(
    df_a[["5'UTR", "TE1", "TE2", "TE3"]],
    df_b[["5'UTR", "TE1", "TE2", "TE3"]],
    on="5'UTR",
    suffixes=("_A", "_B")
)

print(f"Matched {len(merged):,} UTRs between A and B")

# ------------------------------------------------------------------
# Plot correlations
# ------------------------------------------------------------------

fig, axes = plt.subplots(1, 3, figsize=(18, 6))

for ax, te in zip(axes, ["TE1", "TE2", "TE3"]):

    col_a = f"{te}_A"
    col_b = f"{te}_B"

    plot_df = merged[[col_a, col_b]].dropna()

    x = plot_df[col_a]
    y = plot_df[col_b]

    r, p = pearsonr(x, y)

    ax.scatter(
        x,
        y,
        alpha=0.5,
        s=10
    )

    # regression line
    slope, intercept = np.polyfit(x, y, 1)

    x_line = np.array([x.min(), x.max()])
    y_line = slope * x_line + intercept

    ax.plot(
        x_line,
        y_line,
        color="red",
        linewidth=2,
        label="Fit"
    )

    # identity line
    min_val = min(x.min(), y.min())
    max_val = max(x.max(), y.max())

    ax.plot(
        [min_val, max_val],
        [min_val, max_val],
        "k--",
        alpha=0.5,
        label="y=x"
    )

    ax.set_xlim(min_val, max_val)
    ax.set_ylim(min_val, max_val)

    ax.set_title(f"{te}: A vs B")
    ax.set_xlabel(f"{te} A")
    ax.set_ylabel(f"{te} B")

    ax.text(
        0.05,
        0.95,
        f"R = {r:.3f}\nP = {p:.2e}\nN = {len(plot_df)}",
        transform=ax.transAxes,
        verticalalignment="top",
        bbox=dict(facecolor="white", alpha=0.8)
    )

plt.tight_layout()

output_file = "TE_correlations_A_vs_B.png"

plt.savefig(
    output_file,
    dpi=300,
    bbox_inches="tight"
)

plt.close()

print(f"Saved {output_file}")