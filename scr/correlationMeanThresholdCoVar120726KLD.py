#!/usr/bin/env python3

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import pearsonr

# --------------------------------------------------
# Input files
# --------------------------------------------------

file_a = "/Users/kdelbrid/Documents/computationalWork/postPipelineAnalysis120726KLD/data/5UTRCountsInputAndIP_A.txt"
file_b = "/Users/kdelbrid/Documents/computationalWork/postPipelineAnalysis120726KLD/data/5UTRCountsInputAndIP_B.txt"

# --------------------------------------------------
# Read files
# --------------------------------------------------

df_a = pd.read_csv(file_a, sep="\t")
df_b = pd.read_csv(file_b, sep="\t")

# --------------------------------------------------
# Calculate coefficient of variation (CV)
#
# CV = std(TE1, TE2, TE3) / mean(TE1, TE2, TE3)
#
# Using population standard deviation (ddof=0)
# --------------------------------------------------

te_cols = ["TE1", "TE2", "TE3"]

df_a["CV"] = (
    df_a[te_cols].std(axis=1, ddof=0)
    / df_a[te_cols].mean(axis=1)
)

df_b["CV"] = (
    df_b[te_cols].std(axis=1, ddof=0)
    / df_b[te_cols].mean(axis=1)
)

# --------------------------------------------------
# Merge matching UTRs
# --------------------------------------------------

merged = pd.merge(
    df_a,
    df_b,
    on="5'UTR",
    suffixes=("_A", "_B")
)

print(f"Matched {len(merged):,} UTRs between A and B")

# --------------------------------------------------
# CV thresholds
# --------------------------------------------------

cv_thresholds = [
    0.05,
    0.10,
    0.20,
    0.30
]

# --------------------------------------------------
# Generate correlation plots
# --------------------------------------------------

for threshold in cv_thresholds:

    plot_df = merged[
        (merged["CV_A"] <= threshold) &
        (merged["CV_B"] <= threshold)
    ][[
        "Mean_TE_A",
        "Mean_TE_B"
    ]].dropna()

    n = len(plot_df)

    if n < 3:
        print(
            f"Skipping CV <= {threshold}: "
            f"only {n} UTRs passed filtering."
        )
        continue

    x = plot_df["Mean_TE_A"]
    y = plot_df["Mean_TE_B"]

    r, p = pearsonr(x, y)

    # --------------------------------------------------
    # Create plot
    # --------------------------------------------------

    fig, ax = plt.subplots(
        figsize=(6, 6)
    )

    ax.scatter(
        x,
        y,
        alpha=0.5,
        s=10
    )

    # Linear fit
    slope, intercept = np.polyfit(
        x,
        y,
        1
    )

    x_line = np.array([
        x.min(),
        x.max()
    ])

    y_line = slope * x_line + intercept

    ax.plot(
        x_line,
        y_line,
        color="red",
        linewidth=2,
        label="Linear fit"
    )

    # Identity line
    min_val = min(
        x.min(),
        y.min()
    )

    max_val = max(
        x.max(),
        y.max()
    )

    ax.plot(
        [min_val, max_val],
        [min_val, max_val],
        "k--",
        alpha=0.5,
        label="y = x"
    )

    ax.set_xlim(
        min_val,
        max_val
    )

    ax.set_ylim(
        min_val,
        max_val
    )

    ax.set_title(
        f"Mean_TE Correlation\n"
        f"CV ≤ {threshold}"
    )

    ax.set_xlabel(
        "Mean_TE (Sample A)"
    )

    ax.set_ylabel(
        "Mean_TE (Sample B)"
    )

    ax.text(
        0.05,
        0.95,
        f"R = {r:.3f}\nP = {p:.2e}\nN = {len(plot_df)}",
        transform=ax.transAxes,
        verticalalignment="top",
        bbox=dict(facecolor="white", alpha=0.8)
    )

    plt.tight_layout()

    # Safe filename
    threshold_str = str(threshold).replace(".", "p")

    output_file = (
        f"MeanTE_CVthreshold_{threshold_str}.png"
    )

    plt.savefig(
        output_file,
        dpi=300,
        bbox_inches="tight"
    )

    plt.close()

    print(
        f"Saved {output_file} "
        f"(N={n}, R={r:.3f})"
    )

print("Finished.")