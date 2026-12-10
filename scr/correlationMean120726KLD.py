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
# Merge on matching UTRs
# --------------------------------------------------

merged = pd.merge(
    df_a,
    df_b,
    on="5'UTR",
    suffixes=("_A", "_B")
)

print(f"Matched {len(merged):,} UTRs between A and B")

# --------------------------------------------------
# Thresholds
# --------------------------------------------------

thresholds = [20, 50, 100, 200, 500, 1000, 2000, 5000]

# --------------------------------------------------
# Generate one Mean_TE correlation plot per threshold
# --------------------------------------------------

for threshold in thresholds:

    keep_mask = (
        ((merged["Input1_A"] + merged["IP1_A"]) > threshold) &
        ((merged["Input2_A"] + merged["IP2_A"]) > threshold) &
        ((merged["Input3_A"] + merged["IP3_A"]) > threshold) &
        ((merged["Input1_B"] + merged["IP1_B"]) > threshold) &
        ((merged["Input2_B"] + merged["IP2_B"]) > threshold) &
        ((merged["Input3_B"] + merged["IP3_B"]) > threshold)
    )

    plot_df = merged.loc[
        keep_mask,
        ["Mean_TE_A", "Mean_TE_B"]
    ].dropna()

    n = len(plot_df)

    if n < 3:
        print(
            f"Skipping threshold {threshold}: "
            f"only {n} UTRs passed filtering."
        )
        continue

    x = plot_df["Mean_TE_A"]
    y = plot_df["Mean_TE_B"]

    r, p = pearsonr(x, y)

    fig, ax = plt.subplots(
        figsize=(6, 6)
    )

    # Scatter plot
    ax.scatter(
        x,
        y,
        alpha=0.5,
        s=10
    )

    # Regression line
    slope, intercept = np.polyfit(x, y, 1)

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

    # Identity line y=x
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
        label="y=x"
    )

    ax.set_xlim(min_val, max_val)
    ax.set_ylim(min_val, max_val)

    ax.set_title(
        f"Mean_TE Correlation\n"
        f"All (Input+IP) Pairs > {threshold}"
    )

    ax.set_xlabel("Mean_TE (Sample A)")
    ax.set_ylabel("Mean_TE (Sample B)")

    ax.text(
        0.05,
        0.95,
        f"R = {r:.3f}\nP = {p:.2e}\nN = {len(plot_df)}",
        transform=ax.transAxes,
        verticalalignment="top",
        bbox=dict(facecolor="white", alpha=0.8)
    )

    plt.tight_layout()

    output_file = (
        f"MeanTE_correlation_threshold_{threshold}.png"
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