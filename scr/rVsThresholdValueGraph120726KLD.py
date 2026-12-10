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

thresholds = [20, 50, 100, 200, 500, 1000, 2000, 5000, 10000]

# --------------------------------------------------
# Store results
# --------------------------------------------------

threshold_values = []
r_values = []
n_values = []

# --------------------------------------------------
# Calculate R at each threshold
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
            f"Skipping threshold {threshold}: only {n} UTRs passed"
        )
        continue

    x = plot_df["Mean_TE_A"]
    y = plot_df["Mean_TE_B"]

    r, p = pearsonr(x, y)

    threshold_values.append(threshold)
    r_values.append(r)
    n_values.append(n)

    print(
        f"Threshold={threshold:5d} "
        f"N={n:6d} "
        f"R={r:.4f}"
    )

# --------------------------------------------------
# Plot R vs Threshold
# --------------------------------------------------

fig, ax = plt.subplots(figsize=(8, 6))

ax.plot(
    threshold_values,
    r_values,
    marker="o",
    linewidth=2
)

# Label each point with N
for t, r, n in zip(
        threshold_values,
        r_values,
        n_values):

    ax.annotate(
        f"N={n}",
        (t, r),
        textcoords="offset points",
        xytext=(0, 8),
        ha="center",
        fontsize=8
    )

ax.set_xscale("log")  # optional
ax.set_xlabel("Threshold (Input + IP)")
ax.set_ylabel("Pearson R")
ax.set_title("Mean_TE Correlation vs Count Threshold")

ax.grid(True, alpha=0.3)

plt.tight_layout()

plt.savefig(
    "MeanTE_R_vs_threshold.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close()

print("Saved MeanTE_R_vs_threshold.png")