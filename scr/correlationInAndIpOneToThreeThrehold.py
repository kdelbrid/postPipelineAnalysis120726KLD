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
# Merge on UTR
# --------------------------------------------------

merged = pd.merge(
    df_a,
    df_b,
    on="5'UTR",
    suffixes=("_A", "_B")
)

thresholds = [20, 50, 100, 200, 500]

# --------------------------------------------------
# Generate one figure per threshold
# --------------------------------------------------

for threshold in thresholds:

    fig, axes = plt.subplots(
        1,
        3,
        figsize=(18, 6)
    )

    for ax, te_num in zip(axes, [1, 2, 3]):

        te_col_a = f"TE{te_num}_A"
        te_col_b = f"TE{te_num}_B"

        input_col_a = f"Input{te_num}_A"
        input_col_b = f"Input{te_num}_B"

        ip_col_a = f"IP{te_num}_A"
        ip_col_b = f"IP{te_num}_B"

        a_sum = merged[input_col_a] + merged[ip_col_a]
        b_sum = merged[input_col_b] + merged[ip_col_b]

        plot_df = merged[
            (a_sum > threshold) &
            (b_sum > threshold)
        ][[te_col_a, te_col_b]].dropna()

        n = len(plot_df)

        if n < 3:
            ax.set_title(
                f"TE{te_num}\nInsufficient data"
            )
            continue

        x = plot_df[te_col_a]
        y = plot_df[te_col_b]

        r, p = pearsonr(x, y)

        ax.scatter(
            x,
            y,
            alpha=0.5,
            s=10
        )

        # regression line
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
            linewidth=2
        )

        # identity line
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
            alpha=0.5
        )

        ax.set_xlim(min_val, max_val)
        ax.set_ylim(min_val, max_val)

        ax.set_title(f"TE{te_num}")

        ax.set_xlabel("Sample A")
        ax.set_ylabel("Sample B")

        
        ax.text(
            0.05,
            0.95,
            f"R = {r:.3f}\nP = {p:.2e}\nN = {len(plot_df)}",
            transform=ax.transAxes,
            verticalalignment="top",
            bbox=dict(facecolor="white", alpha=0.8)
        )
    

    fig.suptitle(
        f"TE Correlations\n(Input + IP > {threshold} in both A and B)",
        fontsize=16
    )

    plt.tight_layout(
        rect=[0, 0, 1, 0.93]
    )

    output_file = (
        f"TE_correlations_threshold_{threshold}.png"
    )

    plt.savefig(
        output_file,
        dpi=300,
        bbox_inches="tight"
    )

    plt.close()

    print(f"Saved {output_file}")