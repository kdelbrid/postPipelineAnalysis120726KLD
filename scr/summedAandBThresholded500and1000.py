#!/usr/bin/env python3
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import pearsonr
import pandas as pd
from scipy.stats import pearsonr

# --------------------------------------------------
# Load files
# --------------------------------------------------

a = pd.read_csv(
    "/Users/kdelbrid/Documents/computationalWork/postPipelineAnalysis120726KLD/data/5UTRCountsInputAndIP_A.txt",
    sep=r"\s+"
)

b = pd.read_csv(
    "/Users/kdelbrid/Documents/computationalWork/postPipelineAnalysis120726KLD/data/5UTRCountsInputAndIP_B.txt",
    sep=r"\s+"
)

# --------------------------------------------------
# Merge technical replicates
# --------------------------------------------------

df = a.merge(
    b,
    on="5'UTR",
    suffixes=("_A", "_B")
)

# --------------------------------------------------
# Sum technical replicates
# --------------------------------------------------

df["Rep1_Input"] = df["Input1_A"] + df["Input1_B"]
df["Rep1_IP"]    = df["IP1_A"]    + df["IP1_B"]

df["Rep2_Input"] = df["Input2_A"] + df["Input2_B"]
df["Rep2_IP"]    = df["IP2_A"]    + df["IP2_B"]

df["Rep3_Input"] = df["Input3_A"] + df["Input3_B"]
df["Rep3_IP"]    = df["IP3_A"]    + df["IP3_B"]

# --------------------------------------------------
# Total reads per biological replicate
# --------------------------------------------------

df["Rep1_Total"] = df["Rep1_Input"] + df["Rep1_IP"]
df["Rep2_Total"] = df["Rep2_Input"] + df["Rep2_IP"]
df["Rep3_Total"] = df["Rep3_Input"] + df["Rep3_IP"]

# --------------------------------------------------
# Make output table containing summed counts
# --------------------------------------------------

combined_table = df[
    [
        "5'UTR",
        "Rep1_Input",
        "Rep1_IP",
        "Rep1_Total",
        "Rep2_Input",
        "Rep2_IP",
        "Rep2_Total",
        "Rep3_Input",
        "Rep3_IP",
        "Rep3_Total"
    ]
].copy()

combined_table.to_csv(
    "CombinedTechnicalReplicates.tsv",
    sep="\t",
    index=False
)

# --------------------------------------------------
# 500-read threshold table
# --------------------------------------------------

table500 = combined_table[
    (combined_table["Rep1_Total"] >= 500) &
    (combined_table["Rep2_Total"] >= 500) &
    (combined_table["Rep3_Total"] >= 500)
].copy()

table500.to_csv(
    "UTRs_AllReps_500plus.tsv",
    sep="\t",
    index=False
)

# --------------------------------------------------
# 1000-read threshold table
# --------------------------------------------------

table1000 = combined_table[
    (combined_table["Rep1_Total"] >= 1000) &
    (combined_table["Rep2_Total"] >= 1000) &
    (combined_table["Rep3_Total"] >= 1000)
].copy()

table1000.to_csv(
    "UTRs_AllReps_1000plus.tsv",
    sep="\t",
    index=False
)

# --------------------------------------------------
# Pearson correlation function
# --------------------------------------------------

def calculate_correlations(df, label):

    print("\n" + "=" * 60)
    print(label)
    print("=" * 60)

    comparisons = [
        ("Rep1_Total", "Rep2_Total"),
        ("Rep1_Total", "Rep3_Total"),
        ("Rep2_Total", "Rep3_Total")
    ]

    for xcol, ycol in comparisons:

        r, p = pearsonr(
            df[xcol],
            df[ycol]
        )

        print(
            f"{xcol} vs {ycol}: "
            f"R = {r:.4f}, "
            f"P = {p:.3e}, "
            f"N = {len(df)}"
        )

def make_scatter_plot(df, xcol, ycol, outfile):

    r, p = pearsonr(df[xcol], df[ycol])

    fig, ax = plt.subplots(figsize=(8, 8))

    ax.scatter(
        df[xcol],
        df[ycol],
        alpha=0.4,
        s=10
    )

    # log scale
    ax.set_xscale("log")
    ax.set_yscale("log")

    # y = x line
    xmin = min(df[xcol].min(), df[ycol].min())
    xmax = max(df[xcol].max(), df[ycol].max())

    ax.plot(
        [xmin, xmax],
        [xmin, xmax],
        "r--",
        linewidth=1
    )

    ax.set_xlabel(xcol)
    ax.set_ylabel(ycol)

    ax.set_title(
        f"{xcol} vs {ycol}"
    )

    ax.text(
        0.05,
        0.95,
        f"R = {r:.4f}\nN = {len(df)}",
        transform=ax.transAxes,
        verticalalignment="top",
        bbox=dict(facecolor="white")
    )

    plt.tight_layout()
    plt.savefig(outfile, dpi=300)
    plt.close()

    print(
        f"{outfile}: "
        f"R={r:.4f}, "
        f"P={p:.3e}, "
        f"N={len(df)}"
    )
# --------------------------------------------------
# Correlations for 500+ table
# --------------------------------------------------

calculate_correlations(
    table500,
    "500+ READ THRESHOLD"
)

make_scatter_plot(
    table500,
    "Rep1_Total",
    "Rep2_Total",
    "500plus_Rep1_vs_Rep2.png"
)

make_scatter_plot(
    table500,
    "Rep1_Total",
    "Rep3_Total",
    "500plus_Rep1_vs_Rep3.png"
)

make_scatter_plot(
    table500,
    "Rep2_Total",
    "Rep3_Total",
    "500plus_Rep2_vs_Rep3.png"
)
# --------------------------------------------------
# Correlations for 1000+ table
# --------------------------------------------------

calculate_correlations(
    table1000,
    "1000+ READ THRESHOLD"
)

make_scatter_plot(
    table1000,
    "Rep1_Total",
    "Rep2_Total",
    "1000plus_Rep1_vs_Rep2.png"
)

make_scatter_plot(
    table1000,
    "Rep1_Total",
    "Rep3_Total",
    "1000plus_Rep1_vs_Rep3.png"
)

make_scatter_plot(
    table1000,
    "Rep2_Total",
    "Rep3_Total",
    "1000plus_Rep2_vs_Rep3.png"
)



