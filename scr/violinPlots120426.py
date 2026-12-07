#!/usr/bin/env python3

import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path

# ============================================================
# Input files
# ============================================================

FILES = [
    "5UTRCountsInputAndIP_A_annotated.txt",
    "5UTRCountsInputAndIP_B_annotated.txt"
]

# ============================================================
# CHANGE THESE IF YOUR COLUMN NAMES DIFFER
# ============================================================

TE_COL = "Mean_TE"
LENGTH_COL = "UTR length"
STRUCTURE_COL = "Structure"
KOZAK_COL = "Kozak"

# ============================================================
# Kozak labels
# ============================================================

KOZAK_ORDER = ["S", "T", "M", "W"]

KOZAK_NAMES = {
    "S": "Strong",
    "T": "TISU",
    "M": "Medium",
    "W": "Weak"
}

# Colorblind-friendly Okabe-Ito palette
KOZAK_COLORS = {
    "S": "#0072B2",  # blue
    "T": "#E69F00",  # orange
    "M": "#009E73",  # green
    "W": "#CC79A7"   # purple
}

# ============================================================
# Plot definitions
# ============================================================

PLOTS = [

    {
        "name": "Length_GT50_NoStructure",
        "length_filter": lambda x: x > 50,
        "structure": 0,
        "title":
            "UTR Length > 50, No Structure"
    },

    {
        "name": "Length_GT50_Structure",
        "length_filter": lambda x: x > 50,
        "structure": 1,
        "title":
            "UTR Length > 50, Structure"
    },

    {
        "name": "Length_LT50_NoStructure",
        "length_filter": lambda x: x < 50,
        "structure": 0,
        "title":
            "UTR Length < 50, No Structure"
    },

    {
        "name": "Length_LT50_Structure",
        "length_filter": lambda x: x < 50,
        "structure": 1,
        "title":
            "UTR Length < 50, Structure"
    }
]


# ============================================================
# Main plotting function
# ============================================================

def make_plot(df, outfile_prefix, plot_info):

    subset = df[
        plot_info["length_filter"](df[LENGTH_COL]) &
        (df[STRUCTURE_COL] == plot_info["structure"]) &
        (df[KOZAK_COL].isin(KOZAK_ORDER))
    ].copy()

    if len(subset) == 0:
        print(f"Skipping {plot_info['name']} : no rows.")
        return

    plt.figure(figsize=(8, 6))

    sns.violinplot(
        data=subset,
        x=KOZAK_COL,
        y=TE_COL,
        order=KOZAK_ORDER,
        palette=[KOZAK_COLORS[k] for k in KOZAK_ORDER],
        cut=0,
        inner="box"
    )

    plt.xticks(
        range(4),
        [KOZAK_NAMES[x] for x in KOZAK_ORDER]
    )

    plt.xlabel("Kozak Strength")
    plt.ylabel("Translation Efficiency (TE)")
    plt.title(
        f"{outfile_prefix}\n{plot_info['title']}"
    )

    plt.tight_layout()

    outfile = (
        f"{outfile_prefix}_{plot_info['name']}.png"
    )

    plt.savefig(
        outfile,
        dpi=300,
        bbox_inches="tight"
    )

    plt.close()

    print(f"Saved {outfile}")


# ============================================================
# Run
# ============================================================

def main():

    sns.set_style("whitegrid")

    for fname in FILES:

        print(f"\nProcessing {fname}")

        df = pd.read_csv(
            fname,
            sep="\t"
        )

        prefix = Path(fname).stem

        for plot in PLOTS:
            make_plot(
                df,
                prefix,
                plot
            )


if __name__ == "__main__":
    main()
