#!/usr/bin/env python3

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path

# ==========================================================
# INPUT FILES
# ==========================================================

FILES = [
    "5UTRCountsInputAndIP_A_annotated.txt",
    "5UTRCountsInputAndIP_B_annotated.txt"
]

# ==========================================================
# COLUMN NAMES
#
# MODIFY THESE IF NEEDED TO MATCH YOUR FILE
# ==========================================================

LENGTH_COL = "UTR length"
STRUCTURE_COL = "Structure"
KOZAK_COL = "Kozak"

TE_COLUMNS = ["TE1", "TE2", "TE3"]

# ==========================================================
# KOZAK LABELS
# ==========================================================

KOZAK_ORDER = ["S", "T", "M", "W"]

KOZAK_NAMES = {
    "S": "Strong",
    "T": "TISU",
    "M": "Medium",
    "W": "Weak"
}

# Colorblind-friendly (Okabe-Ito palette)

KOZAK_COLORS = {
    "S": "#A80003",  # Red
    "T": "#CEFFF",  # ice blue
    "M": "#F94902",  # oragne
    "W": "#E7B503"   # yellow
}

# ==========================================================
# PLOT DEFINITIONS
# ==========================================================

PLOTS = [

    {
        "name": "Length_GT50_NoStructure",
        "title": "UTR Length > 50, No Structure",
        "structure": 0,
        "length_mask": lambda x: x > 50
    },

    {
        "name": "Length_GT50_Structure",
        "title": "UTR Length > 50, Structure",
        "structure": 1,
        "length_mask": lambda x: x > 50
    },

    {
        "name": "Length_LT50_NoStructure",
        "title": "UTR Length < 50, No Structure",
        "structure": 0,
        "length_mask": lambda x: x < 50
    },

    {
        "name": "Length_LT50_Structure",
        "title": "UTR Length < 50, Structure",
        "structure": 1,
        "length_mask": lambda x: x < 50
    }
]

# ==========================================================
# FUNCTION TO BUILD ONE PLOT
# ==========================================================

def make_plot(df_long, prefix, plot_info):

    subset = df_long[
        plot_info["length_mask"](df_long[LENGTH_COL])
        &
        (df_long[STRUCTURE_COL] == plot_info["structure"])
        &
        (df_long[KOZAK_COL].isin(KOZAK_ORDER))
    ].copy()

    print(
        f"{plot_info['name']} : "
        f"{len(subset)} TE values"
    )

    if len(subset) == 0:
        print("No data. Skipping.")
        return

    plt.figure(figsize=(9, 6))

    sns.violinplot(
        data=subset,
        x=KOZAK_COL,
        y="TE",
        order=KOZAK_ORDER,
        palette=[KOZAK_COLORS[k] for k in KOZAK_ORDER],
        cut=0,
        inner="box"
    )

    plt.xticks(
        range(len(KOZAK_ORDER)),
        [KOZAK_NAMES[k] for k in KOZAK_ORDER]
    )

    plt.xlabel("Kozak Class")
    plt.ylabel("Translation Efficiency (TE)")
    plt.title(
        f"{prefix}\n{plot_info['title']}"
    )

    plt.tight_layout()

    outfile = (
        f"{prefix}_TE123_{plot_info['name']}.png"
    )

    plt.savefig(
        outfile,
        dpi=300,
        bbox_inches="tight"
    )

    plt.close()

    print(f"Saved: {outfile}")

# ==========================================================
# MAIN
# ==========================================================

def main():

    sns.set_theme(style="whitegrid")

    for filename in FILES:

        print("\n==============================")
        print("Processing:", filename)
        print("==============================")

        df = pd.read_csv(
            filename,
            sep="\t"
        )

        print("\nColumns found:")
        print(df.columns.tolist())

        # Convert TE columns to numeric

        for col in TE_COLUMNS:
            df[col] = pd.to_numeric(
                df[col],
                errors="coerce"
            )

        # Convert wide format:
        # one row becomes 3 rows (TE1/TE2/TE3)

        df_long = df.melt(
            id_vars=[
                LENGTH_COL,
                STRUCTURE_COL,
                KOZAK_COL
            ],
            value_vars=TE_COLUMNS,
            var_name="Replicate",
            value_name="TE"
        )

        df_long = df_long.replace(
            [np.inf, -np.inf],
            np.nan
        )

        df_long = df_long.dropna(
            subset=["TE"]
        )

        prefix = Path(filename).stem

        for plot_info in PLOTS:
            make_plot(
                df_long,
                prefix,
                plot_info
            )

    print("\nFinished.")

if __name__ == "__main__":
    main()
