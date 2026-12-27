"""Visualize SIMULATED biological measurements (educational data only).

Reads data/biological_measurements.csv, validates it, calculates group mean
and standard deviation, and saves charts and a summary table in results/.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")  # save figures without needing a display window
import matplotlib.pyplot as plt
import pandas as pd

# Paths are relative to the project folder, so the script runs from anywhere
ROOT = Path(__file__).resolve().parent.parent
DATA_FILE = ROOT / "data" / "biological_measurements.csv"
RESULTS = ROOT / "results"

GROUP_ORDER = ["Control", "Treatment_A", "Treatment_B"]
MEASUREMENTS = {
    "protein_concentration_ug_ml": "Protein concentration (µg/mL)",
    "enzyme_activity_u_ml": "Enzyme activity (U/mL)",
}


def load_and_validate(path):
    """Load the CSV and stop with a clear message if something is wrong."""
    if not path.exists():
        raise FileNotFoundError(f"Input file not found: {path}")
    df = pd.read_csv(path)

    required = ["sample_id", "group", "replicate", *MEASUREMENTS]
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(f"Missing columns: {missing}")
    if df.empty:
        raise ValueError("The input file has no data rows.")
    if df[required].isna().any().any():
        raise ValueError("Missing values found in required columns.")
    if df["sample_id"].duplicated().any():
        raise ValueError("Duplicate sample_id values found.")
    if df.duplicated(["group", "replicate"]).any():
        raise ValueError("A replicate number is repeated within a group.")

    unknown = set(df["group"]) - set(GROUP_ORDER)
    if unknown:
        raise ValueError(f"Unknown group names: {sorted(unknown)}")

    for col in MEASUREMENTS:
        # Text such as 'abc' becomes NaN and is rejected
        df[col] = pd.to_numeric(df[col], errors="coerce")
        if df[col].isna().any():
            raise ValueError(f"Non-numeric values in {col}.")
        if (df[col] < 0).any() or (df[col] == float("inf")).any():
            raise ValueError(f"{col} must be finite and non-negative.")

    # Standard deviation needs at least two replicates per group
    counts = df["group"].value_counts().reindex(GROUP_ORDER, fill_value=0)
    if (counts < 2).any():
        raise ValueError("Each group needs at least 2 replicates.")
    return df


def summarize(df):
    """Return n, mean and sample standard deviation for each group."""
    tables = []
    for col in MEASUREMENTS:
        stats = df.groupby("group")[col].agg(["count", "mean", "std"])
        stats = stats.reindex(GROUP_ORDER).reset_index()
        stats.insert(0, "measurement", col)
        tables.append(stats)
    summary = pd.concat(tables, ignore_index=True)
    return summary.rename(columns={"count": "n", "std": "standard_deviation"})


def bar_chart(summary, column, label):
    """Bar height = group mean; error bar = plus/minus 1 standard deviation."""
    data = summary[summary["measurement"] == column]
    fig, ax = plt.subplots(figsize=(7, 5))
    ax.bar(data["group"], data["mean"], yerr=data["standard_deviation"],
           capsize=8, color=["#8c8c8c", "#4c78a8", "#59a14f"], edgecolor="black")
    ax.set_title(f"{label}: mean ± SD\n(SIMULATED educational data)")
    ax.set_xlabel("Group")
    ax.set_ylabel(label)
    fig.tight_layout()
    fig.savefig(RESULTS / f"bar_{column}.png", dpi=300)
    plt.close(fig)


def box_plot(df, column, label):
    """Boxplot with every replicate drawn as a point."""
    values = [df.loc[df["group"] == g, column].to_numpy() for g in GROUP_ORDER]
    fig, ax = plt.subplots(figsize=(7, 5))
    ax.boxplot(values, showfliers=False)
    for position, points in enumerate(values, start=1):
        ax.scatter([position] * len(points), points, color="#4c78a8", zorder=3)
    ax.set_xticks(range(1, len(GROUP_ORDER) + 1), GROUP_ORDER)
    ax.set_title(f"{label}: distribution\n(SIMULATED educational data)")
    ax.set_xlabel("Group")
    ax.set_ylabel(label)
    fig.tight_layout()
    fig.savefig(RESULTS / f"boxplot_{column}.png", dpi=300)
    plt.close(fig)


def main():
    try:
        df = load_and_validate(DATA_FILE)
        RESULTS.mkdir(exist_ok=True)
        summary = summarize(df)
        summary.to_csv(RESULTS / "summary_statistics.csv", index=False,
                       float_format="%.4f")
        for column, label in MEASUREMENTS.items():
            bar_chart(summary, column, label)
            box_plot(df, column, label)
    except (OSError, ValueError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(1)

    print(summary.to_string(index=False))
    print(f"\nOutputs saved in: {RESULTS}")


if __name__ == "__main__":
    main()
