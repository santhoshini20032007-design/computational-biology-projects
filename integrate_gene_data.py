"""Integrate SIMULATED gene expression data with gene annotations.

The expression values are invented for learning. They are not real patient
or experimental data.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
EXPRESSION_FILE = ROOT / "data" / "gene_expression.csv"
ANNOTATION_FILE = ROOT / "data" / "gene_annotations.csv"
OUTPUT_FILE = ROOT / "results" / "integrated_gene_data.csv"

CONTROL = ["control_1", "control_2", "control_3"]
TREATED = ["treated_1", "treated_2", "treated_3"]
ANNOTATION_COLUMNS = ["gene_name", "chromosome", "biological_function"]


def load_table(path, required):
    """Read a CSV and check columns, missing values and duplicate genes."""
    if not path.exists():
        raise FileNotFoundError(f"Input file not found: {path}")
    df = pd.read_csv(path)

    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(f"{path.name}: missing columns {missing}")
    if df.empty:
        raise ValueError(f"{path.name}: no data rows")

    empty_rows = df[df[required].isna().any(axis=1)]
    if not empty_rows.empty:
        lines = [i + 2 for i in empty_rows.index]  # +2: header and 1-based
        raise ValueError(f"{path.name}: missing values on lines {lines}")

    # Remove extra spaces and use capitals so 'tp53 ' matches 'TP53'
    # (suitable for these human symbols, apart from rare 'orf' names)
    df["gene_symbol"] = df["gene_symbol"].astype(str).str.strip().str.upper()
    if (df["gene_symbol"] == "").any():
        raise ValueError(f"{path.name}: blank gene symbol")

    duplicates = df.loc[df["gene_symbol"].duplicated(), "gene_symbol"]
    if not duplicates.empty:
        raise ValueError(f"{path.name}: duplicate genes {sorted(set(duplicates))}")
    return df


def check_expression(df):
    """All values must be numbers; both group means must be above zero."""
    columns = CONTROL + TREATED
    df[columns] = df[columns].apply(pd.to_numeric, errors="coerce")
    if not np.isfinite(df[columns].to_numpy()).all():
        raise ValueError("Expression values must be finite numbers.")
    if (df[columns] < 0).any().any():
        raise ValueError("Expression values cannot be negative.")

    zero = (df[CONTROL].mean(axis=1) <= 0) | (df[TREATED].mean(axis=1) <= 0)
    if zero.any():
        genes = df.loc[zero, "gene_symbol"].tolist()
        raise ValueError(f"Group mean must be positive. Check: {genes}")


def integrate(expression, annotations):
    """Merge on gene symbol, then calculate fold change and sort."""
    merged = expression.merge(annotations, on="gene_symbol", how="left",
                              validate="one_to_one", indicator=True)

    unmatched = merged.loc[merged["_merge"] != "both", "gene_symbol"].tolist()
    if unmatched:
        raise ValueError(f"No annotation found for: {unmatched}")
    unused = sorted(set(annotations["gene_symbol"]) - set(expression["gene_symbol"]))
    if unused:
        print(f"WARNING: annotations without expression data: {unused}")

    merged["control_mean"] = merged[CONTROL].mean(axis=1)
    merged["treated_mean"] = merged[TREATED].mean(axis=1)
    merged["log2_fold_change"] = np.log2(merged["treated_mean"] /
                                         merged["control_mean"])
    merged["direction"] = np.select(
        [merged["log2_fold_change"] > 0, merged["log2_fold_change"] < 0],
        ["higher in treated", "lower in treated"], default="no change")
    merged["data_type"] = "simulated"

    # Largest change first, whether it is an increase or a decrease
    merged = merged.sort_values("log2_fold_change", key=lambda s: s.abs(),
                                ascending=False)
    return merged.drop(columns="_merge")


def main():
    try:
        expression = load_table(EXPRESSION_FILE, ["gene_symbol"] + CONTROL + TREATED)
        annotations = load_table(ANNOTATION_FILE, ["gene_symbol"] + ANNOTATION_COLUMNS)
        check_expression(expression)
        result = integrate(expression, annotations)
        OUTPUT_FILE.parent.mkdir(exist_ok=True)
        result.to_csv(OUTPUT_FILE, index=False, float_format="%.4f")
    except (OSError, ValueError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(1)

    shown = ["gene_symbol", "control_mean", "treated_mean",
             "log2_fold_change", "direction"]
    print(result[shown].to_string(index=False, float_format="%.3f"))
    print(f"\nSaved: {OUTPUT_FILE}")


if __name__ == "__main__":
    main()
