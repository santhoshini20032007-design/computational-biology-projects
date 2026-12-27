"""
First computational biology project:
Summarise and visualise an illustrative gene-expression dataset.

IMPORTANT:
The supplied data are simulated for learning. They are NOT patient data
and must not be used to make biological or clinical conclusions.
"""
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
DATA_FILE = ROOT / "data" / "gene_expression_demo.csv"
RESULTS = ROOT / "results"
RESULTS.mkdir(exist_ok=True)

# 1. Load the dataset
data = pd.read_csv(DATA_FILE)

# 2. Calculate the average expression in each condition
control_cols = ["control_rep1", "control_rep2", "control_rep3"]
treatment_cols = ["treatment_rep1", "treatment_rep2", "treatment_rep3"]

data["control_mean"] = data[control_cols].mean(axis=1)
data["treatment_mean"] = data[treatment_cols].mean(axis=1)

# 3. Calculate log2 fold change (a small pseudocount avoids log2(0))
data["log2_fold_change"] = (
    (data["treatment_mean"] + 0.01) / (data["control_mean"] + 0.01)
).apply(lambda ratio: __import__("math").log2(ratio))

# 4. Save the summary table
summary = data[["gene", "control_mean", "treatment_mean", "log2_fold_change"]]
summary.to_csv(RESULTS / "gene_expression_summary.csv", index=False)

# 5. Create a bar plot
plot_data = summary.sort_values("log2_fold_change")
plt.figure(figsize=(9, 5))
plt.barh(plot_data["gene"], plot_data["log2_fold_change"])
plt.axvline(0, linewidth=1)
plt.xlabel("log2 fold change (treatment vs control)")
plt.ylabel("Gene")
plt.title("Illustrative gene-expression comparison")
plt.tight_layout()
plt.savefig(RESULTS / "gene_expression_log2fc.png", dpi=300)
print(summary.round(3).to_string(index=False))
print("\nSaved summary CSV and plot in the results/ folder.")
