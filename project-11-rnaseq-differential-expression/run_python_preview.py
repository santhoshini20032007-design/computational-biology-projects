"""Project 11 companion analysis: synthetic RNA-seq counts with Python.

This is an independent negative-binomial GLM teaching preview, NOT DESeq2.
All data are simulated and must not be interpreted as biological findings.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statsmodels.api as sm
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests

out = Path("results_python_preview")
out.mkdir(exist_ok=True)
rng = np.random.default_rng(20261229)
genes = [f"SIM_GENE_{i:04d}" for i in range(1, 501)]
samples = [f"Control_{i}" for i in range(1, 4)] + [f"Treatment_{i}" for i in range(1, 4)]
condition = np.array([0, 0, 0, 1, 1, 1])
base = np.exp(rng.uniform(np.log(40), np.log(1200), 500))
true_lfc = np.zeros(500); true_lfc[:25] = 1; true_lfc[25:50] = -1
alpha = 0.15
mu = base[:, None] * np.where(condition[None, :] == 1, 2 ** true_lfc[:, None], 1)
counts = rng.negative_binomial(1 / alpha, (1 / alpha) / ((1 / alpha) + mu)).astype(int)
pd.DataFrame(counts, index=genes, columns=samples).rename_axis("gene_id").to_csv(out / "simulated_counts.csv")
pd.DataFrame({"sample_id": samples, "condition": ["Control"]*3 + ["Treatment"]*3}).to_csv(out / "sample_metadata.csv", index=False)

# Median-ratio size factors; this is a simplified teaching implementation.
positive = np.all(counts > 0, axis=1)
geo = np.exp(np.mean(np.log(counts[positive]), axis=1))
sf = np.median(counts[positive] / geo[:, None], axis=0)
sf /= np.exp(np.mean(np.log(sf)))
X = sm.add_constant(condition)
rows = []
for gene, y in zip(genes, counts):
    if y.sum() < 10: continue
    fit = sm.GLM(y, X, family=sm.families.NegativeBinomial(alpha=alpha),
                 offset=np.log(sf)).fit()
    beta, se = float(fit.params[1]), float(fit.bse[1])
    pvalue = float(2 * norm.sf(abs(beta / se)))
    rows.append((gene, float(np.mean(y / sf)), beta / np.log(2),
                 se / np.log(2), beta / se, pvalue))
res = pd.DataFrame(rows, columns=["gene_id", "baseMean", "log2FoldChange",
                                  "lfcSE", "wald_statistic", "pvalue"])
res["padj"] = multipletests(res.pvalue, method="fdr_bh")[1]
res = res.sort_values("padj")
res.to_csv(out / "python_nb_glm_all_gene_results.csv", index=False)
res[res.padj < .05].to_csv(out / "python_nb_glm_significant_FDR0.05.csv", index=False)

# PCA-style exploratory plot of log2 normalised counts.
z = np.log2(counts / sf[None, :] + 1)
u, singular, _ = np.linalg.svd((z - z.mean(axis=0)).T, full_matrices=False)
xy = u[:, :2] * singular[:2]
variance = singular**2 / np.sum(singular**2) * 100
fig, ax = plt.subplots(figsize=(7, 5))
for label, idx, marker in [("Control", range(3), "o"), ("Treatment", range(3, 6), "^")]:
    ax.scatter(xy[list(idx), 0], xy[list(idx), 1], label=label, marker=marker, s=70)
for i, name in enumerate(samples): ax.annotate(name, xy[i], xytext=(4, 4), textcoords="offset points", fontsize=8)
ax.set(xlabel=f"PC1 ({variance[0]:.1f}%)", ylabel=f"PC2 ({variance[1]:.1f}%)",
       title="PCA of synthetic RNA-seq counts — Python preview")
ax.legend(); fig.tight_layout(); fig.savefig(out / "pca_python_preview.svg"); plt.close(fig)

fig, ax = plt.subplots(figsize=(7, 5))
ax.scatter(np.log10(res.baseMean + 1), res.log2FoldChange, s=13, alpha=.65)
ax.axhline(0, linestyle="--"); ax.set(xlabel="log10(mean normalised count + 1)",
 ylabel="Log2 fold change", title="MA-style plot — Python NB-GLM preview")
fig.tight_layout(); fig.savefig(out / "ma_python_preview.svg"); plt.close(fig)

fig, ax = plt.subplots(figsize=(7, 5))
ax.scatter(res.log2FoldChange, -np.log10(res.padj.clip(lower=1e-300)), s=13, alpha=.65)
ax.axhline(-np.log10(.05), linestyle="--"); ax.axvline(0, linestyle=":")
ax.set(xlabel="Log2 fold change (Treatment vs Control)", ylabel="-log10 adjusted p-value",
       title="Volcano plot — Python NB-GLM preview")
fig.tight_layout(); fig.savefig(out / "volcano_python_preview.svg"); plt.close(fig)

(out / "analysis_summary_python_preview.txt").write_text(
    "SIMULATED TEACHING DATA ONLY — NOT PATIENT OR EXPERIMENTAL DATA\n"
    "Engine: Python statsmodels negative-binomial GLM; NOT DESeq2.\n"
    f"Genes simulated and analysed: {len(genes)}\nSamples: 6 (3 Control, 3 Treatment)\n"
    f"BH FDR < 0.05 genes in this Python preview: {(res.padj < .05).sum()}\n"
    "Simulation: 25 genes expected +1 log2FC, 25 expected -1 log2FC, 450 unchanged.\n"
    "Fixed dispersion alpha=0.15. This simplified model is for teaching, not publication-grade inference.\n"
    "Use the separate R script for DESeq2 analysis in an R/Bioconductor environment.\n"
)
print("Completed Python preview. Outputs:", out.resolve())
