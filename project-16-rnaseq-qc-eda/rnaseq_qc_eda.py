#!/usr/bin/env python3
"""QC and exploratory analysis for a gene-level RNA-seq raw count matrix."""
from __future__ import annotations

import argparse
from pathlib import Path
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler


def load_count_matrix(path: Path) -> pd.DataFrame:
    frame = pd.read_csv(path)
    if "gene_id" not in frame.columns:
        raise ValueError("Input CSV must contain a column named 'gene_id'.")
    if frame["gene_id"].isna().any():
        raise ValueError("gene_id column contains missing values.")
    frame["gene_id"] = frame["gene_id"].astype(str).str.strip()
    if (frame["gene_id"] == "").any():
        raise ValueError("gene_id column contains empty identifiers.")
    if frame["gene_id"].duplicated().any():
        duplicates = frame.loc[frame["gene_id"].duplicated(), "gene_id"].tolist()[:5]
        raise ValueError(f"gene_id values must be unique. Examples: {duplicates}")
    samples = [c for c in frame.columns if c != "gene_id"]
    if len(samples) < 2:
        raise ValueError("At least two sample columns are required.")
    counts = frame[samples].apply(pd.to_numeric, errors="coerce")
    if counts.isna().any().any():
        raise ValueError("Sample columns contain missing or non-numeric values.")
    values = counts.to_numpy(dtype=float)
    if not np.isfinite(values).all():
        raise ValueError("Sample columns contain non-finite values.")
    if (values < 0).any():
        raise ValueError("Raw counts must be non-negative.")
    if not np.allclose(values, np.round(values)):
        raise ValueError("Input must contain raw integer counts, not normalised or fractional values.")
    counts = counts.astype(np.int64)
    counts.index = frame["gene_id"]
    counts.index.name = "gene_id"
    return counts


def make_plots(counts: pd.DataFrame, sample_qc: pd.DataFrame,
               log_cpm: pd.DataFrame, correlations: pd.DataFrame,
               pca_scores: pd.DataFrame, out: Path):
    plt.figure(figsize=(9, 4.8))
    plt.bar(sample_qc["sample"], sample_qc["library_size"])
    plt.xticks(rotation=45, ha="right")
    plt.ylabel("Total raw counts")
    plt.title("RNA-seq library sizes")
    plt.tight_layout()
    plt.savefig(out / "library_sizes.png", dpi=220)
    plt.close()

    plt.figure(figsize=(9, 4.8))
    plt.bar(sample_qc["sample"], sample_qc["detected_genes"])
    plt.xticks(rotation=45, ha="right")
    plt.ylabel("Genes with count > 0")
    plt.title("Detected genes per sample")
    plt.tight_layout()
    plt.savefig(out / "detected_genes.png", dpi=220)
    plt.close()

    plt.figure(figsize=(7, 6))
    image = plt.imshow(correlations.to_numpy(), vmin=-1, vmax=1, cmap="coolwarm")
    plt.colorbar(image, label="Pearson correlation")
    plt.xticks(range(len(correlations.columns)), correlations.columns, rotation=45, ha="right")
    plt.yticks(range(len(correlations.index)), correlations.index)
    plt.title("Sample correlation heatmap")
    plt.tight_layout()
    plt.savefig(out / "sample_correlation_heatmap.png", dpi=220)
    plt.close()

    plt.figure(figsize=(7, 5.5))
    plt.scatter(pca_scores["PC1"], pca_scores["PC2"])
    for row in pca_scores.itertuples(index=False):
        plt.annotate(row.sample, (row.PC1, row.PC2), xytext=(5, 4),
                     textcoords="offset points", fontsize=8)
    plt.xlabel("PC1")
    plt.ylabel("PC2")
    plt.title("PCA of filtered log2-CPM")
    plt.tight_layout()
    plt.savefig(out / "pca_plot.png", dpi=220)
    plt.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, help="CSV raw count matrix with gene_id column")
    parser.add_argument("--min-count", type=int, default=10,
                        help="Minimum raw count for a gene to pass in a sample (default 10)")
    parser.add_argument("--min-samples", type=int, default=2,
                        help="Number of samples required to pass count threshold (default 2)")
    parser.add_argument("--out", default="rnaseq_qc_output", help="Output directory")
    args = parser.parse_args()

    source = Path(args.input)
    if not source.is_file():
        parser.error(f"Input file does not exist: {source}")
    if args.min_count < 0 or args.min_samples < 1:
        parser.error("--min-count must be >= 0 and --min-samples must be >= 1")

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    try:
        counts = load_count_matrix(source)
        if args.min_samples > counts.shape[1]:
            raise ValueError("--min-samples cannot exceed the number of sample columns.")

        library_sizes = counts.sum(axis=0)
        sample_qc = pd.DataFrame({
            "sample": counts.columns,
            "library_size": library_sizes.values,
            "detected_genes": (counts > 0).sum(axis=0).values,
            "zero_fraction": (counts == 0).mean(axis=0).values,
            "median_raw_count": counts.median(axis=0).values,
        })
        sample_qc.to_csv(out / "sample_qc_metrics.csv", index=False)

        gene_summary = pd.DataFrame({
            "gene_id": counts.index,
            "mean_raw_count": counts.mean(axis=1).values,
            "variance_raw_count": counts.var(axis=1, ddof=1).values,
            "samples_with_nonzero_count": (counts > 0).sum(axis=1).values,
        })
        gene_summary.to_csv(out / "gene_count_summary.csv", index=False)

        keep = (counts >= args.min_count).sum(axis=1) >= args.min_samples
        filtered = counts.loc[keep]
        if filtered.shape[0] < 2:
            raise ValueError(
                "Fewer than two genes passed the filter. Review the input or filtering settings."
            )

        library_sizes = counts.sum(axis=0).replace(0, np.nan)
        cpm = filtered.div(library_sizes, axis=1) * 1_000_000
        log_cpm = np.log2(cpm + 1)
        log_cpm.to_csv(out / "filtered_log2_cpm.csv")

        correlations = log_cpm.corr(method="pearson")
        correlations.to_csv(out / "sample_correlation.csv")

        # PCA is exploratory; standardise each gene across samples before PCA.
        matrix = log_cpm.T.to_numpy(dtype=float)
        scaled = StandardScaler(with_mean=True, with_std=True).fit_transform(matrix)
        n_components = min(2, scaled.shape[0], scaled.shape[1])
        if n_components < 2:
            raise ValueError("At least two samples and two retained genes are required for 2D PCA.")
        pca = PCA(n_components=2)
        coordinates = pca.fit_transform(scaled)
        pca_scores = pd.DataFrame({
            "sample": log_cpm.columns,
            "PC1": coordinates[:, 0],
            "PC2": coordinates[:, 1],
        })
        pca_scores.to_csv(out / "pca_coordinates.csv", index=False)

        make_plots(counts, sample_qc, log_cpm, correlations, pca_scores, out)

        summary = [
            f"Input file: {source}",
            f"Genes in input: {counts.shape[0]}",
            f"Samples in input: {counts.shape[1]}",
            f"Genes retained for exploratory plots: {filtered.shape[0]}",
            f"Low-count filter: count >= {args.min_count} in >= {args.min_samples} samples",
            f"Mean library size: {sample_qc['library_size'].mean():.2f}",
            f"Mean detected genes: {sample_qc['detected_genes'].mean():.2f}",
            f"Mean zero fraction: {sample_qc['zero_fraction'].mean():.4f}",
            f"PCA variance explained PC1: {pca.explained_variance_ratio_[0]:.4f}",
            f"PCA variance explained PC2: {pca.explained_variance_ratio_[1]:.4f}",
            "",
            "Caution: PCA and log2-CPM are used for exploratory visualisation only.",
            "This script does not assess FASTQ quality or perform differential-expression tests.",
            "Do not exclude samples based on a single QC metric without investigating provenance.",
        ]
        (out / "qc_summary.txt").write_text("\n".join(summary) + "\n", encoding="utf-8")
        print("\n".join(summary))
        print(f"\nOutputs saved to: {out.resolve()}")
    except Exception as exc:
        print(f"Analysis failed: {exc}", file=sys.stderr)
        raise SystemExit(1)


if __name__ == "__main__":
    main()
