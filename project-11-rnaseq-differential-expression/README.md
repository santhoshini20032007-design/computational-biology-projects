# RNA-seq Differential Gene Expression Analysis with DESeq2

**Project 11 | RNA-seq count analysis | R + Bioconductor**

## Objective

Demonstrate a reproducible RNA-seq differential-expression workflow using a clearly labelled **simulated gene-count dataset**. The project introduces count-based modelling with DESeq2 and connects the analysis to the earlier microarray projects (06–08).

This is a teaching workflow. It does not analyse patient samples, public GEO data, or experimental measurements, and it makes no biological discovery claims.

## Research-style question

If a controlled experimental condition changes the expression of a subset of genes, can a count-based differential-expression workflow identify those changes while controlling the false-discovery rate?

## Workflow

1. Generate a reproducible synthetic count matrix with two conditions and biological replicates.
2. Inspect sample metadata and count-matrix dimensions.
3. Construct a DESeq2 dataset and estimate size factors and dispersions.
4. Fit the negative-binomial model and test the condition effect.
5. Apply Benjamini–Hochberg false-discovery-rate correction.
6. Export the complete results and a significant-gene table.
7. Generate a variance-stabilized PCA plot, an MA plot and a volcano plot.
8. Save session information for reproducibility.

## Dataset design

- 500 simulated genes.
- 6 samples: 3 Control and 3 Treatment biological replicates.
- A known subset of genes is simulated with increased or decreased expected counts.
- Counts are generated with a negative-binomial distribution to represent overdispersed RNA-seq count data.
- Random seed is fixed so the exercise can be reproduced.

The simulated gene IDs and results are not real biological observations. They must never be presented as evidence about a real disease, organism or treatment.

## Requirements

- R (4.3 or later recommended)
- Bioconductor package: `DESeq2`
- CRAN package: `ggplot2`

Install packages in R:

```r
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("DESeq2")
install.packages("ggplot2")
```

## Run

Open the project folder in R or RStudio and run:

```r
source("rnaseq_deseq2_analysis.R")
```

The script creates a `results/` directory and writes:

- `simulated_counts.csv`
- `sample_metadata.csv`
- `deseq2_all_gene_results.csv`
- `deseq2_significant_genes_FDR0.05.csv`
- `pca_vst.png`
- `ma_plot.png`
- `volcano_plot.png`
- `analysis_summary.txt`
- `sessionInfo.txt`

## Statistical interpretation

- DESeq2 models raw integer counts using a negative-binomial framework.
- Size-factor estimation accounts for differences in sequencing depth.
- The Wald test evaluates the specified condition contrast.
- The adjusted p-value uses the Benjamini–Hochberg procedure to control the false-discovery rate.
- An adjusted p-value threshold of 0.05 is used as an exercise-level reporting threshold, not as proof of biological importance.
- Log2 fold change describes the estimated direction and magnitude of the condition-associated expression difference.

## Important limitations

- The dataset is simulated and intentionally simplified.
- Three replicates per group are used only for demonstration; real study design and sample size require biological and statistical justification.
- The simulation does not model all sources of RNA-seq variation, batch effects, confounding, transcript-level ambiguity or complex experimental designs.
- A statistically significant result is not automatically biologically meaningful.
- PCA is an exploratory visualisation and does not establish causality.
- This workflow is not a substitute for raw-read quality control, alignment or transcript quantification. It starts from a gene-level count matrix.
- For real research, use a documented public dataset or ethically approved study, verify sample metadata, and justify the design before analysis.

## Connection to earlier projects

- Projects 06–08: microarray differential-expression analysis and cross-cohort comparison using limma.
- Project 09: functional enrichment and interaction exploration.
- Project 10: integrated research reporting.
- Project 11: RNA-seq count modelling with DESeq2.

The methods are related but not interchangeable: DESeq2 expects raw, un-normalised integer counts, not TPM, FPKM or already log-transformed expression values.

## Reference

Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*. 2014;15:550. https://doi.org/10.1186/s13059-014-0550-8

---
Educational computational biology project. All generated data are synthetic and must be labelled as such in any presentation or report.
