# Cross-Cohort Gene-Level Comparison: GSE15852 and GSE42568

**Project 08 | Reproducible cross-cohort comparison | R**

## Purpose

Compare gene-level differential-expression results from two independently analysed breast-tissue microarray cohorts:

- Project 06: GSE15852, paired tumour versus adjacent-normal samples, GPL96.
- Project 07: GSE42568, unpaired cancer versus normal samples, GPL570.

This project joins the completed result tables by **gene symbol**. It does not combine raw expression matrices, re-normalize the cohorts together, or treat the studies as one experiment.

## Required input files

Run Projects 06 and 07 first. Copy their output CSV files into this project's `input/` folder using these exact names:

- `input/GSE15852_differential_expression_all_genes.csv`
- `input/GSE42568_differential_expression_all_genes.csv`

Each file must contain the columns `gene_symbol`, `logFC`, and `adj.P.Val`.

## Analysis

The script:

1. Checks that both input files exist and contain the required columns.
2. Removes missing/blank gene symbols and invalid numeric results.
3. Aggregates duplicate gene symbols, if present, using the row with the smallest adjusted p-value.
4. Joins the two cohorts by gene symbol.
5. Calculates whether log2 fold-change direction agrees across cohorts.
6. Flags genes with BH FDR < 0.05 in both cohorts and matching direction.
7. Exports the complete comparison table and a summary of overlap categories.
8. Produces a scatter plot of the two cohort log2 fold changes.

## Interpretation categories

- **Same direction, FDR-significant in both:** strongest statistical consistency in this simple comparison; still requires biological interpretation and further validation.
- **Same direction, significant in one cohort:** directionally consistent, but evidence differs between cohorts.
- **Opposite direction:** requires investigation of cohort composition, tissue definitions, platform effects, annotation, and study design.
- **Not significant in either:** no statistically significant evidence at the selected FDR threshold in either cohort.

A gene being non-significant in one cohort does not prove that its effect is absent. Differences in sample size, heterogeneity, tissue handling, and study design affect statistical power.

## Run

From this folder in R:

```r
source("compare_cohorts.R")
```

The script uses base R and ggplot2. It does not download data; the two upstream analyses must be run first.

## Output files

Created under `results/`:

- `cross_cohort_gene_comparison.csv`
- `cross_cohort_category_summary.csv`
- `logFC_cross_cohort_scatter.png`

## Statistical caution

The two studies use different microarray platforms, sample designs, sample sizes and potentially different tissue processing. Their log2 fold changes are compared as cohort-specific estimates, not as directly interchangeable measurements. The script performs a descriptive gene-level comparison, not a formal meta-analysis. It does not calculate a pooled effect size or claim clinical validation.

For a stronger follow-up, define a candidate gene list from Project 06 before examining Project 07, then evaluate that fixed list in Project 07 to reduce selection bias. Any candidate should be checked against the original publications and independent biological evidence.

---
Educational research portfolio project. No comparison findings are claimed until both upstream analyses have been run and the generated output has been reviewed.
