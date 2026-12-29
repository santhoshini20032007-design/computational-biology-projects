# Project 11 — execution status

## Completed Python preview

The synthetic six-sample dataset was generated and analysed with a Python statsmodels negative-binomial GLM. This is an independent teaching preview, **not DESeq2**.

- 500 synthetic genes; 3 Control and 3 Treatment replicates.
- 25 genes were simulated with an expected +1 log2 fold change.
- 25 genes were simulated with an expected -1 log2 fold change.
- 450 genes were simulated without a condition effect.
- Fixed dispersion parameter: 0.15.
- In this particular simulation run, 6 genes passed BH FDR < 0.05.

The Python script writes count and metadata tables, all-gene and significant-gene result tables, PCA/MA/volcano SVG plots, and a summary file into `results_python_preview/`.

## Important distinction

The Python preview uses a simplified negative-binomial GLM and fixed dispersion. It is not the DESeq2 method and its six significant results are not biological discoveries. Do not cite them as real gene findings.

The separate `rnaseq_deseq2_analysis.R` file remains the DESeq2 workflow. It requires an R/Bioconductor environment and has not been executed in this session. Run it separately to obtain genuine DESeq2 outputs.
