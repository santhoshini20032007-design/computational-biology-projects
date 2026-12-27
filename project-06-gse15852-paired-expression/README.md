# Project 06: Paired Breast Cancer Gene-Expression Analysis (GSE15852)

## Overview

This project analyses a **real, publicly available human breast-tissue microarray dataset** from the NCBI Gene Expression Omnibus (GEO). It compares tumour tissue with its matched adjacent normal tissue using a paired statistical design.

- **GEO accession:** GSE15852
- **Organism:** Homo sapiens
- **Platform:** GPL96 — Affymetrix Human Genome U133A Array
- **Study design:** 43 tumour samples and 43 paired normal samples (86 samples total)
- **Data type:** Expression profiling by array
- **Primary analysis:** paired differential-expression analysis using the Bioconductor package limma

**Data source:** [NCBI GEO — GSE15852](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE15852)

The GEO record describes 43 breast tumours and their paired normal tissues profiled using the Affymetrix U133A platform. Sample titles include paired identifiers such as BC0043N and BC0043T.

## Scientific question

Which measured microarray probes (and mapped gene symbols, where platform annotation is available) show evidence of different expression between breast tumour tissue and matched normal tissue in this dataset?

## Reproducible workflow

1. Retrieve the processed Series Matrix data and sample metadata directly from GEO using GEOquery.
2. Select the GPL96 ExpressionSet.
3. identify tumour/normal status and patient-pair identifiers from GEO sample titles.
4. Confirm that each patient contributes exactly one tumour and one normal sample.
5. Inspect the expression-value range and apply log2 transformation only if values appear to be unlogged positive intensities.
6. Map probe identifiers to gene symbols using the platform annotation included with the ExpressionSet.
7. Average multiple probes mapping to the same gene symbol for a transparent gene-level exploratory analysis.
8. Fit a paired linear model with patient as a blocking factor using limma.
9. Apply Benjamini–Hochberg false-discovery-rate correction.
10. Export the full results table, sample metadata, and a PCA quality-control plot.

## Requirements

- R (4.3 or later recommended)
- Bioconductor packages: GEOquery, limma, Biobase
- R package: ggplot2 is not required; the PCA plot uses base R graphics.

Install packages in R:

~~~r
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install(c("GEOquery", "limma", "Biobase"))
~~~

## Run

From this project directory:

~~~bash
Rscript analysis.R
~~~

The script downloads the public processed GEO matrix when run, so an internet connection is required. No raw CEL files are downloaded; the raw archive is large. The analysis uses the processed Series Matrix provided by GEO.

## Expected outputs

The script creates a `results/` directory containing:

- `sample_metadata_used.csv` — sample title, patient-pair ID and group.
- `differential_expression_GSE15852.csv` — full limma results, including log2 fold change, average expression, moderated t-statistic, p-value and adjusted p-value.
- `PCA_GSE15852.png` — exploratory principal-component plot coloured by tissue group.

The script prints dataset dimensions, group counts, expression range and the number of genes passing the chosen FDR threshold. Results are generated when the script is run; no numerical findings are claimed in advance.

## Statistical design

The model includes patient identity and tissue group:

`expression ~ patient_id + group`

The tumour-versus-normal coefficient is tested using limma's empirical Bayes moderated statistics. P-values are adjusted across tested genes using the Benjamini–Hochberg method.

The script uses an exploratory threshold of adjusted p-value < 0.05. This threshold does not by itself establish clinical utility or causality.

## Quality and interpretation safeguards

- The paired structure is checked before fitting the model.
- The analysis stops if sample labels or pair identifiers cannot be confidently parsed.
- The data are GEO's processed microarray values; they are not raw sequencing counts.
- Probe-to-gene mapping depends on the platform annotation distributed with the GEO object.
- Multiple probes mapped to the same gene are averaged for this gene-level analysis.
- PCA is exploratory and is not a formal batch-effect correction.
- Differential expression indicates association with tissue group in this dataset, not causation, diagnostic performance, treatment response, or a validated biomarker.
- The study cohort is limited to 43 pairs and its findings require independent validation.

## References

1. NCBI Gene Expression Omnibus. GSE15852: Expression data from human breast tumors and their paired normal tissues. [https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE15852](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE15852)
2. Ritchie ME, Phipson B, Wu D, et al. limma powers differential expression analyses for RNA-sequencing and microarray studies. *Nucleic Acids Research*. 2015;43(7):e47. [https://doi.org/10.1093/nar/gkv007](https://doi.org/10.1093/nar/gkv007)
3. Davis S, Meltzer PS. GEOquery: a bridge between the Gene Expression Omnibus (GEO) and BioConductor. *Bioinformatics*. 2007;23(14):1846–1847. [https://doi.org/10.1093/bioinformatics/btm254](https://doi.org/10.1093/bioinformatics/btm254)

## Data and code citation

Cite the original GEO study and the software packages when reusing the analysis. This repository is an educational, reproducible re-analysis and does not claim to be the original study or a clinical validation.

---
*Educational bioinformatics analysis. Results must be interpreted with the dataset design, preprocessing and limitations in mind.*
