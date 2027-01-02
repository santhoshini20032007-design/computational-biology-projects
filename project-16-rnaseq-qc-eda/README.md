# Project 16 — RNA-seq Count-Matrix Quality Control and Exploratory Data Analysis

## Project overview
This project performs an initial quality-control (QC) and exploratory analysis of a **gene-level RNA-seq raw count matrix**. It checks matrix structure and count values, summarises library sizes and detected genes, filters very-low-count genes for exploratory plots, and produces sample-correlation and principal-component analysis (PCA) visualisations.

This is a count-matrix workflow. It does **not** process raw FASTQ files, assess read quality, align reads, quantify transcripts, or perform differential-expression testing.

## Objectives
1. Validate a gene-by-sample raw count matrix.
2. Summarise sequencing library sizes and gene detection per sample.
3. Quantify zero-count proportions and count distributions.
4. Filter low-count genes for exploratory analysis using a transparent threshold.
5. Calculate sample correlations and PCA from log2-transformed counts per million (log2-CPM).
6. Export QC tables, plots and a reproducible summary.

## Input data format
Provide a CSV file with:
- one row per gene or feature;
- a column named \`gene_id\` containing unique feature identifiers;
- one column per sample containing non-negative integer raw counts.

Example:

\`\`\`csv
gene_id,Control_1,Control_2,Treated_1,Treated_2
GENE001,120,98,230,215
GENE002,0,2,0,1
GENE003,45,51,38,42
\`\`\`

Use raw integer counts from a documented quantification workflow (for example, featureCounts or an equivalent gene-level count method). Do not use TPM, FPKM, RPKM, normalised counts or log-transformed values as input to this script.

## Data provenance
Record the organism, genome annotation release, reference genome, quantification tool/version, counting settings, sample identifiers, experimental groups, and data source/accession. Keep a separate sample metadata sheet with biological group and replicate information. This script does not infer group labels from sample names.

## Requirements
- Python 3.9+
- pandas
- NumPy
- Matplotlib
- scikit-learn

Install:

\`\`\`bash
python -m pip install -r requirements.txt
\`\`\`

## Run

\`\`\`bash
python rnaseq_qc_eda.py --input gene_counts.csv --out rnaseq_qc_results
\`\`\`

Optional filtering controls:

\`\`\`bash
python rnaseq_qc_eda.py --input gene_counts.csv --min-count 10 --min-samples 2 --out qc_results
\`\`\`

The defaults retain genes with at least 10 counts in at least 2 samples for exploratory PCA and correlation plots. The original matrix is retained for library-level summaries.

## Workflow
1. Read the CSV and validate the required \`gene_id\` column.
2. Check that gene IDs are unique and sample columns contain non-negative integer counts.
3. Calculate library size, number of detected genes, zero-count fraction and median count for each sample.
4. Calculate gene-level mean and variance across samples.
5. Apply the stated low-count filter for exploratory visualisations.
6. Convert retained counts to CPM and calculate log2(CPM + 1).
7. Calculate Pearson sample correlations and PCA coordinates.
8. Export tables, plots and a text summary.

## Outputs

| File | Description |
|---|---|
| \`sample_qc_metrics.csv\` | Library size, detected genes, zero fraction and median count |
| \`gene_count_summary.csv\` | Mean, variance and number of samples with non-zero counts per gene |
| \`filtered_log2_cpm.csv\` | Filtered log2(CPM + 1) matrix used for exploratory plots |
| \`sample_correlation.csv\` | Pearson correlation matrix between samples |
| \`pca_coordinates.csv\` | PC1 and PC2 scores for each sample |
| \`library_sizes.png\` | Per-sample library-size plot |
| \`detected_genes.png\` | Number of detected genes per sample |
| \`sample_correlation_heatmap.png\` | Sample correlation heatmap |
| \`pca_plot.png\` | PCA of filtered log2-CPM values |
| \`qc_summary.txt\` | Input checks, filtering settings and summary |

## Interpretation
- **Library size:** total raw counts assigned to features in a sample. It is not itself a complete measure of sequencing quality.
- **Detected genes:** number of genes with at least one count in a sample; strongly affected by sequencing depth and annotation.
- **Zero fraction:** proportion of matrix entries equal to zero for each sample.
- **Sample correlation:** high correlation can indicate similar overall expression profiles, but it does not prove sample identity or absence of batch effects.
- **PCA:** an unsupervised summary of major variation. Separation may reflect biology, batch, library preparation, outliers or other technical factors.

## Limitations and cautions
- This is exploratory QC, not a replacement for FASTQ-level QC with tools such as FastQC/MultiQC.
- Library-size and detected-gene metrics cannot independently determine whether a sample should be excluded.
- The script does not use sample metadata, model batch effects or test differential expression.
- log2-CPM is used for visual exploration only. Differential-expression analysis should use an appropriate count-based statistical method such as DESeq2 or edgeR.
- PCA and correlation can be unstable with very small sample numbers or very few retained genes.
- The low-count threshold is a user-selected exploratory filter, not a universal biological rule.
- Biological conclusions require documented sample design, replication and downstream statistical analysis.

## References and resources
1. Conesa A, et al. A survey of best practices for RNA-seq data analysis. *Genome Biology*. 2016;17:13. https://doi.org/10.1186/s13059-016-0881-8
2. Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*. 2014;15:550. https://doi.org/10.1186/s13059-014-0550-8
3. Robinson MD, McCarthy DJ, Smyth GK. edgeR: a Bioconductor package for differential expression analysis of digital gene expression data. *Bioinformatics*. 2010;26(1):139–140. https://doi.org/10.1093/bioinformatics/btp616
4. FastQC: https://www.bioinformatics.babraham.ac.uk/projects/fastqc/
5. MultiQC: https://multiqc.info/

## Reproducibility statement
The repository contains code and documentation only. A real, provenance-documented raw count matrix must be supplied before sample-level results can be interpreted. No biological findings are claimed by this project template.
