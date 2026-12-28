# Paired Breast Tumour vs Adjacent Normal Expression Analysis (GSE15852)

**Project 06 | Real public biological dataset | R + Bioconductor**

## Research question

Which genes show different expression between breast tumour tissue and its paired adjacent normal tissue in the public GEO study GSE15852?

## Public dataset

- **GEO accession:** https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE15852
- **Organism:** Homo sapiens
- **Platform:** GPL96 — Affymetrix Human Genome U133A
- **Study design:** 43 breast tumour samples and 43 paired adjacent normal samples (86 samples; 43 patient pairs).
- **Original publication:** Pau Ni et al., *Gene expression patterns distinguish breast carcinomas from normal breast tissues: the Malaysian context*. PubMed PMID: 20097481 — https://pubmed.ncbi.nlm.nih.gov/20097481/

GEO reports 43 breast tumours and their 43 paired normal controls. This project uses the processed Series Matrix values supplied by GEO, not the original raw CEL files.

## Analysis workflow

1. Download the GEO Series Matrix using GEOquery.
2. Read sample titles and identify tissue group and patient-pair identifier.
3. Verify 43 complete tumour/normal pairs before modelling.
4. Apply log2 transformation to positive MAS5 signal values using log2(value + 1).
5. Map GPL96 probe IDs to gene symbols with the Bioconductor annotation package hgu133a.db.
6. Average multiple probes mapping to the same gene symbol.
7. Fit a paired linear model with limma, accounting for patient pair in the design matrix.
8. Apply empirical Bayes moderation and Benjamini–Hochberg false-discovery-rate adjustment.
9. Export the complete gene-level results, top 50 table and volcano plot.

## Main contrast

Cancer minus Normal.

A positive log2 fold change indicates higher expression in tumour samples; a negative value indicates lower expression in tumour samples. The adjusted p-value is the Benjamini–Hochberg FDR.

## Run the analysis

Install R (4.3 or later recommended), then run the script from this folder:

    source("analysis.R")

The script installs missing Bioconductor packages when needed. Internet access is required for the first run because GEO and annotation packages are downloaded.

## Output files

Created under results/:

- differential_expression_all_genes.csv — all tested genes, logFC, average expression, t-statistic, raw p-value and adjusted p-value.
- top50_differentially_expressed_genes.csv — first 50 rows ranked by adjusted significance.
- volcano_plot.png — log2 fold change versus -log10 adjusted p-value.
- analysis_session_info.txt — R and package session information.
- sample_metadata_used.csv — sample group and patient-pair mapping used in the model.

## Important interpretation limits

- This is a retrospective analysis of one historical microarray cohort, not a clinical diagnostic test.
- The GEO Series Matrix contains submitter-processed MAS5 signal values. This workflow does not reprocess raw CEL files or perform raw-array quality control.
- The tumour and adjacent-normal tissues are paired samples; the patient-pair term is included in the statistical model.
- Multiple testing is controlled using the Benjamini–Hochberg procedure.
- Differential expression does not establish causality, protein abundance, therapeutic value or clinical utility.
- Adjacent normal tissue is not necessarily equivalent to tissue from healthy donors.
- Findings require independent-cohort replication and biological validation before stronger claims can be made.

## References

1. NCBI Gene Expression Omnibus. GSE15852: Expression data from human breast tumors and their paired normal tissues. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE15852
2. Pau Ni IB, et al. Gene expression patterns distinguish breast carcinomas from normal breast tissues: the Malaysian context. PubMed PMID: 20097481. https://pubmed.ncbi.nlm.nih.gov/20097481/
3. Ritchie ME, et al. limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Research. 2015;43(7):e47. https://doi.org/10.1093/nar/gkv007
4. Davis S, Meltzer PS. GEOquery: a bridge between the Gene Expression Omnibus (GEO) and BioConductor. Bioinformatics. 2007;23(14):1846–1847. https://doi.org/10.1093/bioinformatics/btm254

---
Educational research portfolio project. Numerical findings are not claimed until the documented workflow is run and checked.
