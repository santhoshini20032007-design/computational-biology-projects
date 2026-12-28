# Independent Breast Cancer Cohort Validation (GSE42568)

**Project 07 | Independent public GEO cohort | R + Bioconductor**

## Objective

Use a second, independent breast-tissue microarray cohort to test whether expression changes observed in Project 06 (GSE15852) show a similar direction in another dataset. This is a separate cohort analysis, not a pooled analysis.

## Dataset

- **GEO accession:** https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE42568
- **Organism:** Homo sapiens
- **Platform:** GPL570 — Affymetrix Human Genome U133 Plus 2.0 Array
- **GEO study design:** 104 breast cancer biopsies and 17 normal breast tissues (121 samples total).
- **Processed data:** GEO Series Matrix. Published analyses describe the matrix as log2 GCRMA expression values.
- **Original study:** Clarke et al., *Breast Cancer Research* (2013). Dataset record and sample design are available through NCBI GEO.

GSE42568 is independent of GSE15852 and uses a different Affymetrix platform (GPL570 rather than GPL96). The cohorts must therefore be analysed separately. This project does not merge their expression matrices.

## Workflow

1. Download the processed GSE42568 Series Matrix using GEOquery.
2. Inspect sample titles and sample-characteristic metadata.
3. Classify samples only when the available metadata clearly identifies tumour/cancer or normal tissue.
4. Stop with an informative error if sample classification is ambiguous or the expected 104/17 group counts are not reproduced.
5. Use the supplied processed expression values without applying a second log transformation or normalization step.
6. Map GPL570 probe sets to gene symbols using `hgu133plus2.db`.
7. Average multiple probe sets mapping to the same gene symbol.
8. Fit an unpaired limma model comparing Cancer with Normal.
9. Apply empirical Bayes moderation and Benjamini–Hochberg FDR correction.
10. Export all gene-level results and a volcano plot.

## Cross-cohort validation principle

After both projects have been run, compare genes by **gene symbol**, not by probe ID. A gene showing the same direction of change in both independent cohorts is a candidate for further investigation. Record effect sizes and adjusted p-values from each cohort separately.

Do not claim replication merely because a gene appears in both top-50 lists. A transparent validation table should include each cohort's log2 fold change, adjusted p-value, and direction. A pre-specified gene list from Project 06 can be evaluated in Project 07 without reselecting genes based on Project 07 results.

## Run

With R 4.3 or later recommended:

```r
source("analysis.R")
```

Internet access is needed for the first run to retrieve GEO data and Bioconductor annotation packages.

## Outputs

The script writes files into `results/`:

- `differential_expression_all_genes.csv`
- `top50_differentially_expressed_genes.csv`
- `volcano_plot.png`
- `sample_metadata_used.csv`
- `analysis_session_info.txt`

## Interpretation and limitations

- This is an observational, retrospective microarray analysis.
- The cohort has 104 tumour samples and 17 normal samples; it is not a paired design.
- The model is unpaired and does not use a patient-pair blocking term.
- The Series Matrix is processed data; this script does not perform raw CEL quality control or RMA/GCRMA preprocessing.
- The GEO sample metadata must pass explicit classification and sample-count checks before modelling.
- Different platforms and cohorts can produce different effect sizes. Analyse each cohort separately and compare gene-level direction and statistical evidence only after mapping to common gene symbols.
- Cross-cohort agreement is supportive evidence, not proof of causality, clinical utility, or experimental validation.

## References

1. NCBI Gene Expression Omnibus. GSE42568: Breast Cancer Gene Expression Analysis. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE42568
2. Clarke C, et al. Breast cancer gene expression analysis. GSE42568 study record, NCBI GEO. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE42568
3. Ritchie ME, et al. limma powers differential expression analyses for RNA-sequencing and microarray studies. *Nucleic Acids Research*. 2015;43(7):e47. https://doi.org/10.1093/nar/gkv007
4. Davis S, Meltzer PS. GEOquery: a bridge between the Gene Expression Omnibus (GEO) and BioConductor. *Bioinformatics*. 2007;23(14):1846–1847. https://doi.org/10.1093/bioinformatics/btm254

---
Educational research portfolio project. The analysis script has been added to the repository but has not yet been executed; no differential-expression findings are claimed.
