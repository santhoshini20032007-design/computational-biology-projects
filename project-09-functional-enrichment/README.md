# Functional Enrichment of Cross-Cohort Breast Cancer Candidates

**Project 09 | GO, KEGG and STRING-based interpretation | R + Bioconductor**

## Research objective

Explore the biological processes and pathways associated with genes that show consistent differential-expression direction across the independent breast cancer cohorts analysed in Projects 06–08.

This is a downstream interpretation project. It does not discover or validate genes independently; it uses the gene-level comparison produced by Project 08.

## Required input

Run Project 08 and copy this file into the `input/` folder:

`input/cross_cohort_gene_comparison.csv`

The file must contain:

- `gene_symbol`
- `logFC_GSE15852`
- `logFC_GSE42568`
- `FDR_GSE15852`
- `FDR_GSE42568`
- `direction_agreement`

## Candidate definitions

The script creates two explicitly labelled candidate sets:

1. **Primary stringent set:** same-direction genes with BH FDR < 0.05 in both cohorts.
2. **Exploratory set:** same-direction genes with BH FDR < 0.05 in at least one cohort.

The exploratory set must not be described as independently replicated. Upregulated and downregulated candidate lists are analysed separately.

## Analysis workflow

1. Validate the Project 08 input schema and numeric values.
2. Select the primary and exploratory gene sets using the rules above.
3. Convert HGNC gene symbols to Entrez Gene identifiers with `org.Hs.eg.db`.
4. Perform GO Biological Process over-representation analysis using `clusterProfiler::enrichGO`.
5. Perform KEGG pathway over-representation analysis using `clusterProfiler::enrichKEGG`.
6. Apply Benjamini–Hochberg correction through the enrichment functions.
7. Optionally map candidates to STRING protein identifiers and export high-confidence interaction edges (combined score >= 700).
8. Export candidate lists, mapping tables, enrichment tables and network edge tables.

## Background universe

For each enrichment analysis, the background universe is the set of genes represented in the Project 08 cross-cohort comparison file and successfully mapped to Entrez IDs. This is a practical measured-gene universe for this analysis, not the entire human genome.

## Run

From this folder in R:

```r
source("functional_enrichment.R")
```

The script installs required Bioconductor packages when needed. Internet access is required for package installation and online KEGG/STRING queries.

## Output files

Created under `results/`:

- `candidate_genes_primary.csv`
- `candidate_genes_exploratory.csv`
- `symbol_entrez_mapping.csv`
- GO Biological Process enrichment CSVs for primary and exploratory up/down sets
- KEGG enrichment CSVs for primary and exploratory up/down sets
- STRING mapping and high-confidence interaction edge CSVs, when the STRING service is available
- `analysis_summary.txt`

If a candidate set is too small for meaningful over-representation analysis, the script records the limitation and writes an empty result table rather than inventing enrichment findings.

## Interpretation limits

- Over-representation analysis is sensitive to the selected gene list and background universe.
- GO terms and KEGG pathways are overlapping annotation systems; enriched terms are not proof of pathway activation.
- A gene's differential-expression direction does not directly establish protein activity or pathway flux.
- STRING edges represent known or predicted functional associations, not necessarily direct physical binding in breast tissue.
- The stringent candidate set is a cross-cohort statistical consistency filter, not experimental validation.
- Results should be interpreted alongside gene-level effect sizes, adjusted p-values, study design and the original literature.
- No pathway or network findings are claimed until the upstream data are supplied and this script has been run.

## References

1. Yu G, et al. clusterProfiler: an R package for comparing biological themes among gene clusters. *OMICS*. 2012;16(5):284–287. https://doi.org/10.1089/omi.2011.0118
2. Kanehisa M, et al. KEGG: integrating viruses and cellular organisms. *Nucleic Acids Research*. 2021;49(D1):D545–D551. https://doi.org/10.1093/nar/gkaa970
3. Szklarczyk D, et al. The STRING database in 2023. *Nucleic Acids Research*. 2023;51(D1):D638–D646. https://doi.org/10.1093/nar/gkac1000
4. NCBI Gene. Entrez Gene database. https://www.ncbi.nlm.nih.gov/gene/

---
Educational computational biology project. Enrichment and interaction results must be generated and reviewed before biological conclusions are written.
