# Project 07: independent breast cancer cohort analysis, GEO GSE42568
# Uses GEO's processed Series Matrix values. No raw CEL preprocessing is performed.

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

bioc_packages <- c("GEOquery", "limma", "hgu133plus2.db", "AnnotationDbi")
cran_packages <- c("ggplot2")

for (pkg in bioc_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    BiocManager::install(pkg, ask = FALSE, update = FALSE)
  }
}
for (pkg in cran_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}

suppressPackageStartupMessages({
  library(GEOquery)
  library(limma)
  library(hgu133plus2.db)
  library(AnnotationDbi)
  library(ggplot2)
})

out_dir <- "results"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

message("Downloading GSE42568 Series Matrix...")
gse_list <- getGEO("GSE42568", GSEMatrix = TRUE, getGPL = FALSE)
if (length(gse_list) != 1L) {
  stop("Expected one GPL570 ExpressionSet. Inspect the GEO series/platform structure.")
}
eset <- gse_list[[1]]
expr <- exprs(eset)
pheno <- as.data.frame(pData(eset), stringsAsFactors = FALSE)

if (ncol(expr) != nrow(pheno)) {
  stop("Expression columns and phenotype rows do not align.")
}
if (!identical(colnames(expr), rownames(pheno))) {
  stop("Sample order mismatch between expression matrix and phenotype data.")
}

# Use only sample-identification fields; do not classify from unrelated clinical
# characteristics such as receptor status, grade, treatment or outcome.
metadata_fields <- intersect(
  c("title", "source_name_ch1", grep("^characteristics_ch1", names(pheno), value = TRUE)),
  names(pheno)
)
if (!length(metadata_fields)) {
  stop("No suitable sample title/source/characteristics fields were found.")
}

sample_text <- vapply(seq_len(nrow(pheno)), function(i) {
  paste(unlist(pheno[i, metadata_fields, drop = FALSE]), collapse = " | ")
}, character(1))
sample_text <- tolower(sample_text)

# Conservative keyword rules. Samples with both signals or neither signal are
# deliberately left unclassified and cause the script to stop.
normal_pattern <- "normal breast|normal tissue|non[- ]tumou?r|healthy breast"
cancer_pattern <- "breast cancer|breast carcinoma|tumou?r tissue|primary tumour|primary tumor|cancer tissue"

is_normal <- grepl(normal_pattern, sample_text, perl = TRUE)
is_cancer <- grepl(cancer_pattern, sample_text, perl = TRUE)

group <- ifelse(
  is_normal & !is_cancer, "Normal",
  ifelse(is_cancer & !is_normal, "Cancer", NA_character_)
)

if (anyNA(group)) {
  unresolved <- data.frame(
    geo_sample = rownames(pheno)[is.na(group)],
    title = as.character(pheno$title[is.na(group)]),
    metadata = sample_text[is.na(group)],
    stringsAsFactors = FALSE
  )
  write.csv(unresolved, file.path(out_dir, "unclassified_samples_for_manual_review.csv"),
            row.names = FALSE)
  stop(
    "Some samples could not be classified unambiguously from sample metadata. ",
    "Review results/unclassified_samples_for_manual_review.csv; do not guess labels."
  )
}

group <- factor(group, levels = c("Normal", "Cancer"))
group_counts <- table(group)
if (ncol(expr) != 121L ||
    !identical(as.integer(group_counts[c("Normal", "Cancer")]), c(17L, 104L))) {
  stop(
    "Expected 121 samples: 17 Normal and 104 Cancer. Observed: ",
    paste(names(group_counts), as.integer(group_counts), collapse = "; "),
    ". Review sample metadata before proceeding."
  )
}

sample_info <- data.frame(
  geo_sample = rownames(pheno),
  title = as.character(pheno$title),
  group = group,
  metadata_used = sample_text,
  stringsAsFactors = FALSE
)
write.csv(sample_info, file.path(out_dir, "sample_metadata_used.csv"), row.names = FALSE)

if (any(!is.finite(expr))) {
  stop("Expression matrix contains non-finite values.")
}

# GEO/published dataset descriptions identify the supplied matrix as processed
# log2 GCRMA values. Do not log-transform or normalize it a second time.
if (quantile(expr, 0.99, na.rm = TRUE) > 100) {
  stop("Expression scale does not resemble log2 microarray values; inspect GEO processing before analysis.")
}

annotation <- AnnotationDbi::select(
  hgu133plus2.db,
  keys = rownames(expr),
  keytype = "PROBEID",
  columns = "SYMBOL"
)
annotation <- annotation[!is.na(annotation$SYMBOL) & annotation$SYMBOL != "", ]
annotation <- annotation[!duplicated(annotation$PROBEID), ]

common_probes <- intersect(rownames(expr), annotation$PROBEID)
if (length(common_probes) < 1000L) {
  stop("Too few GPL570 probes mapped; verify platform annotation.")
}
expr_mapped <- expr[common_probes, , drop = FALSE]
symbols <- annotation$SYMBOL[match(common_probes, annotation$PROBEID)]
names(symbols) <- common_probes
gene_expr <- limma::avereps(expr_mapped, ID = symbols)

design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)
contrast <- makeContrasts(Cancer - Normal, levels = design)

fit <- lmFit(gene_expr, design)
fit <- contrasts.fit(fit, contrast)
fit <- eBayes(fit, trend = TRUE, robust = TRUE)

results <- topTable(
  fit, number = Inf, adjust.method = "BH", sort.by = "P"
)
results$gene_symbol <- rownames(results)
results <- results[, c(
  "gene_symbol", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B"
)]

write.csv(results, file.path(out_dir, "differential_expression_all_genes.csv"),
          row.names = FALSE)
write.csv(head(results, 50),
          file.path(out_dir, "top50_differentially_expressed_genes.csv"),
          row.names = FALSE)

plot_data <- results
plot_data$neg_log10_fdr <- -log10(pmax(plot_data$adj.P.Val, .Machine$double.xmin))
plot_data$FDR_group <- ifelse(
  plot_data$adj.P.Val < 0.05 & plot_data$logFC > 0, "Higher in tumour",
  ifelse(plot_data$adj.P.Val < 0.05 & plot_data$logFC < 0,
         "Lower in tumour", "Not FDR-significant")
)

volcano <- ggplot(plot_data, aes(x = logFC, y = neg_log10_fdr)) +
  geom_point(aes(alpha = FDR_group), size = 1.2) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  geom_vline(xintercept = 0, linetype = "dotted") +
  labs(
    title = "GSE42568: breast cancer vs normal breast tissue",
    subtitle = "Unpaired limma model; Benjamini-Hochberg FDR",
    x = "log2 fold change (Cancer - Normal)",
    y = "-log10 adjusted p-value (FDR)",
    alpha = "Result group"
  ) +
  theme_classic()

ggsave(file.path(out_dir, "volcano_plot.png"), volcano,
       width = 8, height = 6, dpi = 300)
capture.output(sessionInfo(), file = file.path(out_dir, "analysis_session_info.txt"))

message("Analysis complete.")
message("Samples: ", ncol(expr), " (Normal = 17; Cancer = 104)")
message("Genes tested: ", nrow(results))
message("Genes with BH FDR < 0.05: ",
        sum(results$adj.P.Val < 0.05, na.rm = TRUE))
message("Outputs saved in: ", normalizePath(out_dir))
message("This is independent-cohort differential expression, not clinical validation.")
