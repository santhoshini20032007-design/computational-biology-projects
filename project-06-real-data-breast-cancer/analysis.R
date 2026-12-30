# Project 06: paired tumour-versus-adjacent-normal analysis of GEO GSE15852
# Uses submitter-processed MAS5 Series Matrix values; it does not process raw CEL files.

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

bioc_packages <- c("GEOquery", "limma", "hgu133a.db", "AnnotationDbi")
cran_packages <- c("ggplot2")

for (pkg in bioc_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    BiocManager::install(pkg, ask = FALSE, update = FALSE)
  }
}
for (pkg in cran_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

suppressPackageStartupMessages({
  library(GEOquery)
  library(limma)
  library(hgu133a.db)
  library(AnnotationDbi)
  library(ggplot2)
})

out_dir <- "results"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

message("Downloading GEO GSE15852 Series Matrix...")
gse_list <- getGEO("GSE15852", GSEMatrix = TRUE, getGPL = FALSE, returnType = "ExpressionSet")
if (length(gse_list) != 1L) {
  stop("Expected one GPL96 ExpressionSet for GSE15852; inspect the GEO series before proceeding.")
}
eset <- gse_list[[1]]

expr <- exprs(eset)
pheno <- as.data.frame(pData(eset))
if (is.null(rownames(pheno)) || ncol(expr) != nrow(pheno)) {
  stop("Expression matrix and sample metadata do not align.")
}
if (!"title" %in% colnames(pheno)) {
  stop("GEO sample metadata does not contain a title field.")
}

sample_title <- as.character(pheno$title)
is_normal <- grepl("^Normal\\b", sample_title, ignore.case = TRUE)
is_cancer <- grepl("^Cancer\\b", sample_title, ignore.case = TRUE)
tissue <- ifelse(is_cancer, "Cancer", ifelse(is_normal, "Normal", NA_character_))

# GEO titles encode patient identifiers such as BC0043N and BC0043T.
pair_id <- sub(".*(BC[0-9]+)[NT]$", "\\1", sample_title, perl = TRUE)
valid_pair <- !is.na(tissue) & grepl("^BC[0-9]+$", pair_id)
if (!all(valid_pair)) {
  bad <- sample_title[!valid_pair]
  stop(
    "Could not confidently classify every sample or extract its patient pair. ",
    "Review these GEO titles before proceeding: ",
    paste(bad, collapse = " | ")
  )
}

sample_info <- data.frame(
  sample = colnames(expr),
  title = sample_title,
  tissue = factor(tissue, levels = c("Normal", "Cancer")),
  pair_id = factor(pair_id),
  stringsAsFactors = FALSE
)
write.csv(sample_info, file.path(out_dir, "sample_metadata_used.csv"), row.names = FALSE)

pair_table <- table(sample_info$pair_id, sample_info$tissue)
if (nrow(pair_table) != 43L ||
    ncol(pair_table) != 2L ||
    any(pair_table != 1L) ||
    ncol(expr) != 86L) {
  stop(
    "Expected 43 complete pairs (one Normal and one Cancer sample per pair; 86 samples). ",
    "Observed ", nrow(pair_table), " pairs and ", ncol(expr), " samples. ",
    "Review the GEO sample mapping before proceeding."
  )
}

if (any(!is.finite(expr)) || any(expr < 0)) {
  stop("Expression matrix contains non-finite or negative values; inspect GEO data processing.")
}

# GEO describes these as MAS5 signal values. Apply log2(value + 1).
expr_log2 <- log2(expr + 1)

annotation <- AnnotationDbi::select(
  hgu133a.db,
  keys = rownames(expr_log2),
  keytype = "PROBEID",
  columns = c("SYMBOL")
)
annotation <- annotation[!is.na(annotation$SYMBOL) & annotation$SYMBOL != "", ]
annotation <- annotation[!duplicated(annotation$PROBEID), ]

common_probes <- intersect(rownames(expr_log2), annotation$PROBEID)
if (length(common_probes) < 1000L) {
  stop("Too few probes mapped to gene symbols; check platform annotation compatibility.")
}
expr_mapped <- expr_log2[common_probes, , drop = FALSE]
symbols <- annotation$SYMBOL[match(common_probes, annotation$PROBEID)]
names(symbols) <- common_probes

# Average multiple probe sets mapping to the same gene symbol.
gene_expr <- limma::avereps(expr_mapped, ID = symbols)
if (nrow(gene_expr) < 1000L) {
  stop("Gene-level matrix unexpectedly small after probe collapsing.")
}

# Paired design: each patient pair is included as a blocking term.
design <- model.matrix(~ pair_id + tissue, data = sample_info)
if (!"tissueCancer" %in% colnames(design)) {
  stop("Could not find the Cancer-versus-Normal coefficient in the design matrix.")
}

fit <- lmFit(gene_expr, design)
fit <- eBayes(fit, trend = TRUE, robust = TRUE)
all_results <- topTable(
  fit,
  coef = "tissueCancer",
  number = Inf,
  adjust.method = "BH",
  sort.by = "P"
)
all_results$gene_symbol <- rownames(all_results)
all_results <- all_results[, c(
  "gene_symbol", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B"
)]

write.csv(
  all_results,
  file.path(out_dir, "differential_expression_all_genes.csv"),
  row.names = FALSE
)
write.csv(
  head(all_results, 50),
  file.path(out_dir, "top50_differentially_expressed_genes.csv"),
  row.names = FALSE
)

plot_data <- all_results
plot_data$neg_log10_fdr <- -log10(pmax(plot_data$adj.P.Val, .Machine$double.xmin))
plot_data$FDR_group <- ifelse(
  plot_data$adj.P.Val < 0.05 & plot_data$logFC > 0, "Higher in tumour",
  ifelse(plot_data$adj.P.Val < 0.05 & plot_data$logFC < 0, "Lower in tumour", "Not FDR-significant")
)

volcano <- ggplot(plot_data, aes(x = logFC, y = neg_log10_fdr)) +
  geom_point(aes(alpha = FDR_group), size = 1.2) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  geom_vline(xintercept = 0, linetype = "dotted") +
  labs(
    title = "GSE15852: paired breast tumour vs adjacent normal",
    subtitle = "Limma; patient-pair adjusted; BH FDR",
    x = "log2 fold change (Cancer - Normal)",
    y = "-log10 adjusted p-value (FDR)",
    alpha = "Result group"
  ) +
  theme_classic()

ggsave(
  filename = file.path(out_dir, "volcano_plot.png"),
  plot = volcano,
  width = 8,
  height = 6,
  dpi = 300
)

capture.output(sessionInfo(), file = file.path(out_dir, "analysis_session_info.txt"))

n_fdr <- sum(all_results$adj.P.Val < 0.05, na.rm = TRUE)
message("Analysis complete.")
message("Samples: ", ncol(expr), " (43 paired patients)")
message("Genes tested: ", nrow(all_results))
message("Genes with BH FDR < 0.05: ", n_fdr)
message("Outputs saved in: ", normalizePath(out_dir))
message("Interpretation: exploratory cohort-level differential expression, not clinical validation.")
