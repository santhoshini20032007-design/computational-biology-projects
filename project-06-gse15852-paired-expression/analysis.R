#!/usr/bin/env Rscript

# Project 06: Paired differential-expression analysis of GSE15852
# Real public GEO processed microarray data; no synthetic expression values.
# This is an educational re-analysis, not a clinical diagnostic tool.

required <- c("GEOquery", "limma", "Biobase")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  stop(
    "Missing Bioconductor packages: ", paste(missing, collapse = ", "),
    ". Install them with BiocManager::install(c(",
    paste(sprintf('"%s"', missing), collapse = ", "), "))."
  )
}

suppressPackageStartupMessages({
  library(GEOquery)
  library(limma)
  library(Biobase)
})

accession <- "GSE15852"
platform_id <- "GPL96"
out_dir <- "results"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

message("Downloading processed GEO Series Matrix for ", accession, " ...")
geo_objects <- getGEO(accession, GSEMatrix = TRUE, getGPL = TRUE)

if (length(geo_objects) == 0) {
  stop("GEOquery returned no ExpressionSet objects for ", accession, ".")
}

platforms <- vapply(geo_objects, Biobase::annotation, character(1))
selected <- which(platforms == platform_id)
if (length(selected) != 1) {
  stop(
    "Expected exactly one ExpressionSet for ", platform_id,
    "; found ", length(selected), ". Available platforms: ",
    paste(platforms, collapse = ", ")
  )
}

eset <- geo_objects[[selected]]
expr <- Biobase::exprs(eset)
pheno <- Biobase::pData(eset)
feature <- Biobase::fData(eset)

if (nrow(expr) == 0 || ncol(expr) == 0) stop("Expression matrix is empty.")
if (is.null(rownames(expr))) stop("Expression matrix has no probe identifiers.")

# GEO titles in this series use patient identifiers ending in N (normal)
# and T (tumour), e.g. BC0043N and BC0043T.
if (!("title" %in% colnames(pheno))) {
  stop("GEO sample metadata has no 'title' column; refusing to guess sample groups.")
}
titles <- as.character(pheno$title)
upper_titles <- toupper(titles)

group <- ifelse(
  grepl("NORMAL", upper_titles) | grepl("BC[0-9]+N$", upper_titles),
  "Normal",
  ifelse(
    grepl("CANCER|TUMOU?R", upper_titles) | grepl("BC[0-9]+T$", upper_titles),
    "Tumour",
    NA_character_
  )
)

patient_id <- sub(".*(BC[0-9]+)[NT]$", "\\1", upper_titles)
valid_pair_id <- grepl("BC[0-9]+[NT]$", upper_titles)
patient_id[!valid_pair_id] <- NA_character_

metadata <- data.frame(
  geo_sample = rownames(pheno),
  title = titles,
  patient_id = patient_id,
  group = group,
  stringsAsFactors = FALSE
)

if (anyNA(metadata$group) || anyNA(metadata$patient_id)) {
  bad <- metadata[is.na(metadata$group) | is.na(metadata$patient_id), , drop = FALSE]
  write.csv(bad, file.path(out_dir, "samples_requiring_manual_review.csv"), row.names = FALSE)
  stop(
    "Could not confidently identify tissue group and paired patient ID for all samples. ",
    "Review results/samples_requiring_manual_review.csv; no differential analysis was run."
  )
}

metadata$group <- factor(metadata$group, levels = c("Normal", "Tumour"))
metadata$patient_id <- factor(metadata$patient_id)

pair_table <- table(metadata$patient_id, metadata$group)
if (nrow(pair_table) != 43 || ncol(pair_table) != 2 || any(pair_table != 1)) {
  stop(
    "Expected 43 complete patient pairs (one Normal and one Tumour per patient). ",
    "Observed ", nrow(pair_table), " patient IDs. Check the GEO metadata before analysis."
  )
}

if (ncol(expr) != nrow(metadata)) stop("Expression columns do not match metadata rows.")
metadata <- metadata[match(colnames(expr), metadata$geo_sample), , drop = FALSE]
if (anyNA(metadata$geo_sample)) stop("Could not align GEO metadata with expression columns.")

write.csv(metadata, file.path(out_dir, "sample_metadata_used.csv"), row.names = FALSE)

# GEO processed microarray matrices are generally already log2 transformed.
# Only transform when all values are positive and the range strongly suggests
# unlogged fluorescence intensities. Record the decision for reproducibility.
value_range <- range(expr, na.rm = TRUE)
transform_note <- "No log2 transformation applied; processed GEO values assumed log-scale."
if (is.finite(value_range[1]) && value_range[1] > 0 && value_range[2] > 100) {
  expr <- log2(expr)
  transform_note <- "Applied log2 transformation because positive values exceeded 100."
}
message("Expression range after preprocessing decision: ",
        paste(signif(range(expr, na.rm = TRUE), 4), collapse = " to "))
message(transform_note)

if (anyNA(expr)) {
  stop("Expression matrix contains missing values. Resolve missingness before limma analysis.")
}

# Identify a gene-symbol field from the GPL96 feature annotation.
symbol_col <- grep("gene.?symbol", colnames(feature), ignore.case = TRUE, value = TRUE)
if (length(symbol_col) > 0) {
  symbols <- as.character(feature[[symbol_col[1]]])
  symbols <- trimws(symbols)
  usable <- !is.na(symbols) & nzchar(symbols) & symbols != "---"
  expr <- expr[usable, , drop = FALSE]
  symbols <- symbols[usable]
  if (length(symbols) == 0) stop("No usable gene symbols found in GPL96 annotation.")
  # Average multiple probes assigned to the same gene symbol on the log scale.
  expr_gene <- limma::avereps(expr, ID = symbols)
  feature_level <- "Gene symbols; multiple probes averaged using limma::avereps."
} else {
  warning("No gene-symbol column found in platform annotation; analysing probe IDs.")
  expr_gene <- expr
  feature_level <- "Probe-level; gene-symbol annotation column was unavailable."
}

if (nrow(expr_gene) < 2) stop("Too few features remain after annotation processing.")

# Paired design: each patient contributes one Normal and one Tumour sample.
design <- model.matrix(~ patient_id + group, data = metadata)
coef_name <- "groupTumour"
if (!(coef_name %in% colnames(design))) {
  stop("Tumour coefficient not found in design matrix: ", paste(colnames(design), collapse = ", "))
}

fit <- limma::lmFit(expr_gene, design)
fit <- limma::eBayes(fit, trend = TRUE, robust = TRUE)
results <- limma::topTable(
  fit,
  coef = coef_name,
  number = Inf,
  adjust.method = "BH",
  sort.by = "P"
)
results$feature_id <- rownames(results)
results$direction <- ifelse(
  results$logFC > 0, "Higher in tumour",
  ifelse(results$logFC < 0, "Lower in tumour", "No difference")
)
results <- results[, c("feature_id", setdiff(colnames(results), "feature_id"))]
write.csv(
  results,
  file.path(out_dir, paste0("differential_expression_", accession, ".csv")),
  row.names = FALSE
)

# PCA is a descriptive quality-control view, not a batch correction.
pca <- prcomp(t(expr_gene), center = TRUE, scale. = FALSE)
pca_var <- (pca$sdev^2) / sum(pca$sdev^2)
plot_file <- file.path(out_dir, paste0("PCA_", accession, ".png"))
png(plot_file, width = 1200, height = 900, res = 150)
plot(
  pca$x[, 1], pca$x[, 2],
  col = ifelse(metadata$group == "Tumour", "firebrick", "steelblue"),
  pch = 19, xlab = sprintf("PC1 (%.1f%%)", 100 * pca_var[1]),
  ylab = sprintf("PC2 (%.1f%%)", 100 * pca_var[2]),
  main = paste(accession, "- PCA of processed expression")
)
legend(
  "topright", legend = c("Normal", "Tumour"),
  col = c("steelblue", "firebrick"), pch = 19, bty = "n"
)
dev.off()

fdr_hits <- sum(results$adj.P.Val < 0.05, na.rm = TRUE)
message("\nAnalysis complete.")
message("Samples: ", nrow(metadata), " (43 paired patients)")
message("Features tested: ", nrow(results))
message("Features with BH-adjusted p-value < 0.05: ", fdr_hits)
message("Feature level: ", feature_level)
message("Preprocessing: ", transform_note)
message("Results saved in: ", normalizePath(out_dir))
message("Interpretation: association in this dataset only; not a clinical biomarker claim.")
