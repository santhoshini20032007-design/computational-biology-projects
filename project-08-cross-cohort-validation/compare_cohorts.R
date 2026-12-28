# Project 08: compare independent gene-level results from GSE15852 and GSE42568
# Descriptive cross-cohort comparison; not a formal meta-analysis.

if (!requireNamespace("ggplot2", quietly = TRUE)) {
  install.packages("ggplot2")
}
suppressPackageStartupMessages(library(ggplot2))

input_dir <- "input"
out_dir <- "results"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

file_15852 <- file.path(input_dir, "GSE15852_differential_expression_all_genes.csv")
file_42568 <- file.path(input_dir, "GSE42568_differential_expression_all_genes.csv")

required_columns <- c("gene_symbol", "logFC", "adj.P.Val")

read_de_table <- function(path, cohort_name) {
  if (!file.exists(path)) {
    stop(
      "Missing input file: ", path,
      ". Run the relevant upstream project and copy its all-genes CSV into input/."
    )
  }

  x <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  missing_cols <- setdiff(required_columns, names(x))
  if (length(missing_cols)) {
    stop(cohort_name, " file is missing required columns: ",
         paste(missing_cols, collapse = ", "))
  }

  x$gene_symbol <- trimws(as.character(x$gene_symbol))
  x$logFC <- suppressWarnings(as.numeric(x$logFC))
  x$adj.P.Val <- suppressWarnings(as.numeric(x$adj.P.Val))

  x <- x[
    !is.na(x$gene_symbol) & nzchar(x$gene_symbol) &
      is.finite(x$logFC) & is.finite(x$adj.P.Val) &
      x$adj.P.Val >= 0 & x$adj.P.Val <= 1,
    c("gene_symbol", "logFC", "adj.P.Val")
  ]

  if (!nrow(x)) stop(cohort_name, " has no valid rows after filtering.")

  # If a symbol appears more than once, retain the row with the smallest
  # adjusted p-value; this rule is applied identically to both cohorts.
  x <- x[order(x$gene_symbol, x$adj.P.Val), ]
  x <- x[!duplicated(x$gene_symbol), ]
  names(x) <- c("gene_symbol", paste0("logFC_", cohort_name),
                paste0("FDR_", cohort_name))
  x
}

a <- read_de_table(file_15852, "GSE15852")
b <- read_de_table(file_42568, "GSE42568")

comparison <- merge(a, b, by = "gene_symbol", all = FALSE)
if (!nrow(comparison)) {
  stop("No shared gene symbols were found. Check gene annotation and input files.")
}

comparison$direction_GSE15852 <- ifelse(
  comparison$logFC_GSE15852 > 0, "Higher in tumour",
  ifelse(comparison$logFC_GSE15852 < 0, "Lower in tumour", "No change")
)
comparison$direction_GSE42568 <- ifelse(
  comparison$logFC_GSE42568 > 0, "Higher in cancer",
  ifelse(comparison$logFC_GSE42568 < 0, "Lower in cancer", "No change")
)

comparison$direction_agreement <- with(
  comparison,
  ifelse(
    sign(logFC_GSE15852) == sign(logFC_GSE42568),
    "Same direction",
    "Opposite direction"
  )
)

comparison$FDR_significant_GSE15852 <- comparison$FDR_GSE15852 < 0.05
comparison$FDR_significant_GSE42568 <- comparison$FDR_GSE42568 < 0.05

comparison$evidence_category <- with(comparison, ifelse(
  direction_agreement == "Same direction" &
    FDR_significant_GSE15852 & FDR_significant_GSE42568,
  "Same direction; FDR-significant in both",
  ifelse(
    direction_agreement == "Same direction" &
      (FDR_significant_GSE15852 | FDR_significant_GSE42568),
    "Same direction; significant in one",
    ifelse(
      direction_agreement == "Opposite direction",
      "Opposite direction",
      "Same direction; not significant in either"
    )
  )
))

comparison <- comparison[order(
  comparison$FDR_GSE15852,
  comparison$FDR_GSE42568
), ]

write.csv(
  comparison,
  file.path(out_dir, "cross_cohort_gene_comparison.csv"),
  row.names = FALSE
)

category_summary <- as.data.frame(table(comparison$evidence_category))
names(category_summary) <- c("evidence_category", "number_of_shared_genes")
write.csv(
  category_summary,
  file.path(out_dir, "cross_cohort_category_summary.csv"),
  row.names = FALSE
)

plot_data <- comparison
plot_data$evidence_category <- factor(
  plot_data$evidence_category,
  levels = c(
    "Same direction; FDR-significant in both",
    "Same direction; significant in one",
    "Opposite direction",
    "Same direction; not significant in either"
  )
)

p <- ggplot(
  plot_data,
  aes(x = logFC_GSE15852, y = logFC_GSE42568)
) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_point(aes(alpha = evidence_category), size = 1.4) +
  labs(
    title = "Cross-cohort comparison of breast cancer gene expression",
    subtitle = "GSE15852 (paired) versus GSE42568 (unpaired)",
    x = "GSE15852 log2 fold change (tumour - adjacent normal)",
    y = "GSE42568 log2 fold change (cancer - normal)",
    alpha = "Evidence category"
  ) +
  theme_classic()

ggsave(
  file.path(out_dir, "logFC_cross_cohort_scatter.png"),
  plot = p, width = 8, height = 6, dpi = 300
)

same_direction <- sum(comparison$direction_agreement == "Same direction")
both_significant <- sum(
  comparison$direction_agreement == "Same direction" &
    comparison$FDR_significant_GSE15852 &
    comparison$FDR_significant_GSE42568
)

message("Cross-cohort comparison complete.")
message("Shared gene symbols: ", nrow(comparison))
message("Same-direction genes: ", same_direction)
message("Same-direction and FDR-significant in both cohorts: ", both_significant)
message("Outputs saved in: ", normalizePath(out_dir))
message("This is a descriptive comparison, not formal meta-analysis or clinical validation.")
