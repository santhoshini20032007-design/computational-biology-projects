# Project 11: RNA-seq Differential Gene Expression Analysis with DESeq2
# Educational demonstration using simulated gene-level counts only.
# No patient or experimental data are used.

required_packages <- c("DESeq2", "ggplot2")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0) {
  stop(
    "Install the required packages before running: ",
    paste(missing_packages, collapse = ", "),
    call. = FALSE
  )
}

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
})

set.seed(20261229)

output_dir <- "results"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# 1. Simulate a teaching dataset with 500 genes and six biological replicates.
n_genes <- 500
sample_ids <- c("Control_1", "Control_2", "Control_3",
                "Treatment_1", "Treatment_2", "Treatment_3")

sample_metadata <- data.frame(
  sample_id = sample_ids,
  condition = factor(
    c(rep("Control", 3), rep("Treatment", 3)),
    levels = c("Control", "Treatment")
  )
)
rownames(sample_metadata) <- sample_metadata$sample_id

# Baseline mean counts vary between genes.
base_means <- exp(runif(n_genes, log(40), log(1200)))
true_log2fc <- rep(0, n_genes)
true_log2fc[1:25] <- 1
true_log2fc[26:50] <- -1

# Negative-binomial simulation with dispersion alpha = 0.15.
dispersion <- 0.15
count_matrix <- matrix(
  0L,
  nrow = n_genes,
  ncol = length(sample_ids),
  dimnames = list(sprintf("SIM_GENE_%04d", seq_len(n_genes)), sample_ids)
)

for (j in seq_along(sample_ids)) {
  condition_multiplier <- if (sample_metadata$condition[j] == "Treatment") {
    2 ^ true_log2fc
  } else {
    rep(1, n_genes)
  }
  sample_means <- base_means * condition_multiplier
  count_matrix[, j] <- rnbinom(
    n_genes,
    mu = sample_means,
    size = 1 / dispersion
  )
}

storage.mode(count_matrix) <- "integer"

write.csv(
  data.frame(gene_id = rownames(count_matrix), count_matrix, check.names = FALSE),
  file.path(output_dir, "simulated_counts.csv"),
  row.names = FALSE
)
write.csv(
  sample_metadata,
  file.path(output_dir, "sample_metadata.csv"),
  row.names = FALSE
)

# 2. Validate inputs and create the DESeq2 object.
stopifnot(
  ncol(count_matrix) == nrow(sample_metadata),
  identical(colnames(count_matrix), rownames(sample_metadata)),
  all(count_matrix >= 0),
  all(count_matrix == round(count_matrix))
)

dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData = sample_metadata,
  design = ~ condition
)

# Remove genes with very low total counts before model fitting.
keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep, ]

# 3. Differential-expression analysis.
dds <- DESeq(dds, quiet = TRUE)
res <- results(
  dds,
  contrast = c("condition", "Treatment", "Control"),
  alpha = 0.05
)

results_table <- as.data.frame(res)
results_table$gene_id <- rownames(results_table)
results_table <- results_table[
  order(results_table$padj, na.last = TRUE),
  c("gene_id", "baseMean", "log2FoldChange", "lfcSE",
    "stat", "pvalue", "padj")
]

significant_table <- subset(
  results_table,
  !is.na(padj) & padj < 0.05
)

write.csv(
  results_table,
  file.path(output_dir, "deseq2_all_gene_results.csv"),
  row.names = FALSE
)
write.csv(
  significant_table,
  file.path(output_dir, "deseq2_significant_genes_FDR0.05.csv"),
  row.names = FALSE
)

# 4. Variance-stabilising transformation and PCA.
vsd <- vst(dds, blind = FALSE)
pca_data <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
percent_variance <- round(100 * attr(pca_data, "percentVar"))

pca_plot <- ggplot(
  pca_data,
  aes(x = PC1, y = PC2, shape = condition)
) +
  geom_point(size = 3.5) +
  labs(
    title = "PCA of simulated RNA-seq samples",
    subtitle = "Variance-stabilised counts; synthetic teaching data",
    x = paste0("PC1: ", percent_variance[1], "% variance"),
    y = paste0("PC2: ", percent_variance[2], "% variance")
  ) +
  theme_minimal(base_size = 12)

ggsave(
  file.path(output_dir, "pca_vst.png"),
  pca_plot, width = 7, height = 5, dpi = 300
)

# 5. MA plot.
png(
  file.path(output_dir, "ma_plot.png"),
  width = 1800, height = 1400, res = 250
)
plotMA(res, ylim = c(-4, 4), main = "DESeq2 MA plot: simulated data")
dev.off()

# 6. Volcano plot.
volcano_data <- results_table
volcano_data$minus_log10_padj <- -log10(
  pmax(volcano_data$padj, .Machine$double.xmin),
  na.rm = FALSE
)
volcano_data$significance <- ifelse(
  !is.na(volcano_data$padj) & volcano_data$padj < 0.05,
  "FDR < 0.05",
  "Not significant"
)

volcano_plot <- ggplot(
  volcano_data,
  aes(x = log2FoldChange, y = minus_log10_padj, shape = significance)
) +
  geom_point(alpha = 0.7, na.rm = TRUE) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  labs(
    title = "Volcano plot of simulated RNA-seq results",
    subtitle = "Adjusted p-value threshold: 0.05",
    x = "Log2 fold change (Treatment vs Control)",
    y = "-Log10 adjusted p-value",
    shape = "Result"
  ) +
  theme_minimal(base_size = 12)

ggsave(
  file.path(output_dir, "volcano_plot.png"),
  volcano_plot, width = 7, height = 5, dpi = 300
)

# 7. Save a concise, transparent analysis summary.
summary_lines <- c(
  "PROJECT 11: RNA-seq DESeq2 educational demonstration",
  "DATA STATUS: SIMULATED; NOT PATIENT OR EXPERIMENTAL DATA",
  paste("Genes initially simulated:", n_genes),
  paste("Genes retained after low-count filter:", nrow(dds)),
  paste("Samples:", ncol(dds)),
  paste("Control replicates:", sum(sample_metadata$condition == "Control")),
  paste("Treatment replicates:", sum(sample_metadata$condition == "Treatment")),
  paste("Genes with adjusted p-value < 0.05:", nrow(significant_table)),
  "",
  "Interpretation: results illustrate a count-based workflow only.",
  "They are not biological findings and must not be generalised to a real condition."
)
writeLines(summary_lines, file.path(output_dir, "analysis_summary.txt"))
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))

message("Analysis complete. Synthetic teaching outputs saved in: ", output_dir)
