# ==============================================================================
# Rat Host Differential Gene Expression Analysis Using Pairwise DESeq2 Models
# ==============================================================================
#
# This script performs host-gene differential expression analysis across
# experimental conditions using DESeq2.
#
# INPUTS:
#   1. Sample1.tsv
#      - Contains sample count-file paths, sample identifiers, and condition
#        assignments.
#
#   2. Per-sample raw gene-count files
#      - Gene-level counts are combined across samples using genes shared
#        across all input count tables.
#
# ANALYSIS WORKFLOW:
#   1. Loads sample metadata and raw gene-count tables.
#   2. Harmonizes sample order between the count matrix and metadata.
#   3. Automatically generates all pairwise comparisons among experimental
#      conditions.
#   4. DESeq2 negative-binomial model for each pairwise
#      comparison using Wald tests.
#   5. Estimates DESeq2 size factors using the "poscounts" method to accommodate
#      genes containing zero counts across some samples.
#   6. Uses a parametric dispersion fit for each pairwise DESeq2 model.
#   7. Calculates Benjamini-Hochberg adjusted P values, with significance
#      defined as adjusted P < 0.10.
#   8. Performs log2 fold-change shrinkage using apeglm when available;
#      otherwise, DESeq2 normal shrinkage is used.
#   9. Annotates rat Ensembl gene identifiers with gene symbols and gene names
#      using org.Rn.eg.db.
#  10. Exports complete and significant differential-expression tables for
#      every pairwise comparison.
#  11. Generates PCA and volcano plots for individual pairwise comparisons.
#  12. Creates a full-dataset normalized count matrix for QC and merged output
#      tables without performing an additional full-dataset Wald or LRT test.
#  13. Generates full-dataset PCA and sample-distance heatmaps.
#  14. Records R session information for reproducibility.
#
# IMPORTANT:
#   Each pairwise comparison is fitted independently using only samples from
#   the two conditions being compared. The full dataset is used separately
#   for normalization, visualization, and merged output generation and is not
#   subjected to an additional Wald or likelihood-ratio test.
#
# SIGNIFICANCE THRESHOLD:
#   Benjamini-Hochberg adjusted P value < 0.10.
#
# ==============================================================================
# File: de_contrast_pipeline_rat_shrink.R
# Wald-only (pairwise), NB parametric. Full dataset: size factors only (no Wald/LRT).

suppressPackageStartupMessages({
  library(DESeq2)
  library(dplyr)
  library(ggplot2)
  library(ggrepel)
  library(AnnotationDbi)
  library(org.Rn.eg.db)  # <- RAT annotation package
  library(pheatmap)
})

# ====== Config ======
output_dir <- paste0("DESeq2_Rat_Analysis_All_BP06_Removed", format(Sys.Date(), "%Y%m%d"))  # <- renamed for clarity
if (!dir.exists(output_dir)) dir.create(output_dir)
output_file <- function(filename) file.path(output_dir, filename)

AUTO_COMPARISONS     <- TRUE
MIN_REPS_PER_GROUP   <- 2
EXCLUDE_LEVEL_REGEX  <- NULL

# ====== Load metadata ======
cat("Loading sample metadata...\n")
coldata <- read.delim("Sample1.tsv", header = TRUE, stringsAsFactors = FALSE, sep = "\t")
stopifnot(all(c("files","names","condition") %in% colnames(coldata)))
cond_order <- unique(coldata$condition)
coldata$condition <- factor(coldata$condition, levels = cond_order)
cat("Groups in the data (TSV order):\n"); print(table(coldata$condition))

# ====== Read counts ======
cat("Reading count files...\n")
counts_list <- list()
for (i in seq_len(nrow(coldata))) {
  sample_path <- coldata$files[i]
  sample_name <- as.character(coldata$names[i])
  if (!file.exists(sample_path)) { warning("File does not exist: ", sample_path); next }
  df <- read.delim(sample_path, header = TRUE, row.names = 1)
  df <- df[!grepl("^__", rownames(df)), , drop = FALSE]
  if (nrow(df) > 0) { colnames(df) <- sample_name; counts_list[[sample_name]] <- df }
}
if (length(counts_list) < 2) stop("No valid count files found.")

# Intersect genes across samples
common_genes <- Reduce(intersect, lapply(counts_list, rownames))
if (length(common_genes) == 0) stop("No overlapping genes across samples.")
counts <- do.call(cbind, lapply(counts_list, `[`, common_genes, , drop = FALSE))
counts <- as.matrix(counts); mode(counts) <- "numeric"

# Sync coldata order to counts
coldata <- coldata[match(colnames(counts), coldata$names), , drop = FALSE]
stopifnot(all(colnames(counts) == coldata$names))
coldata$condition <- droplevels(coldata$condition)

# ====== Underpowered groups warning (warn only) ======
tab <- as.data.frame(table(coldata$condition), stringsAsFactors = FALSE)
colnames(tab) <- c("condition", "n_samples")
cat("\nSample counts by condition:\n"); print(tab, row.names = FALSE)
underpowered <- tab[tab$n_samples < MIN_REPS_PER_GROUP, , drop = FALSE]
if (nrow(underpowered) > 0) {
  warning("Underpowered groups detected (< ", MIN_REPS_PER_GROUP, " samples): see underpowered_groups.tsv")
  write.table(underpowered, file = output_file("underpowered_groups.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
}

# ====== Annotation helper (choose ONE symbol/name per ENSEMBL) ======
add_gene_symbols <- function(gene_ids) {
  # Why: Rat Ensembl gene IDs often carry version suffix; remove for stable mapping.
  clean_ids <- sub("\\.\\d+$", "", gene_ids)
  ann <- AnnotationDbi::select(
    org.Rn.eg.db,                        # <- RAT org package
    keys    = unique(clean_ids),
    columns = c("SYMBOL","GENENAME"),
    keytype = "ENSEMBL"                  # expects Ensembl gene IDs like ENSRNOG...
  )
  ann <- ann %>%
    group_by(ENSEMBL) %>%
    summarize(
      Gene_Symbol = dplyr::first(sort(unique(na.omit(SYMBOL)))),
      Gene_Name   = dplyr::first(sort(unique(na.omit(GENENAME)))),
      .groups = "drop"
    )
  res <- data.frame(Gene_ID = gene_ids, Clean_ID = clean_ids, stringsAsFactors = FALSE)
  res <- merge(res, ann, by.x = "Clean_ID", by.y = "ENSEMBL", all.x = TRUE)
  idx_na <- is.na(res$Gene_Symbol) | res$Gene_Symbol == ""
  res$Gene_Symbol[idx_na] <- res$Clean_ID[idx_na]
  res$Gene_Name[is.na(res$Gene_Name) | res$Gene_Name == ""] <- "Unknown"
  res[, c("Gene_ID","Gene_Symbol","Gene_Name")]
}

# ====== Helpers ======
have_apeglm <- requireNamespace("apeglm", quietly = TRUE)
shrink_type <- if (have_apeglm) "apeglm" else "normal"
if (!have_apeglm) message("Package 'apeglm' not found; using lfcShrink(type='normal').")

find_coef_name <- function(dds, cond, lvl1, lvl2) {
  rn <- resultsNames(dds)
  pat <- paste0("^", make.names(cond), "_", make.names(lvl1), "_vs_", make.names(lvl2), "$")
  hit <- grep(pat, rn, value = TRUE)
  if (length(hit) == 1) hit else NA_character_
}

log_nonconvergence <- function(dds, comparison_name) {
  try({
    bc <- mcols(dds)$betaConv
    if (!is.null(bc)) {
      nonconv <- which(!bc)
      message("Non-converged betas (", comparison_name, "): ", length(nonconv))
      if (length(nonconv)) {
        write.csv(data.frame(Gene_ID = rownames(dds)[nonconv]),
                  output_file(paste0("nonconverged_", comparison_name, ".csv")),
                  row.names = FALSE)
      }
    } else {
      message("betaConv not available for ", comparison_name)
    }
    dc <- mcols(dds)$dispConv
    if (!is.null(dc)) {
      message("Non-converged dispersions (", comparison_name, "): ", sum(!dc))
    }
  }, silent = TRUE)
}

safe_label <- function(x) gsub("[^A-Za-z0-9._-]+", "_", x)
level_ok <- function(x) {
  if (is.null(EXCLUDE_LEVEL_REGEX) || is.na(EXCLUDE_LEVEL_REGEX) || EXCLUDE_LEVEL_REGEX == "") return(TRUE)
  !grepl(EXCLUDE_LEVEL_REGEX, x, perl = TRUE)
}

make_comparisons_from_coldata <- function(coldata, min_reps = MIN_REPS_PER_GROUP) {
  lv <- levels(coldata$condition)
  lv <- lv[vapply(lv, level_ok, logical(1))]
  if (length(lv) < 2) return(list())
  first_ref <- lv[1]
  idx <- setNames(seq_along(lv), lv)
  pairs <- combn(lv, 2, simplify = FALSE)
  out <- list()
  for (p in pairs) {
    a <- p[1]; b <- p[2]
    if (a == first_ref || b == first_ref) {
      ref <- first_ref; trt <- if (a == first_ref) b else a
    } else {
      ref <- if (idx[a] < idx[b]) a else b
      trt <- if (identical(ref, a)) b else a
    }
    out[[length(out) + 1]] <- c(trt, ref, paste0(safe_label(trt), "_vs_", safe_label(ref)))
  }
  out
}

# ====== Autodetect comparisons ======
if (AUTO_COMPARISONS) {
  comparisons <- make_comparisons_from_coldata(coldata)
  if (length(comparisons) == 0) stop("No valid comparisons derived from 'condition'.")
  cat("\nAuto-detected comparisons (ref by TSV order):\n")
  for (cmp in comparisons) cat("  - ", cmp[3], " (", cmp[1], " vs ", cmp[2], ")\n", sep = "")
} else {
  comparisons <- list(c("GroupB","GroupA","GroupB_vs_GroupA"))
}

# ====== One comparison runner (warn, never skip) ======
run_comparison <- function(condition1, condition2, comparison_name) {
  cat("\n=== Running comparison:", comparison_name, "===\n")
  
  keep <- coldata$condition %in% c(condition1, condition2)
  subset_coldata <- droplevels(coldata[keep, , drop = FALSE])
  subset_counts  <- counts[, keep, drop = FALSE]
  
  n1 <- sum(subset_coldata$condition == condition1)
  n2 <- sum(subset_coldata$condition == condition2)
  if (n1 < MIN_REPS_PER_GROUP || n2 < MIN_REPS_PER_GROUP) {
    warning("Comparison '", comparison_name, "': group below MIN_REPS_PER_GROUP (", MIN_REPS_PER_GROUP, "). Proceeding anyway.")
  }
  
  genes_with_counts <- rownames(subset_counts)[rowSums(subset_counts) > 0]
  subset_counts <- subset_counts[genes_with_counts, , drop = FALSE]
  subset_coldata$condition <- factor(subset_coldata$condition, levels = c(condition2, condition1))
  
  dds <- DESeqDataSetFromMatrix(countData = subset_counts, colData = subset_coldata, design = ~ condition)
  
  fit_ok <- TRUE
  dds <- tryCatch(
    DESeq(dds, sfType = "poscounts", fitType = "parametric", test = "Wald", minReplicatesForReplace = Inf),
    error = function(e) {
      warning("DESeq fit failed for '", comparison_name, "': ", conditionMessage(e))
      fit_ok <<- FALSE
      return(dds)
    }
  )
  if (!fit_ok) {
    writeLines(
      c("status: FAILED",
        "reason: DESeq fit failed (likely insufficient replication)",
        paste0("comparison: ", comparison_name)),
      con = output_file(paste0("FAILED_", comparison_name, ".txt"))
    )
    return(list(
      comparison = comparison_name,
      complete_results = data.frame(),
      significant_results = data.frame(),
      total_genes = 0L,
      significant_genes = 0L
    ))
  }
  
  log_nonconvergence(dds, comparison_name)
  
  res_all <- tryCatch(
    results(dds, contrast = c("condition", condition1, condition2), alpha = 0.1),
    error = function(e) {
      warning("results() failed for '", comparison_name, "': ", conditionMessage(e))
      return(NULL)
    }
  )
  if (is.null(res_all)) {
    writeLines("status: FAILED at results()", output_file(paste0("FAILED_", comparison_name, ".txt")))
    return(list(comparison = comparison_name,
                complete_results = data.frame(),
                significant_results = data.frame(),
                total_genes = 0L,
                significant_genes = 0L))
  }
  
  res_shr <- tryCatch({
    if (shrink_type == "apeglm") {
      coef_name <- find_coef_name(dds, "condition", condition1, condition2)
      if (!is.na(coef_name)) {
        lfcShrink(dds, coef = coef_name, type = "apeglm")
      } else {
        warning("Could not match coef for apeglm; using normal shrinkage.")
        lfcShrink(dds, contrast = c("condition", condition1, condition2), type = "normal")
      }
    } else {
      lfcShrink(dds, contrast = c("condition", condition1, condition2), type = "normal")
    }
  }, error = function(e) {
    warning("lfcShrink failed for '", comparison_name, "': ", conditionMessage(e), " (using MLE LFC)")
    res_all
  })
  
  normalized_counts <- counts(dds, normalized = TRUE)
  gene_annotation <- add_gene_symbols(rownames(res_all))
  
  mean_cond1 <- rowMeans(normalized_counts[, subset_coldata$condition == condition1, drop = FALSE])
  mean_cond2 <- rowMeans(normalized_counts[, subset_coldata$condition == condition2, drop = FALSE])
  
  complete_results <- data.frame(
    Gene_ID     = rownames(res_all),
    Gene_Symbol = gene_annotation$Gene_Symbol[match(rownames(res_all), gene_annotation$Gene_ID)],
    Gene_Name   = gene_annotation$Gene_Name[match(rownames(res_all), gene_annotation$Gene_ID)],
    baseMean    = res_all$baseMean,
    log2FC_MLE  = res_all$log2FoldChange,
    lfcSE_MLE   = res_all$lfcSE,
    stat        = res_all$stat,
    pvalue      = res_all$pvalue,
    padj        = res_all$padj,
    log2FC_shr  = res_shr$log2FoldChange,
    lfcSE_shr   = res_shr$lfcSE,
    Mean_cond1  = mean_cond1,
    Mean_cond2  = mean_cond2,
    normalized_counts,
    check.names = FALSE
  )
  colnames(complete_results)[colnames(complete_results) == "Mean_cond1"] <- paste0("Mean_", condition1)
  colnames(complete_results)[colnames(complete_results) == "Mean_cond2"] <- paste0("Mean_", condition2)
  
  significant_results <- complete_results[!is.na(complete_results$padj) & complete_results$padj < 0.1, , drop = FALSE]
  significant_results <- significant_results[order(significant_results$padj), , drop = FALSE]
  
  write.csv(complete_results,     output_file(paste0(comparison_name, "_all_genes_with_counts.csv")), row.names = FALSE)
  write.csv(significant_results,  output_file(paste0(comparison_name, "_significant_padj_0.1.csv")),  row.names = FALSE)
  
  # ====== PCA (guarded) ======
  try({
    vsd <- vst(dds, blind = FALSE)
    pca_data <- plotPCA(vsd, intgroup = c("condition"), returnData = TRUE)
    percentVar <- round(100 * attr(pca_data, "percentVar"))
    pca_plot <- ggplot(pca_data, aes(PC1, PC2, color = condition, label = name)) +
      ggtitle(paste("PCA Plot -", comparison_name)) +
      geom_point(size = 3) +
      geom_text_repel(max.overlaps = Inf, size = 3) +
      xlab(paste0("PC1: ", percentVar[1], "% Variance")) +
      ylab(paste0("PC2: ", percentVar[2], "% Variance")) +
      coord_fixed() +
      theme_bw(base_size = 12)
    ggsave(output_file(paste0("pca_plot_", comparison_name, ".png")),
           pca_plot, dpi = 600, width = 8, height = 6, units = "in")
  }, silent = TRUE)
  
  # ====== Volcano (no grid, y capped 20, red/blue) ======
  try({
    volcano_data <- complete_results
    volcano_data$log10_padj_raw <- -log10(volcano_data$padj)
    volcano_data$log10_padj <- pmin(volcano_data$log10_padj_raw, 20)
    volcano_data$status <- "Not significant"
    volcano_data$status[!is.na(volcano_data$padj) & volcano_data$padj < 0.1 & volcano_data$log2FC_shr > 0] <- "Upregulated"
    volcano_data$status[!is.na(volcano_data$padj) & volcano_data$padj < 0.1 & volcano_data$log2FC_shr < 0] <- "Downregulated"
    volcano_data <- volcano_data[is.finite(volcano_data$log2FC_shr) & !is.na(volcano_data$padj), , drop = FALSE]
    top_genes <- head(volcano_data[order(volcano_data$padj), ], 10)
    
    volcano_plot <- ggplot(volcano_data, aes(x = log2FC_shr, y = log10_padj, color = status)) +
      geom_point(alpha = 0.6) +
      geom_text_repel(data = top_genes, aes(label = Gene_Symbol), size = 3, max.overlaps = 20) +
      scale_color_manual(values = c("Downregulated" = "blue", "Upregulated" = "red", "Not significant" = "gray")) +
      labs(title = paste("Volcano Plot -", comparison_name),
           x = "Log2 Fold Change (shrunk)",
           y = "-Log10 Adjusted P-value (capped at 20)") +
      theme_classic(base_size = 12) +
      geom_hline(yintercept = -log10(0.1), linetype = "dashed") +
      geom_vline(xintercept = 0, linetype = "dashed") +
      coord_cartesian(ylim = c(0, 20))
    ggsave(output_file(paste0("volcano_plot_", comparison_name, ".png")),
           volcano_plot, dpi = 600, width = 10, height = 8, units = "in")
  }, silent = TRUE)
  
  list(
    comparison = comparison_name,
    complete_results = complete_results,
    significant_results = significant_results,
    total_genes = nrow(complete_results),
    significant_genes = nrow(significant_results)
  )
}

# ====== Run comparisons ======
results_summary <- list()
all_comparison_data <- list()
for (cmp in comparisons) {
  summary <- run_comparison(cmp[1], cmp[2], cmp[3])
  results_summary[[cmp[3]]] <- summary
  all_comparison_data[[cmp[3]]] <- summary$complete_results
}

# ====== Full dataset normalization & merged outputs (NO Wald/LRT) ======
cat("\n=== Creating merged results file (only significant genes) ===\n")
dds_full <- DESeqDataSetFromMatrix(countData = counts, colData = coldata, design = ~ condition)

dds_full <- estimateSizeFactors(dds_full, type = "poscounts")
normalized_counts_full <- counts(dds_full, normalized = TRUE)

nonzero_genes <- rowSums(normalized_counts_full) > 0
normalized_counts_full <- normalized_counts_full[nonzero_genes, , drop = FALSE]

gene_annotation_full <- add_gene_symbols(rownames(normalized_counts_full))
normalized_counts_full_with_symbols <- data.frame(
  Gene_ID     = rownames(normalized_counts_full),
  Gene_Symbol = gene_annotation_full$Gene_Symbol[match(rownames(normalized_counts_full), gene_annotation_full$Gene_ID)],
  Gene_Name   = gene_annotation_full$Gene_Name[match(rownames(normalized_counts_full), gene_annotation_full$Gene_ID)],
  normalized_counts_full,
  row.names = NULL,
  check.names = FALSE
)

merged_results <- normalized_counts_full_with_symbols

merge_comparison_results <- function(merged_df, comp_name, condition1, condition2) {
  if (comp_name %in% names(all_comparison_data)) {
    comp_data <- all_comparison_data[[comp_name]]
    if (is.data.frame(comp_data) && nrow(comp_data)) {
      stat_cols <- c("baseMean","log2FC_MLE","lfcSE_MLE","log2FC_shr","lfcSE_shr","stat","pvalue","padj",
                     paste0("Mean_", condition1), paste0("Mean_", condition2))
      keep_cols <- intersect(c("Gene_ID", stat_cols), colnames(comp_data))
      comp_stats <- comp_data[, keep_cols, drop = FALSE]
      new_names <- paste0(colnames(comp_stats)[-1], "_", comp_name)
      colnames(comp_stats)[-1] <- new_names
      merged_df <- merge(merged_df, comp_stats, by = "Gene_ID", all.x = TRUE)
    }
  }
  merged_df
}
for (cmp in comparisons) merged_results <- merge_comparison_results(merged_results, cmp[3], cmp[1], cmp[2])

for (cmp in comparisons) {
  comp_name <- cmp[3]
  padj_col <- paste0("padj_", comp_name)
  sig_col  <- paste0("significant_", comp_name)
  if (padj_col %in% colnames(merged_results)) {
    merged_results[[sig_col]] <- ifelse(!is.na(merged_results[[padj_col]]) & merged_results[[padj_col]] < 0.1, "YES", "NO")
  }
}

cat("Filtering for genes significant in at least one comparison...\n")
significant_cols <- grep("^significant_", colnames(merged_results), value = TRUE)
if (length(significant_cols) > 0) {
  is_significant <- apply(merged_results[, significant_cols, drop = FALSE], 1, function(x) any(x == "YES", na.rm = TRUE))
  merged_results_significant <- merged_results[is_significant, , drop = FALSE]
} else {
  merged_results_significant <- merged_results
}
cat("Genes in merged file:", nrow(merged_results_significant), "/", nrow(merged_results), "\n")

gene_info_cols <- c("Gene_ID","Gene_Symbol","Gene_Name")
sig_flag_cols  <- grep("^significant_", colnames(merged_results_significant), value = TRUE)
other_cols     <- setdiff(colnames(merged_results_significant), c(gene_info_cols, sig_flag_cols))
merged_results_significant <- merged_results_significant[, c(gene_info_cols, sig_flag_cols, other_cols)]

write.csv(merged_results_significant, output_file("Merged_Significant_Genes_With_Normalized_Counts.csv"), row.names = FALSE)
write.csv(merged_results,               output_file("All_Genes_With_Normalized_Counts.csv"),           row.names = FALSE)

# ====== Full-dataset QC ======
cat("\n=== Running full dataset analysis ===\n")
vsd_full <- vst(dds_full, blind = TRUE)
pca_data_full <- plotPCA(vsd_full, intgroup = c("condition"), returnData = TRUE)
percentVar_full <- round(100 * attr(pca_data_full, "percentVar"))
pca_plot_full <- ggplot(pca_data_full, aes(PC1, PC2, color = condition, label = name)) +
  ggtitle("PCA Plot - Full Dataset") +
  geom_point(size = 3) +
  geom_text_repel(max.overlaps = Inf, size = 3) +
  xlab(paste0("PC1: ", percentVar_full[1], "% Variance")) +
  ylab(paste0("PC2: ", percentVar_full[2], "% Variance")) +
  coord_fixed() +
  theme_bw(base_size = 12)
ggsave(output_file("pca_plot_full_dataset.png"), pca_plot_full, dpi = 600, width = 10, height = 8, units = "in")

sampleDists <- dist(t(assay(vsd_full)))
sampleDistMatrix <- as.matrix(sampleDists)
rownames(sampleDistMatrix) <- paste(colnames(vsd_full), vsd_full$condition, sep = " - ")
colnames(sampleDistMatrix) <- NULL
png(filename = output_file("sample_distances_heatmap.png"), width = 8, height = 6, units = "in", res = 600)
pheatmap(sampleDistMatrix,
         clustering_distance_rows = sampleDists,
         clustering_distance_cols = sampleDists,
         main = "Sample-to-sample distances",
         fontsize = 8)
dev.off()

# ====== Session info ======
writeLines(capture.output(sessionInfo()), output_file("session_info.txt"))

cat("\n=== ANALYSIS COMPLETE ===\n")
cat("Outputs in:", output_dir, "\n")

