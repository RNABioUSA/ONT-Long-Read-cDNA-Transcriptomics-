# ==============================================================================
# IAV Segment-Level Differential Abundance Analysis Using DESeq2
# ==============================================================================
#
# This script performs comparative analysis of influenza A virus (IAV)
# genome-segment abundance across experimental conditions using DESeq2.
#
# INPUTS:
#   1. combined_iav_brief_summary.tsv
#      - Contains mapped-read counts for each of the eight IAV genome segments.
#      - Contains the total number of primary alignments across the complete
#        host–viral BAM file for each sample.
#      - Contains the total number of primary IAV alignments for QC purposes.
#
#   2. Sample.tsv
#      - Contains sample identifiers and experimental condition assignments.
#
# ANALYSIS WORKFLOW:
#   1. Harmonizes sample identifiers between the viral count summary and
#      sample metadata.
#   2. Constructs a raw count matrix containing the eight IAV genome segments
#      (PB2, PB1, PA, HA, NP, NA, M, and NS) across all samples.
#   3. Creates a DESeq2 dataset using condition as the experimental design.
#   4. Uses custom DESeq2 size factors derived from the total number of primary
#      alignments across the complete host–viral BAM file rather than estimating
#      size factors from the eight viral segments alone.
#   5. Geometrically centers the custom size factors before assigning them to
#      the DESeq2 object.
#   6. Fits a single negative-binomial DESeq2 model across all experimental
#      conditions.
#   7. Extracts all pairwise condition contrasts using Wald tests.
#   8. Disables independent filtering and Cook's-distance filtering during
#      result extraction so that all eight predefined viral segments remain
#      represented in the output.
#   9. Optionally performs a likelihood-ratio test (LRT) to assess the global
#      effect of condition when more than two conditions are present.
#  10. Exports raw counts, normalized counts, QC metrics, pairwise comparison
#      results, significant-segment tables, and a combined analysis summary.
#
# INTERPRETATION:
#   Because the analysis contains only eight predefined viral genome segments
#   and some samples may contain sparse viral counts, results are interpreted
#   as differential viral segment abundance rather than transcriptome-scale
#   differential gene expression.
#
# SIGNIFICANCE THRESHOLD:
#   Benjamini-Hochberg adjusted P value (FDR) < 0.10.
#
# ==============================================================================
#file: viral_multigroup_pairwise_deseq2.R

suppressPackageStartupMessages({
  library(DESeq2)
  library(readr)
  library(dplyr)
  library(stringr)
  library(tibble)
})

# =========================
# User settings
# =========================

summary_file <- "combined_iav_brief_summary.tsv"
sample_file  <- "Sample.tsv"
output_root  <- paste0("IAV_DESeq2_multigroup_", format(Sys.Date(), "%Y%m%d"))

design_formula <- ~ condition
alpha_cutoff <- 0.1

# =========================
# Helper functions
# =========================

# This block standardizes BP IDs from values like:
# - sample:  BP01_Rat_IAV -> BP01
# - barcode: barcode01 -> BP01
to_bp_from_sample <- function(x) {
  bp <- str_extract(x, "^BP\\d+")
  ifelse(is.na(bp), NA_character_, bp)
}

to_bp_from_barcode <- function(x) {
  num <- str_match(x, "^barcode(\\d+)$")[, 2]
  ifelse(
    is.na(num),
    NA_character_,
    paste0("BP", str_pad(as.integer(num), width = 2, side = "left", pad = "0"))
  )
}

# This block computes a geometric-center scaling so custom size factors
# are centered around 1, which is convenient for DESeq2.
geo_center <- function(x) {
  exp(mean(log(x)))
}

# This block makes safe folder/file names.
safe_name <- function(x) {
  gsub("[^A-Za-z0-9._-]+", "_", x)
}

# This block creates output file paths.
output_file <- function(...) {
  file.path(output_root, ...)
}

comparison_dir <- function(comparison_name) {
  dir_path <- output_file(comparison_name)
  if (!dir.exists(dir_path)) {
    dir.create(dir_path, recursive = TRUE)
  }
  dir_path
}

comparison_file <- function(comparison_name, filename) {
  file.path(comparison_dir(comparison_name), filename)
}

# =========================
# Read sample metadata
# =========================

# This block reads your Sample.tsv and keeps only the columns needed for DESeq2:
# - BP ID
# - condition
sample_meta <- read_tsv(sample_file, show_col_types = FALSE) %>%
  transmute(
    bp_id = str_trim(names),
    condition = str_trim(condition)
  ) %>%
  distinct()

if (!all(c("bp_id", "condition") %in% colnames(sample_meta))) {
  stop("Sample.tsv must contain names and condition columns.")
}

if (any(sample_meta$bp_id == "") || any(sample_meta$condition == "")) {
  stop("Sample.tsv contains empty names or condition values.")
}

if (anyDuplicated(sample_meta$bp_id) > 0) {
  dup <- unique(sample_meta$bp_id[duplicated(sample_meta$bp_id)])
  stop("Duplicate BP sample IDs in Sample.tsv: ", paste(dup, collapse = ", "))
}

# =========================
# Read combined viral summary
# =========================

# This block reads the combined viral summary TSV and checks for the columns
# needed to build the count matrix and custom size factors.
summary_tbl <- read_tsv(summary_file, show_col_types = FALSE)

segment_cols <- c(
  "NC_002016.1_mapped_reads",
  "NC_002017.1_mapped_reads",
  "NC_002018.1_mapped_reads",
  "NC_002019.1_mapped_reads",
  "NC_002020.1_mapped_reads",
  "NC_002021.1_mapped_reads",
  "NC_002022.1_mapped_reads",
  "NC_002023.1_mapped_reads"
)

required_summary_cols <- c(
  "sample",
  "barcode",
  "primary_only_iav_alignments",
  "total_primary_all_alignments",
  segment_cols
)

missing_cols <- setdiff(required_summary_cols, colnames(summary_tbl))
if (length(missing_cols) > 0) {
  stop("Missing required columns in combined summary: ", paste(missing_cols, collapse = ", "))
}

# This block harmonizes sample names so summary rows can be matched to Sample.tsv.
summary_tbl <- summary_tbl %>%
  mutate(
    bp_from_sample = to_bp_from_sample(sample),
    bp_from_barcode = to_bp_from_barcode(barcode),
    bp_id = coalesce(bp_from_sample, bp_from_barcode)
  )

if (any(is.na(summary_tbl$bp_id))) {
  stop("Could not derive BP IDs from the summary file.")
}

if (anyDuplicated(summary_tbl$bp_id) > 0) {
  dup <- unique(summary_tbl$bp_id[duplicated(summary_tbl$bp_id)])
  stop("Duplicate BP sample IDs in combined summary: ", paste(dup, collapse = ", "))
}

# =========================
# Merge counts with metadata
# =========================

# This block merges the combined viral counts with the condition labels.
merged_tbl <- summary_tbl %>%
  inner_join(sample_meta, by = "bp_id")

if (nrow(merged_tbl) == 0) {
  stop("No samples matched between combined summary and Sample.tsv.")
}

if (nrow(merged_tbl) != nrow(sample_meta)) {
  warning("Some Sample.tsv rows did not match the combined summary.")
}

# =========================
# Build count matrix
# =========================

# This block creates the DESeq2 raw count matrix:
# - rows = viral segments
# - columns = samples
count_mat <- merged_tbl %>%
  select(bp_id, all_of(segment_cols)) %>%
  column_to_rownames("bp_id") %>%
  as.matrix()

mode(count_mat) <- "integer"
count_mat <- t(count_mat)

# This block renames the segment rows to cleaner segment IDs.
rownames(count_mat) <- c(
  "PB2",
  "PB1",
  "PA",
  "HA",
  "NP",
  "NA",
  "M",
  "NS"
)

# =========================
# Build DESeq2 colData
# =========================

# This block creates sample metadata for DESeq2, including the whole-library
# denominator used for custom size factors.
coldata <- merged_tbl %>%
  select(
    bp_id,
    sample,
    barcode,
    condition,
    total_primary_all_alignments,
    primary_only_iav_alignments
  ) %>%
  distinct() %>%
  as.data.frame()

rownames(coldata) <- coldata$bp_id
coldata <- coldata[colnames(count_mat), , drop = FALSE]
coldata$condition <- factor(coldata$condition, levels = unique(coldata$condition))

if (any(is.na(coldata$total_primary_all_alignments)) || any(coldata$total_primary_all_alignments <= 0)) {
  stop("total_primary_all_alignments must be present and > 0 for every sample.")
}

# =========================
# Create DESeq2 object
# =========================

# This block creates the DESeq2 dataset from the raw viral counts.
# No pre-filtering is done because you explicitly want to keep all 8 segments.
dds <- DESeqDataSetFromMatrix(
  countData = count_mat,
  colData = coldata,
  design = design_formula
)

# =========================
# Supply custom size factors
# =========================

# This block uses total primary alignments across the full BAM as the
# normalization basis instead of DESeq2 estimating size factors from only 8 segments.
custom_sf <- coldata$total_primary_all_alignments / geo_center(coldata$total_primary_all_alignments)
sizeFactors(dds) <- custom_sf

# =========================
# Fit one DESeq2 model
# =========================

# This block fits one model across all conditions.
# With only 8 segments, local fit is sometimes more stable if parametric fails.
dds <- tryCatch(
  DESeq(dds, fitType = "parametric"),
  error = function(e) {
    message("Parametric fit failed; retrying with fitType='local'")
    DESeq(dds, fitType = "local")
  }
)

# =========================
# Save core QC tables
# =========================

# This block writes out the exact inputs used in the model for record keeping.
if (!dir.exists(output_root)) {
  dir.create(output_root, recursive = TRUE)
}

write_tsv(
  as_tibble(coldata, rownames = "bp_id_check"),
  output_file("metadata_used.tsv")
)

write_tsv(
  count_mat %>%
    as.data.frame() %>%
    rownames_to_column("segment"),
  output_file("viral_raw_counts_used.tsv")
)

write_tsv(
  counts(dds, normalized = TRUE) %>%
    as.data.frame() %>%
    rownames_to_column("segment"),
  output_file("viral_normalized_counts.tsv")
)

write_tsv(
  merged_tbl %>%
    transmute(
      bp_id,
      sample,
      barcode,
      condition,
      total_primary_all_alignments,
      primary_only_iav_alignments,
      viral_fraction = primary_only_iav_alignments / total_primary_all_alignments
    ),
  output_file("viral_load_qc.tsv")
)

# =========================
# Build all pairwise contrasts
# =========================

# This block generates every pairwise comparison among all detected conditions.
conditions <- levels(droplevels(coldata$condition))

if (length(conditions) < 2) {
  stop("At least two conditions are required.")
}

pair_matrix <- combn(conditions, 2, simplify = FALSE)

comparison_index <- tibble(
  condition1 = vapply(pair_matrix, `[`, character(1), 1),
  condition2 = vapply(pair_matrix, `[`, character(1), 2),
  comparison_name = vapply(
    pair_matrix,
    function(x) paste0(safe_name(x[1]), "_vs_", safe_name(x[2])),
    character(1)
  )
)

write_tsv(comparison_index, output_file("comparison_index.tsv"))

# =========================
# Run all pairwise results
# =========================

# This block extracts DESeq2 results for every pairwise comparison from the same fit.
# independentFiltering=FALSE keeps all 8 segments in the results.
# cooksCutoff=FALSE avoids outlier-based dropping, which is safer with such a tiny feature set.
all_results <- list()

for (i in seq_len(nrow(comparison_index))) {
  cond1 <- comparison_index$condition1[i]
  cond2 <- comparison_index$condition2[i]
  comp_name <- comparison_index$comparison_name[i]
  
  res <- results(
    dds,
    contrast = c("condition", cond1, cond2),
    alpha = alpha_cutoff,
    independentFiltering = FALSE,
    cooksCutoff = FALSE
  ) %>%
    as.data.frame() %>%
    rownames_to_column("segment") %>%
    as_tibble() %>%
    mutate(
      comparison = comp_name,
      condition1 = cond1,
      condition2 = cond2
    )
  
  norm_counts <- counts(dds, normalized = TRUE)
  mean_cond1 <- rowMeans(norm_counts[, coldata$condition == cond1, drop = FALSE])
  mean_cond2 <- rowMeans(norm_counts[, coldata$condition == cond2, drop = FALSE])
  
  res <- res %>%
    mutate(
      mean_norm_condition1 = mean_cond1[match(segment, rownames(norm_counts))],
      mean_norm_condition2 = mean_cond2[match(segment, rownames(norm_counts))]
    ) %>%
    arrange(padj, pvalue)
  
  write_tsv(
    res,
    comparison_file(comp_name, paste0(comp_name, "_all_segments.tsv"))
  )
  
  write_tsv(
    res %>% filter(!is.na(padj) & padj < alpha_cutoff),
    comparison_file(comp_name, paste0(comp_name, "_significant_segments.tsv"))
  )
  
  all_results[[comp_name]] <- res
}

# =========================
# Save merged pairwise table
# =========================

# This block combines all pairwise results into one long table.
combined_results <- bind_rows(all_results)
write_tsv(combined_results, output_file("all_pairwise_results_long.tsv"))

# =========================
# Optional omnibus test
# =========================

# This block runs a global likelihood-ratio test across all conditions.
# It is possible and applicable, but with only 8 segments it is mainly supportive.
if (length(conditions) > 2) {
  dds_lrt <- tryCatch(
    DESeq(dds, test = "LRT", reduced = ~ 1, fitType = "parametric"),
    error = function(e) {
      message("Parametric LRT fit failed; retrying with fitType='local'")
      DESeq(dds, test = "LRT", reduced = ~ 1, fitType = "local")
    }
  )
  
  lrt_res <- results(
    dds_lrt,
    alpha = alpha_cutoff,
    independentFiltering = FALSE,
    cooksCutoff = FALSE
  ) %>%
    as.data.frame() %>%
    rownames_to_column("segment") %>%
    as_tibble() %>%
    arrange(padj, pvalue)
  
  write_tsv(lrt_res, output_file("global_LRT_all_segments.tsv"))
  write_tsv(
    lrt_res %>% filter(!is.na(padj) & padj < alpha_cutoff),
    output_file("global_LRT_significant_segments.tsv")
  )
}

# =========================
# Write analysis summary
# =========================

# This block writes a compact text summary of what was analyzed.
summary_lines <- c(
  "IAV DESeq2 multigroup analysis",
  "",
  paste("Date:", format(Sys.Date(), "%Y-%m-%d")),
  paste("Samples analyzed:", ncol(count_mat)),
  paste("Segments analyzed:", nrow(count_mat)),
  paste("Conditions:", paste(conditions, collapse = ", ")),
  paste("Alpha cutoff:", alpha_cutoff),
  "Pre-filtering: OFF",
  "DESeq2 independentFiltering: FALSE",
  "DESeq2 cooksCutoff: FALSE",
  "Normalization: custom size factors from total_primary_all_alignments",
  "",
  "Pairwise comparisons run:"
)

summary_lines <- c(
  summary_lines,
  paste0(" - ", comparison_index$comparison_name)
)

writeLines(summary_lines, output_file("analysis_summary.txt"))

message("Analysis complete.")
message("Output directory: ", normalizePath(output_root))

