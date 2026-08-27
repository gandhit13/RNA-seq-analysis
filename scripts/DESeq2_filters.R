# DESeq2 HEB pipeline, full run from raw counts -----------------------------
# Loads raw Eagle-VCF counts, builds SCO-filtered count matrices, then runs
# DESeq2 across 3 count filters (no filter, min10, min20). AXI_WB legs is
# built as two separate matrices up front (with and without replicate L-1)
# and both are run through every filter condition. Ends with a summary table
# of N orthologs / A-biased / B-biased genes per lineage x tissue x filter.
#
# Pre-filtering method: per-sample count threshold, as recommended in the
# official DESeq2 vignette (Love, Huber & Anders, Bioconductor):
#   keep <- rowSums(counts(dds) >= 10) >= smallestGroupSize
# This differs from a pooled-total filter (rowSums(counts(dds)) >= threshold),
# which can let a gene pass purely because a few high-count samples compensate
# for one low-count sample - exactly the scenario flagged for AXI_WB legs L-1.
# The vignette recommends smallestGroupSize be set to the size of the smallest
# comparison group; here that is the smaller of the two haplotype groups
# (hap_ref vs hap_test) for each population x tissue run, computed
# automatically from col_data rather than hardcoded.


# 1. Load libraries ------------------------------------------------------

library(tidyverse)
library(DESeq2)

setwd("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC")


# 2. Load and clean raw counts from Eagle-VCF --------------------------------

COUNT_DIR <- "/nesi/nobackup/ga02470/rnaseq_map/counts_eagleVCF/raw_counts"

clean_one_file_vcf <- function(f) {
  df <- read_delim(f, delim = "\t", comment = "#", col_types = cols())
  bam_cols  <- colnames(df)[7:ncol(df)]
  new_names <- str_extract(bam_cols, "[A-Z]{3}-[A-Z]{2}-[A-Z]-[0-9]+")
  new_names[is.na(new_names)] <- bam_cols[is.na(new_names)]
  colnames(df)[7:ncol(df)] <- new_names
  df <- df %>%
    mutate(
      Chr    = map_chr(str_split(Chr,    ";"), 1),
      Strand = map_chr(str_split(Strand, ";"), 1)
    )
  df
}

axg_A1_vcf_counts    <- clean_one_file_vcf(file.path(COUNT_DIR, "axg_A1_eagleVCF_gene_counts.txt"))
axg_B_vcf_counts     <- clean_one_file_vcf(file.path(COUNT_DIR, "axg_B_eagleVCF_gene_counts.txt"))
axp_A1_vcf_counts    <- clean_one_file_vcf(file.path(COUNT_DIR, "axp_A1_eagleVCF_gene_counts.txt"))
axp_B_vcf_counts     <- clean_one_file_vcf(file.path(COUNT_DIR, "axp_B_eagleVCF_gene_counts.txt"))
axi_WB_A_vcf_counts  <- clean_one_file_vcf(file.path(COUNT_DIR, "axi_WB_A_eagleVCF_gene_counts.txt"))
axi_WB_B1_vcf_counts <- clean_one_file_vcf(file.path(COUNT_DIR, "axi_WB_B1_eagleVCF_gene_counts.txt"))
axi_PG_A_vcf_counts  <- clean_one_file_vcf(file.path(COUNT_DIR, "axi_PG_A_eagleVCF_gene_counts.txt"))
axi_PG_B1_vcf_counts <- clean_one_file_vcf(file.path(COUNT_DIR, "axi_PG_B1_eagleVCF_gene_counts.txt"))


# 3. Load single-copy orthologs -----------------------------------------------

sco <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/orthofinder/results/Results_May02/Orthogroups/SCO_axg_axp_axi_allhaps.tsv",
                  delim = "\t") %>%
  as.data.frame() %>%
  mutate(across(-Orthogroup, ~str_remove(.x, "\\.t\\d+$")))

cat("SCO dimensions:", dim(sco), "\n")


# 4. Subset counts to SCO genes -----------------------------------------------

axg_sample_cols    <- grep("^AXG-",     colnames(axg_A1_vcf_counts),    value = TRUE)
axp_WB_sample_cols <- grep("^AXP-WB-",  colnames(axp_A1_vcf_counts),    value = TRUE)
axi_WB_sample_cols <- grep("^AXI-WB-",  colnames(axi_WB_A_vcf_counts),  value = TRUE)
axi_PG_sample_cols <- grep("^AXI-PG-",  colnames(axi_PG_A_vcf_counts),  value = TRUE)

subset_to_sco <- function(counts_df, sco_df, sco_col, sample_cols) {
  counts_df %>%
    filter(Geneid %in% sco_df[[sco_col]]) %>%
    left_join(sco_df %>% dplyr::select(Orthogroup, all_of(sco_col)),
              by = c("Geneid" = sco_col)) %>%
    filter(!is.na(Orthogroup)) %>%
    filter(rowSums(is.na(across(all_of(sample_cols)))) == 0) %>%
    dplyr::select(Orthogroup, all_of(sample_cols))
}

axg_A1_sco    <- subset_to_sco(axg_A1_vcf_counts,    sco, "axg_A1",   axg_sample_cols)
axg_B_sco     <- subset_to_sco(axg_B_vcf_counts,     sco, "axg_A3_B", axg_sample_cols)
axp_A1_WB_sco <- subset_to_sco(axp_A1_vcf_counts,    sco, "axp_A1",   axp_WB_sample_cols)
axp_B_WB_sco  <- subset_to_sco(axp_B_vcf_counts,     sco, "axp_B",    axp_WB_sample_cols)
axi_WB_A_sco  <- subset_to_sco(axi_WB_A_vcf_counts,  sco, "axi_A",    axi_WB_sample_cols)
axi_WB_B1_sco <- subset_to_sco(axi_WB_B1_vcf_counts, sco, "axi_B1",   axi_WB_sample_cols)
axi_PG_A_sco  <- subset_to_sco(axi_PG_A_vcf_counts,  sco, "axi_A",    axi_PG_sample_cols)
axi_PG_B1_sco <- subset_to_sco(axi_PG_B1_vcf_counts, sco, "axi_B1",   axi_PG_sample_cols)


# 5. Filter to common orthogroups, then phylo-filter --------------------------

common_ogs_vcf <- Reduce(intersect, list(
  axg_A1_sco$Orthogroup,    axg_B_sco$Orthogroup,
  axp_A1_WB_sco$Orthogroup, axp_B_WB_sco$Orthogroup,
  axi_WB_A_sco$Orthogroup,  axi_WB_B1_sco$Orthogroup,
  axi_PG_A_sco$Orthogroup,  axi_PG_B1_sco$Orthogroup
))
cat("Common SCO orthogroups:", length(common_ogs_vcf), "\n")

og_remove <- readLines("/nesi/nobackup/ga02470/gene_trees/rephasing_HEB_OGgenes/OGs_to_remove_from_DESeq2.txt")
og_remove <- og_remove[og_remove != ""]

common_ogs_vcf <- common_ogs_vcf[!common_ogs_vcf %in% og_remove]
cat("OGs after phylo filter:", length(common_ogs_vcf), "\n")

filter_common <- function(df, ogs) {
  df %>% filter(Orthogroup %in% ogs) %>%
    arrange(match(Orthogroup, ogs))
}

axg_A1_sco    <- filter_common(axg_A1_sco,    common_ogs_vcf)
axg_B_sco     <- filter_common(axg_B_sco,     common_ogs_vcf)
axp_A1_WB_sco <- filter_common(axp_A1_WB_sco, common_ogs_vcf)
axp_B_WB_sco  <- filter_common(axp_B_WB_sco,  common_ogs_vcf)
axi_WB_A_sco  <- filter_common(axi_WB_A_sco,  common_ogs_vcf)
axi_WB_B1_sco <- filter_common(axi_WB_B1_sco, common_ogs_vcf)
axi_PG_A_sco  <- filter_common(axi_PG_A_sco,  common_ogs_vcf)
axi_PG_B1_sco <- filter_common(axi_PG_B1_sco, common_ogs_vcf)

stopifnot(all(axg_A1_sco$Orthogroup    == axg_B_sco$Orthogroup))
stopifnot(all(axp_A1_WB_sco$Orthogroup == axp_B_WB_sco$Orthogroup))
stopifnot(all(axi_WB_A_sco$Orthogroup  == axi_WB_B1_sco$Orthogroup))
stopifnot(all(axi_PG_A_sco$Orthogroup  == axi_PG_B1_sco$Orthogroup))


# 6. Build integer count matrices, split by tissue + haplotype ---------------

make_count_matrix_sco <- function(df) {
  mat <- as.matrix(df[, -1])
  rownames(mat) <- df$Orthogroup
  mode(mat) <- "integer"
  mat
}

axg_A1_sco_mat    <- make_count_matrix_sco(axg_A1_sco)
axg_B_sco_mat     <- make_count_matrix_sco(axg_B_sco)
axp_A1_WB_sco_mat <- make_count_matrix_sco(axp_A1_WB_sco)
axp_B_WB_sco_mat  <- make_count_matrix_sco(axp_B_WB_sco)
axi_WB_A_sco_mat  <- make_count_matrix_sco(axi_WB_A_sco)
axi_WB_B1_sco_mat <- make_count_matrix_sco(axi_WB_B1_sco)
axi_PG_A_sco_mat  <- make_count_matrix_sco(axi_PG_A_sco)
axi_PG_B1_sco_mat <- make_count_matrix_sco(axi_PG_B1_sco)

prepare_tissue_mats <- function(A_mat, B_mat, A_hap, B_hap, legs_pat, ovary_pat) {
  A_legs  <- A_mat[, grep(legs_pat,  colnames(A_mat))]
  A_ovary <- A_mat[, grep(ovary_pat, colnames(A_mat))]
  B_legs  <- B_mat[, grep(legs_pat,  colnames(B_mat))]
  B_ovary <- B_mat[, grep(ovary_pat, colnames(B_mat))]
  
  colnames(A_legs)  <- paste0(colnames(A_legs),  "_", A_hap)
  colnames(A_ovary) <- paste0(colnames(A_ovary), "_", A_hap)
  colnames(B_legs)  <- paste0(colnames(B_legs),  "_", B_hap)
  colnames(B_ovary) <- paste0(colnames(B_ovary), "_", B_hap)
  
  list(legs  = cbind(A_legs, B_legs),
       ovary = cbind(A_ovary, B_ovary))
}

axg_mats    <- prepare_tissue_mats(axg_A1_sco_mat,    axg_B_sco_mat,     "A1", "B",  "AXG-AB-L",  "AXG-AB-O")
axp_WB_mats <- prepare_tissue_mats(axp_A1_WB_sco_mat, axp_B_WB_sco_mat,  "A1", "B",  "AXP-WB-L",  "AXP-WB-O")
axi_WB_mats <- prepare_tissue_mats(axi_WB_A_sco_mat,  axi_WB_B1_sco_mat, "A",  "B1", "AXI-WB-L",  "AXI-WB-O")
axi_PG_mats <- prepare_tissue_mats(axi_PG_A_sco_mat,  axi_PG_B1_sco_mat, "A",  "B1", "AXI-PG-L",  "AXI-PG-O")


# 7. Build col_data for each matrix -------------------------------------------

make_col_data <- function(mat) {
  cn <- colnames(mat)
  haplotype <- str_extract(cn, "(A1|B1|A|B)$")
  sample_id <- str_remove(cn, "_(A1|B1|A|B)$")
  data.frame(
    sample_id = sample_id,
    haplotype = factor(haplotype),
    row.names = cn
  )
}

axg_col_data_legs      <- make_col_data(axg_mats$legs)
axg_col_data_ovary     <- make_col_data(axg_mats$ovary)
axp_WB_col_data_legs   <- make_col_data(axp_WB_mats$legs)
axp_WB_col_data_ovary  <- make_col_data(axp_WB_mats$ovary)
axi_WB_col_data_legs   <- make_col_data(axi_WB_mats$legs)
axi_WB_col_data_ovary  <- make_col_data(axi_WB_mats$ovary)
axi_PG_col_data_legs   <- make_col_data(axi_PG_mats$legs)
axi_PG_col_data_ovary  <- make_col_data(axi_PG_mats$ovary)


# 8. Build AXI_WB legs, WITH and WITHOUT replicate L-1, up front --------------

axi_WB_legs_mat_withL1     <- axi_WB_mats$legs
axi_WB_legs_coldata_withL1 <- axi_WB_col_data_legs

drop_cols_L1 <- grep("AXI-WB-L-1", colnames(axi_WB_mats$legs), value = TRUE)
cat("Columns identified as AXI-WB-L-1:", paste(drop_cols_L1, collapse = ", "), "\n")

axi_WB_legs_mat_noL1     <- axi_WB_mats$legs[, !colnames(axi_WB_mats$legs) %in% drop_cols_L1, drop = FALSE]
axi_WB_legs_coldata_noL1 <- axi_WB_col_data_legs[!rownames(axi_WB_col_data_legs) %in% drop_cols_L1, , drop = FALSE]

cat("Legs matrix WITH L-1:   ", ncol(axi_WB_legs_mat_withL1), "columns\n")
cat("Legs matrix WITHOUT L-1:", ncol(axi_WB_legs_mat_noL1),   "columns\n")
stopifnot(ncol(axi_WB_legs_mat_noL1) < ncol(axi_WB_legs_mat_withL1))
stopifnot(nrow(axi_WB_legs_coldata_noL1) < nrow(axi_WB_legs_coldata_withL1))


# 9. Core DESeq2 function, DESeq2-recommended per-sample pre-filter -----------
# Filter follows the official DESeq2 vignette recommendation
# (Love, Huber & Anders, "Analyzing RNA-seq data with DESeq2", Bioconductor):
#
#   smallestGroupSize <- 3
#   keep <- rowSums(counts(dds) >= 10) >= smallestGroupSize
#   dds <- dds[keep,]
#
# rather than a pooled-total filter (rowSums(counts(dds)) >= threshold).
# The pooled-total version can let a gene pass purely because a few
# high-count samples compensate for one low-count sample; the per-sample
# version instead requires the count threshold be met in at least
# smallestGroupSize individual samples, which is the more conservative and
# literature-standard choice for genes with reliable per-sample detection.
#
# smallestGroupSize here is computed automatically per run from col_data as
# the size of the smaller of the two haplotype groups being compared
# (hap_ref vs hap_test), per the vignette's guidance to use "the smallest
# group size" rather than a fixed number, since group sizes differ here
# (e.g. AXI_WB legs with vs without replicate L-1).

run_deseq2_default_padj <- function(counts_matrix, col_data, hap_ref, hap_test,
                                    design_formula, output_prefix = NULL,
                                    min_count = 10,
                                    output_dir) {
  
  dds <- DESeqDataSetFromMatrix(counts_matrix, col_data, design = as.formula(design_formula))
  dds$haplotype <- relevel(dds$haplotype, ref = hap_ref)
  
  # smallestGroupSize = size of the smaller haplotype group in this run
  group_sizes <- table(col_data$haplotype)
  smallestGroupSize <- min(group_sizes)
  cat("Haplotype group sizes:", paste(names(group_sizes), group_sizes, collapse = ", "), "\n")
  cat("smallestGroupSize used for filtering:", smallestGroupSize, "\n")
  
  # min_count = 0 is treated as "no filter" (every gene trivially passes,
  # since a count of 0 always satisfies count >= 0)
  if (min_count == 0) {
    keep <- rep(TRUE, nrow(dds))
  } else {
    keep <- rowSums(counts(dds) >= min_count) >= smallestGroupSize
  }
  
  cat("Genes before filter:", nrow(dds), "\n")
  dds <- dds[keep, ]
  cat("Genes after filter: ", nrow(dds), "\n")
  
  dds <- DESeq(dds)
  
  sf <- sizeFactors(dds)
  sf_df <- data.frame(
    sample      = names(sf),
    size_factor = sf,
    haplotype   = col_data[names(sf), "haplotype"]
  )
  sf_summary <- sf_df %>%
    group_by(haplotype) %>%
    summarise(
      n = n(), median_sf = median(size_factor), mean_sf = mean(size_factor),
      min_sf = min(size_factor), max_sf = max(size_factor), .groups = "drop"
    )
  
  cat("\nSize factors by haplotype:\n")
  print(sf_summary)
  
  res <- results(dds, contrast = c("haplotype", hap_test, hap_ref), alpha = 0.05)
  
  bmab <- sapply(levels(dds$haplotype), function(lvl)
    rowMeans(counts(dds, normalized = TRUE)[, dds$haplotype == lvl]))
  bmab <- bmab[rownames(dds), ]
  colnames(bmab) <- paste0("mean_norm_", colnames(bmab))
  
  res_df <- cbind(Orthogroup = rownames(res), bmab, as.data.frame(res))
  res_df$padj[!is.na(res_df$pvalue) & res_df$pvalue == 1] <- 1
  res_df$dominance <- "Nondominant"
  res_df$dominance[res_df$padj <= 0.05 & res_df$log2FoldChange > 0] <- paste0(hap_test, "_dominant")
  res_df$dominance[res_df$padj <= 0.05 & res_df$log2FoldChange < 0] <- paste0(hap_ref,  "_dominant")
  
  total      <- nrow(res_df)
  n_test_dom <- sum(res_df$dominance == paste0(hap_test, "_dominant"), na.rm = TRUE)
  n_ref_dom  <- sum(res_df$dominance == paste0(hap_ref,  "_dominant"), na.rm = TRUE)
  n_sig      <- sum(res_df$padj <= 0.05, na.rm = TRUE)
  
  cat("Total genes:", total, "\n")
  cat("padj <= 0.05:", n_sig, "\n")
  cat(hap_test, "dominant:", n_test_dom, "\n")
  cat(hap_ref,  "dominant:", n_ref_dom, "\n")
  print(table(res_df$dominance))
  
  dominance_summary <- data.frame(
    total = total, n_sig = n_sig,
    smallestGroupSize = smallestGroupSize,
    haplotype_test = hap_test, haplotype_ref = hap_ref,
    n_test_dominant = n_test_dom, n_ref_dominant = n_ref_dom
  )
  
  result <- list(dds = dds, res = res, res_df = res_df, bmab = bmab,
                 dominance_summary = dominance_summary,
                 size_factors = sf_df, sf_summary = sf_summary)
  
  if (!is.null(output_prefix)) {
    dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
    saveRDS(result, file.path(output_dir, paste0(output_prefix, "_full.rds")))
    write.csv(res_df, file.path(output_dir, paste0(output_prefix, "_res_df.csv")), row.names = FALSE)
    write.csv(dominance_summary, file.path(output_dir, paste0(output_prefix, "_dominance_summary.csv")), row.names = FALSE)
    write.csv(sf_df, file.path(output_dir, paste0(output_prefix, "_size_factors.csv")), row.names = FALSE)
    cat("Saved to", output_dir, "with prefix", output_prefix, "\n")
  }
  result
}


# 10. Filter conditions --------------------------------------------------------
# min_count is now the PER-SAMPLE count threshold (a sample must individually
# have >= min_count reads for a gene), not a pooled total across all samples

BASE_OUT <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG"

filter_conditions <- tribble(
  ~filter_label,          ~min_count, ~out_dir,
  "no count filter",      0,          file.path(BASE_OUT, "nofilter"),
  "min 10 counts/sample", 10,         file.path(BASE_OUT, "min10counts"),
  "min 20 counts/sample", 20,         file.path(BASE_OUT, "min20counts")
)


# 11. Population/tissue run definitions ---------------------------------------

pop_runs <- tribble(
  ~lineage,  ~pop_label,            ~hap_ref, ~hap_test, ~tissue_label, ~prefix_base,           ~counts_matrix_name,        ~col_data_name,
  "axg",     "Albany (3n)",         "B",      "A1",      "Leg",         "axg_vcf_legs",         "axg_mats_legs",            "axg_col_data_legs",
  "axg",     "Albany (3n)",         "B",      "A1",      "Ovary",       "axg_vcf_ovary",        "axg_mats_ovary",           "axg_col_data_ovary",
  "axp",     "Wilton's Bush (3n)",  "B",      "A1",      "Leg",         "axp_WB_vcf_legs",      "axp_WB_mats_legs",         "axp_WB_col_data_legs",
  "axp",     "Wilton's Bush (3n)",  "B",      "A1",      "Ovary",       "axp_WB_vcf_ovary",     "axp_WB_mats_ovary",        "axp_WB_col_data_ovary",
  "axi_WB",  "Wilton's Bush (3n)",  "B1",     "A",       "Leg",         "axi_WB_vcf_legs",      "axi_WB_legs_mat_withL1",   "axi_WB_legs_coldata_withL1",
  "axi_WB",  "Wilton's Bush (3n)",  "B1",     "A",       "Leg",         "axi_WB_vcf_legs_noL1", "axi_WB_legs_mat_noL1",     "axi_WB_legs_coldata_noL1",
  "axi_WB",  "Wilton's Bush (3n)",  "B1",     "A",       "Ovary",       "axi_WB_vcf_ovary",     "axi_WB_mats_ovary",        "axi_WB_col_data_ovary",
  "axi_PG",  "Paengaroa (2n)",      "B1",     "A",       "Leg",         "axi_PG_vcf_legs",      "axi_PG_mats_legs",         "axi_PG_col_data_legs",
  "axi_PG",  "Paengaroa (2n)",      "B1",     "A",       "Ovary",       "axi_PG_vcf_ovary",     "axi_PG_mats_ovary",        "axi_PG_col_data_ovary"
)

input_lookup <- list(
  axg_mats_legs               = axg_mats$legs,
  axg_mats_ovary               = axg_mats$ovary,
  axg_col_data_legs            = axg_col_data_legs,
  axg_col_data_ovary           = axg_col_data_ovary,
  axp_WB_mats_legs             = axp_WB_mats$legs,
  axp_WB_mats_ovary            = axp_WB_mats$ovary,
  axp_WB_col_data_legs         = axp_WB_col_data_legs,
  axp_WB_col_data_ovary        = axp_WB_col_data_ovary,
  axi_WB_legs_mat_withL1       = axi_WB_legs_mat_withL1,
  axi_WB_legs_coldata_withL1   = axi_WB_legs_coldata_withL1,
  axi_WB_legs_mat_noL1         = axi_WB_legs_mat_noL1,
  axi_WB_legs_coldata_noL1     = axi_WB_legs_coldata_noL1,
  axi_WB_mats_ovary             = axi_WB_mats$ovary,
  axi_WB_col_data_ovary         = axi_WB_col_data_ovary,
  axi_PG_mats_legs             = axi_PG_mats$legs,
  axi_PG_mats_ovary            = axi_PG_mats$ovary,
  axi_PG_col_data_legs         = axi_PG_col_data_legs,
  axi_PG_col_data_ovary        = axi_PG_col_data_ovary
)


# 12. Run every population/tissue combo under every filter condition ---------

all_results <- list()

for (f in seq_len(nrow(filter_conditions))) {
  
  fc <- filter_conditions[f, ]
  cat("\n\n=====", fc$filter_label, "=====\n")
  
  for (r in seq_len(nrow(pop_runs))) {
    
    run <- pop_runs[r, ]
    
    counts_matrix <- input_lookup[[run$counts_matrix_name]]
    col_data      <- input_lookup[[run$col_data_name]]
    
    cat("\n---", run$prefix_base, "|", fc$filter_label, "---\n")
    
    res <- run_deseq2_default_padj(
      counts_matrix  = counts_matrix,
      col_data       = col_data,
      hap_ref        = run$hap_ref,
      hap_test       = run$hap_test,
      design_formula = "~ sample_id + haplotype",
      output_prefix  = run$prefix_base,
      min_count      = fc$min_count,
      output_dir     = fc$out_dir
    )
    
    result_key <- paste(fc$out_dir, run$prefix_base, sep = "__")
    
    all_results[[result_key]] <- list(
      lineage   = run$lineage,
      pop_label = run$pop_label,
      filter    = if (grepl("noL1", run$prefix_base)) paste0(fc$filter_label, ", filter leg1") else fc$filter_label,
      tissue    = run$tissue_label,
      dominance_summary = res$dominance_summary
    )
  }
}


# 13. Build the summary table --------------------------------------------------

summary_table <- map_dfr(all_results, function(x) {
  tibble(
    Lineage              = x$lineage,
    `Population/Ploidy`  = x$pop_label,
    Filter               = x$filter,
    Tissue               = x$tissue,
    `N orthologs`        = x$dominance_summary$total,
    `A-biased`           = x$dominance_summary$n_test_dominant,
    `B-biased`           = x$dominance_summary$n_ref_dominant
  )
})

print(summary_table, n = Inf)

write_tsv(summary_table, file.path(BASE_OUT, "HEB_filter_comparison_summary.tsv"))



# GLMM models 6 and 7, run across all filter conditions ----------------------
# For each of the 5 filter conditions (no filter, min10, min10+L1filtered,
# min20, min20+L1filtered), loads that condition's DESeq2 res_df files,
# filters to significant HEB genes, then fits m_glmm_dir_6 (all HEB genes)
# and m_glmm_dir_7 (HEB_mag > 1 subset), saving each into its own
# models/<condition>/model_6/ and models/<condition>/model_7/ subfolder.


# 1. Setup --------------------------------------------------------------------

library(tidyverse)
library(lme4)
library(lmerTest)
library(sjPlot)
library(emmeans)
library(broom.mixed)
library(performance)
library(see)
library(predictmeans)
library(ggplot2)
library(glmmTMB)
library(car)
library(DHARMa)

BASE_OUT <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG"

populations <- tribble(
  ~Lineage, ~deseq2_prefix,
  "AXG",    "axg",
  "AXP",    "axp_WB",
  "AXI",    "axi_WB",
  "AXI",    "axi_PG"
)
tissues <- c("legs", "ovary")


# 2. Filter condition definitions ----------------------------------------------
# axi_WB_legs_use_noL1: whether this run's axi_WB legs data should come from
# the L-1-excluded res_df file instead of the default one

run_configs <- tribble(
  ~run_label,               ~deseq2_dir,                          ~axi_WB_legs_use_noL1,
  "nofilter",               file.path(BASE_OUT, "nofilter"),       FALSE,
  "min10counts",            file.path(BASE_OUT, "min10counts"),    FALSE,
  "min10counts_filterL1",   file.path(BASE_OUT, "min10counts"),    TRUE,
  "min20counts",            file.path(BASE_OUT, "min20counts"),    FALSE,
  "min20counts_filterL1",   file.path(BASE_OUT, "min20counts"),    TRUE
)


# 3. Function: load DESeq2 res_df files for one run config --------------------

get_resdf_filename <- function(pop_prefix, tissue, use_noL1) {
  if (pop_prefix == "axi_WB" && tissue == "legs" && use_noL1) {
    return("axi_WB_vcf_legs_noL1_res_df.csv")
  }
  paste0(pop_prefix, "_vcf_", tissue, "_res_df.csv")
}

load_deseq2_results <- function(lineage, prefix, tissue, deseq2_dir, use_noL1) {
  fname <- get_resdf_filename(prefix, tissue, use_noL1)
  path  <- file.path(deseq2_dir, fname)
  
  if (!file.exists(path)) {
    message(glue::glue("  WARNING: {path} not found, skipping"))
    return(NULL)
  }
  
  read_csv(path, show_col_types = FALSE) %>%
    rename(OG = 1) %>%
    select(OG, log2FoldChange, padj, dominance, baseMean, lfcSE) %>%
    mutate(Lineage = lineage, Population = prefix, Tissue = tissue)
}


# 4. Function: run models 6 and 7 for one prepared heb dataset ---------------

run_glmm_models <- function(heb, model_out_base) {
  
  dir.create(file.path(model_out_base, "model_6"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(model_out_base, "model_7"), recursive = TRUE, showWarnings = FALSE)
  
  ## --- Model 6: all significant HEB genes -----------------------------------
  
  m_glmm_dir_6 <- glmmTMB(HEB_mag ~ Population + Tissue + Population:Tissue + log2(baseMean) + (1 | OG),
                          data = heb, family = Gamma(link = "log"), dispformula = ~Population*Tissue)
  print(summary(m_glmm_dir_6))
  print(Anova(m_glmm_dir_6))
  print(AIC(m_glmm_dir_6))
  
  res <- simulateResiduals(fittedModel = m_glmm_dir_6)
  
  out6 <- file.path(model_out_base, "model_6")
  
  png(file.path(out6, "residuals_by_population.png"), width = 800, height = 600)
  plotResiduals(res, form = heb$Population)
  dev.off()
  
  png(file.path(out6, "residuals_by_tissue.png"), width = 800, height = 600)
  plotResiduals(res, form = heb$Tissue)
  dev.off()
  
  em_population_6 <- emmeans(m_glmm_dir_6, ~ Population, type = "response")
  print(pairs(em_population_6, adjust = "tukey"))
  
  em_tissue_6 <- emmeans(m_glmm_dir_6, ~ Tissue, type = "response")
  print(pairs(em_tissue_6))
  
  write_csv(as.data.frame(em_population_6), file.path(out6, "emmeans_population.csv"))
  write_csv(as.data.frame(pairs(em_population_6, adjust = "tukey")), file.path(out6, "contrasts_population.csv"))
  write_csv(as.data.frame(em_tissue_6), file.path(out6, "emmeans_tissue.csv"))
  write_csv(as.data.frame(pairs(em_tissue_6)), file.path(out6, "contrasts_tissue.csv"))
  
  em_pop_by_tissue_6 <- emmeans(m_glmm_dir_6, specs = pairwise ~ Population | Tissue,
                                type = "response", infer = TRUE)
  em_tissue_by_pop_6 <- emmeans(m_glmm_dir_6, specs = pairwise ~ Tissue | Population,
                                type = "response", infer = TRUE)
  
  write_csv(as.data.frame(em_pop_by_tissue_6$contrasts), file.path(out6, "contrasts_pop_by_tissue.csv"))
  write_csv(as.data.frame(em_tissue_by_pop_6$contrasts), file.path(out6, "contrasts_tissue_by_pop.csv"))
  
  fig_coef_6 <- sjPlot::plot_model(m_glmm_dir_6, show.values = TRUE, value.offset = 0.3, title = "") +
    theme_bw(base_size = 12) + labs(y = "Estimate (log scale)")
  ggsave(file.path(out6, "m_glmm_dir_6_coefficients.png"), fig_coef_6, width = 8, height = 4, dpi = 300)
  
  em_pop_df_6 <- as.data.frame(em_population_6)
  fig_pop_6 <- ggplot(heb, aes(x = Population, y = HEB_mag)) +
    geom_jitter(alpha = 0.15, width = 0.15, size = 0.8, colour = "grey50") +
    geom_pointrange(data = em_pop_df_6, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL),
                    colour = "black", size = 0.6) +
    labs(x = NULL, y = "HEB magnitude (|log2FoldChange|)") +
    theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
  ggsave(file.path(out6, "estimated_means_population.png"), fig_pop_6, width = 6, height = 4, dpi = 300)
  
  em_int_plot_6 <- emmeans(m_glmm_dir_6, ~ Population * Tissue, type = "response")
  em_int_df_6 <- as.data.frame(em_int_plot_6)
  
  fig_poptissue_6 <- ggplot(heb, aes(x = Population, y = HEB_mag, colour = Tissue)) +
    geom_jitter(alpha = 0.15, position = position_jitterdodge(dodge.width = 0.6, jitter.width = 0.15), size = 0.8) +
    geom_pointrange(data = em_int_df_6, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL, group = Tissue),
                    colour = "black", position = position_dodge(width = 0.6), size = 0.6) +
    labs(x = NULL, y = "HEB magnitude (|log2FoldChange|)") +
    theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
  ggsave(file.path(out6, "estimated_means_pop_by_tissue.png"), fig_poptissue_6, width = 8, height = 4, dpi = 300)
  
  fig_interaction_6 <- ggplot(em_int_df_6, aes(x = Population, y = response, colour = Tissue, group = Tissue)) +
    geom_line(position = position_dodge(width = 0.2)) +
    geom_point(position = position_dodge(width = 0.2), size = 2) +
    geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.15,
                  position = position_dodge(width = 0.2)) +
    labs(x = NULL, y = "HEB magnitude (fold, back-transformed)", colour = "Tissue") +
    theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
  ggsave(file.path(out6, "interaction_plot.png"), fig_interaction_6, width = 7, height = 4, dpi = 300)
  
  
  ## --- Model 7: strongly-biased subset (HEB_mag > 1) -------------------------
  
  heb_hebmag_high <- heb %>% filter(HEB_mag > 1)
  cat("Model 7 subset dims:", dim(heb_hebmag_high), "\n")
  print(heb_hebmag_high %>% dplyr::count(Population, Tissue))
  
  m_glmm_dir_7 <- glmmTMB(HEB_mag ~ Population + Tissue + Population:Tissue + log2(baseMean) + (1 | OG),
                          data = heb_hebmag_high, family = Gamma(link = "log"),
                          dispformula = ~Population*Tissue)
  
  print(summary(m_glmm_dir_7))
  print(Anova(m_glmm_dir_7))
  print(AIC(m_glmm_dir_7))
  
  res7 <- simulateResiduals(fittedModel = m_glmm_dir_7)
  
  out7 <- file.path(model_out_base, "model_7")
  
  png(file.path(out7, "residuals_by_population.png"), width = 800, height = 600)
  plotResiduals(res7, form = heb_hebmag_high$Population)
  dev.off()
  
  png(file.path(out7, "residuals_by_tissue.png"), width = 800, height = 600)
  plotResiduals(res7, form = heb_hebmag_high$Tissue)
  dev.off()
  
  em_population_7 <- emmeans(m_glmm_dir_7, ~ Population, type = "response")
  print(pairs(em_population_7, adjust = "tukey"))
  
  em_tissue_7 <- emmeans(m_glmm_dir_7, ~ Tissue, type = "response")
  print(pairs(em_tissue_7))
  
  write_csv(as.data.frame(em_population_7), file.path(out7, "emmeans_population.csv"))
  write_csv(as.data.frame(pairs(em_population_7, adjust = "tukey")), file.path(out7, "contrasts_population.csv"))
  write_csv(as.data.frame(em_tissue_7), file.path(out7, "emmeans_tissue.csv"))
  write_csv(as.data.frame(pairs(em_tissue_7)), file.path(out7, "contrasts_tissue.csv"))
  
  em_pop_by_tissue_7 <- emmeans(m_glmm_dir_7, specs = pairwise ~ Population | Tissue,
                                type = "response", infer = TRUE)
  em_tissue_by_pop_7 <- emmeans(m_glmm_dir_7, specs = pairwise ~ Tissue | Population,
                                type = "response", infer = TRUE)
  
  write_csv(as.data.frame(em_pop_by_tissue_7$contrasts), file.path(out7, "contrasts_pop_by_tissue.csv"))
  write_csv(as.data.frame(em_tissue_by_pop_7$contrasts), file.path(out7, "contrasts_tissue_by_pop.csv"))
  
  fig_coef_7 <- sjPlot::plot_model(m_glmm_dir_7, show.values = TRUE, value.offset = 0.3, title = "") +
    theme_bw(base_size = 12) + labs(y = "Estimate (log scale)")
  ggsave(file.path(out7, "m_glmm_dir_7_coefficients.png"), fig_coef_7, width = 8, height = 4, dpi = 300)
  
  em_pop_df_7 <- as.data.frame(em_population_7)
  fig_pop_7 <- ggplot(heb_hebmag_high, aes(x = Population, y = HEB_mag)) +
    geom_jitter(alpha = 0.15, width = 0.15, size = 0.8, colour = "grey50") +
    geom_pointrange(data = em_pop_df_7, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL),
                    colour = "black", size = 0.6) +
    labs(x = NULL, y = "HEB magnitude (|log2FoldChange|), HEB_mag > 1") +
    theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
  ggsave(file.path(out7, "estimated_means_population.png"), fig_pop_7, width = 6, height = 4, dpi = 300)
  
  em_int_plot_7 <- emmeans(m_glmm_dir_7, ~ Population * Tissue, type = "response")
  em_int_df_7 <- as.data.frame(em_int_plot_7)
  
  fig_poptissue_7 <- ggplot(heb_hebmag_high, aes(x = Population, y = HEB_mag, colour = Tissue)) +
    geom_jitter(alpha = 0.15, position = position_jitterdodge(dodge.width = 0.6, jitter.width = 0.15), size = 0.8) +
    geom_pointrange(data = em_int_df_7, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL, group = Tissue),
                    colour = "black", position = position_dodge(width = 0.6), size = 0.6) +
    labs(x = NULL, y = "HEB magnitude (|log2FoldChange|), HEB_mag > 1") +
    theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
  ggsave(file.path(out7, "estimated_means_pop_by_tissue.png"), fig_poptissue_7, width = 8, height = 4, dpi = 300)
  
  fig_interaction_7 <- ggplot(em_int_df_7, aes(x = Population, y = response, colour = Tissue, group = Tissue)) +
    geom_line(position = position_dodge(width = 0.2)) +
    geom_point(position = position_dodge(width = 0.2), size = 2) +
    geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.15,
                  position = position_dodge(width = 0.2)) +
    labs(x = NULL, y = "HEB magnitude (fold, back-transformed)", colour = "Tissue") +
    theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
  ggsave(file.path(out7, "interaction_plot.png"), fig_interaction_7, width = 7, height = 4, dpi = 300)
  
  list(m6 = m_glmm_dir_6, m7 = m_glmm_dir_7)
}


# 5. Loop across all 5 filter conditions ---------------------------------------

all_model_results <- list()

for (i in seq_len(nrow(run_configs))) {
  
  cfg <- run_configs[i, ]
  cat("\n\n=========================================\n")
  cat("Run config:", cfg$run_label, "\n")
  cat("=========================================\n")
  
  ## load DESeq2 results for this run's directory / axi_WB legs version -------
  
  heb_raw <- populations %>%
    expand_grid(tissue = tissues) %>%
    pmap_dfr(function(Lineage, deseq2_prefix, tissue)
      load_deseq2_results(Lineage, deseq2_prefix, tissue,
                          deseq2_dir = cfg$deseq2_dir,
                          use_noL1   = cfg$axi_WB_legs_use_noL1))
  
  cat("heb_raw dims:", dim(heb_raw), "\n")
  print(table(heb_raw$Population, heb_raw$Tissue))
  
  ## filter to significant HEB genes ------------------------------------------
  
  heb <- heb_raw %>%
    mutate(
      HEB_mag = abs(log2FoldChange),
      significant = padj < 0.05
    ) %>%
    filter(!is.na(padj)) %>%
    mutate(
      direction = case_when(
        str_detect(dominance, "^A") ~ "A_biased",
        str_detect(dominance, "^B") ~ "B_biased",
        dominance == "Nondominant"  ~ "Nondominant",
        TRUE ~ NA_character_
      )
    ) %>%
    filter(significant == TRUE) %>%
    mutate(Population = as.factor(Population), Tissue = as.factor(Tissue))
  
  cat("heb (sig only) dims:", dim(heb), "\n")
  print(heb %>% dplyr::count(Population, Tissue, dominance))
  
  ## run models 6 and 7, save into models/<run_label>/model_6 and model_7 -----
  
  model_out_base <- file.path(cfg$deseq2_dir, "models", cfg$run_label)
  
  all_model_results[[cfg$run_label]] <- run_glmm_models(heb, model_out_base)
}




















