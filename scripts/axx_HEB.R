# 1. Load libraries ----------------------------------------------------------

library(tidyverse)
library(ggrepel)
library(ggpubr)
library(DESeq2)
library(FactoMineR)
library(factoextra)
library(patchwork)
library(UpSetR)
library(topGO)
library(ontologyIndex)
library(clusterProfiler)
library(Biostrings)
library(zoo) 

setwd("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC")

# Output directories
OUT_QC      <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/axx_deseq2_eagleVCF/qc_plots"
OUT_DESEQ2  <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/axx_deseq2_eagleVCF/"
OUT_PCA     <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/axx_deseq2_eagleVCF/pca_plots"

for (d in c(OUT_QC, OUT_DESEQ2, OUT_PCA)) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}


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

axx_A1_vcf_counts    <- clean_one_file_vcf(file.path(COUNT_DIR, "axx_A1_eagleVCF_gene_counts.txt"))
axx_A3_vcf_counts     <- clean_one_file_vcf(file.path(COUNT_DIR, "axx_A3_eagleVCF_gene_counts.txt"))
axpMK_A1_vcf_counts    <- clean_one_file_vcf(file.path(COUNT_DIR, "axp_mk_A1_eagle_gene_counts.txt"))
axpMK_A3_vcf_counts     <- clean_one_file_vcf(file.path(COUNT_DIR, "axp_mk_A3_eagle_gene_counts.txt"))

# Filter AXX-BG samples 

filter_pop <- function(df, pop_pattern) {
  # keep metadata cols (1:6) + sample cols matching the population pattern
  sample_cols <- grep(pop_pattern, colnames(df), value = TRUE)
  df %>% dplyr::select(1:6, all_of(sample_cols))
}

# Keep AB, TA, WB separately
axx_A1_AB <- filter_pop(axx_A1_vcf_counts, "^AXX-AB-")
axx_A3_AB <- filter_pop(axx_A3_vcf_counts, "^AXX-AB-")

axx_A1_TA <- filter_pop(axx_A1_vcf_counts, "^AXX-TA-")
axx_A3_TA <- filter_pop(axx_A3_vcf_counts, "^AXX-TA-")

axx_A1_WB <- filter_pop(axx_A1_vcf_counts, "^AXX-WB-")
axx_A3_WB <- filter_pop(axx_A3_vcf_counts, "^AXX-WB-")


# 3. Make count matrix ------------------------------------------------------------

make_count_matrix <- function(df) {
  mat <- as.matrix(df[, 7:ncol(df)])
  rownames(mat) <- df$Geneid
  mode(mat) <- "integer"
  mat
}

axx_A1_AB_mat <- make_count_matrix(axx_A1_AB)
axx_A3_AB_mat <- make_count_matrix(axx_A3_AB)
axx_A1_TA_mat <- make_count_matrix(axx_A1_TA)
axx_A3_TA_mat <- make_count_matrix(axx_A3_TA)
axx_A1_WB_mat <- make_count_matrix(axx_A1_WB)
axx_A3_WB_mat <- make_count_matrix(axx_A3_WB)
axpMK_A1_vcf_counts_mat <- make_count_matrix(axpMK_A1_vcf_counts)
axpMK_A3_vcf_counts_mat <- make_count_matrix(axpMK_A3_vcf_counts)


# 4. Load single-copy orthologs between AXX - A1 and A3 haps --------------------

sco <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/orthofinder/results/Results_May02/Orthogroups/SCO_axx_A1vA2vA3.tsv",
                  delim = "\t") %>%
  as.data.frame() %>%
  mutate(across(-Orthogroup, ~str_remove(.x, "\\.t\\d+$")))

cat("SCO dimensions:", dim(sco), "\n") #11,397
colnames(sco)


# 5. Subset counts to SCO genes ----------------------------------------------

# Define sample cols
axx_sample_cols_AB <- grep("^AXX-AB-", colnames(axx_A1_AB), value = TRUE)
axx_sample_cols_TA <- grep("^AXX-TA-", colnames(axx_A1_TA), value = TRUE)
axx_sample_cols_WB <- grep("^AXX-WB-", colnames(axx_A1_WB), value = TRUE)
axpMK_sample_cols  <- grep("^AXP-MK-", colnames(axpMK_A1_vcf_counts), value = TRUE)

# Function to subset
subset_to_sco <- function(counts_df, sco_df, sco_col, sample_cols) {
  counts_df %>%
    filter(Geneid %in% sco_df[[sco_col]]) %>%
    left_join(sco_df %>% dplyr::select(Orthogroup, all_of(sco_col)),
              by = c("Geneid" = sco_col)) %>%
    filter(!is.na(Orthogroup)) %>%
    filter(rowSums(is.na(across(all_of(sample_cols)))) == 0) %>%
    dplyr::select(Orthogroup, all_of(sample_cols))
}

# AXX AB
axx_A1_AB_sco <- subset_to_sco(axx_A1_AB, sco, "axx_A1", axx_sample_cols_AB)
axx_A3_AB_sco <- subset_to_sco(axx_A3_AB, sco, "axx_A3", axx_sample_cols_AB)

# AXX TA
axx_A1_TA_sco <- subset_to_sco(axx_A1_TA, sco, "axx_A1", axx_sample_cols_TA)
axx_A3_TA_sco <- subset_to_sco(axx_A3_TA, sco, "axx_A3", axx_sample_cols_TA)

# AXX WB
axx_A1_WB_sco <- subset_to_sco(axx_A1_WB, sco, "axx_A1", axx_sample_cols_WB)
axx_A3_WB_sco <- subset_to_sco(axx_A3_WB, sco, "axx_A3", axx_sample_cols_WB)

# AXP-MK
axpMK_A1_sco <- subset_to_sco(axpMK_A1_vcf_counts, sco, "axx_A1", axpMK_sample_cols)
axpMK_A3_sco <- subset_to_sco(axpMK_A3_vcf_counts, sco, "axx_A3", axpMK_sample_cols)


# 6. Filter to common orthogroups -----------------------------------------------

# common OGs across all AXX populations
common_ogs_axx <- Reduce(intersect, list(
  axx_A1_AB_sco$Orthogroup,
  axx_A3_AB_sco$Orthogroup,
  axx_A1_TA_sco$Orthogroup,
  axx_A3_TA_sco$Orthogroup,
  axx_A1_WB_sco$Orthogroup,
  axx_A3_WB_sco$Orthogroup,
  axpMK_A1_sco$Orthogroup,
  axpMK_A3_sco$Orthogroup
))
cat("Common OGs across AXX pops + AXP-MK:", length(common_ogs_axx), "\n") #10,667

# filter all to common set
axx_A1_AB_sco <- filter_common(axx_A1_AB_sco, common_ogs_axx)
axx_A3_AB_sco <- filter_common(axx_A3_AB_sco, common_ogs_axx)
axx_A1_TA_sco <- filter_common(axx_A1_TA_sco, common_ogs_axx)
axx_A3_TA_sco <- filter_common(axx_A3_TA_sco, common_ogs_axx)
axx_A1_WB_sco <- filter_common(axx_A1_WB_sco, common_ogs_axx)
axx_A3_WB_sco <- filter_common(axx_A3_WB_sco, common_ogs_axx)
axpMK_A1_sco  <- filter_common(axpMK_A1_sco,  common_ogs_axx)
axpMK_A3_sco  <- filter_common(axpMK_A3_sco,  common_ogs_axx)

# verify all same length
sapply(list(axx_A1_AB_sco, axx_A3_AB_sco,
            axx_A1_TA_sco, axx_A3_TA_sco,
            axx_A1_WB_sco, axx_A3_WB_sco,
            axpMK_A1_sco,  axpMK_A3_sco), nrow)



# 7. Make SCO count matrices ----------------------------------------------

# Make count matrix from SCO df (Orthogroup as rownames)
make_count_matrix_sco <- function(df) {
  mat <- as.matrix(df[, -1])
  rownames(mat) <- df$Orthogroup
  mode(mat) <- "integer"
  mat
}

axx_A1_AB_sco_mat <- make_count_matrix_sco(axx_A1_AB_sco)
axx_A3_AB_sco_mat <- make_count_matrix_sco(axx_A3_AB_sco)
axx_A1_TA_sco_mat <- make_count_matrix_sco(axx_A1_TA_sco)
axx_A3_TA_sco_mat <- make_count_matrix_sco(axx_A3_TA_sco)
axx_A1_WB_sco_mat <- make_count_matrix_sco(axx_A1_WB_sco)
axx_A3_WB_sco_mat <- make_count_matrix_sco(axx_A3_WB_sco)
axpMK_A1_sco_mat  <- make_count_matrix_sco(axpMK_A1_sco)
axpMK_A3_sco_mat  <- make_count_matrix_sco(axpMK_A3_sco)


# 8. Split by tissue, add haplotype suffixes ---------------------------------

# Split A and B matrices by tissue, append haplotype suffix to colnames
prepare_tissue_mats <- function(A1_mat, A3_mat, A1_hap, A3_hap, legs_pat, ovary_pat) {
  A1_legs  <- A1_mat[, grep(legs_pat,  colnames(A1_mat)), drop = FALSE]
  A1_ovary <- A1_mat[, grep(ovary_pat, colnames(A1_mat)), drop = FALSE]
  A3_legs  <- A3_mat[, grep(legs_pat,  colnames(A3_mat)), drop = FALSE]
  A3_ovary <- A3_mat[, grep(ovary_pat, colnames(A3_mat)), drop = FALSE]
  colnames(A1_legs)  <- paste0(colnames(A1_legs),  "_", A1_hap)
  colnames(A1_ovary) <- paste0(colnames(A1_ovary), "_", A1_hap)
  colnames(A3_legs)  <- paste0(colnames(A3_legs),  "_", A3_hap)
  colnames(A3_ovary) <- paste0(colnames(A3_ovary), "_", A3_hap)
  list(legs = cbind(A1_legs, A3_legs), ovary = cbind(A1_ovary, A3_ovary))
}

axx_AB_mats <- prepare_tissue_mats(axx_A1_AB_sco_mat, axx_A3_AB_sco_mat,
                                   "A1", "A3", "AXX-AB-L", "AXX-AB-O")
axx_TA_mats <- prepare_tissue_mats(axx_A1_TA_sco_mat, axx_A3_TA_sco_mat,
                                   "A1", "A3", "AXX-TA-L", "AXX-TA-O")
axx_WB_mats <- prepare_tissue_mats(axx_A1_WB_sco_mat, axx_A3_WB_sco_mat,
                                   "A1", "A3", "AXX-WB-L", "AXX-WB-O")
axpMK_mats  <- prepare_tissue_mats(axpMK_A1_sco_mat,  axpMK_A3_sco_mat,
                                   "A1", "A3", "AXP-MK-L", "AXP-MK-O")

cat("AXX-AB legs:", ncol(axx_AB_mats$legs), "| ovary:", ncol(axx_AB_mats$ovary), "\n")
cat("AXX-TA legs:", ncol(axx_TA_mats$legs), "| ovary:", ncol(axx_TA_mats$ovary), "\n")
cat("AXX-WB legs:", ncol(axx_WB_mats$legs), "| ovary:", ncol(axx_WB_mats$ovary), "\n")
cat("AXP-MK legs:", ncol(axpMK_mats$legs),  "| ovary:", ncol(axpMK_mats$ovary),  "\n")



# 9. Build colData -----------------------------------------------------------

make_col_data_tissue <- function(mat, hap_ref, hap_test) {
  samples <- colnames(mat)
  data.frame(
    haplotype = factor(ifelse(str_detect(samples, paste0("_", hap_test, "$")),
                              hap_test, hap_ref)),
    sample_id = str_remove(samples, paste0("_(", hap_ref, "|", hap_test, ")$")),
    row.names = samples
  )
}

axx_AB_col_data_legs  <- make_col_data_tissue(axx_AB_mats$legs,  "A3", "A1")
axx_AB_col_data_ovary <- make_col_data_tissue(axx_AB_mats$ovary, "A3", "A1")
axx_TA_col_data_legs  <- make_col_data_tissue(axx_TA_mats$legs,  "A3", "A1")
axx_TA_col_data_ovary <- make_col_data_tissue(axx_TA_mats$ovary, "A3", "A1")
axx_WB_col_data_legs  <- make_col_data_tissue(axx_WB_mats$legs,  "A3", "A1")
axx_WB_col_data_ovary <- make_col_data_tissue(axx_WB_mats$ovary, "A3", "A1")
axpMK_col_data_legs   <- make_col_data_tissue(axpMK_mats$legs,   "A3", "A1")
axpMK_col_data_ovary  <- make_col_data_tissue(axpMK_mats$ovary,  "A3", "A1")


# 10. DESeq2 (padj0.5, min10 counts) --------------------------------------------------------------


# Run DESeq2, extract results, save outputs
run_deseq2_default_padj <- function(counts_matrix, col_data, hap_ref, hap_test,
                                    design_formula, output_prefix = NULL,
                                    output_dir = OUT_DESEQ2) {
  dds <- DESeqDataSetFromMatrix(counts_matrix, col_data,
                                design = as.formula(design_formula))
  dds$haplotype <- relevel(dds$haplotype, ref = hap_ref)
  
  # Pre-filter: remove genes with total counts < 10
  keep <- rowSums(counts(dds)) >= 10
  cat("Genes before filter:", nrow(dds), "\n")
  dds <- dds[keep, ]
  cat("Genes after filter: ", nrow(dds), "\n")
  
  dds <- DESeq(dds)
  
  # Size factor summary
  sf <- sizeFactors(dds)
  sf_df <- data.frame(sample      = names(sf),
                      size_factor = sf,
                      haplotype   = col_data[names(sf), "haplotype"])
  sf_summary <- sf_df %>%
    group_by(haplotype) %>%
    summarise(n = n(), median_sf = median(size_factor), mean_sf = mean(size_factor),
              min_sf = min(size_factor), max_sf = max(size_factor), .groups = "drop")
  cat("\nSize factors by haplotype:\n"); print(sf_summary)
  cat("Ratio (", hap_test, "/", hap_ref, ") median SF:",
      round(sf_summary$median_sf[sf_summary$haplotype == hap_test] /
              sf_summary$median_sf[sf_summary$haplotype == hap_ref], 3), "\n\n")
  
  res  <- results(dds, contrast = c("haplotype", hap_test, hap_ref), alpha = 0.05)
  
  # Mean normalised counts per haplotype
  bmab <- sapply(levels(dds$haplotype), function(lvl)
    rowMeans(counts(dds, normalized = TRUE)[, dds$haplotype == lvl, drop = FALSE]))
  bmab <- bmab[rownames(dds), , drop = FALSE]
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
  cat("padj <= 0.05:", n_sig, "(", round(n_sig / total * 100, 2), "%)\n")
  cat(hap_test, "dominant:", n_test_dom, "\n")
  cat(hap_ref,  "dominant:", n_ref_dom,  "\n")
  print(table(res_df$dominance))
  
  dominance_summary <- data.frame(
    total             = total,
    n_sig             = n_sig,
    pct_sig           = round(n_sig / total * 100, 2),
    haplotype_test    = hap_test,
    haplotype_ref     = hap_ref,
    n_test_dominant   = n_test_dom,
    n_ref_dominant    = n_ref_dom,
    pct_test_dominant = round(n_test_dom / total * 100, 2),
    pct_ref_dominant  = round(n_ref_dom  / total * 100, 2)
  )
  
  result <- list(dds = dds, res = res, res_df = res_df, bmab = bmab,
                 dominance_summary = dominance_summary,
                 size_factors = sf_df, sf_summary = sf_summary)
  
  if (!is.null(output_prefix)) {
    dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
    saveRDS(result,              file.path(output_dir, paste0(output_prefix, "_full.rds")))
    write.csv(res_df,            file.path(output_dir, paste0(output_prefix, "_res_df.csv")),
              row.names = FALSE)
    write.csv(dominance_summary, file.path(output_dir, paste0(output_prefix, "_dominance_summary.csv")),
              row.names = FALSE)
    write.csv(sf_df,             file.path(output_dir, paste0(output_prefix, "_size_factors.csv")),
              row.names = FALSE)
    cat("Saved to", output_dir, "with prefix", output_prefix, "\n")
  }
  result
}


# AXX-AB
axx_AB_vcf_legs <- run_deseq2_default_padj(
  axx_AB_mats$legs,  axx_AB_col_data_legs,
  hap_ref = "A3", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix = "axx_AB_vcf_legs")

axx_AB_vcf_ovary <- run_deseq2_default_padj(
  axx_AB_mats$ovary, axx_AB_col_data_ovary,
  hap_ref = "A3", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix = "axx_AB_vcf_ovary")

# AXX-TA
axx_TA_vcf_legs <- run_deseq2_default_padj(
  axx_TA_mats$legs,  axx_TA_col_data_legs,
  hap_ref = "A3", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix = "axx_TA_vcf_legs")

axx_TA_vcf_ovary <- run_deseq2_default_padj(
  axx_TA_mats$ovary, axx_TA_col_data_ovary,
  hap_ref = "A3", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix = "axx_TA_vcf_ovary")

# AXX-WB
axx_WB_vcf_legs <- run_deseq2_default_padj(
  axx_WB_mats$legs,  axx_WB_col_data_legs,
  hap_ref = "A3", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix = "axx_WB_vcf_legs")

axx_WB_vcf_ovary <- run_deseq2_default_padj(
  axx_WB_mats$ovary, axx_WB_col_data_ovary,
  hap_ref = "A3", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix = "axx_WB_vcf_ovary")

# AXP-MK
axpMK_vcf_legs <- run_deseq2_default_padj(
  axpMK_mats$legs,  axpMK_col_data_legs,
  hap_ref = "A3", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix = "axpMK_vcf_legs")

axpMK_vcf_ovary <- run_deseq2_default_padj(
  axpMK_mats$ovary, axpMK_col_data_ovary,
  hap_ref = "A3", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix = "axpMK_vcf_ovary")


# Sanity check with dispersion plots

pdf("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/axx_deseq2_eagleVCF/dispersion_plots.pdf",
    width = 20, height = 8)
par(mfrow = c(2, 4))   # 2 rows × 4 cols = 8 slots

# Top row: legs
plotDispEsts(axx_AB_vcf_legs$dds, main = "AXX_AB legs")
plotDispEsts(axx_TA_vcf_legs$dds, main = "AXX_TA legs")
plotDispEsts(axx_WB_vcf_legs$dds, main = "AXX_WB legs")
plotDispEsts(axpMK_vcf_legs$dds, main = "AXP_MK legs")

# Bottom row: ovary
plotDispEsts(axx_AB_vcf_ovary$dds, main = "AXX_AB ovary")
plotDispEsts(axx_TA_vcf_ovary$dds, main = "AXX_TA ovary")
plotDispEsts(axx_WB_vcf_ovary$dds, main = "AXX_WB ovary")
plotDispEsts(axpMK_vcf_ovary$dds, main = "AXP_MK ovary")

par(mfrow = c(1, 1))
dev.off()


# 11. Volcano plots -------------------------------------------------------

plot_volcano_padj <- function(deseq2_obj, name) {
  
  hap_test <- deseq2_obj$dominance_summary$haplotype_test
  hap_ref  <- deseq2_obj$dominance_summary$haplotype_ref
  
  df <- deseq2_obj$res_df %>%
    filter(!is.na(padj), !is.na(log2FoldChange)) %>%
    mutate(neg_log10_padj = -log10(padj))
  
  colours <- setNames(
    c("grey75", "#4A7BB7", "#D76C6C"),
    c("Nondominant", paste0(hap_test, "_dominant"), paste0(hap_ref, "_dominant"))
  )
  
  n_test <- sum(df$dominance == paste0(hap_test, "_dominant"))
  n_ref  <- sum(df$dominance == paste0(hap_ref,  "_dominant"))
  n_non  <- sum(df$dominance == "Nondominant")
  
  ggplot(df, aes(x = log2FoldChange, y = neg_log10_padj, colour = dominance)) +
    geom_point(data = . %>% filter(dominance == "Nondominant"),
               size = 0.4, alpha = 0.3) +
    geom_point(data = . %>% filter(dominance != "Nondominant"),
               size = 1.2, alpha = 0.8) +
    scale_colour_manual(values = colours) +
    geom_vline(xintercept = 0,            linetype = "solid",  linewidth = 0.4) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.4) +
    annotate("text", x =  max(df$log2FoldChange) * 0.7,
             y = max(df$neg_log10_padj, na.rm = TRUE) * 0.95,
             label  = paste0(hap_test, "-dom\nn = ", n_test),
             colour = "#4A7BB7", size = 3, hjust = 0) +
    annotate("text", x =  min(df$log2FoldChange) * 0.7,
             y = max(df$neg_log10_padj, na.rm = TRUE) * 0.95,
             label  = paste0(hap_ref, "-dom\nn = ", n_ref),
             colour = "#D76C6C", size = 3, hjust = 1) +
    labs(title    = name,
         subtitle = paste0("total = ", nrow(df),
                           " | sig (padj≤0.05) = ", n_test + n_ref,
                           " | nondominant = ", n_non),
         x        = paste0("log2FC (", hap_test, " / ", hap_ref, ")"),
         y        = "-log10(padj)",
         colour   = NULL) +
    theme_classic(base_size = 11) +
    theme(legend.position = "none",
          plot.subtitle   = element_text(size = 8))
}

# Build all volcano plots
p_axx_AB_legs  <- plot_volcano_padj(axx_AB_vcf_legs,  "AXX-AB legs")
p_axx_AB_ovary <- plot_volcano_padj(axx_AB_vcf_ovary, "AXX-AB ovary")
p_axx_TA_legs  <- plot_volcano_padj(axx_TA_vcf_legs,  "AXX-TA legs")
p_axx_TA_ovary <- plot_volcano_padj(axx_TA_vcf_ovary, "AXX-TA ovary")
p_axx_WB_legs  <- plot_volcano_padj(axx_WB_vcf_legs,  "AXX-WB legs")
p_axx_WB_ovary <- plot_volcano_padj(axx_WB_vcf_ovary, "AXX-WB ovary")
p_axpMK_legs   <- plot_volcano_padj(axpMK_vcf_legs,   "AXP-MK legs")
p_axpMK_ovary  <- plot_volcano_padj(axpMK_vcf_ovary,  "AXP-MK ovary")

# 4 populations × 2 tissues grid
(p_axx_AB_legs | p_axx_TA_legs | p_axx_WB_legs | p_axpMK_legs) /
  (p_axx_AB_ovary | p_axx_TA_ovary | p_axx_WB_ovary | p_axpMK_ovary) +
  plot_annotation(
    title    = "AXX + AXP-MK — A1 vs A3 haplotype expression bias",
    subtitle = "Legs (top) | Ovary (bottom)",
    theme    = theme(plot.title    = element_text(size = 13, face = "bold"),
                     plot.subtitle = element_text(size = 10))
  )

ggsave(file.path(OUT_DESEQ2, "volcano_axx_axpMK.pdf"),
       width = 20, height = 10, device = cairo_pdf)










