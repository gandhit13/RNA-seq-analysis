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
library(ComplexHeatmap)
library(circlize)
library(ggplotify)
library(GGally)

setwd("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC")

# Output directories
OUT_DESEQ2  <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/5pop_deseq2_eagleVCF"
OUT_PCA     <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/5pop_deseq2_eagleVCF/pca_plots"
OUT_GO     <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/5pop_deseq2_eagleVCF/GO_analysis"
OUT_HM <- file.path(OUT_DESEQ2, "heatmaps")

for (d in c(OUT_DESEQ2, OUT_PCA, OUT_GO, OUT_HM)) {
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

axg_A1_vcf_counts    <- clean_one_file_vcf(file.path(COUNT_DIR, "axg_A1_eagleVCF_gene_counts.txt"))
axg_B_vcf_counts     <- clean_one_file_vcf(file.path(COUNT_DIR, "axg_B_eagleVCF_gene_counts.txt"))
axp_A1_vcf_counts    <- clean_one_file_vcf(file.path(COUNT_DIR, "axp_A1_eagleVCF_gene_counts.txt"))
axp_B_vcf_counts     <- clean_one_file_vcf(file.path(COUNT_DIR, "axp_B_eagleVCF_gene_counts.txt"))
axi_WB_A_vcf_counts  <- clean_one_file_vcf(file.path(COUNT_DIR, "axi_WB_A_eagleVCF_gene_counts.txt"))
axi_WB_B1_vcf_counts <- clean_one_file_vcf(file.path(COUNT_DIR, "axi_WB_B1_eagleVCF_gene_counts.txt"))
axi_PG_A_vcf_counts  <- clean_one_file_vcf(file.path(COUNT_DIR, "axi_PG_A_eagleVCF_gene_counts.txt"))
axi_PG_B1_vcf_counts <- clean_one_file_vcf(file.path(COUNT_DIR, "axi_PG_B1_eagleVCF_gene_counts.txt"))
axx_A1_vcf_counts    <- clean_one_file_vcf(file.path(COUNT_DIR, "axx_A1_eagleVCF_gene_counts.txt"))
axx_A3_vcf_counts     <- clean_one_file_vcf(file.path(COUNT_DIR, "axx_A3_eagleVCF_gene_counts.txt"))

# Filter to AXX_WB population
filter_pop <- function(df, pop_pattern) {
  # keep metadata cols (1:6) + sample cols matching the population pattern
  sample_cols <- grep(pop_pattern, colnames(df), value = TRUE)
  df %>% dplyr::select(1:6, all_of(sample_cols))
}

axx_A1_WB_vcf_counts <- filter_pop(axx_A1_vcf_counts, "^AXX-WB-")
axx_A3_WB_vcf_counts <- filter_pop(axx_A3_vcf_counts, "^AXX-WB-")


# 3. Make count matrix ------------------------------------------------------------

make_count_matrix <- function(df) {
  mat <- as.matrix(df[, 7:ncol(df)])
  rownames(mat) <- df$Geneid
  mode(mat) <- "integer"
  mat
}

axg_A1_mat    <- make_count_matrix(axg_A1_vcf_counts)
axg_B_mat     <- make_count_matrix(axg_B_vcf_counts)
axp_A1_mat    <- make_count_matrix(axp_A1_vcf_counts)
axp_B_mat     <- make_count_matrix(axp_B_vcf_counts)
axi_WB_A_mat  <- make_count_matrix(axi_WB_A_vcf_counts)
axi_WB_B1_mat <- make_count_matrix(axi_WB_B1_vcf_counts)
axi_PG_A_mat  <- make_count_matrix(axi_PG_A_vcf_counts)
axi_PG_B1_mat <- make_count_matrix(axi_PG_B1_vcf_counts)
axx_A1_WB_mat <- make_count_matrix(axx_A1_WB_vcf_counts)
axx_A3_WB_mat <- make_count_matrix(axx_A3_WB_vcf_counts)


# 4. Load single-copy orthologs between AXP, AXG, AXI, AXX -----------------------------------------

# Single copy OGs between all haps of AXP, AXG, AXI and AXX
sco <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/orthofinder/results/Results_May02/Orthogroups/SCO_comparison2_allhaps.tsv",
                  delim = "\t") %>%
  as.data.frame() %>%
  mutate(across(-Orthogroup, ~str_remove(.x, "\\.t\\d+$")))

cat("SCO dimensions:", dim(sco), "\n") #6571
colnames(sco)


# 5. Subset counts to SCO genes ----------------------------------------------

# Define sample cols
axg_sample_cols    <- grep("^AXG-",     colnames(axg_A1_vcf_counts),    value = TRUE)
axp_WB_sample_cols <- grep("^AXP-WB-",  colnames(axp_A1_vcf_counts),    value = TRUE)
axi_WB_sample_cols <- grep("^AXI-WB-",  colnames(axi_WB_A_vcf_counts),  value = TRUE)
axi_PG_sample_cols <- grep("^AXI-PG-",  colnames(axi_PG_A_vcf_counts),  value = TRUE)
axx_WB_sample_cols <- grep("^AXX-WB-", colnames(axx_A1_WB_vcf_counts), value = TRUE)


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

axg_A1_sco    <- subset_to_sco(axg_A1_vcf_counts,    sco, "axg_A1",   axg_sample_cols)
axg_B_sco     <- subset_to_sco(axg_B_vcf_counts,     sco, "axg_A3_B", axg_sample_cols)
axp_A1_WB_sco <- subset_to_sco(axp_A1_vcf_counts,    sco, "axp_A1",   axp_WB_sample_cols)
axp_B_WB_sco  <- subset_to_sco(axp_B_vcf_counts,     sco, "axp_B",    axp_WB_sample_cols)
axi_WB_A_sco  <- subset_to_sco(axi_WB_A_vcf_counts,  sco, "axi_A",    axi_WB_sample_cols)
axi_WB_B1_sco <- subset_to_sco(axi_WB_B1_vcf_counts, sco, "axi_B1",   axi_WB_sample_cols)
axi_PG_A_sco  <- subset_to_sco(axi_PG_A_vcf_counts,  sco, "axi_A",    axi_PG_sample_cols)
axi_PG_B1_sco <- subset_to_sco(axi_PG_B1_vcf_counts, sco, "axi_B1",   axi_PG_sample_cols)
axx_A1_WB_sco <- subset_to_sco(axx_A1_WB_vcf_counts, sco, "axx_A1", axx_WB_sample_cols)
axx_A3_WB_sco <- subset_to_sco(axx_A3_WB_vcf_counts, sco, "axx_A3", axx_WB_sample_cols)

cat("Rows per sco df:\n")
sapply(list(axg_A1_sco, axg_B_sco,
            axp_A1_WB_sco, axp_B_WB_sco,
            axi_WB_A_sco, axi_WB_B1_sco,
            axi_PG_A_sco, axi_PG_B1_sco), nrow)
# 6427 5771 6349 6435 6431 6427 6431 6427


# 6. Filter to common orthogroups -----------------------------------------------

common_ogs_vcf <- Reduce(intersect, list(
  axg_A1_sco$Orthogroup,    axg_B_sco$Orthogroup,
  axp_A1_WB_sco$Orthogroup, axp_B_WB_sco$Orthogroup,
  axi_WB_A_sco$Orthogroup,  axi_WB_B1_sco$Orthogroup,
  axi_PG_A_sco$Orthogroup,  axi_PG_B1_sco$Orthogroup,
  axx_A1_WB_sco$Orthogroup, axx_A3_WB_sco$Orthogroup
))
cat("Common SCO orthogroups AXG + AXP_WB + AXI_WB + AXI_PG + AXX_WB:", length(common_ogs_vcf), "\n") #5567

# Filter to common orthologs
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
axx_A1_WB_sco <- filter_common(axx_A1_WB_sco, common_ogs_vcf)
axx_A3_WB_sco <- filter_common(axx_A3_WB_sco, common_ogs_vcf)

# Verify orthogroup order matches across haplotypes
all(axg_A1_sco$Orthogroup    == axg_B_sco$Orthogroup)
all(axp_A1_WB_sco$Orthogroup == axp_B_WB_sco$Orthogroup)
all(axi_WB_A_sco$Orthogroup  == axi_WB_B1_sco$Orthogroup)
all(axi_PG_A_sco$Orthogroup  == axi_PG_B1_sco$Orthogroup)
all(axx_A1_WB_sco$Orthogroup == axx_A3_WB_sco$Orthogroup)

# 7. Convert to count matrices ------------------------------------------------

# Convert to integer matrices with Orthogroup as rownames 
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
axx_A1_WB_sco_mat <- make_count_matrix_sco(axx_A1_WB_sco)
axx_A3_WB_sco_mat <- make_count_matrix_sco(axx_A3_WB_sco)

# 8. Split by tissue, add haplotype suffixes ---------------------------------

# Prepare count matrix per tissue/haplotype
prepare_tissue_mats <- function(A_mat, B_mat, A_hap, B_hap,
                                legs_pat, ovary_pat) {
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


axg_mats    <- prepare_tissue_mats(axg_A1_sco_mat,    axg_B_sco_mat,     "A1", "B",  "AXG-AB-L", "AXG-AB-O")
axp_WB_mats <- prepare_tissue_mats(axp_A1_WB_sco_mat, axp_B_WB_sco_mat,  "A1", "B",  "AXP-WB-L", "AXP-WB-O")
axi_WB_mats <- prepare_tissue_mats(axi_WB_A_sco_mat,  axi_WB_B1_sco_mat, "A",  "B1", "AXI-WB-L", "AXI-WB-O")
axi_PG_mats <- prepare_tissue_mats(axi_PG_A_sco_mat,  axi_PG_B1_sco_mat, "A",  "B1", "AXI-PG-L", "AXI-PG-O")
axx_WB_mats <- prepare_tissue_mats(axx_A1_WB_sco_mat, axx_A3_WB_sco_mat, "A1", "A3", "AXX-WB-L", "AXX-WB-O")

# 9. Remove outlier samples ---------------------------------------------------
# Same two flagged before. Re-check size factors after DESeq2 runs below —
# this common-OG set is smaller (5567 vs 7526), so AXX could surface new
# outliers that weren't visible before.

SAMPLES_TO_REMOVE <- c("AXI-WB-L-1", "AXP-WB-L-1")

remove_samples <- function(mat, samples) {
  keep <- !gsub("_(A1|A3|B1|A|B)$", "", colnames(mat)) %in% samples
  cat("  Removed:", sum(!keep), "| Kept:", sum(keep), "\n")
  mat[, keep, drop = FALSE]
}

cat("AXI-WB legs:\n"); axi_WB_mats$legs <- remove_samples(axi_WB_mats$legs, SAMPLES_TO_REMOVE)
cat("AXP-WB legs:\n"); axp_WB_mats$legs <- remove_samples(axp_WB_mats$legs, SAMPLES_TO_REMOVE)

cat("\nFinal sample counts:\n")
cat("AXG    legs:", ncol(axg_mats$legs),    "| ovary:", ncol(axg_mats$ovary),    "\n")
cat("AXP-WB legs:", ncol(axp_WB_mats$legs), "| ovary:", ncol(axp_WB_mats$ovary), "\n")
cat("AXI-WB legs:", ncol(axi_WB_mats$legs), "| ovary:", ncol(axi_WB_mats$ovary), "\n")
cat("AXI-PG legs:", ncol(axi_PG_mats$legs), "| ovary:", ncol(axi_PG_mats$ovary), "\n")
cat("AXX-WB legs:", ncol(axx_WB_mats$legs), "| ovary:", ncol(axx_WB_mats$ovary), "\n")


# 10. Build colData -----------------------------------------------------------

make_col_data_tissue <- function(mat, hap_ref, hap_test) {
  samples <- colnames(mat)
  data.frame(
    haplotype = factor(ifelse(str_detect(samples, paste0("_", hap_test, "$")),
                              hap_test, hap_ref)),
    sample_id = str_remove(samples, paste0("_(", hap_ref, "|", hap_test, ")$")),
    row.names = samples
  )
}


axg_col_data_legs     <- make_col_data_tissue(axg_mats$legs,     "A1", "B")
axg_col_data_ovary    <- make_col_data_tissue(axg_mats$ovary,    "A1", "B")
axp_WB_col_data_legs  <- make_col_data_tissue(axp_WB_mats$legs,  "A1", "B")
axp_WB_col_data_ovary <- make_col_data_tissue(axp_WB_mats$ovary, "A1", "B")
axi_WB_col_data_legs  <- make_col_data_tissue(axi_WB_mats$legs,  "A",  "B1")
axi_WB_col_data_ovary <- make_col_data_tissue(axi_WB_mats$ovary, "A",  "B1")
axi_PG_col_data_legs  <- make_col_data_tissue(axi_PG_mats$legs,  "A",  "B1")
axi_PG_col_data_ovary <- make_col_data_tissue(axi_PG_mats$ovary, "A",  "B1")
axx_WB_col_data_legs  <- make_col_data_tissue(axx_WB_mats$legs,  "A3", "A1")   
axx_WB_col_data_ovary <- make_col_data_tissue(axx_WB_mats$ovary, "A3", "A1")   



# 11. DESeq2, restricted to the common OGs across all 5 groups --------------
# NOTE: output_prefix uses "_5pop" suffix so this doesn't overwrite your
# original 4-lineage RDS files (which used the larger 7526-OG common set)


run_deseq2_default_padj <- function(counts_matrix, col_data, hap_ref, hap_test,
                                    design_formula, output_prefix = NULL,
                                    output_dir = OUT_DESEQ2) {
  
  dds <- DESeqDataSetFromMatrix(counts_matrix, col_data, design = as.formula(design_formula))
  dds$haplotype <- relevel(dds$haplotype, ref = hap_ref)
  
  # Pre-filter: remove genes with total counts < 10 across all samples
  keep <- rowSums(counts(dds)) >= 10
  cat("Genes before filter:", nrow(dds), "\n")
  dds <- dds[keep, ]
  cat("Genes after filter: ", nrow(dds), "\n")
  
  dds <- DESeq(dds)
  
  # Extract size factors per sample and summarise by haplotype
  sf <- sizeFactors(dds)
  sf_df <- data.frame(
    sample      = names(sf),
    size_factor = sf,
    haplotype   = col_data[names(sf), "haplotype"]
  )
  sf_summary <- sf_df %>%
    group_by(haplotype) %>%
    summarise(
      n         = n(),
      median_sf = median(size_factor),
      mean_sf   = mean(size_factor),
      min_sf    = min(size_factor),
      max_sf    = max(size_factor),
      .groups   = "drop"
    )
  
  cat("\nSize factors by haplotype:\n")
  print(sf_summary)
  cat("Ratio (", hap_test, "/", hap_ref, ") median SF:",
      round(sf_summary$median_sf[sf_summary$haplotype == hap_test] /
              sf_summary$median_sf[sf_summary$haplotype == hap_ref], 3), "\n\n")
  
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
  
  total        <- nrow(res_df)
  n_test_dom   <- sum(res_df$dominance == paste0(hap_test, "_dominant"), na.rm = TRUE)
  n_ref_dom    <- sum(res_df$dominance == paste0(hap_ref,  "_dominant"), na.rm = TRUE)
  n_sig        <- sum(res_df$padj <= 0.05, na.rm = TRUE)
  pct_test_dom <- round(n_test_dom / total * 100, 2)
  pct_ref_dom  <- round(n_ref_dom  / total * 100, 2)
  pct_sig      <- round(n_sig      / total * 100, 2)
  
  cat("Total genes:", total, "\n")
  cat("padj <= 0.05:", n_sig, "(", pct_sig, "%)\n")
  cat(hap_test, "dominant:", n_test_dom, "(", pct_test_dom, "%)\n")
  cat(hap_ref,  "dominant:", n_ref_dom,  "(", pct_ref_dom,  "%)\n")
  print(table(res_df$dominance))
  
  dominance_summary <- data.frame(
    total             = total,
    n_sig             = n_sig,
    pct_sig           = pct_sig,
    haplotype_test    = hap_test,
    haplotype_ref     = hap_ref,
    n_test_dominant   = n_test_dom,
    n_ref_dominant    = n_ref_dom,
    pct_test_dominant = pct_test_dom,
    pct_ref_dominant  = pct_ref_dom
  )
  
  result <- list(dds = dds, res = res, res_df = res_df, bmab = bmab,
                 dominance_summary = dominance_summary,
                 size_factors      = sf_df,
                 sf_summary        = sf_summary)
  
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



axg_vcf_legs <- run_deseq2_default_padj(
  counts_matrix = axg_mats$legs, col_data = axg_col_data_legs,
  hap_ref = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype", output_prefix = "axg_vcf_legs_5pop")

axg_vcf_ovary <- run_deseq2_default_padj(
  counts_matrix = axg_mats$ovary, col_data = axg_col_data_ovary,
  hap_ref = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype", output_prefix = "axg_vcf_ovary_5pop")

axp_WB_vcf_legs <- run_deseq2_default_padj(
  counts_matrix = axp_WB_mats$legs, col_data = axp_WB_col_data_legs,
  hap_ref = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype", output_prefix = "axp_WB_vcf_legs_5pop")

axp_WB_vcf_ovary <- run_deseq2_default_padj(
  counts_matrix = axp_WB_mats$ovary, col_data = axp_WB_col_data_ovary,
  hap_ref = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype", output_prefix = "axp_WB_vcf_ovary_5pop")

axi_WB_vcf_legs <- run_deseq2_default_padj(
  counts_matrix = axi_WB_mats$legs, col_data = axi_WB_col_data_legs,
  hap_ref = "B1", hap_test = "A",
  design_formula = "~ sample_id + haplotype", output_prefix = "axi_WB_vcf_legs_5pop")

axi_WB_vcf_ovary <- run_deseq2_default_padj(
  counts_matrix = axi_WB_mats$ovary, col_data = axi_WB_col_data_ovary,
  hap_ref = "B1", hap_test = "A",
  design_formula = "~ sample_id + haplotype", output_prefix = "axi_WB_vcf_ovary_5pop")

axi_PG_vcf_legs <- run_deseq2_default_padj(
  counts_matrix = axi_PG_mats$legs, col_data = axi_PG_col_data_legs,
  hap_ref = "B1", hap_test = "A",
  design_formula = "~ sample_id + haplotype", output_prefix = "axi_PG_vcf_legs_5pop")

axi_PG_vcf_ovary <- run_deseq2_default_padj(
  counts_matrix = axi_PG_mats$ovary, col_data = axi_PG_col_data_ovary,
  hap_ref = "B1", hap_test = "A",
  design_formula = "~ sample_id + haplotype", output_prefix = "axi_PG_vcf_ovary_5pop")

axx_WB_vcf_legs <- run_deseq2_default_padj(
  counts_matrix = axx_WB_mats$legs, col_data = axx_WB_col_data_legs,
  hap_ref = "A3", hap_test = "A1",
  design_formula = "~ sample_id + haplotype", output_prefix = "axx_WB_vcf_legs_5pop")

axx_WB_vcf_ovary <- run_deseq2_default_padj(
  counts_matrix = axx_WB_mats$ovary, col_data = axx_WB_col_data_ovary,
  hap_ref = "A3", hap_test = "A1",
  design_formula = "~ sample_id + haplotype", output_prefix = "axx_WB_vcf_ovary_5pop")



# 12. Compare LFC across 5 populations ------------------------------------------


## -- (a) Build the matrix ------------------------------------------------------

# Pull OG and LFC from DESeq2 result dataframe
tissue_lfc <- function(res, name) {
  res$res_df %>% dplyr::select(Orthogroup, !!name := log2FoldChange)
}

# Combine for all populations and tissues
## this keeps all OGs even if it has NAs for a population/tissue
lfc_mat_5pop_bytissue <- purrr::reduce(list(
  tissue_lfc(axg_vcf_legs,     "AXG_Legs"),
  tissue_lfc(axg_vcf_ovary,    "AXG_Ovary"),
  tissue_lfc(axp_WB_vcf_legs,  "AXP_WB_Legs"),
  tissue_lfc(axp_WB_vcf_ovary, "AXP_WB_Ovary"),
  tissue_lfc(axi_WB_vcf_legs,  "AXI_WB_Legs"),
  tissue_lfc(axi_WB_vcf_ovary, "AXI_WB_Ovary"),
  tissue_lfc(axi_PG_vcf_legs,  "AXI_PG_Legs"),
  tissue_lfc(axi_PG_vcf_ovary, "AXI_PG_Ovary"),
  tissue_lfc(axx_WB_vcf_legs,  "AXX_WB_Legs"),
  tissue_lfc(axx_WB_vcf_ovary, "AXX_WB_Ovary")
), full_join, by = "Orthogroup") %>%
  filter(Orthogroup %in% common_ogs_vcf) %>%
  column_to_rownames("Orthogroup") %>%
  as.matrix()

cat("lfc_mat_5pop_bytissue:", dim(lfc_mat_5pop_bytissue), "\n") #4,767 orthogroups
cat("Missing values per column:\n"); print(colSums(is.na(lfc_mat_5pop_bytissue))) 


## -- (b) Pairwise correlation --------------------------------------------------

# Compute Pearsons and Spearman correlation between every pairwise comparison
## Pearsons looks at agreement in LFC magnitude
## Spearman looks at agreement in relative ordering of effect sizes
cor_pearson_bytissue  <- cor(lfc_mat_5pop_bytissue, method = "pearson",  use = "pairwise.complete.obs")
cor_pearson_bytissue

cor_spearman_bytissue <- cor(lfc_mat_5pop_bytissue, method = "spearman", use = "pairwise.complete.obs")
cor_spearman_bytissue

cat("Pearson correlation:\n");  print(round(cor_pearson_bytissue, 2))
cat("\nSpearman correlation:\n"); print(round(cor_spearman_bytissue, 2))

col_fun_cor <- colorRamp2(c(-1, 0, 1), c("#2166AC", "white", "#B2182B"))

# Pearson correlation heatmap
ht_cor_pearson <- Heatmap(cor_pearson_bytissue, name = "Pearson r",
                          col = col_fun_cor, # how to colour diff correlation values
                          cell_fun = function(j, i, x, y, w, h, fill) # adds numbers inside the cells
                            grid.text(sprintf("%.2f", cor_pearson_bytissue[i, j]), x, y, gp = gpar(fontsize = 8)), #this writes the text inside each square
                          column_title = "Pairwise LFC correlation (Pearson)")
gg_cor_pearson <- as.ggplot(grid.grabExpr(draw(ht_cor_pearson))) # draws the ComplexHeatmap object
gg_cor_pearson

ggsave(file.path(OUT_HM, "LFC_correlation_5pop_bytissue_pearson.pdf"), gg_cor_pearson, width = 9, height = 8, device = cairo_pdf)

# Spearman correlation heatmap
ht_cor_spearman <- Heatmap(cor_spearman_bytissue, name = "Spearman rho",
                           col = col_fun_cor,
                           cell_fun = function(j, i, x, y, w, h, fill)
                             grid.text(sprintf("%.2f", cor_spearman_bytissue[i, j]), x, y, gp = gpar(fontsize = 8)),
                           column_title = "Pairwise LFC correlation (Spearman)")
gg_cor_spearman <- as.ggplot(grid.grabExpr(draw(ht_cor_spearman)))
gg_cor_spearman
ggsave(file.path(OUT_HM, "LFC_correlation_5pop_bytissue_spearman.pdf"), gg_cor_spearman, width = 9, height = 8, device = cairo_pdf)



## -- (c) Clustering heatmap, annotated by Lineage + Tissue --------------------

draw_heb_heatmap_bytissue <- function(mat, og_set, title, filename,
                                      value_range = 3, min_genes = 2,
                                      show_rownames = FALSE,
                                      plot_width = 9, plot_height = 8) {
  # Restricts heatmap to 4,767 common orthologs between the 5 populations
  m <- mat[rownames(mat) %in% og_set, , drop = FALSE]
  # drops any ortholog that has NAs in <2 populations because it doesn't show a meaningful pattern for clustering
  m <- m[rowSums(!is.na(m)) >= min_genes, , drop = FALSE]
  # report the number of genes used for heatmap
  cat(title, "-- genes:", nrow(m), "\n") 

  # cap the LFC at 3 for visualising the bulk of genes so the extreme genes don't dominante the distance calculations
  m_clip <- pmax(pmin(m, value_range), -value_range)
  # impute any missing values for an ortholog (NAs) using that gene's own mean 
  m_imp  <- t(apply(m_clip, 1, function(x) { x[is.na(x)] <- mean(x, na.rm = TRUE); x }))
  # use NA as fallback where every value is NA
  m_imp[is.nan(m_imp)] <- 0
  
  safe_cor <- function(x) { cr <- cor(x, use = "complete.obs"); cr[is.na(cr)] <- 0; cr }
  # clusters genes based on correlation between gene rows
  row_clust <- hclust(as.dist(1 - safe_cor(t(m_imp))), method = "ward.D2")
  # clusters columns based on correlation between overall gene-level pattern
  col_clust <- hclust(as.dist(1 - safe_cor(m_imp)),    method = "ward.D2")
  # in both cases: correlation is converted to a distance (1 - correlation)
  
  # add colours to identify the LFC, lineage, tissue
  col_fun <- colorRamp2(c(-value_range, 0, value_range), c("#B2182B", "white", "#2166AC"))
  lineage <- sub("_(Legs|Ovary)$", "", colnames(m))
  tissue  <- sub(".*_", "", colnames(m))
  
  ann <- HeatmapAnnotation(
    Lineage = lineage, Tissue = tissue,
    col = list(
      Lineage = c(AXG = "#CC79A7", AXP_WB = "#009E73", AXI_WB = "#E69F00",
                  AXI_PG = "#56B4E9", AXX_WB = "#000000"),
      Tissue  = c(Legs = "#999999", Ovary = "#F0E442")
    ))
  
  ht <- Heatmap(m_clip, name = "log2FC", col = col_fun, na_col = "grey85",
                cluster_rows = row_clust, cluster_columns = col_clust,
                show_row_names = show_rownames, show_column_names = TRUE,
                top_annotation = ann, column_title = title,
                row_names_gp = gpar(fontsize = 6), column_names_gp = gpar(fontsize = 9),
                use_raster = TRUE, raster_quality = 5)
  
  gg <- as.ggplot(grid.grabExpr(draw(ht)))
  ggsave(file.path(OUT_HM, filename), plot = gg, width = plot_width, height = plot_height,
         device = cairo_pdf, limitsize = FALSE)
  invisible(ht)
}

draw_heb_heatmap_bytissue(lfc_mat_5pop_bytissue, rownames(lfc_mat_5pop_bytissue),
                          title = "HEB across 5 populations using common ortholog set (n = 4530)",
                          filename = "heatmap_5pop_bytissue_common_OGs.pdf",
                          show_rownames = FALSE)




# 13. PCA using HEB signal ------------------------------------------------


# get_vst_log2fc_matrix, merge_lfc_matrices unchanged — reused as-is

get_vst_log2fc_matrix <- function(dds_obj, hap_ref, hap_test, lineage_label) {
  vst     <- varianceStabilizingTransformation(dds_obj, blind = FALSE)
  vst_mat <- assay(vst)
  
  all_samples <- colnames(vst_mat)
  rep_ids     <- unique(gsub("_(A1|A3|B1|A|B)$", "", all_samples))
  
  lfc_list <- lapply(rep_ids, function(rep_id) {
    col_ref  <- grep(paste0(rep_id, "_", hap_ref,  "$"), all_samples, value = TRUE)
    col_test <- grep(paste0(rep_id, "_", hap_test, "$"), all_samples, value = TRUE)
    if (length(col_ref) == 0 || length(col_test) == 0) return(NULL)
    vst_mat[, col_test] - vst_mat[, col_ref]
  })
  names(lfc_list) <- rep_ids
  
  lfc_list <- Filter(Negate(is.null), lfc_list)
  lfc_mat  <- do.call(cbind, lfc_list)
  colnames(lfc_mat) <- paste0(lineage_label, ".", names(lfc_list))
  lfc_mat
}

merge_lfc_matrices <- function(mat_list) {
  common_ogs <- Reduce(intersect, lapply(mat_list, rownames))
  cat("Common OGs for PCA:", length(common_ogs), "\n")
  merged <- do.call(cbind, lapply(mat_list, function(m) m[common_ogs, ]))
  t(merged)
}


# -- Build VST log2FC matrices, now including AXX_WB (A1 vs A3) -------------

lfc_axg_legs    <- get_vst_log2fc_matrix(axg_vcf_legs$dds,    "A1", "B",  "AXG")
lfc_axp_WB_legs <- get_vst_log2fc_matrix(axp_WB_vcf_legs$dds, "A1", "B",  "AXP_WB")
lfc_axi_WB_legs <- get_vst_log2fc_matrix(axi_WB_vcf_legs$dds, "A",  "B1", "AXI_WB")
lfc_axi_PG_legs <- get_vst_log2fc_matrix(axi_PG_vcf_legs$dds, "A",  "B1", "AXI_PG")
lfc_axx_WB_legs <- get_vst_log2fc_matrix(axx_WB_vcf_legs$dds, "A3", "A1", "AXX_WB")   # NEW

lfc_axg_ovary    <- get_vst_log2fc_matrix(axg_vcf_ovary$dds,    "A1", "B",  "AXG")
lfc_axp_WB_ovary <- get_vst_log2fc_matrix(axp_WB_vcf_ovary$dds, "A1", "B",  "AXP_WB")
lfc_axi_WB_ovary <- get_vst_log2fc_matrix(axi_WB_vcf_ovary$dds, "A",  "B1", "AXI_WB")
lfc_axi_PG_ovary <- get_vst_log2fc_matrix(axi_PG_vcf_ovary$dds, "A",  "B1", "AXI_PG")
lfc_axx_WB_ovary <- get_vst_log2fc_matrix(axx_WB_vcf_ovary$dds, "A3", "A1", "AXX_WB")   # NEW


# -- Merge to common OGs, per tissue -----------------------------------------

lfc_legs_mat  <- merge_lfc_matrices(list(lfc_axg_legs, lfc_axp_WB_legs,
                                         lfc_axi_WB_legs, lfc_axi_PG_legs, lfc_axx_WB_legs))
lfc_ovary_mat <- merge_lfc_matrices(list(lfc_axg_ovary, lfc_axp_WB_ovary,
                                         lfc_axi_WB_ovary, lfc_axi_PG_ovary, lfc_axx_WB_ovary))

# Filter low-variance OGs
lfc_legs_mat  <- lfc_legs_mat[,  apply(lfc_legs_mat,  2, var) > 0.01]
lfc_ovary_mat <- lfc_ovary_mat[, apply(lfc_ovary_mat, 2, var) > 0.01]

cat("Legs PCA matrix: ",  nrow(lfc_legs_mat),  "replicates x", ncol(lfc_legs_mat),  "OGs\n")
cat("Ovary PCA matrix:", nrow(lfc_ovary_mat), "replicates x", ncol(lfc_ovary_mat), "OGs\n")


# -- Run PCA ------------------------------------------------------------------

pca_legs  <- PCA(lfc_legs_mat,  scale.unit = TRUE, ncp = 5, graph = FALSE)
pca_ovary <- PCA(lfc_ovary_mat, scale.unit = TRUE, ncp = 5, graph = FALSE)

# -- Metadata + plotting helper (lineage list extended with AXX_WB) ----------

make_meta <- function(mat) {
  data.frame(
    sample  = rownames(mat),
    lineage = case_when(
      str_detect(rownames(mat), "AXP_WB") ~ "AXP_WB",
      str_detect(rownames(mat), "AXI_PG") ~ "AXI_PG",
      str_detect(rownames(mat), "AXI_WB") ~ "AXI_WB",
      str_detect(rownames(mat), "AXX_WB") ~ "AXX_WB",
      str_detect(rownames(mat), "AXG")    ~ "AXG"
    )
  )
}

lineage_colors <- c(AXG = "#CC79A7", AXP_WB = "#009E73", AXI_WB = "#E69F00",
                    AXI_PG = "#56B4E9", AXX_WB = "#000000")

plot_pca_heb <- function(pca_obj, mat, title) {
  meta <- make_meta(mat)
  var  <- round(get_eig(pca_obj)[1:2, "variance.percent"], 1)
  as.data.frame(pca_obj$ind$coord) %>%
    rownames_to_column("sample") %>%
    mutate(lineage = meta$lineage) %>%
    ggplot(aes(x = Dim.1, y = Dim.2, colour = lineage)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
    geom_point(size = 3, shape = 19) +
    geom_text_repel(aes(label = str_extract(sample, "[^.]+$")), size = 2.5, max.overlaps = 20) +
    scale_colour_manual(values = lineage_colors) +
    labs(title = title, x = paste0("Dim1 (", var[1], "%)"), y = paste0("Dim2 (", var[2], "%)"),
         colour = "Lineage") +
    theme_classic(base_size = 13)
}

p_pca_legs  <- plot_pca_heb(pca_legs,  lfc_legs_mat,  "PCA of HEB profiles - Legs (5 populations)")
p_pca_ovary <- plot_pca_heb(pca_ovary, lfc_ovary_mat, "PCA of HEB profiles - Ovary (5 populations)")

p_pca_legs
p_pca_ovary

pdf(file.path(OUT_PCA, "PCA_HEB_VST_legs_5pop.pdf"),  width = 9, height = 7); print(p_pca_legs);  dev.off()
pdf(file.path(OUT_PCA, "PCA_HEB_VST_ovary_5pop.pdf"), width = 9, height = 7); print(p_pca_ovary); dev.off()


# -- Legs + Ovary combined ----------------------------------------------------

rownames(lfc_legs_mat)  <- paste0(rownames(lfc_legs_mat),  ".legs")
rownames(lfc_ovary_mat) <- paste0(rownames(lfc_ovary_mat), ".ovary")

common_ogs <- intersect(colnames(lfc_legs_mat), colnames(lfc_ovary_mat))
cat("Common OGs between legs and ovary:", length(common_ogs), "\n")

lfc_combined_mat <- rbind(lfc_legs_mat[, common_ogs], lfc_ovary_mat[, common_ogs])
lfc_combined_mat <- lfc_combined_mat[, apply(lfc_combined_mat, 2, var) > 0.01]
cat("Combined matrix:", nrow(lfc_combined_mat), "replicates x", ncol(lfc_combined_mat), "OGs\n")

pca_combined <- PCA(lfc_combined_mat, scale.unit = TRUE, ncp = 5, graph = FALSE)

meta_combined <- data.frame(
  sample  = rownames(lfc_combined_mat),
  lineage = case_when(
    str_detect(rownames(lfc_combined_mat), "AXP_WB") ~ "AXP_WB",
    str_detect(rownames(lfc_combined_mat), "AXI_PG") ~ "AXI_PG",
    str_detect(rownames(lfc_combined_mat), "AXI_WB") ~ "AXI_WB",
    str_detect(rownames(lfc_combined_mat), "AXX_WB") ~ "AXX_WB",
    str_detect(rownames(lfc_combined_mat), "AXG")    ~ "AXG"
  ),
  tissue = case_when(
    str_detect(rownames(lfc_combined_mat), "\\.legs$")  ~ "Legs",
    str_detect(rownames(lfc_combined_mat), "\\.ovary$") ~ "Ovary"
  )
)

var_combined <- round(get_eig(pca_combined)[1:2, "variance.percent"], 1)

p_pca_combined <- as.data.frame(pca_combined$ind$coord) %>%
  rownames_to_column("sample") %>%
  mutate(lineage = meta_combined$lineage, tissue = meta_combined$tissue) %>%
  ggplot(aes(x = Dim.1, y = Dim.2, colour = lineage, shape = tissue)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  geom_point(size = 3, alpha = 0.8) +
  geom_text_repel(aes(label = str_extract(sample, "(?<=\\.)[^.]+(?=\\.(legs|ovary))")),
                  size = 2.5, max.overlaps = 20) +
  scale_shape_manual(values = c(Legs = 17, Ovary = 19)) +
  scale_colour_manual(values = lineage_colors) +
  labs(title = "PCA of HEB profiles - Legs and Ovary (5 populations)",
       x = paste0("Dim1 (", var_combined[1], "%)"), y = paste0("Dim2 (", var_combined[2], "%)"),
       colour = "Lineage", shape = "Tissue") +
  theme_classic(base_size = 13)

p_pca_combined
pdf(file.path(OUT_PCA, "PCA_HEB_VST_combined_5pop.pdf"), width = 10, height = 7)
print(p_pca_combined)
dev.off()























