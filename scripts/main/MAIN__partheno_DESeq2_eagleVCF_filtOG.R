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
library(ComplexHeatmap)
library(circlize)
library(ggplotify)
library(cluster)
setwd("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC")

# Output directories
OUT_QC      <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/2_commonOrtho_paj0.5_min10counts/qc_plots"
OUT_DESEQ2  <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/2_commonOrtho_paj0.5_min10counts"
OUT_PCA     <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/2_commonOrtho_paj0.5_min10counts/pca_plots"
OUT_GO      <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/2_commonOrtho_paj0.5_min10counts/GO_analysis/clusterProfiler"
EGGNOG_DIR  <- "/nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/eggnog_whole_genomes"
OUT_HM      <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/2_commonOrtho_paj0.5_min10counts/heatmaps"

for (d in c(OUT_QC, OUT_DESEQ2, OUT_PCA, OUT_GO)) {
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


# 4. Load single-copy orthologs between AXP, AXG, AXI ------------------------------

sco <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/orthofinder/results/Results_May02/Orthogroups/SCO_axg_axp_axi_allhaps.tsv",
                  delim = "\t") %>%
  as.data.frame() %>%
  mutate(across(-Orthogroup, ~str_remove(.x, "\\.t\\d+$")))

cat("SCO dimensions:", dim(sco), "\n") #8807
colnames(sco)


# 5. Subset counts to SCO genes ---------------------------------------------------

# Define sample cols
axg_sample_cols    <- grep("^AXG-",     colnames(axg_A1_vcf_counts),    value = TRUE)
axp_WB_sample_cols <- grep("^AXP-WB-",  colnames(axp_A1_vcf_counts),    value = TRUE)
axi_WB_sample_cols <- grep("^AXI-WB-",  colnames(axi_WB_A_vcf_counts),  value = TRUE)
axi_PG_sample_cols <- grep("^AXI-PG-",  colnames(axi_PG_A_vcf_counts),  value = TRUE)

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

cat("Rows per sco df:\n")
sapply(list(axg_A1_sco, axg_B_sco,
            axp_A1_WB_sco, axp_B_WB_sco,
            axi_WB_A_sco, axi_WB_B1_sco,
            axi_PG_A_sco, axi_PG_B1_sco), nrow)
# 8592 7779 8495 8594 8598 8587 8598 8587


# 6. Filter to common orthogroups -----------------------------------------------

common_ogs_vcf <- Reduce(intersect, list(
  axg_A1_sco$Orthogroup,    axg_B_sco$Orthogroup,
  axp_A1_WB_sco$Orthogroup, axp_B_WB_sco$Orthogroup,
  axi_WB_A_sco$Orthogroup,  axi_WB_B1_sco$Orthogroup,
  axi_PG_A_sco$Orthogroup,  axi_PG_B1_sco$Orthogroup
))
cat("Common SCO orthogroups AXG + AXP_WB + AXI:", length(common_ogs_vcf), "\n") #7526
#writeLines(common_ogs_vcf, file.path(OUT_DESEQ2,"common_ogs_vcf_unfilteredOG.txt"))


# 7. Filter OGs flagged as non-monophyletic in gene trees -----------------------

og_remove <- readLines("/nesi/nobackup/ga02470/gene_trees/rephasing_HEB_OGgenes/OGs_to_remove_from_DESeq2.txt")
og_remove <- og_remove[og_remove != ""]  # drop any blank lines

length(og_remove)
# 998

cat("OGs before phylo filter:", length(common_ogs_vcf), "\n")
common_ogs_vcf <- common_ogs_vcf[!common_ogs_vcf %in% og_remove]
cat("OGs after phylo filter: ", length(common_ogs_vcf), "\n") #6,528

#saveRDS(common_ogs_vcf, file.path(OUT_DESEQ2, "common_ogs_vcf_filtOG.rds"))
#writeLines(common_ogs_vcf, file.path(OUT_DESEQ2,"common_ogs_vcf_filtOG.txt"))

#common_ogs_vcf <- readRDS(file.path(OUT_DESEQ2, "common_ogs_vcf_filtOG.rds"))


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

# Verify orthogroup order matches across haplotypes
all(axg_A1_sco$Orthogroup    == axg_B_sco$Orthogroup)
all(axp_A1_WB_sco$Orthogroup == axp_B_WB_sco$Orthogroup)
all(axi_WB_A_sco$Orthogroup  == axi_WB_B1_sco$Orthogroup)
all(axi_PG_A_sco$Orthogroup  == axi_PG_B1_sco$Orthogroup)


# 8. Split by tissue, add haplotype suffixes ---------------------------------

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

axg_mats <- prepare_tissue_mats(axg_A1_sco_mat, axg_B_sco_mat,
                                "A1", "B",  "AXG-AB-L", "AXG-AB-O")
axp_WB_mats <- prepare_tissue_mats(axp_A1_WB_sco_mat, axp_B_WB_sco_mat,
                                   "A1", "B",  "AXP-WB-L", "AXP-WB-O")
axi_WB_mats <- prepare_tissue_mats(axi_WB_A_sco_mat,  axi_WB_B1_sco_mat,
                                   "A",  "B1", "AXI-WB-L", "AXI-WB-O")
axi_PG_mats <- prepare_tissue_mats(axi_PG_A_sco_mat,  axi_PG_B1_sco_mat,
                                   "A",  "B1", "AXI-PG-L", "AXI-PG-O")



# 9. DISCONTINUED Remove outlier samples -----------------------------------------------
# Flag anything with size factor < 0.4 or > 3.0 as suspect
##sample size_factor haplotype lineage tissue
##AXP-WB-L-1_B   AXP-WB-L-1_B   0.3352928         B  AXP_WB   legs
##AXI-WB-L-1_A   AXI-WB-L-1_A   0.3475755         A  AXI_WB   legs
##AXP-WB-L-4_A1 AXP-WB-L-4_A1   4.0455772        A1  AXP_WB   legs

#SAMPLES_TO_REMOVE <- c("AXI-WB-L-1")

remove_samples <- function(mat, samples) {
  # Strip haplotype suffix from colnames before matching
  # e.g. "AXI-WB-L-1_A" -> "AXI-WB-L-1"
  keep <- !gsub("_(A1|B1|A|B)$", "", colnames(mat)) %in% samples
  cat("  Removed:", sum(!keep), "| Kept:", sum(keep), "\n")
  mat[, keep, drop = FALSE]
}

#cat("AXI-WB legs:\n");  axi_WB_mats$legs <- remove_samples(axi_WB_mats$legs, SAMPLES_TO_REMOVE)
#cat("AXI-WB ovary:\n");  axi_WB_mats$ovary <- remove_samples(axi_WB_mats$ovary, SAMPLES_TO_REMOVE)
#cat("AXP-WB legs:\n");  axp_WB_mats$legs <- remove_samples(axp_WB_mats$legs, SAMPLES_TO_REMOVE)

# Verify final sample counts
#cat("\nFinal sample counts after outlier removal:\n")
cat("AXG    legs:", ncol(axg_mats$legs),     "| ovary:", ncol(axg_mats$ovary),     "\n")
cat("AXP-WB legs:", ncol(axp_WB_mats$legs),  "| ovary:", ncol(axp_WB_mats$ovary),  "\n")
cat("AXI-WB legs:", ncol(axi_WB_mats$legs),  "| ovary:", ncol(axi_WB_mats$ovary),  "\n")
cat("AXI-PG legs:", ncol(axi_PG_mats$legs),  "| ovary:", ncol(axi_PG_mats$ovary),  "\n")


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


# 11. DESeq2 (padj0.5, min10 counts) --------------------------------------------------------------

run_deseq2_default_padj <- function(counts_matrix, col_data, hap_ref, hap_test,
                                    design_formula, output_prefix = NULL,
                                    output_dir = "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/2_commonOrtho_paj0.5_min10counts") {
  
  dds <- DESeqDataSetFromMatrix(counts_matrix, col_data, design = as.formula(design_formula))
  dds$haplotype <- relevel(dds$haplotype, ref = hap_ref)
  
  # Pre-filter: DESeq2 vignette-recommended per-sample filter
  # (Love, Huber & Anders, "Analyzing RNA-seq data with DESeq2", Bioconductor)
  # keeps genes with >= 10 counts in at least smallestGroupSize samples,
  # rather than a pooled total across all samples combined. smallestGroupSize
  # is set to the size of the smaller haplotype group for this comparison.
  group_sizes <- table(col_data$haplotype)
  smallestGroupSize <- min(group_sizes)
  cat("Haplotype group sizes:", paste(names(group_sizes), group_sizes, collapse = ", "), "\n")
  cat("smallestGroupSize used for filtering:", smallestGroupSize, "\n")
  
  keep <- rowSums(counts(dds) >= 10) >= smallestGroupSize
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
    total              = total,
    n_sig              = n_sig,
    pct_sig            = pct_sig,
    smallestGroupSize  = smallestGroupSize,
    haplotype_test     = hap_test,
    haplotype_ref      = hap_ref,
    n_test_dominant    = n_test_dom,
    n_ref_dominant     = n_ref_dom,
    pct_test_dominant  = pct_test_dom,
    pct_ref_dominant   = pct_ref_dom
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

# AXG
axg_vcf_legs <- run_deseq2_default_padj(
  counts_matrix  = axg_mats$legs,
  col_data       = axg_col_data_legs,
  hap_ref        = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axg_vcf_legs")

axg_vcf_ovary <- run_deseq2_default_padj(
  counts_matrix  = axg_mats$ovary,
  col_data       = axg_col_data_ovary,
  hap_ref        = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axg_vcf_ovary")

# AXP-WB
axp_WB_vcf_legs <- run_deseq2_default_padj(
  counts_matrix  = axp_WB_mats$legs,
  col_data       = axp_WB_col_data_legs,
  hap_ref        = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axp_WB_vcf_legs")

axp_WB_vcf_ovary <- run_deseq2_default_padj(
  counts_matrix  = axp_WB_mats$ovary,
  col_data       = axp_WB_col_data_ovary,
  hap_ref        = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axp_WB_vcf_ovary")

# AXI
axi_WB_vcf_legs <- run_deseq2_default_padj(
  counts_matrix  = axi_WB_mats$legs,
  col_data       = axi_WB_col_data_legs,
  hap_ref        = "B1", hap_test = "A",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axi_WB_vcf_legs")

axi_WB_vcf_ovary <- run_deseq2_default_padj(
  counts_matrix  = axi_WB_mats$ovary,
  col_data       = axi_WB_col_data_ovary,
  hap_ref        = "B1", hap_test = "A",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axi_WB_vcf_ovary")

axi_PG_vcf_legs <- run_deseq2_default_padj(
  counts_matrix  = axi_PG_mats$legs,
  col_data       = axi_PG_col_data_legs,
  hap_ref        = "B1", hap_test = "A",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axi_PG_vcf_legs")

axi_PG_vcf_ovary <- run_deseq2_default_padj(
  counts_matrix  = axi_PG_mats$ovary,
  col_data       = axi_PG_col_data_ovary,
  hap_ref        = "B1", hap_test = "A",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axi_PG_vcf_ovary")


# Sanity check with dispersion plots

pdf("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/2_commonOrtho_paj0.5_min10counts/dispersion_plots.pdf",
    width = 20, height = 8)
par(mfrow = c(2, 4))   # 2 rows × 5 cols = 10 slots

# Top row: legs
plotDispEsts(axg_vcf_legs$dds,    main = "AXG legs")
plotDispEsts(axp_WB_vcf_legs$dds, main = "AXP WB legs")
plotDispEsts(axi_WB_vcf_legs$dds, main = "AXI WB legs")
plotDispEsts(axi_PG_vcf_legs$dds, main = "AXI PG legs")

# Bottom row: ovary
plotDispEsts(axg_vcf_ovary$dds,    main = "AXG ovary")
plotDispEsts(axp_WB_vcf_ovary$dds, main = "AXP WB ovary")
plotDispEsts(axi_WB_vcf_ovary$dds, main = "AXI WB ovary")
plotDispEsts(axi_PG_vcf_ovary$dds, main = "AXI PG ovary")

par(mfrow = c(1, 1))
dev.off()


# Save DESeq2 results

saveRDS(axg_vcf_legs,  file.path(OUT_DESEQ2, "axg_vcf_legs_full.rds"))
saveRDS(axg_vcf_ovary, file.path(OUT_DESEQ2, "axg_vcf_ovary_full.rds"))
saveRDS(axp_WB_vcf_legs,  file.path(OUT_DESEQ2, "axp_WB_vcf_legs_full.rds"))
saveRDS(axp_WB_vcf_ovary, file.path(OUT_DESEQ2, "axp_WB_vcf_ovary_full.rds"))
saveRDS(axi_WB_vcf_legs,  file.path(OUT_DESEQ2, "axi_WB_vcf_legs_full.rds"))
saveRDS(axi_WB_vcf_ovary, file.path(OUT_DESEQ2, "axi_WB_vcf_ovary_full.rds"))
saveRDS(axi_PG_vcf_legs,  file.path(OUT_DESEQ2, "axi_PG_vcf_legs_full.rds"))
saveRDS(axi_PG_vcf_ovary, file.path(OUT_DESEQ2, "axi_PG_vcf_ovary_full.rds"))





# 12. Volcano plots -------------------------------------------------------

plot_volcano_padj <- function(deseq2_obj, name) {
  
  hap_test <- deseq2_obj$dominance_summary$haplotype_test
  hap_ref  <- deseq2_obj$dominance_summary$haplotype_ref
  
  df <- deseq2_obj$res_df %>%
    filter(!is.na(padj), !is.na(log2FoldChange)) %>%
    mutate(neg_log10_padj = -log10(padj))  # removed pmin cap
  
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
    labs(title    = gsub("_deseq2_", " ", name),
         subtitle = paste0("total = ", nrow(df),
                           " | sig (padj0.05) = ", n_test + n_ref,
                           " | nondominant = ", n_non),
         x        = paste0("log2FC (", hap_test, " / ", hap_ref, ")"),
         y        = "-log10(padj)",
         colour   = NULL) +
    theme_classic(base_size = 11) +
    theme(legend.position = "none",
          plot.subtitle   = element_text(size = 8))
}

p_axg_legs     <- plot_volcano_padj(axg_vcf_legs,     "axg_vcf_legs")
p_axg_ovary    <- plot_volcano_padj(axg_vcf_ovary,    "axg_vcf_ovary")
p_axp_WB_legs  <- plot_volcano_padj(axp_WB_vcf_legs,  "axp_WB_vcf_legs")
p_axp_WB_ovary <- plot_volcano_padj(axp_WB_vcf_ovary, "axp_WB_vcf_ovary")
p_axi_WB_legs  <- plot_volcano_padj(axi_WB_vcf_legs,  "axi_WB_vcf_legs")
p_axi_WB_ovary <- plot_volcano_padj(axi_WB_vcf_ovary, "axi_WB_vcf_ovary")
p_axi_PG_legs  <- plot_volcano_padj(axi_PG_vcf_legs,  "axi_PG_vcf_legs")
p_axi_PG_ovary <- plot_volcano_padj(axi_PG_vcf_ovary, "axi_PG_vcf_ovary")

library(patchwork)

(p_axg_legs  | p_axp_WB_legs  | p_axi_WB_legs  | p_axi_PG_legs) /
  (p_axg_ovary | p_axp_WB_ovary | p_axi_WB_ovary | p_axi_PG_ovary) /
  (plot_spacer() | plot_spacer() | plot_spacer() | plot_spacer()) +
  plot_annotation(
    title    = "Eagle-VCF DESeq2 - A vs B haplotype",
    subtitle = "Legs (top) | Ovary (bottom) ",
    theme    = theme(plot.title    = element_text(size = 13, face = "bold"),
                     plot.subtitle = element_text(size = 10))
  )

ggsave("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/2_commonOrtho_paj0.5_min10counts/volcano_2x4.pdf",
       width = 20, height = 15)


# 13. Upset plot for shared HEB genes (all 5 pops) -------------------------------------

# Define datasets
datasets_legs <- list(
  axg_legs    = axg_vcf_legs$res_df,
  axp_WB_legs = axp_WB_vcf_legs$res_df,
  axi_WB_legs = axi_WB_vcf_legs$res_df,
  axi_PG_legs = axi_PG_vcf_legs$res_df
)

datasets_ovary <- list(
  axg_ovary    = axg_vcf_ovary$res_df,
  axp_WB_ovary = axp_WB_vcf_ovary$res_df,
  axi_WB_ovary = axi_WB_vcf_ovary$res_df,
  axi_PG_ovary = axi_PG_vcf_ovary$res_df
)

# Standardize dominance labels
standardise_dominance <- function(res_df) {
  res_df %>%
    mutate(dominance = case_when(
      grepl("^A", dominance) ~ "A_dominant",
      grepl("^B", dominance) ~ "B_dominant",
      TRUE ~ "Nondominant"
    ))
}

# Extract dominant orthologs
get_dominant_sets <- function(datasets, dominance_type) {
  lapply(datasets, function(df) {
    df <- standardise_dominance(df)
    df$Orthogroup[df$dominance == dominance_type]
  })
}

# Build binary membership matrix
make_combined_mat <- function(dominance_type) {
  sets_legs  <- get_dominant_sets(datasets_legs,  dominance_type)
  sets_ovary <- get_dominant_sets(datasets_ovary, dominance_type)
  combined   <- c(sets_legs, sets_ovary)
  names(combined) <- c(names(datasets_legs), names(datasets_ovary))
  fromList(combined)
}

A_mat <- make_combined_mat("A_dominant")
B_mat <- make_combined_mat("B_dominant")

cat("A_dominant orthogroups per set:\n")
print(colSums(A_mat))
cat("\nB_dominant orthogroups per set:\n")
print(colSums(B_mat))

# Plot ----

## Readable set labels ----
set_labels <- c(
  axp_WB_legs  = "AXP legs",
  axp_WB_ovary = "AXP ovary",
  axg_legs     = "AXG legs",
  axg_ovary    = "AXG ovary",
  axi_WB_legs  = "AXI-WB legs",
  axi_WB_ovary = "AXI-WB ovary",
  axi_PG_legs  = "AXI-PG legs",
  axi_PG_ovary = "AXI-PG ovary"
)

relabel_mat <- function(mat) {
  colnames(mat) <- set_labels[colnames(mat)]
  mat
}

A_mat_lab <- relabel_mat(A_mat)
B_mat_lab <- relabel_mat(B_mat)

## Set order (top to bottom) ----
# UpSetR draws the first set at the bottom, so reverse to read top-down
set_order <- rev(unname(set_labels))

## Plot function ----
plot_upset <- function(mat, sets_label = "Total orthogroups") {
  upset(
    mat,
    sets            = set_order,
    keep.order      = TRUE,
    order.by        = "freq",
    decreasing      = TRUE,
    mb.ratio        = c(0.6, 0.4),
    text.scale      = c(2, 1.8, 1.8, 1.6, 2, 1.8),
    point.size      = 3,
    line.size       = 1,
    mainbar.y.label = "Intersection size",
    sets.x.label    = sets_label
  )
}

## Save ----
pdf(file.path(OUT_DESEQ2, "upset_HEB_A_biased.pdf"), width = 16, height = 9, onefile = FALSE)
plot_upset(A_mat_lab, sets_label = "A-biased orthologs")
dev.off()

pdf(file.path(OUT_DESEQ2, "upset_HEB_B_biased.pdf"), width = 16, height = 9, onefile = FALSE)
plot_upset(B_mat_lab, sets_label = "B-biased orthologs")
dev.off()


# 14. Test for balanced HEB (A vs B) -------------------------------------
# Null hypothesis: among HEB genes, A-biased and B-biased occur 1:1.
# Non-significant result = balanced HEB (no preferred subgenome).

## Collect DESeq2 results
res_list <- list(
  AXG_legs     = axg_vcf_legs$res_df,
  AXG_ovary    = axg_vcf_ovary$res_df,
  AXP_WB_legs  = axp_WB_vcf_legs$res_df,
  AXP_WB_ovary = axp_WB_vcf_ovary$res_df,
  AXI_WB_legs  = axi_WB_vcf_legs$res_df,
  AXI_WB_ovary = axi_WB_vcf_ovary$res_df,
  AXI_PG_legs  = axi_PG_vcf_legs$res_df,
  AXI_PG_ovary = axi_PG_vcf_ovary$res_df
)

## Count A- and B-biased orthologs per population x tissue

heb_counts <- imap_dfr(res_list, function(df, nm) {
  d <- standardise_dominance(df)
  tibble(
    group    = nm,
    n_tested = nrow(d),
    n_A      = sum(d$dominance == "A_dominant"),
    n_B      = sum(d$dominance == "B_dominant")
  )
}) %>%
  mutate(
    Population = str_remove(group, "_legs$|_ovary$"),
    Tissue     = if_else(str_detect(group, "_legs$"), "Legs", "Ovary"),
    n_HEB      = n_A + n_B
  )

heb_counts

# Chi-square test for balanced HEB (A vs B)

heb_counts$Chisq <- sapply(1:nrow(heb_counts), function(i) chisq.test(c(heb_counts$n_A[i], heb_counts$n_B[i]))$statistic)
heb_counts$P     <- sapply(1:nrow(heb_counts), function(i) chisq.test(c(heb_counts$n_A[i], heb_counts$n_B[i]))$p.value)

## BH correction for 8 tests 
heb_counts$P_BH <- p.adjust(heb_counts$P, method = "BH")

heb_counts

## Save

write.csv(heb_counts,
          file.path(OUT_DESEQ2, "HEB_chisq_AvsB.csv"),
          row.names = FALSE)


# Chi-square test for ploidy effect on HEB 

heb_counts$n_unbiased <- heb_counts$n_tested - heb_counts$n_HEB

## AXI_PG (2n) vs each triploid, per tissue
ploidy_test <- expand.grid(Triploid = c("AXG", "AXP_WB", "AXI_WB"),
                           Tissue   = c("Legs", "Ovary"),
                           stringsAsFactors = FALSE)

for (i in 1:nrow(ploidy_test)) {
  pg  <- heb_counts[heb_counts$Population == "AXI_PG" & heb_counts$Tissue == ploidy_test$Tissue[i], ]
  tri <- heb_counts[heb_counts$Population == ploidy_test$Triploid[i] & heb_counts$Tissue == ploidy_test$Tissue[i], ]
  
  tab  <- rbind(c(pg$n_HEB,  pg$n_unbiased),
                c(tri$n_HEB, tri$n_unbiased))
  test <- chisq.test(tab)
  
  ploidy_test$pct_HEB_2n[i] <- round(100 * pg$n_HEB  / pg$n_tested,  1)
  ploidy_test$pct_HEB_3n[i] <- round(100 * tri$n_HEB / tri$n_tested, 1)
  ploidy_test$Chisq[i]      <- round(test$statistic, 1)
  ploidy_test$P[i]          <- test$p.value
}

## BH correction for 6 tests 
ploidy_test$P_BH <- p.adjust(ploidy_test$P, method = "BH")

ploidy_test

## Save ----
write.csv(ploidy_test,
          file.path(OUT_DESEQ2, "HEB_chisq_ploidy.csv"),
          row.names = FALSE)




# DISCONTINUED -- 14. PCA of HEB signal (all 5 pops) ---------------------------------------------------

# 1. Function to transform count data per replicate for PCA
get_vst_log2fc_matrix <- function(dds_obj, hap_ref, hap_test, lineage_label) {
  
  # Applies variance stabilising transformation (VST) to the normalised counts
  # this will transform raw counts into variance-stabilised scale with noise (NB variance) flattened out
  # this ensures that low count genes don't dominate downstream distance calculation
  vst     <- varianceStabilizingTransformation(dds_obj, blind = FALSE)
  vst_mat <- assay(vst)
  all_samples <- colnames(vst_mat)
  
  # Removes hap suffixes from sample names
  rep_ids <- unique(gsub("_(A1|B1|A|B)$", "", all_samples))
  
  # For each replicate, calculates the vst(A) - vst (B)
  # positive values will be more A-biased, negative values more B-biased
  lfc_list <- lapply(rep_ids, function(rep_id) {
    col_ref  <- grep(paste0(rep_id, "_", hap_ref,  "$"), all_samples, value = TRUE)
    col_test <- grep(paste0(rep_id, "_", hap_test, "$"), all_samples, value = TRUE)
    if (length(col_ref) == 0 || length(col_test) == 0) return(NULL)
    vst_mat[, col_test] - vst_mat[, col_ref]
  })
  names(lfc_list) <- rep_ids
  
  # Remove NULLs (genes showing no variation in HEB among replicates) 
  # and combines all replicates into one matrix per lineage
  lfc_list <- Filter(Negate(is.null), lfc_list)
  lfc_mat  <- do.call(cbind, lfc_list)
  
  # colnames for the matrix are lineage.sample_name
  colnames(lfc_mat) <- paste0(lineage_label, ".", names(lfc_list))
  lfc_mat # returns the matrix
}

# Build VST log2FC matrices
lfc_axg_legs <- get_vst_log2fc_matrix(axg_vcf_legs$dds,    "A1", "B",  "AXG")
lfc_axp_WB_legs <- get_vst_log2fc_matrix(axp_WB_vcf_legs$dds, "A1", "B",  "AXP_WB")
lfc_axi_WB_legs <- get_vst_log2fc_matrix(axi_WB_vcf_legs$dds, "A",  "B1", "AXI_WB")
lfc_axi_PG_legs <- get_vst_log2fc_matrix(axi_PG_vcf_legs$dds, "A",  "B1", "AXI_PG")

lfc_axg_ovary <- get_vst_log2fc_matrix(axg_vcf_ovary$dds,    "A1", "B",  "AXG")
lfc_axp_WB_ovary <- get_vst_log2fc_matrix(axp_WB_vcf_ovary$dds, "A1", "B",  "AXP_WB")
lfc_axi_WB_ovary <- get_vst_log2fc_matrix(axi_WB_vcf_ovary$dds, "A",  "B1", "AXI_WB")
lfc_axi_PG_ovary <- get_vst_log2fc_matrix(axi_PG_vcf_ovary$dds, "A",  "B1", "AXI_PG")


# 2. Function to keep only OG genes shared by all lineages
merge_lfc_matrices <- function(mat_list) {
  
  # Identify common OGs present in all lineages
  common_ogs <- Reduce(intersect, lapply(mat_list, rownames))
  cat("Common OGs for PCA:", length(common_ogs), "\n")
  
  # Merge matrices across the lineages using the common OGs
  merged <- do.call(cbind, lapply(mat_list, function(m) m[common_ogs, ]))
  
  # Transpose matrix so rows are lineage.sample and columns are OGs
  t(merged)
}

lfc_legs_mat  <- merge_lfc_matrices(list(lfc_axg_legs, lfc_axp_WB_legs, 
                                         lfc_axi_WB_legs, lfc_axi_PG_legs)) #4165
lfc_ovary_mat <- merge_lfc_matrices(list(lfc_axg_ovary, lfc_axp_WB_ovary, 
                                         lfc_axi_WB_ovary, lfc_axi_PG_ovary)) #4216

# 3. Filter low-variance OGs
## Remove OGs where the VST log2FC is nearly identical across all replicates (variance < 0.01)
lfc_legs_mat  <- lfc_legs_mat[,  apply(lfc_legs_mat,  2, var) > 0.01]
lfc_ovary_mat <- lfc_ovary_mat[, apply(lfc_ovary_mat, 2, var) > 0.01]

cat("Legs PCA matrix: ",  nrow(lfc_legs_mat),  "replicates ×", ncol(lfc_legs_mat),  "OGs\n") #4060 OGs
cat("Ovary PCA matrix:", nrow(lfc_ovary_mat), "replicates ×", ncol(lfc_ovary_mat), "OGs\n") #2769 OGs


# Run PCA on log2FC matrix with FactoMineR
## scale.unit = TRUE standardises each OG to unit variance before PCA
## ncp = 5 retains the first 5 principal components
pca_legs  <- PCA(lfc_legs_mat,  scale.unit = TRUE, ncp = 5, graph = FALSE)
pca_ovary <- PCA(lfc_ovary_mat, scale.unit = TRUE, ncp = 5, graph = FALSE)

# See PCA coordinates
pca_legs$ind$coord
pca_ovary$ind$coord

# Metadata helper
make_meta <- function(mat) {
  data.frame(
    sample  = rownames(mat),
    lineage = case_when(
      str_detect(rownames(mat), "AXP_WB") ~ "AXP_WB",
      str_detect(rownames(mat), "AXI_PG") ~ "AXI_PG",
      str_detect(rownames(mat), "AXI_WB") ~ "AXI_WB",
      str_detect(rownames(mat), "AXG")    ~ "AXG"
    )
  )
}

# Plot helper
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
    labs(title  = title,
         x      = paste0("Dim1 (", var[1], "%)"),
         y      = paste0("Dim2 (", var[2], "%)"),
         colour = "Lineage") +
    theme_classic(base_size = 13)
}

p_pca_legs  <- plot_pca_heb(pca_legs,  lfc_legs_mat,  "PCA of HEB profiles - Legs")
p_pca_ovary <- plot_pca_heb(pca_ovary, lfc_ovary_mat, "PCA of HEB profiles - Ovary")

p_pca_legs
p_pca_ovary

pdf(file.path(OUT_PCA, "PCA_HEB_VST_legs.pdf"),  width = 9, height = 7); print(p_pca_legs);  dev.off()
pdf(file.path(OUT_PCA, "PCA_HEB_VST_ovary.pdf"), width = 9, height = 7); print(p_pca_ovary); dev.off()


# PLOT FOR LEGS AND OVARIES TOGETHER

# Merge legs and ovary matrices — add tissue suffix to rownames
rownames(lfc_legs_mat)  <- paste0(rownames(lfc_legs_mat),  ".legs")
rownames(lfc_ovary_mat) <- paste0(rownames(lfc_ovary_mat), ".ovary")

# Find common OGs between legs and ovary matrices
common_ogs <- intersect(colnames(lfc_legs_mat), colnames(lfc_ovary_mat))
cat("Common OGs between legs and ovary:", length(common_ogs), "\n") #2596

# Combine into one matrix
lfc_combined_mat <- rbind(
  lfc_legs_mat[,  common_ogs],
  lfc_ovary_mat[, common_ogs]
)

# Filter low variance
lfc_combined_mat <- lfc_combined_mat[, apply(lfc_combined_mat, 2, var) > 0.01]
cat("Combined matrix:", nrow(lfc_combined_mat), "replicates ×",
    ncol(lfc_combined_mat), "OGs\n")

rownames(lfc_combined_mat)
colnames(lfc_combined_mat) %>% head
dim(lfc_combined_mat)  # 37 x 2623
head(lfc_combined_mat[, 1:10])
lfc_combined_mat[1:6, 1:10] 

# Run joint PCA
pca_combined <- PCA(lfc_combined_mat, scale.unit = TRUE, ncp = 5, graph = FALSE)

# Build metadata
meta_combined <- data.frame(
  sample  = rownames(lfc_combined_mat),
  lineage = case_when(
    str_detect(rownames(lfc_combined_mat), "AXP_WB") ~ "AXP_WB",
    str_detect(rownames(lfc_combined_mat), "AXI_PG") ~ "AXI_PG",
    str_detect(rownames(lfc_combined_mat), "AXI_WB") ~ "AXI_WB",
    str_detect(rownames(lfc_combined_mat), "AXG")    ~ "AXG"
  ),
  tissue = case_when(
    str_detect(rownames(lfc_combined_mat), "\\.legs$")  ~ "Legs",
    str_detect(rownames(lfc_combined_mat), "\\.ovary$") ~ "Ovary"
  )
)

# Plot — colour by lineage, shape by tissue
var_combined <- round(get_eig(pca_combined)[1:2, "variance.percent"], 1)

p_pca_combined <- as.data.frame(pca_combined$ind$coord) %>%
  rownames_to_column("sample") %>%
  mutate(lineage = meta_combined$lineage,
         tissue  = meta_combined$tissue) %>%
  ggplot(aes(x = Dim.1, y = Dim.2, colour = lineage, shape = tissue)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  geom_point(size = 3, alpha = 0.8) +
  geom_text_repel(
    aes(label = str_extract(sample, "(?<=\\.)[^.]+(?=\\.(legs|ovary))")),
    size = 2.5, max.overlaps = 20
  ) +
  scale_shape_manual(values = c(Legs = 17, Ovary = 19)) +
  labs(
    title  = "PCA of HEB profiles - Legs and Ovary",
    x      = paste0("Dim1 (", var_combined[1], "%)"),
    y      = paste0("Dim2 (", var_combined[2], "%)"),
    colour = "Lineage",
    shape  = "Tissue"
  ) +
  theme_classic(base_size = 13)

p_pca_combined


pdf(file.path(OUT_PCA, "PCA_HEB_VST_combined.pdf"), width = 10, height = 7)
print(p_pca_combined)
dev.off()



# 15. Extract dominant and background genes for enrichment ----------------

# Load DESeq2 objects

OUT_DIR_VCF <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/2_commonOrtho_paj0.5_min10counts/"

axg_vcf_legs   <- readRDS(file.path(OUT_DIR_VCF, "axg_vcf_legs_full.rds"))
axg_vcf_ovary  <- readRDS(file.path(OUT_DIR_VCF, "axg_vcf_ovary_full.rds"))
axp_WB_vcf_legs   <- readRDS(file.path(OUT_DIR_VCF, "axp_WB_vcf_legs_full.rds"))
axp_WB_vcf_ovary  <- readRDS(file.path(OUT_DIR_VCF, "axp_WB_vcf_ovary_full.rds"))
axi_WB_vcf_legs   <- readRDS(file.path(OUT_DIR_VCF, "axi_WB_vcf_legs_full.rds"))
axi_WB_vcf_ovary  <- readRDS(file.path(OUT_DIR_VCF, "axi_WB_vcf_ovary_full.rds"))
axi_PG_vcf_legs   <- readRDS(file.path(OUT_DIR_VCF, "axi_PG_vcf_legs_full.rds"))
axi_PG_vcf_ovary  <- readRDS(file.path(OUT_DIR_VCF, "axi_PG_vcf_ovary_full.rds"))


## Per lineage and tissue ----

# Extract dominant gene sets
standardise_dominance <- function(res_df) {
  res_df %>%
    mutate(dominance = case_when(
      grepl("^A", dominance) ~ "A_dominant",
      grepl("^B", dominance) ~ "B_dominant",
      TRUE ~ "Nondominant"
    ))
}

get_dom_genes <- function(deseq_obj, dom_type, sco_col) {
  deseq_obj$res_df %>%
    filter(!is.na(padj)) %>%
    standardise_dominance() %>%
    filter(dominance == dom_type) %>%
    pull(Orthogroup) %>%
    # find OG in the SCO table and search its corresponding gene IDs
    { sco[[sco_col]][match(., sco$Orthogroup)] } %>%
    na.omit() %>%
    gsub("\\.t\\d+$", "", .)
}

# AXG
axg_legs_A_genes   <- get_dom_genes(axg_vcf_legs,  "A_dominant", "axg_A1")
axg_legs_B_genes   <- get_dom_genes(axg_vcf_legs,  "B_dominant", "axg_A3_B")
axg_ovary_A_genes  <- get_dom_genes(axg_vcf_ovary, "A_dominant", "axg_A1")
axg_ovary_B_genes  <- get_dom_genes(axg_vcf_ovary, "B_dominant", "axg_A3_B")

# AXP WB
axp_WB_legs_A_genes   <- get_dom_genes(axp_WB_vcf_legs,  "A_dominant", "axp_A1")
axp_WB_legs_B_genes   <- get_dom_genes(axp_WB_vcf_legs,  "B_dominant", "axp_B")
axp_WB_ovary_A_genes  <- get_dom_genes(axp_WB_vcf_ovary, "A_dominant", "axp_A1")
axp_WB_ovary_B_genes  <- get_dom_genes(axp_WB_vcf_ovary, "B_dominant", "axp_B")

# AXI WB
axi_WB_legs_A_genes  <- get_dom_genes(axi_WB_vcf_legs,  "A_dominant", "axi_A")
axi_WB_legs_B_genes  <- get_dom_genes(axi_WB_vcf_legs,  "B_dominant", "axi_B1")
axi_WB_ovary_A_genes <- get_dom_genes(axi_WB_vcf_ovary, "A_dominant", "axi_A")
axi_WB_ovary_B_genes <- get_dom_genes(axi_WB_vcf_ovary, "B_dominant", "axi_B1")

# AXI PG
axi_PG_legs_A_genes  <- get_dom_genes(axi_PG_vcf_legs,  "A_dominant", "axi_A")
axi_PG_legs_B_genes  <- get_dom_genes(axi_PG_vcf_legs,  "B_dominant", "axi_B1")
axi_PG_ovary_A_genes <- get_dom_genes(axi_PG_vcf_ovary, "A_dominant", "axi_A")
axi_PG_ovary_B_genes <- get_dom_genes(axi_PG_vcf_ovary, "B_dominant", "axi_B1")

cat("\nGene set sizes:\n")
cat("AXG legs A:", length(axg_legs_A_genes), "B:", length(axg_legs_B_genes), "\n")
cat("AXG ovary A:", length(axg_ovary_A_genes), "B:", length(axg_ovary_B_genes), "\n")
cat("AXP legs A:", length(axp_WB_legs_A_genes), "B:", length(axp_WB_legs_B_genes), "\n")
cat("AXP ovary A:", length(axp_WB_ovary_A_genes), "B:", length(axp_WB_ovary_B_genes), "\n")
cat("AXI WB legs A:", length(axi_WB_legs_A_genes),"B:", length(axi_WB_legs_B_genes),"\n")
cat("AXI WB ovary A:", length(axi_WB_ovary_A_genes),"B:",length(axi_WB_ovary_B_genes),"\n")
cat("AXI PG legs A:", length(axi_PG_legs_A_genes),"B:", length(axi_PG_legs_B_genes),"\n")
cat("AXI PG ovary A:", length(axi_PG_ovary_A_genes),"B:",length(axi_PG_ovary_B_genes),"\n")


# Build background gene set 
## Using common homoeolog pairs ~7,526 tested across all lineages
## Same OG set, but the gene IDs are different across lineages and haplotypes

background_genes_axg_A1 <- sco %>% filter(Orthogroup %in% common_ogs_vcf) %>% pull(axg_A1)   %>% na.omit() %>% gsub("\\.t\\d+$", "", .)
background_genes_axg_B  <- sco %>% filter(Orthogroup %in% common_ogs_vcf) %>% pull(axg_A3_B) %>% na.omit() %>% gsub("\\.t\\d+$", "", .)
background_genes_axp_A1 <- sco %>% filter(Orthogroup %in% common_ogs_vcf) %>% pull(axp_A1)   %>% na.omit() %>% gsub("\\.t\\d+$", "", .)
background_genes_axp_B  <- sco %>% filter(Orthogroup %in% common_ogs_vcf) %>% pull(axp_B)    %>% na.omit() %>% gsub("\\.t\\d+$", "", .)
background_genes_axi_A  <- sco %>% filter(Orthogroup %in% common_ogs_vcf) %>% pull(axi_A)    %>% na.omit() %>% gsub("\\.t\\d+$", "", .)
background_genes_axi_B1 <- sco %>% filter(Orthogroup %in% common_ogs_vcf) %>% pull(axi_B1)   %>% na.omit() %>% gsub("\\.t\\d+$", "", .)

head(background_genes_axg_A1)

# sanity check: should be 6528 genes
cat("AXG A1:", length(background_genes_axg_A1), "B:", length(background_genes_axg_B),  "\n")
cat("AXP A1:", length(background_genes_axp_A1), "B:", length(background_genes_axp_B),  "\n")
cat("AXI A: ", length(background_genes_axi_A),  "B1:",length(background_genes_axi_B1), "\n")

## Pool A and B dominant genes by tissue ----

## Helper to prefix gene IDs with lineage
prefix_genes <- function(genes, prefix) paste0(prefix, "|", genes)

# LEGS — A dominant
all_A_legs <- unique(c(
  prefix_genes(axg_legs_A_genes, "axg"),
  prefix_genes(axp_WB_legs_A_genes, "axp"),
  prefix_genes(axi_WB_legs_A_genes, "axi"),
  prefix_genes(axi_PG_legs_A_genes, "axi")
))

# LEGS — B dominant
all_B_legs <- unique(c(
  prefix_genes(axg_legs_B_genes,"axg"),
  prefix_genes(axp_WB_legs_B_genes, "axp"),
  prefix_genes(axi_WB_legs_B_genes, "axi"),
  prefix_genes(axi_PG_legs_B_genes, "axi")
))

# OVARY — A dominant
all_A_ovary <- unique(c(
  prefix_genes(axg_ovary_A_genes, "axg"),
  prefix_genes(axp_WB_ovary_A_genes,  "axp"),
  prefix_genes(axi_WB_ovary_A_genes, "axi"),
  prefix_genes(axi_PG_ovary_A_genes, "axi")
))

# OVARY — B dominant
all_B_ovary <- unique(c(
  prefix_genes(axg_ovary_B_genes, "axg"),
  prefix_genes(axp_WB_ovary_B_genes,  "axp"),
  prefix_genes(axi_WB_ovary_B_genes, "axi"),
  prefix_genes(axi_PG_ovary_B_genes, "axi")
))


## Background set per haplotype
background_A_pooled <- unique(c(
  prefix_genes(background_genes_axg_A1, "axg"),
  prefix_genes(background_genes_axp_A1, "axp"),
  prefix_genes(background_genes_axi_A,  "axi")
))
background_B_pooled <- unique(c(
  prefix_genes(background_genes_axg_B,  "axg"),
  prefix_genes(background_genes_axp_B,  "axp"),
  prefix_genes(background_genes_axi_B1, "axi")
))


cat("Pooled set sizes:\n")
cat("Legs  A-dominant:", length(all_A_legs),  " | B-dominant:", length(all_B_legs),  "\n") #Legs  A-dominant: 1009  | B-dominant: 963 
cat("Ovary A-dominant:", length(all_A_ovary), " | B-dominant:", length(all_B_ovary), "\n") #Ovary A-dominant: 1423  | B-dominant: 1380 
cat("Background A:", length(background_A_pooled), " | B:", length(background_B_pooled),    "\n") #Background A: 22578  | B: 22578 



# 16a. GO - per population/dominance/tissue -------------------------------------------------------------------------
# see: https://github.com/dadrasarmin/enrichment_analysis_for_non_model_organism

## Load GO ontology database----------------------------------
# The .obo file contains the full GO database with term IDs, names and relationships

go_obo <- "/nesi/nobackup/ga02470/annotation/go.obo"
if (!file.exists(go_obo)) {
  download.file("https://purl.obolibrary.org/obo/go.obo", go_obo)
}

# prepare the term to name table from the OBO file
ontology <- get_ontology(
  file                    = go_obo,
  propagate_relationships = "is_a",
  extract_tags            = "everything",
  merge_equivalent_terms  = TRUE) #collapse synonymous GO terms

cat("Ontology loaded:", length(ontology$id), "terms\n") #48,332 GO terms
ontology$name %>% head


# Build GO term tables from eggNOG annotations
build_go_tables <- function(emapper_file) {
  eggnog <- read_tsv(emapper_file, comment = "##", col_types = cols()) %>%
    rename(query = `#query`) %>%
    dplyr::select(query, GOs) %>%
    dplyr::filter(GOs != "-") %>%
    separate_rows(GOs, sep = ",") %>% #split GO terms into one row per GO term per gene
    mutate(gene = gsub("\\.t\\d+$", "", query)) %>% #remove transcript id
    dplyr::select(term = GOs, gene) %>%
    distinct() %>%
    drop_na()
  
  # human-readable names for GO terms- col1 is GO term, col2 is human-readable name for that GO term
  term2name <- eggnog %>%
    mutate(name = ontology$name[term]) %>%
    dplyr::select(term, name) %>%
    distinct() %>%
    drop_na() %>%
    filter(!grepl("obsolete", name)) #remove deprecated GO terms
  
  # genes associated with those GO terms- col1 is GO term, col2 is genes annotated with it
  term2gene <- eggnog %>%
    filter(term %in% term2name$term) #keep term2gene and term2name consistent
  
  list(term2gene = term2gene, term2name = term2name)
}

go_axg <- build_go_tables(file.path(EGGNOG_DIR, "axg_annevo_gemoma_combined.emapper.annotations"))
go_axp <- build_go_tables(file.path(EGGNOG_DIR, "axp_annevo_gemoma_combined.emapper.annotations"))
go_axi <- build_go_tables(file.path(EGGNOG_DIR, "axi_annevo_gemoma_combined.emapper.annotations"))
head(go_axg)


## GO analysis
run_ora <- function(genes, background, term2gene, term2name, label) {
  cat("Running ORA:", label, "- n genes:", length(genes), "\n")
  
  # Only run ORA if at least 5 genes in the set
  if (length(genes) < 5) {
    cat("Skipping - too few genes\n")
    return(NULL)
  }
  
  # tests whether GO terms are over represented in each gene set compared to what you'd expect by chance given the background
  enrich <- enricher(
    gene         = genes,
    TERM2GENE    = term2gene,
    TERM2NAME    = term2name,
    universe     = background,
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.2, #FDR threshold on the q-value (a second multiple testing correction via the q-value method)
    pAdjustMethod = "BH",
    minGSSize     = 10,    # min genes in background for a term to be tested
    maxGSSize     = 200   # exclude very broad terms with >200 background genes
  )
  
  if (is.null(enrich) || nrow(enrich@result) == 0) {
    cat("  No enrichment results\n")
    return(NULL)
  }
  
  # Save results
  write.csv(enrich@result,
            file.path(OUT_GO, paste0(label, "_GO_ORA.csv")),
            row.names = FALSE)
  
  # Plot if significant results
  if (any(enrich@result$p.adjust <= 0.05)) {
    p <- dotplot(enrich,
                 x            = "GeneRatio",
                 color        = "p.adjust",
                 orderBy      = "x",
                 showCategory = 100, #show max 100 terms
                 font.size    = 8) +
      ggtitle(paste("GO -", gsub("_", " ", label)))
    
    ggsave(file.path(OUT_GO, paste0(label, "_GO_dotplot.pdf")),
           p, width = 10, height = 8)
    
    cat("  Significant terms:", sum(enrich@result$p.adjust <= 0.05), "\n")
  } else {
    cat("  No significant terms after BH correction\n")
  }
  
  enrich
}


go_results <- list(
  # AXG
  axg_legs_A  = run_ora(axg_legs_A_genes,  background_genes_axg_A1, go_axg$term2gene, go_axg$term2name, "axg_legs_A_dominant"),
  axg_legs_B  = run_ora(axg_legs_B_genes,  background_genes_axg_B,  go_axg$term2gene, go_axg$term2name, "axg_legs_B_dominant"),
  axg_ovary_A = run_ora(axg_ovary_A_genes, background_genes_axg_A1, go_axg$term2gene, go_axg$term2name, "axg_ovary_A_dominant"),
  axg_ovary_B = run_ora(axg_ovary_B_genes, background_genes_axg_B,  go_axg$term2gene, go_axg$term2name, "axg_ovary_B_dominant"),
  
  # AXP WB
  axp_legs_A  = run_ora(axp_WB_legs_A_genes,  background_genes_axp_A1, go_axp$term2gene, go_axp$term2name, "axp_WB_legs_A_dominant"),
  axp_legs_B  = run_ora(axp_WB_legs_B_genes,  background_genes_axp_B,  go_axp$term2gene, go_axp$term2name, "axp_WB_legs_B_dominant"),
  axp_ovary_A = run_ora(axp_WB_ovary_A_genes, background_genes_axp_A1, go_axp$term2gene, go_axp$term2name, "axp_WB_ovary_A_dominant"),
  axp_ovary_B = run_ora(axp_WB_ovary_B_genes, background_genes_axp_B,  go_axp$term2gene, go_axp$term2name, "axp_WB_ovary_B_dominant"),
  
  # AXI WB
  axi_WB_legs_A  = run_ora(axi_WB_legs_A_genes,  background_genes_axi_A,  go_axi$term2gene, go_axi$term2name, "axi_WB_legs_A_dominant"),
  axi_WB_legs_B  = run_ora(axi_WB_legs_B_genes,  background_genes_axi_B1, go_axi$term2gene, go_axi$term2name, "axi_WB_legs_B_dominant"),
  axi_WB_ovary_A = run_ora(axi_WB_ovary_A_genes, background_genes_axi_A,  go_axi$term2gene, go_axi$term2name, "axi_WB_ovary_A_dominant"),
  axi_WB_ovary_B = run_ora(axi_WB_ovary_B_genes, background_genes_axi_B1, go_axi$term2gene, go_axi$term2name, "axi_WB_ovary_B_dominant"),
  
  # AXI PG
  axi_PG_legs_A  = run_ora(axi_PG_legs_A_genes,  background_genes_axi_A,  go_axi$term2gene, go_axi$term2name, "axi_PG_legs_A_dominant"),
  axi_PG_legs_B  = run_ora(axi_PG_legs_B_genes,  background_genes_axi_B1, go_axi$term2gene, go_axi$term2name, "axi_PG_legs_B_dominant"),
  axi_PG_ovary_A = run_ora(axi_PG_ovary_A_genes, background_genes_axi_A,  go_axi$term2gene, go_axi$term2name, "axi_PG_ovary_A_dominant"),
  axi_PG_ovary_B = run_ora(axi_PG_ovary_B_genes, background_genes_axi_B1, go_axi$term2gene, go_axi$term2name, "axi_PG_ovary_B_dominant")
)

# Save and reload results
saveRDS(go_results, file.path(OUT_GO, "go_results_per_lineage.rds"))
go_results <- readRDS(file.path(OUT_GO, "go_results_per_lineage.rds"))


# KEGG analysis

## Build KEGG term2gene from eggNOG
build_kegg_term2gene <- function(emapper_file) {
  read_tsv(emapper_file, comment = "##", col_types = cols()) %>%
    { colnames(.)[1] <- "query"; . } %>%
    dplyr::select(query, KEGG_ko) %>% #extract KEGG_ko from eggnog functional annotations
    dplyr::filter(KEGG_ko != "-", !is.na(KEGG_ko)) %>%
    separate_rows(KEGG_ko, sep = ",") %>%
    mutate(
      gene = gsub("\\.t\\d+$", "", query),
      term = gsub("^ko:", "", KEGG_ko)
    ) %>%
    dplyr::select(term, gene) %>%
    filter(grepl("^K[0-9]{5}$", term)) %>% #keep only valid KEGG terms 
    distinct() %>%
    drop_na()
}

kegg_axg <- build_kegg_term2gene(file.path(EGGNOG_DIR, "axg_annevo_gemoma_combined.emapper.annotations"))
kegg_axp <- build_kegg_term2gene(file.path(EGGNOG_DIR, "axp_annevo_gemoma_combined.emapper.annotations"))
kegg_axi <- build_kegg_term2gene(file.path(EGGNOG_DIR, "axi_annevo_gemoma_combined.emapper.annotations"))

head(kegg_axg)


## KEGG ORA function
run_kegg_ora <- function(genes, background, kegg_term2gene, label, out_dir) {
  
  cat("Running KEGG ORA:", label, "- n genes:", length(genes), "\n")
  if (length(genes) < 5) { cat("Skipping\n"); return(NULL) }
  
  # Convert gene IDs to KO terms list
  interesting_ko <- kegg_term2gene %>% filter(gene %in% genes) %>% pull(term) %>% unique()
  background_ko <- kegg_term2gene %>% filter(gene %in% background) %>% pull(term) %>% unique()
  
  cat("KO terms in genes of interest:", length(interesting_ko), "| background:", length(background_ko), "\n")
  
  # Enrichment analysis
  enrich <- enrichKEGG(
    gene          = interesting_ko,
    organism      = "ko",
    keyType       = "kegg",
    pvalueCutoff  = 0.05,
    pAdjustMethod = "BH",
    universe      = background_ko,
    minGSSize     = 5,
    maxGSSize     = 500,
    qvalueCutoff  = 0.2,
    use_internal_data = FALSE # fetches from KEGG online
  )
  
  if (is.null(enrich) || nrow(enrich@result) == 0) {
    cat("  No results\n"); return(NULL)
  }
  
  write.csv(enrich@result,
            file.path(out_dir, paste0(label, "_KEGG_ORA.csv")),
            row.names = FALSE)
  
  if (any(enrich@result$p.adjust <= 0.05)) {
    p <- dotplot(enrich, x = "GeneRatio", color = "p.adjust",
                 orderBy = "x", showCategory = 30, font.size = 8) +
      ggtitle(paste("KEGG - ", gsub("_", " ", label)))
    ggsave(file.path(out_dir, paste0(label, "_KEGG_dotplot.pdf")),
           p, width = 10, height = 8)
    cat("  Significant KEGG pathways:", sum(enrich@result$p.adjust <= 0.05), "\n")
  }
  
  enrich
}

# Run for all
OUT_KEGG <- file.path(OUT_GO, "../KEGG_per_lineage")
dir.create(OUT_KEGG, showWarnings = FALSE, recursive = TRUE)

kegg_results <- list(
  axg_legs_A    = run_kegg_ora(axg_legs_A_genes,    background_genes_axg_A1, kegg_axg, "axg_legs_A_dominant",    OUT_KEGG),
  axg_legs_B    = run_kegg_ora(axg_legs_B_genes,    background_genes_axg_B,  kegg_axg, "axg_legs_B_dominant",    OUT_KEGG),
  axg_ovary_A   = run_kegg_ora(axg_ovary_A_genes,   background_genes_axg_A1, kegg_axg, "axg_ovary_A_dominant",   OUT_KEGG),
  axg_ovary_B   = run_kegg_ora(axg_ovary_B_genes,   background_genes_axg_B,  kegg_axg, "axg_ovary_B_dominant",   OUT_KEGG),
  axp_legs_A    = run_kegg_ora(axp_WB_legs_A_genes,    background_genes_axp_A1, kegg_axp, "axp_legs_A_dominant",    OUT_KEGG),
  axp_legs_B    = run_kegg_ora(axp_WB_legs_B_genes,    background_genes_axp_B,  kegg_axp, "axp_legs_B_dominant",    OUT_KEGG),
  axp_ovary_A   = run_kegg_ora(axp_WB_ovary_A_genes,   background_genes_axp_A1, kegg_axp, "axp_ovary_A_dominant",   OUT_KEGG),
  axp_ovary_B   = run_kegg_ora(axp_WB_ovary_B_genes,   background_genes_axp_B,  kegg_axp, "axp_ovary_B_dominant",   OUT_KEGG),
  axi_WB_legs_A = run_kegg_ora(axi_WB_legs_A_genes, background_genes_axi_A,  kegg_axi, "axi_WB_legs_A_dominant", OUT_KEGG),
  axi_WB_legs_B = run_kegg_ora(axi_WB_legs_B_genes, background_genes_axi_B1, kegg_axi, "axi_WB_legs_B_dominant", OUT_KEGG),
  axi_WB_ovary_A= run_kegg_ora(axi_WB_ovary_A_genes,background_genes_axi_A,  kegg_axi, "axi_WB_ovary_A_dominant",OUT_KEGG),
  axi_WB_ovary_B= run_kegg_ora(axi_WB_ovary_B_genes,background_genes_axi_B1, kegg_axi, "axi_WB_ovary_B_dominant",OUT_KEGG),
  axi_PG_legs_A = run_kegg_ora(axi_PG_legs_A_genes, background_genes_axi_A,  kegg_axi, "axi_PG_legs_A_dominant", OUT_KEGG),
  axi_PG_legs_B = run_kegg_ora(axi_PG_legs_B_genes, background_genes_axi_B1, kegg_axi, "axi_PG_legs_B_dominant", OUT_KEGG),
  axi_PG_ovary_A= run_kegg_ora(axi_PG_ovary_A_genes,background_genes_axi_A,  kegg_axi, "axi_PG_ovary_A_dominant",OUT_KEGG),
  axi_PG_ovary_B= run_kegg_ora(axi_PG_ovary_B_genes,background_genes_axi_B1, kegg_axi, "axi_PG_ovary_B_dominant",OUT_KEGG)
)


# 16b. GO per dominance/tissue - pooled lineages ------------------------------

OUT_GO_POOLED <- file.path(
  "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/2_commonOrtho_paj0.5_min10counts/GO_analysis",
  "clusterProfiler_pooled_lineages")
dir.create(OUT_GO_POOLED, showWarnings = FALSE, recursive = TRUE)


# Build pooled GO tables
## same as before but adds the lineage prefix to gene IDs (e.g.: axi|g1234)

build_go_tables_prefixed <- function(emapper_file, prefix) {
  eggnog <- read_tsv(emapper_file, comment = "##", col_types = cols()) %>%
    rename(query = `#query`) %>%
    dplyr::select(query, GOs) %>%
    dplyr::filter(GOs != "-") %>%
    separate_rows(GOs, sep = ",") %>%
    # adds lineage prefix to the gene column
    mutate(gene = paste0(prefix, "|", gsub("\\.t\\d+$", "", query))) %>%
    dplyr::select(term = GOs, gene) %>%
    distinct() %>%
    drop_na()
  
  # human-readable GO term names from the loaded ontology object
  term2name <- eggnog %>%
    mutate(name = ontology$name[term]) %>%
    dplyr::select(term, name) %>%
    distinct() %>%
    drop_na() %>%
    filter(!grepl("obsolete", name))
  
  # GO term names and associated genes
  term2gene <- eggnog %>% filter(term %in% term2name$term)
  
  list(term2gene = term2gene, term2name = term2name)
}

go_axg_px <- build_go_tables_prefixed(file.path(EGGNOG_DIR, "axg_annevo_gemoma_combined.emapper.annotations"), "axg")
go_axp_px <- build_go_tables_prefixed(file.path(EGGNOG_DIR, "axp_annevo_gemoma_combined.emapper.annotations"), "axp")
go_axi_px <- build_go_tables_prefixed(file.path(EGGNOG_DIR, "axi_annevo_gemoma_combined.emapper.annotations"), "axi")

go_axg_px$term2gene %>% head
go_axp_px$term2gene %>% head
go_axi_px$term2gene %>% head


# Merge all three lineages into one pooled GO table
# distinct() removes exact duplicate (term, gene) pairs
go_pooled <- list(
  term2gene = bind_rows(go_axg_px$term2gene, go_axp_px$term2gene, go_axi_px$term2gene) %>% distinct(),
  term2name = bind_rows(go_axg_px$term2name, go_axp_px$term2name, go_axi_px$term2name) %>% distinct()
)

cat("Pooled term2gene rows:", nrow(go_pooled$term2gene), "\n")
cat("Pooled term2name rows:", nrow(go_pooled$term2name), "\n")


# ORA function for pooled sets
# Same logic as run_ora above but writes to OUT_GO_POOLED
run_ora_pooled <- function(genes, background, term2gene, term2name, label,
                           top_n = 40, width = 12, height = 10) {
  
  cat("Running pooled ORA:", label, "- n genes:", length(genes), "\n")
  if (length(genes) < 10) { cat("Skipping - too few genes\n"); return(NULL) }
  
  enrich <- enricher(
    gene          = genes,
    TERM2GENE     = term2gene,
    TERM2NAME     = term2name,
    universe      = background,
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.2,
    pAdjustMethod = "BH",
    minGSSize     = 10, #min no of background genes for testing
    maxGSSize     = 200 #max no of background genes for testing
  )
  
  if (is.null(enrich) || nrow(enrich@result) == 0) {
    cat("No enrichment results\n")
    return(NULL)
  }
  
  write.csv(enrich@result,
            file.path(OUT_GO_POOLED, paste0(label, "_GO_ORA_minGSS10_maxGSS200.csv")),
            row.names = FALSE)
  
  n_sig <- sum(enrich@result$p.adjust <= 0.05)
  cat("Significant terms (BH p<=0.05):", n_sig, "\n")
  
  if (n_sig > 0) {
    enrich_filt <- enrich
    enrich_filt@result <- enrich_filt@result %>%
      # Filter for those that have at lease 10 foreground genes annotated with that GO term
      filter(p.adjust <= 0.05, Count >= 10)
    
    if (nrow(enrich_filt@result) == 0) {
      cat("  No significant terms with Count >= 10 foreground genes\n")
    } else {
      cat("  Terms with Count >= 10:", nrow(enrich_filt@result), "\n")
      p <- dotplot(enrich_filt,
                   x            = "GeneRatio",
                   color        = "p.adjust",
                   orderBy      = "x",
                   showCategory = top_n,
                   font.size    = 9) +
        ggtitle(paste("GO -", gsub("_", " ", label))) +
        theme(
          axis.text.y = element_text(size = 8),
          plot.title  = element_text(size = 11),
          plot.margin = margin(10, 20, 10, 10)
        )
      ggsave(file.path(OUT_GO_POOLED, paste0(label, "_GO_dotplot_minGSS10_maxGSS200.pdf")),
             p, width = width, height = height)
    }
  } else {
    cat("No significant terms after BH correction\n")
  }
  
  enrich  # return full unfiltered object for downstream use
}

## Re-plot pooled GO dotplots with larger text ----

plot_go_pooled <- function(enrich, label, top_n = 20, width = 10, height = 9) {
  if (is.null(enrich)) return(NULL)
  enrich@result <- enrich@result %>% dplyr::filter(p.adjust <= 0.05, Count >= 10)
  if (nrow(enrich@result) == 0) return(NULL)
  
  p <- dotplot(enrich,
               x            = "GeneRatio",
               color        = "p.adjust",
               orderBy      = "x",
               showCategory = top_n,
               font.size    = 14,          # base size for all text
               label_format = 40) +        # wrap long GO terms at 40 characters
    ggtitle(gsub("_", " ", label)) +
    theme(
      axis.text.y  = element_text(size = 12),   # GO terms on left
      axis.text.x  = element_text(size = 12),
      axis.title.x = element_text(size = 15),
      legend.title = element_text(size = 14),
      legend.text  = element_text(size = 12),
      plot.title   = element_text(size = 16, face = "bold"),
      plot.margin  = margin(10, 20, 10, 10)
    )
  
  ggsave(file.path(OUT_GO_POOLED, paste0(label, "_GO_dotplot_minGSS10_maxGSS200.pdf")),
         p, width = width, height = height)
  p
}

purrr::iwalk(go_pooled_results, ~ plot_go_pooled(.x, paste0("pooled_", .y, "_dominant")))


# Run the four pooled comparisons
# A-dominant foreground always uses background_A_pooled (A haplotype genes)
# B-dominant foreground always uses background_B_pooled (B haplotype genes)
# Keeps annotation coverage consistent within each comparison
go_pooled_results <- list(
  legs_A  = run_ora_pooled(all_A_legs,  background_A_pooled,
                           go_pooled$term2gene, go_pooled$term2name,
                           "pooled_legs_A_dominant",  top_n = 20, height = 10),
  legs_B  = run_ora_pooled(all_B_legs,  background_B_pooled,
                           go_pooled$term2gene, go_pooled$term2name,
                           "pooled_legs_B_dominant",  top_n = 20, height = 10),
  ovary_A = run_ora_pooled(all_A_ovary, background_A_pooled,
                           go_pooled$term2gene, go_pooled$term2name,
                           "pooled_ovary_A_dominant", top_n = 20, height = 10),
  ovary_B = run_ora_pooled(all_B_ovary, background_B_pooled,
                           go_pooled$term2gene, go_pooled$term2name,
                           "pooled_ovary_B_dominant", top_n = 20, height = 10)
)

# Save GO enrich objects
#saveRDS(go_pooled_results, file.path(OUT_GO_POOLED, "GO_results_pooled.rds"))
go_pooled_results <- readRDS(file.path(OUT_GO_POOLED, "GO_results_pooled.rds"))

go_pooled_results$legs_A@result %>% head


# 16c. GO per lineage - pooled tissue/dominance ---------------------------

OUT_GO_LINEAGE <- file.path(
  "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/commonOrtho_paj0.5_min10counts/GO_analysis",
  "clusterProfiler_pooled_TissueDominance"
)
dir.create(OUT_GO_LINEAGE, showWarnings = FALSE, recursive = TRUE)

# get_heb_genes needs to return gene IDs matching go_axg_px$term2gene
# i.e. axg|chr01_A1-g4016 format — these come from eggNOG query column

get_heb_genes <- function(deseq_obj, prefix, sco_col) {
  ogs <- deseq_obj$res_df %>%
    standardise_dominance() %>%
    filter(dominance %in% c("A_dominant", "B_dominant")) %>%
    pull(Orthogroup)
  
  # map OG -> gene ID via sco table
  gene_ids <- sco[[sco_col]][match(ogs, sco$Orthogroup)] %>%
    gsub("\\.t\\d+$", "", .) %>%
    na.omit()
  
  paste0(prefix, "|", gene_ids)
}

get_background_genes <- function(deseq_obj, prefix, sco_col) {
  ogs <- deseq_obj$res_df %>%
    filter(!is.na(log2FoldChange)) %>%
    pull(Orthogroup)
  
  gene_ids <- sco[[sco_col]][match(ogs, sco$Orthogroup)] %>%
    gsub("\\.t\\d+$", "", .) %>%
    na.omit()
  
  paste0(prefix, "|", gene_ids)
}

# Rebuild lineage sets with corrected gene ID format
lineage_sets <- list(
  AXG = list(
    foreground = unique(c(
      get_heb_genes(axg_vcf_legs,  "axg", "axg_A1"),
      get_heb_genes(axg_vcf_ovary, "axg", "axg_A1")
    )),
    background = unique(c(
      get_background_genes(axg_vcf_legs,  "axg", "axg_A1"),
      get_background_genes(axg_vcf_ovary, "axg", "axg_A1")
    )),
    term2gene = go_axg_px$term2gene,
    term2name = go_axg_px$term2name
  ),
  AXP_WB = list(
    foreground = unique(c(
      get_heb_genes(axp_WB_vcf_legs,  "axp", "axp_A1"),
      get_heb_genes(axp_WB_vcf_ovary, "axp", "axp_A1")
    )),
    background = unique(c(
      get_background_genes(axp_WB_vcf_legs,  "axp", "axp_A1"),
      get_background_genes(axp_WB_vcf_ovary, "axp", "axp_A1")
    )),
    term2gene = go_axp_px$term2gene,
    term2name = go_axp_px$term2name
  ),
  AXI_WB = list(
    foreground = unique(c(
      get_heb_genes(axi_WB_vcf_legs,  "axi", "axi_A"),
      get_heb_genes(axi_WB_vcf_ovary, "axi", "axi_A")
    )),
    background = unique(c(
      get_background_genes(axi_WB_vcf_legs,  "axi", "axi_A"),
      get_background_genes(axi_WB_vcf_ovary, "axi", "axi_A")
    )),
    term2gene = go_axi_px$term2gene,
    term2name = go_axi_px$term2name
  ),
  AXI_PG = list(
    foreground = unique(c(
      get_heb_genes(axi_PG_vcf_legs,  "axi", "axi_A"),
      get_heb_genes(axi_PG_vcf_ovary, "axi", "axi_A")
    )),
    background = unique(c(
      get_background_genes(axi_PG_vcf_legs,  "axi", "axi_A"),
      get_background_genes(axi_PG_vcf_ovary, "axi", "axi_A")
    )),
    term2gene = go_axi_px$term2gene,
    term2name = go_axi_px$term2name
  )
)

cat("Foreground and background sizes per lineage:\n")
for (nm in names(lineage_sets)) {
  cat(nm, "- foreground:", length(lineage_sets[[nm]]$foreground),
      "| background:", length(lineage_sets[[nm]]$background), "\n")
}

# verify format matches GO tables
cat("\nSample foreground IDs:\n")
head(lineage_sets$AXG$foreground)
cat("\nSample term2gene IDs:\n")
head(go_axg_px$term2gene$gene)

# Run ORA per lineage — note uses lineage-specific GO tables not pooled
run_ora_lineage <- function(genes, background, term2gene, term2name, label,
                            top_n = 30, width = 12, height = 10) {
  cat("Running lineage ORA:", label, "- n genes:", length(genes), "\n")
  if (length(genes) < 10) { cat("Skipping - too few genes\n"); return(NULL) }
  
  enrich <- enricher(
    gene          = genes,
    TERM2GENE     = term2gene,
    TERM2NAME     = term2name,
    universe      = background,
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.2,
    pAdjustMethod = "BH",
    minGSSize     = 10,
    maxGSSize     = 200
  )
  
  if (is.null(enrich) || nrow(enrich@result) == 0) {
    cat("  No enrichment results\n"); return(NULL)
  }
  
  n_sig <- sum(enrich@result$p.adjust <= 0.05)
  cat("  Significant terms:", n_sig, "\n")
  
  write.csv(enrich@result,
            file.path(OUT_GO_LINEAGE, paste0(label, "_GO_ORA.csv")),
            row.names = FALSE)
  
  if (n_sig > 0) {
    enrich_filt <- enrich
    enrich_filt@result <- enrich_filt@result %>%
      filter(p.adjust <= 0.05, Count >= 10)
    
    if (nrow(enrich_filt@result) > 0) {
      p <- dotplot(enrich_filt,
                   x            = "GeneRatio",
                   color        = "p.adjust",
                   orderBy      = "x",
                   showCategory = top_n,
                   font.size    = 9) +
        ggtitle(paste("GO -", gsub("_", " ", label))) +
        theme(axis.text.y = element_text(size = 8),
              plot.margin = margin(10, 20, 10, 10))
      ggsave(file.path(OUT_GO_LINEAGE, paste0(label, "_GO_dotplot.pdf")),
             p, width = width, height = height)
    } else {
      cat("  No terms with Count >= 10 foreground genes\n")
    }
  } else {
    cat("  No significant terms after BH correction\n")
  }
  enrich
}

# Run
go_lineage_results <- lapply(names(lineage_sets), function(nm) {
  s <- lineage_sets[[nm]]
  run_ora_lineage(s$foreground, s$background,
                  s$term2gene, s$term2name,
                  label = nm)
})

names(go_lineage_results) <- names(lineage_sets)
saveRDS(go_lineage_results, file.path(OUT_GO_LINEAGE, "GO_results_per_lineage_pooled.rds"))


# 16d. Upset of shared GO b/w lineages ------------------------------------

# Load GO enrich object 
go_results <- readRDS(file.path(OUT_GO, "go_results_per_lineage.rds"))
go_pooled_results <- readRDS(file.path(OUT_GO_POOLED, "GO_results_pooled.rds"))

# Make output dir for Upset plots
OUT_UPSET <- file.path(
  "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/2_commonOrtho_paj0.5_min10counts/GO_analysis",
  "upset_GO_per_lineage"
)

dir.create(OUT_UPSET, showWarnings = FALSE, recursive = TRUE)

# Function to get significant GO terms from enrich object
get_sig_terms <- function(enrich_obj) {
  if (is.null(enrich_obj)) return(character(0))
  enrich_obj@result %>% filter(p.adjust <= 0.05) %>% pull(Description)
}

# UpSet plot per lineage_tissue_dominance
sets_all <- list(
  axg_legs_A    = get_sig_terms(go_results$axg_legs_A),
  axp_legs_A    = get_sig_terms(go_results$axp_legs_A),
  axi_WB_legs_A = get_sig_terms(go_results$axi_WB_legs_A),
  axi_PG_legs_A = get_sig_terms(go_results$axi_PG_legs_A),
  axg_legs_B    = get_sig_terms(go_results$axg_legs_B),
  axp_legs_B    = get_sig_terms(go_results$axp_legs_B),
  axi_WB_legs_B = get_sig_terms(go_results$axi_WB_legs_B),
  axi_PG_legs_B = get_sig_terms(go_results$axi_PG_legs_B),
  axg_ovary_A    = get_sig_terms(go_results$axg_ovary_A),
  axp_ovary_A    = get_sig_terms(go_results$axp_ovary_A),
  axi_WB_ovary_A = get_sig_terms(go_results$axi_WB_ovary_A),
  axi_PG_ovary_A = get_sig_terms(go_results$axi_PG_ovary_A),
  axg_ovary_B    = get_sig_terms(go_results$axg_ovary_B),
  axp_ovary_B    = get_sig_terms(go_results$axp_ovary_B),
  axi_WB_ovary_B = get_sig_terms(go_results$axi_WB_ovary_B),
  axi_PG_ovary_B = get_sig_terms(go_results$axi_PG_ovary_B)
)

cat("Sig terms per set:\n")
print(lengths(sets_all))

# filter empty sets
sets_all <- sets_all[lengths(sets_all) > 0]
mat <- fromList(sets_all)

set_order <- c(
  "axg_legs_A",  "axp_legs_A",  "axi_WB_legs_A",  "axi_PG_legs_A",
  "axg_legs_B",  "axp_legs_B",  "axi_WB_legs_B",  "axi_PG_legs_B",
  "axg_ovary_A", "axp_ovary_A", "axi_WB_ovary_A", "axi_PG_ovary_A",
  "axg_ovary_B", "axp_ovary_B", "axi_WB_ovary_B", "axi_PG_ovary_B"
)
set_order_filt <- set_order[set_order %in% colnames(mat)]

pdf(file.path(OUT_UPSET, "upset_GO_per_lineage_tissue_dominance.pdf"), width = 18, height = 10)
upset(
  mat,
  sets            = rev(set_order_filt),
  keep.order      = TRUE,
  order.by        = "freq",
  decreasing      = TRUE,
  mb.ratio        = c(0.6, 0.4),
  text.scale      = c(1.4, 1.2, 1, 1, 1.2, 1),
  point.size      = 2.5,
  line.size       = 0.8,
  mainbar.y.label = "Intersection size",
  sets.x.label    = "Significant GO terms",
  main.bar.color  = "steelblue"
)
dev.off()

# Pooled GO terms per tissue_dominance
sets_pooled <- list(
  legs_A  = get_sig_terms(go_pooled_results$legs_A),
  legs_B  = get_sig_terms(go_pooled_results$legs_B),
  ovary_A = get_sig_terms(go_pooled_results$ovary_A),
  ovary_B = get_sig_terms(go_pooled_results$ovary_B)
)

cat("Sig terms per pooled set:\n")
print(lengths(sets_pooled))

sets_pooled <- sets_pooled[lengths(sets_pooled) > 0]
mat <- fromList(sets_pooled)

pdf(file.path(OUT_UPSET, "upset_GO_pooledLineage_tissue_dominance.pdf"), width = 10, height = 6)
upset(
  mat,
  sets            = rev(names(sets_pooled)),
  keep.order      = TRUE,
  order.by        = "freq",
  decreasing      = TRUE,
  mb.ratio        = c(0.6, 0.4),
  text.scale      = c(1.4, 1.2, 1, 1, 1.2, 1),
  point.size      = 3,
  line.size       = 1,
  mainbar.y.label = "Intersection size",
  sets.x.label    = "Significant GO terms",
  main.bar.color  = "steelblue"
)
dev.off()


# Upset for lineage_dominance, pooled across tissues
## union of legs and ovary sig terms per lineage_dominance
sets_lineage_dom <- list(
  axg_A    = union(get_sig_terms(go_results$axg_legs_A),    get_sig_terms(go_results$axg_ovary_A)),
  axg_B    = union(get_sig_terms(go_results$axg_legs_B),    get_sig_terms(go_results$axg_ovary_B)),
  axp_A    = union(get_sig_terms(go_results$axp_legs_A),    get_sig_terms(go_results$axp_ovary_A)),
  axp_B    = union(get_sig_terms(go_results$axp_legs_B),    get_sig_terms(go_results$axp_ovary_B)),
  axi_WB_A = union(get_sig_terms(go_results$axi_WB_legs_A), get_sig_terms(go_results$axi_WB_ovary_A)),
  axi_WB_B = union(get_sig_terms(go_results$axi_WB_legs_B), get_sig_terms(go_results$axi_WB_ovary_B)),
  axi_PG_A = union(get_sig_terms(go_results$axi_PG_legs_A), get_sig_terms(go_results$axi_PG_ovary_A)),
  axi_PG_B = union(get_sig_terms(go_results$axi_PG_legs_B), get_sig_terms(go_results$axi_PG_ovary_B))
)

cat("Sig terms per lineage_dominance:\n")
print(lengths(sets_lineage_dom))

sets_lineage_dom <- sets_lineage_dom[lengths(sets_lineage_dom) > 0]

mat <- fromList(sets_lineage_dom)

set_order <- c("axg_A", "axg_B", "axp_A", "axp_B",
               "axi_WB_A", "axi_WB_B", "axi_PG_A", "axi_PG_B")
set_order_filt <- set_order[set_order %in% colnames(mat)]

pdf(file.path(OUT_UPSET, "upset_GO_pooledTissue_lineage_dominance.pdf"), width = 14, height = 8)
upset(
  mat,
  sets            = rev(set_order_filt),
  keep.order      = TRUE,
  order.by        = "freq",
  decreasing      = TRUE,
  mb.ratio        = c(0.6, 0.4),
  text.scale      = c(1.4, 1.2, 1, 1, 1.2, 1),
  point.size      = 3,
  line.size       = 1,
  mainbar.y.label = "Intersection size",
  sets.x.label    = "Significant GO terms",
  main.bar.color  = "steelblue"
)
dev.off()

# Upset for lineage_tissue, pooled by dominance
sets_lineage_tissue <- list(
  axg_legs    = union(get_sig_terms(go_results$axg_legs_A),    get_sig_terms(go_results$axg_legs_B)),
  axp_legs    = union(get_sig_terms(go_results$axp_legs_A),    get_sig_terms(go_results$axp_legs_B)),
  axi_WB_legs = union(get_sig_terms(go_results$axi_WB_legs_A), get_sig_terms(go_results$axi_WB_legs_B)),
  axi_PG_legs = union(get_sig_terms(go_results$axi_PG_legs_A), get_sig_terms(go_results$axi_PG_legs_B)),
  axg_ovary    = union(get_sig_terms(go_results$axg_ovary_A),    get_sig_terms(go_results$axg_ovary_B)),
  axp_ovary    = union(get_sig_terms(go_results$axp_ovary_A),    get_sig_terms(go_results$axp_ovary_B)),
  axi_WB_ovary = union(get_sig_terms(go_results$axi_WB_ovary_A), get_sig_terms(go_results$axi_WB_ovary_B)),
  axi_PG_ovary = union(get_sig_terms(go_results$axi_PG_ovary_A), get_sig_terms(go_results$axi_PG_ovary_B))
)

cat("Sig terms per lineage_tissue:\n")
print(lengths(sets_lineage_tissue))

all_set_names <- c("axg_legs", "axp_legs", "axi_WB_legs", "axi_PG_legs",
                   "axg_ovary", "axp_ovary", "axi_WB_ovary", "axi_PG_ovary")

mat <- fromList(sets_lineage_tissue)

# add empty sets as zero columns
for (nm in all_set_names) {
  if (!nm %in% colnames(mat)) mat[[nm]] <- 0
}

pdf(file.path(OUT_UPSET, "upset_GO_pooledDominance_lineage_tissue.pdf"), width = 14, height = 8)
upset(
  mat,
  sets            = rev(all_set_names),
  keep.order      = TRUE,
  order.by        = "freq",
  decreasing      = TRUE,
  mb.ratio        = c(0.6, 0.4),
  text.scale      = c(1.4, 1.2, 1, 1, 1.2, 1),
  point.size      = 3,
  line.size       = 1,
  mainbar.y.label = "Intersection size",
  sets.x.label    = "Significant GO terms",
  main.bar.color  = "steelblue"
)
dev.off()


# Upset: pool tissues_dominance, separate by lineage
sets_lineage <- list(
  axg    = Reduce(union, list(
    get_sig_terms(go_results$axg_legs_A),
    get_sig_terms(go_results$axg_legs_B),
    get_sig_terms(go_results$axg_ovary_A),
    get_sig_terms(go_results$axg_ovary_B)
  )),
  axp    = Reduce(union, list(
    get_sig_terms(go_results$axp_legs_A),
    get_sig_terms(go_results$axp_legs_B),
    get_sig_terms(go_results$axp_ovary_A),
    get_sig_terms(go_results$axp_ovary_B)
  )),
  axi_WB = Reduce(union, list(
    get_sig_terms(go_results$axi_WB_legs_A),
    get_sig_terms(go_results$axi_WB_legs_B),
    get_sig_terms(go_results$axi_WB_ovary_A),
    get_sig_terms(go_results$axi_WB_ovary_B)
  )),
  axi_PG = Reduce(union, list(
    get_sig_terms(go_results$axi_PG_legs_A),
    get_sig_terms(go_results$axi_PG_legs_B),
    get_sig_terms(go_results$axi_PG_ovary_A),
    get_sig_terms(go_results$axi_PG_ovary_B)
  ))
)

cat("Sig terms per lineage:\n")
print(lengths(sets_lineage))

all_set_names <- c("axg", "axp", "axi_WB", "axi_PG")

mat <- fromList(sets_lineage)
for (nm in all_set_names) {
  if (!nm %in% colnames(mat)) mat[[nm]] <- 0
}

pdf(file.path(OUT_UPSET, "upset_GO_pooledTissueDom_lineage.pdf"), width = 10, height = 6)
upset(
  mat,
  sets            = rev(all_set_names),
  keep.order      = TRUE,
  order.by        = "freq",
  decreasing      = TRUE,
  mb.ratio        = c(0.6, 0.4),
  text.scale      = c(1.4, 1.2, 1, 1, 1.2, 1),
  point.size      = 3,
  line.size       = 1,
  mainbar.y.label = "Intersection size",
  sets.x.label    = "Significant GO terms",
  main.bar.color  = "steelblue"
)
dev.off()


# 16f. UpSet of populations across all pooled GO sets ---------------------

# 16f. UpSet of populations across all pooled GO sets ---------------------

library(ComplexUpset)   # ggplot-based UpSet plots (allows coloured, stacked bars)

## Labels and colours ----
# file codes -> readable gene set names (also sets the legend order)
set_labels <- c(legs_A  = "Legs A-biased",  ovary_A = "Ovary A-biased",
                legs_B  = "Legs B-biased",  ovary_B = "Ovary B-biased")
# one colour per gene set (orange = A, blue = B, darker = legs, lighter = ovary)
set_cols   <- c("Legs A-biased"  = "#D55E00", "Ovary A-biased" = "#E69F00",
                "Legs B-biased"  = "#0072B2", "Ovary B-biased" = "#56B4E9")

## One row per GO term per gene set ----
go_pop_all <- go_pop %>%                                   # table from 16e (1/0 per population)
  dplyr::rename(AXI_WB = `AXI-WB`, AXI_PG = `AXI-PG`) %>%  # ComplexUpset breaks on "-" in names
  dplyr::mutate(
    gene_set = factor(set_labels[set], levels = set_labels),       # legs_A -> "Legs A-biased"
    dplyr::across(c(AXG, AXP, AXI_WB, AXI_PG), as.logical)         # 1/0 -> TRUE/FALSE (required)
  )

## Plot ----
p_go_pops <- upset(
  go_pop_all,                                        # data, one row = one GO term in one gene set
  intersect   = c("AXI_PG", "AXI_WB", "AXP", "AXG"), # the 4 population columns = the sets
  name        = NULL,                                # no x-axis title under the dot matrix
  labeller    = function(x) gsub("_", "-", x),       # show AXI_WB as AXI-WB on the plot
  sort_sets   = FALSE,                               # keep population order as given above
  width_ratio = 0.2,                                 # width of the left set-size bars
  base_annotations = list(
    "Shared GO terms" =
      intersection_size(
        counts  = FALSE,                             # turn off built-in totals (they overlap)
        mapping = aes(fill = gene_set)
      ) +
      # numbers inside segments, only if >= 5 terms
      geom_text(
        aes(label = ifelse(after_stat(count) >= 5, after_stat(count), ""),
            y = after_stat(count), group = gene_set),
        stat = "count", position = position_stack(vjust = 0.5),
        colour = "white", size = 3
      ) +
      # one total above each bar
      geom_text(
        aes(label = after_stat(count), y = after_stat(count), group = 1),
        stat = "count", vjust = -0.4, size = 3.5
      ) +
      scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +   # room for totals
      scale_fill_manual(values = set_cols, name = NULL)
  ),
  set_sizes = upset_set_size() + ylab("GO terms"),   # left bars = total terms per population
  themes    = upset_default_themes(text = element_text(size = 12))  # base font size
)

## Save ----
ggsave(file.path(OUT_GO_POOLED, "upset_GO_pops_all_sets.pdf"), p_go_pops, width = 9, height = 6)

# 17. KEGG pooled dominance/tissue ---------------------------------------

## a) discontinued - KEGG_ko -------------

OUT_KEGG_POOLED <- file.path(
  "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/commonOrtho_paj0.5_min10counts/GO_analysis",
  "KEGG_pooled"
)

dir.create(OUT_KEGG_POOLED, showWarnings = FALSE, recursive = TRUE)

# (build_kegg_prefixed, kegg_pooled, run_kegg_ora_pooled, kegg_pooled_results unchanged)
kegg_pooled_results <- list(
  legs_A  = run_kegg_ora_pooled(all_A_legs,  background_A_pooled, kegg_pooled, "pooled_legs_A_dominant"),
  legs_B  = run_kegg_ora_pooled(all_B_legs,  background_B_pooled, kegg_pooled, "pooled_legs_B_dominant"),
  ovary_A = run_kegg_ora_pooled(all_A_ovary, background_A_pooled, kegg_pooled, "pooled_ovary_A_dominant"),
  ovary_B = run_kegg_ora_pooled(all_B_ovary, background_B_pooled, kegg_pooled, "pooled_ovary_B_dominant")
)


## b) KEGG_pathways ------------

OUT_KEGG_PATHWAYS <- file.path(
  "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/commonOrtho_paj0.5_min10counts/GO_analysis",
  "KEGG_pathways"
)
dir.create(OUT_KEGG_PATHWAYS, showWarnings = FALSE, recursive = TRUE)
OUT_KEGG_DIRECT <- OUT_KEGG_PATHWAYS

# Build direct gene -> pathway tables from eggNOG
build_kegg_pathway_direct <- function(emapper_file, prefix) {
  read_tsv(emapper_file, comment = "##", col_types = cols()) %>%
    rename(query = `#query`) %>%
    mutate(gene = paste0(prefix, "|", gsub("\\.t\\d+$", "", query))) %>%
    dplyr::select(gene, KEGG_Pathway) %>%
    filter(KEGG_Pathway != "-", !is.na(KEGG_Pathway)) %>%
    separate_rows(KEGG_Pathway, sep = ",") %>%
    filter(grepl("^map0[1-4]", KEGG_Pathway)) %>% # map* are the IDs from the KEGG pathway database
    dplyr::select(term = KEGG_Pathway, gene) %>%
    distinct() %>%
    drop_na()
}

kegg_axg_path <- build_kegg_pathway_direct(file.path(EGGNOG_DIR, "axg_annevo_gemoma_combined.emapper.annotations"), "axg")
kegg_axp_path <- build_kegg_pathway_direct(file.path(EGGNOG_DIR, "axp_annevo_gemoma_combined.emapper.annotations"), "axp")
kegg_axi_path <- build_kegg_pathway_direct(file.path(EGGNOG_DIR, "axi_annevo_gemoma_combined.emapper.annotations"), "axi")

kegg_direct_pathway <- bind_rows(kegg_axg_path, kegg_axp_path, kegg_axi_path) %>% distinct()

cat("Pathway term2gene rows:", nrow(kegg_direct_pathway), "\n") #157329 
cat("Unique pathways:", n_distinct(kegg_direct_pathway$term), "\n") #196

# Get pathway names

keggList("pathway") %>% head #gives list of IDs from the "pathways" database
keggList("pathway") %>% names %>% head #shows map IDs

pathway_names <- keggList("pathway") %>%
  { data.frame(
    term = gsub("path:", "", names(.)),
    name = as.character(.),
    stringsAsFactors = FALSE
  )} %>%
  filter(grepl("^map", term)) #keeps only map* IDs and drops any ko* IDs which are duplicates

pathway_names %>% head #shows df of term and names associated with "pathways"


# Run
pathway_results <- list(
  legs_A  = run_kegg_direct_ora(all_A_legs,  background_A_pooled,
                                kegg_direct_pathway, pathway_names,
                                "pooled_legs_A_pathway"),
  legs_B  = run_kegg_direct_ora(all_B_legs,  background_B_pooled,
                                kegg_direct_pathway, pathway_names,
                                "pooled_legs_B_pathway"),
  ovary_A = run_kegg_direct_ora(all_A_ovary, background_A_pooled,
                                kegg_direct_pathway, pathway_names,
                                "pooled_ovary_A_pathway"),
  ovary_B = run_kegg_direct_ora(all_B_ovary, background_B_pooled,
                                kegg_direct_pathway, pathway_names,
                                "pooled_ovary_B_pathway")
)

OUT_KEGG_DIRECT
saveRDS(pathway_results, file.path(OUT_KEGG_DIRECT, "pathway_results_pooled.rds"))

cat("\nPathway ORA summary:\n")
for (nm in names(pathway_results)) {
  res <- pathway_results[[nm]]
  cat(nm, ":", ifelse(is.null(res), "no results",
                      paste("total =", nrow(res@result), "| sig =", sum(res@result$p.adjust <= 0.05))), "\n")
}
#legs_A : no_results
#legs_B : no_results 
#ovary_A : no_results
#ovary_B : no_results


# 18. Annotate GO/KEGG csv results ----------------------------------------
# Adds readable gene names to every ORA csv.
# Pooled files get one column per population (AXG, AXP, AXI-WB, AXI-PG)
# plus a combined column, e.g. "AXG Mhc, AXP Mhc, AXI-WB Act5C".
# Per-population files get a single column, e.g. "Mhc, Act5C, Rdrp".

## Gene name lookups ----
build_gene_name_lookup <- function(emapper_file) {
  read_tsv(emapper_file, comment = "##", col_types = cols()) %>%
    rename(query = `#query`) %>%
    transmute(gene      = gsub("\\.t\\d+$", "", query),
              gene_name = na_if(Preferred_name, "-")) %>%
    drop_na() %>%
    distinct(gene, .keep_all = TRUE)
}

gene_names <- list(
  axg = build_gene_name_lookup(file.path(EGGNOG_DIR, "axg_annevo_gemoma_combined.emapper.annotations")),
  axp = build_gene_name_lookup(file.path(EGGNOG_DIR, "axp_annevo_gemoma_combined.emapper.annotations")),
  axi = build_gene_name_lookup(file.path(EGGNOG_DIR, "axi_annevo_gemoma_combined.emapper.annotations"))
)

# Gene ID -> preferred name (keeps the ID when no name exists)
get_name <- function(ids, lineage) {
  lk <- gene_names[[lineage]]
  nm <- lk$gene_name[match(ids, lk$gene)]
  if_else(is.na(nm), ids, nm)
}

## Population of each pooled gene ----
# Pooled IDs only carry "axi", so AXI-WB and AXI-PG are recovered
# from the per-population gene sets in section 15
lineage_of <- c(AXG = "axg", AXP = "axp", `AXI-WB` = "axi", `AXI-PG` = "axi")

pop_gene_sets <- list(
  legs_A  = list(AXG = axg_legs_A_genes,  AXP = axp_WB_legs_A_genes,
                 `AXI-WB` = axi_WB_legs_A_genes,  `AXI-PG` = axi_PG_legs_A_genes),
  legs_B  = list(AXG = axg_legs_B_genes,  AXP = axp_WB_legs_B_genes,
                 `AXI-WB` = axi_WB_legs_B_genes,  `AXI-PG` = axi_PG_legs_B_genes),
  ovary_A = list(AXG = axg_ovary_A_genes, AXP = axp_WB_ovary_A_genes,
                 `AXI-WB` = axi_WB_ovary_A_genes, `AXI-PG` = axi_PG_ovary_A_genes),
  ovary_B = list(AXG = axg_ovary_B_genes, AXP = axp_WB_ovary_B_genes,
                 `AXI-WB` = axi_WB_ovary_B_genes, `AXI-PG` = axi_PG_ovary_B_genes)
)

## Format one term (pooled) ----
format_pooled <- function(ids, sets) {
  ids  <- str_split(ids, "/")[[1]]
  lin  <- str_extract(ids, "^[^|]+")          # axg / axp / axi
  bare <- str_remove(ids, "^[^|]+\\|")        # gene ID without prefix
  
  # population x gene name (an AXI gene can belong to both WB and PG)
  hits <- imap_dfr(sets, function(genes, pop) {
    keep <- lin == lineage_of[[pop]] & bare %in% genes
    tibble(population = pop, gene = get_name(bare[keep], lineage_of[[pop]]))
  }) %>%
    distinct()
  
  per_pop <- map_chr(names(sets), function(p) {
    g <- hits$gene[hits$population == p]
    if (length(g) == 0) NA_character_ else paste(g, collapse = ", ")
  })
  
  tibble(gene_names = paste(hits$population, hits$gene, collapse = ", ")) %>%
    bind_cols(as_tibble_row(set_names(per_pop, names(sets))))
}

## Annotate a whole table ----
annotate_pooled <- function(df, set_key) {
  bind_cols(df, map_dfr(df$geneID, format_pooled, sets = pop_gene_sets[[set_key]]))
}

annotate_single <- function(df, lineage) {
  df %>%
    mutate(gene_names = map_chr(geneID, function(ids) {
      bare <- str_remove(str_split(ids, "/")[[1]], "^[^|]+\\|")
      paste(unique(get_name(bare, lineage)), collapse = ", ")
    }))
}

# Pooled or single population, from the file name
file_info <- function(f) {
  bn <- basename(f)
  if (str_detect(bn, "^pooled_")) {
    m <- str_match(bn, "^pooled_(legs|ovary)_(A|B)")
    list(type = "pooled", key = paste(m[2], m[3], sep = "_"))
  } else {
    list(type = "single", lineage = str_extract(tolower(bn), "^ax[gpi]"))
  }
}

## Run on all GO/KEGG folders ----
dirs_to_annotate <- c(
  go_per_lineage   = OUT_GO,
  go_pooled        = OUT_GO_POOLED)

for (dir_path in dirs_to_annotate) {
  out_annot <- file.path(dir_path, "annotated")
  dir.create(out_annot, showWarnings = FALSE, recursive = TRUE)
  
  for (f in list.files(dir_path, pattern = "_ORA.*\\.csv$", full.names = TRUE)) {
    df <- read.csv(f, check.names = FALSE)
    if (!"geneID" %in% colnames(df) || nrow(df) == 0) next
    
    info     <- file_info(f)
    df_annot <- if (info$type == "pooled") annotate_pooled(df, info$key) else annotate_single(df, info$lineage)
    
    write.csv(df_annot, file.path(out_annot, basename(f)), row.names = FALSE)
    cat("Annotated:", basename(f), "\n")
  }
}


# 19. HEB dot plot along genome with tracks -------------------------------

# Tracks: gene density, repeat density, telomere density (TTAGG)
# Note: need to load sco, standardise_dominance(), deseq2 results objects, cleaned counts df
SIZES_DIR  <- "/nesi/nobackup/ga02470/acanthoxyla/GENOMES/softmasked_corrected_July2026/tracks/chr/"
GENE_DIR   <- "/nesi/nobackup/ga02470/acanthoxyla/GENOMES/softmasked_corrected_July2026/tracks/gene_density/"
REPEAT_DIR <- "/nesi/nobackup/ga02470/acanthoxyla/GENOMES/softmasked_corrected_July2026/tracks/repeat_density"
OUT_PLOT   <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/2_commonOrtho_paj0.5_min10counts/HEB_along_chr"

# Build chromosome layout from .sizes file (true chr lengths from FAI)
# hap: file prefix e.g. "axg_A1" → reads axg_A1_softmasked.sizes
build_chr_layout <- function(hap) {
  file.path(SIZES_DIR, paste0(hap, "_softmasked.sizes")) %>%
    read_tsv(col_names = c("Chr", "chr_size"), show_col_types = FALSE) %>%
    filter(str_detect(Chr, "^chr[0-9]")) %>%       # drop unlocalised scaffolds
    mutate(chr_num = as.numeric(str_extract(Chr, "[0-9]+"))) %>%
    arrange(chr_num) %>%
    mutate(
      # computes where each chr starts in the genome-wide coordinate system.
      # e.g., if chr01 is 200bp and chr02 is 150bp, then cumsum for chr01 = 200,
      # chr02 = 350 and offset for chr01 = 0, chr02 = 200.
      # this places chromosomes next to each other for plotting.
      offset  = lag(cumsum(chr_size), default = 0),
      # get chromosome boundaries:
      # chr_mid will be halfway through each chromosome (needed for chromosome labels in plot)
      # cum_end will be the right edge of each chromosome in genome-wide coordinates
      chr_mid = offset + chr_size / 2,
      cum_end = offset + chr_size
    )
}


# Add chromosome offsets (from chr_layout above) to any df with Chr and midpoint columns
add_cum_pos <- function(df, chr_layout) {
  df %>%
    left_join(chr_layout %>% select(Chr, offset), by = "Chr") %>%
    filter(!is.na(offset)) %>%
    # adds offsets to the coordinates in the track file
    # e.g.: if chr02 midpoint = 5Mb and chr02 offset = 20Mb, then cum_pos = 25Mb
    mutate(cum_pos = midpoint + offset)
}


# Load gene density TSV (bedtools intersect -c output)
# cols: Chr start end gene_count
# Note: cum_pos is NOT added here - it is added inside plot_heb_with_tracks after filtering to only chromosomes that have HEB data
load_gene_density <- function(hap) {
  file.path(GENE_DIR, paste0(hap, ".gene_density.tsv")) %>%
    read_tsv(col_names = c("Chr", "start", "end", "gene_count"),
             show_col_types = FALSE) %>%
    filter(str_detect(Chr, "^chr[0-9]")) %>%
    mutate(midpoint = (start + end) / 2)
}


# Load repeat density TSV (bedtools coverage output)
# cols: Chr start end n_intervals bp_covered win_size frac_covered
# Note: cum_pos is NOT added here - added inside plot_heb_with_tracks
load_repeat_density <- function(hap) {
  file.path(REPEAT_DIR, paste0(hap, ".repeat_density.tsv")) %>%
    read_tsv(col_names = c("Chr", "start", "end", "n_intervals",
                           "bp_covered", "win_size", "frac_covered"),
             show_col_types = FALSE) %>%
    filter(str_detect(Chr, "^chr[0-9]")) %>%
    mutate(midpoint = (start + end) / 2)
}


## HEB functions

# Step 1: Get gene coordinates and LFC from DESeq2 results
get_all_coords_lfc <- function(deseq_obj, counts_df, sco_col, tissue_label) {
  
  # Take all OGs from DESeq2 results
  # Remove anything with NAs in log2FC column
  all_ogs <- deseq_obj$res_df %>% filter(!is.na(log2FoldChange))
  
  # Map OG to hap-specific gene IDs in the sco table
  gene_ids <- sco[[sco_col]][match(all_ogs$Orthogroup, sco$Orthogroup)]
  
  # Extract gene coordinates from raw counts df
  coords <- counts_df %>%
    filter(Geneid %in% gene_ids) %>%
    dplyr::select(Geneid, Chr, Start, End) %>%
    mutate(
      Chr      = map_chr(str_split(Chr,   ";"), 1),
      Start    = map_dbl(str_split(Start, ";"), ~min(as.numeric(.x))), # min start across all exons
      End      = map_dbl(str_split(End,   ";"), ~max(as.numeric(.x))), # max end across all exons
      midpoint = (Start + End) / 2  # centre of the gene
    )
  
  # Add gene IDs, gene coordinates & tissue columns to the DESeq2 results df
  all_ogs %>%
    mutate(Geneid = sco[[sco_col]][match(Orthogroup, sco$Orthogroup)] %>% # creates gene ID column
             gsub("\\.t\\d+$", "", .)) %>%  # removes .t* suffix
    inner_join(coords, by = "Geneid") %>%
    standardise_dominance() %>%
    mutate(tissue = tissue_label) # add tissue label
}


# Step 2: Combine tissues and map to full chromosome coordinates.
# Unlike the original prep_heb_plot_df, this version also:
# (a) removes chromosomes absent from HEB data (no expressed SCOs)
# (b) recomputes offsets after removal so the x-axis stays contiguous
# chr_layout comes from build_chr_layout() and uses actual .sizes lengths
prep_heb_plot_df <- function(legs_df, ovary_df, chr_layout) {
  
  # Combine legs and ovary, remove rows where Chr is NA or unlocalised
  combined <- bind_rows(legs_df, ovary_df) %>%
    filter(!is.na(Chr), str_detect(Chr, "^chr[0-9]"))
  
  # Chromosomes that have at least one gene with HEB data
  heb_chrs <- unique(combined$Chr)
  
  # Filter layout to only those chromosomes, then recompute offsets from scratch
  # so that gaps left by removed chromosomes don't appear in the x-axis
  chr_layout_filt <- chr_layout %>%
    filter(Chr %in% heb_chrs) %>%
    arrange(chr_num) %>%
    mutate(
      offset  = lag(cumsum(chr_size), default = 0),
      chr_mid = offset + chr_size / 2,
      cum_end = offset + chr_size
    )
  
  # Convert gene positions into genome-wide positions using the filtered layout
  combined <- combined %>% add_cum_pos(chr_layout_filt)
  
  # Return both datasets as a list for use in plot_heb_with_tracks
  list(data = combined, chr_sizes = chr_layout_filt)
}


# Step 3: Plot HEB panels for each tissue and three genomic tracks below
plot_heb_with_tracks <- function(heb_plot_list, gene_df, repeat_df, title,
                                 smooth_dat = NULL, smooth_colour = "black") {  
  combined  <- heb_plot_list$data
  chr_sizes <- heb_plot_list$chr_sizes
  heb_chrs  <- chr_sizes$Chr # chromosomes present in HEB data
  x_max     <- max(chr_sizes$cum_end) # end of the last chr; sets x-axis limit
  
  # Filter track data to HEB chromosomes only, then add cum_pos using the
  # filtered layout (which has recomputed offsets matching the HEB panels)
  gene_filt <- gene_df %>% filter(Chr %in% heb_chrs) %>% add_cum_pos(chr_sizes)
  repeat_filt <- repeat_df %>% filter(Chr %in% heb_chrs) %>% add_cum_pos(chr_sizes)

  # Genome-wide medians for gene and repeat tracks (computed after chr filtering)
  # Used as reference lines to highlight high/low density regions
  gene_median <- median(gene_filt$gene_count, na.rm = TRUE)
  repeat_median <- median(repeat_filt$frac_covered, na.rm = TRUE)
  
  # Build a df of alternating grey/white rectangles, one per chromosome
  chr_rects <- chr_sizes %>%
    mutate(
      xmin = offset, # left edge
      xmax = cum_end, # right edge
      fill = ifelse(row_number() %% 2 == 0, "grey98", "white")
    )
  
  # Strip haplotype suffix for axis labels
  # chr01_A1 -> chr01
  # chr08_B_chr15_B -> chr08-chr15  (fusion chromosome)
  chr_labels <- chr_sizes$Chr %>%
    str_replace("(chr[0-9]+)_[AB][0-9]*_(chr[0-9]+)_[AB][0-9]*", "\\1-\\2") %>%
    str_replace("_[AB][0-9]*$", "")
  
  # Shared chromosome background and divider layers added to every panel
  bg <- list(
    geom_rect(data = chr_rects,
              aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = fill),
              alpha = 0.5, inherit.aes = FALSE),
    scale_fill_identity(),   # use fill column values directly as colours
    geom_vline(data = chr_sizes,
               aes(xintercept = cum_end),
               colour = "grey70", linewidth = 0.3)
  )
  
  # Shared x-axis scale applied to all panels; labels only shown on the bottom panel
  x_scale <- scale_x_continuous(
    breaks = chr_sizes$chr_mid,  # tick at centre of each chromosome
    labels = chr_labels,
    expand = c(0.01, 0),
    limits = c(0, x_max)
  )
  
  # Remove x-axis from upper panels so it appears only once at the bottom
  hide_x <- theme(
    axis.text.x  = element_blank(),
    axis.title.x = element_blank(),
    axis.ticks.x = element_blank()
  )
  
  # x-axis theme for the bottom panel only
  show_x <- theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7))
  
  # ── Helper: HEB panel for one tissue ─────────────────────────────────────
  # Draws nondominant genes in grey behind, dominant genes in tissue colour on top
  # show_title: only the top panel (Leg) gets the figure title
  dominance_colours <- c("A_dominant" = "#0072B2", "B_dominant" = "#D55E04")
  
  make_heb <- function(tissue_name, show_title = FALSE,
                       smooth_dat = NULL, smooth_colour = "black") {
    dat <- combined %>% filter(tissue == tissue_name)
    p <- ggplot() +
      bg +
      geom_point(data = dat %>% filter(dominance == "Nondominant"),
                 aes(x = cum_pos, y = log2FoldChange),
                 colour = "grey75", size = 0.5, alpha = 0.3) +
      geom_point(data = dat %>% filter(dominance != "Nondominant"),
                 aes(x = cum_pos, y = log2FoldChange, colour = dominance),
                 size = 1.3, alpha = 0.9) +
      scale_colour_manual(values = dominance_colours) +
      geom_hline(yintercept = 0, linetype = "dashed",
                 linewidth = 0.4, colour = "black") +
      x_scale + hide_x +
      theme_classic(base_size = 11) +
      theme(panel.grid.major.y = element_line(colour = "grey95", linewidth = 0.3),
            legend.position    = "top") +
      labs(y = paste0(tissue_name, "\nlog2FC (A/B)"), colour = NULL)
    if (!is.null(smooth_dat)) {
      p <- p + geom_line(data = smooth_dat %>% filter(tissue == tissue_name),
                         aes(x = cum_pos, y = smooth_lfc),
                         colour = smooth_colour, linewidth = 0.7, alpha = 0.85)
    }
    if (show_title) p <- p + labs(title = title)
    p
  }
  
  # smooth a track df by rolling mean per chromosome
  # k: number of neighboring 1Mb windows to average
  smooth_track <- function(df, y_col, k = 10) {
    df %>%
      group_by(Chr) %>%
      mutate({{ y_col }} := rollapply({{ y_col }}, width = k, FUN = mean,
                                      fill = NA, align = "center", na.rm = TRUE)) %>%
      ungroup() %>%
      filter(!is.na({{ y_col }}))
  }  
  
  # smooth to k windows before plotting (k= 10 = 5Mb rolling mean)
  gene_filt   <- smooth_track(gene_filt,   gene_count,   k = 10)
  repeat_filt <- smooth_track(repeat_filt, frac_covered, k = 10)
  
  # ── Helper: single genomic track panel (raw scale) ───────────────────────
  # y_col:      bare column name to plot on y-axis (unquoted, uses tidy eval)
  # line_col:   hex colour for the line
  # y_lab:      y-axis label
  # median_val: if non-NULL, adds a dotted horizontal line at the genome-wide
  #             median so regions above/below are immediately visible
  # bottom:     if TRUE, shows x-axis labels (used only on the last panel)
  make_track <- function(df, y_col, line_col, y_lab,
                         median_val = NULL, bottom = FALSE) {
    p <- ggplot(df, aes(x = cum_pos, y = {{ y_col }})) +
      bg +
      geom_line(colour = line_col, linewidth = 0.4, alpha = 0.85) +
      x_scale +
      theme_classic(base_size = 9) +
      theme(axis.text.y = element_text(size = 7)) +
      labs(y = y_lab)
    
    if (!is.null(median_val)) {
      # dotted line marks the genome-wide median density for this haplotype
      p <- p + geom_hline(yintercept = median_val,
                          linetype = "dotted", linewidth = 0.4, colour = "grey40")
    }
    
    if (bottom) p + show_x + labs(x = "Chromosome") else p + hide_x
  }
  
  # ── Build all five panels ─────────────────────────────────────────────────
  
  p_leg   <- make_heb("Leg",   show_title = TRUE,
                      smooth_dat = smooth_dat, smooth_colour = smooth_colour)
  p_ovary <- make_heb("Ovary", show_title = FALSE,
                      smooth_dat = smooth_dat, smooth_colour = smooth_colour)
  p_gene   <- make_track(gene_filt,   gene_count,    "#009E73", "Gene\ndensity",
                         median_val = gene_median)
  p_repeat <- make_track(repeat_filt, frac_covered,  "#9370DB", "Repeat\nfraction",
                         median_val = repeat_median)

  # Stack panels using patchwork /
  # HEB panels are tall; track panels are smaller
  (p_leg / p_ovary / p_gene / p_repeat) +
    plot_layout(heights = c(3, 3, 1.2, 1.2))
}


## AXG -------------------------------------------------------------------------

axg_A1_layout <- build_chr_layout("axg_A1")
axg_B_layout  <- build_chr_layout("axg_B")

axg_A1_genes   <- load_gene_density("axg_A1")
axg_A1_repeats <- load_repeat_density("axg_A1")

axg_B_genes    <- load_gene_density("axg_B")
axg_B_repeats  <- load_repeat_density("axg_B")

axg_A1_legs_all  <- get_all_coords_lfc(axg_vcf_legs,  axg_A1_vcf_counts, "axg_A1",   "Leg")
axg_A1_ovary_all <- get_all_coords_lfc(axg_vcf_ovary, axg_A1_vcf_counts, "axg_A1",   "Ovary")
axg_B_legs_all   <- get_all_coords_lfc(axg_vcf_legs,  axg_B_vcf_counts,  "axg_A3_B", "Leg")
axg_B_ovary_all  <- get_all_coords_lfc(axg_vcf_ovary, axg_B_vcf_counts,  "axg_A3_B", "Ovary")

axg_A1_plot <- prep_heb_plot_df(axg_A1_legs_all, axg_A1_ovary_all, axg_A1_layout)
axg_B_plot  <- prep_heb_plot_df(axg_B_legs_all,  axg_B_ovary_all,  axg_B_layout)

p_axg_A1 <- plot_heb_with_tracks(axg_A1_plot, axg_A1_genes, axg_A1_repeats,
                                 "AXG - HEB along chromosomes (A1 reference)")
p_axg_B  <- plot_heb_with_tracks(axg_B_plot,  axg_B_genes,  axg_B_repeats,
                                 "AXG - HEB along chromosomes (B reference)")

ggsave(file.path(OUT_PLOT, "HEB_tracks_AXG_A1.pdf"), p_axg_A1, width = 16, height = 14, dpi = 600)
ggsave(file.path(OUT_PLOT, "HEB_tracks_AXG_B.pdf"),  p_axg_B,  width = 16, height = 14, dpi = 600)


## AXP WB ----------------------------------------------------------------------

axp_A1_layout <- build_chr_layout("axp_A1")
axp_B_layout  <- build_chr_layout("axp_B")

axp_A1_genes   <- load_gene_density("axp_A1")
axp_A1_repeats <- load_repeat_density("axp_A1_nounloc")

axp_B_genes    <- load_gene_density("axp_B")
axp_B_repeats  <- load_repeat_density("axp_B")

axp_A1_legs_all  <- get_all_coords_lfc(axp_WB_vcf_legs,  axp_A1_vcf_counts, "axp_A1", "Leg")
axp_A1_ovary_all <- get_all_coords_lfc(axp_WB_vcf_ovary, axp_A1_vcf_counts, "axp_A1", "Ovary")
axp_B_legs_all   <- get_all_coords_lfc(axp_WB_vcf_legs,  axp_B_vcf_counts,  "axp_B",  "Leg")
axp_B_ovary_all  <- get_all_coords_lfc(axp_WB_vcf_ovary, axp_B_vcf_counts,  "axp_B",  "Ovary")

axp_A1_plot <- prep_heb_plot_df(axp_A1_legs_all, axp_A1_ovary_all, axp_A1_layout)
axp_B_plot  <- prep_heb_plot_df(axp_B_legs_all,  axp_B_ovary_all,  axp_B_layout)

p_axp_A1 <- plot_heb_with_tracks(axp_A1_plot, axp_A1_genes, axp_A1_repeats,
                                 "AXP WB - HEB along chromosomes (A1 reference)")
p_axp_B  <- plot_heb_with_tracks(axp_B_plot,  axp_B_genes,  axp_B_repeats,
                                 "AXP WB - HEB along chromosomes (B reference)")

ggsave(file.path(OUT_PLOT, "HEB_tracks_AXP_WB_A1.pdf"), p_axp_A1, width = 16, height = 14, dpi = 600)
ggsave(file.path(OUT_PLOT, "HEB_tracks_AXP_WB_B.pdf"),  p_axp_B,  width = 16, height = 14, dpi = 600)


## AXI WB ----------------------------------------------------------------------

axi_A_layout  <- build_chr_layout("axi_A")
axi_B1_layout <- build_chr_layout("axi_B1")

axi_A_genes   <- load_gene_density("axi_A")
axi_A_repeats <- load_repeat_density("axi_A")

axi_B1_genes   <- load_gene_density("axi_B1")
axi_B1_repeats <- load_repeat_density("axi_B1")

axi_WB_A_legs_all  <- get_all_coords_lfc(axi_WB_vcf_legs,  axi_WB_A_vcf_counts,  "axi_A",  "Leg")
axi_WB_A_ovary_all <- get_all_coords_lfc(axi_WB_vcf_ovary, axi_WB_A_vcf_counts,  "axi_A",  "Ovary")
axi_WB_B_legs_all  <- get_all_coords_lfc(axi_WB_vcf_legs,  axi_WB_B1_vcf_counts, "axi_B1", "Leg")
axi_WB_B_ovary_all <- get_all_coords_lfc(axi_WB_vcf_ovary, axi_WB_B1_vcf_counts, "axi_B1", "Ovary")

axi_WB_A_plot <- prep_heb_plot_df(axi_WB_A_legs_all, axi_WB_A_ovary_all, axi_A_layout)
axi_WB_B_plot <- prep_heb_plot_df(axi_WB_B_legs_all, axi_WB_B_ovary_all, axi_B1_layout)

p_axi_WB_A <- plot_heb_with_tracks(axi_WB_A_plot, axi_A_genes, axi_A_repeats,
                                   "AXI WB - HEB along chromosomes (A reference)")
p_axi_WB_B <- plot_heb_with_tracks(axi_WB_B_plot, axi_B1_genes, axi_B1_repeats,
                                   "AXI WB - HEB along chromosomes (B1 reference)")

ggsave(file.path(OUT_PLOT, "HEB_tracks_AXI_WB_A.pdf"),  p_axi_WB_A, width = 16, height = 14, dpi = 600)
ggsave(file.path(OUT_PLOT, "HEB_tracks_AXI_WB_B1.pdf"), p_axi_WB_B, width = 16, height = 14, dpi = 600)


## AXI PG ----------------------------------------------------------------------
# Same reference as AXI WB — reuse axi_A_* and axi_B1_* track objects

axi_PG_A_legs_all  <- get_all_coords_lfc(axi_PG_vcf_legs,  axi_PG_A_vcf_counts,  "axi_A",  "Leg")
axi_PG_A_ovary_all <- get_all_coords_lfc(axi_PG_vcf_ovary, axi_PG_A_vcf_counts,  "axi_A",  "Ovary")
axi_PG_B_legs_all  <- get_all_coords_lfc(axi_PG_vcf_legs,  axi_PG_B1_vcf_counts, "axi_B1", "Leg")
axi_PG_B_ovary_all <- get_all_coords_lfc(axi_PG_vcf_ovary, axi_PG_B1_vcf_counts, "axi_B1", "Ovary")

axi_PG_A_plot <- prep_heb_plot_df(axi_PG_A_legs_all, axi_PG_A_ovary_all, axi_A_layout)
axi_PG_B_plot <- prep_heb_plot_df(axi_PG_B_legs_all, axi_PG_B_ovary_all, axi_B1_layout)

p_axi_PG_A <- plot_heb_with_tracks(axi_PG_A_plot, axi_A_genes, axi_A_repeats,
                                   "AXI PG - HEB along chromosomes (A reference)")
p_axi_PG_B <- plot_heb_with_tracks(axi_PG_B_plot, axi_B1_genes, axi_B1_repeats,
                                   "AXI PG - HEB along chromosomes (B1 reference)")

ggsave(file.path(OUT_PLOT, "HEB_tracks_AXI_PG_A.pdf"),  p_axi_PG_A, width = 16, height = 14, dpi = 600)
ggsave(file.path(OUT_PLOT, "HEB_tracks_AXI_PG_B1.pdf"), p_axi_PG_B, width = 16, height = 14, dpi = 600)


# 20. HEB smoothing along chromosomes ----------------------------------------


# Function to fit LOESS per chromosome with span derived from genes_per_fit
# genes_per_fit: number of neighboring genes used in each local regression
# max_gap_mb: how large a genomic gap is allowed before breaking the smoothed line

loess_per_chr <- function(dat, genes_per_fit = 30, max_gap_mb = 1) {
  # input is the plot df created above
  dat %>% 
    filter(!is.na(log2FoldChange)) %>%
    # order genes by chromosome and genomic position
    arrange(Chr, cum_pos) %>%
    group_by(Chr) %>%
    # runs the following for each chromosome
    group_modify(~{
      # span determines the proportion of genes used for each local fit
      # e.g: chromosome with 1000 genes and I want 50 genes per fit, then span is 0.05
      span <- min(genes_per_fit / nrow(.x), 1)
      # model calculates log2FC along genomic position
      # degree 1 uses local linear regression
      fit  <- loess(log2FoldChange ~ cum_pos, data = .x,
                    span = span, degree = 1)
      # gives a smoothed log2FC for each genomic position
      pred <- predict(fit, .x$cum_pos)
      # clips extreme predictions at chromosome ends or sparse regions
      pred <- pmax(pmin(pred, 5), -5)
      # computes distance between neighboring genes
      # any gap larger than max_gap_mb is flagged
      # sets NA on both sides of gaps wider than max_gap_mb so line breaks cleanly
      gaps_after  <- c(FALSE, diff(.x$cum_pos) > max_gap_mb * 1e6)
      gaps_before <- c(diff(.x$cum_pos) > max_gap_mb * 1e6, FALSE)
      pred[gaps_after | gaps_before] <- NA
      # create a df with genomic position and smoothed log2FC
      tibble(cum_pos    = .x$cum_pos,
             smooth_lfc = pred)
    }) %>%
    ungroup() %>%
    filter(!is.na(smooth_lfc))
}

# Run LOESS on both tissues separately and stack into one df
make_smooth_loess <- function(plot_list, genes_per_fit = 30, max_gap_mb = 1) {
  combined <- plot_list$data
  bind_rows(
    loess_per_chr(combined %>% filter(tissue == "Leg"),
                  genes_per_fit, max_gap_mb) %>% mutate(tissue = "Leg"),
    loess_per_chr(combined %>% filter(tissue == "Ovary"),
                  genes_per_fit, max_gap_mb) %>% mutate(tissue = "Ovary")
  )
}


# AXG 
# gene count attempted: 10, 25, 30, 35, 40, 50, 100 
# 40 genes per fit chosen as optimal — smooth enough to reveal regional trends
# without flattening genuine sub-chromosomal variation
OUT_PLOT <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/2_commonOrtho_paj0.5_min10counts/HEB_along_chr"

for (g in c(10, 25, 30, 35, 40, 50, 100)) {
  message("AXG A1 LOESS: ", g, " genes per fit")
  p <- plot_heb_with_tracks(
    axg_A1_plot, axg_A1_genes, axg_A1_repeats,
    title      = paste0("AXG A1 - LOESS (", g, " genes per fit)"),
    smooth_dat = make_smooth_loess(axg_A1_plot, genes_per_fit = g)
  )
  ggsave(file.path(OUT_PLOT, paste0("axg_A_loess_", g, "genes.pdf")),
         p, device = cairo_pdf, width = 16, height = 14, dpi = 600)
}

for (g in c(30, 50)) {
  message("AXG B LOESS: ", g, " genes per fit")
  p <- plot_heb_with_tracks(
    axg_B_plot, axg_B_genes, axg_B_repeats,
    title      = paste0("AXG B - LOESS (", g, " genes per fit)"),
    smooth_dat = make_smooth_loess(axg_B_plot, genes_per_fit = g)
  )
  ggsave(file.path(OUT_PLOT, paste0("axg_B_loess_", g, "genes.pdf")),
         p, device = cairo_pdf, width = 16, height = 14, dpi = 600)
}


# All lineages - chosen parameters 
best_genes_per_fit <- 50
best_max_gap_mb    <- 1

lineages <- list(
  list(axg_A1_plot,   axg_A1_genes,  axg_A1_repeats,  "axg_A"),
  list(axg_B_plot,    axg_B_genes,   axg_B_repeats,   "axg_B"),
  list(axp_A1_plot,   axp_A1_genes,  axp_A1_repeats,  "axp_WB_A"),
  list(axp_B_plot,    axp_B_genes,   axp_B_repeats,   "axp_WB_B"),
  list(axi_WB_A_plot, axi_A_genes,   axi_A_repeats,   "axi_WB_A"),
  list(axi_WB_B_plot, axi_B1_genes,  axi_B1_repeats,  "axi_WB_B"),
  list(axi_PG_A_plot, axi_A_genes,   axi_A_repeats,   "axi_PG_A"),
  list(axi_PG_B_plot, axi_B1_genes,  axi_B1_repeats,  "axi_PG_B")
)

for (lin in lineages) {
  message("Processing ", lin[[4]], "...")
  p <- plot_heb_with_tracks(
    heb_plot_list = lin[[1]],
    gene_df       = lin[[2]],
    repeat_df     = lin[[3]],
    title         = paste0(lin[[4]], " - LOESS (", best_genes_per_fit, " genes per fit)"),
    smooth_dat    = make_smooth_loess(lin[[1]],
                                      genes_per_fit = best_genes_per_fit,
                                      max_gap_mb    = best_max_gap_mb)
  )
  ggsave(file.path(OUT_PLOT, paste0("HEB_loess_", lin[[4]], ".pdf")),
         p, device = cairo_pdf, width = 16, height = 14, dpi = 600)
}


# 21. HEB with non reciprocal monophyly track ---------------------------------------

# Get coordinates of removed OGs

# Inputs are: (1) list of OGs to remove, (2) counts df, 
# (3) column in sco df corresponding to the hap, 
# (4) layouts df which contains chr size, number, offset, cum_end, chr_mid

get_gc_coords <- function(og_remove, counts_df, sco_col, chr_layout) {
  # get gene IDs for removed OGs from the SCO table
  gene_ids <- sco[[sco_col]][match(og_remove, sco$Orthogroup)] %>%
    gsub("\\.t\\d+$", "", .) %>%
    na.omit()
  # from the counts dataframe, extract the chr, start, end, midpoint for the flagged OG genes
  counts_df %>%
    filter(Geneid %in% gene_ids) %>%
    dplyr::select(Geneid, Chr, Start, End) %>%
    mutate(
      Chr      = map_chr(str_split(Chr,   ";"), 1),
      Start    = map_dbl(str_split(Start, ";"), ~min(as.numeric(.x))),
      End      = map_dbl(str_split(End,   ";"), ~max(as.numeric(.x))),
      midpoint = (Start + End) / 2
    ) %>%
    filter(str_detect(Chr, "^chr[0-9]")) %>%
    # rename offset to chr_offset to avoid conflict with stats::offset function
    left_join(chr_layout %>% select(Chr, chr_offset = offset), by = "Chr") %>%
    filter(!is.na(chr_offset)) %>%
    mutate(
      cum_start = Start + chr_offset,
      cum_end   = End   + chr_offset
    )
}


# Update plot function: Plot HEB panels for each tissue and genomic tracks below
plot_heb_with_tracks <- function(heb_plot_list, gene_df, repeat_df, title,
                                 smooth_dat = NULL, smooth_colour = "#555555",
                                 gc_df = NULL) {
  # telo_df removed — telomere track dropped
  # gc_df: optional df from get_gc_coords() — draws gene conversion density track
  # genes are too small to draw individually at chromosome scale (median 30kb)
  # so density is shown as counts per 1Mb window instead
  
  combined  <- heb_plot_list$data
  chr_sizes <- heb_plot_list$chr_sizes
  heb_chrs  <- chr_sizes$Chr
  x_max     <- max(chr_sizes$cum_end)
  
  # shared base themes — panel.border = element_blank() removes dark outline
  # that theme_classic adds around each panel
  base_theme_heb   <- theme_classic(base_size = 11) + theme(panel.border = element_blank())
  base_theme_track <- theme_classic(base_size = 9)  + theme(panel.border = element_blank())
  
  # Filter track data to HEB chromosomes only, then add cum_pos
  gene_filt   <- gene_df   %>% filter(Chr %in% heb_chrs) %>% add_cum_pos(chr_sizes)
  repeat_filt <- repeat_df %>% filter(Chr %in% heb_chrs) %>% add_cum_pos(chr_sizes)
  
  # Genome-wide medians for reference dotted lines
  gene_median   <- median(gene_filt$gene_count,    na.rm = TRUE)
  repeat_median <- median(repeat_filt$frac_covered, na.rm = TRUE)
  
  # Build a df of alternating grey/white rectangles, one per chromosome
  chr_rects <- chr_sizes %>%
    mutate(
      xmin = offset,
      xmax = cum_end,
      fill = ifelse(row_number() %% 2 == 0, "grey92", "white")
    )
  
  # Strip haplotype suffix for axis labels
  # chr01_A1 → chr01; chr08_B_chr15_B → chr08-chr15
  chr_labels <- chr_sizes$Chr %>%
    str_replace("(chr[0-9]+)_[AB][0-9]*_(chr[0-9]+)_[AB][0-9]*", "\\1-\\2") %>%
    str_replace("_[AB][0-9]*$", "")
  
  # Shared chromosome background and divider layers added to every panel
  bg <- list(
    geom_rect(data = chr_rects,
              aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = fill),
              colour = NA, alpha = 0.5, inherit.aes = FALSE),
    scale_fill_identity(),
    geom_vline(data = chr_sizes,
               aes(xintercept = cum_end),
               colour = "grey70", linewidth = 0.3)
  )
  
  # Shared x-axis scale; labels only on bottom panel
  x_scale <- scale_x_continuous(
    breaks = chr_sizes$chr_mid,
    labels = chr_labels,
    expand = c(0.01, 0),
    limits = c(0, x_max)
  )
  
  hide_x <- theme(
    axis.text.x  = element_blank(),
    axis.title.x = element_blank(),
    axis.ticks.x = element_blank()
  )
  
  show_x <- theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7))
  
  # ── Helper: HEB panel for one tissue ─────────────────────────────────────
  # Draws nondominant genes in grey behind, dominant genes coloured by dominance
  # A_dominant = blue, B_dominant = orange — consistent across both tissue panels
  # show_title: only the top panel (Leg) gets the figure title
  dominance_colours <- c("A_dominant" = "#0072B2", "B_dominant" = "#D55E00")
  
  make_heb <- function(tissue_name, show_title = FALSE,
                       smooth_dat = NULL, smooth_colour = "#555555") {
    dat <- combined %>% filter(tissue == tissue_name)
    p <- ggplot() +
      bg +
      geom_point(data = dat %>% filter(dominance == "Nondominant"),
                 aes(x = cum_pos, y = log2FoldChange),
                 colour = "grey75", size = 0.5, alpha = 0.3) +
      geom_point(data = dat %>% filter(dominance != "Nondominant"),
                 aes(x = cum_pos, y = log2FoldChange, colour = dominance),
                 size = 1.3, alpha = 0.9) +
      scale_colour_manual(values = dominance_colours) +
      geom_hline(yintercept = 0, linetype = "dashed",
                 linewidth = 0.4, colour = "black") +
      x_scale + hide_x +
      base_theme_heb +
      theme(panel.grid.major.y = element_line(colour = "grey95", linewidth = 0.3),
            legend.position    = "top") +
      labs(y = paste0(tissue_name, "\nlog2FC (A/B)"), colour = NULL)
    # overlay LOESS smoothed line if provided — drawn after scale_colour_manual
    # inherit.aes = FALSE prevents smooth line colour being caught by the dominance scale
    if (!is.null(smooth_dat)) {
      p <- p + geom_line(data = smooth_dat %>% filter(tissue == tissue_name),
                         aes(x = cum_pos, y = smooth_lfc),
                         colour = smooth_colour, linewidth = 0.7, alpha = 0.85,
                         inherit.aes = FALSE)
    }
    if (show_title) p <- p + labs(title = title)
    p
  }
  
  # ── Helper: smooth track lines ────────────────────────────────────────────
  # k: number of neighbouring 1Mb windows to average (k=10 = 10Mb rolling mean)
  smooth_track <- function(df, y_col, k = 10) {
    df %>%
      group_by(Chr) %>%
      mutate({{ y_col }} := rollapply({{ y_col }}, width = k, FUN = mean,
                                      fill = NA, align = "center", na.rm = TRUE)) %>%
      ungroup() %>%
      filter(!is.na({{ y_col }}))
  }
  
  gene_filt   <- smooth_track(gene_filt,   gene_count,   k = 10)
  repeat_filt <- smooth_track(repeat_filt, frac_covered, k = 10)
  
  # ── Helper: genomic track line panel ─────────────────────────────────────
  # y_col:      bare column name to plot on y-axis (unquoted, uses tidy eval)
  # line_col:   hex colour for the line
  # y_lab:      y-axis label
  # median_val: if non-NULL, adds a dotted horizontal line at the genome-wide
  #             median so regions above/below are immediately visible
  # bottom:     if TRUE, shows x-axis labels (used only on the last panel)
  make_track <- function(df, y_col, line_col, y_lab,
                         median_val = NULL, bottom = FALSE) {
    p <- ggplot(df, aes(x = cum_pos, y = {{ y_col }})) +
      bg +
      geom_line(colour = line_col, linewidth = 0.4, alpha = 0.85) +
      x_scale +
      base_theme_track +
      theme(axis.text.y  = element_text(size = 7),
            panel.border = element_blank()) +
      labs(y = y_lab)
    if (!is.null(median_val)) {
      # dotted line marks the genome-wide median density for this haplotype
      p <- p + geom_hline(yintercept = median_val,
                          linetype = "dotted", linewidth = 0.4, colour = "grey40")
    }
    if (bottom) p + show_x + labs(x = "Chromosome") else p + hide_x
  }
  
  # ── Helper: gene conversion density track ────────────────────────────────
  # Individual genes are too small to see at chromosome scale (median 30kb)
  # so counts are aggregated into 1Mb windows and shown as a bar track.
  # cum_pos of each bin centre = floor(cum_start / 1Mb) * 1Mb + 0.5Mb
  make_gc_density_track <- function(df) {
    gc_filt <- df %>% filter(Chr %in% heb_chrs)
    gc_density <- gc_filt %>%
      mutate(cum_pos = floor(cum_start / 1e6) * 1e6 + 5e5) %>%
      group_by(Chr, cum_pos) %>%
      summarise(n_genes = n(), .groups = "drop")
    ggplot(gc_density) +
      bg +
      geom_col(aes(x = cum_pos, y = n_genes),
               fill = "#CC79A7", width = 9e5, alpha = 0.8) +
      x_scale + show_x +
      labs(x = "Chromosome", y = "Non-recip.\nmonophyly\n(n/Mb)") +
      base_theme_track +
      theme(axis.text.y   = element_text(size = 7),
            axis.title.y  = element_text(size = 8, margin = margin(r = 4)),
            axis.text.x   = element_text(angle = 45, hjust = 1, size = 7),
            panel.border  = element_blank(),
            plot.margin   = margin(t = 8, r = 5, b = 5, l = 5))
  }
  
  # ── Build panels ──────────────────────────────────────────────────────────
  
  p_leg   <- make_heb("Leg",   show_title = TRUE,
                      smooth_dat = smooth_dat, smooth_colour = smooth_colour)
  p_ovary <- make_heb("Ovary", show_title = FALSE,
                      smooth_dat = smooth_dat, smooth_colour = smooth_colour)
  p_gene   <- make_track(gene_filt,   gene_count,   "#009E73", "Gene\ncount",
                         median_val = gene_median)
  p_repeat <- make_track(repeat_filt, frac_covered, "#9370DB", "Repeat\nfraction",
                         median_val = repeat_median)
  p_gc     <- make_gc_density_track(gc_df)
  
  # Stack: HEB panels tall, genomic tracks small, gene conversion at bottom
  (p_leg / p_ovary / p_gene / p_repeat / p_gc) +
    plot_layout(heights = c(3, 3, 1.2, 1.2, 1.1))
}


# AXG 
axg_A1_gc <- get_gc_coords(og_remove, axg_A1_vcf_counts, "axg_A1",   axg_A1_layout)
axg_B_gc  <- get_gc_coords(og_remove, axg_B_vcf_counts,  "axg_A3_B", axg_B_layout)

p_axg_A1_gc <- plot_heb_with_tracks(
  axg_A1_plot, axg_A1_genes, axg_A1_repeats,
  title      = "AXG - HEB along A1 reference",
  smooth_dat = make_smooth_loess(axg_A1_plot, genes_per_fit = 50),
  gc_df      = axg_A1_gc
)
p_axg_B_gc <- plot_heb_with_tracks(
  axg_B_plot, axg_B_genes, axg_B_repeats,
  title      = "AXG - HEB along B reference",
  smooth_dat = make_smooth_loess(axg_B_plot, genes_per_fit = 50),  # fixed: was axg_A1_plot
  gc_df      = axg_B_gc
)

ggsave(file.path(OUT_PLOT, "HEB_alltracks_AXG_A1.pdf"), p_axg_A1_gc,
       device = cairo_pdf, width = 16, height = 14, dpi = 600)
ggsave(file.path(OUT_PLOT, "HEB_alltracks_AXG_B.pdf"),  p_axg_B_gc,
       device = cairo_pdf, width = 16, height = 14, dpi = 600)


# AXP
axp_A1_gc <- get_gc_coords(og_remove, axp_A1_vcf_counts, "axp_A1", axp_A1_layout)
axp_B_gc  <- get_gc_coords(og_remove, axp_B_vcf_counts,  "axp_B",  axp_B_layout)

p_axp_A1_gc <- plot_heb_with_tracks(
  axp_A1_plot, axp_A1_genes, axp_A1_repeats,
  title      = "AXP WB - HEB along A1 reference",
  smooth_dat = make_smooth_loess(axp_A1_plot, genes_per_fit = 50),
  gc_df      = axp_A1_gc
)
p_axp_B_gc <- plot_heb_with_tracks(
  axp_B_plot, axp_B_genes, axp_B_repeats,
  title      = "AXP WB - HEB along B reference",
  smooth_dat = make_smooth_loess(axp_B_plot, genes_per_fit = 50),
  gc_df      = axp_B_gc
)

ggsave(file.path(OUT_PLOT, "HEB_alltracks_AXP_WB_A1.pdf"), p_axp_A1_gc,
       device = cairo_pdf, width = 16, height = 14, dpi = 600)
ggsave(file.path(OUT_PLOT, "HEB_alltracks_AXP_WB_B.pdf"),  p_axp_B_gc,
       device = cairo_pdf, width = 16, height = 14, dpi = 600)


# AXI WB
axi_A_gc  <- get_gc_coords(og_remove, axi_WB_A_vcf_counts,  "axi_A",  axi_A_layout)
axi_B1_gc <- get_gc_coords(og_remove, axi_WB_B1_vcf_counts, "axi_B1", axi_B1_layout)

p_axi_WB_A_gc <- plot_heb_with_tracks(
  axi_WB_A_plot, axi_A_genes, axi_A_repeats,
  title      = "AXI WB - HEB along A reference",
  smooth_dat = make_smooth_loess(axi_WB_A_plot, genes_per_fit = 50),
  gc_df      = axi_A_gc
)
p_axi_WB_B_gc <- plot_heb_with_tracks(
  axi_WB_B_plot, axi_B1_genes, axi_B1_repeats,
  title      = "AXI WB - HEB along B1 reference",
  smooth_dat = make_smooth_loess(axi_WB_B_plot, genes_per_fit = 50),
  gc_df      = axi_B1_gc
)

ggsave(file.path(OUT_PLOT, "HEB_alltracks_AXI_WB_A.pdf"),  p_axi_WB_A_gc,
       device = cairo_pdf, width = 16, height = 14, dpi = 600)
ggsave(file.path(OUT_PLOT, "HEB_alltracks_AXI_WB_B.pdf"), p_axi_WB_B_gc,
       device = cairo_pdf, width = 16, height = 14, dpi = 600)


# AXI PG 
# reuses axi_A_gc and axi_B1_gc from AXI WB above since it uses the same reference genome
p_axi_PG_A_gc <- plot_heb_with_tracks(
  axi_PG_A_plot, axi_A_genes, axi_A_repeats,
  title      = "AXI PG - HEB along A reference",
  smooth_dat = make_smooth_loess(axi_PG_A_plot, genes_per_fit = 50),
  gc_df      = axi_A_gc
)
p_axi_PG_B_gc <- plot_heb_with_tracks(
  axi_PG_B_plot, axi_B1_genes, axi_B1_repeats,
  title      = "AXI PG - HEB along B reference",
  smooth_dat = make_smooth_loess(axi_PG_B_plot, genes_per_fit = 50),
  gc_df      = axi_B1_gc
)

ggsave(file.path(OUT_PLOT, "HEB_alltracks_AXI_PG_A.pdf"),  p_axi_PG_A_gc,
       device = cairo_pdf, width = 16, height = 14, dpi = 600)
ggsave(file.path(OUT_PLOT, "HEB_alltracks_AXI_PG_B.pdf"), p_axi_PG_B_gc,
       device = cairo_pdf, width = 16, height = 14, dpi = 600)


# total length of removed OGs in the genome
og_remove_coords <- get_gc_coords(og_remove, axg_A1_vcf_counts, "axg_A1", axg_A1_layout)

og_remove_coords %>%
  mutate(gene_length_kb = (End - Start) / 1000) %>%
  summarise(
    n_genes          = n(),
    total_length_Mb  = sum(gene_length_kb) / 1000,
    min_kb           = min(gene_length_kb),
    median_kb        = median(gene_length_kb),
    max_kb           = max(gene_length_kb)
  )

## 998  36.6 Mb   0.431 kb min      30.3 kb median   220 kb max


# all OGs before phylo filter = kept + removed
all_ogs <- c(common_ogs_vcf, og_remove)

all_og_coords <- get_gc_coords(all_ogs, axg_A1_vcf_counts, "axg_A1", axg_A1_layout)

all_og_coords %>%
  mutate(gene_length_kb = (End - Start) / 1000) %>%
  summarise(
    n_genes         = n(),
    total_length_kb = sum(gene_length_kb),
    total_length_Mb = sum(gene_length_kb) / 1000
  )

# 7526  321 Mb


# 21b. HEB along genome - nicer plots --------------------------------

# Template layout: one block per haplotype (A, B), stacked tracks,
# chromosome names on top, position (Mb) per chromosome at the bottom,
# horizontal track labels on the left, legends collected on the right.
# Needs (from sections 19-21): *_plot lists from prep_heb_plot_df(),
# load_gene_density(), load_repeat_density(), get_gc_coords(), make_smooth_loess(),
# og_remove, common_ogs_vcf, *_vcf_counts, *_layout


OUT_GENOME <- file.path(OUT_PLOT, "genome_tracks")
dir.create(OUT_GENOME, showWarnings = FALSE, recursive = TRUE)


## Colours and labels ----
heb_cols <- c("A_dominant" = "#0072B2", "B_dominant" = "#D55E00", "Nondominant" = "grey88")
heb_labs <- c("A_dominant" = "A-biased", "B_dominant" = "B-biased", "Nondominant" = "Unbiased")
nrm_cols <- c("Reciprocal monophyly" = "grey88", "Non-reciprocal monophyly" = "#D62839")


## Shared theme ----
theme_genome <- theme_bw(base_size = 12) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    panel.grid.major.y = element_line(colour = "grey94", linewidth = 0.3),
    panel.border       = element_rect(colour = "grey85", fill = NA, linewidth = 0.3),  # light chr dividers
    panel.spacing.x    = unit(0, "pt"),                  # chromosomes sit side by side
    strip.background   = element_blank(),
    strip.text.x       = element_text(size = 10, margin = margin(b = 2)),
    axis.title.y       = element_text(angle = 0, vjust = 0.5, hjust = 1, size = 12),  # horizontal track labels
    axis.title.x       = element_text(size = 12),
    axis.text.y        = element_text(size = 9, colour = "grey30"),
    axis.text.x        = element_text(size = 9, colour = "grey30"),
    axis.ticks         = element_line(colour = "grey70", linewidth = 0.3),
    legend.title       = element_text(face = "bold", size = 13),
    legend.text        = element_text(size = 12),
    legend.key.size    = unit(0.6, "cm"),
    plot.margin        = margin(1, 5, 1, 5)
  )

# x axis only on the bottom track, chromosome names only on the top track
no_x     <- theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
                  axis.title.x = element_blank())
no_strip <- theme(strip.text.x = element_blank())


## Plot one haplotype ----
# heb_plot_list: output of prep_heb_plot_df()
# nrm_df / kept_df: output of get_gc_coords() for removed / kept OGs
# smooth_dat: output of make_smooth_loess() (optional)
# y_lim: log2FC limits, values beyond are squished to the edge
plot_heb_genome <- function(heb_plot_list, gene_df, repeat_df, nrm_df, kept_df,
                            smooth_dat = NULL, hap_label = "A", y_lim = 5) {
  
  chr_sizes <- heb_plot_list$chr_sizes
  chr_lvls  <- chr_sizes$Chr
  
  # chr01_A1 -> chr01; chr08_B_chr15_B -> chr08-chr15
  chr_labs <- chr_lvls %>%
    str_replace("(chr[0-9]+)_[AB][0-9]*_(chr[0-9]+)_[AB][0-9]*", "\\1-\\2") %>%
    str_replace("_[AB][0-9]*$", "") %>%
    set_names(chr_lvls)
  
  # keep HEB chromosomes, fix their order and convert position to Mb
  prep <- function(df) {
    df %>%
      dplyr::filter(Chr %in% chr_lvls) %>%
      dplyr::mutate(Chr = factor(Chr, levels = chr_lvls), pos_mb = midpoint / 1e6)
  }
  
  # invisible points at 0 and chr end so every panel spans the whole chromosome
  chr_extent <- chr_sizes %>%
    dplyr::transmute(Chr = factor(Chr, levels = chr_lvls), start = 0, end = chr_size / 1e6) %>%
    tidyr::pivot_longer(c(start, end), values_to = "pos_mb")
  
  # layers shared by every track: one facet per chromosome, width = chr length
  base <- list(
    geom_blank(data = chr_extent, aes(x = pos_mb), inherit.aes = FALSE),
    facet_grid(. ~ Chr, scales = "free_x", space = "free_x",
               labeller = as_labeller(chr_labs)),
    scale_x_continuous(breaks = seq(100, 2000, by = 100), expand = c(0, 0)),
    theme_genome
  )
  
  ### HEB tracks ----
  heb <- prep(heb_plot_list$data) %>%
    dplyr::mutate(dominance = factor(dominance, levels = names(heb_cols)))
  
  # LOESS output has genome-wide cum_pos, convert back to position within chr
  if (!is.null(smooth_dat)) {
    smooth_dat <- smooth_dat %>%
      dplyr::left_join(chr_sizes %>% dplyr::select(Chr, offset), by = "Chr") %>%
      dplyr::mutate(midpoint = cum_pos - offset) %>%
      prep()
  }
  
  make_heb <- function(tissue_name) {
    d <- heb %>% dplyr::filter(tissue == tissue_name)
    p <- ggplot() +
      base +
      geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.3) +
      # unbiased genes behind, biased genes on top
      geom_point(data = d %>% dplyr::filter(dominance == "Nondominant"),
                 aes(pos_mb, log2FoldChange, colour = dominance), size = 0.4) +
      geom_point(data = d %>% dplyr::filter(dominance != "Nondominant"),
                 aes(pos_mb, log2FoldChange, colour = dominance), size = 0.8, alpha = 0.9) +
      scale_colour_manual(values = heb_cols, labels = heb_labs, name = "HEB", drop = FALSE) +
      scale_y_continuous(limits = c(-y_lim, y_lim), oob = scales::squish) +
      guides(colour = guide_legend(override.aes = list(size = 3.5, alpha = 1))) +
      labs(y = paste0(tissue_name, "\nlog2FC (A/B)"))
    if (!is.null(smooth_dat)) {
      p <- p + geom_line(data = smooth_dat %>% dplyr::filter(tissue == tissue_name),
                         aes(pos_mb, smooth_lfc, group = Chr),
                         colour = "grey20", linewidth = 0.5)
    }
    p
  }
  
  ### Gene and repeat density tracks ----
  # rolling mean per chromosome (k = 10 windows)
  roll <- function(df, col, k = 10) {
    df %>%
      dplyr::group_by(Chr) %>%
      dplyr::mutate({{ col }} := zoo::rollapply({{ col }}, k, mean, fill = NA,
                                                align = "center", na.rm = TRUE)) %>%
      dplyr::ungroup() %>%
      dplyr::filter(!is.na({{ col }}))
  }
  
  genes   <- prep(gene_df)
  repeats <- prep(repeat_df)
  gene_med   <- median(genes$gene_count,     na.rm = TRUE)   # genome-wide medians (raw)
  repeat_med <- median(repeats$frac_covered, na.rm = TRUE)
  genes   <- roll(genes,   gene_count)
  repeats <- roll(repeats, frac_covered)
  
  make_line <- function(df, col, line_col, y_lab, med) {
    ggplot(df, aes(pos_mb, {{ col }}, group = Chr)) +
      base +
      geom_hline(yintercept = med, linetype = "dotted", colour = "grey40", linewidth = 0.3) +
      geom_line(colour = line_col, linewidth = 0.4) +
      labs(y = y_lab)
  }
  
  ### Ortholog tree track (2 Mb bins) ----
  bin_counts <- function(df, type) {
    prep(df) %>%
      dplyr::mutate(pos_mb = floor(pos_mb / 2) * 2 + 1, type = type) %>%
      dplyr::count(Chr, pos_mb, type)
  }
  
  orth <- dplyr::bind_rows(
    bin_counts(kept_df, "Reciprocal monophyly"),       # drawn first (behind)
    bin_counts(nrm_df,  "Non-reciprocal monophyly")    # drawn on top
  ) %>%
    dplyr::mutate(type = factor(type, levels = names(nrm_cols)))
  
  p_orth <- ggplot(orth, aes(pos_mb, n, fill = type)) +
    base +
    geom_col(width = 1.8, position = "identity") +
    scale_fill_manual(values = nrm_cols, name = "Ortholog trees") +
    labs(y = "N ortho.\nper 2 Mb", x = "Position (Mb)")
  
  ### Stack tracks ----
  p_leg   <- make_heb("Leg")   + no_x
  p_ovary <- make_heb("Ovary") + no_x + no_strip
  p_gene  <- make_line(genes,   gene_count,   "#009E73", "Gene\ncount",      gene_med)   + no_x + no_strip
  p_rep   <- make_line(repeats, frac_covered, "#9370DB", "Repeat\nfraction", repeat_med) + no_x + no_strip
  p_orth  <- p_orth + no_strip
  
  (p_leg / p_ovary / p_gene / p_rep / p_orth) +
    plot_layout(heights = c(2, 2, 0.8, 0.8, 0.8), guides = "collect") +
    plot_annotation(title = hap_label,
                    theme = theme(plot.title = element_text(face = "bold", size = 14)))
}


## Helpers to build and save each population ----

# Build one haplotype block (NRM and kept OG coordinates from the same reference)
make_hap_plot <- function(plot_list, genes, repeats, counts, sco_col, layout, hap_label) {
  plot_heb_genome(
    plot_list, genes, repeats,
    nrm_df     = get_gc_coords(og_remove,      counts, sco_col, layout),
    kept_df    = get_gc_coords(common_ogs_vcf, counts, sco_col, layout),
    smooth_dat = make_smooth_loess(plot_list, genes_per_fit = 50),
    hap_label  = hap_label
  )
}

# Save one haplotype as its own figure
save_hap <- function(p, name, width = 16, height = 9) {
  ggsave(file.path(OUT_GENOME, paste0("HEB_genome_", name, ".pdf")), p,
         device = cairo_pdf, width = width, height = height)
  p
}


## AXG ----
p_axg_A <- save_hap(make_hap_plot(axg_A1_plot, axg_A1_genes, axg_A1_repeats, axg_A1_vcf_counts,
                                  "axg_A1",   axg_A1_layout, "A"), "AXG_A")
p_axg_B <- save_hap(make_hap_plot(axg_B_plot,  axg_B_genes,  axg_B_repeats,  axg_B_vcf_counts,
                                  "axg_A3_B", axg_B_layout,  "B"), "AXG_B")

## AXP ----
p_axp_A <- save_hap(make_hap_plot(axp_A1_plot, axp_A1_genes, axp_A1_repeats, axp_A1_vcf_counts,
                                  "axp_A1", axp_A1_layout, "A"), "AXP_WB_A")
p_axp_B <- save_hap(make_hap_plot(axp_B_plot,  axp_B_genes,  axp_B_repeats,  axp_B_vcf_counts,
                                  "axp_B",  axp_B_layout,  "B"), "AXP_WB_B")

## AXI-WB ----
p_axi_wb_A <- save_hap(make_hap_plot(axi_WB_A_plot, axi_A_genes,  axi_A_repeats,  axi_WB_A_vcf_counts,
                                     "axi_A",  axi_A_layout,  "A"), "AXI_WB_A")
p_axi_wb_B <- save_hap(make_hap_plot(axi_WB_B_plot, axi_B1_genes, axi_B1_repeats, axi_WB_B1_vcf_counts,
                                     "axi_B1", axi_B1_layout, "B"), "AXI_WB_B")

## AXI-PG ----
# same reference as AXI-WB
p_axi_pg_A <- save_hap(make_hap_plot(axi_PG_A_plot, axi_A_genes,  axi_A_repeats,  axi_WB_A_vcf_counts,
                                     "axi_A",  axi_A_layout,  "A"), "AXI_PG_A")
p_axi_pg_B <- save_hap(make_hap_plot(axi_PG_B_plot, axi_B1_genes, axi_B1_repeats, axi_WB_B1_vcf_counts,
                                     "axi_B1", axi_B1_layout, "B"), "AXI_PG_B")


## Genome-wide gene and repeat density ----
# Same values as the dotted lines (median of raw windows), plus the mean
density_summary <- purrr::imap_dfr(
  list(AXG_A  = list(axg_A1_genes, axg_A1_repeats), AXG_B  = list(axg_B_genes,  axg_B_repeats),
       AXP_A  = list(axp_A1_genes, axp_A1_repeats), AXP_B  = list(axp_B_genes,  axp_B_repeats),
       AXI_A  = list(axi_A_genes,  axi_A_repeats),  AXI_B  = list(axi_B1_genes, axi_B1_repeats)),
  ~ tibble(
    haplotype        = .y,
    window_Mb        = median(.x[[1]]$end - .x[[1]]$start) / 1e6,
    gene_median      = median(.x[[1]]$gene_count,     na.rm = TRUE),
    gene_mean        = mean(.x[[1]]$gene_count,       na.rm = TRUE),
    repeat_median    = median(.x[[2]]$frac_covered,   na.rm = TRUE),
    repeat_mean      = mean(.x[[2]]$frac_covered,     na.rm = TRUE)
  )
)
print(density_summary)
readr::write_csv(density_summary, file.path(OUT_GENOME, "genome_density_summary.csv"))



# 22. Heatmap of all HEB genes -------------------------------------------------

## a. Load DESeq2 results list and common OGs -------------------------------------

heb_res_list <- list(
  axg_legs     = axg_vcf_legs$res_df,
  axg_ovary    = axg_vcf_ovary$res_df,
  axp_WB_legs  = axp_WB_vcf_legs$res_df,
  axp_WB_ovary = axp_WB_vcf_ovary$res_df,
  axi_WB_legs  = axi_WB_vcf_legs$res_df,
  axi_WB_ovary = axi_WB_vcf_ovary$res_df,
  axi_PG_legs  = axi_PG_vcf_legs$res_df,
  axi_PG_ovary = axi_PG_vcf_ovary$res_df
)

heb_res_list$axg_legs %>% head

# Common OGs across lineages x haps
#common_ogs_vcf <- readRDS(file.path(OUT_DESEQ2, "common_ogs_vcf_filtOG.rds"))
cat("Common OG universe (common_ogs_vcf):", length(common_ogs_vcf), "\n")  # 6,528

## b. Subset to OGs with HEB ----------------------------------------------

heb_ogs <- heb_res_list %>%
  lapply(function(df) {
    df %>%
      # Standardise dominance as A/B-dominant
      standardise_dominance() %>%
      # Remove genes that are classified as Nondominant
      filter(dominance != "Nondominant", Orthogroup %in% common_ogs_vcf) %>%
      # Extract OG ids 
      pull(Orthogroup)
  }) %>%
  unlist() %>%
  unique()

head(heb_ogs)
cat("OGs HEB in >=1 lineage/tissue (within common_ogs_vcf):", length(heb_ogs), "\n") #2,048


## c. Build log2FC matrix ------------------------------------------------

# For each OG, add log2FC results from results df
lfc_mat_heb <- sapply(heb_res_list, function(df) {
  df$log2FoldChange[match(heb_ogs, df$Orthogroup)]
})
rownames(lfc_mat_heb) <- heb_ogs

# cap extreme values so a few outliers don't blow out the colour scale
lfc_mat_heb_capped <- pmax(pmin(lfc_mat_heb, 5), -5)
lfc_mat_heb_capped %>% head


# Return df where rows are OGs and columns are dominance categories
dom_mat <- sapply(heb_res_list, function(df) {
  d <- df %>% standardise_dominance()
  d$dominance[match(heb_ogs, d$Orthogroup)]
})
rownames(dom_mat) <- heb_ogs
head(dom_mat)

# Gives the no of shared lineage x tissues for each orthogroup
n_heb <- rowSums(dom_mat == "A_dominant" | dom_mat == "B_dominant", na.rm = TRUE)
head(n_heb)

## d. Row clustering (all HEB orthologs together) -----------------------------
gower_mat <- as.matrix(daisy(lfc_mat_heb_capped, metric = "gower"))
gower_mat[is.na(gower_mat)] <- 1
row_dendro <- as.dendrogram(hclust(as.dist(gower_mat), method = "ward.D2"))

# Mean log2FC per ortholog, used to put blue (A-biased) branches above red (B-biased)
row_weight <- -rowMeans(lfc_mat_heb_capped, na.rm = TRUE)

## e. Readable column labels (same as UpSet) ---------------------------------
col_labels <- c(
  axp_WB_legs  = "AXP legs",    axp_WB_ovary = "AXP ovary",
  axg_legs     = "AXG legs",    axg_ovary    = "AXG ovary",
  axi_WB_legs  = "AXI-WB legs", axi_WB_ovary = "AXI-WB ovary",
  axi_PG_legs  = "AXI-PG legs", axi_PG_ovary = "AXI-PG ovary"
)

lineage_vec <- recode(str_remove(colnames(lfc_mat_heb_capped), "_legs$|_ovary$"),
                      axg = "AXG", axp_WB = "AXP", axi_WB = "AXI-WB", axi_PG = "AXI-PG")
tissue_vec  <- ifelse(str_detect(colnames(lfc_mat_heb_capped), "_legs$"), "Legs", "Ovary")

lfc_plot <- lfc_mat_heb_capped
colnames(lfc_plot) <- col_labels[colnames(lfc_plot)]

## f. Column clustering --------------------------------------------------------
col_cor    <- cor(lfc_plot, use = "pairwise.complete.obs", method = "pearson")
col_dendro <- as.dendrogram(hclust(as.dist(1 - col_cor), method = "ward.D2"))

## g. Annotations -------------------------------------------------------------
col_anno <- HeatmapAnnotation(
  Population = lineage_vec,
  Tissue     = tissue_vec,
  col = list(
    Population = c(AXG = "#E69F00", AXP = "#56B4E9", `AXI-WB` = "#009E73", `AXI-PG` = "#CC79A7"),
    Tissue     = c(Legs = "#440154", Ovary = "#FDE725")
  )
)

row_anno <- rowAnnotation(
  `n HEB` = anno_barplot(n_heb, gp = gpar(fill = "grey40", col = NA), width = unit(1.5, "cm"))
)

col_fun <- colorRamp2(c(-5, 0, 5), c("#D55E00", "white", "#0072B2"))

## h. Draw heatmap ------------------------------------------------------------
ht_heb <- Heatmap(
  lfc_plot,
  name               = "log2FC\n(A/B)",
  col                = col_fun,
  top_annotation     = col_anno,
  right_annotation   = row_anno,
  cluster_rows       = row_dendro,
  row_dend_reorder   = row_weight,          # blue branches on top, red below
  row_dend_side      = "left",
  row_dend_width     = unit(1.5, "cm"),
  show_row_names     = FALSE,
  cluster_columns    = col_dendro,
  column_dend_height = unit(1.5, "cm"),
  column_names_rot   = 45,
  column_names_gp    = gpar(fontsize = 10),
  na_col             = "grey90",
  width              = unit(8, "cm"),
  height             = unit(12, "cm"),
  row_title          = paste0(nrow(lfc_plot), " HEB orthologs")
)

png(file.path(OUT_HM, "HEB_heatmap_all_lineages.png"), width = 7, height = 8, units = "in", res = 300)
draw(ht_heb, merge_legend = TRUE)
dev.off()


# 23. Heatmap of significant GO terms -------------------------------------
# Pool the genes associated with significant GO terms and compare log2FC across the lineages x tissues

# Load the GO results: legs_A, legs_B, ovary_A, ovary_B
## Each is a clusterProfiler enrichResult object.
go_pooled_results <- readRDS(file.path(OUT_GO_POOLED, "GO_results_pooled.rds"))


## a. Pool significant GO terms --------------------------------------------

# Combining the 4 results into one df
sig_terms_combined <- imap_dfr(go_pooled_results, function(enrich_obj, set_name) {
  if (is.null(enrich_obj)) return(NULL)
  
  enrich_obj@result %>%
    # keep only significant GO terms with FDR <= 0.05
    dplyr::filter(p.adjust <= 0.05) %>%
    dplyr::select(ID, Description, p.adjust, geneID, Count) %>%
    # Add cols for source dataset (e.g.: legs_A), tissue, dominance
    dplyr::mutate(
      set       = set_name,
      tissue    = ifelse(str_detect(set_name, "^legs"), "legs", "ovary"),
      dominance = ifelse(str_detect(set_name, "_A$"),   "A", "B")
    )
})

cat("Total significant term rows pooled across all 4 sets:", nrow(sig_terms_combined), "\n") #134
sig_terms_combined %>% dplyr::select(set, dominance, tissue, Description, Count) %>% View()


## b. Map genes to Orthogroup --------------------------------------------
## Uses the gene's lineage prefix (axg/axp/axi) AND dominance direction (A/B)
## to pick the correct sco table column. Always returns a length-1 character
## value (NA_character_ if no match), which is essential — a function that
## sometimes returns length 0 or >1 will silently corrupt a vapply/map call
## into a list-column downstream.

# Input genes looks like this: axg|chr01_A1-g25
map_gene_to_og <- function(gene_string, dominance) {
  # Split geneIDs by | character
  parts   <- str_split_fixed(gene_string, "\\|", 2)
  prefix  <- parts[1]     # lineage prefix: axg / axp / axi
  bare_id <- parts[2]     # gene ID without lineage prefix
  
  # select SCO column associated with that haplotype
  sco_col <- if (dominance == "A") {
    switch(prefix, axg = "axg_A1",   axp = "axp_A1", axi = "axi_A",
           NA_character_)
  } else {
    switch(prefix, axg = "axg_A3_B", axp = "axp_B",  axi = "axi_B1",
           NA_character_)
  }
  
  if (is.na(sco_col)) return(NA_character_)
  
  # Find OG associated to the gene
  hit <- sco$Orthogroup[match(bare_id, sco[[sco_col]])]
  
  # Returns NA if no match found
  if (length(hit) == 0) return(NA_character_)
  # Ensure only one OG is returned
  if (length(hit) > 1)  hit <- hit[1] 
  
  # Returns the output as a character vector
  as.character(hit)
}


## c. Build heatmap matrix for GO terms ---------------------------------

build_go_group_matrix <- function(term_regex, group_label) {
  
  # Select regex from the significant GO terms (e.g: ribosom, muscle, etc.)
  group_terms <- sig_terms_combined %>%
    dplyr::filter(str_detect(Description, regex(term_regex, ignore_case = TRUE)))
  
  # Displays the matched terms from the GO Description column
  cat("Matched terms and which set(s) they came from:\n")
  print(as.data.frame(group_terms %>% dplyr::select(set, dominance, tissue, Description)))
  
  # If no matching terms found, then skip that Description
  if (nrow(group_terms) == 0) {
    cat("No significant terms matched this pattern — skipping.\n")
    return(NULL)
  }
  
  # Expand gene list
  genes_tagged <- group_terms %>%
    # genes get separated by / character
    tidyr::separate_rows(geneID, sep = "/") %>%
    # keep the geneID and dominance
    dplyr::select(geneID, dominance) %>%
    dplyr::distinct() # remove duplicates
  
  cat("Unique gene x dominance rows:", nrow(genes_tagged), "\n")
  
  # Map each gene back to the OG
  genes_tagged$Orthogroup <- vapply(
    # loop through rows
    seq_len(nrow(genes_tagged)),
    # use the function map_gene_to_og above for mapping
    function(i) map_gene_to_og(genes_tagged$geneID[i], genes_tagged$dominance[i]),
    character(1)
  )
  
  cat("class(Orthogroup):", class(genes_tagged$Orthogroup), "\n")
  
  # Detect OG which appears in both A and B biased classes
  dominance_conflicts <- genes_tagged %>%
    dplyr::filter(!is.na(Orthogroup)) %>%
    dplyr::distinct(Orthogroup, dominance) %>%
    dplyr::count(Orthogroup) %>%
    dplyr::filter(n > 1)
  
  cat("OGs appearing under both A- and B-dominant tags:", nrow(dominance_conflicts), "\n")
  
  # Make the final OG list where the geneIDs are linked to the OG and NAs are removed
  group_ogs <- genes_tagged$Orthogroup %>% unique() %>% na.omit()
  cat("Unique OGs behind", group_label, "terms:", length(group_ogs), "\n")
  
  # If OG is present in only one category, then drop it
  if (length(group_ogs) < 2) {
    cat("Too few OGs to build a heatmap - skipping.\n")
    return(NULL)
  }
  
  # Build legs matrix
  ## matrix has OG, log2FC for that OG
  lfc_legs <- data.frame(
    axg    = axg_vcf_legs$res_df$log2FoldChange[match(group_ogs, axg_vcf_legs$res_df$Orthogroup)],
    axp    = axp_WB_vcf_legs$res_df$log2FoldChange[match(group_ogs, axp_WB_vcf_legs$res_df$Orthogroup)],
    axi_WB = axi_WB_vcf_legs$res_df$log2FoldChange[match(group_ogs, axi_WB_vcf_legs$res_df$Orthogroup)],
    axi_PG = axi_PG_vcf_legs$res_df$log2FoldChange[match(group_ogs, axi_PG_vcf_legs$res_df$Orthogroup)],
    row.names = group_ogs
  )
  
  # Build ovary matrix same as above
  lfc_ovary <- data.frame(
    axg    = axg_vcf_ovary$res_df$log2FoldChange[match(group_ogs, axg_vcf_ovary$res_df$Orthogroup)],
    axp    = axp_WB_vcf_ovary$res_df$log2FoldChange[match(group_ogs, axp_WB_vcf_ovary$res_df$Orthogroup)],
    axi_WB = axi_WB_vcf_ovary$res_df$log2FoldChange[match(group_ogs, axi_WB_vcf_ovary$res_df$Orthogroup)],
    axi_PG = axi_PG_vcf_ovary$res_df$log2FoldChange[match(group_ogs, axi_PG_vcf_ovary$res_df$Orthogroup)],
    row.names = group_ogs
  )
  
  cat("Legs matrix: ", dim(lfc_legs),  "\n")
  cat("Ovary matrix:", dim(lfc_ovary), "\n")
  
  # Add tissue suffix to cols
  colnames(lfc_legs)  <- paste0(colnames(lfc_legs),  "_legs")
  colnames(lfc_ovary) <- paste0(colnames(lfc_ovary), "_ovary")
  # Combine both tissue df 
  ## Ouptut df has 8 cols (4 lineages x 2 tissues)
  lfc_combined <- cbind(lfc_legs, lfc_ovary)
  
  # Return the combined df, OGs and signficant GO terms associated with the regex
  list(lfc = lfc_combined, ogs = group_ogs, terms_used = group_terms)
}


## d. Get gene names --------------------------------------------------------

# Match OG to Eggnog gene annotations (see section 18)
get_og_gene_name <- function(og) {
  candidates <- c(
    gene_names_axg$gene_name[match(sco$axg_A1[sco$Orthogroup == og], gene_names_axg$gene)],
    gene_names_axp$gene_name[match(sco$axp_A1[sco$Orthogroup == og], gene_names_axp$gene)],
    gene_names_axi$gene_name[match(sco$axi_A[sco$Orthogroup == og],  gene_names_axi$gene)]
  )
  nm <- candidates[!is.na(candidates)]
  # if annotation is missing, then return the OG ID
  # otherwise return the first gene name
  if (length(nm) == 0) og else nm[1]
}



## e. Draw heatmap -------------------------------------------

# Input is from build_go_group_matrix
plot_go_group_heatmap <- function(group_result, group_label, out_dir) {
  
  # converts df to matrix
  lfc_mat        <- as.matrix(group_result$lfc)
  # Plot only OGs with log2FC from -5 to +5 for visualisation
  lfc_mat_capped <- pmax(pmin(lfc_mat, 5), -5)
  
  # Stage 1: drop OGs present in only one tissue (all legs NA, or all ovary
  # NA). A row with data in ONLY legs columns can never have a valid gower
  # distance against a row with data in ONLY ovary columns - zero column
  # overlap, regardless of how many non-NA values either row has. This must
  # run before the general sparsity filter below, since a raw non-NA count
  # threshold cannot detect this failure mode.
  legs_cols  <- grep("_legs$",  colnames(lfc_mat_capped), value = TRUE)
  ovary_cols <- grep("_ovary$", colnames(lfc_mat_capped), value = TRUE)
  
  has_legs_data  <- rowSums(!is.na(lfc_mat_capped[, legs_cols,  drop = FALSE])) > 0
  has_ovary_data <- rowSums(!is.na(lfc_mat_capped[, ovary_cols, drop = FALSE])) > 0
  
  tissue_only_rows <- !(has_legs_data & has_ovary_data)
  
  if (any(tissue_only_rows)) {
    cat("Dropping", sum(tissue_only_rows),
        "OG(s) with data in only one tissue (legs-only or ovary-only):\n")
    cat(paste(" -", rownames(lfc_mat_capped)[tissue_only_rows]), sep = "\n")
    lfc_mat_capped <- lfc_mat_capped[!tissue_only_rows, , drop = FALSE]
  }
  
  # Stage 2: drop OGs with too little data overall, among the rows that
  # passed the tissue-overlap check above
  min_nonNA   <- ceiling(ncol(lfc_mat_capped) / 2)
  sparse_rows <- rowSums(!is.na(lfc_mat_capped)) < min_nonNA
  
  if (any(sparse_rows)) {
    cat("Dropping", sum(sparse_rows), "OG(s) with fewer than", min_nonNA,
        "non-NA values (insufficient overlap risk):\n")
    cat(paste(" -", rownames(lfc_mat_capped)[sparse_rows]), sep = "\n")
    lfc_mat_capped <- lfc_mat_capped[!sparse_rows, , drop = FALSE]
  }
  
  if (nrow(lfc_mat_capped) < 2) {
    cat("Too few OGs with data left after dropping sparse/tissue-only rows - skipping.\n")
    return(NULL)
  }
  
  # Convert OG ids to gene names
  row_labels <- sapply(rownames(lfc_mat_capped), get_og_gene_name)
  
  # Extract tissue, lineage info
  tissue_vec  <- ifelse(str_detect(colnames(lfc_mat_capped), "_legs$"), "Legs", "Ovary")
  lineage_vec <- str_remove(colnames(lfc_mat_capped), "_legs$|_ovary$")
  
  # Compute the row clustering (gene-gene distance), no imputation required
  gower_dist <- daisy(lfc_mat_capped, metric = "gower")
  
  # safety check - if any NA distances remain despite the filters above,
  # fail loudly here rather than letting hclust throw an opaque C-level error
  if (any(is.na(as.matrix(gower_dist)))) {
    stop("gower_dist still contains NA after filtering for '",
         group_label, "' - inspect column overlap manually before proceeding.")
  }
  
  # Perform hierarchical clustering using those gene-gene distances
  row_dend <- as.dendrogram(stats::hclust(gower_dist, method = "ward.D2"))
  
  # Compute the column clustering, which is a pearson correlation between the 8 columns
  col_cor  <- cor(lfc_mat_capped, use = "pairwise.complete.obs", method = "pearson")
  # Converts the correlation to distance (e.g.: high correlation 0.9 = distance 0.1)
  col_dist <- as.dist(1 - col_cor)
  # Perform hierarchical clustering using those correlation distances
  col_dend <- as.dendrogram(stats::hclust(col_dist, method = "ward.D2"))
  
  # HEATMAP ANNOTATIONS:
  col_anno <- HeatmapAnnotation(
    lineage = lineage_vec,
    tissue  = tissue_vec,
    col = list(
      lineage = c(axg = "#E69F00", axp = "#56B4E9",
                  axi_WB = "#009E73", axi_PG = "#CC79A7"),
      tissue  = c(Legs = "#440154", Ovary = "#FDE725")
    )
  )
  
  col_fun <- colorRamp2(c(-5, 0, 5), c("#D55E00", "white", "#0072B2"))
  
  # BUILD HEATMAP:
  ht <- Heatmap(
    lfc_mat_capped,
    name               = "log2FC\n(A/B)",
    col                = col_fun,
    top_annotation     = col_anno,
    cluster_rows       = row_dend, #clusters genes
    cluster_columns    = col_dend, #clusters the 8 samples
    show_column_dend   = TRUE,
    column_dend_height = unit(2, "cm"),
    show_row_names     = TRUE,
    row_names_gp       = gpar(fontsize = 5),
    row_labels         = row_labels,
    na_col             = "grey85",
    column_title       = group_label,
    column_names_rot   = 45,
    column_names_gp       = gpar(fontsize = 7),
    row_title_gp         = gpar(fontsize = 8),
    column_title_gp       = gpar(fontsize = 10, fontface = "bold"),
    heatmap_legend_param = list(title = "log2FC\n(A/B)")
  )
  
  # Make sure the output folder exists before writing the PNG, otherwise
  # png() silently fails to open the device and draw() errors out
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  png(file.path(out_dir, paste0("heatmap_signficantGO_", group_label, "_pooledAB.png")),
      width = 7, height = 7, units = "in", res = 300)
  draw(ht)
  dev.off()
  
  ht
}


## f. Run analyses ----------------------------------------------------

ribosome_result <- build_go_group_matrix(
  term_regex  = "ribosom|translation|rRNA",
  group_label = "ribosome"
)
if (!is.null(ribosome_result)) plot_go_group_heatmap(ribosome_result, "ribosome", OUT_HM)

muscle_result <- build_go_group_matrix(
  term_regex  = "muscle|myo|actin|Z disc|I band|adhesion",
  group_label = "muscle"
)
if (!is.null(muscle_result)) plot_go_group_heatmap(muscle_result, "muscle", OUT_HM)

oocyte_result <- build_go_group_matrix(
  term_regex  = "oocyte|pole plasm",
  group_label = "oocyte"
)
if (!is.null(oocyte_result)) plot_go_group_heatmap(oocyte_result, "oocyte", OUT_HM)

behaviour_result <- build_go_group_matrix(
  term_regex  = "behavior",
  group_label = "behavior"
)
if (!is.null(behaviour_result)) plot_go_group_heatmap(behaviour_result, "behaviour", OUT_HM)

circadian_result <- build_go_group_matrix(
  term_regex  = "circadian",
  group_label = "circadian"
)
if (!is.null(circadian_result)) plot_go_group_heatmap(circadian_result, "circadian", OUT_HM)

chitin_result <- build_go_group_matrix(
  term_regex  = "chitin",
  group_label = "chitin"
)
if (!is.null(chitin_result)) plot_go_group_heatmap(chitin_result, "chitin", OUT_HM)

# Manually annotating some ovary genes - TO DO LATER

## OG0007942 as "CAP_GLY"
## OG0008927 as "RRM_1"
## OG0013114 as "RRM_1"
## OG0006905 as "BTB"


# 24. HEB magnitude vs overall expression ----------------------------------
# Question: are strongly biased genes more lowly or more highly expressed?
#   HEB magnitude    = |log2FC| (A vs B) from DESeq2
#   Expression level = mean of log2TPM_A and log2TPM_B, averaged across replicates
# Needs: sco, *_vcf_counts and *_mats (sections 2-9),
#        DESeq2 objects (section 15) and standardise_dominance() (section 15)

OUT_EXPR <- file.path(OUT_DESEQ2, "HEB_vs_expression")
dir.create(OUT_EXPR, showWarnings = FALSE, recursive = TRUE)

pop_levels <- c("AXG", "AXP", "AXI-WB", "AXI-PG")
dir_cols   <- c("A-biased" = "#0072B2", "B-biased" = "#D55E00")


## 1. Gene length per OG ----
# featureCounts Length column = summed exon length of each gene
get_og_lengths <- function(counts_df, sco_col) {
  counts_df %>%
    dplyr::select(Geneid, Length) %>%
    dplyr::inner_join(sco %>% dplyr::select(Orthogroup, Geneid = dplyr::all_of(sco_col)),
                      by = "Geneid") %>%
    dplyr::select(Orthogroup, Length)
}

og_len <- list(
  axg_A = get_og_lengths(axg_A1_vcf_counts,    "axg_A1"),
  axg_B = get_og_lengths(axg_B_vcf_counts,     "axg_A3_B"),
  axp_A = get_og_lengths(axp_A1_vcf_counts,    "axp_A1"),
  axp_B = get_og_lengths(axp_B_vcf_counts,     "axp_B"),
  axi_A = get_og_lengths(axi_WB_A_vcf_counts,  "axi_A"),   # same reference for AXI-WB and AXI-PG
  axi_B = get_og_lengths(axi_WB_B1_vcf_counts, "axi_B1")
)


## 2. TPM per sample for A and B homoeologs ----
# TPM is scaled within each sample across all A + B homoeologs (common OGs only)
make_tpm <- function(tissue_mat, len_A, len_B, hap_A, population, tissue) {
  tissue_mat %>%
    as.data.frame() %>%
    tibble::rownames_to_column("Orthogroup") %>%
    # one row per OG x sample x haplotype
    tidyr::pivot_longer(-Orthogroup, names_to = "col", values_to = "count") %>%
    dplyr::mutate(sample    = str_remove(col, "_[^_]+$"),                         # AXG-AB-L-1_A1 -> AXG-AB-L-1
                  haplotype = if_else(str_detect(col, paste0("_", hap_A, "$")), "A", "B")) %>%
    # add gene length for each haplotype
    dplyr::left_join(dplyr::bind_rows(dplyr::mutate(len_A, haplotype = "A"),
                                      dplyr::mutate(len_B, haplotype = "B")),
                     by = c("Orthogroup", "haplotype")) %>%
    # reads per kb, then scale so each sample sums to 1 million
    dplyr::group_by(sample) %>%
    dplyr::mutate(rpk = count / (Length / 1e3),
                  TPM = rpk / sum(rpk, na.rm = TRUE) * 1e6) %>%
    dplyr::ungroup() %>%
    # back to one row per OG x sample, with A and B side by side
    dplyr::select(Orthogroup, sample, haplotype, TPM) %>%
    tidyr::pivot_wider(names_from = haplotype, values_from = TPM, names_prefix = "TPM_") %>%
    dplyr::mutate(log2TPM_A  = log2(TPM_A + 1),
                  log2TPM_B  = log2(TPM_B + 1),
                  Population = population,
                  Tissue     = tissue)
}

tpm_df <- dplyr::bind_rows(
  make_tpm(axg_mats$legs,     og_len$axg_A, og_len$axg_B, "A1", "AXG",    "Legs"),
  make_tpm(axg_mats$ovary,    og_len$axg_A, og_len$axg_B, "A1", "AXG",    "Ovary"),
  make_tpm(axp_WB_mats$legs,  og_len$axp_A, og_len$axp_B, "A1", "AXP",    "Legs"),
  make_tpm(axp_WB_mats$ovary, og_len$axp_A, og_len$axp_B, "A1", "AXP",    "Ovary"),
  make_tpm(axi_WB_mats$legs,  og_len$axi_A, og_len$axi_B, "A",  "AXI-WB", "Legs"),
  make_tpm(axi_WB_mats$ovary, og_len$axi_A, og_len$axi_B, "A",  "AXI-WB", "Ovary"),
  make_tpm(axi_PG_mats$legs,  og_len$axi_A, og_len$axi_B, "A",  "AXI-PG", "Legs"),
  make_tpm(axi_PG_mats$ovary, og_len$axi_A, og_len$axi_B, "A",  "AXI-PG", "Ovary")
)


## 3. Mean expression per OG ----
# average replicates, then average A and B = overall expression level
expr_per_og <- tpm_df %>%
  dplyr::group_by(Orthogroup, Population, Tissue) %>%
  dplyr::summarise(log2TPM_A = mean(log2TPM_A),
                   log2TPM_B = mean(log2TPM_B),
                   .groups   = "drop") %>%
  dplyr::mutate(mean_log2TPM = (log2TPM_A + log2TPM_B) / 2)


## 4. HEB calls from DESeq2 ----
# direction comes from standardise_dominance(), same calls as the rest of the script
heb_calls <- purrr::imap_dfr(
  list(`AXG|Legs`    = axg_vcf_legs,    `AXG|Ovary`    = axg_vcf_ovary,
       `AXP|Legs`    = axp_WB_vcf_legs, `AXP|Ovary`    = axp_WB_vcf_ovary,
       `AXI-WB|Legs` = axi_WB_vcf_legs, `AXI-WB|Ovary` = axi_WB_vcf_ovary,
       `AXI-PG|Legs` = axi_PG_vcf_legs, `AXI-PG|Ovary` = axi_PG_vcf_ovary),
  ~ .x$res_df %>%
    standardise_dominance() %>%
    dplyr::transmute(Orthogroup, log2FoldChange, padj, dominance,
                     Population = str_extract(.y, "^[^|]+"),    # text before "|"
                     Tissue     = str_extract(.y, "[^|]+$"))    # text after "|"
)


## 5. Join expression onto significant HEB genes ----
heb_expr <- heb_calls %>%
  dplyr::inner_join(expr_per_og, by = c("Orthogroup", "Population", "Tissue")) %>%
  dplyr::filter(dominance != "Nondominant") %>%                  # significant HEB only
  dplyr::mutate(Direction     = if_else(dominance == "A_dominant", "A-biased", "B-biased"),
                HEB_magnitude = abs(log2FoldChange),
                Population    = factor(Population, levels = pop_levels))

# sanity check: number of HEB genes per population x tissue x direction
dplyr::count(heb_expr, Population, Tissue, Direction)

## 6. Spearman correlation per population x tissue x direction ----
cor_by_dir <- heb_expr %>%
  dplyr::group_by(Population, Tissue, Direction) %>%
  dplyr::summarise(
    rho = cor(mean_log2TPM, HEB_magnitude, method = "spearman"),
    p   = suppressWarnings(cor.test(mean_log2TPM, HEB_magnitude, method = "spearman")$p.value),
    n   = dplyr::n(),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    p_adj = p.adjust(p, method = "BH"),                           # correct across all 16 tests
    label = paste0("rho = ", round(rho, 2), ", Padj = ", format.pval(p_adj, digits = 2)),
    vjust = if_else(Direction == "A-biased", 1.5, 3)              # stack A and B labels
  )

print(cor_by_dir)


## 7. Plot ----

### Shared plot settings (used for both plots) ----
y_max <- ceiling(max(heb_expr$HEB_magnitude, na.rm = TRUE))

expr_plot_style <- list(
  facet_grid(Tissue ~ Population),
  scale_y_continuous(breaks = seq(0, 50, by = 2)),               # y ticks every 2
  coord_cartesian(ylim = c(0, y_max), expand = FALSE),           # y = 0 sits on the x axis
  labs(x = expression("Expression level (mean " * log[2] * "TPM of A and B)"),
       y = expression("HEB magnitude (|" * log[2] * "FC|)")),
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))),
  theme_bw(base_size = 12),
  theme(legend.position  = "right",
        legend.title = element_text(face = "bold"),
        legend.key       = element_rect(fill = NA, colour = NA), # no grey box behind keys
        strip.background = element_blank(),
        strip.text       = element_text(face = "bold"),
        panel.grid.minor = element_blank())
)

p_heb_expr <- ggplot(heb_expr, aes(mean_log2TPM, HEB_magnitude, colour = Direction)) +
  geom_point(alpha = 0.25, size = 0.7) +
  geom_smooth(method = "lm", se = TRUE, linewidth = 0.8,         # trend per direction
              fill = "grey90", alpha = 0.5, show.legend = FALSE) +
  geom_text(data = cor_by_dir,
            aes(x = -Inf, y = Inf, label = label, vjust = vjust),
            hjust = -0.05, size = 3.2, show.legend = FALSE) +
  scale_colour_manual(values = dir_cols, name = "HEB") +
  expr_plot_style

p_heb_expr


## 8. Save ----
ggsave(file.path(OUT_EXPR, "HEB_magnitude_vs_expression.pdf"), p_heb_expr,
       device = cairo_pdf, width = 12, height = 7)
readr::write_csv(cor_by_dir, file.path(OUT_EXPR, "HEB_magnitude_vs_expression_spearman.csv"))


## 9. All tested genes (control for statistical power) ----
# Among significant genes only, lowly expressed genes need a large |log2FC| to be called
# significant, so a negative trend is partly built in. Using all tested genes removes that bias.

heb_expr_all <- heb_calls %>%
  dplyr::filter(!is.na(log2FoldChange)) %>%                       # all genes DESeq2 tested
  dplyr::inner_join(expr_per_og, by = c("Orthogroup", "Population", "Tissue")) %>%
  dplyr::mutate(Direction = dplyr::case_when(dominance == "A_dominant" ~ "A-biased",
                                             dominance == "B_dominant" ~ "B-biased",
                                             TRUE                      ~ "Unbiased"),
                Direction     = factor(Direction, levels = c("Unbiased", "A-biased", "B-biased")),
                HEB_magnitude = abs(log2FoldChange),
                Population    = factor(Population, levels = pop_levels))

### Spearman per population x tissue (all genes together) ----
cor_all_genes <- heb_expr_all %>%
  dplyr::group_by(Population, Tissue) %>%
  dplyr::summarise(
    rho  = cor(mean_log2TPM, HEB_magnitude, method = "spearman"),
    p    = suppressWarnings(cor.test(mean_log2TPM, HEB_magnitude, method = "spearman")$p.value),
    n    = dplyr::n(),
    n_A  = sum(Direction == "A-biased"),
    n_B  = sum(Direction == "B-biased"),
    .groups = "drop"
  ) %>%
  dplyr::mutate(p_adj = p.adjust(p, method = "BH"),
                label = paste0("rho = ", round(rho, 2), ", P = ", format.pval(p_adj, digits = 2),
                               "\nn total orthologs = ", n,
                               "\nn A-biased = ", n_A, ", n B-biased = ", n_B))

print(cor_all_genes)

### Plot ----
p_heb_expr_all <- ggplot(heb_expr_all, aes(mean_log2TPM, HEB_magnitude)) +
  # unbiased genes behind, biased genes on top
  geom_point(data = dplyr::filter(heb_expr_all, Direction == "Unbiased"),
             aes(colour = Direction), alpha = 0.3, size = 0.5) +
  geom_point(data = dplyr::filter(heb_expr_all, Direction != "Unbiased"),
             aes(colour = Direction), alpha = 0.4, size = 0.7) +
  # one trend line through all genes
  geom_smooth(method = "lm", colour = "black", se = TRUE, linewidth = 0.8,
              fill = "grey70", alpha = 0.5, show.legend = FALSE) +
  # stats label top left of each panel
  geom_text(data = cor_all_genes, aes(x = -Inf, y = Inf, label = label),
            hjust = -0.05, vjust = 1.2, size = 3.2, lineheight = 0.9) +
  facet_grid(Tissue ~ Population) +
  scale_colour_manual(values = c("Unbiased" = "grey80", dir_cols), name = "HEB") +
  scale_y_continuous(breaks = seq(0, 50, by = 2)) +
  coord_cartesian(ylim = c(0, ceiling(max(heb_expr_all$HEB_magnitude, na.rm = TRUE))),
                  expand = FALSE) +                               # y = 0 on the x axis
  labs(x = expression("Expression level (mean " * log[2] * "TPM of A and B)"),
       y = expression("HEB magnitude (|" * log[2] * "FC|)")) +
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  theme_bw(base_size = 12) +
  theme(legend.position  = "right",
        legend.title = element_text(face = "bold"),
        legend.key       = element_rect(fill = NA, colour = NA),
        strip.background = element_blank(),
        strip.text       = element_text(face = "bold"),
        panel.grid.minor = element_blank())

p_heb_expr_all

### Save ----
ggsave(file.path(OUT_EXPR, "HEB_magnitude_vs_expression_allgenes.pdf"), p_heb_expr_all,
       device = cairo_pdf, width = 12, height = 7)
readr::write_csv(cor_all_genes, file.path(OUT_EXPR, "HEB_magnitude_vs_expression_allgenes_spearman.csv"))



## 7. Plot ----
library(ggtext)

### Format adjusted P for labels (HTML for ggtext) ----
fmt_p <- function(p) {
  e <- floor(log10(p))
  m <- p / 10^e
  dplyr::case_when(
    p < 2.2e-16 ~ "&lt; 2.2 × 10<sup>−16</sup>",
    p < 0.001   ~ paste0("= ", sprintf("%.1f", m), " × 10<sup>", sub("-", "−", e), "</sup>"),
    TRUE        ~ paste0("= ", sprintf("%.3f", p))
  )
}

### Shared plot settings (used for both plots) ----
y_max <- ceiling(max(heb_expr$HEB_magnitude, na.rm = TRUE))

expr_plot_style <- list(
  facet_grid(Tissue ~ Population),
  scale_y_continuous(breaks = seq(0, 50, by = 2)),               # y ticks every 2
  coord_cartesian(ylim = c(0, y_max), expand = FALSE),           # y = 0 sits on the x axis
  labs(x = expression("Expression level (mean " * log[2] * "TPM of A and B)"),
       y = expression("HEB magnitude (|" * log[2] * "FC|)")),
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))),
  theme_bw(base_size = 12),
  theme(legend.position  = "right",
        legend.title     = element_text(face = "bold"),
        legend.key       = element_rect(fill = NA, colour = NA), # no grey box behind keys
        strip.background = element_blank(),
        strip.text       = element_text(face = "bold"),
        panel.grid.minor = element_blank())
)

### Labels: one per panel, A line in blue, B line in orange ----
cor_by_dir_lab <- cor_by_dir %>%
  dplyr::arrange(Direction) %>%
  dplyr::mutate(line = paste0("<span style='color:", dir_cols[as.character(Direction)], "'>",
                              "ρ = ", sprintf("%.2f", rho),
                              ", <i>P</i><sub>adj</sub> ", fmt_p(p_adj), "</span>")) %>%
  dplyr::group_by(Population, Tissue) %>%
  dplyr::summarise(label = paste(line, collapse = "<br>"), .groups = "drop")

### Plot (significant HEB genes) ----
p_heb_expr <- ggplot(heb_expr, aes(mean_log2TPM, HEB_magnitude, colour = Direction)) +
  geom_point(alpha = 0.25, size = 0.7) +
  geom_smooth(method = "lm", se = TRUE, linewidth = 0.8,         # trend per direction
              fill = "grey80", alpha = 0.5, show.legend = FALSE) +
  geom_richtext(data = cor_by_dir_lab, aes(x = -Inf, y = Inf, label = label),
                hjust = 0, vjust = 1, size = 3.2, fill = NA, label.colour = NA,
                inherit.aes = FALSE) +
  scale_colour_manual(values = dir_cols, name = "HEB") +
  expr_plot_style

p_heb_expr


## 8. Save ----
ggsave(file.path(OUT_EXPR, "HEB_magnitude_vs_expression.pdf"), p_heb_expr,
       device = cairo_pdf, width = 12, height = 7)
readr::write_csv(cor_by_dir, file.path(OUT_EXPR, "HEB_magnitude_vs_expression_spearman.csv"))


## 9. All tested genes (control for statistical power) ----
# Among significant genes only, lowly expressed genes need a large |log2FC| to be called
# significant, so a negative trend is partly built in. Using all tested genes removes that bias.

heb_expr_all <- heb_calls %>%
  dplyr::filter(!is.na(log2FoldChange)) %>%                       # all genes DESeq2 tested
  dplyr::inner_join(expr_per_og, by = c("Orthogroup", "Population", "Tissue")) %>%
  dplyr::mutate(Direction = dplyr::case_when(dominance == "A_dominant" ~ "A-biased",
                                             dominance == "B_dominant" ~ "B-biased",
                                             TRUE                      ~ "Unbiased"),
                Direction     = factor(Direction, levels = c("Unbiased", "A-biased", "B-biased")),
                HEB_magnitude = abs(log2FoldChange),
                Population    = factor(Population, levels = pop_levels))

### Spearman per population x tissue (all genes together) ----
cor_all_genes <- heb_expr_all %>%
  dplyr::group_by(Population, Tissue) %>%
  dplyr::summarise(
    rho  = cor(mean_log2TPM, HEB_magnitude, method = "spearman"),
    p    = suppressWarnings(cor.test(mean_log2TPM, HEB_magnitude, method = "spearman")$p.value),
    n    = dplyr::n(),
    n_A  = sum(Direction == "A-biased"),
    n_B  = sum(Direction == "B-biased"),
    .groups = "drop"
  ) %>%
  dplyr::mutate(p_adj = p.adjust(p, method = "BH"),
                label = paste0("ρ = ", sprintf("%.2f", rho),
                               ", <i>P</i><sub>adj</sub> ", fmt_p(p_adj),
                               "<br>n total orthologs = ", n,
                               "<br>n A-biased = ", n_A, ", n B-biased = ", n_B))

print(cor_all_genes)

### Plot ----
p_heb_expr_all <- ggplot(heb_expr_all, aes(mean_log2TPM, HEB_magnitude)) +
  # unbiased genes behind, biased genes on top
  geom_point(data = dplyr::filter(heb_expr_all, Direction == "Unbiased"),
             aes(colour = Direction), alpha = 0.3, size = 0.5) +
  geom_point(data = dplyr::filter(heb_expr_all, Direction != "Unbiased"),
             aes(colour = Direction), alpha = 0.4, size = 0.7) +
  # one trend line through all genes
  geom_smooth(method = "lm", colour = "black", se = TRUE, linewidth = 0.8,
              fill = "grey70", alpha = 0.5, show.legend = FALSE) +
  # stats label top left of each panel
  geom_richtext(data = cor_all_genes, aes(x = -Inf, y = Inf, label = label),
                hjust = 0, vjust = 1, size = 3.2, fill = NA, label.colour = NA,
                lineheight = 1.1, inherit.aes = FALSE) +
  facet_grid(Tissue ~ Population) +
  scale_colour_manual(values = c("Unbiased" = "grey80", dir_cols), name = "HEB") +
  scale_y_continuous(breaks = seq(0, 50, by = 2)) +
  coord_cartesian(ylim = c(0, ceiling(max(heb_expr_all$HEB_magnitude, na.rm = TRUE))),
                  expand = FALSE) +                               # y = 0 on the x axis
  labs(x = expression("Expression level (mean " * log[2] * "TPM of A and B)"),
       y = expression("HEB magnitude (|" * log[2] * "FC|)")) +
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  theme_bw(base_size = 12) +
  theme(legend.position  = "right",
        legend.title     = element_text(face = "bold"),
        legend.key       = element_rect(fill = NA, colour = NA),
        strip.background = element_blank(),
        strip.text       = element_text(face = "bold"),
        panel.grid.minor = element_blank())

p_heb_expr_all

### Save ----
ggsave(file.path(OUT_EXPR, "HEB_magnitude_vs_expression_allgenes.pdf"), p_heb_expr_all,
       device = cairo_pdf, width = 12, height = 7)
readr::write_csv(cor_all_genes, file.path(OUT_EXPR, "HEB_magnitude_vs_expression_allgenes_spearman.csv"))





















