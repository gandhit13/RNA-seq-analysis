# Load libraries ----------------------------------------------------------

library(tidyverse)
library(stringr)
library(ggrepel)
library(ggplot2)
library(ggpubr)
library(ggstatsplot)
library(ggsignif)
library(DESeq2)
library(tidyr)
library(UpSetR)
library(FactoMineR)
library(factoextra)

setwd("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC")


# Load raw count matrix ---------------------------------------------------

axg_A1_counts <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned/cleaned_counts/axg_A1_eagle_gene_counts_cleaned.tsv", delim = "\t") %>% as.data.frame()
axg_B_counts  <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned/cleaned_counts/axg_B_eagle_gene_counts_cleaned.tsv", delim = "\t") %>% as.data.frame()
axi_A_WB_counts  <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned/cleaned_counts/axi_A_WB_eagle_gene_counts_cleaned.tsv", delim = "\t") %>% as.data.frame()
axi_B1_WB_counts <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned/cleaned_counts/axi_B1_WB_eagle_gene_counts_cleaned.tsv", delim = "\t") %>% as.data.frame()
axi_A_PG_counts  <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned/cleaned_counts/axi_A_PG_eagle_gene_counts_cleaned.tsv", delim = "\t") %>% as.data.frame()
axi_B1_PG_counts <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned/cleaned_counts/axi_B1_PG_eagle_gene_counts_cleaned.tsv", delim = "\t") %>% as.data.frame()
axp_A1_counts <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned/cleaned_counts/axp_A1_eagle_gene_counts_cleaned.tsv", delim = "\t") %>% as.data.frame()
axp_B_counts  <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned/cleaned_counts/axp_B_eagle_gene_counts_cleaned.tsv", delim = "\t") %>% as.data.frame()


# Subset to single-copy orthologs across 4 lineages -------------------------

# Read single copy orthologs 
sco <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/orthofinder/results/Results_May02/Orthogroups/SCO_axg_axp_axi_allhaps.tsv",
                           delim = "\t") %>% as.data.frame()

# cleaning the ortholog df by removing transcript IDs (.t1) from gene IDs 
# also including only the cols of interest
sco <- sco %>%
  mutate(across(-Orthogroup, ~str_remove(.x, "\\.t\\d+$"))) 

head(sco)
dim(sco) #8808 7


# Intersect counts to single-copy orthologs -------------------------------

# Define sample columns for each count file
axg_sample_cols <- grep("^AXG-", colnames(axg_A1_counts), value = TRUE)
axp_sample_cols <- grep("^AXP-", colnames(axp_A1_counts), value = TRUE)
axi_WB_sample_cols <- grep("^AXI-WB-", colnames(axi_A_WB_counts), value = TRUE)
axi_PG_sample_cols <- grep("^AXI-PG-", colnames(axi_A_PG_counts), value = TRUE)

# Function to subset counts to SCO genes and attach Orthogroup
subset_to_sco <- function(counts_df, sco_df, sco_col, sample_cols) {
  counts_df %>%
    filter(Geneid %in% sco_df[[sco_col]]) %>%
    left_join(sco_df %>% select(Orthogroup, all_of(sco_col)),
              by = c("Geneid" = sco_col)) %>%
    filter(!is.na(Orthogroup)) %>%
    # Drop rows with NAs in sample columns
    filter(rowSums(is.na(across(all_of(sample_cols)))) == 0) %>%
    select(Orthogroup, all_of(sample_cols))
}

# Subset each haplotype
axg_A1_sco  <- subset_to_sco(axg_A1_counts, sco, "axg_A1", axg_sample_cols)
axg_B_sco <- subset_to_sco(axg_B_counts, sco, "axg_A3_B", axg_sample_cols)
axp_A1_sco <- subset_to_sco(axp_A1_counts, sco, "axp_A1", axp_sample_cols)
axp_B_sco <- subset_to_sco(axp_B_counts, sco, "axp_B", axp_sample_cols)
axi_A_WB_sco  <- subset_to_sco(axi_A_WB_counts,  sco, "axi_A", axi_WB_sample_cols)
axi_B1_WB_sco <- subset_to_sco(axi_B1_WB_counts, sco, "axi_B1", axi_WB_sample_cols)
axi_A_PG_sco  <- subset_to_sco(axi_A_PG_counts,  sco, "axi_A", axi_PG_sample_cols)
axi_B1_PG_sco <- subset_to_sco(axi_B1_PG_counts, sco, "axi_B1", axi_PG_sample_cols)

# Find common orthogroups across ALL lineages and haplotypes
common_ogs <- Reduce(intersect, list(
  axg_A1_sco$Orthogroup,
  axg_B_sco$Orthogroup,
  axp_A1_sco$Orthogroup,
  axp_B_sco$Orthogroup,
  axi_A_WB_sco$Orthogroup,
  axi_B1_WB_sco$Orthogroup,
  axi_A_PG_sco$Orthogroup,
  axi_B1_PG_sco$Orthogroup
))

cat("Common SCO orthogroups across all lineages:", length(common_ogs)) #7628
#saveRDS(common_ogs, "deseq2_default_common_og_AvB/common_ogs.rds")

# Filter each to common orthogroups and sort consistently
filter_common <- function(df, ogs) {
  df %>% filter(Orthogroup %in% ogs) %>%
    arrange(match(Orthogroup, ogs))
}

axg_A1_sco <- filter_common(axg_A1_sco, common_ogs)
axg_B_sco <- filter_common(axg_B_sco, common_ogs)
axp_A1_sco <- filter_common(axp_A1_sco, common_ogs)
axp_B_sco <- filter_common(axp_B_sco, common_ogs)
axi_A_WB_sco <- filter_common(axi_A_WB_sco, common_ogs)
axi_B1_WB_sco <- filter_common(axi_B1_WB_sco, common_ogs)
axi_A_PG_sco <- filter_common(axi_A_PG_sco, common_ogs)
axi_B1_PG_sco <- filter_common(axi_B1_PG_sco, common_ogs)


# Make colData and count matrices per lineage/population ----------------------

# Helper to add haplotype suffix to sample cols
rename_hap <- function(df, suffix, sample_cols) {
  df %>%
    select(Orthogroup, all_of(sample_cols)) %>%
    rename_with(~paste0(.x, "_", suffix), all_of(sample_cols))
}

# AXG
axg_A1_mat <- rename_hap(axg_A1_sco, "A1", axg_sample_cols)
axg_B_mat  <- rename_hap(axg_B_sco,  "B",  axg_sample_cols)

axg_counts_matrix <- as.matrix(cbind(
  axg_A1_mat %>% select(-Orthogroup),
  axg_B_mat  %>% select(-Orthogroup)
))
rownames(axg_counts_matrix) <- common_ogs

axg_l_cols <- grep("-L-", colnames(axg_counts_matrix), value = TRUE)
axg_o_cols <- grep("-O-", colnames(axg_counts_matrix), value = TRUE)
axg_counts_matrix_legs  <- axg_counts_matrix[, axg_l_cols]
axg_counts_matrix_ovary <- axg_counts_matrix[, axg_o_cols]

axg_col_data_legs <- data.frame(
  haplotype  = ifelse(grepl("_A1$", axg_l_cols), "A1", "B"),
  sample_id  = sub("_(A1|B)$", "", axg_l_cols),
  row.names  = axg_l_cols
)

axg_col_data_ovary <- data.frame(
  haplotype  = ifelse(grepl("_A1$", axg_o_cols), "A1", "B"),
  sample_id  = sub("_(A1|B)$", "", axg_o_cols),
  row.names  = axg_o_cols
)

# AXP
axp_A1_mat <- rename_hap(axp_A1_sco, "A1", axp_sample_cols)
axp_B_mat  <- rename_hap(axp_B_sco,  "B",  axp_sample_cols)

axp_counts_matrix <- as.matrix(cbind(
  axp_A1_mat %>% select(-Orthogroup),
  axp_B_mat  %>% select(-Orthogroup)
))
rownames(axp_counts_matrix) <- common_ogs

axp_l_cols <- grep("-L-", colnames(axp_counts_matrix), value = TRUE)
axp_o_cols <- grep("-O-", colnames(axp_counts_matrix), value = TRUE)
axp_counts_matrix_legs  <- axp_counts_matrix[, axp_l_cols]
axp_counts_matrix_ovary <- axp_counts_matrix[, axp_o_cols]

axp_col_data_legs <- data.frame(
  haplotype  = ifelse(grepl("_A1$", axp_l_cols), "A1", "B"),
  population = gsub("AXP-([A-Z]+)-.*", "\\1", axp_l_cols),
  sample_id  = sub("_(A1|B)$", "", axp_l_cols),
  row.names  = axp_l_cols
)
axp_col_data_ovary <- data.frame(
  haplotype  = ifelse(grepl("_A1$", axp_o_cols), "A1", "B"),
  population = gsub("AXP-([A-Z]+)-.*", "\\1", axp_o_cols),
  sample_id  = sub("_(A1|B)$", "", axp_o_cols),
  row.names  = axp_o_cols
)

# Subset by population
subset_population <- function(counts_matrix, col_data, pop) {
  pop_cols <- rownames(col_data)[col_data$population == pop]
  list(
    counts  = counts_matrix[, pop_cols],
    coldata = col_data[pop_cols, ]
  )
}

axp_MK_sub_legs  <- subset_population(axp_counts_matrix_legs,  axp_col_data_legs,  "MK")
axp_MK_sub_ovary <- subset_population(axp_counts_matrix_ovary, axp_col_data_ovary, "MK")
axp_WB_sub_legs  <- subset_population(axp_counts_matrix_legs,  axp_col_data_legs,  "WB")
axp_WB_sub_ovary <- subset_population(axp_counts_matrix_ovary, axp_col_data_ovary, "WB")


# AXI_WB
axi_A_WB_mat  <- rename_hap(axi_A_WB_sco,  "A",  axi_WB_sample_cols)
axi_B1_WB_mat <- rename_hap(axi_B1_WB_sco, "B1", axi_WB_sample_cols)

axi_WB_counts_matrix <- as.matrix(cbind(
  axi_A_WB_mat  %>% select(-Orthogroup),
  axi_B1_WB_mat %>% select(-Orthogroup)
))
rownames(axi_WB_counts_matrix) <- common_ogs

axi_WB_l_cols <- grep("-L-", colnames(axi_WB_counts_matrix), value = TRUE)
axi_WB_o_cols <- grep("-O-", colnames(axi_WB_counts_matrix), value = TRUE)
axi_WB_counts_matrix_legs  <- axi_WB_counts_matrix[, axi_WB_l_cols]
axi_WB_counts_matrix_ovary <- axi_WB_counts_matrix[, axi_WB_o_cols]

axi_WB_col_data_legs <- data.frame(
  haplotype  = ifelse(grepl("_A$", axi_WB_l_cols), "A", "B1"),
  sample_id  = sub("_(A|B1)$", "", axi_WB_l_cols),
  row.names  = axi_WB_l_cols
)
axi_WB_col_data_ovary <- data.frame(
  haplotype  = ifelse(grepl("_A$", axi_WB_o_cols), "A", "B1"),
  sample_id  = sub("_(A|B1)$", "", axi_WB_o_cols),
  row.names  = axi_WB_o_cols
)

# AXI_PG
axi_A_PG_mat  <- rename_hap(axi_A_PG_sco,  "A",  axi_PG_sample_cols)
axi_B1_PG_mat <- rename_hap(axi_B1_PG_sco, "B1", axi_PG_sample_cols)

axi_PG_counts_matrix <- as.matrix(cbind(
  axi_A_PG_mat  %>% select(-Orthogroup),
  axi_B1_PG_mat %>% select(-Orthogroup)
))
rownames(axi_PG_counts_matrix) <- common_ogs

axi_PG_l_cols <- grep("-L-", colnames(axi_PG_counts_matrix), value = TRUE)
axi_PG_o_cols <- grep("-O-", colnames(axi_PG_counts_matrix), value = TRUE)
axi_PG_counts_matrix_legs  <- axi_PG_counts_matrix[, axi_PG_l_cols]
axi_PG_counts_matrix_ovary <- axi_PG_counts_matrix[, axi_PG_o_cols]

axi_PG_col_data_legs <- data.frame(
  haplotype  = ifelse(grepl("_A$", axi_PG_l_cols), "A", "B1"),
  sample_id  = sub("_(A|B1)$", "", axi_PG_l_cols),
  row.names  = axi_PG_l_cols
)
axi_PG_col_data_ovary <- data.frame(
  haplotype  = ifelse(grepl("_A$", axi_PG_o_cols), "A", "B1"),
  sample_id  = sub("_(A|B1)$", "", axi_PG_o_cols),
  row.names  = axi_PG_o_cols
)


# Save colData
legs_objects <- ls(pattern = "*_col_data_legs")
ovary_objects <- ls(pattern = "*_col_data_ovary")

# Save them all
#save(list = legs_objects, file = "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_default/col_data_legs.RData")
#save(list = ovary_objects, file = "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_default/col_data_ovary.RData")


# DESeq2 default with padj10.5, lfc1 ----------------------------------------------------------

run_deseq2_default <- function(counts_matrix, col_data, hap_ref, hap_test,
                               design_formula, output_prefix = NULL,
                               output_dir = "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_default_common_og_AvB") {
  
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
  res_df$dominance[res_df$padj <= 0.05 & res_df$log2FoldChange >=  1] <- paste0(hap_test, "_dominant")
  res_df$dominance[res_df$padj <= 0.05 & res_df$log2FoldChange <= -1] <- paste0(hap_ref,  "_dominant")
  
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
  
  #if (!is.null(output_prefix)) {
   # dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
    #saveRDS(result, file.path(output_dir, paste0(output_prefix, "_full.rds")))
    #write.csv(res_df, file.path(output_dir, paste0(output_prefix, "_res_df.csv")), row.names = FALSE)
    #write.csv(dominance_summary, file.path(output_dir, paste0(output_prefix, "_dominance_summary.csv")), row.names = FALSE)
    #write.csv(sf_df, file.path(output_dir, paste0(output_prefix, "_size_factors.csv")), row.names = FALSE)
    #cat("Saved to", output_dir, "with prefix", output_prefix, "\n")
  }
  
  result
}

# AXI_PG
axi_PG_deseq2_legs <- run_deseq2_default(
  axi_PG_counts_matrix_legs, axi_PG_col_data_legs,
  hap_ref = "B1", hap_test = "A",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axi_PG_legs"
)

axi_PG_deseq2_ovary <- run_deseq2_default(
  axi_PG_counts_matrix_ovary, axi_PG_col_data_ovary,
  hap_ref = "B1", hap_test = "A",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axi_PG_ovary"
)

# AXI_WB
axi_WB_deseq2_legs <- run_deseq2_default(
  axi_WB_counts_matrix_legs, axi_WB_col_data_legs,
  hap_ref = "B1", hap_test = "A",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axi_WB_legs"
)

axi_WB_deseq2_ovary <- run_deseq2_default(
  axi_WB_counts_matrix_ovary, axi_WB_col_data_ovary,
  hap_ref = "B1", hap_test = "A",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axi_WB_ovary"
)

# AXG
axg_deseq2_legs <- run_deseq2_default(
  axg_counts_matrix_legs, axg_col_data_legs,
  hap_ref = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axg_legs"
)

axg_deseq2_ovary <- run_deseq2_default(
  axg_counts_matrix_ovary, axg_col_data_ovary,
  hap_ref = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axg_ovary"
)


# AXP_WB
axp_WB_deseq2_legs <- run_deseq2_default(
  axp_WB_sub_legs$counts, axp_WB_sub_legs$coldata,
  hap_ref = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axp_WB_legs"
)

axp_WB_deseq2_ovary <- run_deseq2_default(
  axp_WB_sub_ovary$counts, axp_WB_sub_ovary$coldata,
  hap_ref = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axp_WB_ovary"
)


# AXP_MK
axp_MK_deseq2_legs <- run_deseq2_default(
  axp_MK_sub_legs$counts, axp_MK_sub_legs$coldata,
  hap_ref = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axp_MK_legs"
)

axp_MK_deseq2_ovary <- run_deseq2_default(
  axp_MK_sub_ovary$counts, axp_MK_sub_ovary$coldata,
  hap_ref = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axp_MK_ovary"
)


# HISTOGRAM PLOTS 

plot_lfc_hist <- function(deseq2_obj, name, model) {
  
  df <- deseq2_obj$res_df %>%
    filter(!is.na(log2FoldChange))
  
  # Get dominance labels directly from data
  dom_levels   <- unique(df$dominance)
  dom_levels   <- dom_levels[dom_levels != "Nondominant"]
  
  # Explicitly assign based on log2FC direction
  # positive LFC = hap_test > hap_ref = A dominant
  # negative LFC = hap_ref > hap_test = B dominant
  a_dom_label <- dom_levels[which(sapply(dom_levels, function(x) {
    median(df$log2FoldChange[df$dominance == x], na.rm = TRUE) > 0
  }))]
  b_dom_label <- dom_levels[which(sapply(dom_levels, function(x) {
    median(df$log2FoldChange[df$dominance == x], na.rm = TRUE) < 0
  }))]
  
  cat("A dom label:", a_dom_label, "| B dom label:", b_dom_label, "\n")
  
  df <- df %>%
    mutate(bar_colour = case_when(
      dominance == a_dom_label ~ "A_dom",
      dominance == b_dom_label ~ "B_dom",
      TRUE                     ~ "Nondominant"
    ))
  
  n_total  <- nrow(df)
  n_sig    <- sum(df$padj <= 0.05, na.rm = TRUE)
  med_lfc  <- round(median(df$log2FoldChange, na.rm = TRUE), 3)
  n_a_dom  <- sum(df$bar_colour == "A_dom")
  n_b_dom  <- sum(df$bar_colour == "B_dom")
  n_nondom <- sum(df$bar_colour == "Nondominant")
  
  y_max <- max(hist(df$log2FoldChange,
                    breaks = seq(floor(min(df$log2FoldChange)),
                                 ceiling(max(df$log2FoldChange)),
                                 by = 0.1),
                    plot = FALSE)$counts)
  x_max <- ceiling(max(abs(df$log2FoldChange), na.rm = TRUE))
  
  subtitle <- paste0(
    "n = ", n_total,
    " | sig (padj≤0.05) = ", n_sig,
    " | median LFC = ", med_lfc,
    "\n", a_dom_label, ": ", n_a_dom,
    " | Nondominant: ", n_nondom,
    " | ", b_dom_label, ": ", n_b_dom
  )
  
  ggplot(df, aes(x = log2FoldChange, fill = bar_colour)) +
    geom_histogram(binwidth = 0.1, colour = "black", linewidth = 0.1) +
    scale_fill_manual(
      values = c("A_dom" = "#4A7BB7", "B_dom" = "#D76C6C", "Nondominant" = "grey75"),
      guide  = "none"
    ) +
    geom_vline(xintercept =  0, linetype = "dashed", colour = "black",   linewidth = 0.8) +
    geom_vline(xintercept =  1, linetype = "dashed", colour = "#4A7BB7", linewidth = 0.6) +
    geom_vline(xintercept = -1, linetype = "dashed", colour = "#D76C6C", linewidth = 0.6) +
    annotate("text", x =  1.15, y = y_max * 0.95,
             label   = gsub("_dominant", "\ndom", a_dom_label),
             colour  = "#4A7BB7", size = 3, hjust = 0, lineheight = 0.9) +
    annotate("text", x = -1.15, y = y_max * 0.95,
             label   = gsub("_dominant", "\ndom", b_dom_label),
             colour  = "#D76C6C", size = 3, hjust = 1, lineheight = 0.9) +
    scale_y_continuous(breaks = scales::breaks_width(1000)) +
    scale_x_continuous(limits = c(-x_max, x_max)) +
    labs(
      title    = gsub("_deseq2_", " ", name),
      subtitle = subtitle,
      x        = "log2FoldChange",
      y        = "Number of genes",
      #caption  = paste("Model:", model)
    ) +
    theme_classic(base_size = 11) +
    theme(plot.subtitle = element_text(size = 8))
}

deseq2_names <- ls(pattern = "_deseq2_") %>%
  keep(~ !is.function(get(.x)))

model_type <- setNames(
  lapply(deseq2_names, function(name) {
    if      (grepl("axg|axp", name))    "AAB (2:1)"
    else if (grepl("axi_WB", name))     "ABB (1:2)"
    else if (grepl("axi_PG", name))     "AB (1:1)"
    else if (grepl("axx", name))        "AA (1:1)"
    else                                "unknown"
  }),
  deseq2_names
)


deseq2_names <- ls(pattern = "_deseq2_") %>%
  keep(~ !is.function(get(.x)))

model_type <- setNames(
  lapply(deseq2_names, function(name) {
    if      (grepl("axg|axp", name)) "AAB (2:1)"
    else if (grepl("axi_WB",  name)) "ABB (1:2)"
    else if (grepl("axi_PG",  name)) "AB (1:1)"
    else if (grepl("axx",     name)) "AA (1:1)"
    else                             "unknown"
  }),
  deseq2_names
)

lfc_plots_v2 <- lapply(deseq2_names, function(name) {
  obj   <- get(name)
  model <- model_type[[name]]
  plot_lfc_hist(obj, name, model)
})
names(lfc_plots_v2) <- deseq2_names

out_dir <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_default_common_og_AvB/lfc_histograms"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

lapply(deseq2_names, function(name) {
  ggsave(
    filename = file.path(out_dir, paste0(name, "_lfc_hist.pdf")),
    plot     = lfc_plots_v2[[name]],
    width    = 8, height = 5
  )
})

lapply(deseq2_names, function(name) {
  p <- lfc_plots_v2[[name]]
  if (!is.null(p)) {
    ggsave(
      filename = file.path(out_dir, paste0(name, "_lfc_hist.png")),
      plot     = p,
      width    = 8, height = 5,
      dpi      = 300
    )
  } else {
    cat("Skipping", name, "— plot is NULL\n")
  }
})


# Volcano plot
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
                           " | sig (padj≤0.05) = ", n_test + n_ref,
                           " | nondominant = ", n_non),
         x        = paste0("log2FC (", hap_test, " / ", hap_ref, ")"),
         y        = "-log10(padj)",
         colour   = NULL) +
    theme_classic(base_size = 11) +
    theme(legend.position = "none",
          plot.subtitle   = element_text(size = 8))
}

# Run on all
deseq2_names <- ls(pattern = "_deseq2_") %>%
  purrr::keep(~ !is.function(get(.x)))

volcano_plots <- lapply(deseq2_names, function(name) {
  plot_volcano_padj(get(name), name)
})
names(volcano_plots) <- deseq2_names

# View individually
volcano_plots$axg_deseq2_legs
volcano_plots$axg_deseq2_ovary
volcano_plots$axi_PG_deseq2_legs
volcano_plots$axi_WB_deseq2_legs

# Or save combined panel
ggsave("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_default_common_og_AvB/volcano_all_padj.pdf",
       ggarrange(plotlist = volcano_plots, ncol = 2,
                 nrow     = ceiling(length(volcano_plots) / 2)),
       width  = 14,
       height = 5 * ceiling(length(volcano_plots) / 2))


## UpSet plot: Overlapping orthologs by dominance  -------------------------------------------------------

# Load saved RDS objects

output_dir <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_default_common_og_AvB/"

axi_PG_deseq2_legs  <- readRDS(file.path(output_dir, "axi_PG_legs_full.rds"))
axi_PG_deseq2_ovary <- readRDS(file.path(output_dir, "axi_PG_ovary_full.rds"))

axi_WB_deseq2_legs  <- readRDS(file.path(output_dir, "axi_WB_legs_full.rds"))
axi_WB_deseq2_ovary <- readRDS(file.path(output_dir, "axi_WB_ovary_full.rds"))

axg_deseq2_legs     <- readRDS(file.path(output_dir, "axg_legs_full.rds"))
axg_deseq2_ovary    <- readRDS(file.path(output_dir, "axg_ovary_full.rds"))

axp_WB_deseq2_legs  <- readRDS(file.path(output_dir, "axp_WB_legs_full.rds"))
axp_WB_deseq2_ovary <- readRDS(file.path(output_dir, "axp_WB_ovary_full.rds"))

axp_MK_deseq2_legs  <- readRDS(file.path(output_dir, "axp_MK_legs_full.rds"))
axp_MK_deseq2_ovary <- readRDS(file.path(output_dir, "axp_MK_ovary_full.rds"))


# Define all datasets
datasets_legs <- list(
  "axg_legs"    = axg_deseq2_legs$res_df,
  "axp_MK_legs" = axp_MK_deseq2_legs$res_df,
  "axp_WB_legs" = axp_WB_deseq2_legs$res_df,
  "axi_WB_legs" = axi_WB_deseq2_legs$res_df,
  "axi_PG_legs" = axi_PG_deseq2_legs$res_df
)

datasets_ovary <- list(
  "axg_ovary"    = axg_deseq2_ovary$res_df,
  "axp_MK_ovary" = axp_MK_deseq2_ovary$res_df,
  "axp_WB_ovary" = axp_WB_deseq2_ovary$res_df,
  "axi_WB_ovary" = axi_WB_deseq2_ovary$res_df,
  "axi_PG_ovary" = axi_PG_deseq2_ovary$res_df
)

# Function to standardize dominance labels across all crosses
standardise_dominance <- function(res_df) {
  res_df %>%
    mutate(dominance = case_when(
      grepl("^A", dominance) ~ "A_dominant",
      grepl("^B", dominance) ~ "B_dominant",
      TRUE ~ "Nondominant"
    ))
}

# Function to extract dominant orthogroups per tissue
get_dominant_sets <- function(datasets, dominance_type) {
  lapply(datasets, function(df) {
    df <- standardise_dominance(df)
    df$Orthogroup[df$dominance == dominance_type]
  })
}

# Build combined matrix for legs and ovary
make_combined_mat <- function(dominance_type) {
  sets_legs  <- get_dominant_sets(datasets_legs,  dominance_type)
  sets_ovary <- get_dominant_sets(datasets_ovary, dominance_type)
  
  combined <- c(sets_legs, sets_ovary)
  
  # Ensure names are preserved correctly
  names(combined) <- c(names(datasets_legs), names(datasets_ovary))
  
  # This will convert it a to binary membership matrix
  fromList(combined)
}


A_mat <- make_combined_mat("A_dominant")
B_mat <- make_combined_mat("B_dominant")

head(A_mat)
head(B_mat)

# Set order for plotting
set_order <- c(
  "axi_PG_ovary", "axi_WB_ovary", "axp_WB_ovary", "axp_MK_ovary", "axg_ovary",
  "axi_PG_legs", "axi_WB_legs", "axp_WB_legs", "axp_MK_legs", "axg_legs"
)

legs_sets  <- c("axi_PG_legs", "axi_WB_legs", "axp_WB_legs", "axp_MK_legs", "axg_legs")
ovary_sets <- c("axi_PG_ovary", "axi_WB_ovary", "axp_WB_ovary", "axp_MK_ovary", "axg_ovary")


# Plot function
plot_upset <- function(mat, title_text, sets_label = "Total orthogroups") {
  upset(
    mat,
    sets            = set_order,
    keep.order      = TRUE,
    order.by        = "freq",
    decreasing      = TRUE,
    mb.ratio        = c(0.6, 0.4),
    text.scale      = c(1.4, 1.2, 1, 1, 1.2, 1),
    point.size      = 3,
    line.size       = 1,
    mainbar.y.label = "Intersection Size",
    sets.x.label    = sets_label
  )
}

pdf("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/3_upset_plots/padj0.5_lfc1/upset_HEB_by_dominance_in_both_tissues.pdf", 
    width = 14, height = 8)

plot_upset(A_mat, sets_label = "A-dominant orthologs")
plot_upset(B_mat, sets_label = "B-dominant orthologs")

dev.off()




## UpSet plot: Overlapping orthologs by tissue  -------------------------------------------------------




# Collect res_df objects by tissue
legs_list <- list(
  AXI_PG = axi_PG_deseq2_legs$res_df,
  AXI_WB = axi_WB_deseq2_legs$res_df,
  AXG    = axg_deseq2_legs$res_df,
  AXP_WB = axp_WB_deseq2_legs$res_df,
  AXP_MK = axp_MK_deseq2_legs$res_df
)

ovary_list <- list(
  AXI_PG = axi_PG_deseq2_ovary$res_df,
  AXI_WB = axi_WB_deseq2_ovary$res_df,
  AXG    = axg_deseq2_ovary$res_df,
  AXP_WB = axp_WB_deseq2_ovary$res_df,
  AXP_MK = axp_MK_deseq2_ovary$res_df
)

# Standardise dominance labels across all crosses

standardise_dominance <- function(res_df) {
  res_df %>%
    mutate(dominance = case_when(
      grepl("^A", dominance) ~ "A_dominant",
      grepl("^B", dominance) ~ "B_dominant",
      TRUE ~ "Nondominant"
    ))
}


legs_list  <- lapply(legs_list,  standardise_dominance)
ovary_list <- lapply(ovary_list, standardise_dominance)

legs_list$AXI_WB$dominance %>% unique #testing
legs_list$AXP_MK$dominance %>% unique #testing
lapply(legs_list, function(x) unique(x$dominance)) #testing


# Extract OG lists by dominance category
extract_dominance <- function(res_df_list, category) {
  lapply(res_df_list, function(df) {
    df$Orthogroup[df$dominance == category & !is.na(df$dominance)]
  })
}


# Convert gene lists to UpSetR binary membership matrix
# UpSetR expects a binary membership matrix:
#   rows    = all unique orthogroups across all lineages
#   columns = one per lineage (1 = present in that lineage, 0 = absent)
#
# unlist() flattens all vectors into one, unique() removes duplicates
# → gives the full universe of orthogroups to test membership against.
# lapply then checks, for each lineage, whether each orthogroup is in its list.
# as.integer() converts TRUE/FALSE to 1/0 as UpSetR requires.

to_upset_input <- function(gene_lists) {
  all_genes <- unique(unlist(gene_lists))
  mat <- as.data.frame(lapply(gene_lists, function(g) {
    as.integer(all_genes %in% g)
  }))
  rownames(mat) <- all_genes
  mat
}

legs_A  <- to_upset_input(extract_dominance(legs_list,  "A_dominant"))
ovary_A <- to_upset_input(extract_dominance(ovary_list, "A_dominant"))
legs_B  <- to_upset_input(extract_dominance(legs_list,  "B_dominant"))
ovary_B <- to_upset_input(extract_dominance(ovary_list, "B_dominant"))

dim(legs_A) # 297 5
dim(ovary_A) # 414   5
dim(legs_B) # 200   5
dim(ovary_B) # 307   5

pdf("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/3_upset_plots/padj0.5_lfc1/upset_HEB_by_dominance.pdf", 
    width = 14, height = 8)

upset(legs_A, order.by = "freq", nsets = 5,
      sets = c("AXI_PG", "AXI_WB", "AXP_WB", "AXP_MK", "AXG"), keep.order = TRUE,
      mainbar.y.label = "Orthogroup intersections",
      sets.x.label = "A-dominant OGs per lineage - Leg",
      text.scale      = c(1.6, 1.6, 1, 1.6, 1.6, 1.6),
      mb.ratio = c(0.6, 0.4))

upset(legs_B, order.by = "freq", nsets = 5,
      sets = c("AXI_PG", "AXI_WB", "AXP_WB", "AXP_MK", "AXG"), keep.order = TRUE,
      mainbar.y.label = "Orthogroup intersections",
      sets.x.label = "B-dominant OGs per lineage",
      text.scale      = c(1.6, 1.6, 1, 1.6, 1.6, 1.6),
      mb.ratio = c(0.6, 0.4))

upset(ovary_A, order.by = "freq", nsets = 5,
      sets = c("AXI_PG", "AXI_WB", "AXP_WB", "AXP_MK", "AXG"), keep.order = TRUE,
      mainbar.y.label = "Orthogroup intersections",
      sets.x.label = "A-dominant OGs per lineage - Ovary",
      text.scale      = c(1.6, 1.6, 1, 1.6, 1.6, 1.6),
      mb.ratio = c(0.6, 0.4))

upset(ovary_B, order.by = "freq", nsets = 5,
      sets = c("AXI_PG", "AXI_WB", "AXP_WB", "AXP_MK", "AXG"), keep.order = TRUE,
      mainbar.y.label = "Orthogroup intersections",
      sets.x.label = "B-dominant OGs per lineage - Ovary",
      text.scale      = c(1.6, 1.6, 1, 1.6, 1.6, 1.6),
      mb.ratio = c(0.6, 0.4))
dev.off()


## UpSet plot: Overlapping orthologs by tissue and subgenome  -------------------------------------------------------

# Function to combine AB ortholog sets 

to_upset_input_AB <- function(res_df_list) {
  
  # Extract A and B gene lists for each lineage
  A_lists <- extract_dominance(res_df_list, "A_dominant")
  B_lists <- extract_dominance(res_df_list, "B_dominant")
  
  # Rename to lineage_A and lineage_B
  names(A_lists) <- paste0(names(A_lists), "_A")
  names(B_lists) <- paste0(names(B_lists), "_B")
  
  # Combine into one flat list of 10 named vectors
  all_lists <- c(A_lists, B_lists)
  
  # Build binary membership matrix across all unique OGs
  all_genes <- unique(unlist(all_lists)) ## takes the union of all OGs across all 10 sets 
  mat <- as.data.frame(lapply(all_lists, function(g) {
    as.integer(all_genes %in% g)
  }))
  rownames(mat) <- all_genes
  mat
}

legs_AB  <- to_upset_input_AB(legs_list)
dim(legs_AB) # 479  10

ovary_AB <- to_upset_input_AB(ovary_list)
dim(ovary_B) # 307   5


# Set order so A/B pairs sit together in UpSet plots

set_order <- c("AXI_PG_B", "AXI_WB_B", "AXP_WB_B", "AXP_MK_B", "AXG_B",
               "AXI_PG_A", "AXI_WB_A", "AXP_WB_A", "AXP_MK_A", "AXG_A")

pdf("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/3_upset_plots/padj0.5_lfc1/upset_HEB_legs_AB.pdf", 
    width = 14, height = 8)

upset(legs_AB,
      order.by        = "freq",
      nsets           = 10,
      sets            = set_order,
      keep.order      = TRUE,
      mainbar.y.label = "Orthogroup intersections",
      sets.x.label    = "HEB OGs per lineage & subgenome - Legs",
      text.scale      = c(1.6, 1.6, 1, 1.6, 1.6, 1.6),
      mb.ratio        = c(0.6, 0.4))
dev.off()

pdf("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/3_upset_plots/padj0.5_lfc1/upset_HEB_ovary_AB.pdf", 
    width = 14, height = 8)

upset(ovary_AB,
      order.by        = "freq",
      nsets           = 10,
      sets            = set_order,
      keep.order      = TRUE,
      mainbar.y.label = "Orthogroup intersections",
      sets.x.label    = "HEB OGs per lineage & subgenome - Ovary",
      text.scale      = c(1.6, 1.6, 1, 1.6, 1.6, 1.6),
      mb.ratio        = c(0.6, 0.4))
dev.off()


## UpSet plot: Overlapping orthologs by tissue and subgenome  -------------------------------------------------------


# Combine legs and ovary into a single matrix (union/superset)
legs_AB_renamed  <- legs_AB  %>% rename_with(~paste0(.x, "_legs"))
ovary_AB_renamed <- ovary_AB %>% rename_with(~paste0(.x, "_ovary"))

all_AB <- merge(legs_AB_renamed, ovary_AB_renamed, 
                by = "row.names", all = TRUE) %>%
  column_to_rownames("Row.names") %>%
  replace(is.na(.), 0)

dim(all_AB)  #  834  20
colnames(all_AB)

# Plot
set_order_all <- c("AXI_PG_B_ovary", "AXI_WB_B_ovary", "AXP_WB_B_ovary", "AXP_MK_B_ovary", "AXG_B_ovary",
                   "AXI_PG_B_legs", "AXI_WB_B_legs", "AXP_WB_B_legs", "AXP_MK_B_legs", "AXG_B_legs",
                   "AXI_PG_A_ovary", "AXI_WB_A_ovary", "AXP_WB_A_ovary", "AXP_MK_A_ovary", "AXG_A_ovary",
                   "AXI_PG_A_legs", "AXI_WB_A_legs", "AXP_WB_A_legs", "AXP_MK_A_legs", "AXG_A_legs")

pdf("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/3_upset_plots/padj0.5_lfc1/upset_HEB_all_20sets.pdf", width = 18, height = 10)
upset(all_AB,
      order.by        = "freq",
      nsets           = 20,
      sets            = set_order_all,
      keep.order      = TRUE,
      mainbar.y.label = "Orthogroup intersections",
      sets.x.label    = "HEB OGs per lineage & subgenome - Ovary",
      text.scale      = c(1.6, 1.6, 1, 1.6, 1.6, 1.6),
      mb.ratio        = c(0.6, 0.4))

dev.off()



# DESeq2 default with padj0.5, min20 counts across all samples ------------------------

run_deseq2_padj0.5_min20 <- function(counts_matrix, col_data, hap_ref, hap_test,
                               design_formula, output_prefix = NULL,
                               output_dir = "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_default_common_og_AvB_padj_min20counts") {
  
  dds <- DESeqDataSetFromMatrix(counts_matrix, col_data, design = as.formula(design_formula))
  dds$haplotype <- relevel(dds$haplotype, ref = hap_ref)
  
  # Pre-filter: remove genes with total counts < 20 across all samples
  keep <- rowSums(counts(dds)) >= 20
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

# AXI_PG
axi_PG_deseq2_legs <- run_deseq2_padj0.5_min20(
  axi_PG_counts_matrix_legs, axi_PG_col_data_legs,
  hap_ref = "B1", hap_test = "A",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axi_PG_legs"
)

axi_PG_deseq2_ovary <- run_deseq2_padj0.5_min20(
  axi_PG_counts_matrix_ovary, axi_PG_col_data_ovary,
  hap_ref = "B1", hap_test = "A",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axi_PG_ovary"
)

# AXI_WB
axi_WB_deseq2_legs <- run_deseq2_padj0.5_min20(
  axi_WB_counts_matrix_legs, axi_WB_col_data_legs,
  hap_ref = "B1", hap_test = "A",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axi_WB_legs"
)

axi_WB_deseq2_ovary <- run_deseq2_padj0.5_min20(
  axi_WB_counts_matrix_ovary, axi_WB_col_data_ovary,
  hap_ref = "B1", hap_test = "A",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axi_WB_ovary"
)

# AXG
axg_deseq2_legs <- run_deseq2_padj0.5_min20(
  axg_counts_matrix_legs, axg_col_data_legs,
  hap_ref = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axg_legs"
)

axg_deseq2_ovary <- run_deseq2_padj0.5_min20(
  axg_counts_matrix_ovary, axg_col_data_ovary,
  hap_ref = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axg_ovary"
)


# AXP_WB
axp_WB_deseq2_legs <- run_deseq2_padj0.5_min20(
  axp_WB_sub_legs$counts, axp_WB_sub_legs$coldata,
  hap_ref = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axp_WB_legs"
)

axp_WB_deseq2_ovary <- run_deseq2_padj0.5_min20(
  axp_WB_sub_ovary$counts, axp_WB_sub_ovary$coldata,
  hap_ref = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axp_WB_ovary"
)


# AXP_MK
axp_MK_deseq2_legs <- run_deseq2_padj0.5_min20(
  axp_MK_sub_legs$counts, axp_MK_sub_legs$coldata,
  hap_ref = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axp_MK_legs"
)

axp_MK_deseq2_ovary <- run_deseq2_padj0.5_min20(
  axp_MK_sub_ovary$counts, axp_MK_sub_ovary$coldata,
  hap_ref = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axp_MK_ovary"
)


# Volcano plot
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
                           " | sig (padj≤0.05) = ", n_test + n_ref,
                           " | nondominant = ", n_non),
         x        = paste0("log2FC (", hap_test, " / ", hap_ref, ")"),
         y        = "-log10(padj)",
         colour   = NULL) +
    theme_classic(base_size = 11) +
    theme(legend.position = "none",
          plot.subtitle   = element_text(size = 8))
}

# Run on all
deseq2_names <- ls(pattern = "_deseq2_") %>%
  purrr::keep(~ !is.function(get(.x)))

volcano_plots <- lapply(deseq2_names, function(name) {
  plot_volcano_padj(get(name), name)
})
names(volcano_plots) <- deseq2_names

# View individually
volcano_plots$axg_deseq2_legs
volcano_plots$axg_deseq2_ovary
volcano_plots$axi_PG_deseq2_legs
volcano_plots$axi_WB_deseq2_legs

# Or save combined panel
ggsave("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_default_common_og_AvB_padj_min20counts//volcano_all_padj.pdf",
       ggarrange(plotlist = volcano_plots, ncol = 2,
                 nrow     = ceiling(length(volcano_plots) / 2)),
       width  = 14,
       height = 5 * ceiling(length(volcano_plots) / 2))

## UpSet plot: Overlapping orthologs by dominance  -------------------------------------------------------

# Load saved RDS objects

output_dir <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_default_common_og_AvB_padj_min20counts"

axi_PG_deseq2_legs  <- readRDS(file.path(output_dir, "axi_PG_legs_full.rds"))
axi_PG_deseq2_ovary <- readRDS(file.path(output_dir, "axi_PG_ovary_full.rds"))

axi_WB_deseq2_legs  <- readRDS(file.path(output_dir, "axi_WB_legs_full.rds"))
axi_WB_deseq2_ovary <- readRDS(file.path(output_dir, "axi_WB_ovary_full.rds"))

axg_deseq2_legs     <- readRDS(file.path(output_dir, "axg_legs_full.rds"))
axg_deseq2_ovary    <- readRDS(file.path(output_dir, "axg_ovary_full.rds"))

axp_WB_deseq2_legs  <- readRDS(file.path(output_dir, "axp_WB_legs_full.rds"))
axp_WB_deseq2_ovary <- readRDS(file.path(output_dir, "axp_WB_ovary_full.rds"))

axp_MK_deseq2_legs  <- readRDS(file.path(output_dir, "axp_MK_legs_full.rds"))
axp_MK_deseq2_ovary <- readRDS(file.path(output_dir, "axp_MK_ovary_full.rds"))


# Define all datasets
datasets_legs <- list(
  "axg_legs"    = axg_deseq2_legs$res_df,
  "axp_MK_legs" = axp_MK_deseq2_legs$res_df,
  "axp_WB_legs" = axp_WB_deseq2_legs$res_df,
  "axi_WB_legs" = axi_WB_deseq2_legs$res_df,
  "axi_PG_legs" = axi_PG_deseq2_legs$res_df
)

datasets_ovary <- list(
  "axg_ovary"    = axg_deseq2_ovary$res_df,
  "axp_MK_ovary" = axp_MK_deseq2_ovary$res_df,
  "axp_WB_ovary" = axp_WB_deseq2_ovary$res_df,
  "axi_WB_ovary" = axi_WB_deseq2_ovary$res_df,
  "axi_PG_ovary" = axi_PG_deseq2_ovary$res_df
)

# Function to standardize dominance labels across all crosses
standardise_dominance <- function(res_df) {
  res_df %>%
    mutate(dominance = case_when(
      grepl("^A", dominance) ~ "A_dominant",
      grepl("^B", dominance) ~ "B_dominant",
      TRUE ~ "Nondominant"
    ))
}

# Function to extract dominant orthogroups per tissue
get_dominant_sets <- function(datasets, dominance_type) {
  lapply(datasets, function(df) {
    df <- standardise_dominance(df)
    df$Orthogroup[df$dominance == dominance_type]
  })
}

# Build combined matrix for legs and ovary
make_combined_mat <- function(dominance_type) {
  sets_legs  <- get_dominant_sets(datasets_legs,  dominance_type)
  sets_ovary <- get_dominant_sets(datasets_ovary, dominance_type)
  
  combined <- c(sets_legs, sets_ovary)
  
  # Ensure names are preserved correctly
  names(combined) <- c(names(datasets_legs), names(datasets_ovary))
  
  # This will convert it a to binary membership matrix
  fromList(combined)
}


A_mat <- make_combined_mat("A_dominant")
B_mat <- make_combined_mat("B_dominant")

head(A_mat)
head(B_mat)

# Set order for plotting
set_order <- c(
  "axi_PG_ovary", "axi_WB_ovary", "axp_WB_ovary", "axp_MK_ovary", "axg_ovary",
  "axi_PG_legs", "axi_WB_legs", "axp_WB_legs", "axp_MK_legs", "axg_legs"
)

legs_sets  <- c("axi_PG_legs", "axi_WB_legs", "axp_WB_legs", "axp_MK_legs", "axg_legs")
ovary_sets <- c("axi_PG_ovary", "axi_WB_ovary", "axp_WB_ovary", "axp_MK_ovary", "axg_ovary")


# Plot function
plot_upset <- function(mat, title_text, sets_label = "Total orthogroups") {
  upset(
    mat,
    sets            = set_order,
    keep.order      = TRUE,
    order.by        = "freq",
    decreasing      = TRUE,
    mb.ratio        = c(0.6, 0.4),
    text.scale      = c(1.4, 1.2, 1, 1, 1.2, 1),
    point.size      = 3,
    line.size       = 1,
    mainbar.y.label = "Intersection Size",
    sets.x.label    = sets_label
  )
}

pdf("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/3_upset_plots/padj0.5_min20/upset_HEB_by_dominance_in_both_tissues.pdf", 
    width = 14, height = 8)

plot_upset(A_mat, sets_label = "A-dominant orthologs")
plot_upset(B_mat, sets_label = "B-dominant orthologs")

dev.off()




## UpSet plot: Overlapping orthologs by subgenome  -------------------------------------------------------


# Collect res_df objects by tissue
legs_list <- list(
  AXI_PG = axi_PG_deseq2_legs$res_df,
  AXI_WB = axi_WB_deseq2_legs$res_df,
  AXG    = axg_deseq2_legs$res_df,
  AXP_WB = axp_WB_deseq2_legs$res_df,
  AXP_MK = axp_MK_deseq2_legs$res_df
)

ovary_list <- list(
  AXI_PG = axi_PG_deseq2_ovary$res_df,
  AXI_WB = axi_WB_deseq2_ovary$res_df,
  AXG    = axg_deseq2_ovary$res_df,
  AXP_WB = axp_WB_deseq2_ovary$res_df,
  AXP_MK = axp_MK_deseq2_ovary$res_df
)

# Standardise dominance labels across all crosses

standardise_dominance <- function(res_df) {
  res_df %>%
    mutate(dominance = case_when(
      grepl("^A", dominance) ~ "A_dominant",
      grepl("^B", dominance) ~ "B_dominant",
      TRUE ~ "Nondominant"
    ))
}


legs_list  <- lapply(legs_list,  standardise_dominance)
ovary_list <- lapply(ovary_list, standardise_dominance)

legs_list$AXI_WB$dominance %>% unique #testing
legs_list$AXP_MK$dominance %>% unique #testing
lapply(legs_list, function(x) unique(x$dominance)) #testing


# Extract OG lists by dominance category
extract_dominance <- function(res_df_list, category) {
  lapply(res_df_list, function(df) {
    df$Orthogroup[df$dominance == category & !is.na(df$dominance)]
  })
}


# Convert gene lists to UpSetR binary membership matrix
# UpSetR expects a binary membership matrix:
#   rows    = all unique orthogroups across all lineages
#   columns = one per lineage (1 = present in that lineage, 0 = absent)
#
# unlist() flattens all vectors into one, unique() removes duplicates
# → gives the full universe of orthogroups to test membership against.
# lapply then checks, for each lineage, whether each orthogroup is in its list.
# as.integer() converts TRUE/FALSE to 1/0 as UpSetR requires.

to_upset_input <- function(gene_lists) {
  all_genes <- unique(unlist(gene_lists))
  mat <- as.data.frame(lapply(gene_lists, function(g) {
    as.integer(all_genes %in% g)
  }))
  rownames(mat) <- all_genes
  mat
}

legs_A  <- to_upset_input(extract_dominance(legs_list,  "A_dominant"))
ovary_A <- to_upset_input(extract_dominance(ovary_list, "A_dominant"))
legs_B  <- to_upset_input(extract_dominance(legs_list,  "B_dominant"))
ovary_B <- to_upset_input(extract_dominance(ovary_list, "B_dominant"))

dim(legs_A) # 595   5
dim(ovary_A) # 681   5
dim(legs_B) # 439   5
dim(ovary_B) # 516   5

pdf("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/3_upset_plots/padj0.5_min20/upset_HEB_by_dominance.pdf", 
    width = 14, height = 8)

upset(legs_A, order.by = "freq", nsets = 5,
      sets = c("AXI_PG", "AXI_WB", "AXP_WB", "AXP_MK", "AXG"), keep.order = TRUE,
      mainbar.y.label = "Orthogroup intersections",
      sets.x.label = "A-dominant OGs per lineage - Leg",
      text.scale      = c(1.6, 1.6, 1, 1.6, 1.6, 1.6),
      mb.ratio = c(0.6, 0.4))

upset(legs_B, order.by = "freq", nsets = 5,
      sets = c("AXI_PG", "AXI_WB", "AXP_WB", "AXP_MK", "AXG"), keep.order = TRUE,
      mainbar.y.label = "Orthogroup intersections",
      sets.x.label = "B-dominant OGs per lineage",
      text.scale      = c(1.6, 1.6, 1, 1.6, 1.6, 1.6),
      mb.ratio = c(0.6, 0.4))

upset(ovary_A, order.by = "freq", nsets = 5,
      sets = c("AXI_PG", "AXI_WB", "AXP_WB", "AXP_MK", "AXG"), keep.order = TRUE,
      mainbar.y.label = "Orthogroup intersections",
      sets.x.label = "A-dominant OGs per lineage - Ovary",
      text.scale      = c(1.6, 1.6, 1, 1.6, 1.6, 1.6),
      mb.ratio = c(0.6, 0.4))

upset(ovary_B, order.by = "freq", nsets = 5,
      sets = c("AXI_PG", "AXI_WB", "AXP_WB", "AXP_MK", "AXG"), keep.order = TRUE,
      mainbar.y.label = "Orthogroup intersections",
      sets.x.label = "B-dominant OGs per lineage - Ovary",
      text.scale      = c(1.6, 1.6, 1, 1.6, 1.6, 1.6),
      mb.ratio = c(0.6, 0.4))
dev.off()


## UpSet plot: Overlapping orthologs by tissue and subgenome  -------------------------------------------------------

# Function to combine AB ortholog sets 

to_upset_input_AB <- function(res_df_list) {
  
  # Extract A and B gene lists for each lineage
  A_lists <- extract_dominance(res_df_list, "A_dominant")
  B_lists <- extract_dominance(res_df_list, "B_dominant")
  
  # Rename to lineage_A and lineage_B
  names(A_lists) <- paste0(names(A_lists), "_A")
  names(B_lists) <- paste0(names(B_lists), "_B")
  
  # Combine into one flat list of 10 named vectors
  all_lists <- c(A_lists, B_lists)
  
  # Build binary membership matrix across all unique OGs
  all_genes <- unique(unlist(all_lists)) ## takes the union of all OGs across all 10 sets 
  mat <- as.data.frame(lapply(all_lists, function(g) {
    as.integer(all_genes %in% g)
  }))
  rownames(mat) <- all_genes
  mat
}

legs_AB  <- to_upset_input_AB(legs_list)
dim(legs_AB) # 953  10

ovary_AB <- to_upset_input_AB(ovary_list)
dim(ovary_B) # 516   5


# Set order so A/B pairs sit together in UpSet plots

set_order <- c("AXI_PG_B", "AXI_WB_B", "AXP_WB_B", "AXP_MK_B", "AXG_B",
               "AXI_PG_A", "AXI_WB_A", "AXP_WB_A", "AXP_MK_A", "AXG_A")

pdf("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/3_upset_plots/padj0.5_min20//upset_HEB_legs_AB.pdf", 
    width = 14, height = 8)

upset(legs_AB,
      order.by        = "freq",
      nsets           = 10,
      sets            = set_order,
      keep.order      = TRUE,
      mainbar.y.label = "Orthogroup intersections",
      sets.x.label    = "HEB OGs per lineage & subgenome - Legs",
      text.scale      = c(1.6, 1.6, 1, 1.6, 1.6, 1.6),
      mb.ratio        = c(0.6, 0.4))
dev.off()

pdf("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/3_upset_plots/padj0.5_min20//upset_HEB_ovary_AB.pdf", 
    width = 14, height = 8)

upset(ovary_AB,
      order.by        = "freq",
      nsets           = 10,
      sets            = set_order,
      keep.order      = TRUE,
      mainbar.y.label = "Orthogroup intersections",
      sets.x.label    = "HEB OGs per lineage & subgenome - Ovary",
      text.scale      = c(1.6, 1.6, 1, 1.6, 1.6, 1.6),
      mb.ratio        = c(0.6, 0.4))
dev.off()


## UpSet plot: Overlapping orthologs by tissue and subgenome  -------------------------------------------------------


# Combine legs and ovary into a single matrix (union/superset)
legs_AB_renamed  <- legs_AB  %>% rename_with(~paste0(.x, "_legs"))
ovary_AB_renamed <- ovary_AB %>% rename_with(~paste0(.x, "_ovary"))

all_AB <- merge(legs_AB_renamed, ovary_AB_renamed, 
                by = "row.names", all = TRUE) %>%
  column_to_rownames("Row.names") %>%
  replace(is.na(.), 0)

dim(all_AB)  #  1358  20
colnames(all_AB)

# Plot
set_order_all <- c("AXI_PG_B_ovary", "AXI_WB_B_ovary", "AXP_WB_B_ovary", "AXP_MK_B_ovary", "AXG_B_ovary",
                   "AXI_PG_B_legs", "AXI_WB_B_legs", "AXP_WB_B_legs", "AXP_MK_B_legs", "AXG_B_legs",
                   "AXI_PG_A_ovary", "AXI_WB_A_ovary", "AXP_WB_A_ovary", "AXP_MK_A_ovary", "AXG_A_ovary",
                   "AXI_PG_A_legs", "AXI_WB_A_legs", "AXP_WB_A_legs", "AXP_MK_A_legs", "AXG_A_legs")

pdf("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/3_upset_plots/padj0.5_min20/upset_HEB_all_20sets.pdf", width = 18, height = 10)
upset(all_AB,
      order.by        = "freq",
      nsets           = 20,
      sets            = set_order_all,
      keep.order      = TRUE,
      mainbar.y.label = "Orthogroup intersections",
      sets.x.label    = "HEB OGs per lineage & subgenome - Ovary",
      text.scale      = c(1.6, 1.6, 1, 1.6, 1.6, 1.6),
      mb.ratio        = c(0.6, 0.4))

dev.off()



# DISCONTINUED - DESeq2 with empirical normalization factors from median A/B coun --------


run_deseq2_empirical <- function(counts_matrix, col_data, hap_ref, hap_test,
                                 design_formula, norm_factor, norm_haplotype,
                                 output_prefix = NULL,
                                 output_dir    = "deseq2_empirical_ratio_from_counts_common_og_AvB") {
  
  dds <- DESeqDataSetFromMatrix(counts_matrix, col_data, design = as.formula(design_formula))
  dds$haplotype <- relevel(dds$haplotype, ref = hap_ref)
  
  # Standard pre-filter
  keep <- rowSums(counts(dds)) >= 10
  cat("Genes before filter:", nrow(dds), "\n")
  dds <- dds[keep, ]
  cat("Genes after filter: ", nrow(dds), "\n")
  
  # Apply norm factor to specified haplotype
  norm_factors <- matrix(1,
                         nrow = nrow(dds), ncol = ncol(dds),
                         dimnames = list(rownames(dds), colnames(dds)))
  norm_factors[, col_data$haplotype == norm_haplotype] <- norm_factor
  normalizationFactors(dds) <- norm_factors
  cat("Applying norm factor", norm_factor, "to", norm_haplotype, "samples\n")
  
  dds <- DESeq(dds, fitType = "local")
  res <- results(dds, contrast = c("haplotype", hap_test, hap_ref), alpha = 0.05)
  
  bmab <- sapply(levels(dds$haplotype), function(lvl)
    rowMeans(counts(dds, normalized = TRUE)[, dds$haplotype == lvl]))
  bmab <- bmab[rownames(dds), ]
  colnames(bmab) <- paste0("mean_norm_", colnames(bmab))
  
  res_df <- cbind(Orthogroup = rownames(res), bmab, as.data.frame(res))
  res_df$padj[!is.na(res_df$pvalue) & res_df$pvalue == 1] <- 1
  res_df$dominance <- "Nondominant"
  res_df$dominance[res_df$padj <= 0.05 & res_df$log2FoldChange >  1] <- paste0(hap_test, "_dominant")
  res_df$dominance[res_df$padj <= 0.05 & res_df$log2FoldChange < -1] <- paste0(hap_ref,  "_dominant")
  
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
    pct_ref_dominant  = pct_ref_dom,
    norm_factor       = norm_factor,
    norm_haplotype    = norm_haplotype
  )
  
  result <- list(dds = dds, res = res, res_df = res_df, bmab = bmab,
                 dominance_summary = dominance_summary)
  
  if (!is.null(output_prefix)) {
    dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
    saveRDS(result, file.path(output_dir, paste0(output_prefix, "_full.rds")))
    write.csv(res_df,            file.path(output_dir, paste0(output_prefix, "_res_df.csv")),            row.names = FALSE)
    write.csv(dominance_summary, file.path(output_dir, paste0(output_prefix, "_dominance_summary.csv")), row.names = FALSE)
    cat("Saved to", output_dir, "with prefix", output_prefix, "\n")
  }
  
  result
}

# norm factors from obs_ratio_summary

# AXG
axg_empirical_legs <- run_deseq2_empirical(
  axg_counts_matrix_legs, axg_col_data_legs,
  hap_ref        = "B", hap_test       = "A1",
  design_formula = "~ sample_id + haplotype",
  norm_factor    = obs_ratio_summary$norm_factor_legs[obs_ratio_summary$lineage  == "AXG"],
  norm_haplotype = "A1",
  output_prefix  = "axg_legs"
)

axg_empirical_ovary <- run_deseq2_empirical(
  axg_counts_matrix_ovary, axg_col_data_ovary,
  hap_ref        = "B", hap_test       = "A1",
  design_formula = "~ sample_id + haplotype",
  norm_factor    = obs_ratio_summary$norm_factor_ovary[obs_ratio_summary$lineage == "AXG"],
  norm_haplotype = "A1",
  output_prefix  = "axg_ovary"
)

# AXP_MK
axp_MK_empirical_legs <- run_deseq2_empirical(
  axp_MK_sub_legs$counts, axp_MK_sub_legs$coldata,
  hap_ref        = "B", hap_test       = "A1",
  design_formula = "~ sample_id + haplotype",
  norm_factor    = obs_ratio_summary$norm_factor_legs[obs_ratio_summary$lineage  == "AXP_MK"],
  norm_haplotype = "A1",
  output_prefix  = "axp_MK_legs"
)

axp_MK_empirical_ovary <- run_deseq2_empirical(
  axp_MK_sub_ovary$counts, axp_MK_sub_ovary$coldata,
  hap_ref        = "B", hap_test       = "A1",
  design_formula = "~ sample_id + haplotype",
  norm_factor    = obs_ratio_summary$norm_factor_ovary[obs_ratio_summary$lineage == "AXP_MK"],
  norm_haplotype = "A1",
  output_prefix  = "axp_MK_ovary"
)

# AXP_WB
axp_WB_empirical_legs <- run_deseq2_empirical(
  axp_WB_sub_legs$counts, axp_WB_sub_legs$coldata,
  hap_ref        = "B", hap_test       = "A1",
  design_formula = "~ sample_id + haplotype",
  norm_factor    = obs_ratio_summary$norm_factor_legs[obs_ratio_summary$lineage  == "AXP_WB"],
  norm_haplotype = "A1",
  output_prefix  = "axp_WB_legs"
)

axp_WB_empirical_ovary <- run_deseq2_empirical(
  axp_WB_sub_ovary$counts, axp_WB_sub_ovary$coldata,
  hap_ref        = "B", hap_test       = "A1",
  design_formula = "~ sample_id + haplotype",
  norm_factor    = obs_ratio_summary$norm_factor_ovary[obs_ratio_summary$lineage == "AXP_WB"],
  norm_haplotype = "A1",
  output_prefix  = "axp_WB_ovary"
)

# AXI_WB
axi_WB_empirical_legs <- run_deseq2_empirical(
  axi_WB_counts_matrix_legs, axi_WB_col_data_legs,
  hap_ref        = "B1", hap_test       = "A",
  design_formula = "~ sample_id + haplotype",
  norm_factor    = obs_ratio_summary$norm_factor_legs[obs_ratio_summary$lineage  == "AXI_WB"],
  norm_haplotype = "A",
  output_prefix  = "axi_WB_legs"
)

axi_WB_empirical_ovary <- run_deseq2_empirical(
  axi_WB_counts_matrix_ovary, axi_WB_col_data_ovary,
  hap_ref        = "B1", hap_test       = "A",
  design_formula = "~ sample_id + haplotype",
  norm_factor    = obs_ratio_summary$norm_factor_ovary[obs_ratio_summary$lineage == "AXI_WB"],
  norm_haplotype = "A",
  output_prefix  = "axi_WB_ovary"
)

# AXI_PG
axi_PG_empirical_legs <- run_deseq2_empirical(
  axi_PG_counts_matrix_legs, axi_PG_col_data_legs,
  hap_ref        = "B1", hap_test       = "A",
  design_formula = "~ sample_id + haplotype",
  norm_factor    = obs_ratio_summary$norm_factor_legs[obs_ratio_summary$lineage  == "AXI_PG"],
  norm_haplotype = "A",
  output_prefix  = "axi_PG_legs"
)

axi_PG_empirical_ovary <- run_deseq2_empirical(
  axi_PG_counts_matrix_ovary, axi_PG_col_data_ovary,
  hap_ref        = "B1", hap_test       = "A",
  design_formula = "~ sample_id + haplotype",
  norm_factor    = obs_ratio_summary$norm_factor_ovary[obs_ratio_summary$lineage == "AXI_PG"],
  norm_haplotype = "A",
  output_prefix  = "axi_PG_ovary"
)

# VOLCANO PLOT

empirical_names <- ls(pattern = "_empirical_") %>%
  purrr::keep(~ !is.function(get(.x)))

model_type_empirical <- setNames(
  lapply(empirical_names, function(name) {
    if      (grepl("axg|axp", name)) "AAB (empirical)"
    else if (grepl("axi_WB",  name)) "ABB (empirical)"
    else if (grepl("axi_PG",  name)) "AB (empirical)"
    else                             "unknown"
  }),
  empirical_names
)

lfc_plots_empirical <- lapply(empirical_names, function(name) {
  tryCatch({
    obj   <- get(name)
    model <- model_type_empirical[[name]]
    plot_lfc_hist_v2(obj, name, model)
  }, error = function(e) {
    cat("ERROR in", name, ":", conditionMessage(e), "\n")
    NULL
  })
})
names(lfc_plots_empirical) <- empirical_names

out_dir_empirical <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_empirical_ratio_from_counts_common_og_AvB/lfc_histograms"
dir.create(out_dir_empirical, showWarnings = FALSE, recursive = TRUE)

lapply(empirical_names, function(name) {
  p <- lfc_plots_empirical[[name]]
  if (!is.null(p)) {
    ggsave(
      filename = file.path(out_dir_empirical, paste0(name, "_lfc_hist.png")),
      plot     = p,
      width    = 8, height = 5,
      dpi      = 300
    )
  } else {
    cat("Skipping", name, "— plot is NULL\n")
  }
})


# DESeq2 default with padj0.5 threshold, no lfc, min10 counts ---------------------------------

run_deseq2_default_padj <- function(counts_matrix, col_data, hap_ref, hap_test,
                               design_formula, output_prefix = NULL,
                               output_dir = "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_default_common_og_AvB_padj") {
  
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
  
 # if (!is.null(output_prefix)) {
  #  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
   # saveRDS(result, file.path(output_dir, paste0(output_prefix, "_full.rds")))
  #  write.csv(res_df, file.path(output_dir, paste0(output_prefix, "_res_df.csv")), row.names = FALSE)
   # write.csv(dominance_summary, file.path(output_dir, paste0(output_prefix, "_dominance_summary.csv")), row.names = FALSE)
  #  write.csv(sf_df, file.path(output_dir, paste0(output_prefix, "_size_factors.csv")), row.names = FALSE)
  #  cat("Saved to", output_dir, "with prefix", output_prefix, "\n")
  }
  
  result
}

# AXI_PG
axi_PG_deseq2_legs <- run_deseq2_default_padj(
  axi_PG_counts_matrix_legs, axi_PG_col_data_legs,
  hap_ref = "B1", hap_test = "A",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axi_PG_legs"
)

axi_PG_deseq2_ovary <- run_deseq2_default_padj(
  axi_PG_counts_matrix_ovary, axi_PG_col_data_ovary,
  hap_ref = "B1", hap_test = "A",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axi_PG_ovary"
)

# AXI_WB
axi_WB_deseq2_legs <- run_deseq2_default_padj(
  axi_WB_counts_matrix_legs, axi_WB_col_data_legs,
  hap_ref = "B1", hap_test = "A",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axi_WB_legs"
)

axi_WB_deseq2_ovary <- run_deseq2_default_padj(
  axi_WB_counts_matrix_ovary, axi_WB_col_data_ovary,
  hap_ref = "B1", hap_test = "A",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axi_WB_ovary"
)

# AXG
axg_deseq2_legs <- run_deseq2_default_padj(
  axg_counts_matrix_legs, axg_col_data_legs,
  hap_ref = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axg_legs"
)

axg_deseq2_ovary <- run_deseq2_default_padj(
  axg_counts_matrix_ovary, axg_col_data_ovary,
  hap_ref = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axg_ovary"
)


# AXP_WB
axp_WB_deseq2_legs <- run_deseq2_default_padj(
  axp_WB_sub_legs$counts, axp_WB_sub_legs$coldata,
  hap_ref = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axp_WB_legs"
)

axp_WB_deseq2_ovary <- run_deseq2_default_padj(
  axp_WB_sub_ovary$counts, axp_WB_sub_ovary$coldata,
  hap_ref = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axp_WB_ovary"
)


# AXP_MK
axp_MK_deseq2_legs <- run_deseq2_default_padj(
  axp_MK_sub_legs$counts, axp_MK_sub_legs$coldata,
  hap_ref = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axp_MK_legs"
)

axp_MK_deseq2_ovary <- run_deseq2_default_padj(
  axp_MK_sub_ovary$counts, axp_MK_sub_ovary$coldata,
  hap_ref = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axp_MK_ovary"
)


# Volcano plot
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
                           " | sig (padj≤0.05) = ", n_test + n_ref,
                           " | nondominant = ", n_non),
         x        = paste0("log2FC (", hap_test, " / ", hap_ref, ")"),
         y        = "-log10(padj)",
         colour   = NULL) +
    theme_classic(base_size = 11) +
    theme(legend.position = "none",
          plot.subtitle   = element_text(size = 8))
}

# Run on all
deseq2_names <- ls(pattern = "_deseq2_") %>%
  purrr::keep(~ !is.function(get(.x)))

volcano_plots <- lapply(deseq2_names, function(name) {
  plot_volcano_padj(get(name), name)
})
names(volcano_plots) <- deseq2_names

# View individually
volcano_plots$axg_deseq2_legs
volcano_plots$axg_deseq2_ovary
volcano_plots$axi_PG_deseq2_legs
volcano_plots$axi_WB_deseq2_legs

# Or save combined panel
ggsave("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_default_common_og_AvB_padj/volcano_all_padj.pdf",
       ggarrange(plotlist = volcano_plots, ncol = 2,
                 nrow     = ceiling(length(volcano_plots) / 2)),
       width  = 14,
       height = 5 * ceiling(length(volcano_plots) / 2))



## log2FC violin plot ------------------------------------------------------

# Load saved RDS objects

output_dir <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_default_common_og_AvB_padj"

axi_PG_deseq2_legs  <- readRDS(file.path(output_dir, "axi_PG_legs_full.rds"))
axi_PG_deseq2_ovary <- readRDS(file.path(output_dir, "axi_PG_ovary_full.rds"))

axi_WB_deseq2_legs  <- readRDS(file.path(output_dir, "axi_WB_legs_full.rds"))
axi_WB_deseq2_ovary <- readRDS(file.path(output_dir, "axi_WB_ovary_full.rds"))

axg_deseq2_legs     <- readRDS(file.path(output_dir, "axg_legs_full.rds"))
axg_deseq2_ovary    <- readRDS(file.path(output_dir, "axg_ovary_full.rds"))

axp_WB_deseq2_legs  <- readRDS(file.path(output_dir, "axp_WB_legs_full.rds"))
axp_WB_deseq2_ovary <- readRDS(file.path(output_dir, "axp_WB_ovary_full.rds"))

axp_MK_deseq2_legs  <- readRDS(file.path(output_dir, "axp_MK_legs_full.rds"))
axp_MK_deseq2_ovary <- readRDS(file.path(output_dir, "axp_MK_ovary_full.rds"))





## UpSet plot per subgenome ------------------------------------------------


# Load saved RDS objects

output_dir <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_default_common_og_AvB_padj"

axi_PG_deseq2_legs  <- readRDS(file.path(output_dir, "axi_PG_legs_full.rds"))
axi_PG_deseq2_ovary <- readRDS(file.path(output_dir, "axi_PG_ovary_full.rds"))

axi_WB_deseq2_legs  <- readRDS(file.path(output_dir, "axi_WB_legs_full.rds"))
axi_WB_deseq2_ovary <- readRDS(file.path(output_dir, "axi_WB_ovary_full.rds"))

axg_deseq2_legs     <- readRDS(file.path(output_dir, "axg_legs_full.rds"))
axg_deseq2_ovary    <- readRDS(file.path(output_dir, "axg_ovary_full.rds"))

axp_WB_deseq2_legs  <- readRDS(file.path(output_dir, "axp_WB_legs_full.rds"))
axp_WB_deseq2_ovary <- readRDS(file.path(output_dir, "axp_WB_ovary_full.rds"))

axp_MK_deseq2_legs  <- readRDS(file.path(output_dir, "axp_MK_legs_full.rds"))
axp_MK_deseq2_ovary <- readRDS(file.path(output_dir, "axp_MK_ovary_full.rds"))


# Define all datasets
datasets_legs <- list(
  "axg_legs"    = axg_deseq2_legs$res_df,
  "axp_MK_legs" = axp_MK_deseq2_legs$res_df,
  "axp_WB_legs" = axp_WB_deseq2_legs$res_df,
  "axi_WB_legs" = axi_WB_deseq2_legs$res_df,
  "axi_PG_legs" = axi_PG_deseq2_legs$res_df
)

datasets_ovary <- list(
  "axg_ovary"    = axg_deseq2_ovary$res_df,
  "axp_MK_ovary" = axp_MK_deseq2_ovary$res_df,
  "axp_WB_ovary" = axp_WB_deseq2_ovary$res_df,
  "axi_WB_ovary" = axi_WB_deseq2_ovary$res_df,
  "axi_PG_ovary" = axi_PG_deseq2_ovary$res_df
)

# Function to standardize dominance labels across all crosses
standardise_dominance <- function(res_df) {
  res_df %>%
    mutate(dominance = case_when(
      grepl("^A", dominance) ~ "A_dominant",
      grepl("^B", dominance) ~ "B_dominant",
      TRUE ~ "Nondominant"
    ))
}

# Function to extract dominant orthogroups per tissue
get_dominant_sets <- function(datasets, dominance_type) {
  lapply(datasets, function(df) {
    df <- standardise_dominance(df)
    df$Orthogroup[df$dominance == dominance_type]
  })
}

# Build combined matrix for legs and ovary
make_combined_mat <- function(dominance_type) {
  sets_legs  <- get_dominant_sets(datasets_legs,  dominance_type)
  sets_ovary <- get_dominant_sets(datasets_ovary, dominance_type)
  
  combined <- c(sets_legs, sets_ovary)
  
  # Ensure names are preserved correctly
  names(combined) <- c(names(datasets_legs), names(datasets_ovary))
  
  # This will convert it a to binary membership matrix
  fromList(combined)
}


A_mat <- make_combined_mat("A_dominant")
B_mat <- make_combined_mat("B_dominant")

head(A_mat)
head(B_mat)

# Set order for plotting
set_order <- c(
  "axi_PG_ovary", "axi_WB_ovary", "axp_WB_ovary", "axp_MK_ovary", "axg_ovary",
  "axi_PG_legs", "axi_WB_legs", "axp_WB_legs", "axp_MK_legs", "axg_legs"
)

legs_sets  <- c("axi_PG_legs", "axi_WB_legs", "axp_WB_legs", "axp_MK_legs", "axg_legs")
ovary_sets <- c("axi_PG_ovary", "axi_WB_ovary", "axp_WB_ovary", "axp_MK_ovary", "axg_ovary")


# Plot function
plot_upset <- function(mat, title_text, sets_label = "Total orthogroups") {
  upset(
    mat,
    sets            = set_order,
    keep.order      = TRUE,
    order.by        = "freq",
    decreasing      = TRUE,
    mb.ratio        = c(0.6, 0.4),
    text.scale      = c(1.4, 1.2, 1, 1, 1.2, 1),
    point.size      = 3,
    line.size       = 1,
    mainbar.y.label = "Intersection Size",
    sets.x.label    = sets_label
  )
}

pdf("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/3_upset_plots/padj0.5/upset_HEB_by_dominance_in_both_tissues.pdf", 
    width = 14, height = 8)

plot_upset(A_mat, sets_label = "A-dominant orthologs")
plot_upset(B_mat, sets_label = "B-dominant orthologs")

dev.off()



## UpSet plot: Overlapping orthologs by tissue  -------------------------------------------------------


# Collect res_df objects by tissue
legs_list <- list(
  AXI_PG = axi_PG_deseq2_legs$res_df,
  AXI_WB = axi_WB_deseq2_legs$res_df,
  AXG    = axg_deseq2_legs$res_df,
  AXP_WB = axp_WB_deseq2_legs$res_df,
  AXP_MK = axp_MK_deseq2_legs$res_df
)

ovary_list <- list(
  AXI_PG = axi_PG_deseq2_ovary$res_df,
  AXI_WB = axi_WB_deseq2_ovary$res_df,
  AXG    = axg_deseq2_ovary$res_df,
  AXP_WB = axp_WB_deseq2_ovary$res_df,
  AXP_MK = axp_MK_deseq2_ovary$res_df
)

# Standardise dominance labels across all crosses

standardise_dominance <- function(res_df) {
  res_df %>%
    mutate(dominance = case_when(
      grepl("^A", dominance) ~ "A_dominant",
      grepl("^B", dominance) ~ "B_dominant",
      TRUE ~ "Nondominant"
    ))
}


legs_list  <- lapply(legs_list,  standardise_dominance)
ovary_list <- lapply(ovary_list, standardise_dominance)

legs_list$AXI_WB$dominance %>% unique #testing
legs_list$AXP_MK$dominance %>% unique #testing
lapply(legs_list, function(x) unique(x$dominance)) #testing


# Extract OG lists by dominance category
extract_dominance <- function(res_df_list, category) {
  lapply(res_df_list, function(df) {
    df$Orthogroup[df$dominance == category & !is.na(df$dominance)]
  })
}


# Convert gene lists to UpSetR binary membership matrix
# UpSetR expects a binary membership matrix:
#   rows    = all unique orthogroups across all lineages
#   columns = one per lineage (1 = present in that lineage, 0 = absent)
#
# unlist() flattens all vectors into one, unique() removes duplicates
# → gives the full universe of orthogroups to test membership against.
# lapply then checks, for each lineage, whether each orthogroup is in its list.
# as.integer() converts TRUE/FALSE to 1/0 as UpSetR requires.

to_upset_input <- function(gene_lists) {
  all_genes <- unique(unlist(gene_lists))
  mat <- as.data.frame(lapply(gene_lists, function(g) {
    as.integer(all_genes %in% g)
  }))
  rownames(mat) <- all_genes
  mat
}


legs_A  <- to_upset_input(extract_dominance(legs_list,  "A_dominant"))
ovary_A <- to_upset_input(extract_dominance(ovary_list, "A_dominant"))
legs_B  <- to_upset_input(extract_dominance(legs_list,  "B_dominant"))
ovary_B <- to_upset_input(extract_dominance(ovary_list, "B_dominant"))

dim(legs_A)
dim(ovary_A)
dim(legs_B)
dim(ovary_B)

pdf("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/3_upset_plots/padj0.5/upset_HEB_by_dominance.pdf", 
    width = 14, height = 8)

upset(legs_A, order.by = "freq", nsets = 5,
      sets = c("AXI_PG", "AXI_WB", "AXP_WB", "AXP_MK", "AXG"), keep.order = TRUE,
      mainbar.y.label = "Orthogroup intersections",
      sets.x.label = "A-dominant OGs per lineage - Leg",
      text.scale      = c(1.6, 1.6, 1, 1.6, 1.6, 1.6),
      mb.ratio = c(0.6, 0.4))

upset(legs_B, order.by = "freq", nsets = 5,
      sets = c("AXI_PG", "AXI_WB", "AXP_WB", "AXP_MK", "AXG"), keep.order = TRUE,
      mainbar.y.label = "Orthogroup intersections",
      sets.x.label = "B-dominant OGs per lineage",
      text.scale      = c(1.6, 1.6, 1, 1.6, 1.6, 1.6),
      mb.ratio = c(0.6, 0.4))

upset(ovary_A, order.by = "freq", nsets = 5,
      sets = c("AXI_PG", "AXI_WB", "AXP_WB", "AXP_MK", "AXG"), keep.order = TRUE,
      mainbar.y.label = "Orthogroup intersections",
      sets.x.label = "A-dominant OGs per lineage - Ovary",
      text.scale      = c(1.6, 1.6, 1, 1.6, 1.6, 1.6),
      mb.ratio = c(0.6, 0.4))

upset(ovary_B, order.by = "freq", nsets = 5,
      sets = c("AXI_PG", "AXI_WB", "AXP_WB", "AXP_MK", "AXG"), keep.order = TRUE,
      mainbar.y.label = "Orthogroup intersections",
      sets.x.label = "B-dominant OGs per lineage - Ovary",
      text.scale      = c(1.6, 1.6, 1, 1.6, 1.6, 1.6),
      mb.ratio = c(0.6, 0.4))
dev.off()



## UpSet plot: Overlapping orthologs by tissue and subgenome  -------------------------------------------------------

# Function to combine AB ortholog sets 

to_upset_input_AB <- function(res_df_list) {
  
  # Extract A and B gene lists for each lineage
  A_lists <- extract_dominance(res_df_list, "A_dominant")
  B_lists <- extract_dominance(res_df_list, "B_dominant")
  
  # Rename to lineage_A and lineage_B
  names(A_lists) <- paste0(names(A_lists), "_A")
  names(B_lists) <- paste0(names(B_lists), "_B")
  
  # Combine into one flat list of 10 named vectors
  all_lists <- c(A_lists, B_lists)
  
  # Build binary membership matrix across all unique OGs
  all_genes <- unique(unlist(all_lists)) ## takes the union of all OGs across all 10 sets 
  mat <- as.data.frame(lapply(all_lists, function(g) {
    as.integer(all_genes %in% g)
  }))
  rownames(mat) <- all_genes
  mat
}

legs_AB  <- to_upset_input_AB(legs_list)
dim(legs_AB) # 947 5

ovary_AB <- to_upset_input_AB(ovary_list)
dim(ovary_B) # 515 5


# Set order so A/B pairs sit together in UpSet plots

set_order <- c("AXI_PG_B", "AXI_WB_B", "AXP_WB_B", "AXP_MK_B", "AXG_B",
               "AXI_PG_A", "AXI_WB_A", "AXP_WB_A", "AXP_MK_A", "AXG_A")

pdf("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/3_upset_plots/padj0.5/upset_HEB_legs_AB.pdf", 
    width = 14, height = 8)

upset(legs_AB,
      order.by        = "freq",
      nsets           = 10,
      sets            = set_order,
      keep.order      = TRUE,
      mainbar.y.label = "Orthogroup intersections",
      sets.x.label    = "HEB OGs per lineage & subgenome - Legs",
      text.scale      = c(1.6, 1.6, 1, 1.6, 1.6, 1.6),
      mb.ratio        = c(0.6, 0.4))
dev.off()

pdf("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/3_upset_plots/upset_HEB_ovary_AB.pdf", 
    width = 14, height = 8)

upset(ovary_AB,
      order.by        = "freq",
      nsets           = 10,
      sets            = set_order,
      keep.order      = TRUE,
      mainbar.y.label = "Orthogroup intersections",
      sets.x.label    = "HEB OGs per lineage & subgenome - Ovary",
      text.scale      = c(1.6, 1.6, 1, 1.6, 1.6, 1.6),
      mb.ratio        = c(0.6, 0.4))
dev.off()


## UpSet plot: Overlapping orthologs by tissue and subgenome  -------------------------------------------------------


# Combine legs and ovary into a single matrix (union/superset)
legs_AB_renamed  <- legs_AB  %>% rename_with(~paste0(.x, "_legs"))
ovary_AB_renamed <- ovary_AB %>% rename_with(~paste0(.x, "_ovary"))

all_AB <- merge(legs_AB_renamed, ovary_AB_renamed, 
                by = "row.names", all = TRUE) %>%
  column_to_rownames("Row.names") %>%
  replace(is.na(.), 0)

dim(all_AB)  # 1353 × 20
colnames(all_AB)

# Plot
set_order_all <- c("AXI_PG_B_ovary", "AXI_WB_B_ovary", "AXP_WB_B_ovary", "AXP_MK_B_ovary", "AXG_B_ovary",
               "AXI_PG_B_legs", "AXI_WB_B_legs", "AXP_WB_B_legs", "AXP_MK_B_legs", "AXG_B_legs",
               "AXI_PG_A_ovary", "AXI_WB_A_ovary", "AXP_WB_A_ovary", "AXP_MK_A_ovary", "AXG_A_ovary",
               "AXI_PG_A_legs", "AXI_WB_A_legs", "AXP_WB_A_legs", "AXP_MK_A_legs", "AXG_A_legs")

pdf("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/3_upset_plots/padj0.5/upset_HEB_all_20sets.pdf", width = 18, height = 10)
upset(all_AB,
      order.by        = "freq",
      nsets           = 20,
      sets            = set_order_all,
      keep.order      = TRUE,
      mainbar.y.label = "Orthogroup intersections",
      sets.x.label    = "HEB OGs per lineage & subgenome - Ovary",
      text.scale      = c(1.6, 1.6, 1, 1.6, 1.6, 1.6),
      mb.ratio        = c(0.6, 0.4))

dev.off()



# PCA per tissue with HEB signal using factoextra ------------------------------------

# 1. Build encoded HEB matrix

# Encode dominance as numeric: A_dominant=1, B_dominant=-1, Nondominant=0

encode_replicate_matrix <- function(rep_list) {
  # Get union of all OGs across all replicates
  all_ogs <- unique(unlist(lapply(rep_list, names)))
  
  # For each replicate, encode its HEB status as -1/0/1
  mat <- lapply(rep_list, function(status_vec) {
    encoded <- case_when(
      status_vec[all_ogs] == "A_dominant"  ~  1,
      status_vec[all_ogs] == "B_dominant"  ~ -1,
      TRUE                                 ~  0
    )
    encoded[is.na(encoded)] <- 0   # OGs not expressed in this replicate = 0
    encoded
  })
  
  # Bind into matrix: rows = replicates, cols = OGs
  mat <- do.call(rbind, mat)
  rownames(mat) <- names(rep_list)
  as.data.frame(mat)
}


# Build matrices per tissue
heb_mat_legs  <- encode_replicate_matrix(all_reps_legs)
heb_mat_ovary <- encode_replicate_matrix(all_reps_ovary)

cat("Legs matrix: ", nrow(heb_mat_legs),  "replicates ×", ncol(heb_mat_legs),  "OGs\n") #23 replicates × 6637 OGs
cat("Ovary matrix:", nrow(heb_mat_ovary), "replicates ×", ncol(heb_mat_ovary), "OGs\n") #21 replicates × 6473 OGs


# 2. Remove zero-variance OGs
# If an OG has the same value (all 0 = Nondominant) across every single replicate, it contributes zero information to separating samples

heb_mat_legs  <- heb_mat_legs[,  apply(heb_mat_legs,  2, var) > 0]
heb_mat_ovary <- heb_mat_ovary[, apply(heb_mat_ovary, 2, var) > 0]

cat("After filtering — Legs OGs:", ncol(heb_mat_legs),
    "| Ovary OGs:", ncol(heb_mat_ovary), "\n") #After filtering — Legs OGs: 3246 | Ovary OGs: 2565 


# 3. Run PCA with FactoMineR
# scale.unit = TRUE standardises each OG to unit variance
# ncp = 5 retains 5 principal components
# graph = FALSE suppresses automatic plots

# Keep only the part after the dot: "AXI_PG_legs.AXI-PG-L-3" → "AXI-PG-L-3"
rownames(heb_mat_legs)  <- str_extract(rownames(heb_mat_legs),  "[^.]+$")
rownames(heb_mat_ovary) <- str_extract(rownames(heb_mat_ovary), "[^.]+$")

pca_legs  <- PCA(heb_mat_legs,  scale.unit = TRUE, ncp = 5, graph = FALSE)
pca_ovary <- PCA(heb_mat_ovary, scale.unit = TRUE, ncp = 5, graph = FALSE)

# Check variance explained — equivalent to paper reporting PC1/PC2/%
get_eig(pca_legs)
get_eig(pca_ovary)

# Scree plots — how much variance each PC explains
fviz_screeplot(pca_legs,  addlabels = TRUE, title = "Scree plot — Legs")
fviz_screeplot(pca_ovary, addlabels = TRUE, title = "Scree plot — Ovary")


# 4. Build metadata for colouring
meta_legs <- data.frame(
  sample  = rownames(heb_mat_legs),
  lineage = case_when(
    str_detect(rownames(heb_mat_legs), "AXP-WB") ~ "AXP_WB",
    str_detect(rownames(heb_mat_legs), "AXP-MK") ~ "AXP_MK",
    str_detect(rownames(heb_mat_legs), "AXI-PG") ~ "AXI_PG",
    str_detect(rownames(heb_mat_legs), "AXI-WB") ~ "AXI_WB",
    str_detect(rownames(heb_mat_legs), "AXG")    ~ "AXG"
  )
)

table(meta_legs$lineage)

meta_ovary <- data.frame(
  sample  = rownames(heb_mat_ovary),
  lineage = case_when(
    str_detect(rownames(heb_mat_ovary), "AXP-WB") ~ "AXP_WB",  # must come before AXI-WB
    str_detect(rownames(heb_mat_ovary), "AXP-MK") ~ "AXP_MK",
    str_detect(rownames(heb_mat_ovary), "AXI-PG") ~ "AXI_PG",
    str_detect(rownames(heb_mat_ovary), "AXI-WB") ~ "AXI_WB",
    str_detect(rownames(heb_mat_ovary), "AXG")    ~ "AXG"
  )
)

table(meta_ovary$lineage)

# Extract PCA coordinates and add metadata
pca_df_legs <- as.data.frame(pca_legs$ind$coord) %>%
  rownames_to_column("sample") %>%
  mutate(lineage = meta_legs$lineage)

pca_df_ovary <- as.data.frame(pca_ovary$ind$coord) %>%
  rownames_to_column("sample") %>%
  mutate(lineage = meta_ovary$lineage)

# Get variance explained for axis labels 
var_legs  <- round(get_eig(pca_legs)[1:2,  "variance.percent"], 1)
var_ovary <- round(get_eig(pca_ovary)[1:2, "variance.percent"], 1)

# Plot — pure ggplot2, full control over point size 
p_legs <- ggplot(pca_df_legs, aes(x = Dim.1, y = Dim.2, colour = lineage)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  geom_point(size = 2, shape = 19) +
  labs(
    title  = "PCA of HEB profiles - Legs",
    x      = paste0("Dim1 (", var_legs[1],  "%)"),
    y      = paste0("Dim2 (", var_legs[2],  "%)"),
    colour = "Lineage"
  ) +
  theme_classic(base_size = 14)

p_ovary <- ggplot(pca_df_ovary, aes(x = Dim.1, y = Dim.2, colour = lineage)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  geom_point(size = 2, shape = 19) +
  labs(
    title  = "PCA of HEB profiles - Ovary",
    x      = paste0("Dim1 (", var_ovary[1], "%)"),
    y      = paste0("Dim2 (", var_ovary[2], "%)"),
    colour = "Lineage"
  ) +
  theme_classic(base_size = 14)

p_legs
p_ovary

pdf("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/4_pca_plots/padj0.5/PCA_HEB_legs.pdf",  width = 8, height = 6); print(p_legs);  dev.off()
pdf("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/4_pca_plots/padj0.5/PCA_HEB_ovary.pdf", width = 8, height = 6); print(p_ovary); dev.off()



# PCA both tissues with HEB signal using factoextra ------------------------------------

# Combine legs and ovary matrices — need same OG columns
# Union of all OGs across both matrices
all_ogs <- union(colnames(heb_mat_legs), colnames(heb_mat_ovary))
cat("Union:", length(all_ogs), "OGs\n") #4519 OGs

# Expand each matrix to full union — missing OGs filled with 0
heb_mat_legs_full  <- heb_mat_legs[,  intersect(all_ogs, colnames(heb_mat_legs))]
heb_mat_ovary_full <- heb_mat_ovary[, intersect(all_ogs, colnames(heb_mat_ovary))]

# Add missing OG columns as 0
missing_from_legs  <- setdiff(all_ogs, colnames(heb_mat_legs))
missing_from_ovary <- setdiff(all_ogs, colnames(heb_mat_ovary))

heb_mat_legs_full[,  missing_from_legs]  <- 0
heb_mat_ovary_full[, missing_from_ovary] <- 0

# Ensure same column order
heb_mat_legs_full  <- heb_mat_legs_full[,  all_ogs]
heb_mat_ovary_full <- heb_mat_ovary_full[, all_ogs]

# Combine
heb_mat_all <- rbind(heb_mat_legs_full, heb_mat_ovary_full)
cat("Combined matrix:", nrow(heb_mat_all), "replicates ×", ncol(heb_mat_all), "OGs\n") # 44 replicates × 4518 OGs

# Remove zero variance OGs
heb_mat_all <- heb_mat_all[, apply(heb_mat_all, 2, var) > 0]
cat("After filtering:", ncol(heb_mat_all), "OGs\n") #4518 OGs

# Run single PCA
pca_all <- PCA(heb_mat_all, scale.unit = TRUE, ncp = 5, graph = FALSE)
get_eig(pca_all)

# Metadata
meta_all <- data.frame(
  sample  = rownames(heb_mat_all),
  tissue  = c(rep("Legs", nrow(heb_mat_legs)), rep("Ovary", nrow(heb_mat_ovary))),
  lineage = case_when(
    str_detect(rownames(heb_mat_all), "AXP-WB") ~ "AXP_WB",
    str_detect(rownames(heb_mat_all), "AXP-MK") ~ "AXP_MK",
    str_detect(rownames(heb_mat_all), "AXI-PG") ~ "AXI_PG",
    str_detect(rownames(heb_mat_all), "AXI-WB") ~ "AXI_WB",
    str_detect(rownames(heb_mat_all), "AXG")    ~ "AXG"
  )
)

table(meta_all$lineage, meta_all$tissue)

# Plot
var_all <- round(get_eig(pca_all)[1:2, "variance.percent"], 1)

pca_df_all <- as.data.frame(pca_all$ind$coord) %>%
  rownames_to_column("sample") %>%
  mutate(lineage = meta_all$lineage,
         tissue  = meta_all$tissue)

p_all <- ggplot(pca_df_all, aes(x = Dim.1, y = Dim.2,
                                colour = lineage, shape = tissue)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  geom_point(size = 2) +
  scale_shape_manual(values = c(Legs = 16, Ovary = 17)) +
  labs(
    title  = "PCA of HEB profiles - Legs and Ovary",
    x      = paste0("Dim1 (", var_all[1], "%)"),
    y      = paste0("Dim2 (", var_all[2], "%)"),
    colour = "Lineage",
    shape  = "Tissue"
  ) +
  theme_classic(base_size = 14)

pdf("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/4_pca_plots/padj0.5/PCA_HEB_all.pdf", width = 8, height = 6); print(p_all); dev.off()



  
# TO DO ----> GO ontology -------------------------------------------------------------

# Load eggnog annotations for each lineage (.emapper.annotations file contains GO terms)
read_eggnog <- function(path) {
  df <- read_tsv(path, comment = "##", col_names = TRUE, show_col_types = FALSE)
  colnames(df)[1] <- "gene_id" # rename first col 
  df %>%
    dplyr::select(gene_id, GOs) %>%
    filter(!is.na(GOs) & GOs != "-") %>% #remove NAs 
    mutate(gene_id = str_remove(gene_id, "\\.t\\d+$")) #remove transcript id suffixes
}

eggnog_axg <- read_eggnog("/nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/eggnog_whole_genomes/axg_annevo_gemoma_combined.emapper.annotations")
eggnog_axp <- read_eggnog("/nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/eggnog_whole_genomes/axp_annevo_gemoma_combined.emapper.annotations")
eggnog_axi <- read_eggnog("/nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/eggnog_whole_genomes/axi_annevo_gemoma_combined.emapper.annotations")


# Build TERM2GENE dataframe for clusterProfiler
# column 1 = GO term ID (e.g. GO:0006950)
# column 2 = gene ID
 
build_term2gene <- function(eggnog_df) {
  df <- eggnog_df %>%
    separate_rows(GOs, sep = ",") #separate GO term by ,
  
  colnames(df)  # print to see actual names after separation
  
  df %>%
    filter(!is.na(GOs) & GOs != "-") %>%
    dplyr::select(GOs, gene_id) %>%
    set_names(c("term", "gene")) %>%   # rename by position, avoids name issues
    distinct() #removes any duplicate gene pairs
}

term2gene_axg <- build_term2gene(eggnog_axg)
term2gene_axp <- build_term2gene(eggnog_axp)
term2gene_axi <- build_term2gene(eggnog_axi)

head(term2gene_axg)

# Map lineage-specific OG to their gene ID
og2gene_axg <- sco %>% dplyr::select(Orthogroup, A = axg_A1,  B = axg_A3_B)
og2gene_axp <- sco %>% dplyr::select(Orthogroup, A = axp_A1,  B = axp_B)
og2gene_axi <- sco %>% dplyr::select(Orthogroup, A = axi_A,   B = axi_B1)

og_to_genes <- function(og_list, og2gene_df, subgenome = "A") {
  og2gene_df %>%
    filter(Orthogroup %in% og_list) %>% #search for OG in og2gene
    pull(!!sym(subgenome)) %>% #grab the subgenome column
    na.omit() %>%
    unique()
}

# Run enricher() for one gene set

run_go <- function(gene_list, background, term2gene, label) {
  if (length(gene_list) == 0) {
    cat(label, "— skipped (no genes)\n")
    return(NULL)
  }
  res <- enricher(
    gene          = gene_list,
    universe      = background, #all expressed OGs
    TERM2GENE     = term2gene,
    pvalueCutoff  = 0.05, #p-value of 0.05 or lower 
    pAdjustMethod = "BH", #Benjamini-Hochberg FDR correction
    minGSSize     = 3, #minimum gene set size of at least three 
    maxGSSize     = 500 #maximum gene set size of at least three 
  )
  n_sig <- if (!is.null(res)) sum(res@result$p.adjust <= 0.05, na.rm = TRUE) else 0
  cat(label, "— significant GO terms:", n_sig, "\n")
  res
}


# Run GO analysis for A and B subgenomes
## this will pull A and B dominant OG lists and map them to their gene IDS, then run the enrichment analysis 

run_go_cross <- function(res_df, og2gene, term2gene, cross_label) {
  og_A  <- res_df %>% filter(dominance == "A_dominant") %>% pull(Orthogroup)
  og_B  <- res_df %>% filter(dominance == "B_dominant") %>% pull(Orthogroup)
  og_bg <- res_df %>% pull(Orthogroup) # all tested OGs = background
  
  # A subgenome gene IDs used as representative for all sets (per paper)
  genes_A  <- og_to_genes(og_A, og2gene, "A")
  genes_B  <- og_to_genes(og_B, og2gene, "A")
  genes_bg <- og_to_genes(og_bg, og2gene, "A")
  
  cat("\n---", cross_label, "---\n")
  cat("A-dominant OGs:", length(og_A), "→ genes:", length(genes_A), "\n")
  cat("B-dominant OGs:", length(og_B), "→ genes:", length(genes_B), "\n")
  cat("Background OGs:", length(og_bg), "→ genes:", length(genes_bg), "\n")
  
  list(
    A  = run_go(genes_A, genes_bg, term2gene, paste(cross_label, "A-dominant")),
    B  = run_go(genes_B, genes_bg, term2gene, paste(cross_label, "B-dominant")),
    label = cross_label
  )
}

go_results_legs <- list(
  AXG    = run_go_cross(legs_list$AXG,    og2gene_axg, term2gene_axg, "AXG_legs"),
  AXP_WB = run_go_cross(legs_list$AXP_WB, og2gene_axp, term2gene_axp, "AXP_WB_legs"),
  AXP_MK = run_go_cross(legs_list$AXP_MK, og2gene_axp, term2gene_axp, "AXP_MK_legs"),
  AXI_PG = run_go_cross(legs_list$AXI_PG, og2gene_axi, term2gene_axi, "AXI_PG_legs"),
  AXI_WB = run_go_cross(legs_list$AXI_WB, og2gene_axi, term2gene_axi, "AXI_WB_legs")
)




































