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
library(KEGGREST)
setwd("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC")

# Output directories
OUT_QC      <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF/commonOrtho_paj0.5_min10counts/qc_plots"
OUT_DESEQ2  <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF/commonOrtho_paj0.5_min10counts"
OUT_PCA     <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF/commonOrtho_paj0.5_min10counts/pca_plots"
OUT_GO      <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF/commonOrtho_paj0.5_min10counts/GO_analysis/topGO"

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
axx_A1_vcf_counts    <- clean_one_file_vcf(file.path(COUNT_DIR, "axx_A1_eagleVCF_gene_counts.txt"))
axx_A3_vcf_counts    <- clean_one_file_vcf(file.path(COUNT_DIR, "axx_A3_eagleVCF_gene_counts.txt"))


# 3. QC library size ---------------------------------------------------------

# Function to extract library size
get_libsizes <- function(df, file_name) {
  df %>%
    dplyr::select(Geneid, where(is.numeric)) %>%
    pivot_longer(-Geneid, names_to = "sample", values_to = "count") %>%
    group_by(sample) %>%
    summarise(lib_size = sum(count, na.rm = TRUE)) %>%
    mutate(file = file_name)
}

# QC library size
qc_vcf <- bind_rows(
  get_libsizes(axg_A1_vcf_counts,    "axg_A1"),
  get_libsizes(axg_B_vcf_counts,     "axg_B"),
  get_libsizes(axp_A1_vcf_counts,    "axp_A1"),
  get_libsizes(axp_B_vcf_counts,     "axp_B"),
  get_libsizes(axi_WB_A_vcf_counts,  "axi_WB_A"),
  get_libsizes(axi_WB_B1_vcf_counts, "axi_WB_B1"),
  get_libsizes(axi_PG_A_vcf_counts,  "axi_PG_A"),
  get_libsizes(axi_PG_B1_vcf_counts, "axi_PG_B1"),
  get_libsizes(axx_A1_vcf_counts,    "axx_A1"),
  get_libsizes(axx_A3_vcf_counts,    "axx_A3")
) %>%
  mutate(sample = as.character(sample)) %>%
  filter(str_detect(sample, "^[A-Z]{3}-[A-Z]{2}-[A-Z]-[0-9]+$")) %>%
  mutate(
    parts      = str_split_fixed(sample, "-", 4),
    lineage    = parts[, 1],
    population = parts[, 2],
    tissue     = parts[, 3],
    replicate  = parts[, 4],
    pop_tissue = interaction(population, tissue, sep = " / ")
  )


p_libsize_log <- ggplot(qc_vcf, aes(x = file, y = lib_size, colour = pop_tissue)) +
  geom_point(position = position_jitter(width = 0.25, height = 0),
             size = 2.5, alpha = 0.7) +
  scale_y_log10(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title  = "Eagle-VCF: library sizes (log10)",
       x      = "Lineage_subgenome",
       y      = "N reads mapped to genes (log10)",
       colour = "Population / Tissue")

p_libsize_raw <- ggplot(qc_vcf, aes(x = file, y = lib_size, colour = pop_tissue)) +
  geom_point(position = position_jitter(width = 0.25, height = 0),
             size = 2.5, alpha = 0.7) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title  = "Eagle-VCF: library sizes (raw)",
       x      = "Lineage_subgenome",
       y      = "N reads mapped to genes",
       colour = "Population / Tissue")

p_libsize_log
p_libsize_raw

#ggsave(file.path(OUT_QC, "qc_libsize_eagleVCF_log10.pdf"), p_libsize_log, width = 12, height = 6)
#ggsave(file.path(OUT_QC, "qc_libsize_eagleVCF_raw.pdf"), p_libsize_raw, width = 12, height = 6)


# Library size summary stats

libsize_summary <- qc_vcf %>%
  group_by(file, population, tissue) %>%
  summarise(
    n      = n(),
    mean   = round(mean(lib_size),   0),
    median = round(median(lib_size), 0),
    sd     = round(sd(lib_size),     0),
    min    = round(min(lib_size),    0),
    max    = round(max(lib_size),    0),
    # cv_pct is the coefficient of variation expressed as a percentage
    # low CV= samples have consistent lib size, high CV = some samples are outliers pulling the spread apart
    cv_pct = round(sd(lib_size) / mean(lib_size) * 100, 1),
    .groups = "drop"
  ) %>%
  arrange(file, population, tissue)

print(libsize_summary)
#write.csv(libsize_summary, file.path(OUT_QC, "libsize_summary.csv"), row.names = FALSE)


# Inspecting just the AXP lib sizes:
libsize_summary |> 
  dplyr::filter(population %in% c("MK", "WB"), grepl("axp", file)) |>
  dplyr::arrange(population, tissue)


# 4. Make count matrix ------------------------------------------------------------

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


# 5. Load single-copy orthologs between AXP, AXG, AXI -----------------------------------------

sco <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/orthofinder/results/Results_May02/Orthogroups/SCO_axg_axp_axi_allhaps.tsv",
                  delim = "\t") %>%
  as.data.frame() %>%
  mutate(across(-Orthogroup, ~str_remove(.x, "\\.t\\d+$")))

cat("SCO dimensions:", dim(sco), "\n") #8807
colnames(sco)


# 6. Subset counts to SCO genes ----------------------------------------------

# Define sample cols
axg_sample_cols    <- grep("^AXG-",     colnames(axg_A1_vcf_counts),    value = TRUE)

axp_WB_sample_cols <- grep("^AXP-WB-",  colnames(axp_A1_vcf_counts),    value = TRUE)
axp_MK_sample_cols <- grep("^AXP-MK-",  colnames(axp_A1_vcf_counts),    value = TRUE)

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
#axp_A1_MK_sco <- subset_to_sco(axp_A1_vcf_counts,    sco, "axp_A1",   axp_MK_sample_cols)
#axp_B_MK_sco  <- subset_to_sco(axp_B_vcf_counts,     sco, "axp_B",    axp_MK_sample_cols)

axi_WB_A_sco  <- subset_to_sco(axi_WB_A_vcf_counts,  sco, "axi_A",    axi_WB_sample_cols)
axi_WB_B1_sco <- subset_to_sco(axi_WB_B1_vcf_counts, sco, "axi_B1",   axi_WB_sample_cols)
axi_PG_A_sco  <- subset_to_sco(axi_PG_A_vcf_counts,  sco, "axi_A",    axi_PG_sample_cols)
axi_PG_B1_sco <- subset_to_sco(axi_PG_B1_vcf_counts, sco, "axi_B1",   axi_PG_sample_cols)

cat("Rows per sco df:\n")
sapply(list(axg_A1_sco, axg_B_sco,
            axp_A1_WB_sco, axp_B_WB_sco,
            #axp_A1_MK_sco, axp_B_MK_sco,
            axi_WB_A_sco, axi_WB_B1_sco,
            axi_PG_A_sco, axi_PG_B1_sco), nrow)
# 8592 7779 8495 8594 8495 8594 8598 8587 8598 8587


# 7. Filter to common orthogroups --------------------------------------------

common_ogs_vcf <- Reduce(intersect, list(
  axg_A1_sco$Orthogroup,    axg_B_sco$Orthogroup,
  axp_A1_WB_sco$Orthogroup, axp_B_WB_sco$Orthogroup,
  #axp_A1_MK_sco$Orthogroup, axp_B_MK_sco$Orthogroup,
  axi_WB_A_sco$Orthogroup,  axi_WB_B1_sco$Orthogroup,
  axi_PG_A_sco$Orthogroup,  axi_PG_B1_sco$Orthogroup
))
cat("Common SCO orthogroups AXG + AXP_WB + AXI:", length(common_ogs_vcf), "\n") #7526
#saveRDS(common_ogs_vcf, file.path(OUT_DESEQ2, "common_ogs_vcf.rds"))
common_ogs_vcf <- readRDS(file.path(OUT_DESEQ2, "common_ogs_vcf.rds"))
cat("Common OGs loaded:", length(common_ogs_vcf), "\n")


# Filter to common orthologs
filter_common <- function(df, ogs) {
  df %>% filter(Orthogroup %in% ogs) %>%
    arrange(match(Orthogroup, ogs))
}

axg_A1_sco    <- filter_common(axg_A1_sco,    common_ogs_vcf)
axg_B_sco     <- filter_common(axg_B_sco,     common_ogs_vcf)

axp_A1_WB_sco <- filter_common(axp_A1_WB_sco, common_ogs_vcf)
axp_B_WB_sco  <- filter_common(axp_B_WB_sco,  common_ogs_vcf)
#axp_A1_MK_sco <- filter_common(axp_A1_MK_sco, common_ogs_vcf)
#axp_B_MK_sco  <- filter_common(axp_B_MK_sco,  common_ogs_vcf)

axi_WB_A_sco  <- filter_common(axi_WB_A_sco,  common_ogs_vcf)
axi_WB_B1_sco <- filter_common(axi_WB_B1_sco, common_ogs_vcf)
axi_PG_A_sco  <- filter_common(axi_PG_A_sco,  common_ogs_vcf)
axi_PG_B1_sco <- filter_common(axi_PG_B1_sco, common_ogs_vcf)

# Verify orthogroup order matches across haplotypes
all(axg_A1_sco$Orthogroup    == axg_B_sco$Orthogroup)
all(axp_A1_WB_sco$Orthogroup == axp_B_WB_sco$Orthogroup)
#all(axp_A1_MK_sco$Orthogroup == axp_B_MK_sco$Orthogroup)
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
#xp_A1_MK_sco_mat <- make_count_matrix_sco(axp_A1_MK_sco)
#axp_B_MK_sco_mat  <- make_count_matrix_sco(axp_B_MK_sco)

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
#axp_MK_mats <- prepare_tissue_mats(axp_A1_MK_sco_mat, axp_B_MK_sco_mat,
 #                                  "A1", "B",  "AXP-MK-L", "AXP-MK-O")
axi_WB_mats <- prepare_tissue_mats(axi_WB_A_sco_mat,  axi_WB_B1_sco_mat,
                                   "A",  "B1", "AXI-WB-L", "AXI-WB-O")
axi_PG_mats <- prepare_tissue_mats(axi_PG_A_sco_mat,  axi_PG_B1_sco_mat,
                                   "A",  "B1", "AXI-PG-L", "AXI-PG-O")



# 9. Remove outlier samples -----------------------------------------------
# Flag anything with size factor < 0.4 or > 3.0 as suspect
##sample size_factor haplotype lineage tissue
##AXP-WB-L-1_B   AXP-WB-L-1_B   0.3352928         B  AXP_WB   legs
##AXI-WB-L-1_A   AXI-WB-L-1_A   0.3475755         A  AXI_WB   legs
##AXP-WB-L-4_A1 AXP-WB-L-4_A1   4.0455772        A1  AXP_WB   legs

SAMPLES_TO_REMOVE <- c("AXI-WB-L-1", "AXP-WB-L-1")

remove_samples <- function(mat, samples) {
  # Strip haplotype suffix from colnames before matching
  # e.g. "AXI-WB-L-1_A" -> "AXI-WB-L-1"
  keep <- !gsub("_(A1|B1|A|B)$", "", colnames(mat)) %in% samples
  cat("  Removed:", sum(!keep), "| Kept:", sum(keep), "\n")
  mat[, keep, drop = FALSE]
}

cat("AXI-WB legs:\n");  axi_WB_mats$legs <- remove_samples(axi_WB_mats$legs, SAMPLES_TO_REMOVE)
cat("AXP-WB legs:\n");  axp_WB_mats$legs <- remove_samples(axp_WB_mats$legs, SAMPLES_TO_REMOVE)

# Verify final sample counts
cat("\nFinal sample counts after outlier removal:\n")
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
#axp_MK_col_data_legs  <- make_col_data_tissue(axp_MK_mats$legs,  "A1", "B")
#axp_MK_col_data_ovary <- make_col_data_tissue(axp_MK_mats$ovary, "A1", "B")

axi_WB_col_data_legs  <- make_col_data_tissue(axi_WB_mats$legs,  "A",  "B1")
axi_WB_col_data_ovary <- make_col_data_tissue(axi_WB_mats$ovary, "A",  "B1")
axi_PG_col_data_legs  <- make_col_data_tissue(axi_PG_mats$legs,  "A",  "B1")
axi_PG_col_data_ovary <- make_col_data_tissue(axi_PG_mats$ovary, "A",  "B1")



# 11. DESeq2 (padj0.5, min10 counts) --------------------------------------------------------------


run_deseq2_default_padj <- function(counts_matrix, col_data, hap_ref, hap_test,
                                    design_formula, output_prefix = NULL,
                                    output_dir = "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF/commonOrtho_paj0.5_min10counts") {
  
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

# AXP-MK
#axp_MK_vcf_legs <- run_deseq2_default_padj(
 # counts_matrix  = axp_MK_mats$legs,
# col_data       = axp_MK_col_data_legs,
#  hap_ref        = "B", hap_test = "A1",
 # design_formula = "~ sample_id + haplotype",
#  output_prefix  = "axp_MK_vcf_legs")

#axp_MK_vcf_ovary <- run_deseq2_default_padj(
 # counts_matrix  = axp_MK_mats$ovary,
#  col_data       = axp_MK_col_data_ovary,
 # hap_ref        = "B", hap_test = "A1",
#  design_formula = "~ sample_id + haplotype",
 # output_prefix  = "axp_MK_vcf_ovary")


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

pdf("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF/commonOrtho_paj0.5_min10counts/dispersion_plots.pdf",
    width = 20, height = 8)
par(mfrow = c(2, 5))   # 2 rows × 5 cols = 10 slots

# Top row: legs
plotDispEsts(axg_vcf_legs$dds,    main = "AXG legs")
plotDispEsts(axp_WB_vcf_legs$dds, main = "AXP WB legs")
plotDispEsts(axp_MK_vcf_legs$dds, main = "AXP MK legs")
plotDispEsts(axi_WB_vcf_legs$dds, main = "AXI WB legs")
plotDispEsts(axi_PG_vcf_legs$dds, main = "AXI PG legs")

# Bottom row: ovary
plotDispEsts(axg_vcf_ovary$dds,    main = "AXG ovary")
plotDispEsts(axp_WB_vcf_ovary$dds, main = "AXP WB ovary")
plotDispEsts(axp_MK_vcf_ovary$dds, main = "AXP MK ovary")
plotDispEsts(axi_WB_vcf_ovary$dds, main = "AXI WB ovary")
plotDispEsts(axi_PG_vcf_ovary$dds, main = "AXI PG ovary")

par(mfrow = c(1, 1))
dev.off()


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
p_axp_MK_legs  <- plot_volcano_padj(axp_MK_vcf_legs,  "axp_MK_vcf_legs")
p_axp_MK_ovary <- plot_volcano_padj(axp_MK_vcf_ovary, "axp_MK_vcf_ovary")

p_axi_WB_legs  <- plot_volcano_padj(axi_WB_vcf_legs,  "axi_WB_vcf_legs")
p_axi_WB_ovary <- plot_volcano_padj(axi_WB_vcf_ovary, "axi_WB_vcf_ovary")
p_axi_PG_legs  <- plot_volcano_padj(axi_PG_vcf_legs,  "axi_PG_vcf_legs")
p_axi_PG_ovary <- plot_volcano_padj(axi_PG_vcf_ovary, "axi_PG_vcf_ovary")

library(patchwork)

(p_axg_legs   | p_axp_WB_legs  | p_axi_WB_legs  | p_axi_PG_legs)  /
  (p_axg_ovary  | p_axp_WB_ovary | p_axi_WB_ovary | p_axi_PG_ovary) /
  (p_axp_MK_legs | p_axp_MK_ovary | plot_spacer()  | plot_spacer()) +
  plot_annotation(
    title    = "Eagle-VCF DESeq2 — A vs B haplotype",
    subtitle = "Legs (top) | Ovary (middle) | AXP-MK (bottom)",
    theme    = theme(plot.title    = element_text(size = 13, face = "bold"),
                     plot.subtitle = element_text(size = 10))
  )

ggsave("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF/commonOrtho_paj0.5_min10counts/volcano_2x4.pdf",
       width = 20, height = 18)

# 13. Upset plot for shared HEB genes (all 5 pops) -------------------------------------

# Define datasets
datasets_legs <- list(
  axg_legs    = axg_vcf_legs$res_df,
  axp_WB_legs = axp_WB_vcf_legs$res_df,
  axp_MK_legs = axp_MK_vcf_legs$res_df,
  axi_WB_legs = axi_WB_vcf_legs$res_df,
  axi_PG_legs = axi_PG_vcf_legs$res_df
)

datasets_ovary <- list(
  axg_ovary    = axg_vcf_ovary$res_df,
  axp_WB_ovary = axp_WB_vcf_ovary$res_df,
  axp_MK_ovary = axp_MK_vcf_ovary$res_df,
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

# Plot
set_order <- c(
  "axi_PG_ovary", "axi_WB_ovary", "axp_WB_ovary", "axp_MK_ovary", "axg_ovary",
  "axi_PG_legs",  "axi_WB_legs",  "axp_WB_legs", "axp_MK_legs", "axg_legs"
)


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

pdf("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF/commonOrtho_paj0.5_min10counts/upset_HEB_all5pops.pdf", 
    width = 14, height = 8)
plot_upset(A_mat, sets_label = "A-dominant orthologs")
plot_upset(B_mat, sets_label = "B-dominant orthologs")
dev.off()




# 13b. Upset plot excluding AXP_MK ----------------------------------------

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

# Plot
set_order <- c(
  "axi_PG_ovary", "axi_WB_ovary", "axp_WB_ovary", "axg_ovary",
  "axi_PG_legs",  "axi_WB_legs",  "axp_WB_legs", "axg_legs"
)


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

pdf("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF/commonOrtho_paj0.5_min10counts/upset_HEB_without_AXP-MK.pdf", 
    width = 14, height = 8)
plot_upset(A_mat, sets_label = "A-dominant orthologs")
plot_upset(B_mat, sets_label = "B-dominant orthologs")
dev.off()



# 14. PCA of HEB signal (all 5 pops) ---------------------------------------------------

# Apply variance stabilising transformation (VST) to the normalised counts
## blind = FALSE uses the dispersion estimates already calculated during DESeq2 rather than recalculating
## computes B_VST - A_VST for each replicate
## add lineage prefix to colnames 

get_vst_log2fc_matrix <- function(dds_obj, hap_ref, hap_test, lineage_label) {
  vst     <- varianceStabilizingTransformation(dds_obj, blind = FALSE)
  vst_mat <- assay(vst)
  
  all_samples <- colnames(vst_mat)
  rep_ids     <- unique(gsub("_(A1|B1|A|B)$", "", all_samples))
  
  # Use lapply instead of sapply to always get a list
  lfc_list <- lapply(rep_ids, function(rep_id) {
    col_ref  <- grep(paste0(rep_id, "_", hap_ref,  "$"), all_samples, value = TRUE)
    col_test <- grep(paste0(rep_id, "_", hap_test, "$"), all_samples, value = TRUE)
    if (length(col_ref) == 0 || length(col_test) == 0) return(NULL)
    vst_mat[, col_test] - vst_mat[, col_ref]
  })
  names(lfc_list) <- rep_ids
  
  # Remove NULLs and bind into matrix
  lfc_list <- Filter(Negate(is.null), lfc_list)
  lfc_mat  <- do.call(cbind, lfc_list)
  
  colnames(lfc_mat) <- paste0(lineage_label, ".", names(lfc_list))
  lfc_mat
}

# Build VST log2FC matrices
lfc_axg_legs <- get_vst_log2fc_matrix(axg_vcf_legs$dds,    "A1", "B",  "AXG")
lfc_axp_WB_legs <- get_vst_log2fc_matrix(axp_WB_vcf_legs$dds, "A1", "B",  "AXP_WB")
lfc_axp_MK_legs <- get_vst_log2fc_matrix(axp_MK_vcf_legs$dds, "A1", "B",  "AXP_MK")
lfc_axi_WB_legs <- get_vst_log2fc_matrix(axi_WB_vcf_legs$dds, "A",  "B1", "AXI_WB")
lfc_axi_PG_legs <- get_vst_log2fc_matrix(axi_PG_vcf_legs$dds, "A",  "B1", "AXI_PG")

lfc_axg_ovary <- get_vst_log2fc_matrix(axg_vcf_ovary$dds,    "A1", "B",  "AXG")
lfc_axp_WB_ovary <- get_vst_log2fc_matrix(axp_WB_vcf_ovary$dds, "A1", "B",  "AXP_WB")
lfc_axp_MK_ovary <- get_vst_log2fc_matrix(axp_MK_vcf_ovary$dds, "A1", "B",  "AXP_MK")
lfc_axi_WB_ovary <- get_vst_log2fc_matrix(axi_WB_vcf_ovary$dds, "A",  "B1", "AXI_WB")
lfc_axi_PG_ovary <- get_vst_log2fc_matrix(axi_PG_vcf_ovary$dds, "A",  "B1", "AXI_PG")



# Find common OGS present in the lineages
## combines all lineage matrices side by side 
## then transposes so rows = replicates and columns = OGs

merge_lfc_matrices <- function(mat_list) {
  common_ogs <- Reduce(intersect, lapply(mat_list, rownames))
  cat("Common OGs for PCA:", length(common_ogs), "\n")
  merged <- do.call(cbind, lapply(mat_list, function(m) m[common_ogs, ]))
  t(merged)
}

lfc_legs_mat  <- merge_lfc_matrices(list(lfc_axg_legs, lfc_axp_WB_legs, lfc_axp_MK_legs,
                                         lfc_axi_WB_legs, lfc_axi_PG_legs)) #4469
lfc_ovary_mat <- merge_lfc_matrices(list(lfc_axg_ovary, lfc_axp_WB_ovary, lfc_axp_MK_ovary,
                                         lfc_axi_WB_ovary, lfc_axi_PG_ovary)) #4558

# Filter low-variance OGs
## Remove OGs where the VST log2FC is nearly identical across all replicates (variance < 0.01)
lfc_legs_mat  <- lfc_legs_mat[,  apply(lfc_legs_mat,  2, var) > 0.01]
lfc_ovary_mat <- lfc_ovary_mat[, apply(lfc_ovary_mat, 2, var) > 0.01]

cat("Legs PCA matrix: ",  nrow(lfc_legs_mat),  "replicates ×", ncol(lfc_legs_mat),  "OGs\n") #4445 OGs
cat("Ovary PCA matrix:", nrow(lfc_ovary_mat), "replicates ×", ncol(lfc_ovary_mat), "OGs\n") #3010 OGs


# Run PCA on log2FC matrix with FactoMineR
## scale.unit = TRUE standardises each OG to unit variance before PCA
## ncp = 5 retains the first 5 principal components
pca_legs  <- PCA(lfc_legs_mat,  scale.unit = TRUE, ncp = 5, graph = FALSE)
pca_ovary <- PCA(lfc_ovary_mat, scale.unit = TRUE, ncp = 5, graph = FALSE)


# Metadata helper
make_meta <- function(mat) {
  data.frame(
    sample  = rownames(mat),
    lineage = case_when(
      str_detect(rownames(mat), "AXP_WB") ~ "AXP_WB",
      str_detect(rownames(mat), "AXP_MK") ~ "AXP_MK",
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

pdf(file.path(OUT_PCA, "PCA_HEB_VST_legs_withAXP-MK.pdf"),  width = 9, height = 7); print(p_pca_legs);  dev.off()
pdf(file.path(OUT_PCA, "PCA_HEB_VST_ovary_withAXP-MK.pdf"), width = 9, height = 7); print(p_pca_ovary); dev.off()


# 14b. PCA of HEB signal excluding AXP_MK ---------------------------------------------------

# Apply variance stabilising transformation (VST) to the normalised counts
## blind = FALSE uses the dispersion estimates already calculated during DESeq2 rather than recalculating
## computes B_VST - A_VST for each replicate
## add lineage prefix to colnames 

get_vst_log2fc_matrix <- function(dds_obj, hap_ref, hap_test, lineage_label) {
  vst     <- varianceStabilizingTransformation(dds_obj, blind = FALSE)
  vst_mat <- assay(vst)
  
  all_samples <- colnames(vst_mat)
  rep_ids     <- unique(gsub("_(A1|B1|A|B)$", "", all_samples))
  
  # Use lapply instead of sapply to always get a list
  lfc_list <- lapply(rep_ids, function(rep_id) {
    col_ref  <- grep(paste0(rep_id, "_", hap_ref,  "$"), all_samples, value = TRUE)
    col_test <- grep(paste0(rep_id, "_", hap_test, "$"), all_samples, value = TRUE)
    if (length(col_ref) == 0 || length(col_test) == 0) return(NULL)
    vst_mat[, col_test] - vst_mat[, col_ref]
  })
  names(lfc_list) <- rep_ids
  
  # Remove NULLs and bind into matrix
  lfc_list <- Filter(Negate(is.null), lfc_list)
  lfc_mat  <- do.call(cbind, lfc_list)
  
  colnames(lfc_mat) <- paste0(lineage_label, ".", names(lfc_list))
  lfc_mat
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



# Find common OGS present in the lineages
## combines all lineage matrices side by side 
## then transposes so rows = replicates and columns = OGs

merge_lfc_matrices <- function(mat_list) {
  common_ogs <- Reduce(intersect, lapply(mat_list, rownames))
  cat("Common OGs for PCA:", length(common_ogs), "\n")
  merged <- do.call(cbind, lapply(mat_list, function(m) m[common_ogs, ]))
  t(merged)
}

lfc_legs_mat  <- merge_lfc_matrices(list(lfc_axg_legs, lfc_axp_WB_legs, 
                                         lfc_axi_WB_legs, lfc_axi_PG_legs)) #4542
lfc_ovary_mat <- merge_lfc_matrices(list(lfc_axg_ovary, lfc_axp_WB_ovary, 
                                         lfc_axi_WB_ovary, lfc_axi_PG_ovary)) #4624

# Filter low-variance OGs
## Remove OGs where the VST log2FC is nearly identical across all replicates (variance < 0.01)
lfc_legs_mat  <- lfc_legs_mat[,  apply(lfc_legs_mat,  2, var) > 0.01]
lfc_ovary_mat <- lfc_ovary_mat[, apply(lfc_ovary_mat, 2, var) > 0.01]

cat("Legs PCA matrix: ",  nrow(lfc_legs_mat),  "replicates ×", ncol(lfc_legs_mat),  "OGs\n") #4423 OGs
cat("Ovary PCA matrix:", nrow(lfc_ovary_mat), "replicates ×", ncol(lfc_ovary_mat), "OGs\n") #3010 OGs


# Run PCA on log2FC matrix with FactoMineR
## scale.unit = TRUE standardises each OG to unit variance before PCA
## ncp = 5 retains the first 5 principal components
pca_legs  <- PCA(lfc_legs_mat,  scale.unit = TRUE, ncp = 5, graph = FALSE)
pca_ovary <- PCA(lfc_ovary_mat, scale.unit = TRUE, ncp = 5, graph = FALSE)


# Metadata helper
make_meta <- function(mat) {
  data.frame(
    sample  = rownames(mat),
    lineage = case_when(
      str_detect(rownames(mat), "AXP_WB") ~ "AXP_WB",
      #str_detect(rownames(mat), "AXP_MK") ~ "AXP_MK",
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
cat("Common OGs between legs and ovary:", length(common_ogs), "\n") #2616

# Combine into one matrix
lfc_combined_mat <- rbind(
  lfc_legs_mat[,  common_ogs],
  lfc_ovary_mat[, common_ogs]
)

# Filter low variance
lfc_combined_mat <- lfc_combined_mat[, apply(lfc_combined_mat, 2, var) > 0.01]
cat("Combined matrix:", nrow(lfc_combined_mat), "replicates ×",
    ncol(lfc_combined_mat), "OGs\n")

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
OUT_DIR_VCF <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF/commonOrtho_paj0.5_min10counts"

axg_vcf_legs   <- readRDS(file.path(OUT_DIR_VCF, "axg_vcf_legs_full.rds"))
axg_vcf_ovary  <- readRDS(file.path(OUT_DIR_VCF, "axg_vcf_ovary_full.rds"))

axp_WB_vcf_legs   <- readRDS(file.path(OUT_DIR_VCF, "axp_WB_vcf_legs_full.rds"))
axp_WB_vcf_ovary  <- readRDS(file.path(OUT_DIR_VCF, "axp_WB_vcf_ovary_full.rds"))

axi_WB_vcf_legs   <- readRDS(file.path(OUT_DIR_VCF, "axi_WB_vcf_legs_full.rds"))
axi_WB_vcf_ovary  <- readRDS(file.path(OUT_DIR_VCF, "axi_WB_vcf_ovary_full.rds"))

axi_PG_vcf_legs   <- readRDS(file.path(OUT_DIR_VCF, "axi_PG_vcf_legs_full.rds"))
axi_PG_vcf_ovary  <- readRDS(file.path(OUT_DIR_VCF, "axi_PG_vcf_ovary_full.rds"))

# Load common OGs
common_ogs_vcf <- readRDS(file.path(OUT_DESEQ2, "common_ogs_vcf.rds"))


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

## extracting significant genes for chr01, chr02, chr03 for AXP_WB
  chrs_of_interest <- c("chr01", "chr02", "chr03")
  
  filter_chrs <- function(genes, chrs = chrs_of_interest) {
    genes[grepl(paste0("^(", paste(chrs, collapse="|"), ")"), genes)]
  }
  
  axp_WB_legs_A_genes_chr123  <- filter_chrs(axp_WB_legs_A_genes)
  axp_WB_legs_B_genes_chr123  <- filter_chrs(axp_WB_legs_B_genes)
  axp_WB_ovary_A_genes_chr123 <- filter_chrs(axp_WB_ovary_A_genes)
  axp_WB_ovary_B_genes_chr123 <- filter_chrs(axp_WB_ovary_B_genes)
  
  ## union of these 4 groups
  axp_WB_dom_genes_chr123_union <- unique(c(
    axp_WB_legs_A_genes_chr123,
    axp_WB_legs_B_genes_chr123,
    axp_WB_ovary_A_genes_chr123,
    axp_WB_ovary_B_genes_chr123
  ))
  
  length(axp_WB_dom_genes_chr123_union)
  writeLines(axp_WB_dom_genes_chr123_union, "deseq2_eagleVCF/axp_WB_dom_genes_chr123_union.txt")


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

# sanity check: should be 7526 genes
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



# discontinued.... topGO enrichment analysis -------------------------------------------

## Build gene2GO mapping from eggNOG
# topGO needs a named list, where each gene is associated with vector of GO terms

build_gene2go <- function(emapper_file) {
  eggnog <- read_tsv(emapper_file, comment = "##", col_types = cols())
  colnames(eggnog)[1] <- "query"   # rename first column directly
  
  eggnog <- eggnog %>%
    dplyr::select(query, GOs) %>%
    filter(GOs != "-", !is.na(GOs)) %>% # remove any NAs in GO cols
    mutate(gene = gsub("\\.t\\d+$", "", query)) %>% # remove transcript ids, rename it as gene
    separate_rows(GOs, sep = ",") %>%
    dplyr::select(gene, GO = GOs) %>%
    distinct() %>% # remove duplicate rows
    drop_na()
  
  gene2go <- split(eggnog$GO, eggnog$gene)
  gene2go
}

EGGNOG_DIR <- "/nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/eggnog_whole_genomes"

gene2go_axg <- build_gene2go(file.path(EGGNOG_DIR, "axg_annevo_gemoma_combined.emapper.annotations"))
gene2go_axp <- build_gene2go(file.path(EGGNOG_DIR, "axp_annevo_gemoma_combined.emapper.annotations"))
gene2go_axi <- build_gene2go(file.path(EGGNOG_DIR, "axi_annevo_gemoma_combined.emapper.annotations"))


## TopGO analysis function 
run_topgo_analysis <- function(genes_of_interest, background_genes, gene2go,
                               label, out_dir, ontology = "BP", node_size = 10) {
  
  sub_dir <- file.path(out_dir, label)
  dir.create(sub_dir, showWarnings = FALSE, recursive = TRUE)
  
  # Create a gene list for topGO where 1 = genes_of_interest, 0 = background
  # (E.g.: 0 1 0 0 1 ...)
  gene_list <- factor(as.integer(background_genes %in% genes_of_interest))
  names(gene_list) <- background_genes
  
  cat(label, "\n")
  cat("genes_of_interest:", sum(gene_list == 1), "| background:", length(gene_list), "\n")
  
  # Build topGOdata object
  go_data <- new("topGOdata",
                 ontology      = ontology, #BP, MF or CC
                 allGenes      = gene_list, #vector of genes_of_interest and background as 0s and 1s 
                 gene2GO       = gene2go, #gene to GO mappings
                 nodeSize      = node_size, #remove GO terms with less than node_size genes
                 annotationFun = annFUN.gene2GO #tells top2GO to use custom gene2GO list
  )
  
  cat("No of feasible genes with GO annotations:", go_data@feasible %>% sum, "\n")
  cat("No of GO terms to test for enrichment:", length(go_data@graph@nodes), "\n")
  
  # Run test statistics using different algorithms
  result_elim    <- runTest(go_data, algorithm = "elim",    statistic = "ks")
  result_classic <- runTest(go_data, algorithm = "classic",  statistic = "ks")
  result_fisher  <- runTest(go_data, algorithm = "elim",    statistic = "fisher")
  
  # Count the no of tested GO terms
  n_terms <- length(score(result_elim))
  
  # Generate a summary table 
  res_table <- GenTable(
    go_data,
    elim_KS     = result_elim,
    classic_KS  = result_classic,
    elim_fisher = result_fisher,
    orderBy     = "elim_KS", #sort terms by elim KS p-value.
    topNodes    = n_terms
  )
  
  # Filter significant (elim KS p < 0.05)
  res_sig <- res_table %>%
    filter(as.numeric(elim_KS) < 0.05)
  
  cat("Significant GO terms (elim KS p<0.05):", nrow(res_sig), "\n\n")
  
  # Save
  write.csv(res_table, file.path(sub_dir, "topGO_all_terms.csv"), row.names = FALSE)
  write.csv(res_sig,   file.path(sub_dir, "topGO_significant.csv"), row.names = FALSE)
  
  # Return outputs as list
  list(
    go_data        = go_data,
    result_elim    = result_elim,
    result_classic = result_classic,
    result_fisher  = result_fisher,
    res_table      = res_table,
    res_sig        = res_sig,
    label          = label,
    sub_dir        = sub_dir
  )
}

# Plot top 20 GO signficant terms
plot_topgo <- function(topgo_result, top_n = 20) {
  
  res_sig  <- topgo_result$res_sig
  label    <- topgo_result$label
  sub_dir  <- topgo_result$sub_dir
  
  if (nrow(res_sig) == 0) {
    cat("No significant terms to plot for:", label, "\n")
    return(invisible(NULL))
  }
  
  p <- res_sig %>%
    head(top_n) %>%
    mutate(
      Term  = factor(Term, levels = rev(Term)), #place significant terms at top of plot
      pval  = as.numeric(elim_KS),
      Significant = as.numeric(Significant)
    ) %>%
    ggplot(aes(x = Significant, y = Term, fill = pval)) +
    geom_col() +
    scale_fill_gradient(low = "steelblue", high = "lightblue",
                        name = "p-value\n(elim KS)") +
    labs(
      title = paste("TopGO BP -", gsub("_", " ", label)),
      x     = "Number of significant genes",
      y     = NULL
    ) +
    theme_bw(base_size = 11)
  
  ggsave(file.path(sub_dir, "topGO_barplot.pdf"), p, width = 10, height = 6)
  
  p
}

## Per-lineage and tissue ----

runs_individual <- list(
  # AXG
  list(fg = axg_legs_A_genes,     bg = background_genes_axg_A1, g2g = gene2go_axg, label = "axg_legs_A_dominant"),
  list(fg = axg_legs_B_genes,     bg = background_genes_axg_B,  g2g = gene2go_axg, label = "axg_legs_B_dominant"),
  list(fg = axg_ovary_A_genes,    bg = background_genes_axg_A1, g2g = gene2go_axg, label = "axg_ovary_A_dominant"),
  list(fg = axg_ovary_B_genes,    bg = background_genes_axg_B,  g2g = gene2go_axg, label = "axg_ovary_B_dominant"),
  # AXP
  list(fg = axp_legs_A_genes,     bg = background_genes_axp_A1, g2g = gene2go_axp, label = "axp_legs_A_dominant"),
  list(fg = axp_legs_B_genes,     bg = background_genes_axp_B,  g2g = gene2go_axp, label = "axp_legs_B_dominant"),
  list(fg = axp_ovary_A_genes,    bg = background_genes_axp_A1, g2g = gene2go_axp, label = "axp_ovary_A_dominant"),
  list(fg = axp_ovary_B_genes,    bg = background_genes_axp_B,  g2g = gene2go_axp, label = "axp_ovary_B_dominant"),
  # AXI WB
  list(fg = axi_WB_legs_A_genes,  bg = background_genes_axi_A,  g2g = gene2go_axi, label = "axi_WB_legs_A_dominant"),
  list(fg = axi_WB_legs_B_genes,  bg = background_genes_axi_B1, g2g = gene2go_axi, label = "axi_WB_legs_B_dominant"),
  list(fg = axi_WB_ovary_A_genes, bg = background_genes_axi_A,  g2g = gene2go_axi, label = "axi_WB_ovary_A_dominant"),
  list(fg = axi_WB_ovary_B_genes, bg = background_genes_axi_B1, g2g = gene2go_axi, label = "axi_WB_ovary_B_dominant"),
  # AXI PG
  list(fg = axi_PG_legs_A_genes,  bg = background_genes_axi_A,  g2g = gene2go_axi, label = "axi_PG_legs_A_dominant"),
  list(fg = axi_PG_legs_B_genes,  bg = background_genes_axi_B1, g2g = gene2go_axi, label = "axi_PG_legs_B_dominant"),
  list(fg = axi_PG_ovary_A_genes, bg = background_genes_axi_A,  g2g = gene2go_axi, label = "axi_PG_ovary_A_dominant"),
  list(fg = axi_PG_ovary_B_genes, bg = background_genes_axi_B1, g2g = gene2go_axi, label = "axi_PG_ovary_B_dominant")
)

## Pooled across lineage (by tissue x hap) -------

# AXG and AXP gene IDs collide (chr01_A1-g###) — prefix lineage to disambiguate

prefix_genes   <- function(genes, prefix) paste0(prefix, "|", genes)
prefix_gene2go <- function(g2g, prefix) {
  names(g2g) <- paste0(prefix, "|", names(g2g))
  g2g
}

# Pooled gene2go covering all lineages
gene2go_pooled <- c(
  prefix_gene2go(gene2go_axg, "axg"),
  prefix_gene2go(gene2go_axp, "axp"),
  prefix_gene2go(gene2go_axi, "axi")
)

runs_pooled <- list(
  list(fg = all_A_legs,  bg = background_A_pooled, g2g = gene2go_pooled, label = "pooled_legs_A_dominant"),
  list(fg = all_B_legs,  bg = background_B_pooled, g2g = gene2go_pooled, label = "pooled_legs_B_dominant"),
  list(fg = all_A_ovary, bg = background_A_pooled, g2g = gene2go_pooled, label = "pooled_ovary_A_dominant"),
  list(fg = all_B_ovary, bg = background_B_pooled, g2g = gene2go_pooled, label = "pooled_ovary_B_dominant")
)


## Run BP ----

OUT_TOPGO <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF/commonOrtho_paj0.5_min10counts/topGO/topGO_node10"

all_runs <- c(runs_individual, runs_pooled)

topgo_results_BP <- lapply(all_runs, function(r) {
  result <- run_topgo_analysis(
    genes_of_interest = r$fg,
    background_genes  = r$bg,
    gene2go           = r$g2g,
    label             = paste0(r$label, "_BP"),
    out_dir           = OUT_TOPGO,
    ontology          = "BP"
  )
  plot_topgo(result)
  result
})

names(topgo_results_BP) <- sapply(all_runs, function(r) paste0(r$label, "_BP"))



# 16a. GO - per population/dominance/tissue -------------------------------------------------------------------------
# see: https://github.com/dadrasarmin/enrichment_analysis_for_non_model_organism

# Load GO ontology database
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

EGGNOG_DIR <- "/nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/eggnog_whole_genomes"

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

OUT_GO <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF/commonOrtho_paj0.5_min10counts/GO_analysis/clusterProfiler"
dir.create(OUT_GO, showWarnings = FALSE, recursive = TRUE)

run_ora <- function(genes, background, term2gene, term2name, label) {
    cat("Running ORA:", label, "- n genes:", length(genes), "\n")
  
  # Only run ORA if at least 5 genes in the set
  if (length(genes) < 5) {
    cat("Skipping - too few genes\n")
    return(NULL)
  }
  
  # tests whether GO terms are overrepresented in each gene set compared to what you'd expect by chance given the background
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
  axp_legs_A  = run_ora(axp_legs_A_genes,  background_genes_axp_A1, go_axp$term2gene, go_axp$term2name, "axp_WB_legs_A_dominant"),
  axp_legs_B  = run_ora(axp_legs_B_genes,  background_genes_axp_B,  go_axp$term2gene, go_axp$term2name, "axp_WB_legs_B_dominant"),
  axp_ovary_A = run_ora(axp_ovary_A_genes, background_genes_axp_A1, go_axp$term2gene, go_axp$term2name, "axp_WB_ovary_A_dominant"),
  axp_ovary_B = run_ora(axp_ovary_B_genes, background_genes_axp_B,  go_axp$term2gene, go_axp$term2name, "axp_WB_ovary_B_dominant"),
  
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
OUT_KEGG <- file.path(OUT_GO, "../KEGG_ORA")
dir.create(OUT_KEGG, showWarnings = FALSE, recursive = TRUE)

kegg_results <- list(
  axg_legs_A    = run_kegg_ora(axg_legs_A_genes,    background_genes_axg_A1, kegg_axg, "axg_legs_A_dominant",    OUT_KEGG),
  axg_legs_B    = run_kegg_ora(axg_legs_B_genes,    background_genes_axg_B,  kegg_axg, "axg_legs_B_dominant",    OUT_KEGG),
  axg_ovary_A   = run_kegg_ora(axg_ovary_A_genes,   background_genes_axg_A1, kegg_axg, "axg_ovary_A_dominant",   OUT_KEGG),
  axg_ovary_B   = run_kegg_ora(axg_ovary_B_genes,   background_genes_axg_B,  kegg_axg, "axg_ovary_B_dominant",   OUT_KEGG),
  axp_legs_A    = run_kegg_ora(axp_legs_A_genes,    background_genes_axp_A1, kegg_axp, "axp_legs_A_dominant",    OUT_KEGG),
  axp_legs_B    = run_kegg_ora(axp_legs_B_genes,    background_genes_axp_B,  kegg_axp, "axp_legs_B_dominant",    OUT_KEGG),
  axp_ovary_A   = run_kegg_ora(axp_ovary_A_genes,   background_genes_axp_A1, kegg_axp, "axp_ovary_A_dominant",   OUT_KEGG),
  axp_ovary_B   = run_kegg_ora(axp_ovary_B_genes,   background_genes_axp_B,  kegg_axp, "axp_ovary_B_dominant",   OUT_KEGG),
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
  "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF/commonOrtho_paj0.5_min10counts/GO_analysis",
  "clusterProfiler_pooled")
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
                           top_n = 30, width = 12, height = 10) {
  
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
    cat("  No significant terms after BH correction\n")
  }
  
  enrich  # return full unfiltered object for downstream use
}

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
saveRDS(go_pooled_results, file.path(OUT_GO_POOLED, "GO_results_pooled.rds"))
go_pooled_results <- readRDS(file.path(OUT_GO_POOLED, "GO_results_pooled.rds"))

go_pooled_results$legs_A@result %>% head


### Extract OG IDs for oocyte-related GO terms: -------

EGGNOG_DIR <- "/nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/eggnog_whole_genomes"
OUT_OOCYTE <- file.path(OUT_GO_POOLED, "oocyte_genes")
dir.create(OUT_OOCYTE, showWarnings = FALSE, recursive = TRUE)

# 1. Load GO ORA results for ovary A-dominant
ovary_A_go <- read_csv(file.path(OUT_GO_POOLED, "pooled_ovary_A_dominant_GO_ORA_minGSS10_maxGSS200.csv"))

# 2. Filter to significant oocyte-related GO terms (p.adjust <= 0.05)
oocyte_go <- ovary_A_go %>%
  filter(grepl("oocyte", Description, ignore.case = TRUE))


# 3. Parse gene IDs from geneID column
# format is: prefix|gene_id/prefix|gene_id/...
oocyte_genes <- oocyte_go %>%
  dplyr::select(ID, Description, geneID, Count, p.adjust) %>%
  separate_rows(geneID, sep = "/") %>%
  mutate(
    prefix  = str_extract(geneID, "^[^|]+"),    # axg, axp, axi
    gene_id = str_extract(geneID, "(?<=\\|).+") # chr01_A1-g2115 etc
  ) %>%
  distinct()

head(oocyte_genes)

cat("\nTotal oocyte gene-GO pairs:", nrow(oocyte_genes), "\n") #153

# 4. Pivot sco to long format — ALL haplotypes
# gene IDs in GO output come from A haplotype annotations only
# but we want the OG ID which is shared across haplotypes
# so we match on A haplotype gene IDs only to get the OG
# then report the OG which covers all haplotypes

sco_long <- sco %>%
  pivot_longer(-Orthogroup, names_to = "haplotype", values_to = "gene_id") %>%
  filter(!is.na(gene_id), gene_id != "") 
cat("\nsco_long rows:", nrow(sco_long), "\n")

# 5. Match oocyte gene IDs to OG IDs via sco
# gene IDs are A haplotype: axg_A1, axp_A1, axi_A columns in sco
# filter sco_long to A haplotype columns only to avoid duplicate OG matches
# (B haplotype genes have different IDs so won't match anyway,
#  but A2/A3 haplotypes could share IDs with A1 causing duplicates)
a_hap_cols <- c("axg_A1", "axp_A1", "axi_A")

sco_long_A <- sco_long %>%
  filter(haplotype %in% a_hap_cols)

cat("sco_long_A rows:", nrow(sco_long_A), "\n")

# join oocyte gene IDs to sco A haplotype to get OG IDs
oocyte_og <- oocyte_genes %>%
  left_join(sco_long_A %>% dplyr::select(Orthogroup, gene_id),
            by = "gene_id") %>%
  distinct()

# check mapping
cat("\nMapped to OG:", sum(!is.na(oocyte_og$Orthogroup)), "\n") #190
cat("Unmapped:", sum(is.na(oocyte_og$Orthogroup)), "\n")


# 6. Get unique OG IDs
oocyte_og_ids <- oocyte_og %>%
  filter(!is.na(Orthogroup)) %>%
  pull(Orthogroup) %>%
  unique()

cat("\nUnique OG IDs:", length(oocyte_og_ids), "\n") #29
print(oocyte_og_ids)

# 7. Link to eggNOG annotations
read_eggnog <- function(emapper_file, prefix) {
  read_tsv(emapper_file, comment = "##", col_types = cols()) %>%
    rename(query = `#query`) %>%
    mutate(
      gene_id = gsub("\\.t\\d+$", "", query),
      prefix  = prefix
    )
}

eggnog_axg <- read_eggnog(file.path(EGGNOG_DIR, "axg_annevo_gemoma_combined.emapper.annotations"), "axg")
eggnog_axp <- read_eggnog(file.path(EGGNOG_DIR, "axp_annevo_gemoma_combined.emapper.annotations"), "axp")
eggnog_axi <- read_eggnog(file.path(EGGNOG_DIR, "axi_annevo_gemoma_combined.emapper.annotations"), "axi")

eggnog_all <- bind_rows(eggnog_axg, eggnog_axp, eggnog_axi)

# 8. Join oocyte genes to eggNOG
oocyte_annotated <- oocyte_og %>%
  filter(!is.na(Orthogroup)) %>%
  left_join(
    eggnog_all %>%
      dplyr::select(gene_id, prefix, Preferred_name,
                    eggnog_desc  = Description,
                    COG_category, GOs, KEGG_ko, KEGG_Pathway),
    by = c("gene_id", "prefix")
  ) %>%
  dplyr::select(
    GO_term      = ID,
    GO_desc      = Description,
    p.adjust,
    Orthogroup,
    gene_id,
    lineage      = prefix,
    Preferred_name,
    eggnog_desc,
    COG_category,
    KEGG_ko,
    KEGG_Pathway
  ) %>%
  distinct()

cat("\nOocyte genes with eggNOG annotations:", nrow(oocyte_annotated), "\n")
head(oocyte_annotated)

# 9. Summary table — one row per OG
oocyte_summary <- oocyte_og %>%
  filter(!is.na(Orthogroup)) %>%
  group_by(Orthogroup) %>%
  summarise(
    GO_terms  = paste(unique(ID),          collapse = ";"),
    GO_descs  = paste(unique(Description), collapse = ";"),
    gene_ids  = paste(unique(gene_id),     collapse = ";"),
    lineages  = paste(unique(prefix),      collapse = ";"),
    min_padj  = min(p.adjust),
    .groups   = "drop"
  ) %>%
  left_join(
    eggnog_all %>%
      dplyr::select(gene_id, Preferred_name, eggnog_desc = Description,
                    COG_category, KEGG_ko, KEGG_Pathway) %>%
      distinct(),
    by = c("gene_ids" = "gene_id")
  ) %>%
  arrange(min_padj)

cat("\nOG summary rows:", nrow(oocyte_summary), "\n")
print(oocyte_summary %>% dplyr::select(Orthogroup, GO_descs, Preferred_name, lineages))

# 10. Save
#write_csv(oocyte_og, file.path(OUT_OOCYTE, "oocyte_GO_to_OG_mapping.csv"))
#write_csv(oocyte_annotated, file.path(OUT_OOCYTE, "oocyte_genes_annotated.csv"))
#write_csv(oocyte_summary, file.path(OUT_OOCYTE, "oocyte_OG_summary.csv"))


# 16c. GO per lineage - pooled tissue/dominance ---------------------------

OUT_GO_LINEAGE <- file.path(
  "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF/commonOrtho_paj0.5_min10counts/GO_analysis",
  "clusterProfiler_per_lineage"
)
dir.create(OUT_GO_LINEAGE, showWarnings = FALSE, recursive = TRUE)


get_heb_genes_AB <- function(deseq_obj, prefix, sco_col_A, sco_col_B) {
  res <- deseq_obj$res_df %>% standardise_dominance()
  
  # A-dominant genes — map via A haplotype column
  ogs_A <- res %>% filter(dominance == "A_dominant") %>% pull(Orthogroup)
  gene_ids_A <- sco[[sco_col_A]][match(ogs_A, sco$Orthogroup)] %>%
    gsub("\\.t\\d+$", "", .) %>% na.omit()
  
  # B-dominant genes — map via B haplotype column
  ogs_B <- res %>% filter(dominance == "B_dominant") %>% pull(Orthogroup)
  gene_ids_B <- sco[[sco_col_B]][match(ogs_B, sco$Orthogroup)] %>%
    gsub("\\.t\\d+$", "", .) %>% na.omit()
  
  cat(prefix, "- A-dominant genes:", length(gene_ids_A),
      "| B-dominant genes:", length(gene_ids_B), "\n")
  
  unique(c(paste0(prefix, "|", gene_ids_A),
           paste0(prefix, "|", gene_ids_B)))
}

get_background_genes_AB <- function(deseq_obj, prefix, sco_col_A, sco_col_B) {
  ogs <- deseq_obj$res_df %>%
    filter(!is.na(log2FoldChange)) %>%
    pull(Orthogroup)
  
  # background includes both A and B haplotype gene IDs
  gene_ids_A <- sco[[sco_col_A]][match(ogs, sco$Orthogroup)] %>%
    gsub("\\.t\\d+$", "", .) %>% na.omit()
  gene_ids_B <- sco[[sco_col_B]][match(ogs, sco$Orthogroup)] %>%
    gsub("\\.t\\d+$", "", .) %>% na.omit()
  
  unique(c(paste0(prefix, "|", gene_ids_A),
           paste0(prefix, "|", gene_ids_B)))
}

# Rebuild lineage sets with both A and B haplotype gene IDs
lineage_sets <- list(
  AXG = list(
    foreground = unique(c(
      get_heb_genes_AB(axg_vcf_legs,  "axg", "axg_A1", "axg_A3_B"),
      get_heb_genes_AB(axg_vcf_ovary, "axg", "axg_A1", "axg_A3_B")
    )),
    background = unique(c(
      get_background_genes_AB(axg_vcf_legs,  "axg", "axg_A1", "axg_A3_B"),
      get_background_genes_AB(axg_vcf_ovary, "axg", "axg_A1", "axg_A3_B")
    )),
    term2gene = go_axg_px$term2gene,
    term2name = go_axg_px$term2name
  ),
  AXP_WB = list(
    foreground = unique(c(
      get_heb_genes_AB(axp_WB_vcf_legs,  "axp", "axp_A1", "axp_B"),
      get_heb_genes_AB(axp_WB_vcf_ovary, "axp", "axp_A1", "axp_B")
    )),
    background = unique(c(
      get_background_genes_AB(axp_WB_vcf_legs,  "axp", "axp_A1", "axp_B"),
      get_background_genes_AB(axp_WB_vcf_ovary, "axp", "axp_A1", "axp_B")
    )),
    term2gene = go_axp_px$term2gene,
    term2name = go_axp_px$term2name
  ),
  AXI_WB = list(
    foreground = unique(c(
      get_heb_genes_AB(axi_WB_vcf_legs,  "axi", "axi_A", "axi_B1"),
      get_heb_genes_AB(axi_WB_vcf_ovary, "axi", "axi_A", "axi_B1")
    )),
    background = unique(c(
      get_background_genes_AB(axi_WB_vcf_legs,  "axi", "axi_A", "axi_B1"),
      get_background_genes_AB(axi_WB_vcf_ovary, "axi", "axi_A", "axi_B1")
    )),
    term2gene = go_axi_px$term2gene,
    term2name = go_axi_px$term2name
  ),
  AXI_PG = list(
    foreground = unique(c(
      get_heb_genes_AB(axi_PG_vcf_legs,  "axi", "axi_A", "axi_B1"),
      get_heb_genes_AB(axi_PG_vcf_ovary, "axi", "axi_A", "axi_B1")
    )),
    background = unique(c(
      get_background_genes_AB(axi_PG_vcf_legs,  "axi", "axi_A", "axi_B1"),
      get_background_genes_AB(axi_PG_vcf_ovary, "axi", "axi_A", "axi_B1")
    )),
    term2gene = go_axi_px$term2gene,
    term2name = go_axi_px$term2name
  )
)

cat("\nForeground and background sizes per lineage:\n")
for (nm in names(lineage_sets)) {
  cat(nm, "- foreground:", length(lineage_sets[[nm]]$foreground),
      "| background:", length(lineage_sets[[nm]]$background), "\n")
}

# verify B hap gene IDs now present
lineage_sets$AXG$foreground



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
  "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF/commonOrtho_paj0.5_min10counts/GO_analysis",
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



# 17. KEGG pooled dominance/tissue ---------------------------------------


## a) discontinued - KEGG_ko -------------

OUT_KEGG_POOLED <- file.path(
  "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF/commonOrtho_paj0.5_min10counts/GO_analysis",
  "KEGG_pooled"
)
dir.create(OUT_KEGG_POOLED, showWarnings = FALSE, recursive = TRUE)


# Build prefixed KEGG term2gene from KEGG_ko column of eggnog annotations

build_kegg_prefixed <- function(emapper_file, prefix) {
  read_tsv(emapper_file, comment = "##", col_types = cols()) %>% # read eggnog annots
    { colnames(.)[1] <- "query"; . } %>%
    dplyr::select(query, KEGG_ko) %>% #extract KEGG_ko from eggnog functional annotations
    dplyr::filter(KEGG_ko != "-", !is.na(KEGG_ko)) %>% #remove any NAs or empty KEGG ids
    separate_rows(KEGG_ko, sep = ",") %>% #put KEGG ids in separate rows
    mutate(
      gene = paste0(prefix, "|", gsub("\\.t\\d+$", "", query)), #add lineage prefix to gene IDs
      term = gsub("^ko:", "", KEGG_ko) #removed the "ko:" from the eggnog KEGG annotations
    ) %>%
    dplyr::select(term, gene) %>%
    filter(grepl("^K[0-9]{5}$", term)) %>% #keep only valid KEGG terms 
    distinct() %>%
    drop_na()
}

kegg_axg_px <- build_kegg_prefixed(file.path(EGGNOG_DIR, "axg_annevo_gemoma_combined.emapper.annotations"), "axg")
kegg_axp_px <- build_kegg_prefixed(file.path(EGGNOG_DIR, "axp_annevo_gemoma_combined.emapper.annotations"), "axp")
kegg_axi_px <- build_kegg_prefixed(file.path(EGGNOG_DIR, "axi_annevo_gemoma_combined.emapper.annotations"), "axi")
head(kegg_axg_px$term)
head(kegg_axg_px$gene)

kegg_pooled <- bind_rows(kegg_axg_px, kegg_axp_px, kegg_axi_px) %>% distinct()
head(kegg_pooled)

# Function to run KEGG analysis on the pooled genes
run_kegg_ora_pooled <- function(genes, background, kegg_term2gene, label) {
  cat("Running pooled KEGG ORA:", label, "- n genes:", length(genes), "\n")
  if (length(genes) < 5) { cat("Skipping\n"); return(NULL) }
  
  # create a list of kegg ortholog that I am interested in
  # map prefixed gene IDs to KO terms
  interesting_ko <- kegg_term2gene %>% filter(gene %in% genes) %>% pull(term) %>% unique()
  background_ko  <- kegg_term2gene %>% filter(gene %in% background) %>% pull(term) %>% unique()
  cat("KO terms - foreground:", length(interesting_ko), "| background:", length(background_ko), "\n")
  
  enrich <- enrichKEGG(
    gene          = interesting_ko,
    organism      = "ko", # uses custom KO database, rather than species-specific KO database
    keyType       = "kegg",
    pvalueCutoff  = 0.05, 
    pAdjustMethod = "BH",
    universe      = background_ko,
    minGSSize     = 10,
    maxGSSize     = 500,
    qvalueCutoff  = 0.2,
    use_internal_data = FALSE
  )
  
  if (is.null(enrich) || nrow(enrich@result) == 0) {
    cat("No results\n"); return(NULL)
  }
  
  write.csv(enrich@result,
            file.path(OUT_KEGG_POOLED, paste0(label, "_KEGG_ORA_mingss10_maxgss500.csv")),
            row.names = FALSE)
  
  if (any(enrich@result$p.adjust <= 0.05)) {
    p <- dotplot(enrich, x = "GeneRatio", color = "p.adjust",
                 orderBy = "x", showCategory = 30, font.size = 8) +
      ggtitle(paste("KEGG -", gsub("_", " ", label)))
    ggsave(file.path(OUT_KEGG_POOLED, paste0(label, "_KEGG_dotplot_mingss10_maxgss500.pdf")),
           p, width = 10, height = 8)
    cat("  Significant KEGG pathways:", sum(enrich@result$p.adjust <= 0.05), "\n")
  } else {
    cat("  No significant pathways after BH correction\n")
  }
  enrich
}

# Running it on the pooled gene sets
kegg_pooled_results <- list(
  legs_A  = run_kegg_ora_pooled(all_A_legs,  background_A_pooled, kegg_pooled, "pooled_legs_A_dominant"),
  legs_B  = run_kegg_ora_pooled(all_B_legs,  background_B_pooled, kegg_pooled, "pooled_legs_B_dominant"),
  ovary_A = run_kegg_ora_pooled(all_A_ovary, background_A_pooled, kegg_pooled, "pooled_ovary_A_dominant"),
  ovary_B = run_kegg_ora_pooled(all_B_ovary, background_B_pooled, kegg_pooled, "pooled_ovary_B_dominant")
)


## b) KEGG_pathways ------------

OUT_KEGG_PATHWAYS<- file.path(
  "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF/commonOrtho_paj0.5_min10counts/GO_analysis",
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
#legs_A : total = 155 | sig = 4 
#legs_B : total = 160 | sig = 2 
#ovary_A : total = 172 | sig = 4 
#ovary_B : total = 168 | sig = 2



# 18. HEB dot plot along genome with tracks -------------------------------

# Tracks: gene density, repeat density, telomere density (TTAGG)
# Note: need to load sco, standardise_dominance(), deseq2 results objects, cleaned counts df

SIZES_DIR  <- "/nesi/nobackup/ga02470/acanthoxyla/GENOMES/softmasked/windows1Mb/chr"
GENE_DIR   <- "/nesi/nobackup/ga02470/acanthoxyla/GENOMES/softmasked/windows1Mb/gene_density"
REPEAT_DIR <- "/nesi/nobackup/ga02470/acanthoxyla/GENOMES/softmasked/windows1Mb/repeat_density"
TIDK_DIR   <- "/nesi/nobackup/ga02470/acanthoxyla/GENOMES/softmasked/windows1Mb/tidk"
OUT_PLOT   <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF/commonOrtho_paj0.5_min10counts/HEB_along_chr"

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


# DISCONTINUED ---> Load tidk telomere density TSV
# window column = window end position in bp; midpoint = window - 500kb
# Note: cum_pos is NOT added here - added inside plot_heb_with_tracks
#load_telomere_density <- function(hap) {
 # file.path(TIDK_DIR, hap, paste0(hap, "_telomeric_repeat_windows.tsv")) %>%
  #  read_tsv(show_col_types = FALSE) %>%
  #  rename(Chr = id) %>%           # rename "id" column from tidk output to "Chr"
  #  filter(str_detect(Chr, "^chr[0-9]")) %>%
  #  mutate(
  #   total_repeats = forward_repeat_number + reverse_repeat_number, # add signal on both strands
  #    midpoint      = window - 500000  # window = end pos, centre = end - 500kb
  #  )
#}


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
plot_heb_with_tracks <- function(heb_plot_list, gene_df, repeat_df, telo_df, title,
                                 smooth_dat = NULL, smooth_colour = "black") {  
  combined  <- heb_plot_list$data
  chr_sizes <- heb_plot_list$chr_sizes
  heb_chrs  <- chr_sizes$Chr # chromosomes present in HEB data
  x_max     <- max(chr_sizes$cum_end) # end of the last chr; sets x-axis limit
  
  # Filter track data to HEB chromosomes only, then add cum_pos using the
  # filtered layout (which has recomputed offsets matching the HEB panels)
  gene_filt <- gene_df %>% filter(Chr %in% heb_chrs) %>% add_cum_pos(chr_sizes)
  repeat_filt <- repeat_df %>% filter(Chr %in% heb_chrs) %>% add_cum_pos(chr_sizes)
  telo_filt <- telo_df %>% filter(Chr %in% heb_chrs) %>% add_cum_pos(chr_sizes)
  
  # Genome-wide medians for gene and repeat tracks (computed after chr filtering)
  # Used as reference lines to highlight high/low density regions
  gene_median <- median(gene_filt$gene_count, na.rm = TRUE)
  repeat_median <- median(repeat_filt$frac_covered, na.rm = TRUE)
  
  # Build a df of alternating grey/white rectangles, one per chromosome
  chr_rects <- chr_sizes %>%
    mutate(
      xmin = offset, # left edge
      xmax = cum_end, # right edge
      fill = ifelse(row_number() %% 2 == 0, "grey92", "white")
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
              colour = NA, alpha = 0.5, inherit.aes = FALSE),
    scale_fill_identity(),   # use fill column values directly as colours
    geom_vline(data = chr_sizes,
               aes(xintercept = cum_end),
               colour = "grey92", linewidth = 0.3)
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
  tissue_colours <- c("Leg" = "#0072B2", "Ovary" = "#D55E00")
  
  make_heb <- function(tissue_name, show_title = FALSE,
                       smooth_dat = NULL, smooth_colour = "black") {
    dat <- combined %>% filter(tissue == tissue_name)
    p <- ggplot() +
      bg +
      geom_point(data = dat %>% filter(dominance == "Nondominant"),
                 aes(x = cum_pos, y = log2FoldChange),
                 colour = "grey65", size = 0.5, alpha = 0.3) +
      geom_point(data = dat %>% filter(dominance != "Nondominant"),
                 aes(x = cum_pos, y = log2FoldChange),
                 colour = tissue_colours[[tissue_name]],
                 size = 1.3, alpha = 0.9) +
      geom_hline(yintercept = 0, linetype = "dashed",
                 linewidth = 0.4, colour = "black") +
      x_scale + hide_x +
      theme_classic(base_size = 11) +
      theme(panel.grid.major.y = element_line(colour = "grey85", linewidth = 0.3)) +
      labs(y = paste0(tissue_name, "\nlog2FC (A/B)"))
    # overlay sliding window median line if provided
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
  p_gene   <- make_track(gene_filt,   gene_count,    "#009E73", "Gene\ncount",
                         median_val = gene_median)
  p_repeat <- make_track(repeat_filt, frac_covered,  "#9370DB", "Repeat\nfraction",
                         median_val = repeat_median)
  #p_telo   <- make_track(telo_filt,   total_repeats, "#CC79A7", "Telomere\n(TTAGG)",
   #                      median_val = NULL, bottom = TRUE)  # no median; telomere signal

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
axg_A1_telo    <- load_telomere_density("axg_A1")

axg_B_genes    <- load_gene_density("axg_B")
axg_B_repeats  <- load_repeat_density("axg_B")
axg_B_telo     <- load_telomere_density("axg_B")

axg_A1_legs_all  <- get_all_coords_lfc(axg_vcf_legs,  axg_A1_vcf_counts, "axg_A1",   "Leg")
axg_A1_ovary_all <- get_all_coords_lfc(axg_vcf_ovary, axg_A1_vcf_counts, "axg_A1",   "Ovary")
axg_B_legs_all   <- get_all_coords_lfc(axg_vcf_legs,  axg_B_vcf_counts,  "axg_A3_B", "Leg")
axg_B_ovary_all  <- get_all_coords_lfc(axg_vcf_ovary, axg_B_vcf_counts,  "axg_A3_B", "Ovary")

axg_A1_plot <- prep_heb_plot_df(axg_A1_legs_all, axg_A1_ovary_all, axg_A1_layout)
axg_B_plot  <- prep_heb_plot_df(axg_B_legs_all,  axg_B_ovary_all,  axg_B_layout)

p_axg_A1 <- plot_heb_with_tracks(axg_A1_plot, axg_A1_genes, axg_A1_repeats, axg_A1_telo,
                                 "AXG - HEB along chromosomes (A1 reference)")
p_axg_B  <- plot_heb_with_tracks(axg_B_plot,  axg_B_genes,  axg_B_repeats,  axg_B_telo,
                                 "AXG - HEB along chromosomes (B reference)")

ggsave(file.path(OUT_PLOT, "HEB_tracks_AXG_A1.pdf"), p_axg_A1, width = 16, height = 14, dpi = 600)
ggsave(file.path(OUT_PLOT, "HEB_tracks_AXG_B.pdf"),  p_axg_B,  width = 16, height = 14, dpi = 600)


## AXP WB ----------------------------------------------------------------------

axp_A1_layout <- build_chr_layout("axp_A1")
axp_B_layout  <- build_chr_layout("axp_B")

axp_A1_genes   <- load_gene_density("axp_A1")
axp_A1_repeats <- load_repeat_density("axp_A1")
axp_A1_telo    <- load_telomere_density("axp_A1")

axp_B_genes    <- load_gene_density("axp_B")
axp_B_repeats  <- load_repeat_density("axp_B")
axp_B_telo     <- load_telomere_density("axp_B")

axp_A1_legs_all  <- get_all_coords_lfc(axp_WB_vcf_legs,  axp_A1_vcf_counts, "axp_A1", "Leg")
axp_A1_ovary_all <- get_all_coords_lfc(axp_WB_vcf_ovary, axp_A1_vcf_counts, "axp_A1", "Ovary")
axp_B_legs_all   <- get_all_coords_lfc(axp_WB_vcf_legs,  axp_B_vcf_counts,  "axp_B",  "Leg")
axp_B_ovary_all  <- get_all_coords_lfc(axp_WB_vcf_ovary, axp_B_vcf_counts,  "axp_B",  "Ovary")

axp_A1_plot <- prep_heb_plot_df(axp_A1_legs_all, axp_A1_ovary_all, axp_A1_layout)
axp_B_plot  <- prep_heb_plot_df(axp_B_legs_all,  axp_B_ovary_all,  axp_B_layout)

p_axp_A1 <- plot_heb_with_tracks(axp_A1_plot, axp_A1_genes, axp_A1_repeats, axp_A1_telo,
                                 "AXP WB - HEB along chromosomes (A1 reference)")
p_axp_B  <- plot_heb_with_tracks(axp_B_plot,  axp_B_genes,  axp_B_repeats,  axp_B_telo,
                                 "AXP WB - HEB along chromosomes (B reference)")

ggsave(file.path(OUT_PLOT, "HEB_tracks_AXP_WB_A1.pdf"), p_axp_A1, width = 16, height = 14, dpi = 600)
ggsave(file.path(OUT_PLOT, "HEB_tracks_AXP_WB_B.pdf"),  p_axp_B,  width = 16, height = 14, dpi = 600)


## AXI WB ----------------------------------------------------------------------

axi_A_layout  <- build_chr_layout("axi_A")
axi_B1_layout <- build_chr_layout("axi_B1")

axi_A_genes   <- load_gene_density("axi_A")
axi_A_repeats <- load_repeat_density("axi_A")
axi_A_telo    <- load_telomere_density("axi_A")

axi_B1_genes   <- load_gene_density("axi_B1")
axi_B1_repeats <- load_repeat_density("axi_B1")
axi_B1_telo    <- load_telomere_density("axi_B1")

axi_WB_A_legs_all  <- get_all_coords_lfc(axi_WB_vcf_legs,  axi_WB_A_vcf_counts,  "axi_A",  "Leg")
axi_WB_A_ovary_all <- get_all_coords_lfc(axi_WB_vcf_ovary, axi_WB_A_vcf_counts,  "axi_A",  "Ovary")
axi_WB_B_legs_all  <- get_all_coords_lfc(axi_WB_vcf_legs,  axi_WB_B1_vcf_counts, "axi_B1", "Leg")
axi_WB_B_ovary_all <- get_all_coords_lfc(axi_WB_vcf_ovary, axi_WB_B1_vcf_counts, "axi_B1", "Ovary")

axi_WB_A_plot <- prep_heb_plot_df(axi_WB_A_legs_all, axi_WB_A_ovary_all, axi_A_layout)
axi_WB_B_plot <- prep_heb_plot_df(axi_WB_B_legs_all, axi_WB_B_ovary_all, axi_B1_layout)

p_axi_WB_A <- plot_heb_with_tracks(axi_WB_A_plot, axi_A_genes, axi_A_repeats, axi_A_telo,
                                   "AXI WB - HEB along chromosomes (A reference)")
p_axi_WB_B <- plot_heb_with_tracks(axi_WB_B_plot, axi_B1_genes, axi_B1_repeats, axi_B1_telo,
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

p_axi_PG_A <- plot_heb_with_tracks(axi_PG_A_plot, axi_A_genes, axi_A_repeats, axi_A_telo,
                                   "AXI PG - HEB along chromosomes (A reference)")
p_axi_PG_B <- plot_heb_with_tracks(axi_PG_B_plot, axi_B1_genes, axi_B1_repeats, axi_B1_telo,
                                   "AXI PG - HEB along chromosomes (B1 reference)")

ggsave(file.path(OUT_PLOT, "HEB_tracks_AXI_PG_A.pdf"),  p_axi_PG_A, width = 16, height = 14, dpi = 600)
ggsave(file.path(OUT_PLOT, "HEB_tracks_AXI_PG_B1.pdf"), p_axi_PG_B, width = 16, height = 14, dpi = 600)



# 19. HEB smoothing along chromosomes ----------------------------------------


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
OUT_PLOT <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF/commonOrtho_paj0.5_min10counts/HEB_along_chr"

for (g in c(30, 35, 40, 50)) {
  message("AXG A1 LOESS: ", g, " genes per fit")
  p <- plot_heb_with_tracks(
    axg_A1_plot, axg_A1_genes, axg_A1_repeats, axg_A1_telo,
    title      = paste0("AXG A1 - LOESS (", g, " genes per fit)"),
    smooth_dat = make_smooth_loess(axg_A1_plot, genes_per_fit = g)
  )
  ggsave(file.path(OUT_PLOT, paste0("axg_A_loess_", g, "genes2.pdf")),
         p, device = cairo_pdf, width = 16, height = 14, dpi = 600)
}


# All lineages - chosen parameters

best_genes_per_fit <- 50
best_max_gap_mb    <- 1

lineages <- list(
  list(axg_A1_plot,   axg_A1_genes,  axg_A1_repeats,  axg_A1_telo,  "axg_A"),
  list(axg_B_plot,    axg_B_genes,   axg_B_repeats,   axg_B_telo,   "axg_B"),
  list(axp_A1_plot,   axp_A1_genes,  axp_A1_repeats,  axp_A1_telo,  "axp_WB_A"),
  list(axp_B_plot,    axp_B_genes,   axp_B_repeats,   axp_B_telo,   "axp_WB_B"),
  list(axi_WB_A_plot, axi_A_genes,   axi_A_repeats,   axi_A_telo,   "axi_WB_A"),
  list(axi_WB_B_plot, axi_B1_genes,  axi_B1_repeats,  axi_B1_telo,  "axi_WB_B"),
  list(axi_PG_A_plot, axi_A_genes,   axi_A_repeats,   axi_A_telo,   "axi_PG_A"),
  list(axi_PG_B_plot, axi_B1_genes,  axi_B1_repeats,  axi_B1_telo,  "axi_PG_B")
)

for (lin in lineages) {
  message("Processing ", lin[[5]], "...")
  p <- plot_heb_with_tracks(
    heb_plot_list = lin[[1]],
    gene_df       = lin[[2]],
    repeat_df     = lin[[3]],
    telo_df       = lin[[4]],
    title         = paste0(lin[[5]], " – LOESS (", best_genes_per_fit, " genes per fit)"),
    smooth_dat    = make_smooth_loess(lin[[1]],
                                      genes_per_fit = best_genes_per_fit,
                                      max_gap_mb    = best_max_gap_mb)
  )
  ggsave(file.path(OUT_PLOT, paste0("HEB_loess_", lin[[5]], ".pdf")),
         p, device = cairo_pdf, width = 16, height = 14, dpi = 600)
}



# 20. Cross-lineage GO comparison - per-lineage pooled results ------------------

# Step 2: extract significant GO terms per lineage
get_sig_go_lineage <- function(enrich_obj, lineage) {
  if (is.null(enrich_obj)) return(NULL)
  as.data.frame(enrich_obj@result) %>%
    filter(p.adjust <= 0.05) %>%
    dplyr::select(ID, Description, geneID, Count, p.adjust, qvalue) %>%
    mutate(lineage = lineage)
}

axg_go    <- get_sig_go_lineage(go_lineage_results$AXG,    "AXG")
axp_go    <- get_sig_go_lineage(go_lineage_results$AXP_WB, "AXP_WB")
axi_WB_go <- get_sig_go_lineage(go_lineage_results$AXI_WB, "AXI_WB")
axi_PG_go <- get_sig_go_lineage(go_lineage_results$AXI_PG, "AXI_PG")

cat("Significant GO terms per lineage:\n")
cat("AXG:",    nrow(axg_go),    "\n")
cat("AXP_WB:", nrow(axp_go),    "\n")
cat("AXI_WB:", nrow(axi_WB_go), "\n")
cat("AXI_PG:", nrow(axi_PG_go), "\n")

lineage_go_sig <- rbind(axg_go, axp_go, axi_WB_go, axi_PG_go)
cat("Total rows:", nrow(lineage_go_sig), "\n")

# Step 3: parse gene IDs from geneID column
lineage_go_genes <- lineage_go_sig %>%
  dplyr::select(lineage, ID, Description, geneID, p.adjust) %>%
  separate_rows(geneID, sep = "/") %>%
  mutate(
    prefix  = str_extract(geneID, "^[^|]+"),
    gene_id = str_extract(geneID, "(?<=\\|).+")
  ) %>%
  distinct()

cat("\nTotal gene-GO-lineage rows:", nrow(lineage_go_genes), "\n") #333

# check A vs B hap representation
lineage_go_genes <- lineage_go_sig %>%
  mutate(geneID = as.character(geneID)) %>%  # force to character
  dplyr::select(lineage, ID, Description, geneID, p.adjust) %>%
  separate_rows(geneID, sep = "/") %>%
  mutate(
    prefix  = str_extract(geneID, "^[^|]+"),
    gene_id = str_extract(geneID, "(?<=\\|).+")
  ) %>%
  as.data.frame() %>%
  distinct()

cat("Class:", class(lineage_go_genes), "\n")
cat("Rows:", nrow(lineage_go_genes), "\n")

# check A vs B hap
lineage_go_genes %>%
  mutate(hap = ifelse(grepl("_A|_A1|_A2|_A3", gene_id), "A", "B")) %>%
  group_by(lineage, hap) %>%
  summarise(n = n(), .groups = "drop") %>%
  as.data.frame() %>%
  print()


# Step 4: map gene IDs to OG IDs via full sco_long
sco_long_all <- sco %>%
  pivot_longer(-Orthogroup, names_to = "haplotype", values_to = "gene_id") %>%
  filter(!is.na(gene_id), gene_id != "") %>%
  mutate(gene_id = gsub("\\.t\\d+$", "", gene_id))

lineage_go_og <- lineage_go_genes %>%
  left_join(sco_long_all %>% dplyr::select(Orthogroup, gene_id),
            by = "gene_id", relationship = "many-to-many") %>%
  filter(!is.na(Orthogroup)) %>%
  distinct()

cat("After OG mapping:", nrow(lineage_go_og), "\n") #365

# Step 5: for each GO term, which OGs are shared across lineages
go_og_sharing <- lineage_go_og %>%
  group_by(ID, Description, Orthogroup) %>%
  summarise(
    n_lineages = n_distinct(lineage),
    lineages   = paste(sort(unique(lineage)), collapse = ";"),
    gene_ids   = paste(unique(paste0(lineage, "|", gene_id)), collapse = ";"),
    .groups    = "drop"
  ) %>%
  arrange(ID, desc(n_lineages))

# Step 6: summary — for each GO term how many OGs shared in X lineages
go_sharing_summary <- go_og_sharing %>%
  group_by(ID, Description) %>%
  summarise(
    total_OGs       = n_distinct(Orthogroup),
    OGs_in_1_lin    = sum(n_lineages == 1),
    OGs_in_2_lin    = sum(n_lineages == 2),
    OGs_in_3_lin    = sum(n_lineages == 3),
    OGs_in_all4_lin = sum(n_lineages == 4),
    .groups = "drop"
  ) %>%
  arrange(desc(OGs_in_all4_lin), desc(OGs_in_3_lin))

cat("\nGO term OG sharing summary:\n")
as.data.frame(go_sharing_summary) %>% print()

# Step 7: annotate - join eggNOG at individual gene level BEFORE aggregating
og_sharing_2plus <- lineage_go_og %>%
  mutate(prefix_lower = tolower(str_extract(lineage, "^[a-zA-Z]+"))) %>%
  left_join(
    eggnog_all %>%
      dplyr::select(gene_id, prefix, Preferred_name,
                    eggnog_desc  = Description,
                    COG_category, KEGG_ko) %>%
      distinct(),
    by = c("gene_id" = "gene_id", "prefix_lower" = "prefix")
  ) %>%
  group_by(ID, Description, Orthogroup) %>%
  summarise(
    n_lineages     = n_distinct(lineage),
    lineages       = paste(sort(unique(lineage)), collapse = ";"),
    gene_ids       = paste(unique(paste0(lineage, "|", gene_id)), collapse = ";"),
    Preferred_name = dplyr::first(na.omit(Preferred_name)),
    eggnog_desc    = dplyr::first(na.omit(eggnog_desc)),
    COG_category   = dplyr::first(na.omit(COG_category)),
    KEGG_ko        = dplyr::first(na.omit(KEGG_ko)),
    .groups        = "drop"
  ) %>%
  filter(n_lineages >= 2) %>%
  arrange(desc(n_lineages), ID)

cat("NAs in Preferred_name:", sum(is.na(og_sharing_2plus$Preferred_name)), "\n")
head(og_sharing_2plus %>% dplyr::select(ID, Description, Orthogroup, n_lineages, Preferred_name))

cat("\nOGs shared in 2+ lineages:", nrow(og_sharing_2plus), "\n")
og_sharing_2plus %>%
  dplyr::select(ID, Description, Orthogroup, n_lineages,
                lineages, Preferred_name) %>%
  head(20) %>%
  as.data.frame() %>%
  print()

# Step 8: save
OUT_LINEAGE_GO <- file.path(OUT_GO_LINEAGE, "cross_lineage_GO")
dir.create(OUT_LINEAGE_GO, showWarnings = FALSE, recursive = TRUE)

write_csv(as.data.frame(lineage_go_sig %>% dplyr::select(-geneID)),
          file.path(OUT_LINEAGE_GO, "sig_GO_per_lineage.csv"))
write_csv(as.data.frame(go_sharing_summary),
          file.path(OUT_LINEAGE_GO, "GO_OG_sharing_summary.csv"))
write_csv(as.data.frame(go_og_sharing),
          file.path(OUT_LINEAGE_GO, "GO_OG_sharing_per_lineage.csv"))
write_csv(as.data.frame(og_sharing_2plus),
          file.path(OUT_LINEAGE_GO, "GO_OG_shared_2plus_lineages_annotated.csv"))










