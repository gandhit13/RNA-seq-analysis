# 1. Load libraries ----------------------------------------------------------

library(tidyverse)
library(readxl)
library(ggrepel)
library(DESeq2)
library(FactoMineR)
library(factoextra)
library(patchwork)

setwd("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC")


# 2. Counts from Eagle-VCF --------------------------------

## 2.1. Load and clean raw counts from Eagle-VCF --------------------------------

COUNT_DIR <- "/nesi/nobackup/ga02470/rnaseq_map/counts_eagleVCF/raw_counts"

clean_one_file_vcf <- function(f) {
  df <- read_delim(f, delim = "\t", comment = "#", col_types = cols())
  bam_cols  <- colnames(df)[7:ncol(df)]
  # extract sample names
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


## 2.2. Make count matrix ------------------------------------------------------------

make_count_matrix <- function(df) {
  # extract only the counts and sample names (colnames)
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


## 2.3. Load single-copy orthologs between AXP, AXG, AXI ------------------------------

sco <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/orthofinder/results/Results_May02/Orthogroups/SCO_axg_axp_axi_allhaps.tsv",
                  delim = "\t") %>%
  as.data.frame() %>%
  mutate(across(-Orthogroup, ~str_remove(.x, "\\.t\\d+$")))

cat("SCO dimensions:", dim(sco), "\n") #8807
colnames(sco)


## 2.4. Subset counts to SCO genes ---------------------------------------------------

# Define sample cols
axg_sample_cols    <- grep("^AXG-",     colnames(axg_A1_vcf_counts),    value = TRUE)
axp_WB_sample_cols <- grep("^AXP-WB-",  colnames(axp_A1_vcf_counts),    value = TRUE)
axi_WB_sample_cols <- grep("^AXI-WB-",  colnames(axi_WB_A_vcf_counts),  value = TRUE)
axi_PG_sample_cols <- grep("^AXI-PG-",  colnames(axi_PG_A_vcf_counts),  value = TRUE)

# Function to subset OGs to single-copy orthologs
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


## 2.5. Filter to common orthogroups -----------------------------------------------

common_ogs_vcf <- Reduce(intersect, list(
  axg_A1_sco$Orthogroup,    axg_B_sco$Orthogroup,
  axp_A1_WB_sco$Orthogroup, axp_B_WB_sco$Orthogroup,
  axi_WB_A_sco$Orthogroup,  axi_WB_B1_sco$Orthogroup,
  axi_PG_A_sco$Orthogroup,  axi_PG_B1_sco$Orthogroup
))
cat("Common SCO orthogroups AXG + AXP_WB + AXI:", length(common_ogs_vcf), "\n") #7526


## 2.6. Filter OGs flagged as non-monophyletic in gene trees -----------------------

og_remove <- readLines("/nesi/nobackup/ga02470/gene_trees/rephasing_HEB_OGgenes/OGs_to_remove_from_DESeq2.txt")
og_remove <- og_remove[og_remove != ""]  # drop any blank lines

length(og_remove)
# 998

cat("OGs before phylo filter:", length(common_ogs_vcf), "\n")
common_ogs_vcf <- common_ogs_vcf[!common_ogs_vcf %in% og_remove]
cat("OGs after phylo filter: ", length(common_ogs_vcf), "\n") #6,528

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


## 2.7. Split by tissue, add haplotype suffixes ---------------------------------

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


# 3. Load DESeq2 results -------------------------------------------------------

deseq2_dir <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/commonOrtho_paj0.5_min10counts"

# Populations for HEB analysis
populations <- tribble(
  ~Lineage, ~deseq2_prefix,
  "AXG",    "axg",
  "AXP",    "axp_WB",
  "AXI",    "axi_WB",
  "AXI",    "axi_PG"
)

# Tissues for HEB analysis
tissues <- c("legs", "ovary")

# Maps deseq2 prefix (axg, axp_WB, etc) to display name (AXG, AXP_WB, etc)
pop_map <- tribble(
  ~Population,  ~deseq2_prefix,
  "AXG",        "axg",
  "AXP_WB",     "axp_WB",
  "AXI_WB",     "axi_WB",
  "AXI_PG",     "axi_PG"
)

# Load DESeq2 results
load_deseq2_results <- function(lineage, prefix, tissue) {
  path <- file.path(deseq2_dir, glue::glue("{prefix}_vcf_{tissue}_res_df.csv"))
  
  if (!file.exists(path)) {
    message(glue::glue("  WARNING: {path} not found, skipping"))
    return(NULL)
  }
  
  # extract specific columns from the DESeq2 results df
  read_csv(path, show_col_types = FALSE) %>%
    rename(OG = 1) %>%
    select(OG, log2FoldChange, padj, dominance, baseMean, lfcSE) %>%
    mutate(Lineage = lineage, Population = prefix, Tissue = tissue)
}

# heb_raw contains DESeq2 results for all populations x tissue combinations
heb_raw <- populations %>%
  expand_grid(tissue = tissues) %>%
  pmap_dfr(function(Lineage, deseq2_prefix, tissue)
    load_deseq2_results(Lineage, deseq2_prefix, tissue))

head(heb_raw)
dim(heb_raw) #37,265
table(heb_raw$Population, heb_raw$Tissue)



# 4. TPM sample -----------------------------------------------

## 4.1 Load and clean TPM files (same helper as raw counts) ---------

TPM_DIR <- "/nesi/nobackup/ga02470/rnaseq_map/counts_eagleVCF/raw_counts"

clean_one_file_tpm <- function(f) {
  df <- read_delim(f, delim = "\t", col_types = cols())
  sample_cols <- colnames(df)[4:ncol(df)]   # Geneid, Chr, Length, then samples
  new_names <- str_extract(sample_cols, "[A-Z]{2,3}[.-][A-Z]{2}[.-][A-Z][.-][0-9]+")
  new_names[is.na(new_names)] <- sample_cols[is.na(new_names)]
  colnames(df)[4:ncol(df)] <- new_names
  df
}

axg_A1_tpm    <- clean_one_file_tpm(file.path(TPM_DIR, "axg_A1_eagleVCF_gene_counts_tpm.txt"))
axg_B_tpm     <- clean_one_file_tpm(file.path(TPM_DIR, "axg_B_eagleVCF_gene_counts_tpm.txt"))
axp_A1_tpm    <- clean_one_file_tpm(file.path(TPM_DIR, "axp_A1_eagleVCF_gene_counts_tpm.txt"))
axp_B_tpm     <- clean_one_file_tpm(file.path(TPM_DIR, "axp_B_eagleVCF_gene_counts_tpm.txt"))
axi_WB_A_tpm  <- clean_one_file_tpm(file.path(TPM_DIR, "axi_WB_A_eagleVCF_gene_counts_tpm.txt"))
axi_WB_B1_tpm <- clean_one_file_tpm(file.path(TPM_DIR, "axi_WB_B1_eagleVCF_gene_counts_tpm.txt"))
axi_PG_A_tpm  <- clean_one_file_tpm(file.path(TPM_DIR, "axi_PG_A_eagleVCF_gene_counts_tpm.txt"))
axi_PG_B1_tpm <- clean_one_file_tpm(file.path(TPM_DIR, "axi_PG_B1_eagleVCF_gene_counts_tpm.txt"))

## 4.2 Subset to SCO orthogroups -----

axg_sample_cols    <- grep("^AXG[.-]",    colnames(axg_A1_tpm),    value = TRUE)
axp_WB_sample_cols <- grep("^AXP[.-]WB",  colnames(axp_A1_tpm),    value = TRUE)
axi_WB_sample_cols <- grep("^AXI[.-]WB",  colnames(axi_WB_A_tpm),  value = TRUE)
axi_PG_sample_cols <- grep("^AXI[.-]PG",  colnames(axi_PG_A_tpm),  value = TRUE)

axg_A1_tpm_sco    <- subset_to_sco(axg_A1_tpm,    sco, "axg_A1",   axg_sample_cols)
axg_B_tpm_sco     <- subset_to_sco(axg_B_tpm,     sco, "axg_A3_B", axg_sample_cols)
axp_A1_tpm_sco    <- subset_to_sco(axp_A1_tpm,    sco, "axp_A1",   axp_WB_sample_cols)
axp_B_tpm_sco     <- subset_to_sco(axp_B_tpm,     sco, "axp_B",    axp_WB_sample_cols)
axi_WB_A_tpm_sco  <- subset_to_sco(axi_WB_A_tpm,  sco, "axi_A",    axi_WB_sample_cols)
axi_WB_B1_tpm_sco <- subset_to_sco(axi_WB_B1_tpm, sco, "axi_B1",   axi_WB_sample_cols)
axi_PG_A_tpm_sco  <- subset_to_sco(axi_PG_A_tpm,  sco, "axi_A",    axi_PG_sample_cols)
axi_PG_B1_tpm_sco <- subset_to_sco(axi_PG_B1_tpm, sco, "axi_B1",   axi_PG_sample_cols)

## 4.3 Filter to common_ogs_vcf ----

axg_A1_tpm_sco    <- filter_common(axg_A1_tpm_sco,    common_ogs_vcf)
axg_B_tpm_sco     <- filter_common(axg_B_tpm_sco,     common_ogs_vcf)
axp_A1_tpm_sco    <- filter_common(axp_A1_tpm_sco,    common_ogs_vcf)
axp_B_tpm_sco     <- filter_common(axp_B_tpm_sco,     common_ogs_vcf)
axi_WB_A_tpm_sco  <- filter_common(axi_WB_A_tpm_sco,  common_ogs_vcf)
axi_WB_B1_tpm_sco <- filter_common(axi_WB_B1_tpm_sco, common_ogs_vcf)
axi_PG_A_tpm_sco  <- filter_common(axi_PG_A_tpm_sco,  common_ogs_vcf)
axi_PG_B1_tpm_sco <- filter_common(axi_PG_B1_tpm_sco, common_ogs_vcf)

make_matrix_sco_numeric <- function(df) {
  mat <- as.matrix(df[, -1])
  rownames(mat) <- df$Orthogroup
  mode(mat) <- "numeric"
  mat
}

axg_A1_tpm_mat    <- make_matrix_sco_numeric(axg_A1_tpm_sco)
axg_B_tpm_mat     <- make_matrix_sco_numeric(axg_B_tpm_sco)
axp_A1_tpm_mat    <- make_matrix_sco_numeric(axp_A1_tpm_sco)
axp_B_tpm_mat     <- make_matrix_sco_numeric(axp_B_tpm_sco)
axi_WB_A_tpm_mat  <- make_matrix_sco_numeric(axi_WB_A_tpm_sco)
axi_WB_B1_tpm_mat <- make_matrix_sco_numeric(axi_WB_B1_tpm_sco)
axi_PG_A_tpm_mat  <- make_matrix_sco_numeric(axi_PG_A_tpm_sco)
axi_PG_B1_tpm_mat <- make_matrix_sco_numeric(axi_PG_B1_tpm_sco)


## 4.4 Combine A+B per tissue -----------
axg_tpm_mats    <- prepare_tissue_mats(axg_A1_tpm_mat,    axg_B_tpm_mat,
                                       "A1", "B",  "AXG.AB.L", "AXG.AB.O")
axp_WB_tpm_mats <- prepare_tissue_mats(axp_A1_tpm_mat,    axp_B_tpm_mat,
                                       "A1", "B",  "AXP.WB.L", "AXP.WB.O")
axi_WB_tpm_mats <- prepare_tissue_mats(axi_WB_A_tpm_mat,  axi_WB_B1_tpm_mat,
                                       "A",  "B1", "AXI.WB.L", "AXI.WB.O")
axi_PG_tpm_mats <- prepare_tissue_mats(axi_PG_A_tpm_mat,  axi_PG_B1_tpm_mat,
                                       "A",  "B1", "AXI.PG.L", "AXI.PG.O")

# 4.5 Per-gene TPM scatter, A vs B, per sample ---------------------------

build_gene_scatter_df <- function(mats_list, pop_name, A_suffix, B_suffix) {
  map_dfr(c("legs", "ovary"), function(tis) {
    mat <- mats_list[[tis]]
    # extract A and B haps
    A_cols <- grep(paste0("_", A_suffix, "$"), colnames(mat), value = TRUE)
    B_cols <- grep(paste0("_", B_suffix, "$"), colnames(mat), value = TRUE)
    
    # make df with just A haps
    A_long <- as.data.frame(mat[, A_cols, drop = FALSE]) %>%
      rownames_to_column("Orthogroup") %>%
      pivot_longer(-Orthogroup, names_to = "Sample_A", values_to = "tpm_A") %>%
      mutate(Sample_clean = str_remove(Sample_A, paste0("_", A_suffix, "$")))
    
    # make df with just B haps
    B_long <- as.data.frame(mat[, B_cols, drop = FALSE]) %>%
      rownames_to_column("Orthogroup") %>%
      pivot_longer(-Orthogroup, names_to = "Sample_B", values_to = "tpm_B") %>%
      mutate(Sample_clean = str_remove(Sample_B, paste0("_", B_suffix, "$")))
    
    # intersect A and B df, and retain those OGs in both
    inner_join(A_long, B_long, by = c("Orthogroup", "Sample_clean")) %>%
      mutate(Population = pop_name, Tissue = tis)
  })
}

# Df with TPM and log2TPM values for each sample x hap
gene_scatter_df <- bind_rows(
  build_gene_scatter_df(axg_tpm_mats,    "AXG",    "A1", "B"),
  build_gene_scatter_df(axp_WB_tpm_mats, "AXP_WB", "A1", "B"),
  build_gene_scatter_df(axi_WB_tpm_mats, "AXI_WB", "A",  "B1"),
  build_gene_scatter_df(axi_PG_tpm_mats, "AXI_PG", "A",  "B1")
) %>%
  mutate(log2TPM_A = log2(tpm_A + 1),
         log2TPM_B = log2(tpm_B + 1))

colnames(gene_scatter_df)

# 5. Distribution of raw read counts  -----------------------

## Build long df: per-gene total counts, tagged by haplotype/pop/tissue
summarise_hap_counts <- function(mat, hap_suffix) {
  cols <- grep(paste0("_", hap_suffix, "$"), colnames(mat), value = TRUE)
  tibble(Orthogroup = rownames(mat),
         total_count = rowSums(mat[, cols, drop = FALSE]))
}

build_pop_tissue_df <- function(mats_list, pop_name, A_suffix, B_suffix) {
  map_dfr(c("legs", "ovary"), function(tis) {
    mat <- mats_list[[tis]]
    bind_rows(
      summarise_hap_counts(mat, A_suffix) %>% mutate(Haplotype = "A"),
      summarise_hap_counts(mat, B_suffix) %>% mutate(Haplotype = "B")
    ) %>% mutate(Population = pop_name, Tissue = tis)
  })
}

heb_counts_long <- bind_rows(
  build_pop_tissue_df(axg_mats,    "AXG",    "A1", "B"),
  build_pop_tissue_df(axp_WB_mats, "AXP_WB", "A1", "B"),
  build_pop_tissue_df(axi_WB_mats, "AXI_WB", "A",  "B1"),
  build_pop_tissue_df(axi_PG_mats, "AXI_PG", "A",  "B1")
)

## Plot: proportion of genes vs read count, A vs B, faceted by pop x tissue 
ggplot(heb_counts_long, aes(x = log10(total_count + 1), fill = Haplotype)) +
  geom_histogram(aes(y = after_stat(density)),
                 position = "identity", alpha = 0.5, bins = 50) +
  facet_grid(Tissue ~ Population) +
  labs(x = expression(log[10]("total count + 1")),
       y = "Proportion of genes",
       title = "Gene count distribution: A vs B subgenome") +
  theme_bw()

# Density curves instead of histogram
ggplot(heb_counts_long, aes(x = log10(total_count + 1), color = Haplotype)) +
  geom_density(linewidth = 0.8) +
  facet_grid(Tissue ~ Population) +
  labs(x = expression(log[10]("total count + 1")),
       y = "Density",
       title = "Gene count distribution: A vs B subgenome") +
  theme_bw()


## Plot: log10 density curves, one line per sample, colored by haplotype 
long_from_mat <- function(mat, hap_suffix, pop_name, tissue_name) {
  cols <- grep(paste0("_", hap_suffix, "$"), colnames(mat), value = TRUE)
  as.data.frame(mat[, cols, drop = FALSE]) %>%
    rownames_to_column("Orthogroup") %>%
    pivot_longer(-Orthogroup, names_to = "Sample", values_to = "count") %>%
    mutate(Haplotype = hap_suffix, Population = pop_name, Tissue = tissue_name)
}

build_pop_tissue_long <- function(mats_list, pop_name, A_suffix, B_suffix) {
  map_dfr(c("legs", "ovary"), function(tis) {
    mat <- mats_list[[tis]]
    bind_rows(
      long_from_mat(mat, A_suffix, pop_name, tis) %>% mutate(Haplotype = "A"),
      long_from_mat(mat, B_suffix, pop_name, tis) %>% mutate(Haplotype = "B")
    )
  })
}

heb_counts_long_persample <- bind_rows(
  build_pop_tissue_long(axg_mats,    "AXG",    "A1", "B"),
  build_pop_tissue_long(axp_WB_mats, "AXP_WB", "A1", "B"),
  build_pop_tissue_long(axi_WB_mats, "AXI_WB", "A",  "B1"),
  build_pop_tissue_long(axi_PG_mats, "AXI_PG", "A",  "B1")
)


## Plot function: facet by Sample (rows = Tissue), A vs B overlaid 

plot_pop_density <- function(df, pop_name) {
  df %>%
    filter(Population == pop_name) %>%
    mutate(Sample_clean = str_remove(Sample, paste0("_", Haplotype, "1?$"))) %>%
    ggplot(aes(x = log10(count + 1), color = Haplotype, fill = Haplotype)) +
    geom_density(alpha = 0.3, linewidth = 0.6) +
    facet_wrap(Tissue ~ Sample_clean, scales = "free_y") +
    labs(x = expression(log[10]("count + 1")),
         y = "Density",
         title = paste0(pop_name, ": gene count distribution, A vs B")) +
    theme_bw()
}

p_axg    <- plot_pop_density(heb_counts_long_persample, "AXG")
p_axp_wb <- plot_pop_density(heb_counts_long_persample, "AXP_WB")
p_axi_wb <- plot_pop_density(heb_counts_long_persample, "AXI_WB")
p_axi_pg <- plot_pop_density(heb_counts_long_persample, "AXI_PG")

p_axg
p_axp_wb
p_axi_wb
p_axi_pg


# Output dir 
outdir <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/counts_density_plots"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ggsave(file.path(outdir, "counts_density_persample_AXG.png"),    p_axg,    width = 10, height = 6, dpi = 300)
# ggsave(file.path(outdir, "counts_density_persample_AXP_WB.png"), p_axp_wb, width = 10, height = 6, dpi = 300)
# ggsave(file.path(outdir, "counts_density_persample_AXI_WB.png"), p_axi_wb, width = 10, height = 6, dpi = 300)
# ggsave(file.path(outdir, "counts_density_persample_AXI_PG.png"), p_axi_pg, width = 10, height = 6, dpi = 300)


# 6. Distribution of raw read count (count > 10) -----------------------

## Build per-gene raw count wide df (A vs B) 

gene_scatter_counts_df <- bind_rows(
  build_gene_scatter_df(axg_mats,    "AXG",    "A1", "B"),
  build_gene_scatter_df(axp_WB_mats, "AXP_WB", "A1", "B"),
  build_gene_scatter_df(axi_WB_mats, "AXI_WB", "A",  "B1"),
  build_gene_scatter_df(axi_PG_mats, "AXI_PG", "A",  "B1")
) %>%
  rename(count_A = tpm_A, count_B = tpm_B)

## Filter to genes with count > 10 in either A or B 

gene_scatter_counts_filt <- gene_scatter_counts_df %>%
  filter(count_A > 10 | count_B > 10)

## Long format by haplotype 
counts10_hist_long <- gene_scatter_counts_filt %>%
  mutate(log10count_A = log10(count_A + 1),
         log10count_B = log10(count_B + 1)) %>%
  select(Orthogroup, Sample_clean, Population, Tissue, log10count_A, log10count_B) %>%
  pivot_longer(cols = c(log10count_A, log10count_B),
               names_to = "Haplotype", values_to = "log10count") %>%
  mutate(Haplotype = str_remove(Haplotype, "log10count_"))

## Plot: histogram, proportion of genes, A vs B overlaid, per sample 

plot_hist_counts10 <- function(df, pop_name) {
  df %>%
    filter(Population == pop_name) %>%
    ggplot(aes(x = log10count, fill = Haplotype)) +
    geom_histogram(aes(y = after_stat(density)),
                   position = "identity", alpha = 0.5, bins = 40) +
    facet_wrap(Tissue ~ Sample_clean, scales = "free_y") +
    labs(x = expression(log[10]("raw count + 1")),
         y = "Proportion of genes",
         title = paste0(pop_name, ": genes with count > 10, raw count distribution A vs B")) +
    theme_bw()
}

p_axg_counts10    <- plot_hist_counts10(counts10_hist_long, "AXG")
p_axp_wb_counts10 <- plot_hist_counts10(counts10_hist_long, "AXP_WB")
p_axi_wb_counts10 <- plot_hist_counts10(counts10_hist_long, "AXI_WB")
p_axi_pg_counts10 <- plot_hist_counts10(counts10_hist_long, "AXI_PG")

## Save

outdir <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/counts_density_plots"

# ggsave(file.path(outdir, "rawcount_gt10_hist_AXG.png"),    p_axg_counts10,    width = 10, height = 6, dpi = 300)
# ggsave(file.path(outdir, "rawcount_gt10_hist_AXP_WB.png"), p_axp_wb_counts10, width = 10, height = 6, dpi = 300)
# ggsave(file.path(outdir, "rawcount_gt10_hist_AXI_WB.png"), p_axi_wb_counts10, width = 10, height = 6, dpi = 300)
# ggsave(file.path(outdir, "rawcount_gt10_hist_AXI_PG.png"), p_axi_pg_counts10, width = 10, height = 6, dpi = 300)


# 7. Gene density vs log2FC from DESeq2 ----------------------------------

## all genes 

ggplot(heb_raw, aes(x = log2FoldChange)) +
  geom_density(fill = "steelblue", alpha = 0.5) +
  geom_vline(xintercept = 0, color = "red", linetype = "dashed") +
  facet_grid(Tissue ~ Population) +
  labs(x = expression(log[2]("FC, A vs B")),
       y = "Density of genes",
       title = "DESeq2 log2FC distribution, all tested genes") +
  theme_bw()

## genes with log2FC>1 

heb_raw %>%
  filter(abs(log2FoldChange) > 1) %>%
  ggplot(aes(x = log2FoldChange)) +
  geom_density(fill = "steelblue", alpha = 0.5) +
  geom_vline(xintercept = 0, color = "red", linetype = "dashed") +
  facet_grid(Tissue ~ Population) +
  labs(x = expression(log[2]("FC, A vs B")),
       y = "Density of genes",
       title = "DESeq2 log2FC distribution, |log2FC| > 1") +
  theme_bw()


## Save 

outdir <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/counts_density_plots"

# ggsave(file.path(outdir, "log2FC_density_allgenes.png"), width = 10, height = 6, dpi = 300)


# 8. Gene density vs log2TPM ------------------

heb_tpm_long_persample <- bind_rows(
  build_pop_tissue_long(axg_tpm_mats,    "AXG",    "A1", "B"),
  build_pop_tissue_long(axp_WB_tpm_mats, "AXP_WB", "A1", "B"),
  build_pop_tissue_long(axi_WB_tpm_mats, "AXI_WB", "A",  "B1"),
  build_pop_tissue_long(axi_PG_tpm_mats, "AXI_PG", "A",  "B1")
) %>%
  rename(tpm = count)

plot_pop_density_tpm <- function(df, pop_name) {
  df %>%
    filter(Population == pop_name) %>%
    mutate(Sample_clean = str_remove(Sample, paste0("_", Haplotype, "1?$"))) %>%
    ggplot(aes(x = log2(tpm + 1), color = Haplotype, fill = Haplotype)) +
    geom_density(alpha = 0.3, linewidth = 0.6) +
    facet_wrap(Tissue ~ Sample_clean, scales = "free_y") +
    labs(x = expression(log[2]("TPM + 1")),
         y = "Density",
         title = paste0(pop_name, ": TPM distribution, A vs B")) +
    theme_bw()
}

p_axg_tpm    <- plot_pop_density_tpm(heb_tpm_long_persample, "AXG")
p_axp_wb_tpm <- plot_pop_density_tpm(heb_tpm_long_persample, "AXP_WB")
p_axi_wb_tpm <- plot_pop_density_tpm(heb_tpm_long_persample, "AXI_WB")
p_axi_pg_tpm <- plot_pop_density_tpm(heb_tpm_long_persample, "AXI_PG")



# 9. Gene density vs log2TPM (TPM > 1) -----------------

## Filter to genes with TPM > 1 in either A or B 
gene_scatter_tpm1 <- gene_scatter_df %>%
  filter(tpm_A > 1 | tpm_B > 1)

## Long format by haplotype
tpm1_hist_long <- gene_scatter_tpm1 %>%
  select(Orthogroup, Sample_clean, Population, Tissue, log2TPM_A, log2TPM_B) %>%
  pivot_longer(cols = c(log2TPM_A, log2TPM_B),
               names_to = "Haplotype", values_to = "log2TPM") %>%
  mutate(Haplotype = str_remove(Haplotype, "log2TPM_"))

## Plot: histogram, proportion of genes, A vs B overlaid, per sample
plot_hist_tpm1 <- function(df, pop_name) {
  df %>%
    filter(Population == pop_name) %>%
    ggplot(aes(x = log2TPM, fill = Haplotype)) +
    geom_histogram(aes(y = after_stat(density)),
                   position = "identity", alpha = 0.5, bins = 40) +
    facet_wrap(Tissue ~ Sample_clean, scales = "free_y") +
    labs(x = expression(log[2]("TPM + 1")),
         y = "Proportion of genes",
         title = paste0(pop_name, ": genes with TPM > 1, A vs B")) +
    theme_bw()
}

p_axg_tpm1    <- plot_hist_tpm1(tpm1_hist_long, "AXG")
p_axp_wb_tpm1 <- plot_hist_tpm1(tpm1_hist_long, "AXP_WB")
p_axi_wb_tpm1 <- plot_hist_tpm1(tpm1_hist_long, "AXI_WB")
p_axi_pg_tpm1 <- plot_hist_tpm1(tpm1_hist_long, "AXI_PG")

## Save 

outdir <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/counts_density_plots"

# ggsave(file.path(outdir, "TPM1_hist_AXG.png"),    p_axg_tpm1,    width = 10, height = 6, dpi = 300)
# ggsave(file.path(outdir, "TPM1_hist_AXP_WB.png"), p_axp_wb_tpm1, width = 10, height = 6, dpi = 300)
# ggsave(file.path(outdir, "TPM1_hist_AXI_WB.png"), p_axi_wb_tpm1, width = 10, height = 6, dpi = 300)
# ggsave(file.path(outdir, "TPM1_hist_AXI_PG.png"), p_axi_pg_tpm1, width = 10, height = 6, dpi = 300)


# 10. Per-individual log2(TPM_A/TPM_B) distribution across genes -------------

## Load sample replicate map
## maps Population + Replicate to the actual leg/ovary sample IDs, so
## individuals are matched correctly across tissues even where leg and ovary
## replicate numbers don't line up 1:1 (e.g. AXI_WB, AXI_PG)

sample_map <- read_excel(
  "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/counts_density_plots/RNAseq_sample_reps.xlsx"
)

sample_map_long <- sample_map %>%
  mutate(Population = if_else(Population == "AXP", "AXP_WB", Population)) %>%
  pivot_longer(cols = c(Sample_leg, Sample_ovary),
               names_to = "Tissue_raw", values_to = "Sample_clean") %>%
  filter(!is.na(Sample_clean)) %>%
  mutate(Tissue = if_else(Tissue_raw == "Sample_leg", "legs", "ovary"),
         Sample_clean = str_replace_all(Sample_clean, "-", ".")) %>%
  select(Population, Replicate, Tissue, Sample_clean)

## Filter to genes with TPM>1
gene_indiv_log2fc <- gene_scatter_df %>%
  filter(tpm_A > 1 | tpm_B > 1) %>%
  mutate(log2FC_indiv = log2((tpm_A + 1) / (tpm_B + 1)))

## Join true replicate number onto each sample
gene_indiv_log2fc <- gene_indiv_log2fc %>%
  left_join(sample_map_long, by = c("Population", "Tissue", "Sample_clean"))

## sanity check, confirm every row got a replicate assigned 
sum(is.na(gene_indiv_log2fc$Replicate))

## Plot function, one figure per population, legs and ovary as panels,
## coloured by replicate so the same colour = the same individual in both
## tissue panels

plot_indiv_log2fc_by_replicate <- function(df, pop_name) {
  df %>%
    filter(Population == pop_name) %>%
    ggplot(aes(x = log2FC_indiv, color = factor(Replicate), group = Sample_clean)) +
    geom_density(linewidth = 0.7) +
    geom_vline(xintercept = 0, color = "grey40", linetype = "dashed") +
    facet_wrap(~ Tissue, scales = "free_y") +
    scale_color_brewer(palette = "Set1", name = "Replicate") +
    labs(x = expression(log[2]("TPM_A / TPM_B")),
         y = "Density of genes",
         title = paste0(pop_name, ": Log2(TPM_A/TPM_B), coloured by replicate")) +
    theme_bw()
}

p_axg_indiv_rep    <- plot_indiv_log2fc_by_replicate(gene_indiv_log2fc, "AXG")
p_axp_wb_indiv_rep <- plot_indiv_log2fc_by_replicate(gene_indiv_log2fc, "AXP_WB")
p_axi_wb_indiv_rep <- plot_indiv_log2fc_by_replicate(gene_indiv_log2fc, "AXI_WB")
p_axi_pg_indiv_rep <- plot_indiv_log2fc_by_replicate(gene_indiv_log2fc, "AXI_PG")

p_axg_indiv_rep
p_axp_wb_indiv_rep
p_axi_wb_indiv_rep
p_axi_pg_indiv_rep


## 10.5 Save 

outdir <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/counts_density_plots"

#ggsave(file.path(outdir, "AXG_indivLog2FC_byReplicate.png"), p_axg_indiv_rep, width = 10, height = 5, dpi = 300)
#ggsave(file.path(outdir, "AXP_WB_indivLog2FC_byReplicate.png"), p_axp_wb_indiv_rep, width = 10, height = 5, dpi = 300)
#ggsave(file.path(outdir, "AXI_WB_indivLog2FC_byReplicate.png"), p_axi_wb_indiv_rep, width = 10, height = 5, dpi = 300)
#ggsave(file.path(outdir, "AXI_PG_indivLog2FC_byReplicate.png"), p_axi_pg_indiv_rep, width = 10, height = 5, dpi = 300)


# 11. Correlate HEB magnitude with overall expression -----------------------------

## Per-OG mean log2TPM across A and B
expr_per_og <- gene_scatter_df %>%
  mutate(mean_log2TPM = (log2TPM_A + log2TPM_B) / 2) %>%
  # calculate mean log2TPM per population x tissue
  group_by(Orthogroup, Population, Tissue) %>%
  summarise(
    mean_log2TPM = mean(mean_log2TPM),
    log2TPM_A    = mean(log2TPM_A),
    log2TPM_B    = mean(log2TPM_B),
    .groups = "drop"
  )

expr_per_og

## Join log2TPM values onto DESeq2 HEB results 
heb_expr <- heb_raw %>%
  left_join(pop_map, by = c("Population" = "deseq2_prefix")) %>%
  inner_join(expr_per_og,
             by = c("OG" = "Orthogroup", "Population.y" = "Population", "Tissue"))

heb_expr
colnames(heb_expr)
table(heb_expr$Population, heb_expr$Tissue) 

## Restrict to significant HEB genes, keep bias direction
sig_ogs_dir <- heb_raw %>%
  filter(!is.na(padj), padj < 0.05) %>%
  mutate(Direction = if_else(log2FoldChange > 0, "A_biased", "B_biased")) %>%
  select(OG, Population, Tissue, Direction) %>%
  distinct()

heb_expr_sig <- heb_expr %>%
  inner_join(sig_ogs_dir, by = c("OG", "Population", "Tissue"))

colnames(heb_expr_sig)
dim(heb_expr_sig) #4129
table(heb_expr_sig$Population.y, heb_expr_sig$Direction) # only significant genes retained

## Helper to format p-values for display
rmat_pval_full <- function(p) {
  if (is.na(p)) return("NA")
  if (p == 0) return("< 2.2e-16") 
  if (p < 0.0001) {
    formatC(p, format = "e", digits = 2)   # e.g. "3.21e-08"
  } else {
    formatC(p, format = "f", digits = 4)   # e.g. "0.0021"
  }
}

## Precompute Spearman stats for all significant HEB genes, per pop x tissue
cor_all <- heb_expr_sig %>%
  group_by(Population.y, Tissue) %>%
  summarise(
    rho = suppressWarnings(cor.test(mean_log2TPM, abs(log2FoldChange), method = "spearman"))$estimate,
    p   = suppressWarnings(cor.test(mean_log2TPM, abs(log2FoldChange), method = "spearman"))$p.value,
    n   = n(),
    .groups = "drop"
  ) %>%
  rowwise() %>%
  mutate(label = paste0("rho = ", round(rho, 2), ", p = ", rmat_pval_full(p), ", n = ", n)) %>%
  ungroup()

print(cor_all)

## Precompute Spearman stats, split by bias direction, per pop x tissue
cor_by_dir <- heb_expr_sig %>%
  group_by(Population.y, Tissue, Direction) %>%
  summarise(
    rho = suppressWarnings(cor.test(mean_log2TPM, abs(log2FoldChange), method = "spearman"))$estimate,
    p   = suppressWarnings(cor.test(mean_log2TPM, abs(log2FoldChange), method = "spearman"))$p.value,
    n   = n(),
    .groups = "drop"
  ) %>%
  rowwise() %>%
  mutate(label = paste0("rho = ", round(rho, 2), ", p = ", rmat_pval_full(p), ", n = ", n)) %>%
  ungroup() %>%
  mutate(label_vjust = if_else(Direction == "A_biased", 1.5, 3))

print(cor_by_dir)

## Correlation between HEB genes and HEB expression levels
p_heb_expr_all <- ggplot(heb_expr_sig, aes(x = mean_log2TPM, y = abs(log2FoldChange))) +
  geom_point(alpha = 0.15, size = 0.6) +
  geom_smooth(method = "lm", color = "red", se = TRUE, linewidth = 0.7) +
  geom_text(data = cor_all, aes(x = -Inf, y = Inf, label = label),
            hjust = -0.1, vjust = 1.5, size = 3, color = "black",
            inherit.aes = FALSE) +
  facet_grid(Tissue ~ Population.y) +
  labs(x = expression("HEB expression level (mean of " * log[2] * "TPM"[A] * " and " * log[2] * "TPM"[B] * ")"),
       y = expression("HEB magnitude (|" * log[2] * "FC|)"),
       title = "HEB magnitude vs HEB expression level") +
  theme_bw()

p_heb_expr_all

## Coloured by HEB direction
p_heb_expr_bydir <- ggplot(heb_expr_sig, aes(x = mean_log2TPM, y = abs(log2FoldChange), color = Direction)) +
  geom_point(alpha = 0.15, size = 0.6) +
  geom_smooth(method = "lm", se = TRUE, linewidth = 0.7) +
  geom_text(data = cor_by_dir, aes(x = -Inf, y = Inf, label = label, color = Direction, vjust = label_vjust),
            hjust = -0.1, size = 3,
            inherit.aes = FALSE, show.legend = FALSE) +
  facet_grid(Tissue ~ Population.y) +
  scale_color_manual(values = c(A_biased = "steelblue", B_biased = "darkorange")) +
  labs(x = expression("HEB expression level (mean of " * log[2] * "TPM"[A] * " and " * log[2] * "TPM"[B] * ")"),
       y = expression("HEB magnitude (|" * log[2] * "FC|)"),
       color = "Bias direction",
       title = "HEB magnitude vs HEB expression level") +
  theme_bw()

p_heb_expr_bydir

## A biased genes only
p_heb_expr_Abiased <- ggplot(heb_expr_sig %>% filter(Direction == "A_biased"),
                             aes(x = mean_log2TPM, y = abs(log2FoldChange))) +
  geom_point(alpha = 0.15, size = 0.6, color = "steelblue") +
  geom_smooth(method = "lm", color = "red", se = TRUE, linewidth = 0.7) +
  geom_text(data = cor_by_dir %>% filter(Direction == "A_biased"),
            aes(x = -Inf, y = Inf, label = label),
            hjust = -0.1, vjust = 1.5, size = 3, color = "black",
            inherit.aes = FALSE) +
  facet_grid(Tissue ~ Population.y) +
  labs(x = expression("HEB expression level (mean of " * log[2] * "TPM"[A] * " and " * log[2] * "TPM"[B] * ")"),
       y = expression("HEB magnitude (|" * log[2] * "FC|)"),
       title = "A-biased gene magnitude vs HEB expression level") +
  theme_bw()

p_heb_expr_Abiased

## B biased genes only
p_heb_expr_Bbiased <- ggplot(heb_expr_sig %>% filter(Direction == "B_biased"),
                             aes(x = mean_log2TPM, y = abs(log2FoldChange))) +
  geom_point(alpha = 0.15, size = 0.6, color = "darkorange") +
  geom_smooth(method = "lm", color = "red", se = TRUE, linewidth = 0.7) +
  geom_text(data = cor_by_dir %>% filter(Direction == "B_biased"),
            aes(x = -Inf, y = Inf, label = label),
            hjust = -0.1, vjust = 1.5, size = 3, color = "black",
            inherit.aes = FALSE) +
  facet_grid(Tissue ~ Population.y) +
  labs(x = expression("HEB expression level (mean of " * log[2] * "TPM"[A] * " and " * log[2] * "TPM"[B] * ")"),
       y = expression("HEB magnitude (|" * log[2] * "FC|)"),
       title = "B-biased gene magnitude vs HEB expression level") +
  theme_bw()

p_heb_expr_Bbiased


## Save
outdir <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/counts_density_plots"

ggsave(file.path(outdir, "HEBmag_vs_HEBexpression_allgenes.png"), p_heb_expr_all, width = 12, height = 7, dpi = 300)
ggsave(file.path(outdir, "HEBmag_vs_HEBexpression_byDirection.png"), p_heb_expr_bydir, width = 12, height = 7, dpi = 300)
ggsave(file.path(outdir, "HEBmag_vs_HEBexpression_Abiased.png"), p_heb_expr_Abiased, width = 12, height = 7, dpi = 300)
ggsave(file.path(outdir, "HEBmag_vs_HEBexpression_Bbiased.png"), p_heb_expr_Bbiased, width = 12, height = 7, dpi = 300)

write_tsv(cor_all,    file.path(outdir, "correlation_HEBmag_vs_expression_allgenes.tsv"))
write_tsv(cor_by_dir, file.path(outdir, "correlation_HEBmag_vs_expression_byDirection.tsv"))



# HEB log2FC vs expression of all genes -----------------------------------

## Precompute Spearman stats, all tested genes (no significance filter), per pop x tissue
cor_all_genes <- heb_expr_tagged %>%
  group_by(Population.y, Tissue) %>%
  summarise(
    rho    = suppressWarnings(cor.test(mean_log2TPM, abs(log2FoldChange), method = "spearman"))$estimate,
    p      = suppressWarnings(cor.test(mean_log2TPM, abs(log2FoldChange), method = "spearman"))$p.value,
    n      = n(),
    n_heb  = sum(HEB_status == "Significant HEB"),
    .groups = "drop"
  ) %>%
  rowwise() %>%
  mutate(label = paste0("rho = ", round(rho, 2), ", p = ", rmat_pval_full(p),
                        "\nn total = ", n, ", n HEB = ", n_heb)) %>%
  ungroup()

print(cor_all_genes)

## Tag each gene as significant HEB or not, for coloring

heb_expr_tagged <- heb_expr %>%
  mutate(HEB_status = if_else(!is.na(padj) & padj < 0.05, "Significant HEB", "Not significant"))

## HEB magnitude vs expression, all tested genes, coloured by significance -
p_heb_expr_alltested <- ggplot(heb_expr_tagged, aes(x = mean_log2TPM, y = abs(log2FoldChange), color = HEB_status)) +
  geom_point(alpha = 0.15, size = 0.5) +
  geom_smooth(method = "lm", color = "red", se = TRUE, linewidth = 0.7) +
  geom_text(data = cor_all_genes, aes(x = -Inf, y = Inf, label = label),
            hjust = -0.1, vjust = 1.3, size = 3, color = "black",
            inherit.aes = FALSE) +
  facet_grid(Tissue ~ Population.y) +
  scale_color_manual(values = c("Significant HEB" = "firebrick", "Not significant" = "grey70")) +
  labs(x = expression("Overall expression level (average of A and B subgenome " * log[2] * "TPM)"),
       y = expression("HEB magnitude (|" * log[2] * "FC|)"),
       color = "HEB status",
       title = "HEB magnitude vs overall subgenome expression level") +
  theme_bw()

p_heb_expr_alltested

## Save
outdir <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/counts_density_plots"

ggsave(file.path(outdir, "HEBmag_vs_subgenome_expression.png"), p_heb_expr_alltested, width = 14, height = 7, dpi = 300)
write_tsv(cor_all_genes, file.path(outdir, "correlation_HEBmag_vs_subgenome_expression.tsv"))



## Tag each gene as significant HEB or not, for coloring ---------------------

heb_expr_basemean_tagged <- heb_expr_basemean %>%
  mutate(HEB_status = if_else(!is.na(padj) & padj < 0.05, "Significant HEB", "Not significant"))

## Precompute Spearman stats, all tested genes, plus counts of HEB vs total --

cor_basemean <- heb_expr_basemean_tagged %>%
  group_by(Population.y, Tissue) %>%
  summarise(
    rho   = suppressWarnings(cor.test(log2_baseMean, abs(log2FoldChange), method = "spearman"))$estimate,
    p     = suppressWarnings(cor.test(log2_baseMean, abs(log2FoldChange), method = "spearman"))$p.value,
    n     = n(),
    n_heb = sum(HEB_status == "Significant HEB"),
    .groups = "drop"
  ) %>%
  rowwise() %>%
  mutate(label = paste0("rho = ", round(rho, 2), ", p = ", rmat_pval_full(p),
                        "\nn total = ", n, ", n HEB = ", n_heb)) %>%
  ungroup()

print(cor_basemean)

## HEB magnitude vs DESeq2-normalized expression, coloured by significance ---

p_heb_basemean <- ggplot(heb_expr_basemean_tagged, aes(x = log2_baseMean, y = abs(log2FoldChange), color = HEB_status)) +
  geom_point(alpha = 0.15, size = 0.5) +
  geom_smooth(aes(group = 1), method = "lm", color = "black", se = TRUE, linewidth = 0.7) +
  geom_text(data = cor_basemean, aes(x = -Inf, y = Inf, label = label),
            hjust = -0.1, vjust = 1.3, size = 3, color = "black",
            inherit.aes = FALSE) +
  facet_grid(Tissue ~ Population.y) +
  scale_color_manual(values = c("Significant HEB" = "firebrick", "Not significant" = "grey70")) +
  labs(x = expression(log[2]("DESeq2 baseMean + 1")),
       y = expression("HEB magnitude (|" * log[2] * "FC|)"),
       color = "HEB status",
       title = "HEB magnitude vs DESeq2-normalized expression level") +
  theme_bw()

p_heb_basemean








