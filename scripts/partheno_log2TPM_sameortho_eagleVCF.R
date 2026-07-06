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
library(rstatix) 
library(ggstatsplot)
library(patchwork)

setwd("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC")


# Load TPM df of Acanthoxyla -----------------------------------------------------------

# Function to load and clean TPM df
load_tpm <- function(path, genome){
  
  # read df
  df <- read_delim(file = path, delim = "\t") %>% 
    as.data.frame() %>% 
    mutate(Chr = map_chr(str_split(Chr, ";"), 1))
  
  # load sample names
  sample_cols <- setdiff(colnames(df), c("Geneid", "Chr", "Length"))
  
  # add genome label to sample columns
  df %>% rename_with(~paste0(genome, ".", .x), all_of(sample_cols)) %>% 
    select(Geneid, Chr, starts_with(genome))
}


# Load TPM tables
TPM_DIR <- "/nesi/nobackup/ga02470/rnaseq_map/counts_eagleVCF/raw_counts"

tpm_axg_A1    <- load_tpm(file.path(TPM_DIR, "axg_A1_eagleVCF_gene_counts_tpm.txt"),    "axg_A1")
tpm_axg_B     <- load_tpm(file.path(TPM_DIR, "axg_B_eagleVCF_gene_counts_tpm.txt"),     "axg_B")

tpm_axp_A1    <- load_tpm(file.path(TPM_DIR, "axp_A1_eagleVCF_gene_counts_tpm.txt"),    "axp_A1")
tpm_axp_B     <- load_tpm(file.path(TPM_DIR, "axp_B_eagleVCF_gene_counts_tpm.txt"),     "axp_B")

tpm_axi_WB_A  <- load_tpm(file.path(TPM_DIR, "axi_WB_A_eagleVCF_gene_counts_tpm.txt"),  "axi_WB_A")
tpm_axi_WB_B1 <- load_tpm(file.path(TPM_DIR, "axi_WB_B1_eagleVCF_gene_counts_tpm.txt"), "axi_WB_B1")

tpm_axi_PG_A  <- load_tpm(file.path(TPM_DIR, "axi_PG_A_eagleVCF_gene_counts_tpm.txt"),  "axi_PG_A")
tpm_axi_PG_B1 <- load_tpm(file.path(TPM_DIR, "axi_PG_B1_eagleVCF_gene_counts_tpm.txt"), "axi_PG_B1")

tpm_axx_A1    <- load_tpm(file.path(TPM_DIR, "axx_A1_eagleVCF_gene_counts_tpm.txt"),    "axx_A1")
tpm_axx_A3    <- load_tpm(file.path(TPM_DIR, "axx_A3_eagleVCF_gene_counts_tpm.txt"),    "axx_A3")

tpm_axpMK_A1    <- load_tpm(file.path(TPM_DIR, "axp_mk_A1_eagle_gene_counts_tpm.txt"), "axpMK_A1")
tpm_axpMK_A3    <- load_tpm(file.path(TPM_DIR, "axp_mk_A3_eagle_gene_counts_tpm.txt"), "axpMK_A3")



# Quick check
dim(tpm_axg_A1)
head(tpm_axg_A1)

colnames(tpm_axi_WB_A) 
colnames(tpm_axi_PG_A)
colnames(tpm_axg_A1) 
colnames(tpm_axp_A1) 
colnames(tpm_axx_A1) 
colnames(tpm_axpMK_A1) 

# Clean colnames
clean_colnames <- function(df) {
  colnames(df) <- colnames(df) %>%
    str_replace_all("\\.", "-") %>% # replace dots with hyphens
    str_remove("^.*?(?=[A-Z]{3}-[A-Z]{2}-[A-Z]-\\d)")  %>% # remove prefix up to sample name
    str_remove("-[A-Z0-9]+-ref$") # remove trailing hap.ref suffix
  df
}

tpm_axg_A1    <- clean_colnames(tpm_axg_A1)
tpm_axg_B     <- clean_colnames(tpm_axg_B)
tpm_axp_A1    <- clean_colnames(tpm_axp_A1)
tpm_axp_B     <- clean_colnames(tpm_axp_B)
tpm_axi_WB_A  <- clean_colnames(tpm_axi_WB_A)
tpm_axi_WB_B1 <- clean_colnames(tpm_axi_WB_B1)
tpm_axi_PG_A  <- clean_colnames(tpm_axi_PG_A)
tpm_axi_PG_B1 <- clean_colnames(tpm_axi_PG_B1)
tpm_axx_A1    <- clean_colnames(tpm_axx_A1)
tpm_axx_A3    <- clean_colnames(tpm_axx_A3)
tpm_axpMK_A1    <- clean_colnames(tpm_axpMK_A1)
tpm_axpMK_A3    <- clean_colnames(tpm_axpMK_A3)


# Fix the col names in axx
colnames(tpm_axx_A1) <- colnames(tpm_axx_A1) %>% str_remove("-A1-ref-ref-bam$")
colnames(tpm_axx_A3) <- colnames(tpm_axx_A3) %>% str_remove("-A3-ref-ref-bam$")
colnames(tpm_axx_A1)

# Save cleaned TPM df
CLEAN_DIR <- "/nesi/nobackup/ga02470/rnaseq_map/counts_eagleVCF/clean_counts"
#dir.create(CLEAN_DIR, showWarnings = FALSE, recursive = TRUE)
#write_tsv(tpm_axg_A1,    file.path(CLEAN_DIR, "axg_A1_eagleVCF_tpm_clean.txt"))
#write_tsv(tpm_axg_B,     file.path(CLEAN_DIR, "axg_B_eagleVCF_tpm_clean.txt"))
#write_tsv(tpm_axp_A1,    file.path(CLEAN_DIR, "axp_A1_eagleVCF_tpm_clean.txt"))
#write_tsv(tpm_axp_B,     file.path(CLEAN_DIR, "axp_B_eagleVCF_tpm_clean.txt"))
#write_tsv(tpm_axi_WB_A,  file.path(CLEAN_DIR, "axi_WB_A_eagleVCF_tpm_clean.txt"))
#write_tsv(tpm_axi_WB_B1, file.path(CLEAN_DIR, "axi_WB_B1_eagleVCF_tpm_clean.txt"))
#write_tsv(tpm_axi_PG_A,  file.path(CLEAN_DIR, "axi_PG_A_eagleVCF_tpm_clean.txt"))
#write_tsv(tpm_axi_PG_B1, file.path(CLEAN_DIR, "axi_PG_B1_eagleVCF_tpm_clean.txt"))
#write_tsv(tpm_axx_A1,    file.path(CLEAN_DIR, "axx_A1_eagleVCF_tpm_clean.txt"))
#write_tsv(tpm_axx_A3,    file.path(CLEAN_DIR, "axx_A3_eagleVCF_tpm_clean.txt"))
#write_tsv(tpm_axpMK_A1, file.path(CLEAN_DIR, "axpMK_A1_eagleVCF_tpm_clean.txt"))
#write_tsv(tpm_axpMK_A3, file.path(CLEAN_DIR, "axpMK_A3_eagleVCF_tpm_clean.txt"))
#cat("Saved all clean TPM files to", CLEAN_DIR, "\n")


# Define sample columns ---------------------------------------------------

# axg
axg_A1_L <- grep("AXG-AB-L", colnames(tpm_axg_A1), value = TRUE)
axg_A1_O <- grep("AXG-AB-O", colnames(tpm_axg_A1), value = TRUE)
axg_B_L  <- grep("AXG-AB-L", colnames(tpm_axg_B),  value = TRUE)
axg_B_O  <- grep("AXG-AB-O", colnames(tpm_axg_B),  value = TRUE)

# axp
axp_A1_WB_L <- grep("AXP-WB-L", colnames(tpm_axp_A1), value = TRUE)
axp_A1_WB_O <- grep("AXP-WB-O", colnames(tpm_axp_A1), value = TRUE)
axp_B_WB_L  <- grep("AXP-WB-L", colnames(tpm_axp_B),  value = TRUE)
axp_B_WB_O  <- grep("AXP-WB-O", colnames(tpm_axp_B),  value = TRUE)

# axi_WB
axi_WB_A_L  <- grep("AXI-WB-L", colnames(tpm_axi_WB_A),  value = TRUE)
axi_WB_A_O  <- grep("AXI-WB-O", colnames(tpm_axi_WB_A),  value = TRUE)
axi_WB_B1_L <- grep("AXI-WB-L", colnames(tpm_axi_WB_B1), value = TRUE)
axi_WB_B1_O <- grep("AXI-WB-O", colnames(tpm_axi_WB_B1), value = TRUE)

# axi_PG
axi_PG_A_L  <- grep("AXI-PG-L", colnames(tpm_axi_PG_A),  value = TRUE)
axi_PG_A_O  <- grep("AXI-PG-O", colnames(tpm_axi_PG_A),  value = TRUE)
axi_PG_B1_L <- grep("AXI-PG-L", colnames(tpm_axi_PG_B1), value = TRUE)
axi_PG_B1_O <- grep("AXI-PG-O", colnames(tpm_axi_PG_B1), value = TRUE)

# axx — TA, AB, WB only (no BG population)
axx_A1_TA_L <- grep("AXX-TA-L", colnames(tpm_axx_A1), value = TRUE)
axx_A1_TA_O <- grep("AXX-TA-O", colnames(tpm_axx_A1), value = TRUE)
axx_A1_AB_L <- grep("AXX-AB-L", colnames(tpm_axx_A1), value = TRUE)
axx_A1_AB_O <- grep("AXX-AB-O", colnames(tpm_axx_A1), value = TRUE)
axx_A1_WB_L <- grep("AXX-WB-L", colnames(tpm_axx_A1), value = TRUE)
axx_A1_WB_O <- grep("AXX-WB-O", colnames(tpm_axx_A1), value = TRUE)

axx_A3_TA_L <- grep("AXX-TA-L", colnames(tpm_axx_A3), value = TRUE)
axx_A3_TA_O <- grep("AXX-TA-O", colnames(tpm_axx_A3), value = TRUE)
axx_A3_AB_L <- grep("AXX-AB-L", colnames(tpm_axx_A3), value = TRUE)
axx_A3_AB_O <- grep("AXX-AB-O", colnames(tpm_axx_A3), value = TRUE)
axx_A3_WB_L <- grep("AXX-WB-L", colnames(tpm_axx_A3), value = TRUE)
axx_A3_WB_O <- grep("AXX-WB-O", colnames(tpm_axx_A3), value = TRUE)

# axp_mk
axp_A1_MK_L <- grep("AXP-MK-L", colnames(tpm_axpMK_A1), value = TRUE)
axp_A1_MK_O <- grep("AXP-MK-O", colnames(tpm_axpMK_A1), value = TRUE)
axp_A3_MK_L <- grep("AXP-MK-L", colnames(tpm_axpMK_A3), value = TRUE)
axp_A3_MK_O <- grep("AXP-MK-O", colnames(tpm_axpMK_A3), value = TRUE)


# Filter genes with TPM>1 in min replicates -------------------------------

# Function to filter 
filter_genes <- function(df, L_cols, O_cols){
  min_reps <- function(cols) ifelse(length(cols) >= 4, 3, 2)
  df %>% 
    filter(
      rowSums(across(all_of(L_cols)) > 1, na.rm = T) >= min_reps(L_cols),
      rowSums(across(all_of(O_cols)) > 1, na.rm = T) >= min_reps(O_cols)
    )
}

axg_A1_filt    <- filter_genes(tpm_axg_A1,    axg_A1_L,    axg_A1_O)
axg_B_filt     <- filter_genes(tpm_axg_B,     axg_B_L,     axg_B_O)

axp_A1_WB_filt <- filter_genes(tpm_axp_A1,    axp_A1_WB_L, axp_A1_WB_O)
axp_B_WB_filt  <- filter_genes(tpm_axp_B,     axp_B_WB_L,  axp_B_WB_O)

axi_WB_A_filt  <- filter_genes(tpm_axi_WB_A,  axi_WB_A_L,  axi_WB_A_O)
axi_WB_B1_filt <- filter_genes(tpm_axi_WB_B1, axi_WB_B1_L, axi_WB_B1_O)
axi_PG_A_filt  <- filter_genes(tpm_axi_PG_A,  axi_PG_A_L,  axi_PG_A_O)
axi_PG_B1_filt <- filter_genes(tpm_axi_PG_B1, axi_PG_B1_L, axi_PG_B1_O)

axx_A1_TA_filt <- filter_genes(tpm_axx_A1,    axx_A1_TA_L, axx_A1_TA_O)
axx_A1_AB_filt <- filter_genes(tpm_axx_A1,    axx_A1_AB_L, axx_A1_AB_O)
axx_A1_WB_filt <- filter_genes(tpm_axx_A1,    axx_A1_WB_L, axx_A1_WB_O)
axx_A3_TA_filt <- filter_genes(tpm_axx_A3,    axx_A3_TA_L, axx_A3_TA_O)
axx_A3_AB_filt <- filter_genes(tpm_axx_A3,    axx_A3_AB_L, axx_A3_AB_O)
axx_A3_WB_filt <- filter_genes(tpm_axx_A3,    axx_A3_WB_L, axx_A3_WB_O)

axp_A1_MK_filt <- filter_genes(tpm_axpMK_A1, axp_A1_MK_L, axp_A1_MK_L)
axp_A3_MK_filt <- filter_genes(tpm_axpMK_A3, axp_A3_MK_L, axp_A3_MK_L)


# Gene count summary after filtering
gene_counts <- function(raw, filt, name) {
  tibble(
    dataset  = name,
    n_raw    = nrow(raw),
    n_filt   = nrow(filt),
    n_removed = n_raw - n_filt,
    pct_kept = round(n_filt / n_raw * 100, 1)
  )
}

gene_count_summary <- bind_rows(
  gene_counts(tpm_axg_A1,    axg_A1_filt,    "axg_A1"),
  gene_counts(tpm_axg_B,     axg_B_filt,     "axg_B"),
  gene_counts(tpm_axp_A1,    axp_A1_WB_filt, "axp_A1_WB"),
  gene_counts(tpm_axp_B,     axp_B_WB_filt,  "axp_B_WB"),
  gene_counts(tpm_axi_WB_A,  axi_WB_A_filt,  "axi_WB_A"),
  gene_counts(tpm_axi_WB_B1, axi_WB_B1_filt, "axi_WB_B1"),
  gene_counts(tpm_axi_PG_A,  axi_PG_A_filt,  "axi_PG_A"),
  gene_counts(tpm_axi_PG_B1, axi_PG_B1_filt, "axi_PG_B1"),
  gene_counts(tpm_axx_A1,    axx_A1_TA_filt, "axx_A1_TA"),
  gene_counts(tpm_axx_A1,    axx_A1_AB_filt, "axx_A1_AB"),
  gene_counts(tpm_axx_A1,    axx_A1_WB_filt, "axx_A1_WB"),
  gene_counts(tpm_axx_A3,    axx_A3_TA_filt, "axx_A3_TA"),
  gene_counts(tpm_axx_A3,    axx_A3_AB_filt, "axx_A3_AB"),
  gene_counts(tpm_axx_A3,    axx_A3_WB_filt, "axx_A3_WB"),
  gene_counts(tpm_axpMK_A1,    axp_A1_MK_filt, "axpMK_A1_MK"),
  gene_counts(tpm_axpMK_A3,    axp_A3_MK_filt, "axpMK_A3_MK")
)

print(gene_count_summary)



# Average TPM across replicates -------------------------------------------------------------

# Function to average TPM
avg_tpm <- function(df, L_cols, O_cols) {
  df %>%
    mutate(
      avg_L = rowMeans(select(., all_of(L_cols)), na.rm = TRUE),
      avg_O = rowMeans(select(., all_of(O_cols)), na.rm = TRUE)
    ) %>%
    select(Geneid, Chr, avg_L, avg_O)
}

axg_A1_avg    <- avg_tpm(axg_A1_filt,    axg_A1_L,    axg_A1_O)
axg_B_avg     <- avg_tpm(axg_B_filt,     axg_B_L,     axg_B_O)

axp_A1_WB_avg <- avg_tpm(axp_A1_WB_filt, axp_A1_WB_L, axp_A1_WB_O)
axp_B_WB_avg  <- avg_tpm(axp_B_WB_filt,  axp_B_WB_L,  axp_B_WB_O)

axi_WB_A_avg  <- avg_tpm(axi_WB_A_filt,  axi_WB_A_L,  axi_WB_A_O)
axi_WB_B1_avg <- avg_tpm(axi_WB_B1_filt, axi_WB_B1_L, axi_WB_B1_O)
axi_PG_A_avg  <- avg_tpm(axi_PG_A_filt,  axi_PG_A_L,  axi_PG_A_O)
axi_PG_B1_avg <- avg_tpm(axi_PG_B1_filt, axi_PG_B1_L, axi_PG_B1_O)

axx_A1_TA_avg <- avg_tpm(axx_A1_TA_filt, axx_A1_TA_L, axx_A1_TA_O)
axx_A1_AB_avg <- avg_tpm(axx_A1_AB_filt, axx_A1_AB_L, axx_A1_AB_O)
axx_A1_WB_avg <- avg_tpm(axx_A1_WB_filt, axx_A1_WB_L, axx_A1_WB_O)
axx_A3_TA_avg <- avg_tpm(axx_A3_TA_filt, axx_A3_TA_L, axx_A3_TA_O)
axx_A3_AB_avg <- avg_tpm(axx_A3_AB_filt, axx_A3_AB_L, axx_A3_AB_O)
axx_A3_WB_avg <- avg_tpm(axx_A3_WB_filt, axx_A3_WB_L, axx_A3_WB_O)

axp_A1_MK_avg <- avg_tpm(axp_A1_MK_filt, axp_A1_MK_L, axp_A1_MK_O)
axp_A3_MK_avg <- avg_tpm(axp_A3_MK_filt, axp_A3_MK_L, axp_A3_MK_O)


# Summarize TPM results
summary_avg_tpm <- bind_rows(
  axg_A1    = axg_A1_avg,
  axg_B     = axg_B_avg,
  axp_A1_WB = axp_A1_WB_avg, axp_B_WB  = axp_B_WB_avg,
  axi_WB_A  = axi_WB_A_avg,  axi_WB_B1 = axi_WB_B1_avg,
  axi_PG_A  = axi_PG_A_avg,  axi_PG_B1 = axi_PG_B1_avg,
  axx_A1_TA = axx_A1_TA_avg, axx_A3_TA = axx_A3_TA_avg,
  axx_A1_AB = axx_A1_AB_avg, axx_A3_AB = axx_A3_AB_avg,
  axx_A1_WB = axx_A1_WB_avg, axx_A3_WB = axx_A3_WB_avg,
  axp_A1_MK = axp_A1_MK_avg, axp_A3_MK = axp_A3_MK_avg,
  .id = "dataset"
) %>%
  pivot_longer(cols = c(avg_L, avg_O), names_to = "tissue", values_to = "avg_TPM") %>%
  mutate(tissue = recode(tissue, avg_L = "leg", avg_O = "ovary")) %>%
  group_by(dataset, tissue) %>%
  summarise(
    mean_TPM   = mean(avg_TPM,   na.rm = TRUE),
    median_TPM = median(avg_TPM, na.rm = TRUE),
    n_genes    = n(),
    .groups    = "drop"
  )

print(summary_avg_tpm)


# Calculate log2(TPM+1) ---------------------------------------------------

log2_avg <- function(df){
  df %>% 
    mutate(log2_L = log2(avg_L + 1), 
           log2_O = log2(avg_O + 1))
}

axg_A1_log2    <- log2_avg(axg_A1_avg)
axg_B_log2     <- log2_avg(axg_B_avg)

axp_A1_WB_log2 <- log2_avg(axp_A1_WB_avg)
axp_B_WB_log2  <- log2_avg(axp_B_WB_avg)

axi_WB_A_log2  <- log2_avg(axi_WB_A_avg)
axi_WB_B1_log2 <- log2_avg(axi_WB_B1_avg)
axi_PG_A_log2  <- log2_avg(axi_PG_A_avg)
axi_PG_B1_log2 <- log2_avg(axi_PG_B1_avg)

axx_A1_TA_log2 <- log2_avg(axx_A1_TA_avg)
axx_A1_AB_log2 <- log2_avg(axx_A1_AB_avg)
axx_A1_WB_log2 <- log2_avg(axx_A1_WB_avg)
axx_A3_TA_log2 <- log2_avg(axx_A3_TA_avg)
axx_A3_AB_log2 <- log2_avg(axx_A3_AB_avg)
axx_A3_WB_log2 <- log2_avg(axx_A3_WB_avg)

axp_A1_MK_log2 <- log2_avg(axp_A1_MK_avg)
axp_A3_MK_log2  <- log2_avg(axp_A3_MK_avg)


# Subset to common orthologs between AXG, AXP, AXI ------------------------

# Load orthogroups
ogs <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/orthofinder/results/Results_May02/Orthogroups/SCO_axg_axp_axi_allhaps.tsv",
                  delim = "\t") %>%
  as.data.frame() %>%
  mutate(across(-Orthogroup, ~str_remove(.x, "\\.t\\d+$")))

dim(ogs) #8808

# Function to subset df to orthogroups
subset_ortho <- function(df, ogs, col) {
  ogs %>%
    select(Orthogroup, all_of(col)) %>%
    dplyr::rename(Geneid = all_of(col)) %>%
    inner_join(df, by = "Geneid")
}


# Subset to those common orthogroups
axg_A1_ortho    <- subset_ortho(axg_A1_log2,    ogs, "axg_A1")
axg_B_ortho     <- subset_ortho(axg_B_log2,     ogs, "axg_A3_B")
axp_A1_MK_ortho <- subset_ortho(axp_A1_MK_log2, ogs, "axp_A1")
axp_A1_WB_ortho <- subset_ortho(axp_A1_WB_log2, ogs, "axp_A1")
axp_B_MK_ortho  <- subset_ortho(axp_B_MK_log2,  ogs, "axp_B")
axp_B_WB_ortho  <- subset_ortho(axp_B_WB_log2,  ogs, "axp_B")
axi_WB_A_ortho  <- subset_ortho(axi_WB_A_log2,  ogs, "axi_A")
axi_WB_B1_ortho <- subset_ortho(axi_WB_B1_log2, ogs, "axi_B1")
axi_PG_A_ortho  <- subset_ortho(axi_PG_A_log2,  ogs, "axi_A")
axi_PG_B1_ortho <- subset_ortho(axi_PG_B1_log2, ogs, "axi_B1")


# Subset to GLOBAL shared set across all lineages

shared_global <- Reduce(intersect, list(
  axg_A1_ortho$Orthogroup,
  axg_B_ortho$Orthogroup,
  axp_A1_MK_ortho$Orthogroup,
  axp_A1_WB_ortho$Orthogroup,
  axp_B_MK_ortho$Orthogroup,
  axp_B_WB_ortho$Orthogroup,
  axi_WB_A_ortho$Orthogroup,
  axi_WB_B1_ortho$Orthogroup,
  axi_PG_A_ortho$Orthogroup,
  axi_PG_B1_ortho$Orthogroup
))
message("Global shared orthogroups across AXG + AXP + AXI: ", length(shared_global)) #949

axg_A1_ortho_global    <- axg_A1_ortho    %>% filter(Orthogroup %in% shared_global)
axg_B_ortho_global     <- axg_B_ortho     %>% filter(Orthogroup %in% shared_global)
axp_A1_MK_ortho_global <- axp_A1_MK_ortho %>% filter(Orthogroup %in% shared_global)
axp_A1_WB_ortho_global <- axp_A1_WB_ortho %>% filter(Orthogroup %in% shared_global)
axp_B_MK_ortho_global  <- axp_B_MK_ortho  %>% filter(Orthogroup %in% shared_global)
axp_B_WB_ortho_global  <- axp_B_WB_ortho  %>% filter(Orthogroup %in% shared_global)
axi_WB_A_ortho_global  <- axi_WB_A_ortho  %>% filter(Orthogroup %in% shared_global)
axi_WB_B1_ortho_global <- axi_WB_B1_ortho %>% filter(Orthogroup %in% shared_global)
axi_PG_A_ortho_global  <- axi_PG_A_ortho  %>% filter(Orthogroup %in% shared_global)
axi_PG_B1_ortho_global <- axi_PG_B1_ortho %>% filter(Orthogroup %in% shared_global)


# Plot using global shared orthologs --------------------------------------

to_long <- function(df, lineage_val, subgenome_val) {
  df %>%
    select(Orthogroup, Geneid, log2_L, log2_O) %>%
    pivot_longer(
      cols      = c(log2_L, log2_O),
      names_to  = "tissue",
      values_to = "log2TPM"
    ) %>%
    mutate(
      tissue    = recode(tissue, "log2_L" = "Leg", "log2_O" = "Ovary"),
      lineage   = lineage_val,
      subgenome = subgenome_val,
      group     = paste(lineage_val, subgenome_val, sep = "_")
    )
}

all_ortho_TPM_long <- bind_rows(
  to_long(axg_A1_ortho_global,    "AXG",    "A1"),
  to_long(axg_B_ortho_global,     "AXG",    "B"),
  to_long(axp_A1_MK_ortho_global, "AXP_MK", "A1"),
  to_long(axp_B_MK_ortho_global,  "AXP_MK", "B"),
  to_long(axp_A1_WB_ortho_global, "AXP_WB", "A1"),
  to_long(axp_B_WB_ortho_global,  "AXP_WB", "B"),
  to_long(axi_WB_A_ortho_global,  "AXI_WB", "A"),
  to_long(axi_WB_B1_ortho_global, "AXI_WB", "B1"),
  to_long(axi_PG_A_ortho_global,  "AXI_PG", "A"),
  to_long(axi_PG_B1_ortho_global, "AXI_PG", "B1")
)

axg_long  <- all_ortho_TPM_long %>% filter(grepl("^AXG", lineage ))
axp_long  <- all_ortho_TPM_long %>% filter(grepl("^AXP", lineage ))
axi_long  <- all_ortho_TPM_long %>% filter(grepl("^AXI", lineage ))
axg_axp_axi_long <- bind_rows(axg_long, axp_long, axi_long)

hap_colours_group <- c(
  "AXG_A1"    = "#4A7BB7", "AXG_B"     = "#D76C6C",
  "AXP_MK_A1" = "#4A7BB7", "AXP_MK_B"  = "#D76C6C",
  "AXP_WB_A1" = "#4A7BB7", "AXP_WB_B"  = "#D76C6C",
  "AXI_WB_A"  = "#4A7BB7", "AXI_WB_B1" = "#D76C6C",
  "AXI_PG_A"  = "#4A7BB7", "AXI_PG_B1" = "#D76C6C"
)

comparisons_axg_axp_axi <- list(
  c("AXG_A1",    "AXG_B"),
  c("AXP_MK_A1", "AXP_MK_B"),
  c("AXP_WB_A1", "AXP_WB_B"),
  c("AXI_WB_A",  "AXI_WB_B1"),
  c("AXI_PG_A",  "AXI_PG_B1")
)

# Stats
stats_axg_axp_axi <- axg_axp_axi_long %>%
  group_by(tissue, lineage ) %>%
  group_modify(~ {
    wt <- wilcox_test(.x, log2TPM ~ subgenome, exact = FALSE)
    ef <- wilcox_effsize(.x, log2TPM ~ subgenome)
    bind_cols(wt, ef %>% select(effsize, magnitude))
  }) %>%
  ungroup() %>%
  group_by(tissue) %>%
  mutate(p_adj = p.adjust(p, method = "BH")) %>%
  ungroup() %>%
  mutate(label = paste0("Padj=", formatC(p_adj, format = "e", digits = 2),
                        "\nr=", round(effsize, 2)))

stats_axg_axp_axi

#write.table(stats_axg_axp_axi,
 #           "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/2_log2TPM_plots/stats_axg_axp_axi_eagleVCF_commonOrtho.tsv",
 #           sep = "\t", row.names = FALSE, quote = FALSE)


# Plot function

make_axg_axp_axi_plot <- function(tissue_val) {
  dat <- axg_axp_axi_long %>% filter(tissue == tissue_val)
  
  stats_tissue <- stats_axg_axp_axi %>%
    filter(tissue == tissue_val) %>%
    mutate(lineage = factor(lineage,
                            levels = c("AXG", "AXP_MK", "AXP_WB", "AXI_WB", "AXI_PG"))) %>%
    arrange(lineage)
  
  labels      <- stats_tissue$label
  y_max       <- max(dat$log2TPM, na.rm = TRUE)
  n_comp      <- length(comparisons_axg_axp_axi)
  y_positions <- rep(y_max + 2, n_comp)
  
  ggbetweenstats(
    data                 = dat,
    x                    = group,
    y                    = log2TPM,
    type                 = "nonparametric",
    p.adjust.method      = "BH",
    pairwise.comparisons = FALSE,
    pairwise.display     = "none",
    bf.message           = FALSE,
    results.subtitle     = FALSE,
    caption              = NULL,
    xlab                 = NULL,
    ylab                 = "log2(TPM+1)",
    title                = paste("Eagle_VCF (common orthologs) -", tissue_val),
    ggtheme              = theme_classic(base_size = 12)
  ) +
    scale_color_manual(values = hap_colours_group,
                       aesthetics = c("colour", "fill")) +
    geom_signif(
      comparisons      = comparisons_axg_axp_axi,
      annotations      = labels,
      y_position       = y_positions,
      map_signif_level = FALSE,
      tip_length       = 0.02,
      textsize         = 2.5
    ) +
    coord_cartesian(ylim = c(0, y_max + 6))
}

plot_leg   <- make_axg_axp_axi_plot("Leg")
plot_ovary <- make_axg_axp_axi_plot("Ovary")

plot_leg
plot_ovary

ggsave(file.path("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/2_log2TPM_plots", "eagleVCF_leg_commonOrtho.pdf"),
       plot_leg,   width = 14, height = 7)
ggsave(file.path("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/2_log2TPM_plots", "eagleVCF_ovary_commonOrtho.pdf"),
       plot_ovary, width = 14, height = 7)



# Subset to common ortho removing AXP_MK ------------------------------

shared_global_2 <- Reduce(intersect, list(
  axg_A1_ortho$Orthogroup,
  axg_B_ortho$Orthogroup,
  axp_A1_WB_ortho$Orthogroup,
  axp_B_WB_ortho$Orthogroup,
  axi_WB_A_ortho$Orthogroup,
  axi_WB_B1_ortho$Orthogroup,
  axi_PG_A_ortho$Orthogroup,
  axi_PG_B1_ortho$Orthogroup
))
message("Global shared orthogroups across AXG + AXP + AXI: ", length(shared_global_2)) #2961

axg_A1_ortho_global_2    <- axg_A1_ortho    %>% filter(Orthogroup %in% shared_global_2)
axg_B_ortho_global_2     <- axg_B_ortho     %>% filter(Orthogroup %in% shared_global_2)
axp_A1_WB_ortho_global_2 <- axp_A1_WB_ortho %>% filter(Orthogroup %in% shared_global_2)
axp_B_WB_ortho_global_2  <- axp_B_WB_ortho  %>% filter(Orthogroup %in% shared_global_2)
axi_WB_A_ortho_global_2  <- axi_WB_A_ortho  %>% filter(Orthogroup %in% shared_global_2)
axi_WB_B1_ortho_global_2 <- axi_WB_B1_ortho %>% filter(Orthogroup %in% shared_global_2)
axi_PG_A_ortho_global_2  <- axi_PG_A_ortho  %>% filter(Orthogroup %in% shared_global_2)
axi_PG_B1_ortho_global_2 <- axi_PG_B1_ortho %>% filter(Orthogroup %in% shared_global_2)

# Build long df
all_global_long_2 <- bind_rows(
  to_long(axg_A1_ortho_global,    "AXG",    "A1"),
  to_long(axg_B_ortho_global,     "AXG",    "B"),
  to_long(axp_A1_WB_ortho_global, "AXP_WB", "A1"),
  to_long(axp_B_WB_ortho_global,  "AXP_WB", "B"),
  to_long(axi_WB_A_ortho_global,  "AXI_WB", "A"),
  to_long(axi_WB_B1_ortho_global, "AXI_WB", "B1"),
  to_long(axi_PG_A_ortho_global,  "AXI_PG", "A"),
  to_long(axi_PG_B1_ortho_global, "AXI_PG", "B1")
)


# PLOT
comparisons_2 <- list(
  c("AXG_A1",    "AXG_B"),
  c("AXP_WB_A1", "AXP_WB_B"),
  c("AXI_WB_A",  "AXI_WB_B1"),
  c("AXI_PG_A",  "AXI_PG_B1")
)

hap_colours_2 <- c(
  "AXG_A1"    = "#4A7BB7", "AXG_B"     = "#D76C6C",
  "AXP_WB_A1" = "#4A7BB7", "AXP_WB_B"  = "#D76C6C",
  "AXI_WB_A"  = "#4A7BB7", "AXI_WB_B1" = "#D76C6C",
  "AXI_PG_A"  = "#4A7BB7", "AXI_PG_B1" = "#D76C6C"
)

# Stats
stats_global_2 <- all_global_long_2 %>%
  group_by(tissue, lineage) %>%
  group_modify(~ {
    wt <- wilcox_test(.x, log2TPM ~ subgenome, exact = FALSE)
    ef <- wilcox_effsize(.x, log2TPM ~ subgenome)
    bind_cols(wt, ef %>% select(effsize, magnitude))
  }) %>%
  ungroup() %>%
  group_by(tissue) %>%
  mutate(p_adj = p.adjust(p, method = "BH")) %>%
  ungroup() %>%
  mutate(label = paste0("Padj=", formatC(p_adj, format = "e", digits = 2),
                        "\nr=", round(effsize, 2)))
stats_global_2

# Plot
make_global_plot_2 <- function(tissue_val) {
  
  dat <- all_global_long_2 %>% filter(tissue == tissue_val)
  
  stats_tissue <- stats_global_2 %>%
    filter(tissue == tissue_val) %>%
    mutate(lineage = factor(lineage,
                            levels = c("AXG", "AXP_WB", "AXI_WB", "AXI_PG"))) %>%
    arrange(lineage)
  
  labels      <- stats_tissue$label
  y_max       <- max(dat$log2TPM, na.rm = TRUE)
  y_positions <- rep(y_max + 2, length(comparisons_2))
  
  ggbetweenstats(
    data                 = dat,
    x                    = group,
    y                    = log2TPM,
    type                 = "nonparametric",
    p.adjust.method      = "BH",
    pairwise.comparisons = FALSE,
    pairwise.display     = "none",
    bf.message           = FALSE,
    results.subtitle     = FALSE,
    caption              = NULL,
    xlab                 = NULL,
    ylab                 = "log2(TPM+1)",
    title                = paste("Eagle-VCF (common orthologs removing AXP-MK) - ", tissue_val),
    ggtheme              = theme_classic(base_size = 12)
  ) +
    scale_color_manual(values = hap_colours_2,
                       aesthetics = c("colour", "fill")) +
    geom_signif(
      comparisons      = comparisons_2,
      annotations      = labels,
      y_position       = y_positions,
      map_signif_level = FALSE,
      tip_length       = 0.02,
      textsize         = 2.5
    ) +
    coord_cartesian(ylim = c(0, y_max + 6))
}

plot_global_2_leg   <- make_global_plot_2("Leg")
plot_global_2_ovary <- make_global_plot_2("Ovary")

plot_global_2_leg
plot_global_2_ovary


# Subset to lineage-specific orthologs for AXG, AXP, AXI ------------------

OG_DIR <- "/nesi/nobackup/ga02470/rnaseq_map/orthofinder/results/Results_May02/Orthogroups"

ogs_axg <- read_delim(file.path(OG_DIR, "SCO_axg_A1vA2vB.tsv"), delim = "\t") %>%
  as.data.frame() %>%
  mutate(across(-Orthogroup, ~str_remove(.x, "\\.t\\d+$")))
dim(ogs_axg)

ogs_axp <- read_delim(file.path(OG_DIR, "SCO_axp_A1vA2vB.tsv"), delim = "\t") %>%
  as.data.frame() %>%
  mutate(across(-Orthogroup, ~str_remove(.x, "\\.t\\d+$")))
dim(ogs_axp)

ogs_axi <- read_delim(file.path(OG_DIR, "SCO_axi_AvB1vB2.tsv"), delim = "\t") %>%
  as.data.frame() %>%
  mutate(across(-Orthogroup, ~str_remove(.x, "\\.t\\d+$")))
dim(ogs_axi)

# Fuction to subset orthologs
subset_ortho <- function(df, ogs, col) {
  ogs %>%
    select(Orthogroup, all_of(col)) %>%
    setNames(c("Orthogroup", "Geneid")) %>%
    inner_join(df, by = "Geneid")
}

# AXG
axg_A1_ortho_ls <- subset_ortho(axg_A1_log2, ogs_axg, "axg_A1")
axg_B_ortho_ls  <- subset_ortho(axg_B_log2,  ogs_axg, "axg_A3_B")

shared_axg_ls <- intersect(axg_A1_ortho_ls$Orthogroup, axg_B_ortho_ls$Orthogroup)
message("AXG lineage-specific shared orthogroups: ", length(shared_axg_ls)) #5202

axg_A1_ortho_ls <- axg_A1_ortho_ls %>% filter(Orthogroup %in% shared_axg_ls)
axg_B_ortho_ls  <- axg_B_ortho_ls  %>% filter(Orthogroup %in% shared_axg_ls)

# AXP
axp_A1_MK_ortho_ls <- subset_ortho(axp_A1_MK_log2, ogs_axp, "axp_A1")
axp_A1_WB_ortho_ls <- subset_ortho(axp_A1_WB_log2, ogs_axp, "axp_A1")
axp_B_MK_ortho_ls  <- subset_ortho(axp_B_MK_log2,  ogs_axp, "axp_B")
axp_B_WB_ortho_ls  <- subset_ortho(axp_B_WB_log2,  ogs_axp, "axp_B")

shared_axp_MK_ls <- intersect(axp_A1_MK_ortho_ls$Orthogroup, axp_B_MK_ortho_ls$Orthogroup)
shared_axp_WB_ls <- intersect(axp_A1_WB_ortho_ls$Orthogroup, axp_B_WB_ortho_ls$Orthogroup)
message("AXP MK lineage-specific shared orthogroups: ", length(shared_axp_MK_ls)) #1633
message("AXP WB lineage-specific shared orthogroups: ", length(shared_axp_WB_ls)) #5575

axp_A1_MK_ortho_ls <- axp_A1_MK_ortho_ls %>% filter(Orthogroup %in% shared_axp_MK_ls)
axp_B_MK_ortho_ls  <- axp_B_MK_ortho_ls  %>% filter(Orthogroup %in% shared_axp_MK_ls)
axp_A1_WB_ortho_ls <- axp_A1_WB_ortho_ls %>% filter(Orthogroup %in% shared_axp_WB_ls)
axp_B_WB_ortho_ls  <- axp_B_WB_ortho_ls  %>% filter(Orthogroup %in% shared_axp_WB_ls)


# AXI
axi_WB_A_ortho_ls  <- subset_ortho(axi_WB_A_log2,  ogs_axi, "axi_A")
axi_WB_B1_ortho_ls <- subset_ortho(axi_WB_B1_log2, ogs_axi, "axi_B1")
axi_PG_A_ortho_ls  <- subset_ortho(axi_PG_A_log2,  ogs_axi, "axi_A")
axi_PG_B1_ortho_ls <- subset_ortho(axi_PG_B1_log2, ogs_axi, "axi_B1")

shared_axi_WB_ls <- intersect(axi_WB_A_ortho_ls$Orthogroup,  axi_WB_B1_ortho_ls$Orthogroup)
shared_axi_PG_ls <- intersect(axi_PG_A_ortho_ls$Orthogroup,  axi_PG_B1_ortho_ls$Orthogroup)
message("AXI WB lineage-specific shared orthogroups: ", length(shared_axi_WB_ls)) #5433
message("AXI PG lineage-specific shared orthogroups: ", length(shared_axi_PG_ls)) #5981

axi_WB_A_ortho_ls  <- axi_WB_A_ortho_ls  %>% filter(Orthogroup %in% shared_axi_WB_ls)
axi_WB_B1_ortho_ls <- axi_WB_B1_ortho_ls %>% filter(Orthogroup %in% shared_axi_WB_ls)
axi_PG_A_ortho_ls  <- axi_PG_A_ortho_ls  %>% filter(Orthogroup %in% shared_axi_PG_ls)
axi_PG_B1_ortho_ls <- axi_PG_B1_ortho_ls %>% filter(Orthogroup %in% shared_axi_PG_ls)


# Gene count summary

gene_count_summary_ls <- bind_rows(
  gene_counts(axg_A1_log2,    axg_A1_ortho_ls,    "axg_A1_ls"),
  gene_counts(axg_B_log2,     axg_B_ortho_ls,     "axg_B_ls"),
  gene_counts(axp_A1_MK_log2, axp_A1_MK_ortho_ls, "axp_A1_MK_ls"),
  gene_counts(axp_B_MK_log2,  axp_B_MK_ortho_ls,  "axp_B_MK_ls"),
  gene_counts(axp_A1_WB_log2, axp_A1_WB_ortho_ls, "axp_A1_WB_ls"),
  gene_counts(axp_B_WB_log2,  axp_B_WB_ortho_ls,  "axp_B_WB_ls"),
  gene_counts(axi_WB_A_log2,  axi_WB_A_ortho_ls,  "axi_WB_A_ls"),
  gene_counts(axi_WB_B1_log2, axi_WB_B1_ortho_ls, "axi_WB_B1_ls"),
  gene_counts(axi_PG_A_log2,  axi_PG_A_ortho_ls,  "axi_PG_A_ls"),
  gene_counts(axi_PG_B1_log2, axi_PG_B1_ortho_ls, "axi_PG_B1_ls")
)

print(gene_count_summary_ls)


# Plot using lineage-specific orthologs --------------------------------------

to_long <- function(df, lineage_val, subgenome_val) {
  df %>%
    select(Orthogroup, Geneid, log2_L, log2_O) %>%
    pivot_longer(
      cols      = c(log2_L, log2_O),
      names_to  = "tissue",
      values_to = "log2TPM"
    ) %>%
    mutate(
      tissue    = recode(tissue, "log2_L" = "Leg", "log2_O" = "Ovary"),
      lineage   = lineage_val,
      subgenome = subgenome_val,
      group     = paste(lineage_val, subgenome_val, sep = "_")
    )
}

# AXG
axg_long_ls <- bind_rows(
  to_long(axg_A1_ortho_ls, "AXG", "A1"),
  to_long(axg_B_ortho_ls,  "AXG", "B")
)

# AXP WB  
axp_MK_long_ls <- bind_rows(
  to_long(axp_A1_MK_ortho_ls, "AXP_MK", "A1"),
  to_long(axp_B_MK_ortho_ls,  "AXP_MK", "B")
)

# AXP MK  
axp_WB_long_ls <- bind_rows(
  to_long(axp_A1_WB_ortho_ls, "AXP_WB", "A1"),
  to_long(axp_B_WB_ortho_ls,  "AXP_WB", "B")
)

# AXI WB
axi_WB_long_ls <- bind_rows(
  to_long(axi_WB_A_ortho_ls,  "AXI_WB", "A"),
  to_long(axi_WB_B1_ortho_ls, "AXI_WB", "B1")
)

# AXI PG
axi_PG_long_ls <- bind_rows(
  to_long(axi_PG_A_ortho_ls,  "AXI_PG", "A"),
  to_long(axi_PG_B1_ortho_ls, "AXI_PG", "B1")
)

# Combine all
all_ls_long <- bind_rows(axg_long_ls, axp_WB_long_ls, axp_MK_long_ls, axi_WB_long_ls, axi_PG_long_ls)


comparisons_ls <- list(
  c("AXG_A1",    "AXG_B"),
  c("AXP_MK_A1", "AXP_MK_B"),
  c("AXP_WB_A1", "AXP_WB_B"),
  c("AXI_WB_A",  "AXI_WB_B1"),
  c("AXI_PG_A",  "AXI_PG_B1")
)

hap_colours_ls <- c(
  "AXG_A1"    = "#4A7BB7", "AXG_B"     = "#D76C6C",
  "AXP_MK_A1" = "#4A7BB7", "AXP_MK_B"  = "#D76C6C",
  "AXP_WB_A1" = "#4A7BB7", "AXP_WB_B"  = "#D76C6C",
  "AXI_WB_A"  = "#4A7BB7", "AXI_WB_B1" = "#D76C6C",
  "AXI_PG_A"  = "#4A7BB7", "AXI_PG_B1" = "#D76C6C"
)


# Stats
stats_ls <- all_ls_long %>%
  group_by(tissue, lineage) %>%
  group_modify(~ {
    wt <- wilcox_test(.x, log2TPM ~ subgenome, exact = FALSE)
    ef <- wilcox_effsize(.x, log2TPM ~ subgenome)
    bind_cols(wt, ef %>% select(effsize, magnitude))
  }) %>%
  ungroup() %>%
  group_by(tissue) %>%
  mutate(p_adj = p.adjust(p, method = "BH")) %>%
  ungroup() %>%
  mutate(label = paste0("Padj=", formatC(p_adj, format = "e", digits = 2),
                        "\nr=", round(effsize, 2)))


stats_ls
#write.table(stats_ls, file.path("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/2_log2TPM_plots/", "stats_ls_eagleVCF.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)


# Plot function
make_ls_combined_plot <- function(tissue_val) {
  dat <- all_ls_long %>% filter(tissue == tissue_val)
  
  stats_tissue <- stats_ls %>%
    filter(tissue == tissue_val) %>%
    mutate(lineage = factor(lineage,
                            levels = c("AXG", "AXP_MK", "AXP_WB", "AXI_WB", "AXI_PG"))) %>%
    arrange(lineage)
  
  labels      <- stats_tissue$label
  y_max       <- max(dat$log2TPM, na.rm = TRUE)
  y_positions <- rep(y_max + 2, length(comparisons_ls))
  
  ggbetweenstats(
    data                 = dat,
    x                    = group,
    y                    = log2TPM,
    type                 = "nonparametric",
    p.adjust.method      = "BH",
    pairwise.comparisons = FALSE,
    pairwise.display     = "none",
    bf.message           = FALSE,
    results.subtitle     = FALSE,
    caption              = NULL,
    xlab                 = NULL,
    ylab                 = "log2(TPM+1)",
    title                = paste("Eagle-VCF (lineage-specific orthologs) -", tissue_val),
    ggtheme              = theme_classic(base_size = 12)
  ) +
    scale_color_manual(values = hap_colours_ls,
                       aesthetics = c("colour", "fill")) +
    geom_signif(
      comparisons      = comparisons_ls,
      annotations      = labels,
      y_position       = y_positions,
      map_signif_level = FALSE,
      tip_length       = 0.02,
      textsize         = 2.5
    ) +
    coord_cartesian(ylim = c(0, y_max + 6))
}


plot_ls_leg   <- make_ls_combined_plot("Leg")
plot_ls_ovary <- make_ls_combined_plot("Ovary")

plot_ls_leg
plot_ls_ovary


ggsave(file.path("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/2_log2TPM_plots", "eagleVCF_leg_lineageOrtho.pdf"),
       plot_ls_leg,   width = 14, height = 7)
ggsave(file.path("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/2_log2TPM_plots", "eagleVCF_ovary_lineageOrtho.pdf"),
       plot_ls_ovary, width = 14, height = 7)



# AXX A1vA3 log2TPM plots -------------------------------------------------------------

# AXX (AB, TA, WB) and AXP-MK all mapped to same AXX A1/A3 references
# Use AXX-specific SCO table (separate from AXG/AXP/AXI SCO)

OUT_AXX_PLOTS <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/2_log2TPM_plots"

# 1. Load AXX SCO table 
ogs_axx <- read_delim(
  "/nesi/nobackup/ga02470/rnaseq_map/orthofinder/results/Results_May02/Orthogroups/SCO_axx_A1vA2vA3.tsv",
  delim = "\t") %>%
  as.data.frame() %>%
  mutate(across(-Orthogroup, ~str_remove(.x, "\\.t\\d+$")))

cat("AXX SCO dimensions:", dim(ogs_axx), "\n") #11,396


# 2. Subset to orthologs per population/haplotype 

axx_A1_TA_ortho <- subset_ortho(axx_A1_TA_log2, ogs_axx, "axx_A1")
axx_A3_TA_ortho <- subset_ortho(axx_A3_TA_log2, ogs_axx, "axx_A3")
axx_A1_AB_ortho <- subset_ortho(axx_A1_AB_log2, ogs_axx, "axx_A1")
axx_A3_AB_ortho <- subset_ortho(axx_A3_AB_log2, ogs_axx, "axx_A3")
axx_A1_WB_ortho <- subset_ortho(axx_A1_WB_log2, ogs_axx, "axx_A1")
axx_A3_WB_ortho <- subset_ortho(axx_A3_WB_log2, ogs_axx, "axx_A3")
axp_A1_MK_ortho <- subset_ortho(axp_A1_MK_log2, ogs_axx, "axx_A1")
axp_A3_MK_ortho <- subset_ortho(axp_A3_MK_log2, ogs_axx, "axx_A3")


# 3. Unique orthologs across AXX populations

shared_axx <- Reduce(intersect, list(
  axx_A1_TA_ortho$Orthogroup, axx_A3_TA_ortho$Orthogroup,
  axx_A1_AB_ortho$Orthogroup, axx_A3_AB_ortho$Orthogroup,
  axx_A1_WB_ortho$Orthogroup, axx_A3_WB_ortho$Orthogroup,
  axp_A1_MK_ortho$Orthogroup, axp_A3_MK_ortho$Orthogroup
))
cat("Common orthologs across AXX pops + AXP-MK:", length(shared_axx), "\n") #2080

axx_A1_TA_ortho <- axx_A1_TA_ortho %>% filter(Orthogroup %in% shared_axx)
axx_A3_TA_ortho <- axx_A3_TA_ortho %>% filter(Orthogroup %in% shared_axx)
axx_A1_AB_ortho <- axx_A1_AB_ortho %>% filter(Orthogroup %in% shared_axx)
axx_A3_AB_ortho <- axx_A3_AB_ortho %>% filter(Orthogroup %in% shared_axx)
axx_A1_WB_ortho <- axx_A1_WB_ortho %>% filter(Orthogroup %in% shared_axx)
axx_A3_WB_ortho <- axx_A3_WB_ortho %>% filter(Orthogroup %in% shared_axx)
axp_A1_MK_ortho <- axp_A1_MK_ortho %>% filter(Orthogroup %in% shared_axx)
axp_A3_MK_ortho <- axp_A3_MK_ortho %>% filter(Orthogroup %in% shared_axx)

# 4. Build long df 

axx_long <- bind_rows(
  to_long(axx_A1_AB_ortho, "AXX_AB", "A1"),
  to_long(axx_A3_AB_ortho, "AXX_AB", "A3"),
  to_long(axx_A1_TA_ortho, "AXX_TA", "A1"),
  to_long(axx_A3_TA_ortho, "AXX_TA", "A3"),
  to_long(axx_A1_WB_ortho, "AXX_WB", "A1"),
  to_long(axx_A3_WB_ortho, "AXX_WB", "A3"),
  to_long(axp_A1_MK_ortho, "AXP_MK", "A1"),
  to_long(axp_A3_MK_ortho, "AXP_MK", "A3")
) %>%
  mutate(group = factor(group, levels = c(
    "AXX_AB_A1", "AXX_AB_A3",
    "AXX_TA_A1", "AXX_TA_A3",
    "AXX_WB_A1", "AXX_WB_A3",
    "AXP_MK_A1", "AXP_MK_A3"
  )))


# 5. Comparisons and colours 

comparisons_axx <- list(
  c("AXX_AB_A1", "AXX_AB_A3"),
  c("AXX_TA_A1", "AXX_TA_A3"),
  c("AXX_WB_A1", "AXX_WB_A3"),
  c("AXP_MK_A1", "AXP_MK_A3")
)

hap_colours_axx <- c(
  "AXX_AB_A1" = "#009E73", "AXX_AB_A3" = "#E69F00",
  "AXX_TA_A1" = "#009E73", "AXX_TA_A3" = "#E69F00",
  "AXX_WB_A1" = "#009E73", "AXX_WB_A3" = "#E69F00",
  "AXP_MK_A1" = "#009E73", "AXP_MK_A3" = "#E69F00"
)


# 6. Wilcoxon stats 
stats_axx <- axx_long %>%
  group_by(tissue, lineage) %>%
  group_modify(~{
    wt <- wilcox_test(.x, log2TPM ~ subgenome, exact = FALSE)
    ef <- wilcox_effsize(.x, log2TPM ~ subgenome)
    bind_cols(wt, ef %>% select(effsize, magnitude))
  }) %>%
  ungroup() %>%
  group_by(tissue) %>%
  mutate(p_adj = p.adjust(p, method = "BH")) %>%
  ungroup() %>%
  mutate(label = paste0("Padj=", formatC(p_adj, format = "e", digits = 2),
                        "\nr=", round(effsize, 2)))

print(stats_axx)


# 7. Plot function 

make_axx_plot <- function(tissue_val) {
  dat <- axx_long %>% filter(tissue == tissue_val)
  
  stats_tissue <- stats_axx %>%
    filter(tissue == tissue_val) %>%
    mutate(lineage = factor(lineage,
                            levels = c("AXX_AB", "AXX_TA", "AXX_WB", "AXP_MK"))) %>%
    arrange(lineage)
  
  labels      <- stats_tissue$label
  y_max       <- max(dat$log2TPM, na.rm = TRUE)
  y_positions <- rep(y_max + 2, length(comparisons_axx))
  
  ggbetweenstats(
    data                 = dat,
    x                    = group,
    y                    = log2TPM,
    type                 = "nonparametric",
    p.adjust.method      = "BH",
    pairwise.comparisons = FALSE,
    pairwise.display     = "none",
    bf.message           = FALSE,
    results.subtitle     = FALSE,
    caption              = NULL,
    xlab                 = NULL,
    ylab                 = "log2(TPM+1)",
    title                = paste("AXX - A1 vs A3 (common orthologs) -", tissue_val),
    ggtheme              = theme_classic(base_size = 12)
  ) +
    scale_color_manual(values = hap_colours_axx,
                       aesthetics = c("colour", "fill")) +
    geom_signif(
      comparisons      = comparisons_axx,
      annotations      = labels,
      y_position       = y_positions,
      map_signif_level = FALSE,
      tip_length       = 0.02,
      textsize         = 2.5
    ) +
    coord_cartesian(ylim = c(0, y_max + 6))
}


# 8. Generate and save plots 
plot_axx_leg   <- make_axx_plot("Leg")
plot_axx_ovary <- make_axx_plot("Ovary")

plot_axx_leg
plot_axx_ovary

ggsave(file.path(OUT_AXX_PLOTS, "eagleVCF_axx_leg_A1vsA3.pdf"),
       plot_axx_leg,   width = 14, height = 7, device = cairo_pdf)
ggsave(file.path(OUT_AXX_PLOTS, "eagleVCF_axx_ovary_A1vsA3.pdf"),
       plot_axx_ovary, width = 14, height = 7, device = cairo_pdf)


# AXX A1vA2 log2TPM plots -------------------------------------------------------------

# Load count matrices and clean col names

tpm_axx_A1 <- load_tpm(file.path("/nesi/nobackup/ga02470/rnaseq_map/eagle_vcf/axx/a1_vs_a2/eagle", "axx_A1_eagle_gene_counts_tpm.txt"), "axx_A1")
tpm_axx_A2 <- load_tpm(file.path("/nesi/nobackup/ga02470/rnaseq_map/eagle_vcf/axx/a1_vs_a2/eagle", "axx_A2_eagle_gene_counts_tpm.txt"), "axx_A2")
tpm_axpMK_A1 <- load_tpm(file.path("/nesi/nobackup/ga02470/rnaseq_map/eagle_vcf/axp_mk_A1vA2", "axx_A1_eagle_gene_counts_tpm.txt"), "axpMK_A1")
tpm_axpMK_A2 <- load_tpm(file.path("/nesi/nobackup/ga02470/rnaseq_map/eagle_vcf/axp_mk_A1vA2", "axx_A2_eagle_gene_counts_tpm.txt"), "axpMK_A2")

tpm_axx_A1    <- clean_colnames(tpm_axx_A1)
tpm_axx_A2    <- clean_colnames(tpm_axx_A2)
tpm_axpMK_A1    <- clean_colnames(tpm_axpMK_A1)
tpm_axpMK_A2    <- clean_colnames(tpm_axpMK_A2)

# Define sample cols — A1 haplotype (from a1_vs_a2 eagle output)
axx_A1_TA_L_12 <- grep("AXX-TA-L", colnames(tpm_axx_A1), value = TRUE)
axx_A1_TA_O_12 <- grep("AXX-TA-O", colnames(tpm_axx_A1), value = TRUE)
axx_A1_AB_L_12 <- grep("AXX-AB-L", colnames(tpm_axx_A1), value = TRUE)
axx_A1_AB_O_12 <- grep("AXX-AB-O", colnames(tpm_axx_A1), value = TRUE)
axx_A1_WB_L_12 <- grep("AXX-WB-L", colnames(tpm_axx_A1), value = TRUE)
axx_A1_WB_O_12 <- grep("AXX-WB-O", colnames(tpm_axx_A1), value = TRUE)
axp_A1_MK_L_12 <- grep("AXP-MK-L", colnames(tpm_axpMK_A1), value = TRUE)
axp_A1_MK_O_12 <- grep("AXP-MK-O", colnames(tpm_axpMK_A1), value = TRUE)

# Define sample cols — A2 haplotype
axx_A2_TA_L_12 <- grep("AXX-TA-L", colnames(tpm_axx_A2), value = TRUE)
axx_A2_TA_O_12 <- grep("AXX-TA-O", colnames(tpm_axx_A2), value = TRUE)
axx_A2_AB_L_12 <- grep("AXX-AB-L", colnames(tpm_axx_A2), value = TRUE)
axx_A2_AB_O_12 <- grep("AXX-AB-O", colnames(tpm_axx_A2), value = TRUE)
axx_A2_WB_L_12 <- grep("AXX-WB-L", colnames(tpm_axx_A2), value = TRUE)
axx_A2_WB_O_12 <- grep("AXX-WB-O", colnames(tpm_axx_A2), value = TRUE)
axp_A2_MK_L_12 <- grep("AXP-MK-L", colnames(tpm_axpMK_A2), value = TRUE)
axp_A2_MK_O_12 <- grep("AXP-MK-O", colnames(tpm_axpMK_A2), value = TRUE)

# Filter genes with TPM > 1
axx_A1_TA_filt_12 <- filter_genes(tpm_axx_A1,   axx_A1_TA_L_12, axx_A1_TA_O_12)
axx_A1_AB_filt_12 <- filter_genes(tpm_axx_A1,   axx_A1_AB_L_12, axx_A1_AB_O_12)
axx_A1_WB_filt_12 <- filter_genes(tpm_axx_A1,   axx_A1_WB_L_12, axx_A1_WB_O_12)
axp_A1_MK_filt_12 <- filter_genes(tpm_axpMK_A1, axp_A1_MK_L_12, axp_A1_MK_O_12)
axx_A2_TA_filt_12 <- filter_genes(tpm_axx_A2,   axx_A2_TA_L_12, axx_A2_TA_O_12)
axx_A2_AB_filt_12 <- filter_genes(tpm_axx_A2,   axx_A2_AB_L_12, axx_A2_AB_O_12)
axx_A2_WB_filt_12 <- filter_genes(tpm_axx_A2,   axx_A2_WB_L_12, axx_A2_WB_O_12)
axp_A2_MK_filt_12 <- filter_genes(tpm_axpMK_A2, axp_A2_MK_L_12, axp_A2_MK_O_12)

# Average TPM across replicates
axx_A1_TA_avg_12 <- avg_tpm(axx_A1_TA_filt_12, axx_A1_TA_L_12, axx_A1_TA_O_12)
axx_A1_AB_avg_12 <- avg_tpm(axx_A1_AB_filt_12, axx_A1_AB_L_12, axx_A1_AB_O_12)
axx_A1_WB_avg_12 <- avg_tpm(axx_A1_WB_filt_12, axx_A1_WB_L_12, axx_A1_WB_O_12)
axp_A1_MK_avg_12 <- avg_tpm(axp_A1_MK_filt_12, axp_A1_MK_L_12, axp_A1_MK_O_12)
axx_A2_TA_avg_12 <- avg_tpm(axx_A2_TA_filt_12, axx_A2_TA_L_12, axx_A2_TA_O_12)
axx_A2_AB_avg_12 <- avg_tpm(axx_A2_AB_filt_12, axx_A2_AB_L_12, axx_A2_AB_O_12)
axx_A2_WB_avg_12 <- avg_tpm(axx_A2_WB_filt_12, axx_A2_WB_L_12, axx_A2_WB_O_12)
axp_A2_MK_avg_12 <- avg_tpm(axp_A2_MK_filt_12, axp_A2_MK_L_12, axp_A2_MK_O_12)

# Calculate log2(TPM+1)
axx_A1_TA_log2_12 <- log2_avg(axx_A1_TA_avg_12)
axx_A1_AB_log2_12 <- log2_avg(axx_A1_AB_avg_12)
axx_A1_WB_log2_12 <- log2_avg(axx_A1_WB_avg_12)
axp_A1_MK_log2_12 <- log2_avg(axp_A1_MK_avg_12)
axx_A2_TA_log2_12 <- log2_avg(axx_A2_TA_avg_12)
axx_A2_AB_log2_12 <- log2_avg(axx_A2_AB_avg_12)
axx_A2_WB_log2_12 <- log2_avg(axx_A2_WB_avg_12)
axp_A2_MK_log2_12 <- log2_avg(axp_A2_MK_avg_12)

# 2. Subset to orthologs
axx_A1_TA_ortho_12 <- subset_ortho(axx_A1_TA_log2_12, ogs_axx, "axx_A1")
axx_A2_TA_ortho_12 <- subset_ortho(axx_A2_TA_log2_12, ogs_axx, "axx_A2")
axx_A1_AB_ortho_12 <- subset_ortho(axx_A1_AB_log2_12, ogs_axx, "axx_A1")
axx_A2_AB_ortho_12 <- subset_ortho(axx_A2_AB_log2_12, ogs_axx, "axx_A2")
axx_A1_WB_ortho_12 <- subset_ortho(axx_A1_WB_log2_12, ogs_axx, "axx_A1")
axx_A2_WB_ortho_12 <- subset_ortho(axx_A2_WB_log2_12, ogs_axx, "axx_A2")
axp_A1_MK_ortho_12 <- subset_ortho(axp_A1_MK_log2_12, ogs_axx, "axx_A1")
axp_A2_MK_ortho_12 <- subset_ortho(axp_A2_MK_log2_12, ogs_axx, "axx_A2")


# 3. Common orthologs across all populations
shared_axx_12 <- Reduce(intersect, list(
  axx_A1_TA_ortho_12$Orthogroup, axx_A2_TA_ortho_12$Orthogroup,
  axx_A1_AB_ortho_12$Orthogroup, axx_A2_AB_ortho_12$Orthogroup,
  axx_A1_WB_ortho_12$Orthogroup, axx_A2_WB_ortho_12$Orthogroup,
  axp_A1_MK_ortho_12$Orthogroup, axp_A2_MK_ortho_12$Orthogroup
))
cat("Common orthologs AXX A1vA2 + AXP-MK:", length(shared_axx_12), "\n") #1872

axx_A1_TA_ortho_12 <- axx_A1_TA_ortho_12 %>% filter(Orthogroup %in% shared_axx_12)
axx_A2_TA_ortho_12 <- axx_A2_TA_ortho_12 %>% filter(Orthogroup %in% shared_axx_12)
axx_A1_AB_ortho_12 <- axx_A1_AB_ortho_12 %>% filter(Orthogroup %in% shared_axx_12)
axx_A2_AB_ortho_12 <- axx_A2_AB_ortho_12 %>% filter(Orthogroup %in% shared_axx_12)
axx_A1_WB_ortho_12 <- axx_A1_WB_ortho_12 %>% filter(Orthogroup %in% shared_axx_12)
axx_A2_WB_ortho_12 <- axx_A2_WB_ortho_12 %>% filter(Orthogroup %in% shared_axx_12)
axp_A1_MK_ortho_12 <- axp_A1_MK_ortho_12 %>% filter(Orthogroup %in% shared_axx_12)
axp_A2_MK_ortho_12 <- axp_A2_MK_ortho_12 %>% filter(Orthogroup %in% shared_axx_12)


# 4. Build long df
axx_long_12 <- bind_rows(
  to_long(axx_A1_AB_ortho_12, "AXX_AB", "A1"),
  to_long(axx_A2_AB_ortho_12, "AXX_AB", "A2"),
  to_long(axx_A1_TA_ortho_12, "AXX_TA", "A1"),
  to_long(axx_A2_TA_ortho_12, "AXX_TA", "A2"),
  to_long(axx_A1_WB_ortho_12, "AXX_WB", "A1"),
  to_long(axx_A2_WB_ortho_12, "AXX_WB", "A2"),
  to_long(axp_A1_MK_ortho_12, "AXP_MK", "A1"),
  to_long(axp_A2_MK_ortho_12, "AXP_MK", "A2")
) %>%
  mutate(group = factor(group, levels = c(
    "AXX_AB_A1", "AXX_AB_A2",
    "AXX_TA_A1", "AXX_TA_A2",
    "AXX_WB_A1", "AXX_WB_A2",
    "AXP_MK_A1", "AXP_MK_A2"
  )))


# 5. Comparisons and colours
comparisons_axx_12 <- list(
  c("AXX_AB_A1", "AXX_AB_A2"),
  c("AXX_TA_A1", "AXX_TA_A2"),
  c("AXX_WB_A1", "AXX_WB_A2"),
  c("AXP_MK_A1", "AXP_MK_A2")
)

hap_colours_axx_12 <- c(
  "AXX_AB_A1" = "#009E73", "AXX_AB_A2" = "#E69F00",
  "AXX_TA_A1" = "#009E73", "AXX_TA_A2" = "#E69F00",
  "AXX_WB_A1" = "#009E73", "AXX_WB_A2" = "#E69F00",
  "AXP_MK_A1" = "#009E73", "AXP_MK_A2" = "#E69F00"
)


# 6. Wilcoxon stats
stats_axx_12 <- axx_long_12 %>%
  group_by(tissue, lineage) %>%
  group_modify(~{
    wt <- wilcox_test(.x, log2TPM ~ subgenome, exact = FALSE)
    ef <- wilcox_effsize(.x, log2TPM ~ subgenome)
    bind_cols(wt, ef %>% select(effsize, magnitude))
  }) %>%
  ungroup() %>%
  group_by(tissue) %>%
  mutate(p_adj = p.adjust(p, method = "BH")) %>%
  ungroup() %>%
  mutate(label = paste0("Padj=", formatC(p_adj, format = "e", digits = 2),
                        "\nr=", round(effsize, 2)))

print(stats_axx_12)


# 7. Plot
make_axx_12_plot <- function(tissue_val) {
  dat          <- axx_long_12 %>% filter(tissue == tissue_val)
  stats_tissue <- stats_axx_12 %>%
    filter(tissue == tissue_val) %>%
    mutate(lineage = factor(lineage,
                            levels = c("AXX_AB", "AXX_TA", "AXX_WB", "AXP_MK"))) %>%
    arrange(lineage)
  y_max       <- max(dat$log2TPM, na.rm = TRUE)
  y_positions <- rep(y_max + 2, length(comparisons_axx_12))
  
  ggbetweenstats(
    data                 = dat,
    x                    = group,
    y                    = log2TPM,
    type                 = "nonparametric",
    p.adjust.method      = "BH",
    pairwise.comparisons = FALSE,
    pairwise.display     = "none",
    bf.message           = FALSE,
    results.subtitle     = FALSE,
    caption              = NULL,
    xlab                 = NULL,
    ylab                 = "log2(TPM+1)",
    title                = paste("AXX - A1 vs A2 (common orthologs) -", tissue_val),
    ggtheme              = theme_classic(base_size = 12)
  ) +
    scale_color_manual(values = hap_colours_axx_12,
                       aesthetics = c("colour", "fill")) +
    geom_signif(
      comparisons      = comparisons_axx_12,
      annotations      = stats_tissue$label,
      y_position       = y_positions,
      map_signif_level = FALSE,
      tip_length       = 0.02,
      textsize         = 2.5
    ) +
    coord_cartesian(ylim = c(0, y_max + 6))
}

plot_axx_12_leg   <- make_axx_12_plot("Leg")
plot_axx_12_ovary <- make_axx_12_plot("Ovary")

plot_axx_12_leg
plot_axx_12_ovary

ggsave(file.path(OUT_AXX_PLOTS, "eagleVCF_axx_leg_A1vsA2.pdf"),
       plot_axx_12_leg,   width = 14, height = 7, device = cairo_pdf)
ggsave(file.path(OUT_AXX_PLOTS, "eagleVCF_axx_ovary_A1vsA2.pdf"),
       plot_axx_12_ovary, width = 14, height = 7, device = cairo_pdf)



# AXX A2vA3 log2TPM plots -----------------------------------------------------

# Load count matrices from a2_vs_a3 eagle output
tpm_axx_A2_23   <- load_tpm(file.path("/nesi/nobackup/ga02470/rnaseq_map/eagle_vcf/axx/a2_vs_a3/eagle",
                                      "axx_A2_eagle_gene_counts_tpm.txt"), "axx_A2")
tpm_axx_A3_23   <- load_tpm(file.path("/nesi/nobackup/ga02470/rnaseq_map/eagle_vcf/axx/a2_vs_a3/eagle",
                                      "axx_A3_eagle_gene_counts_tpm.txt"), "axx_A3")
tpm_axpMK_A2_23 <- load_tpm(file.path("/nesi/nobackup/ga02470/rnaseq_map/eagle_vcf/axp_mk_A2vA3",
                                      "axx_A2_eagle_gene_counts_tpm.txt"), "axpMK_A2")
tpm_axpMK_A3_23 <- load_tpm(file.path("/nesi/nobackup/ga02470/rnaseq_map/eagle_vcf/axp_mk_A2vA3",
                                      "axx_A3_eagle_gene_counts_tpm.txt"), "axpMK_A3")

tpm_axx_A2_23   <- clean_colnames(tpm_axx_A2_23)
tpm_axx_A3_23   <- clean_colnames(tpm_axx_A3_23)
tpm_axpMK_A2_23 <- clean_colnames(tpm_axpMK_A2_23)
tpm_axpMK_A3_23 <- clean_colnames(tpm_axpMK_A3_23)

# Fix malformed column names — strip BAM suffix left by clean_colnames
colnames(tpm_axx_A2_23) <- gsub("-A2-ref-ref-bam$", "", colnames(tpm_axx_A2_23))
colnames(tpm_axx_A3_23) <- gsub("-A3-ref-ref-bam$", "", colnames(tpm_axx_A3_23))
cat("Remaining ref-bam cols A2:", sum(grepl("ref-bam", colnames(tpm_axx_A2_23))), "\n")
cat("Remaining ref-bam cols A3:", sum(grepl("ref-bam", colnames(tpm_axx_A3_23))), "\n")

# Define sample cols — A2 and A3 share same sample names so define once
axx_TA_L_23 <- grep("^AXX-TA-L", colnames(tpm_axx_A2_23),   value = TRUE)
axx_TA_O_23 <- grep("^AXX-TA-O", colnames(tpm_axx_A2_23),   value = TRUE)
axx_AB_L_23 <- grep("^AXX-AB-L", colnames(tpm_axx_A2_23),   value = TRUE)
axx_AB_O_23 <- grep("^AXX-AB-O", colnames(tpm_axx_A2_23),   value = TRUE)
axx_WB_L_23 <- grep("^AXX-WB-L", colnames(tpm_axx_A2_23),   value = TRUE)
axx_WB_O_23 <- grep("^AXX-WB-O", colnames(tpm_axx_A2_23),   value = TRUE)
axp_MK_L_23 <- grep("^AXP-MK-L", colnames(tpm_axpMK_A2_23), value = TRUE)
axp_MK_O_23 <- grep("^AXP-MK-O", colnames(tpm_axpMK_A2_23), value = TRUE)

cat("TA legs:",  axx_TA_L_23, "\n")
cat("TA ovary:", axx_TA_O_23, "\n")
cat("AB legs:",  axx_AB_L_23, "\n")
cat("AB ovary:", axx_AB_O_23, "\n")
cat("WB legs:",  axx_WB_L_23, "\n")
cat("WB ovary:", axx_WB_O_23, "\n")
cat("MK legs:",  axp_MK_L_23, "\n")
cat("MK ovary:", axp_MK_O_23, "\n")


# Filter genes with TPM > 1
axx_A2_TA_filt_23 <- filter_genes(tpm_axx_A2_23,   axx_TA_L_23, axx_TA_O_23)
axx_A2_AB_filt_23 <- filter_genes(tpm_axx_A2_23,   axx_AB_L_23, axx_AB_O_23)
axx_A2_WB_filt_23 <- filter_genes(tpm_axx_A2_23,   axx_WB_L_23, axx_WB_O_23)
axp_A2_MK_filt_23 <- filter_genes(tpm_axpMK_A2_23, axp_MK_L_23, axp_MK_O_23)
axx_A3_TA_filt_23 <- filter_genes(tpm_axx_A3_23,   axx_TA_L_23, axx_TA_O_23)
axx_A3_AB_filt_23 <- filter_genes(tpm_axx_A3_23,   axx_AB_L_23, axx_AB_O_23)
axx_A3_WB_filt_23 <- filter_genes(tpm_axx_A3_23,   axx_WB_L_23, axx_WB_O_23)
axp_A3_MK_filt_23 <- filter_genes(tpm_axpMK_A3_23, axp_MK_L_23, axp_MK_O_23)


# Average TPM across replicates
axx_A2_TA_avg_23 <- avg_tpm(axx_A2_TA_filt_23, axx_TA_L_23, axx_TA_O_23)
axx_A2_AB_avg_23 <- avg_tpm(axx_A2_AB_filt_23, axx_AB_L_23, axx_AB_O_23)
axx_A2_WB_avg_23 <- avg_tpm(axx_A2_WB_filt_23, axx_WB_L_23, axx_WB_O_23)
axp_A2_MK_avg_23 <- avg_tpm(axp_A2_MK_filt_23, axp_MK_L_23, axp_MK_O_23)
axx_A3_TA_avg_23 <- avg_tpm(axx_A3_TA_filt_23, axx_TA_L_23, axx_TA_O_23)
axx_A3_AB_avg_23 <- avg_tpm(axx_A3_AB_filt_23, axx_AB_L_23, axx_AB_O_23)
axx_A3_WB_avg_23 <- avg_tpm(axx_A3_WB_filt_23, axx_WB_L_23, axx_WB_O_23)
axp_A3_MK_avg_23 <- avg_tpm(axp_A3_MK_filt_23, axp_MK_L_23, axp_MK_O_23)


# Calculate log2(TPM+1)
axx_A2_TA_log2_23 <- log2_avg(axx_A2_TA_avg_23)
axx_A2_AB_log2_23 <- log2_avg(axx_A2_AB_avg_23)
axx_A2_WB_log2_23 <- log2_avg(axx_A2_WB_avg_23)
axp_A2_MK_log2_23 <- log2_avg(axp_A2_MK_avg_23)
axx_A3_TA_log2_23 <- log2_avg(axx_A3_TA_avg_23)
axx_A3_AB_log2_23 <- log2_avg(axx_A3_AB_avg_23)
axx_A3_WB_log2_23 <- log2_avg(axx_A3_WB_avg_23)
axp_A3_MK_log2_23 <- log2_avg(axp_A3_MK_avg_23)


# 2. Subset to orthologs
axx_A2_TA_ortho_23 <- subset_ortho(axx_A2_TA_log2_23, ogs_axx, "axx_A2")
axx_A3_TA_ortho_23 <- subset_ortho(axx_A3_TA_log2_23, ogs_axx, "axx_A3")
axx_A2_AB_ortho_23 <- subset_ortho(axx_A2_AB_log2_23, ogs_axx, "axx_A2")
axx_A3_AB_ortho_23 <- subset_ortho(axx_A3_AB_log2_23, ogs_axx, "axx_A3")
axx_A2_WB_ortho_23 <- subset_ortho(axx_A2_WB_log2_23, ogs_axx, "axx_A2")
axx_A3_WB_ortho_23 <- subset_ortho(axx_A3_WB_log2_23, ogs_axx, "axx_A3")
axp_A2_MK_ortho_23 <- subset_ortho(axp_A2_MK_log2_23, ogs_axx, "axx_A2")
axp_A3_MK_ortho_23 <- subset_ortho(axp_A3_MK_log2_23, ogs_axx, "axx_A3")


# 3. Common orthologs — intersect within each population first, then across
shared_AB_23 <- intersect(axx_A2_AB_ortho_23$Orthogroup, axx_A3_AB_ortho_23$Orthogroup)
shared_TA_23 <- intersect(axx_A2_TA_ortho_23$Orthogroup, axx_A3_TA_ortho_23$Orthogroup)
shared_WB_23 <- intersect(axx_A2_WB_ortho_23$Orthogroup, axx_A3_WB_ortho_23$Orthogroup)
shared_MK_23 <- intersect(axp_A2_MK_ortho_23$Orthogroup, axp_A3_MK_ortho_23$Orthogroup)

cat("Shared within AB:", length(shared_AB_23), "\n")
cat("Shared within TA:", length(shared_TA_23), "\n")
cat("Shared within WB:", length(shared_WB_23), "\n")
cat("Shared within MK:", length(shared_MK_23), "\n")

shared_axx_23 <- Reduce(intersect, list(shared_AB_23, shared_TA_23,
                                        shared_WB_23, shared_MK_23))
cat("Common orthologs AXX A2vA3 + AXP-MK:", length(shared_axx_23), "\n") #2173

axx_A2_TA_ortho_23 <- axx_A2_TA_ortho_23 %>% filter(Orthogroup %in% shared_axx_23)
axx_A3_TA_ortho_23 <- axx_A3_TA_ortho_23 %>% filter(Orthogroup %in% shared_axx_23)
axx_A2_AB_ortho_23 <- axx_A2_AB_ortho_23 %>% filter(Orthogroup %in% shared_axx_23)
axx_A3_AB_ortho_23 <- axx_A3_AB_ortho_23 %>% filter(Orthogroup %in% shared_axx_23)
axx_A2_WB_ortho_23 <- axx_A2_WB_ortho_23 %>% filter(Orthogroup %in% shared_axx_23)
axx_A3_WB_ortho_23 <- axx_A3_WB_ortho_23 %>% filter(Orthogroup %in% shared_axx_23)
axp_A2_MK_ortho_23 <- axp_A2_MK_ortho_23 %>% filter(Orthogroup %in% shared_axx_23)
axp_A3_MK_ortho_23 <- axp_A3_MK_ortho_23 %>% filter(Orthogroup %in% shared_axx_23)


# 4. Build long df
axx_long_23 <- bind_rows(
  to_long(axx_A2_AB_ortho_23, "AXX_AB", "A2"),
  to_long(axx_A3_AB_ortho_23, "AXX_AB", "A3"),
  to_long(axx_A2_TA_ortho_23, "AXX_TA", "A2"),
  to_long(axx_A3_TA_ortho_23, "AXX_TA", "A3"),
  to_long(axx_A2_WB_ortho_23, "AXX_WB", "A2"),
  to_long(axx_A3_WB_ortho_23, "AXX_WB", "A3"),
  to_long(axp_A2_MK_ortho_23, "AXP_MK", "A2"),
  to_long(axp_A3_MK_ortho_23, "AXP_MK", "A3")
) %>%
  mutate(group = factor(group, levels = c(
    "AXX_AB_A2", "AXX_AB_A3",
    "AXX_TA_A2", "AXX_TA_A3",
    "AXX_WB_A2", "AXX_WB_A3",
    "AXP_MK_A2", "AXP_MK_A3"
  )))


# 5. Comparisons and colours
comparisons_axx_23 <- list(
  c("AXX_AB_A2", "AXX_AB_A3"),
  c("AXX_TA_A2", "AXX_TA_A3"),
  c("AXX_WB_A2", "AXX_WB_A3"),
  c("AXP_MK_A2", "AXP_MK_A3")
)

hap_colours_axx_23 <- c(
  "AXX_AB_A2" = "#009E73", "AXX_AB_A3" = "#E69F00",
  "AXX_TA_A2" = "#009E73", "AXX_TA_A3" = "#E69F00",
  "AXX_WB_A2" = "#009E73", "AXX_WB_A3" = "#E69F00",
  "AXP_MK_A2" = "#009E73", "AXP_MK_A3" = "#E69F00"
)


# 6. Wilcoxon stats
stats_axx_23 <- axx_long_23 %>%
  group_by(tissue, lineage) %>%
  group_modify(~{
    wt <- wilcox_test(.x, log2TPM ~ subgenome, exact = FALSE)
    ef <- wilcox_effsize(.x, log2TPM ~ subgenome)
    bind_cols(wt, ef %>% select(effsize, magnitude))
  }) %>%
  ungroup() %>%
  group_by(tissue) %>%
  mutate(p_adj = p.adjust(p, method = "BH")) %>%
  ungroup() %>%
  mutate(label = paste0("Padj=", formatC(p_adj, format = "e", digits = 2),
                        "\nr=", round(effsize, 2)))

print(stats_axx_23)


# 7. Plot
make_axx_23_plot <- function(tissue_val) {
  dat          <- axx_long_23 %>% filter(tissue == tissue_val)
  stats_tissue <- stats_axx_23 %>%
    filter(tissue == tissue_val) %>%
    mutate(lineage = factor(lineage,
                            levels = c("AXX_AB", "AXX_TA", "AXX_WB", "AXP_MK"))) %>%
    arrange(lineage)
  y_max       <- max(dat$log2TPM, na.rm = TRUE)
  y_positions <- rep(y_max + 2, length(comparisons_axx_23))
  
  ggbetweenstats(
    data                 = dat,
    x                    = group,
    y                    = log2TPM,
    type                 = "nonparametric",
    p.adjust.method      = "BH",
    pairwise.comparisons = FALSE,
    pairwise.display     = "none",
    bf.message           = FALSE,
    results.subtitle     = FALSE,
    caption              = NULL,
    xlab                 = NULL,
    ylab                 = "log2(TPM+1)",
    title                = paste("AXX - A2 vs A3 (common orthologs) -", tissue_val),
    ggtheme              = theme_classic(base_size = 12)
  ) +
    scale_color_manual(values = hap_colours_axx_23,
                       aesthetics = c("colour", "fill")) +
    geom_signif(
      comparisons      = comparisons_axx_23,
      annotations      = stats_tissue$label,
      y_position       = y_positions,
      map_signif_level = FALSE,
      tip_length       = 0.02,
      textsize         = 2.5
    ) +
    coord_cartesian(ylim = c(0, y_max + 6))
}

plot_axx_23_leg   <- make_axx_23_plot("Leg")
plot_axx_23_ovary <- make_axx_23_plot("Ovary")

plot_axx_23_leg
plot_axx_23_ovary

ggsave(file.path(OUT_AXX_PLOTS, "eagleVCF_axx_leg_A2vsA3.pdf"),
       plot_axx_23_leg,   width = 14, height = 7, device = cairo_pdf)
ggsave(file.path(OUT_AXX_PLOTS, "eagleVCF_axx_ovary_A2vsA3.pdf"),
       plot_axx_23_ovary, width = 14, height = 7, device = cairo_pdf)









