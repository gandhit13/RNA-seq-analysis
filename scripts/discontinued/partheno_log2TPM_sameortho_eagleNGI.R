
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


# Load TPM df of Acanthoxyla & Clitarchus --------------------------------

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

tpm_axg_A1 <- load_tpm("/nesi/nobackup/ga02470/rnaseq_map/counts/2.eagle.acanthoxyla/axg_A1_eagle_gene_counts_tpm.txt", "axg_A1")
tpm_axg_B  <- load_tpm("/nesi/nobackup/ga02470/rnaseq_map/counts/2.eagle.acanthoxyla/axg_B_eagle_gene_counts_tpm.txt", "axg_B")
tpm_axp_A1 <- load_tpm("/nesi/nobackup/ga02470/rnaseq_map/counts/2.eagle.acanthoxyla/axp_A1_eagle_gene_counts_updated_tpm.txt", "axp_A1")
tpm_axp_B  <- load_tpm("/nesi/nobackup/ga02470/rnaseq_map/counts/2.eagle.acanthoxyla/axp_B_eagle_gene_counts_updated_tpm.txt", "axp_B")
tpm_axi_WB_A  <- load_tpm("/nesi/nobackup/ga02470/rnaseq_map/axi_round2/3.counts.AvB1/axi_A_eagle_gene_counts_tpm.txt", "axi_A") # redone
tpm_axi_WB_B1 <- load_tpm("/nesi/nobackup/ga02470/rnaseq_map/axi_round2/3.counts.AvB1/axi_B1_eagle_gene_counts_tpm.txt", "axi_B1") # redone
tpm_axi_PG_A  <- load_tpm("/nesi/nobackup/ga02470/rnaseq_map/axi/axi_PG_3_counts/axi_A_eagle_gene_counts_tpm.txt",  "axi_A")
tpm_axi_PG_B1 <- load_tpm("/nesi/nobackup/ga02470/rnaseq_map/axi/axi_PG_3_counts/axi_B1_eagle_gene_counts_tpm.txt", "axi_B1")
tpm_axx_A1 <- load_tpm("/nesi/nobackup/ga02470/rnaseq_map/counts/2.eagle.acanthoxyla/axx_A1_eagle_gene_counts_updated_tpm.txt", "axx_A1")
tpm_axx_A3 <- load_tpm("/nesi/nobackup/ga02470/rnaseq_map/counts/2.eagle.acanthoxyla/axx_A3_eagle_gene_counts_updated_tpm.txt", "axx_A3")
tpm_cli_TP <- load_tpm("/nesi/nobackup/ga02470/rnaseq_map/counts/tpm_cli/cli_female_sexual_gene_counts_cleaned_tpm.txt", "cli_TP")


colnames(tpm_axi_WB_A) 
colnames(tpm_axi_PG_A)
colnames(tpm_axg_A1) 
colnames(tpm_axp_A1) 
colnames(tpm_axx_A1) 

# Clean col names for AXI_PG samples
colnames(tpm_axi_PG_A) <- gsub(
  ".*_(AXI\\.PG\\.[LO]\\.[0-9]+)\\..*", "\\1",
  colnames(tpm_axi_PG_A)
)
sample_cols <- setdiff(colnames(tpm_axi_PG_A), c("Geneid", "Chr"))

colnames(tpm_axi_PG_A)[colnames(tpm_axi_PG_A) %in% sample_cols] <- paste0("axi_A.", sample_cols)
colnames(tpm_axi_PG_B1) <- gsub(
  ".*_(AXI\\.PG\\.[LO]\\.[0-9]+)\\..*", "\\1",
  colnames(tpm_axi_PG_B1)
)
sample_cols <- setdiff(colnames(tpm_axi_PG_B1), c("Geneid", "Chr"))
colnames(tpm_axi_PG_B1)[colnames(tpm_axi_PG_B1) %in% sample_cols] <- paste0("axi_B1.", sample_cols)

head(tpm_axi_PG_A, 2)

# Clean col names for AXX sample
colnames(tpm_axx_A1)[11] <- "axx_A1.AXX.TA.O.5.A1"
colnames(tpm_axx_A3)[10] <- "axx_A1.AXX.TA.O.5.A3"

# Remove AXX_BG samples
bg_cols_A1 <- grep("\\.BG\\.", colnames(tpm_axx_A1))
tpm_axx_A1 <- tpm_axx_A1[, -bg_cols]
colnames(tpm_axx_A1)

bg_cols_A3 <- grep("\\.BG\\.", colnames(tpm_axx_A3))
tpm_axx_A3 <- tpm_axx_A3[, -bg_cols]
colnames(tpm_axx_A3)

# Save cleaned TPM df
#for (obj in ls(pattern = "^tpm_")) {
 # df <- get(obj)
  #out_file <- paste0(obj, ".tsv")
  # save
  #write_tsv(df, file.path("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned/cleaned_tpm", out_file))
#}


# Define samples ----------------------------------------------------------

## axg_A1
axg_A1_L <- grep("\\.AXG\\.[^.]+\\.L\\.", colnames(tpm_axg_A1), value = TRUE)
axg_A1_O <- grep("\\.AXG\\.[^.]+\\.O\\.", colnames(tpm_axg_A1), value = TRUE)

## axg_B
axg_B_L <- grep("\\.AXG\\.[^.]+\\.L\\.", colnames(tpm_axg_B), value = TRUE)
axg_B_O <- grep("\\.AXG\\.[^.]+\\.O\\.", colnames(tpm_axg_B), value = TRUE)

## axp_A1 - separate MK and WB populations
axp_A1_L_MK <- grep("\\.AXP\\.MK\\.L\\.", colnames(tpm_axp_A1), value = TRUE)
axp_A1_O_MK <- grep("\\.AXP\\.MK\\.O\\.", colnames(tpm_axp_A1), value = TRUE)
axp_A1_L_WB <- grep("\\.AXP\\.WB\\.L\\.", colnames(tpm_axp_A1), value = TRUE)
axp_A1_O_WB <- grep("\\.AXP\\.WB\\.O\\.", colnames(tpm_axp_A1), value = TRUE)

## axp_B - separate MK and WB populations
axp_B_L_MK <- grep("\\.AXP\\.MK\\.L\\.", colnames(tpm_axp_B), value = TRUE)
axp_B_O_MK <- grep("\\.AXP\\.MK\\.O\\.", colnames(tpm_axp_B), value = TRUE)
axp_B_L_WB <- grep("\\.AXP\\.WB\\.L\\.", colnames(tpm_axp_B), value = TRUE)
axp_B_O_WB <- grep("\\.AXP\\.WB\\.O\\.", colnames(tpm_axp_B), value = TRUE)

## axi WB - A
axi_WB_A_L <- grep("\\.AXI\\.WB\\.L\\.", colnames(tpm_axi_WB_A), value = TRUE)
axi_WB_A_O <- grep("\\.AXI\\.WB\\.O\\.", colnames(tpm_axi_WB_A), value = TRUE)

## axi WB - B1
axi_WB_B1_L <- grep("\\.AXI\\.WB\\.L\\.", colnames(tpm_axi_WB_B1), value = TRUE)
axi_WB_B1_O <- grep("\\.AXI\\.WB\\.O\\.", colnames(tpm_axi_WB_B1), value = TRUE)

## axi PG - A
axi_PG_A_L <- grep("\\.AXI\\.PG\\.L\\.", colnames(tpm_axi_PG_A), value = TRUE)
axi_PG_A_O <- grep("\\.AXI\\.PG\\.O\\.", colnames(tpm_axi_PG_A), value = TRUE)

## axi PG - B1
axi_PG_B1_L <- grep("\\.AXI\\.PG\\.L\\.", colnames(tpm_axi_PG_B1), value = TRUE)
axi_PG_B1_O <- grep("\\.AXI\\.PG\\.O\\.", colnames(tpm_axi_PG_B1), value = TRUE)

## axx_A1 - separate TA, AB, and WB populations
axx_A1_L_TA <- grep("\\.AXX\\.TA\\.L\\.", colnames(tpm_axx_A1), value = TRUE)
axx_A1_O_TA <- grep("\\.AXX\\.TA\\.O\\.", colnames(tpm_axx_A1), value = TRUE)
axx_A1_L_AB <- grep("\\.AXX\\.AB\\.L\\.", colnames(tpm_axx_A1), value = TRUE)
axx_A1_O_AB <- grep("\\.AXX\\.AB\\.O\\.", colnames(tpm_axx_A1), value = TRUE)
axx_A1_L_WB <- grep("\\.AXX\\.WB\\.L\\.", colnames(tpm_axx_A1), value = TRUE)
axx_A1_O_WB <- grep("\\.AXX\\.WB\\.O\\.", colnames(tpm_axx_A1), value = TRUE)

## axx_A3 - separate TA, AB, and WB populations
axx_A3_L_TA <- grep("\\.AXX\\.TA\\.L\\.", colnames(tpm_axx_A3), value = TRUE)
axx_A3_O_TA <- grep("\\.AXX\\.TA\\.O\\.", colnames(tpm_axx_A3), value = TRUE)
axx_A3_L_AB <- grep("\\.AXX\\.AB\\.L\\.", colnames(tpm_axx_A3), value = TRUE)
axx_A3_O_AB <- grep("\\.AXX\\.AB\\.O\\.", colnames(tpm_axx_A3), value = TRUE)
axx_A3_L_WB <- grep("\\.AXX\\.WB\\.L\\.", colnames(tpm_axx_A3), value = TRUE)
axx_A3_O_WB <- grep("\\.AXX\\.WB\\.O\\.", colnames(tpm_axx_A3), value = TRUE)

## cli
cli_TP_L <- grep("\\.CLF\\.[^.]+\\.L\\.", colnames(tpm_cli_TP), value = TRUE)
cli_TP_O <- grep("\\.CLF\\.[^.]+\\.O\\.", colnames(tpm_cli_TP), value = TRUE)


# Filter genes with TPM>1 in majority of the reps per tissue/lineage ------------------
## (i.e., at least three libraries for four replicates, and two libraries for three replicates)

# Function to filter 
filter_genes <- function(df, L_cols, O_cols){
  min_reps <- function(cols) ifelse(length(cols) >= 4, 3, 2)
  df %>% 
    filter(
      rowSums(across(all_of(L_cols)) > 1, na.rm = T) >= min_reps(L_cols),
      rowSums(across(all_of(O_cols)) > 1, na.rm = T) >= min_reps(O_cols)
    )
}

# Apply to all df
axg_A1_filt  <- filter_genes(tpm_axg_A1,  axg_A1_L,  axg_A1_O)
axg_B_filt   <- filter_genes(tpm_axg_B,   axg_B_L,   axg_B_O)
axp_A1_MK_filt  <- filter_genes(tpm_axp_A1,  axp_A1_L_MK,    axp_A1_O_MK)
axp_A1_WB_filt  <- filter_genes(tpm_axp_A1,  axp_A1_L_WB,    axp_A1_O_WB)
axp_B_MK_filt <- filter_genes(tpm_axp_B,   axp_B_L_MK,     axp_B_O_MK)
axp_B_WB_filt  <- filter_genes(tpm_axp_B,   axp_B_L_WB,     axp_B_O_WB)
axi_WB_A_filt  <- filter_genes(tpm_axi_WB_A,  axi_WB_A_L,  axi_WB_A_O)
axi_WB_B1_filt <- filter_genes(tpm_axi_WB_B1, axi_WB_B1_L, axi_WB_B1_O)
axi_PG_A_filt  <- filter_genes(tpm_axi_PG_A,  axi_PG_A_L,  axi_PG_A_O)
axi_PG_B1_filt <- filter_genes(tpm_axi_PG_B1, axi_PG_B1_L, axi_PG_B1_O)
axx_A1_filt_TA <- filter_genes(tpm_axx_A1, axx_A1_L_TA, axx_A1_O_TA)
axx_A1_filt_AB <- filter_genes(tpm_axx_A1, axx_A1_L_AB, axx_A1_O_AB)
axx_A1_filt_WB <- filter_genes(tpm_axx_A1, axx_A1_L_WB, axx_A1_O_WB)
axx_A3_filt_TA <- filter_genes(tpm_axx_A3, axx_A3_L_TA, axx_A3_O_TA)
axx_A3_filt_AB <- filter_genes(tpm_axx_A3, axx_A3_L_AB, axx_A3_O_AB)
axx_A3_filt_WB <- filter_genes(tpm_axx_A3, axx_A3_L_WB, axx_A3_O_WB)
cli_TP_filt  <- filter_genes(tpm_cli_TP,  cli_TP_L,  cli_TP_O)

# Count genes filtered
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
  gene_counts(tpm_axg_A1,    axg_A1_filt,         "axg_A1"),
  gene_counts(tpm_axg_B,     axg_B_filt,          "axg_B"),
  gene_counts(tpm_axp_A1,    axp_A1_MK_filt,      "axp_A1_MK"),
  gene_counts(tpm_axp_A1,    axp_A1_WB_filt,      "axp_A1_WB"),
  gene_counts(tpm_axp_B,     axp_B_MK_filt,       "axp_B_MK"),
  gene_counts(tpm_axp_B,     axp_B_WB_filt,       "axp_B_WB"),
  gene_counts(tpm_axi_WB_A,  axi_WB_A_filt,       "axi_WB_A"),
  gene_counts(tpm_axi_WB_B1, axi_WB_B1_filt,      "axi_WB_B1"),
  gene_counts(tpm_axi_PG_A,  axi_PG_A_filt,       "axi_PG_A"),
  gene_counts(tpm_axi_PG_B1, axi_PG_B1_filt,      "axi_PG_B1"),
  gene_counts(tpm_axx_A1,    axx_A1_filt_TA,      "axx_A1_TA"),
  gene_counts(tpm_axx_A1,    axx_A1_filt_AB,      "axx_A1_AB"),
  gene_counts(tpm_axx_A1,    axx_A1_filt_WB,      "axx_A1_WB"),
  gene_counts(tpm_axx_A3,    axx_A3_filt_TA,      "axx_A3_TA"),
  gene_counts(tpm_axx_A3,    axx_A3_filt_AB,      "axx_A3_AB"),
  gene_counts(tpm_axx_A3,    axx_A3_filt_WB,      "axx_A3_WB"),
  gene_counts(tpm_cli_TP,    cli_TP_filt,         "cli_TP")
)

print(gene_count_summary)


# Average TPM -------------------------------------------------------------

# Function to average TPM
avg_tpm <- function(df, L_cols, O_cols) {
  df %>%
    mutate(
      avg_L = rowMeans(select(., all_of(L_cols)), na.rm = TRUE),
      avg_O = rowMeans(select(., all_of(O_cols)), na.rm = TRUE)
    ) %>%
    select(Geneid, Chr, avg_L, avg_O)
}

# Calculate avg TPM
axg_A1_avg     <- avg_tpm(axg_A1_filt,     axg_A1_L,     axg_A1_O)
axg_B_avg      <- avg_tpm(axg_B_filt,      axg_B_L,      axg_B_O)
axp_A1_MK_avg  <- avg_tpm(axp_A1_MK_filt, axp_A1_L_MK,  axp_A1_O_MK)
axp_A1_WB_avg  <- avg_tpm(axp_A1_WB_filt, axp_A1_L_WB,  axp_A1_O_WB)
axp_B_MK_avg   <- avg_tpm(axp_B_MK_filt,  axp_B_L_MK,   axp_B_O_MK)
axp_B_WB_avg   <- avg_tpm(axp_B_WB_filt,  axp_B_L_WB,   axp_B_O_WB)
axi_WB_A_avg   <- avg_tpm(axi_WB_A_filt,  axi_WB_A_L,   axi_WB_A_O)
axi_WB_B1_avg  <- avg_tpm(axi_WB_B1_filt, axi_WB_B1_L,  axi_WB_B1_O)
axi_PG_A_avg   <- avg_tpm(axi_PG_A_filt,  axi_PG_A_L,   axi_PG_A_O)
axi_PG_B1_avg  <- avg_tpm(axi_PG_B1_filt, axi_PG_B1_L,  axi_PG_B1_O)
axx_A1_TA_avg  <- avg_tpm(axx_A1_filt_TA, axx_A1_L_TA,  axx_A1_O_TA)
axx_A1_AB_avg  <- avg_tpm(axx_A1_filt_AB, axx_A1_L_AB,  axx_A1_O_AB)
axx_A1_WB_avg  <- avg_tpm(axx_A1_filt_WB, axx_A1_L_WB,  axx_A1_O_WB)
axx_A3_TA_avg  <- avg_tpm(axx_A3_filt_TA, axx_A3_L_TA,  axx_A3_O_TA)
axx_A3_AB_avg  <- avg_tpm(axx_A3_filt_AB, axx_A3_L_AB,  axx_A3_O_AB)
axx_A3_WB_avg  <- avg_tpm(axx_A3_filt_WB, axx_A3_L_WB,  axx_A3_O_WB)
cli_TP_avg     <- avg_tpm(cli_TP_filt,    cli_TP_L,     cli_TP_O)

# Summarize mean/median TPM per dataset x ChrType x tissues
summary_avg_tpm <- bind_rows(
  axg_A1 = axg_A1_avg, axg_B  = axg_B_avg,
  axp_A1_MK = axp_A1_MK_avg, axp_B_MK  = axp_B_MK_avg,
  axp_A1_WB  = axp_A1_WB_avg,  axp_B_WB = axp_B_WB_avg,
  axi_WB_A  = axi_WB_A_avg,  axi_WB_B1 = axi_WB_B1_avg,
  axi_PG_A  = axi_PG_A_avg,  axi_PG_B1 = axi_PG_B1_avg,
  axx_A1_TA = axx_A1_TA_avg, axx_A1_AB = axx_A1_AB_avg, axx_A1_WB = axx_A1_WB_avg,
  axx_A3_TA = axx_A3_TA_avg, axx_A3_AB = axx_A3_AB_avg, axx_A3_WB = axx_A3_WB_avg,
  cli_TP = cli_TP_avg, .id = "dataset") %>% 
  pivot_longer(cols = c(avg_L, avg_O), names_to = "tissue", values_to = "avg_TPM") %>% 
  mutate(tissue = recode(tissue, avg_L = "leg", avg_O = "ovary")) %>% 
  group_by(dataset, tissue) %>% 
  summarise(
    mean_TPM = mean(avg_TPM, na.rm = TRUE),
    median_TPM = median(avg_TPM, na.rm = TRUE),
    n_genes = n(),
    .groups = "drop"
  )

summary_avg_tpm


# Log2TPM + 1 ---------------------------------------------------------------

log2_avg <- function(df){
  df %>% 
    mutate(log2_L = log2(avg_L + 1), 
           log2_O = log2(avg_O + 1))
}

axg_A1_log2  <- log2_avg(axg_A1_avg)
axg_B_log2   <- log2_avg(axg_B_avg)
axp_A1_MK_log2 <- log2_avg(axp_A1_MK_avg)
axp_A1_WB_log2 <- log2_avg(axp_A1_WB_avg)
axp_B_MK_log2  <- log2_avg(axp_B_MK_avg)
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
cli_TP_log2  <- log2_avg(cli_TP_avg)

# Save log2 TPM dfs
#write_tsv(axg_A1_log2, file.path("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned", "axg_A1_eagle_gene_counts_cleaned_log2TPM.tsv"))
#write_tsv(axg_B_log2, file.path("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned", "axg_B_eagle_gene_counts_cleaned_log2TPM.tsv"))
#write_tsv(axp_A1_log2, file.path("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned", "axp_A1_eagle_gene_counts_cleaned_log2TPM.tsv"))
#write_tsv(axp_B_log2, file.path("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned", "axp_B_eagle_gene_counts_cleaned_log2TPM.tsv"))
#write_tsv(axi_WB_A_log2,  file.path("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned", "axi_WB_A_eagle_gene_counts_cleaned_log2TPM.tsv"))
#write_tsv(axi_WB_B1_log2, file.path("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned", "axi_WB_B1_eagle_gene_counts_cleaned_log2TPM.tsv"))
#write_tsv(axi_PG_A_log2,  file.path("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned", "axi_PG_A_eagle_gene_counts_cleaned_log2TPM.tsv"))
#write_tsv(axi_PG_B1_log2, file.path("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned", "axi_PG_B1_eagle_gene_counts_cleaned_log2TPM.tsv"))
#write_tsv(axx_A1_log2, file.path("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned", "axx_A1_eagle_gene_counts_cleaned_log2TPM.tsv"))
#write_tsv(axx_A3_log2, file.path("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned", "axx_A3_eagle_gene_counts_cleaned_log2TPM.tsv"))
#write_tsv(cli_TP_log2, file.path("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned", "cli_TP_eagle_gene_counts_cleaned_log2TPM.tsv"))


# Subset to single-copy homoeologous genes per lineage ----------------------------

# All three OG tables are the same file, so just read once
ogs <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/orthofinder/results/Results_May02/Orthogroups/SCO_axg_axp_axi_allhaps.tsv",
                  delim = "\t") %>%
  as.data.frame() %>%
  mutate(across(-Orthogroup, ~str_remove(.x, "\\.t\\d+$")))

# Assign to all three (they're identical)
axg_ogs_A1vB <- ogs
axi_ogs_AvB1 <- ogs
axp_ogs_A1vB <- ogs

# Subset each species to their orthologs (same as before) 
axg_A1_ortho    <- subset_ortho(axg_A1_log2,    ogs, "axg_A1")
axg_B_ortho     <- subset_ortho(axg_B_log2,     ogs, "axg_A3_B")

axp_A1_MK_ortho <- subset_ortho(axp_A1_MK_log2, ogs, "axp_A1")
axp_B_MK_ortho  <- subset_ortho(axp_B_MK_log2,  ogs, "axp_B")
axp_A1_WB_ortho <- subset_ortho(axp_A1_WB_log2, ogs, "axp_A1")
axp_B_WB_ortho  <- subset_ortho(axp_B_WB_log2,  ogs, "axp_B")

axi_WB_A_ortho  <- subset_ortho(axi_WB_A_log2,  ogs, "axi_A")
axi_WB_B1_ortho <- subset_ortho(axi_WB_B1_log2, ogs, "axi_B1")
axi_PG_A_ortho  <- subset_ortho(axi_PG_A_log2,  ogs, "axi_A")
axi_PG_B1_ortho <- subset_ortho(axi_PG_B1_log2, ogs, "axi_B1")

# Find the shared orthogroup set across ALL species/haplotypes
shared_all <- Reduce(intersect, list(
  axg_A1_ortho$Orthogroup,
  axg_B_ortho$Orthogroup,
  axp_A1_MK_ortho$Orthogroup,
  axp_B_MK_ortho$Orthogroup,
  axp_A1_WB_ortho$Orthogroup,
  axp_B_WB_ortho$Orthogroup,
  axi_WB_A_ortho$Orthogroup,
  axi_WB_B1_ortho$Orthogroup,
  axi_PG_A_ortho$Orthogroup,
  axi_PG_B1_ortho$Orthogroup
))

message("Orthogroups retained after global intersection: ", length(shared_all)) #3486

# Filter all dfs to the same shared set
all_ortho_dfs <- list(
  axg_A1_ortho, axg_B_ortho,
  axp_A1_MK_ortho, axp_B_MK_ortho,
  axp_A1_WB_ortho, axp_B_WB_ortho,
  axi_WB_A_ortho, axi_WB_B1_ortho,
  axi_PG_A_ortho, axi_PG_B1_ortho
)

filtered <- lapply(all_ortho_dfs, function(df) df %>% filter(Orthogroup %in% shared_all))

# Unpack back to named objects
list2env(setNames(filtered, c(
  "axg_A1_ortho", "axg_B_ortho",
  "axp_A1_MK_ortho", "axp_B_MK_ortho",
  "axp_A1_WB_ortho", "axp_B_WB_ortho",
  "axi_WB_A_ortho", "axi_WB_B1_ortho",
  "axi_PG_A_ortho", "axi_PG_B1_ortho"
)), envir = .GlobalEnv)

# Verify all have the same number of rows
sapply(filtered, nrow)

# Gene count summaries:

gene_counts <- function(raw, filt, name) {
  tibble(
    dataset            = name,
    n_log2TPM_df       = nrow(raw),
    n_ortho_log2TPM_df = nrow(filt),
    n_removed          = n_log2TPM_df - n_ortho_log2TPM_df,
    pct_kept           = round(n_ortho_log2TPM_df / n_log2TPM_df * 100, 1)
  )
}

gene_count_summary <- bind_rows(
  gene_counts(axg_A1_log2,    axg_A1_ortho,    "axg_A1"),
  gene_counts(axg_B_log2,     axg_B_ortho,     "axg_B"),
  gene_counts(axp_A1_MK_log2, axp_A1_MK_ortho, "axp_A1_MK"),
  gene_counts(axp_A1_WB_log2, axp_A1_WB_ortho, "axp_A1_WB"),
  gene_counts(axp_B_MK_log2,  axp_B_MK_ortho,  "axp_B_MK"),
  gene_counts(axp_B_WB_log2,  axp_B_WB_ortho,  "axp_B_WB"),
  gene_counts(axi_WB_A_log2,  axi_WB_A_ortho,  "axi_WB_A"),
  gene_counts(axi_WB_B1_log2, axi_WB_B1_ortho, "axi_WB_B1"),
  gene_counts(axi_PG_A_log2,  axi_PG_A_ortho,  "axi_PG_A"),
  gene_counts(axi_PG_B1_log2, axi_PG_B1_ortho, "axi_PG_B1")
)

print(gene_count_summary)


# Plot log2TPM using diff orthologs per lineage - violin plot -----------------------------------------------------

# Function to convert into long df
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
  to_long(axg_A1_ortho,    "AXG",    "A1"),
  to_long(axg_B_ortho,     "AXG",    "B"),
  to_long(axp_A1_MK_ortho, "AXP_MK", "A1"),
  to_long(axp_B_MK_ortho,  "AXP_MK", "B"),
  to_long(axp_A1_WB_ortho, "AXP_WB", "A1"),
  to_long(axp_B_WB_ortho,  "AXP_WB", "B"),
  to_long(axi_WB_A_ortho,  "AXI_WB", "A"),
  to_long(axi_WB_B1_ortho, "AXI_WB", "B1"),
  to_long(axi_PG_A_ortho,  "AXI_PG", "A"),
  to_long(axi_PG_B1_ortho, "AXI_PG", "B1")
)

head(all_ortho_TPM_long)
table(all_ortho_TPM_long$tissue)


# Filter to each species group
axg_long <- all_ortho_TPM_long %>% filter(grepl("^AXG", lineage))
axp_long <- all_ortho_TPM_long %>% filter(grepl("^AXP", lineage))
axi_long <- all_ortho_TPM_long %>% filter(grepl("^AXI", lineage))
axg_axp_axi_long <- bind_rows(axg_long, axp_long, axi_long)

# Colour pallette
hap_colours <- c(
  "A1" = "#4A7BB7",  "A"  = "#4A7BB7",  "A3" = "#F0A500",
  "B"  = "#D76C6C",  "B1" = "#D76C6C"
)

hap_colours_group <- c(
  "AXG_A1"    = "#4A7BB7", "AXG_B"     = "#D76C6C",
  "AXP_MK_A1" = "#4A7BB7", "AXP_MK_B"  = "#D76C6C",
  "AXP_WB_A1" = "#4A7BB7", "AXP_WB_B"  = "#D76C6C",
  "AXI_WB_A"  = "#4A7BB7", "AXI_WB_B1" = "#D76C6C",
  "AXI_PG_A"  = "#4A7BB7", "AXI_PG_B1" = "#D76C6C"
)



#AXG, AXP, AXI plot 

comparisons_axg_axp_axi <- list(
  c("AXG_A1",    "AXG_B"),
  c("AXP_MK_A1", "AXP_MK_B"),
  c("AXP_WB_A1", "AXP_WB_B"),
  c("AXI_WB_A",  "AXI_WB_B1"),
  c("AXI_PG_A",  "AXI_PG_B1"))
  
stats_axg_axp_axi <- axg_axp_axi_long %>%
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

write.table(stats_axg_axp_axi, "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/2_log2TPM_plots/stats_axg_axp_axi_commonOrtho.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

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
  y_positions <- rep(y_max + 2, n_comp)  # all brackets at same height
  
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
    title                = paste("AXG + AXP + AXI -", tissue_val),
    ggtheme              = theme_classic(base_size = 12)
  ) +
    scale_color_manual(values = hap_colours_group, aesthetics = c("colour", "fill")) +
    geom_signif(
      comparisons      = comparisons_axg_axp_axi,
      annotations      = labels,
      y_position       = y_positions,
      map_signif_level = FALSE,
      tip_length       = 0.02,
      textsize         = 2.5
    ) +
    coord_cartesian(ylim = c(0, y_max + 6))  # extra room for annotation text
}


plot_leg   <- make_axg_axp_axi_plot("Leg")
plot_ovary <- make_axg_axp_axi_plot("Ovary")


ggsave("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/2_log2TPM_plots/axg_axp_axi_log2TPM_leg_commonOrtho.pdf", plot_leg, width = 12, height = 7)
ggsave("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/2_log2TPM_plots/axg_axp_axi_log2TPM_ovary_commonOrtho.pdf", plot_ovary, width = 12, height = 7)





