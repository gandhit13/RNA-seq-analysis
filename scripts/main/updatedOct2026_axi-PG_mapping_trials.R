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
library(patchwork)
library(UpSetR)

setwd("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC")


# Paths shared with MAIN__partheno_DESeq2 ----------------------------------

SCO_FILE       <- "/nesi/nobackup/ga02470/rnaseq_map/orthofinder/results/Results_May02/Orthogroups/SCO_axg_axp_axi_allhaps.tsv"
OG_REMOVE_FILE <- "/nesi/nobackup/ga02470/gene_trees/rephasing_HEB_OGgenes/OGs_to_remove_from_DESeq2.txt"

# 6,528 OGs used in the main analysis
MAIN_OGS_FILE  <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/2_commonOrtho_paj0.5_min10counts/common_ogs_vcf_filtOG.rds"

# Output for this mapping trial
OUT_TRIAL <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/mapping_trials_filtOG_padj0.05_min10counts"
dir.create(OUT_TRIAL, showWarnings = FALSE, recursive = TRUE)


# Load non-reciprocally monophyletic (NRM) OGs to remove ------------------

og_remove <- readLines(OG_REMOVE_FILE)
og_remove <- og_remove[og_remove != ""]
cat("NRM OGs to remove:", length(og_remove), "\n") # 998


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
tpm_eagle_vcf_A <- load_tpm("/nesi/nobackup/ga02470/rnaseq_map/counts_eagleVCF/raw_counts/axi_PG_A_eagleVCF_gene_counts_tpm.txt", "eagle_vcf_A")
tpm_eagle_vcf_B1 <- load_tpm("/nesi/nobackup/ga02470/rnaseq_map/counts_eagleVCF/raw_counts/axi_PG_B1_eagleVCF_gene_counts_tpm.txt", "eagle_vcf_B1")

tpm_star_A <- load_tpm("/nesi/nobackup/ga02470/rnaseq_map/axi/axi_PG_1_star/featurecounts_Star/axi_A_star_gene_counts_tpm.txt", "star_A")
tpm_star_B1 <- load_tpm("/nesi/nobackup/ga02470/rnaseq_map/axi/axi_PG_1_star/featurecounts_Star/axi_B1_star_gene_counts_tpm.txt", "star_B1")

tpm_eagle_ngi_A  <- load_tpm("/nesi/nobackup/ga02470/rnaseq_map/axi/axi_PG_3_counts/axi_A_eagle_gene_counts_tpm.txt",  "eagle_ngi_A")
tpm_eagle_ngi_B1 <- load_tpm("/nesi/nobackup/ga02470/rnaseq_map/axi/axi_PG_3_counts/axi_B1_eagle_gene_counts_tpm.txt", "eagle_ngi_B1")

# Clean col names
clean_tpm_colnames <- function(df) {
  colnames(df) <- gsub(
    "^(\\w+)\\.X\\.nesi.*\\.(V[0-9]+_L[0-9]+_[0-9]+_AXI\\.PG\\.[A-Z]\\.[0-9]+).*$",
    "\\1.\\2",
    colnames(df)
  )
  df
}

tpm_eagle_vcf_A  <- clean_tpm_colnames(tpm_eagle_vcf_A)
tpm_eagle_vcf_B1 <- clean_tpm_colnames(tpm_eagle_vcf_B1)
tpm_star_A       <- clean_tpm_colnames(tpm_star_A)
tpm_star_B1      <- clean_tpm_colnames(tpm_star_B1)
tpm_eagle_ngi_A  <- clean_tpm_colnames(tpm_eagle_ngi_A)
tpm_eagle_ngi_B1 <- clean_tpm_colnames(tpm_eagle_ngi_B1)



# Define samples ----------------------------------------------------------

eagle_vcf_A_L  <- grep("\\.AXI\\.[^.]+\\.L\\.", colnames(tpm_eagle_vcf_A),  value = TRUE)
eagle_vcf_A_O  <- grep("\\.AXI\\.[^.]+\\.O\\.", colnames(tpm_eagle_vcf_A),  value = TRUE)
eagle_vcf_B1_L <- grep("\\.AXI\\.[^.]+\\.L\\.", colnames(tpm_eagle_vcf_B1), value = TRUE)
eagle_vcf_B1_O <- grep("\\.AXI\\.[^.]+\\.O\\.", colnames(tpm_eagle_vcf_B1), value = TRUE)

star_A_L  <- grep("\\.L\\.", colnames(tpm_star_A),  value = TRUE)
star_A_O  <- grep("\\.O\\.", colnames(tpm_star_A),  value = TRUE)
star_B1_L <- grep("\\.L\\.", colnames(tpm_star_B1), value = TRUE)
star_B1_O <- grep("\\.O\\.", colnames(tpm_star_B1), value = TRUE)

eagle_ngi_A_L  <- grep("\\.L\\.", colnames(tpm_eagle_ngi_A),  value = TRUE)
eagle_ngi_A_O  <- grep("\\.O\\.", colnames(tpm_eagle_ngi_A),  value = TRUE)
eagle_ngi_B1_L <- grep("\\.L\\.", colnames(tpm_eagle_ngi_B1), value = TRUE)
eagle_ngi_B1_O <- grep("\\.O\\.", colnames(tpm_eagle_ngi_B1), value = TRUE)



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
eagle_vcf_A_filt  <- filter_genes(tpm_eagle_vcf_A,  eagle_vcf_A_L,  eagle_vcf_A_O)
eagle_vcf_B1_filt <- filter_genes(tpm_eagle_vcf_B1, eagle_vcf_B1_L, eagle_vcf_B1_O)

star_A_filt  <- filter_genes(tpm_star_A,  star_A_L,  star_A_O)
star_B1_filt <- filter_genes(tpm_star_B1, star_B1_L, star_B1_O)

eagle_ngi_A_filt  <- filter_genes(tpm_eagle_ngi_A,  eagle_ngi_A_L,  eagle_ngi_A_O)
eagle_ngi_B1_filt <- filter_genes(tpm_eagle_ngi_B1, eagle_ngi_B1_L, eagle_ngi_B1_O)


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
  gene_counts(tpm_eagle_vcf_A,  eagle_vcf_A_filt,  "eagle_vcf_A"),
  gene_counts(tpm_eagle_vcf_B1, eagle_vcf_B1_filt, "eagle_vcf_B1"),
  gene_counts(tpm_star_A,       star_A_filt,        "star_A"),
  gene_counts(tpm_star_B1,      star_B1_filt,       "star_B1"),
  gene_counts(tpm_eagle_ngi_A,  eagle_ngi_A_filt,   "eagle_ngi_A"),
  gene_counts(tpm_eagle_ngi_B1, eagle_ngi_B1_filt,  "eagle_ngi_B1")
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
eagle_vcf_A_avg  <- avg_tpm(eagle_vcf_A_filt,  eagle_vcf_A_L,  eagle_vcf_A_O)
eagle_vcf_B1_avg <- avg_tpm(eagle_vcf_B1_filt, eagle_vcf_B1_L, eagle_vcf_B1_O)

star_A_avg  <- avg_tpm(star_A_filt,  star_A_L,  star_A_O)
star_B1_avg <- avg_tpm(star_B1_filt, star_B1_L, star_B1_O)

eagle_ngi_A_avg  <- avg_tpm(eagle_ngi_A_filt,  eagle_ngi_A_L,  eagle_ngi_A_O)
eagle_ngi_B1_avg <- avg_tpm(eagle_ngi_B1_filt, eagle_ngi_B1_L, eagle_ngi_B1_O)

# Summarize mean/median TPM per dataset x tissue
summary_avg_tpm <- bind_rows(
  eagle_vcf_A  = eagle_vcf_A_avg,
  eagle_vcf_B1 = eagle_vcf_B1_avg,
  star_A       = star_A_avg,
  star_B1      = star_B1_avg,
  eagle_ngi_A  = eagle_ngi_A_avg,
  eagle_ngi_B1 = eagle_ngi_B1_avg,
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

# Log2TPM + 1 ---------------------------------------------------------------

log2_avg <- function(df) {
  df %>%
    mutate(
      log2_L = log2(avg_L + 1),
      log2_O = log2(avg_O + 1)
    )
}

eagle_vcf_A_log2  <- log2_avg(eagle_vcf_A_avg)
eagle_vcf_B1_log2 <- log2_avg(eagle_vcf_B1_avg)

star_A_log2  <- log2_avg(star_A_avg)
star_B1_log2 <- log2_avg(star_B1_avg)

eagle_ngi_A_log2  <- log2_avg(eagle_ngi_A_avg)
eagle_ngi_B1_log2 <- log2_avg(eagle_ngi_B1_avg)



# Subset to single-copy homoeologous genes per lineage ----------------------------

# All three OG tables are the same file, so just read once
axi_ogs <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/orthofinder/results/Results_May02/Orthogroups/SCO_axi_AvB1.tsv",
                      delim = "\t") %>%
  as.data.frame() %>%
  mutate(across(-Orthogroup, ~str_remove(.x, "\\.t\\d+$")))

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

# Subset each log2 df to SCO orthologs
eagle_vcf_A_ortho  <- subset_to_sco(eagle_vcf_A_log2,  axi_ogs, "axi_A",  c("avg_L", "avg_O", "log2_L", "log2_O"))
eagle_vcf_B1_ortho <- subset_to_sco(eagle_vcf_B1_log2, axi_ogs, "axi_B1", c("avg_L", "avg_O", "log2_L", "log2_O"))

star_A_ortho  <- subset_to_sco(star_A_log2,  axi_ogs, "axi_A",  c("avg_L", "avg_O", "log2_L", "log2_O"))
star_B1_ortho <- subset_to_sco(star_B1_log2, axi_ogs, "axi_B1", c("avg_L", "avg_O", "log2_L", "log2_O"))

eagle_ngi_A_ortho  <- subset_to_sco(eagle_ngi_A_log2,  axi_ogs, "axi_A",  c("avg_L", "avg_O", "log2_L", "log2_O"))
eagle_ngi_B1_ortho <- subset_to_sco(eagle_ngi_B1_log2, axi_ogs, "axi_B1", c("avg_L", "avg_O", "log2_L", "log2_O"))


# Find shared orthogroups between A and B1 for each method, minus NRM OGs
shared_eagle_vcf <- setdiff(intersect(eagle_vcf_A_ortho$Orthogroup, eagle_vcf_B1_ortho$Orthogroup), og_remove)
shared_star      <- setdiff(intersect(star_A_ortho$Orthogroup,      star_B1_ortho$Orthogroup),      og_remove)
shared_eagle_ngi <- setdiff(intersect(eagle_ngi_A_ortho$Orthogroup, eagle_ngi_B1_ortho$Orthogroup), og_remove)

message("Shared orthogroups eagle_vcf (NRM removed): ", length(shared_eagle_vcf)) #6023
message("Shared orthogroups star (NRM removed): ",      length(shared_star)) #6927
message("Shared orthogroups eagle_ngi (NRM removed): ", length(shared_eagle_ngi)) #6499

# Filter to shared set per method
eagle_vcf_A_ortho  <- eagle_vcf_A_ortho  %>% filter(Orthogroup %in% shared_eagle_vcf)
eagle_vcf_B1_ortho <- eagle_vcf_B1_ortho %>% filter(Orthogroup %in% shared_eagle_vcf)

star_A_ortho  <- star_A_ortho  %>% filter(Orthogroup %in% shared_star)
star_B1_ortho <- star_B1_ortho %>% filter(Orthogroup %in% shared_star)

eagle_ngi_A_ortho  <- eagle_ngi_A_ortho  %>% filter(Orthogroup %in% shared_eagle_ngi)
eagle_ngi_B1_ortho <- eagle_ngi_B1_ortho %>% filter(Orthogroup %in% shared_eagle_ngi)



# Plot log2TPM as violin plot -----------------------------------------------------

to_long <- function(df, method_val, subgenome_val) {
  df %>%
    select(Orthogroup, log2_L, log2_O) %>%
    pivot_longer(
      cols      = c(log2_L, log2_O),
      names_to  = "tissue",
      values_to = "log2TPM"
    ) %>%
    mutate(
      tissue     = recode(tissue, "log2_L" = "Leg", "log2_O" = "Ovary"),
      method     = method_val,
      subgenome  = subgenome_val,
      group      = paste(method_val, subgenome_val, sep = "_")
    )
}

all_methods_long <- bind_rows(
  to_long(eagle_vcf_A_ortho,  "eagle_vcf", "A"),
  to_long(eagle_vcf_B1_ortho, "eagle_vcf", "B1"),
  to_long(star_A_ortho,       "star",      "A"),
  to_long(star_B1_ortho,      "star",      "B1"),
  to_long(eagle_ngi_A_ortho,  "eagle_ngi", "A"),
  to_long(eagle_ngi_B1_ortho, "eagle_ngi", "B1")
)

hap_colours_group <- c(
  "eagle_vcf_A"  = "#4A7BB7", "eagle_vcf_B1" = "#D76C6C",
  "star_A"       = "#4A7BB7", "star_B1"      = "#D76C6C",
  "eagle_ngi_A"  = "#4A7BB7", "eagle_ngi_B1" = "#D76C6C"
)

method_order <- c("star_A", "star_B1", "eagle_ngi_A", "eagle_ngi_B1", "eagle_vcf_A", "eagle_vcf_B1")

comparisons_methods <- list(
  c("eagle_vcf_A", "eagle_vcf_B1"),
  c("star_A",      "star_B1"),
  c("eagle_ngi_A", "eagle_ngi_B1")
)

# Collect statistics
stats_methods <- all_methods_long %>%
  group_by(tissue, method) %>%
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
stats_methods
write.table(stats_methods,
            "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/2_log2TPM_plots/stats_mapping_methods_AvB1.tsv",
            sep = "\t", row.names = FALSE, quote = FALSE)


# Plot function

make_methods_plot <- function(tissue_val) {
  dat <- all_methods_long %>% 
    filter(tissue == tissue_val) %>%
    mutate(group = factor(group, levels = method_order))
 
  stats_tissue <- stats_methods %>% filter(tissue == tissue_val)
  
  # Method name for each bracket, e.g. c("eagle_vcf_A","eagle_vcf_B1") -> "eagle_vcf"
  bracket_methods <- sapply(comparisons_methods, function(x) sub("_A$", "", x[1]))
  labels <- stats_tissue$label[match(bracket_methods, stats_tissue$method)]
   
  y_max       <- max(dat$log2TPM, na.rm = TRUE)
  y_positions <- rep(y_max + 2, 3)
  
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
    title                = paste("A vs B1 mapping for AXI_PG -", tissue_val),
    ggtheme              = theme_classic(base_size = 12)
  ) +
    scale_color_manual(values = hap_colours_group, aesthetics = c("colour", "fill")) +
    geom_signif(
      comparisons      = comparisons_methods,
      annotations      = labels,
      y_position       = y_positions,
      map_signif_level = FALSE,
      tip_length       = 0.02,
      textsize         = 2.5
    ) +
    coord_cartesian(ylim = c(0, y_max + 10))
}


plot_leg   <- make_methods_plot("Leg")
plot_ovary <- make_methods_plot("Ovary")

plot_leg
plot_ovary

ggsave(file.path(OUT_TRIAL, "mapping_methods_axiAvB1_log2TPM_leg.pdf"),
       plot_leg,   width = 12, height = 7)
ggsave(file.path(OUT_TRIAL, "mapping_methods_axiAvB1_log2TPM_ovary.pdf"),
       plot_ovary, width = 12, height = 7)


# Load counts -------------------------------------------------------------

# Function to read and clean the count df
clean_one_file <- function(f, method, haplotype) {
  
  # read
  df <- read_delim(f, delim = "\t", comment = "#", col_types = cols())
  
  # get BAM columns (from featureCounts)
  bam_cols <- colnames(df)[7:ncol(df)]
  
  # extract sample ID - handles both naming conventions:
  # AXI-PG-L-3 style (star/eagle_ngi) and AXI-PG-L-3.A.ref.ref.bam style (eagle_vcf)
  new_names <- str_extract(bam_cols, "AXI-[A-Z]+-[A-Z]-[0-9]+")
  
  # fallback if regex fails
  new_names[is.na(new_names)] <- bam_cols[is.na(new_names)]
  
  # rename columns
  colnames(df)[7:ncol(df)] <- new_names
  
  # clean Chr + Strand
  df <- df %>%
    mutate(
      Chr    = map_chr(str_split(Chr,    ";"), 1),
      Strand = map_chr(str_split(Strand, ";"), 1)
    )
  
  # save
  out_file <- paste0(method, "_axi", haplotype, "_gene_counts_cleaned.tsv")
  #write_tsv(df, file.path("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned", out_file))
  
  return(df)
}


# run on all raw count files

counts_star_A       <- clean_one_file("/nesi/nobackup/ga02470/rnaseq_map/axi/axi_PG_1_star/featurecounts_Star/axi_A_star_gene_counts.txt",   "star",       "A")
counts_star_B1      <- clean_one_file("/nesi/nobackup/ga02470/rnaseq_map/axi/axi_PG_1_star/featurecounts_Star/axi_B1_star_gene_counts.txt",  "star",       "B1")

counts_eagle_ngi_A  <- clean_one_file("/nesi/nobackup/ga02470/rnaseq_map/axi/axi_PG_3_counts/axi_A_eagle_gene_counts.txt",                   "eagle_ngi",  "A")
counts_eagle_ngi_B1 <- clean_one_file("/nesi/nobackup/ga02470/rnaseq_map/axi/axi_PG_3_counts/axi_B1_eagle_gene_counts.txt",                  "eagle_ngi",  "B1")

# Same Eagle-VCF counts as MAIN section 2, so the VCF arm reproduces the main AXI_PG result
counts_eagle_vcf_A  <- clean_one_file("/nesi/nobackup/ga02470/rnaseq_map/counts_eagleVCF/raw_counts/axi_PG_A_eagleVCF_gene_counts.txt",  "eagle_vcf", "A")
counts_eagle_vcf_B1 <- clean_one_file("/nesi/nobackup/ga02470/rnaseq_map/counts_eagleVCF/raw_counts/axi_PG_B1_eagleVCF_gene_counts.txt", "eagle_vcf", "B1")

genes_by_threshold <- function(df, name) {
  sample_cols <- colnames(df)[7:ncol(df)]
  
  L1_col <- sample_cols[grepl("-L-1$", sample_cols)]
  O1_col <- sample_cols[grepl("-O-1$", sample_cols)]
  
  tibble(
    dataset              = name,
    n_total_genes        = nrow(df),
    n_genes_L1_gte10     = sum(df[, L1_col] >= 10, na.rm = TRUE),
    n_genes_O1_gte10     = sum(df[, O1_col] >= 10, na.rm = TRUE)
  )
}

gene_count_summary <- bind_rows(
  genes_by_threshold(counts_star_A,       "star_A"),
  genes_by_threshold(counts_star_B1,      "star_B1"),
  genes_by_threshold(counts_eagle_ngi_A,  "eagle_ngi_A"),
  genes_by_threshold(counts_eagle_ngi_B1, "eagle_ngi_B1"),
  genes_by_threshold(counts_eagle_vcf_A,  "eagle_vcf_A"),
  genes_by_threshold(counts_eagle_vcf_B1, "eagle_vcf_B1")
)

print(gene_count_summary)



# DESeq2 for all three mapping methods -------------------------------------
# Mirrors MAIN__partheno_DESeq2 sections 4-11:
#   same SCO table, NRM OG filter, >= 10 counts in >= smallestGroupSize samples,
#   paired design (~ sample_id + haplotype), padj <= 0.05

## Load single-copy orthologs (MAIN section 4) ----

sco <- read_delim(SCO_FILE, delim = "\t") %>%
  as.data.frame() %>%
  mutate(across(-Orthogroup, ~str_remove(.x, "\\.t\\d+$")))

cat("SCO dimensions:", dim(sco), "\n") # 8807


## Subset counts to SCO genes (MAIN section 5) ----

# Samples present in every method
axi_PG_sample_cols <- Reduce(intersect, list(
  grep("^AXI-PG-", colnames(counts_star_A),       value = TRUE),
  grep("^AXI-PG-", colnames(counts_eagle_ngi_A),  value = TRUE),
  grep("^AXI-PG-", colnames(counts_eagle_vcf_A),  value = TRUE)
))
cat("AXI_PG samples:", axi_PG_sample_cols, "\n")

subset_to_sco <- function(counts_df, sco_df, sco_col, sample_cols) {
  counts_df %>%
    filter(Geneid %in% sco_df[[sco_col]]) %>%
    left_join(sco_df %>% dplyr::select(Orthogroup, all_of(sco_col)),
              by = c("Geneid" = sco_col)) %>%
    filter(!is.na(Orthogroup)) %>%
    filter(rowSums(is.na(across(all_of(sample_cols)))) == 0) %>%
    dplyr::select(Orthogroup, all_of(sample_cols))
}

sco_counts <- list(
  star_A       = subset_to_sco(counts_star_A,       sco, "axi_A",  axi_PG_sample_cols),
  star_B1      = subset_to_sco(counts_star_B1,      sco, "axi_B1", axi_PG_sample_cols),
  eagle_ngi_A  = subset_to_sco(counts_eagle_ngi_A,  sco, "axi_A",  axi_PG_sample_cols),
  eagle_ngi_B1 = subset_to_sco(counts_eagle_ngi_B1, sco, "axi_B1", axi_PG_sample_cols),
  eagle_vcf_A  = subset_to_sco(counts_eagle_vcf_A,  sco, "axi_A",  axi_PG_sample_cols),
  eagle_vcf_B1 = subset_to_sco(counts_eagle_vcf_B1, sco, "axi_B1", axi_PG_sample_cols)
)

sapply(sco_counts, nrow)


## Common OGs and NRM filter ----

# OGs present in all three methods
common_ogs_trial <- Reduce(intersect, lapply(sco_counts, `[[`, "Orthogroup"))
cat("OGs shared by all methods:", length(common_ogs_trial), "\n") #8531

# Remove non-reciprocally monophyletic OGs
common_ogs_trial <- common_ogs_trial[!common_ogs_trial %in% og_remove]
cat("OGs after NRM filter:", length(common_ogs_trial), "\n") #7533

# Restrict to the 6,528 OGs of the main analysis, if saved
if (file.exists(MAIN_OGS_FILE)) {
  main_ogs <- readRDS(MAIN_OGS_FILE)
  common_ogs_trial <- main_ogs[main_ogs %in% common_ogs_trial]
  cat("OGs also in main analysis:", length(common_ogs_trial), "\n")
} else {
  cat("MAIN_OGS_FILE not found, using all NRM-filtered OGs shared by the three methods\n")
}

saveRDS(common_ogs_trial, file.path(OUT_TRIAL, "common_ogs_trial.rds"))

# Filter to common OGs in the same order
filter_common <- function(df, ogs) {
  df %>% filter(Orthogroup %in% ogs) %>%
    arrange(match(Orthogroup, ogs))
}

sco_counts <- lapply(sco_counts, filter_common, ogs = common_ogs_trial)
stopifnot(all(sapply(sco_counts, function(df) identical(df$Orthogroup, common_ogs_trial))))


## Count matrices split by tissue (MAIN section 8) ----

make_count_matrix_sco <- function(df) {
  mat <- as.matrix(df[, -1])
  rownames(mat) <- df$Orthogroup
  mode(mat) <- "integer"
  mat
}

sco_mats <- lapply(sco_counts, make_count_matrix_sco)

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

star_mats      <- prepare_tissue_mats(sco_mats$star_A,      sco_mats$star_B1,      "A", "B1", "AXI-PG-L", "AXI-PG-O")
eagle_ngi_mats <- prepare_tissue_mats(sco_mats$eagle_ngi_A, sco_mats$eagle_ngi_B1, "A", "B1", "AXI-PG-L", "AXI-PG-O")
eagle_vcf_mats <- prepare_tissue_mats(sco_mats$eagle_vcf_A, sco_mats$eagle_vcf_B1, "A", "B1", "AXI-PG-L", "AXI-PG-O")


## Build colData (MAIN section 10) ----

make_col_data_tissue <- function(mat, hap_ref, hap_test) {
  samples <- colnames(mat)
  data.frame(
    haplotype = factor(ifelse(str_detect(samples, paste0("_", hap_test, "$")),
                              hap_test, hap_ref)),
    sample_id = str_remove(samples, paste0("_(", hap_ref, "|", hap_test, ")$")),
    row.names = samples
  )
}

# Sample layout is identical across methods, so one colData per tissue
axi_PG_col_data_legs  <- make_col_data_tissue(star_mats$legs,  "A", "B1")
axi_PG_col_data_ovary <- make_col_data_tissue(star_mats$ovary, "A", "B1")

stopifnot(identical(colnames(eagle_ngi_mats$legs),  rownames(axi_PG_col_data_legs)))
stopifnot(identical(colnames(eagle_vcf_mats$legs),  rownames(axi_PG_col_data_legs)))
stopifnot(identical(colnames(eagle_ngi_mats$ovary), rownames(axi_PG_col_data_ovary)))
stopifnot(identical(colnames(eagle_vcf_mats$ovary), rownames(axi_PG_col_data_ovary)))


## Run DESeq2 (MAIN section 11) ----

run_deseq2_default_padj <- function(counts_matrix, col_data, hap_ref, hap_test,
                                    design_formula, output_prefix = NULL,
                                    output_dir = OUT_TRIAL) {
  
  dds <- DESeqDataSetFromMatrix(counts_matrix, col_data, design = as.formula(design_formula))
  dds$haplotype <- relevel(dds$haplotype, ref = hap_ref)
  
  # Keep genes with >= 10 counts in at least smallestGroupSize samples
  group_sizes <- table(col_data$haplotype)
  smallestGroupSize <- min(group_sizes)
  cat("Haplotype group sizes:", paste(names(group_sizes), group_sizes, collapse = ", "), "\n")
  cat("smallestGroupSize used for filtering:", smallestGroupSize, "\n")
  
  keep <- rowSums(counts(dds) >= 10) >= smallestGroupSize
  cat("Genes before filter:", nrow(dds), "\n")
  dds <- dds[keep, ]
  cat("Genes after filter: ", nrow(dds), "\n")
  
  dds <- DESeq(dds)
  
  # Size factors per sample and summary by haplotype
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
  print(table(res_df$dominance))
  
  dominance_summary <- data.frame(
    total             = total,
    n_sig             = n_sig,
    pct_sig           = round(n_sig      / total * 100, 2),
    smallestGroupSize = smallestGroupSize,
    haplotype_test    = hap_test,
    haplotype_ref     = hap_ref,
    n_test_dominant   = n_test_dom,
    n_ref_dominant    = n_ref_dom,
    pct_test_dominant = round(n_test_dom / total * 100, 2),
    pct_ref_dominant  = round(n_ref_dom  / total * 100, 2)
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

# Wrapper so each method runs with identical settings
run_axi_PG <- function(mats, tissue, method) {
  col_data <- if (tissue == "legs") axi_PG_col_data_legs else axi_PG_col_data_ovary
  run_deseq2_default_padj(
    counts_matrix  = mats[[tissue]],
    col_data       = col_data,
    hap_ref        = "B1", hap_test = "A",
    design_formula = "~ sample_id + haplotype",
    output_prefix  = paste0("axi_PG_", method, "_", tissue)
  )
}

# STAR
axi_PG_star_legs       <- run_axi_PG(star_mats,      "legs",  "star")
axi_PG_star_ovary      <- run_axi_PG(star_mats,      "ovary", "star")

# EAGLE-RC NGI
axi_PG_eagle_ngi_legs  <- run_axi_PG(eagle_ngi_mats, "legs",  "eagle_ngi")
axi_PG_eagle_ngi_ovary <- run_axi_PG(eagle_ngi_mats, "ovary", "eagle_ngi")

# EAGLE-RC VCF
axi_PG_eagle_vcf_legs  <- run_axi_PG(eagle_vcf_mats, "legs",  "eagle_vcf")
axi_PG_eagle_vcf_ovary <- run_axi_PG(eagle_vcf_mats, "ovary", "eagle_vcf")


## Summary across methods ----

method_summary <- bind_rows(
  star_legs        = axi_PG_star_legs$dominance_summary,
  star_ovary       = axi_PG_star_ovary$dominance_summary,
  eagle_ngi_legs   = axi_PG_eagle_ngi_legs$dominance_summary,
  eagle_ngi_ovary  = axi_PG_eagle_ngi_ovary$dominance_summary,
  eagle_vcf_legs   = axi_PG_eagle_vcf_legs$dominance_summary,
  eagle_vcf_ovary  = axi_PG_eagle_vcf_ovary$dominance_summary,
  .id = "method_tissue"
)

print(method_summary)
write.csv(method_summary, file.path(OUT_TRIAL, "axi_PG_mapping_methods_dominance_summary.csv"), row.names = FALSE)


# Volcano plot ----
plot_volcano_padj <- function(deseq2_obj, title) {
  
  hap_test <- deseq2_obj$dominance_summary$haplotype_test   # e.g. "A"
  hap_ref  <- deseq2_obj$dominance_summary$haplotype_ref    # e.g. "B1"
  
  df <- deseq2_obj$res_df %>%
    filter(!is.na(padj), !is.na(log2FoldChange)) %>%
    mutate(
      neg_log10_padj = -log10(padj),
      bias = case_when(
        dominance == paste0(hap_test, "_dominant") ~ "A-biased",
        dominance == paste0(hap_ref,  "_dominant") ~ "B-biased",
        TRUE                                       ~ "Unbiased"
      ),
      bias = factor(bias, levels = c("Unbiased", "A-biased", "B-biased"))
    )
  
  n_A   <- sum(df$bias == "A-biased")
  n_B   <- sum(df$bias == "B-biased")
  n_unb <- sum(df$bias == "Unbiased")
  
  bias_colours <- c("Unbiased" = "grey75", "A-biased" = "#4A7BB7", "B-biased" = "#D76C6C")
  
  y_top <- max(df$neg_log10_padj, na.rm = TRUE) * 0.95
  
  ggplot(df, aes(x = log2FoldChange, y = neg_log10_padj, colour = bias)) +
    geom_point(data = . %>% filter(bias == "Unbiased"), size = 0.4, alpha = 0.3) +
    geom_point(data = . %>% filter(bias != "Unbiased"), size = 1.2, alpha = 0.8) +
    scale_colour_manual(values = bias_colours) +
    geom_vline(xintercept = 0,            linewidth = 0.4) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.4) +
    annotate("text", x = max(df$log2FoldChange) * 0.7, y = y_top,
             label = paste0("A-biased\nn = ", n_A),
             colour = "#4A7BB7", size = 3, hjust = 0) +
    annotate("text", x = min(df$log2FoldChange) * 0.7, y = y_top,
             label = paste0("B-biased\nn = ", n_B),
             colour = "#D76C6C", size = 3, hjust = 1) +
    labs(title    = title,
         subtitle = paste0("Orthologs tested = ", nrow(df),
                           " | biased (Padj < 0.05) = ", n_A + n_B,
                           " | unbiased = ", n_unb),
         x        = "log2FC (A / B)",
         y        = expression(-log[10](P[adj])),
         colour   = NULL) +
    theme_classic(base_size = 11) +
    theme(legend.position = "none",
          plot.subtitle   = element_text(size = 8))
}

p_star_legs       <- plot_volcano_padj(axi_PG_star_legs,       "STAR, legs")
p_star_ovary      <- plot_volcano_padj(axi_PG_star_ovary,      "STAR, ovary")
p_eagle_ngi_legs  <- plot_volcano_padj(axi_PG_eagle_ngi_legs,  "EAGLE-RC NGI, legs")
p_eagle_ngi_ovary <- plot_volcano_padj(axi_PG_eagle_ngi_ovary, "EAGLE-RC NGI, ovary")
p_eagle_vcf_legs  <- plot_volcano_padj(axi_PG_eagle_vcf_legs,  "EAGLE-RC VCF, legs")
p_eagle_vcf_ovary <- plot_volcano_padj(axi_PG_eagle_vcf_ovary, "EAGLE-RC VCF, ovary")


(p_star_legs  | p_star_ovary) /
  (p_eagle_ngi_legs | p_eagle_ngi_ovary) /
  (p_eagle_vcf_legs | p_eagle_vcf_ovary) +
  plot_annotation(
    title   = "AXI-PG mapping trials",
    theme = theme(plot.title = element_text(size = 13, face = "bold")
    ))

ggsave(file.path(OUT_TRIAL, "axi_PG_volcano_3x2.pdf"), width = 12, height = 15)



# UpSetR overlapping orthologs --------------------------------------------

## Extract dominant list from each method
get_dominant <- function(obj, direction) {
  obj$res_df$Orthogroup[obj$res_df$dominance == direction]
}

## A dominant
eagle_vcf_legs_A   <- get_dominant(axi_PG_eagle_vcf_legs,  "A_dominant")
star_legs_A        <- get_dominant(axi_PG_star_legs,       "A_dominant")
eagle_ngi_legs_A   <- get_dominant(axi_PG_eagle_ngi_legs,  "A_dominant")

eagle_vcf_ovary_A  <- get_dominant(axi_PG_eagle_vcf_ovary, "A_dominant")
star_ovary_A       <- get_dominant(axi_PG_star_ovary,      "A_dominant")
eagle_ngi_ovary_A  <- get_dominant(axi_PG_eagle_ngi_ovary, "A_dominant")

## B1 dominant
eagle_vcf_legs_B1  <- get_dominant(axi_PG_eagle_vcf_legs,  "B1_dominant")
star_legs_B1       <- get_dominant(axi_PG_star_legs,       "B1_dominant")
eagle_ngi_legs_B1  <- get_dominant(axi_PG_eagle_ngi_legs,  "B1_dominant")

eagle_vcf_ovary_B1 <- get_dominant(axi_PG_eagle_vcf_ovary, "B1_dominant")
star_ovary_B1      <- get_dominant(axi_PG_star_ovary,      "B1_dominant")
eagle_ngi_ovary_B1 <- get_dominant(axi_PG_eagle_ngi_ovary, "B1_dominant")

## Set lists
upset_A <- list(
  "Eagle-VCF Legs"  = eagle_vcf_legs_A,
  "STAR Legs"       = star_legs_A,
  "Eagle-NGI Legs"  = eagle_ngi_legs_A,
  "Eagle-VCF Ovary" = eagle_vcf_ovary_A,
  "STAR Ovary"      = star_ovary_A,
  "Eagle-NGI Ovary" = eagle_ngi_ovary_A
)

upset_B1 <- list(
  "Eagle-VCF Legs"  = eagle_vcf_legs_B1,
  "STAR Legs"       = star_legs_B1,
  "Eagle-NGI Legs"  = eagle_ngi_legs_B1,
  "Eagle-VCF Ovary" = eagle_vcf_ovary_B1,
  "STAR Ovary"      = star_ovary_B1,
  "Eagle-NGI Ovary" = eagle_ngi_ovary_B1
)

## Convert to binary matrix for UpSetR (check.names = FALSE keeps the set names as written)
make_upset_df <- function(set_list) {
  all_ogs <- unique(unlist(set_list))
  df <- as.data.frame(lapply(set_list, function(x) as.integer(all_ogs %in% x)),
                      check.names = FALSE)
  rownames(df) <- all_ogs
  df
}

upset_df_A  <- make_upset_df(upset_A)
upset_df_B1 <- make_upset_df(upset_B1)
colnames(upset_df_A)   # should show "Eagle-VCF Legs", "STAR Legs", ...

## Colours: one per method
COL_METHOD <- c(vcf = "#0072B2", star = "#E69F00", ngi = "#009E73")

## Symmetric set order so the colour vector reads the same in either direction
SET_ORDER <- c("Eagle-NGI Legs", "Eagle-NGI Ovary",
               "STAR Legs",      "STAR Ovary",
               "Eagle-VCF Legs", "Eagle-VCF Ovary")

## Colour each set by its method
SET_COLS <- unname(COL_METHOD[case_when(
  str_detect(SET_ORDER, "NGI")  ~ "ngi",
  str_detect(SET_ORDER, "STAR") ~ "star",
  str_detect(SET_ORDER, "VCF")  ~ "vcf")])
# Plot function (UpSetR:: avoids the clash with ComplexUpset)
plot_upset <- function(upset_df, set_label) {
  UpSetR::upset(upset_df,
                sets            = SET_ORDER,
                keep.order      = TRUE,
                order.by        = "freq",
                decreasing      = TRUE,
                mb.ratio        = c(0.6, 0.4),
                point.size      = 4,
                line.size       = 1,
                sets.bar.color  = SET_COLS,
                main.bar.color  = "grey30",
                mainbar.y.label = "Orthogroup intersections",
                sets.x.label    = set_label,
                # intersection title, intersection ticks, set title, set ticks, set names, bar numbers
                text.scale      = c(2.2, 1.8, 1.8, 1.6, 2, 1.7))
}

## Plot
pdf(file.path(OUT_TRIAL, "upset_HEB_by_dominant_MappingMethods_padj0.05_min10counts.pdf"),
    width = 14, height = 8)
plot_upset(upset_df_A,  "Total A-dominant")
plot_upset(upset_df_B1, "Total B1-dominant")
dev.off()



# Dispersion between mapping methods --------------------------------------

plot_dispersion_all <- function() {
  par(mfrow = c(2, 3))
  
  # Top row: legs
  plotDispEsts(axi_PG_star_legs$dds,       main = "STAR legs")
  plotDispEsts(axi_PG_eagle_ngi_legs$dds,  main = "EAGLE-RC NGI legs")
  plotDispEsts(axi_PG_eagle_vcf_legs$dds,  main = "EAGLE-RC VCF legs")
  
  # Bottom row: ovary
  plotDispEsts(axi_PG_star_ovary$dds,      main = "STAR ovary")
  plotDispEsts(axi_PG_eagle_ngi_ovary$dds, main = "EAGLE-RC NGI ovary")
  plotDispEsts(axi_PG_eagle_vcf_ovary$dds, main = "EAGLE-RC VCF ovary")
  
  par(mfrow = c(1, 1))
}

# View
plot_dispersion_all()

# Save
pdf(file.path(OUT_TRIAL, "axi_PG_dispersion_3methods.pdf"), width = 15, height = 9)
plot_dispersion_all()
dev.off()


# R-squared plots ---------------------------------------------------------

# Scatter of log2FC between two methods with R2 and 1:1 line
plot_r2 <- function(df, x_col, y_col, xlab, ylab, main) {
  fit <- lm(df[[y_col]] ~ df[[x_col]])
  r2  <- summary(fit)$r.squared
  plot(df[[x_col]], df[[y_col]],
       pch = 16, cex = 0.4, col = adjustcolor("grey30", 0.4),
       xlab = xlab, ylab = ylab, main = main)
  abline(0, 1, lty = 2, col = "grey60")
  abline(fit, col = "#D76C6C")
  legend("topleft", bty = "n", legend = bquote(R^2 == .(round(r2, 3))))
}

# Keep all dominant genes
get_lfc_all <- function(obj, method) {
  df <- obj$res_df[, c("Orthogroup", "log2FoldChange", "dominance")]
  df <- df[!is.na(df$log2FoldChange), ]
  colnames(df)[2:3] <- c(paste0("lfc_", method), paste0("dom_", method))
  df
}

# Merge comparisons and then keep only orthogroups present in all three df
lfc_legs <- Reduce(function(x, y) merge(x, y, by = "Orthogroup"), list(
  get_lfc_all(axi_PG_eagle_vcf_legs, "eagle_vcf"),
  get_lfc_all(axi_PG_star_legs,      "star"),
  get_lfc_all(axi_PG_eagle_ngi_legs, "eagle_ngi")
))

# Filters merged df to keep rows where atleast one method called the OG dominant
lfc_legs_dom <- lfc_legs[
  lfc_legs$dom_eagle_vcf != "Nondominant" |
    lfc_legs$dom_star      != "Nondominant" |
    lfc_legs$dom_eagle_ngi != "Nondominant", ]

# Same for ovary
lfc_ovary <- Reduce(function(x, y) merge(x, y, by = "Orthogroup"), list(
  get_lfc_all(axi_PG_eagle_vcf_ovary, "eagle_vcf"),
  get_lfc_all(axi_PG_star_ovary,      "star"),
  get_lfc_all(axi_PG_eagle_ngi_ovary, "eagle_ngi")
))

lfc_ovary_dom <- lfc_ovary[
  lfc_ovary$dom_eagle_vcf != "Nondominant" |
    lfc_ovary$dom_star      != "Nondominant" |
    lfc_ovary$dom_eagle_ngi != "Nondominant", ]

cat("Dominant in any method — legs: ",  nrow(lfc_legs_dom),  "\n") #985
cat("Dominant in any method — ovary:", nrow(lfc_ovary_dom), "\n") #1321

par(mfrow = c(2, 3))
plot_r2(lfc_legs_dom,  "lfc_eagle_vcf", "lfc_star",
        "Eagle-VCF log2FC", "STAR log2FC",       "Legs: Eagle-VCF vs STAR")
plot_r2(lfc_legs_dom,  "lfc_eagle_vcf", "lfc_eagle_ngi",
        "Eagle-VCF log2FC", "Eagle-NGI log2FC",  "Legs: Eagle-VCF vs Eagle-NGI")
plot_r2(lfc_legs_dom,  "lfc_star",      "lfc_eagle_ngi",
        "STAR log2FC",      "Eagle-NGI log2FC",  "Legs: STAR vs Eagle-NGI")

plot_r2(lfc_ovary_dom, "lfc_eagle_vcf", "lfc_star",
        "Eagle-VCF log2FC", "STAR log2FC",       "Ovary: Eagle-VCF vs STAR")
plot_r2(lfc_ovary_dom, "lfc_eagle_vcf", "lfc_eagle_ngi",
        "Eagle-VCF log2FC", "Eagle-NGI log2FC",  "Ovary: Eagle-VCF vs Eagle-NGI")
plot_r2(lfc_ovary_dom, "lfc_star",      "lfc_eagle_ngi",
        "STAR log2FC",      "Eagle-NGI log2FC",  "Ovary: STAR vs Eagle-NGI")
par(mfrow = c(1, 1))



# Save
pdf(file.path(OUT_TRIAL, "axi_PG_method_r2.pdf"), 
    width = 14, height = 10)
par(mfrow = c(2, 3))
plot_r2(lfc_legs,  "lfc_eagle_vcf", "lfc_star",      "Eagle-VCF log2FC", "STAR log2FC",      "Legs: Eagle-VCF vs STAR")
plot_r2(lfc_legs,  "lfc_eagle_vcf", "lfc_eagle_ngi", "Eagle-VCF log2FC", "Eagle-NGI log2FC", "Legs: Eagle-VCF vs Eagle-NGI")
plot_r2(lfc_legs,  "lfc_star",      "lfc_eagle_ngi", "STAR log2FC",      "Eagle-NGI log2FC", "Legs: STAR vs Eagle-NGI")
plot_r2(lfc_ovary, "lfc_eagle_vcf", "lfc_star",      "Eagle-VCF log2FC", "STAR log2FC",      "Ovary: Eagle-VCF vs STAR")
plot_r2(lfc_ovary, "lfc_eagle_vcf", "lfc_eagle_ngi", "Eagle-VCF log2FC", "Eagle-NGI log2FC", "Ovary: Eagle-VCF vs Eagle-NGI")
plot_r2(lfc_ovary, "lfc_star",      "lfc_eagle_ngi", "STAR log2FC",      "Eagle-NGI log2FC", "Ovary: STAR vs Eagle-NGI")
par(mfrow = c(1, 1))
dev.off()


# MA plot ----
plot_ma_padj <- function(deseq2_obj, title) {
  
  hap_test <- deseq2_obj$dominance_summary$haplotype_test
  hap_ref  <- deseq2_obj$dominance_summary$haplotype_ref
  
  df <- deseq2_obj$res_df %>%
    filter(!is.na(padj), !is.na(log2FoldChange), baseMean > 0) %>%
    mutate(
      bias = case_when(
        dominance == paste0(hap_test, "_dominant") ~ "A-biased",
        dominance == paste0(hap_ref,  "_dominant") ~ "B-biased",
        TRUE                                       ~ "Unbiased"
      ),
      bias = factor(bias, levels = c("Unbiased", "A-biased", "B-biased"))
    )
  
  n_A   <- sum(df$bias == "A-biased")
  n_B   <- sum(df$bias == "B-biased")
  n_unb <- sum(df$bias == "Unbiased")
  
  bias_colours <- c("Unbiased" = "grey75", "A-biased" = "#4A7BB7", "B-biased" = "#D76C6C")
  
  ggplot(df, aes(x = baseMean, y = log2FoldChange, colour = bias)) +
    geom_point(data = . %>% filter(bias == "Unbiased"), size = 0.4, alpha = 0.3) +
    geom_point(data = . %>% filter(bias != "Unbiased"), size = 1.2, alpha = 0.8) +
    scale_colour_manual(values = bias_colours) +
    scale_x_log10() +
    geom_hline(yintercept = 0, linewidth = 0.4) +
    annotate("text", x = max(df$baseMean), y = max(df$log2FoldChange) * 0.9,
             label = paste0("A-biased\nn = ", n_A),
             colour = "#4A7BB7", size = 3, hjust = 1) +
    annotate("text", x = max(df$baseMean), y = min(df$log2FoldChange) * 0.9,
             label = paste0("B-biased\nn = ", n_B),
             colour = "#D76C6C", size = 3, hjust = 1) +
    labs(title    = title,
         subtitle = paste0("Orthologs tested = ", nrow(df),
                           " | biased (Padj < 0.05) = ", n_A + n_B,
                           " | unbiased = ", n_unb),
         x        = "Mean normalised count (log10)",
         y        = "log2FC (A / B)",
         colour   = NULL) +
    theme_classic(base_size = 11) +
    theme(legend.position = "none",
          plot.subtitle   = element_text(size = 8))
}

ma_star_legs       <- plot_ma_padj(axi_PG_star_legs,       "STAR, legs")
ma_star_ovary      <- plot_ma_padj(axi_PG_star_ovary,      "STAR, ovary")
ma_eagle_ngi_legs  <- plot_ma_padj(axi_PG_eagle_ngi_legs,  "EAGLE-RC NGI, legs")
ma_eagle_ngi_ovary <- plot_ma_padj(axi_PG_eagle_ngi_ovary, "EAGLE-RC NGI, ovary")
ma_eagle_vcf_legs  <- plot_ma_padj(axi_PG_eagle_vcf_legs,  "EAGLE-RC VCF, legs")
ma_eagle_vcf_ovary <- plot_ma_padj(axi_PG_eagle_vcf_ovary, "EAGLE-RC VCF, ovary")

## Save ----
p_ma_all <- (ma_star_legs      | ma_star_ovary) /
  (ma_eagle_ngi_legs | ma_eagle_ngi_ovary) /
  (ma_eagle_vcf_legs | ma_eagle_vcf_ovary) +
  plot_annotation(title = "AXI-PG mapping trials, MA plots",
                  theme = theme(plot.title = element_text(size = 13, face = "bold")))

p_ma_all

ggsave(file.path(OUT_TRIAL, "axi_PG_MA_3x2.pdf"), p_ma_all, width = 12, height = 15)


# Mapping statistics AXI-PG ----
# Needs: OUT_TRIAL, and featureCounts tables counts_star_A/B1, counts_eagle_ngi_A/B1,
# counts_eagle_vcf_A/B1 loaded (see "Load counts" section of the mapping trial script)

library(tidyverse)

## Read mapping stats from bash ----
map_stats <- read_tsv(file.path(OUT_TRIAL, "axi_PG_mapping_stats.tsv")) %>%
  mutate(tissue = if_else(str_detect(sample, "-L-"), "Legs", "Ovary"))

## Read pairs counted on genes (featureCounts) ----
# featureCounts was run with -p but without --countReadPairs, so it counted reads.
# Divide by 2 to get read pairs (-B keeps only pairs with both mates mapped).
gene_count_sums <- function(df, method, hap) {
  sample_cols <- grep("^AXI-PG-", colnames(df), value = TRUE)
  tibble(sample     = sample_cols,
         method     = method,
         haplotype  = hap,
         gene_pairs = colSums(df[, sample_cols], na.rm = TRUE) / 2)
}

gene_sums <- bind_rows(
  gene_count_sums(counts_star_A,       "star",      "A"),
  gene_count_sums(counts_star_B1,      "star",      "B1"),
  gene_count_sums(counts_eagle_ngi_A,  "eagle_ngi", "A"),
  gene_count_sums(counts_eagle_ngi_B1, "eagle_ngi", "B1"),
  gene_count_sums(counts_eagle_vcf_A,  "eagle_vcf", "A"),
  gene_count_sums(counts_eagle_vcf_B1, "eagle_vcf", "B1")
)

## Percentages of total input and alignment ratios ----
map_stats <- map_stats %>%
  left_join(gene_sums, by = c("sample", "method", "haplotype")) %>%
  mutate(
    pct_assigned  = 100 * assigned_pairs / input_pairs,   # % of input kept in BAM
    pct_to_genes  = 100 * gene_pairs     / input_pairs,   # % of input counted on genes
    sec_pri_ratio = secondary_aln / primary_aln,          # ambiguity of mapping
    sup_pri_ratio = supplementary_aln / primary_aln       # split/chimeric alignments
  )

## Per sample, A and B1 side by side ----
map_per_sample <- map_stats %>%
  select(sample, tissue, method, haplotype, input_pairs,
         assigned_pairs, pct_assigned, gene_pairs, pct_to_genes,
         primary_aln, secondary_aln, supplementary_aln, sec_pri_ratio, sup_pri_ratio) %>%
  pivot_wider(names_from  = haplotype,
              values_from = c(assigned_pairs, pct_assigned, gene_pairs, pct_to_genes,
                              primary_aln, secondary_aln, supplementary_aln,
                              sec_pri_ratio, sup_pri_ratio)) %>%
  mutate(
    A_share = assigned_pairs_A / (assigned_pairs_A + assigned_pairs_B1),
    method  = factor(method, levels = c("star", "eagle_ngi", "eagle_vcf"))
  ) %>%
  arrange(tissue, sample, method)

map_per_sample <- map_per_sample %>%
  mutate(sec_pri_AvsB = sec_pri_ratio_A / sec_pri_ratio_B1)

map_per_sample %>%
  group_by(tissue, method) %>%
  summarise(sec_pri_AvsB = sprintf("%.2f (%.2f–%.2f)",
                                   median(sec_pri_AvsB), min(sec_pri_AvsB), max(sec_pri_AvsB)),
            .groups = "drop")

## Median (range) per method and tissue ----

# Format helpers
med_range_M   <- function(x) sprintf("%.2f (%.2f–%.2f)", median(x) / 1e6, min(x) / 1e6, max(x) / 1e6)
med_range_pct <- function(x) sprintf("%.1f (%.1f–%.1f)", median(x), min(x), max(x))
med_range_3   <- function(x) sprintf("%.3f (%.3f–%.3f)", median(x), min(x), max(x))

map_summary <- map_per_sample %>%
  group_by(tissue, method) %>%
  summarise(
    n_samples             = n(),
    input_M               = med_range_M(input_pairs),
    assigned_A_M          = med_range_M(assigned_pairs_A),
    assigned_B_M          = med_range_M(assigned_pairs_B1),
    pct_assigned_A        = med_range_pct(pct_assigned_A),
    pct_assigned_B        = med_range_pct(pct_assigned_B1),
    homoeolog_A_M         = med_range_M(gene_pairs_A),
    homoeolog_B_M         = med_range_M(gene_pairs_B1),
    pct_homoeolog_A       = med_range_pct(pct_to_genes_A),
    pct_homoeolog_B       = med_range_pct(pct_to_genes_B1),
    A_share               = med_range_3(A_share),
    sec_pri_ratio_A       = med_range_3(sec_pri_ratio_A),
    sec_pri_ratio_B       = med_range_3(sec_pri_ratio_B1),
    sup_pri_ratio_A       = med_range_3(sup_pri_ratio_A),
    sup_pri_ratio_B       = med_range_3(sup_pri_ratio_B1),
    .groups = "drop"
  ) %>%
  arrange(tissue, method)

## Round per-sample table for display ----
map_per_sample <- map_per_sample %>%
  mutate(across(starts_with("pct_"),     ~ round(.x, 1)),
         across(starts_with("sec_pri_"), ~ round(.x, 3)),
         across(starts_with("sup_pri_"), ~ round(.x, 3)),
         A_share = round(A_share, 3))

print(map_per_sample, width = Inf)
print(map_summary,    width = Inf)

## Save ----
write_csv(map_per_sample, file.path(OUT_TRIAL, "axi_PG_mapping_stats_per_sample.csv"))
write_csv(map_summary,    file.path(OUT_TRIAL, "axi_PG_mapping_stats_summary.csv"))










