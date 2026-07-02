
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
tpm_eagle_vcf_A <- load_tpm("/nesi/nobackup/ga02470/rnaseq_map/eagle_vcf/featureCounts/axi_A_eagle_gene_counts_tpm.txt", "eagle_vcf_A")
tpm_eagle_vcf_B1 <- load_tpm("/nesi/nobackup/ga02470/rnaseq_map/eagle_vcf/featureCounts/axi_B1_eagle_gene_counts_tpm.txt", "eagle_vcf_B1")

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


# Find shared orthogroups between A and B1 for each method
shared_eagle_vcf <- intersect(eagle_vcf_A_ortho$Orthogroup,  eagle_vcf_B1_ortho$Orthogroup)
shared_star      <- intersect(star_A_ortho$Orthogroup,       star_B1_ortho$Orthogroup)
shared_eagle_ngi <- intersect(eagle_ngi_A_ortho$Orthogroup,  eagle_ngi_B1_ortho$Orthogroup)

message("Shared orthogroups eagle_vcf: ", length(shared_eagle_vcf)) #6380
message("Shared orthogroups star: ", length(shared_star)) #7405
message("Shared orthogroups eagle_ngi: ", length(shared_eagle_ngi)) #6940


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

  stats_tissue <- stats_methods %>%
    filter(tissue == tissue_val) %>%
    mutate(method = factor(method, levels = c("star", "eagle_ngi", "eagle_vcf"))) %>%
    arrange(method)

  # Build labels in same order as comparisons_methods
  labels <- stats_tissue$label[match(
    c("star", "eagle_ngi", "eagle_vcf"),
    stats_tissue$method
  )]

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

ggsave("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/2_log2TPM_plots/mapping_methods_axiAvB1_log2TPM_leg.pdf",
       plot_leg,   width = 12, height = 7)
ggsave("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/2_log2TPM_plots/mapping_methods_axiAvB1_log2TPM_ovary.pdf",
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

counts_eagle_vcf_A  <- clean_one_file("/nesi/nobackup/ga02470/rnaseq_map/eagle_vcf/featureCounts/axi_A_eagle_gene_counts.txt",               "eagle_vcf",  "A")
counts_eagle_vcf_B1 <- clean_one_file("/nesi/nobackup/ga02470/rnaseq_map/eagle_vcf/featureCounts/axi_B1_eagle_gene_counts.txt",              "eagle_vcf",  "B1")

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



# DESeq2 Eagle VCF and STAR -----------------------------------------------------------

## Subset counts to single-copy orthologs across 4 lineages -------------------------

# Read single copy orthologs 
sco <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/orthofinder/results/Results_May02/Orthogroups/SCO_axg_axp_axi_allhaps.tsv",
                  delim = "\t") %>% as.data.frame()

# cleaning the ortholog df by removing transcript IDs (.t1) from gene IDs 
# also including only the cols of interest
sco <- sco %>%
  mutate(across(-Orthogroup, ~str_remove(.x, "\\.t\\d+$"))) 

head(sco)
dim(sco) #8808 7


# Define sample columns 
axi_PG_sample_cols <- grep("^AXI-PG-", colnames(counts_eagle_vcf_A), value = TRUE)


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


sco_counts_eagle_vcf_A  <- subset_to_sco(counts_eagle_vcf_A,  sco, "axi_A", axi_PG_sample_cols)
sco_counts_eagle_vcf_B1 <- subset_to_sco(counts_eagle_vcf_B1, sco, "axi_B1", axi_PG_sample_cols)

sco_counts_star_A  <- subset_to_sco(counts_star_A,  sco, "axi_A", axi_PG_sample_cols)
sco_counts_star_B1 <- subset_to_sco(counts_star_B1, sco, "axi_B1", axi_PG_sample_cols)


# Load common orthologs across AXG, AXP, AXI eagle-rc ngi
common_ogs <- readRDS("deseq2_default_common_og_AvB/common_ogs.rds")
cat("Common SCO orthogroups across all lineages:", length(common_ogs)) #8531


# Filter each to common orthogroups and sort consistently
filter_common <- function(df, ogs) {
  df %>% filter(Orthogroup %in% ogs) %>%
    arrange(match(Orthogroup, ogs))
}

sco_counts_eagle_vcf_A <- filter_common(sco_counts_eagle_vcf_A, common_ogs)
sco_counts_eagle_vcf_B1 <- filter_common(sco_counts_eagle_vcf_B1, common_ogs)

sco_counts_star_A <- filter_common(sco_counts_star_A, common_ogs)
sco_counts_star_B1 <- filter_common(sco_counts_star_B1, common_ogs)

dim(sco_counts_eagle_vcf_A)
dim(sco_counts_eagle_vcf_B1)

dim(sco_counts_star_A)
dim(sco_counts_star_B1)


# Convert tibbles to integer matrices with Orthogroup as rownames
make_count_matrix <- function(df) {
  mat <- as.matrix(df[, -1])
  rownames(mat) <- df$Orthogroup
  mode(mat) <- "integer"
  mat
}

counts_eagle_vcf_A  <- make_count_matrix(sco_counts_eagle_vcf_A)
counts_eagle_vcf_B1 <- make_count_matrix(sco_counts_eagle_vcf_B1)
counts_star_A       <- make_count_matrix(sco_counts_star_A)
counts_star_B1      <- make_count_matrix(sco_counts_star_B1)


# Prepare count matrices
prepare_counts <- function(counts_A, counts_B1, leg_pattern, ovary_pattern,
                           col_data_legs, col_data_ovary) {
  
  # Split by tissue
  legs_A   <- counts_A[,  grep(leg_pattern,   colnames(counts_A))]
  legs_B1  <- counts_B1[, grep(leg_pattern,   colnames(counts_B1))]
  ovary_A  <- counts_A[,  grep(ovary_pattern, colnames(counts_A))]
  ovary_B1 <- counts_B1[, grep(ovary_pattern, colnames(counts_B1))]
  
  # Add haplotype suffixes
  colnames(legs_A)   <- paste0(colnames(legs_A),   "_A")
  colnames(legs_B1)  <- paste0(colnames(legs_B1),  "_B1")
  colnames(ovary_A)  <- paste0(colnames(ovary_A),  "_A")
  colnames(ovary_B1) <- paste0(colnames(ovary_B1), "_B1")
  
  # Combine and reorder to match col_data
  legs_combined  <- cbind(legs_A,  legs_B1)[,  rownames(col_data_legs)]
  ovary_combined <- cbind(ovary_A, ovary_B1)[, rownames(col_data_ovary)]
  
  # Verify
  stopifnot(all(colnames(legs_combined)  == rownames(col_data_legs)))
  stopifnot(all(colnames(ovary_combined) == rownames(col_data_ovary)))
  cat("Legs matrix: ",  nrow(legs_combined),  "x", ncol(legs_combined),  "\n")
  cat("Ovary matrix:", nrow(ovary_combined), "x", ncol(ovary_combined), "\n")
  
  list(legs = legs_combined, ovary = ovary_combined)
}

eagle_vcf_mats <- prepare_counts(
  counts_eagle_vcf_A, counts_eagle_vcf_B1,
  leg_pattern   = "^AXI-PG-L-",
  ovary_pattern = "^AXI-PG-O-",
  col_data_legs  = axi_PG_col_data_legs,
  col_data_ovary = axi_PG_col_data_ovary
)

star_mats <- prepare_counts(
  counts_star_A, counts_star_B1,
  leg_pattern   = "^AXI-PG-L-",
  ovary_pattern = "^AXI-PG-O-",
  col_data_legs  = axi_PG_col_data_legs,
  col_data_ovary = axi_PG_col_data_ovary
)


## Load AXI-PG colData ----------------------

load("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_default/col_data_legs.RData")
load("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_default/col_data_ovary.RData")


## Run DESeq2 default - padj0.5, mincounts10 -----------------------------------

run_deseq2_default_padj <- function(counts_matrix, col_data, hap_ref, hap_test,
                                    design_formula, output_prefix = NULL,
                                    output_dir = "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/eagleVCF_star_deseq2_default_common_og_AvB_padj/") {
  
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


# DESeq2 with Eagle-VCF
axi_PG_eagle_vcf_legs <- run_deseq2_default_padj(
  counts_matrix  = eagle_vcf_mats$legs,
  col_data       = axi_PG_col_data_legs,
  hap_ref        = "B1", hap_test = "A",
  design_formula = "~ haplotype",
  output_prefix  = "axi_PG_eagle_vcf_legs"
)

axi_PG_eagle_vcf_ovary <- run_deseq2_default_padj(
  counts_matrix  = eagle_vcf_mats$ovary,
  col_data       = axi_PG_col_data_ovary,
  hap_ref        = "B1", hap_test = "A",
  design_formula = "~ haplotype",
  output_prefix  = "axi_PG_eagle_vcf_ovary"
)

# DESeq2 with STAR
axi_PG_star_legs <- run_deseq2_default_padj(
  counts_matrix  = star_mats$legs,
  col_data       = axi_PG_col_data_legs,
  hap_ref        = "B1", hap_test = "A",
  design_formula = "~ haplotype",
  output_prefix  = "axi_PG_star_legs"
)

axi_PG_star_ovary <- run_deseq2_default_padj(
  counts_matrix  = star_mats$ovary,
  col_data       = axi_PG_col_data_ovary,
  hap_ref        = "B1", hap_test = "A",
  design_formula = "~ haplotype",
  output_prefix  = "axi_PG_star_ovary"
)

# Load DESeq2 object with Eagle VCF
axi_PG_eagle_ngi_legs  <- readRDS(file.path("deseq2_default_common_og_AvB_padj/", "axi_PG_legs_full.rds"))
axi_PG_eagle_ngi_ovary  <- readRDS(file.path("deseq2_default_common_og_AvB_padj/", "axi_PG_ovary_full.rds"))



# Run volcano plot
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
                           " | sig (padj0.05) = ", n_test + n_ref,
                           " | nondominant = ", n_non),
         x        = paste0("log2FC (", hap_test, " / ", hap_ref, ")"),
         y        = "-log10(padj)",
         colour   = NULL) +
    theme_classic(base_size = 11) +
    theme(legend.position = "none",
          plot.subtitle   = element_text(size = 8))
}

p_eagle_vcf_legs  <- plot_volcano_padj(axi_PG_eagle_vcf_legs,  "axi_PG_eagle_vcf_legs")
p_eagle_vcf_ovary <- plot_volcano_padj(axi_PG_eagle_vcf_ovary, "axi_PG_eagle_vcf_ovary")
p_star_legs       <- plot_volcano_padj(axi_PG_star_legs,        "axi_PG_star_legs")
p_star_ovary      <- plot_volcano_padj(axi_PG_star_ovary,       "axi_PG_star_ovary")
p_eagle_ngi_legs  <- plot_volcano_padj(axi_PG_eagle_ngi_legs,  "axi_PG_eagle_ngi_legs")
p_eagle_ngi_ovary <- plot_volcano_padj(axi_PG_eagle_ngi_ovary, "axi_PG_eagle_ngi_ovary")



(p_star_legs  | p_star_ovary) /
(p_eagle_ngi_legs | p_eagle_ngi_ovary) /
  (p_eagle_vcf_legs | p_eagle_vcf_ovary) +
  plot_annotation(
    title   = "AXI-PG mapping trials",
    theme = theme(plot.title = element_text(size = 13, face = "bold")
  ))

ggsave("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/eagleVCF_star_deseq2_default_common_og_AvB_padj/axi_PG_volcano_2x2.pdf", width = 12, height = 15)



# UpSetR overlapping orthologs --------------------------------------------

# Extract dominant list from each method
get_dominant <- function(obj, direction) {
  obj$res_df$Orthogroup[obj$res_df$dominance == direction]
}

# A dominant
eagle_vcf_legs_A   <- get_dominant(axi_PG_eagle_vcf_legs,  "A_dominant")
star_legs_A        <- get_dominant(axi_PG_star_legs,        "A_dominant")
eagle_ngi_legs_A   <- get_dominant(axi_PG_eagle_ngi_legs,   "A_dominant")

eagle_vcf_ovary_A  <- get_dominant(axi_PG_eagle_vcf_ovary,  "A_dominant")
star_ovary_A       <- get_dominant(axi_PG_star_ovary,        "A_dominant")
eagle_ngi_ovary_A  <- get_dominant(axi_PG_eagle_ngi_ovary,   "A_dominant")

# B1 dominant
eagle_vcf_legs_B1  <- get_dominant(axi_PG_eagle_vcf_legs,  "B1_dominant")
star_legs_B1       <- get_dominant(axi_PG_star_legs,        "B1_dominant")
eagle_ngi_legs_B1  <- get_dominant(axi_PG_eagle_ngi_legs,   "B1_dominant")

eagle_vcf_ovary_B1 <- get_dominant(axi_PG_eagle_vcf_ovary,  "B1_dominant")
star_ovary_B1      <- get_dominant(axi_PG_star_ovary,        "B1_dominant")
eagle_ngi_ovary_B1 <- get_dominant(axi_PG_eagle_ngi_ovary,   "B1_dominant")


# A dominant
upset_A <- list(
  "Eagle-VCF Legs"  = eagle_vcf_legs_A,
  "STAR Legs"       = star_legs_A,
  "Eagle-NGI Legs"  = eagle_ngi_legs_A,
  "Eagle-VCF Ovary" = eagle_vcf_ovary_A,
  "STAR Ovary"      = star_ovary_A,
  "Eagle-NGI Ovary" = eagle_ngi_ovary_A
)

# B1 dominant
upset_B1 <- list(
  "Eagle-VCF Legs"  = eagle_vcf_legs_B1,
  "STAR Legs"       = star_legs_B1,
  "Eagle-NGI Legs"  = eagle_ngi_legs_B1,
  "Eagle-VCF Ovary" = eagle_vcf_ovary_B1,
  "STAR Ovary"      = star_ovary_B1,
  "Eagle-NGI Ovary" = eagle_ngi_ovary_B1
)

# Convert to binary matrix for UpSetR
make_upset_df <- function(set_list) {
  all_ogs <- unique(unlist(set_list))
  df <- as.data.frame(lapply(set_list, function(x) as.integer(all_ogs %in% x)))
  rownames(df) <- all_ogs
  df
}

upset_df_A  <- make_upset_df(upset_A)
upset_df_B1 <- make_upset_df(upset_B1)


# Plot
pdf("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/3_upset_plots/padj0.5/upset_HEB_by_dominant_MappingMethods__padj0.5_min10counts.pdf", 
    width = 14, height = 8)

upset(upset_df_A,
      sets            = colnames(upset_df_A),
      order.by        = "freq",
      decreasing      = TRUE,
      mb.ratio        = c(0.6, 0.4),
      point.size      = 3,
      line.size       = 0.8,
      sets.bar.color  = c(rep("#4A7BB7", 3), rep("#D76C6C", 3)),
      main.bar.color  = "grey30",
      mainbar.y.label = "Orthogroup intersections",
      sets.x.label    = "Total A-dominant",
      text.scale      = c(1.3, 1.2, 1.1, 1, 1.1, 1)
)

upset(upset_df_B1,
      sets            = colnames(upset_df_B1),
      order.by        = "freq",
      decreasing      = TRUE,
      mb.ratio        = c(0.6, 0.4),
      point.size      = 3,
      line.size       = 0.8,
      sets.bar.color  = c(rep("#4A7BB7", 3), rep("#D76C6C", 3)),
      main.bar.color  = "grey30",
      mainbar.y.label = "Orthogroup intersections",
      sets.x.label    = "Total B1-dominant",
      text.scale      = c(1.3, 1.2, 1.1, 1, 1.1, 1)
)
dev.off()



# Dispersion between mapping methods --------------------------------------


par(mfrow = c(1, 3))
plotDispEsts(axi_PG_eagle_vcf_legs$dds, main = "Eagle-VCF legs")
plotDispEsts(axi_PG_eagle_ngi_legs$dds, main = "Eagle-NGI legs")
plotDispEsts(axi_PG_star_legs$dds, main = "STAR legs")

par(mfrow = c(1, 1))



# R-squared plots ---------------------------------------------------------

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

cat("Dominant in any method — legs: ",  nrow(lfc_legs_dom),  "\n") #1233
cat("Dominant in any method — ovary:", nrow(lfc_ovary_dom), "\n") #1528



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
pdf("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/eagleVCF_star_deseq2_default_common_og_AvB_padj/axi_PG_method_r2_dominant.pdf", 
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










