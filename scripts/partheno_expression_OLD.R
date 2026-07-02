
# Load libraries ----------------------------------------------------------

library(tidyverse)
library(stringr)
library(ggrepel)
library(ggplot2)
library(ggpubr)
library(ggstatsplot)
library(ggsignif)
library(DESeq2)

setwd("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC")



# Load raw counts of Acanthoxyla -----------------------------------------

# Load count df
axg_A1_counts <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned/axg_A1_eagle_gene_counts_cleaned.tsv", delim = "\t") %>% as.data.frame()
axg_B_counts  <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned/axg_B_eagle_gene_counts_cleaned.tsv", delim = "\t") %>% as.data.frame()
axi_A_counts  <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned/axi_A_eagle_gene_counts_cleaned.tsv", delim = "\t") %>% as.data.frame()
axi_B1_counts <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned/axi_B1_eagle_gene_counts_cleaned.tsv", delim = "\t") %>% as.data.frame()
axp_A1_counts <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned/axp_A1_eagle_gene_counts_cleaned.tsv", delim = "\t") %>% as.data.frame()
axp_B_counts  <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned/axp_B_eagle_gene_counts_cleaned.tsv", delim = "\t") %>% as.data.frame()
axx_A1_counts <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned/axx_A1_eagle_gene_counts_cleaned.tsv", delim = "\t") %>% as.data.frame()
axx_A3_counts <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned/axx_A3_eagle_gene_counts_cleaned.tsv", delim = "\t") %>% as.data.frame()

# input files
files <- list.files("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/counts/2.eagle.acanthoxyla/", pattern = "counts.txt$", full.names = TRUE)

# function to read and clean the featurecounts
clean_one_file <- function(f) {
  
  # read
  df <- read_delim(f, delim = "\t", comment = "#", col_types = cols())
  
  # get BAM columns (from featureCounts)
  bam_cols <- colnames(df)[7:ncol(df)]
  
  # extract BAM names
  new_names <- str_extract(bam_cols, "[A-Z]{3}-[A-Z]{2}-[A-Z]-[0-9]+")
  
  # fallback if regex fails
  new_names[is.na(new_names)] <- bam_cols[is.na(new_names)]
  
  # rename columns
  colnames(df)[7:ncol(df)] <- new_names
  
  # clean Chr + Strand 
  df <- df %>%
    mutate(
      Chr = map_chr(str_split(Chr, ";"), 1),
      Strand = map_chr(str_split(Strand, ";"), 1)
    )
  
  # output filename
  out_file <- basename(f) %>%
    str_replace("_eagle_gene_counts.txt", "_eagle_gene_counts_cleaned.tsv")
  
  # save
  write_tsv(df, file.path("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned", out_file))
  
  return(df)
}

# run on all files
cleaned_list <- lapply(files, clean_one_file)


# QC raw counts of Acanthoxyla -----------------------------------------------------------

counts_dir_ax <- "/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned"
files <- list.files(counts_dir_ax, pattern = "cleaned.tsv$", full.names = TRUE)

# Load each cleaned count matrix
for (f in files){
  obj_name <- basename(f) %>% str_remove("_eagle_gene_counts_cleaned.tsv")
  df <- read_tsv(f, col_types = cols())
  assign(obj_name, df, envir = .GlobalEnv)
}


# Extract library size
get_libsizes <- function(df, file_name) {
  df %>%
    select(Geneid, where(is.numeric)) %>%
    pivot_longer(-Geneid, names_to = "sample", values_to = "count") %>%
    group_by(sample) %>%
    summarise(lib_size = sum(count, na.rm = TRUE)) %>%
    mutate(file = file_name)
}

qc_df <- bind_rows(
  get_libsizes(axg_A1, "axg_A1"),
  get_libsizes(axg_B, "axg_B"),
  get_libsizes(axi_A, "axi_A"),
  get_libsizes(axi_B1, "axi_B1"),
  get_libsizes(axp_A1, "axp_A1"),
  get_libsizes(axp_B, "axp_B"),
  get_libsizes(axx_A1, "axx_A1"),
  get_libsizes(axx_A3, "axx_A3")) 


qc_df <- qc_df %>%
  mutate(sample = as.character(sample)) %>%
  filter(str_detect(sample, "^[A-Z]{3}-[A-Z]{2}-[A-Z]-[0-9]+$")) %>%
  mutate(
    parts = str_split_fixed(sample, "-", 4),
    lineage = parts[,1],
    population = parts[,2],
    tissue = parts[,3],
    replicate = parts[,4],
    pop_tissue = interaction(population, tissue, sep = " / ")
  )


qc_df


# Dotplot of total raw counts per sample

p <- ggplot(qc_df, aes(x = file, y = lib_size,
                  colour = pop_tissue)) +
  geom_point(position = position_jitter(width = 0.25, height = 0),
             size = 2.5, alpha = 0.7) +
  scale_y_log10(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
  theme_bw() +
  labs(x = "Lineage_subgenome", y = "N reads mapped to genes (log10+1")

#ggsave("./acanthoxyla_expr/acanthoxyla_QC_raw_counts.pdf", plot = p, width = 10, height = 6)




# PCA - Acanthoxyla raw counts --------------------------------------------

# ── AXG A1 ────────────────────────────────────────────────────────────────────

axg_A1_mat <- as.matrix(axg_A1_counts[, 7:ncol(axg_A1_counts)])
rownames(axg_A1_mat) <- axg_A1_counts$Geneid

axg_A1_coldata <- data.frame(
  row.names  = colnames(axg_A1_mat),
  population = str_split_fixed(colnames(axg_A1_mat), "-", 4)[, 2],
  tissue     = str_split_fixed(colnames(axg_A1_mat), "-", 4)[, 3],
  replicate  = str_split_fixed(colnames(axg_A1_mat), "-", 4)[, 4]
)
axg_A1_coldata$pop_tissue <- factor(paste(axg_A1_coldata$population, axg_A1_coldata$tissue, sep = "_"))

axg_A1_keep <- rowSums(axg_A1_mat >= 10) >= 2
axg_A1_dds  <- DESeqDataSetFromMatrix(countData = axg_A1_mat[axg_A1_keep, ],
                                      colData   = axg_A1_coldata,
                                      design    = ~ pop_tissue)
axg_A1_vsd  <- vst(axg_A1_dds, blind = TRUE)

plotPCA(axg_A1_vsd, intgroup = c("population", "tissue")) +
  geom_text_repel(aes(label = name), size = 2.5, max.overlaps = 20) +
  theme_bw() +
  ggtitle("AXG mapped to A1")

# ── AXG B ─────────────────────────────────────────────────────────────────────

axg_B_mat <- as.matrix(axg_B_counts[, 7:ncol(axg_B_counts)])
rownames(axg_B_mat) <- axg_B_counts$Geneid

axg_B_coldata <- data.frame(
  row.names  = colnames(axg_B_mat),
  population = str_split_fixed(colnames(axg_B_mat), "-", 4)[, 2],
  tissue     = str_split_fixed(colnames(axg_B_mat), "-", 4)[, 3],
  replicate  = str_split_fixed(colnames(axg_B_mat), "-", 4)[, 4]
)
axg_B_coldata$pop_tissue <- factor(paste(axg_B_coldata$population, axg_B_coldata$tissue, sep = "_"))

axg_B_keep <- rowSums(axg_B_mat >= 10) >= 2
axg_B_dds  <- DESeqDataSetFromMatrix(countData = axg_B_mat[axg_B_keep, ],
                                     colData   = axg_B_coldata,
                                     design    = ~ pop_tissue)
axg_B_vsd  <- vst(axg_B_dds, blind = TRUE)

plotPCA(axg_B_vsd, intgroup = c("population", "tissue")) +
  geom_text_repel(aes(label = name), size = 2.5, max.overlaps = 20) +
  theme_bw() +
  ggtitle("AXG mapped to B")


# ── AXI A ─────────────────────────────────────────────────────────────────────
# AXI has one population (WB) so design = ~ tissue

axi_A_mat <- as.matrix(axi_A_counts[, 7:ncol(axi_A_counts)])
rownames(axi_A_mat) <- axi_A_counts$Geneid

axi_A_coldata <- data.frame(
  row.names  = colnames(axi_A_mat),
  population = str_split_fixed(colnames(axi_A_mat), "-", 4)[, 2],
  tissue     = str_split_fixed(colnames(axi_A_mat), "-", 4)[, 3],
  replicate  = str_split_fixed(colnames(axi_A_mat), "-", 4)[, 4]
)
axi_A_coldata$pop_tissue <- factor(paste(axi_A_coldata$population, axi_A_coldata$tissue, sep = "_"))

axi_A_keep <- rowSums(axi_A_mat >= 10) >= 2
axi_A_dds  <- DESeqDataSetFromMatrix(countData = axi_A_mat[axi_A_keep, ],
                                     colData   = axi_A_coldata,
                                     design    = ~ tissue)
axi_A_vsd  <- vst(axi_A_dds, blind = TRUE)

plotPCA(axi_A_vsd, intgroup = c("population", "tissue")) +
  geom_text_repel(aes(label = name), size = 2.5, max.overlaps = 20) +
  theme_bw() +
  ggtitle("AXI mapped to A")



# ── AXI B1 ────────────────────────────────────────────────────────────────────

axi_B1_mat <- as.matrix(axi_B1_counts[, 7:ncol(axi_B1_counts)])
rownames(axi_B1_mat) <- axi_B1_counts$Geneid

axi_B1_coldata <- data.frame(
  row.names  = colnames(axi_B1_mat),
  population = str_split_fixed(colnames(axi_B1_mat), "-", 4)[, 2],
  tissue     = str_split_fixed(colnames(axi_B1_mat), "-", 4)[, 3],
  replicate  = str_split_fixed(colnames(axi_B1_mat), "-", 4)[, 4]
)
axi_B1_coldata$pop_tissue <- factor(paste(axi_B1_coldata$population, axi_B1_coldata$tissue, sep = "_"))

axi_B1_keep <- rowSums(axi_B1_mat >= 10) >= 2
axi_B1_dds  <- DESeqDataSetFromMatrix(countData = axi_B1_mat[axi_B1_keep, ],
                                      colData   = axi_B1_coldata,
                                      design    = ~ tissue)
axi_B1_vsd  <- vst(axi_B1_dds, blind = TRUE)

plotPCA(axi_B1_vsd, intgroup = c("population", "tissue")) +
  geom_text_repel(aes(label = name), size = 2.5, max.overlaps = 20) +
  theme_bw() +
  ggtitle("AXI mapped to B1")



# ── AXP A1 ────────────────────────────────────────────────────────────────────

axp_A1_mat <- as.matrix(axp_A1_counts[, 7:ncol(axp_A1_counts)])
rownames(axp_A1_mat) <- axp_A1_counts$Geneid

axp_A1_coldata <- data.frame(
  row.names  = colnames(axp_A1_mat),
  population = str_split_fixed(colnames(axp_A1_mat), "-", 4)[, 2],
  tissue     = str_split_fixed(colnames(axp_A1_mat), "-", 4)[, 3],
  replicate  = str_split_fixed(colnames(axp_A1_mat), "-", 4)[, 4]
)
axp_A1_coldata$pop_tissue <- factor(paste(axp_A1_coldata$population, axp_A1_coldata$tissue, sep = "_"))

axp_A1_keep <- rowSums(axp_A1_mat >= 10) >= 2
axp_A1_dds  <- DESeqDataSetFromMatrix(countData = axp_A1_mat[axp_A1_keep, ],
                                      colData   = axp_A1_coldata,
                                      design    = ~ pop_tissue)
axp_A1_vsd  <- vst(axp_A1_dds, blind = TRUE)

plotPCA(axp_A1_vsd, intgroup = c("population", "tissue")) +
  geom_text_repel(aes(label = name), size = 2.5, max.overlaps = 20) +
  theme_bw() +
  ggtitle("AXP mapped to A1")

# ── AXP B ─────────────────────────────────────────────────────────────────────

axp_B_mat <- as.matrix(axp_B_counts[, 7:ncol(axp_B_counts)])
rownames(axp_B_mat) <- axp_B_counts$Geneid

axp_B_coldata <- data.frame(
  row.names  = colnames(axp_B_mat),
  population = str_split_fixed(colnames(axp_B_mat), "-", 4)[, 2],
  tissue     = str_split_fixed(colnames(axp_B_mat), "-", 4)[, 3],
  replicate  = str_split_fixed(colnames(axp_B_mat), "-", 4)[, 4]
)
axp_B_coldata$pop_tissue <- factor(paste(axp_B_coldata$population, axp_B_coldata$tissue, sep = "_"))

axp_B_keep <- rowSums(axp_B_mat >= 10) >= 2
axp_B_dds  <- DESeqDataSetFromMatrix(countData = axp_B_mat[axp_B_keep, ],
                                     colData   = axp_B_coldata,
                                     design    = ~ pop_tissue)
axp_B_vsd  <- vst(axp_B_dds, blind = TRUE)

plotPCA(axp_B_vsd, intgroup = c("population", "tissue")) +
  geom_text_repel(aes(label = name), size = 2.5, max.overlaps = 20) +
  theme_bw() +
  ggtitle("AXP mapped to B")

# ── AXX A1 ────────────────────────────────────────────────────────────────────

axx_A1_mat <- as.matrix(axx_A1_counts[, 7:ncol(axx_A1_counts)])
rownames(axx_A1_mat) <- axx_A1_counts$Geneid

axx_A1_coldata <- data.frame(
  row.names  = colnames(axx_A1_mat),
  population = str_split_fixed(colnames(axx_A1_mat), "-", 4)[, 2],
  tissue     = str_split_fixed(colnames(axx_A1_mat), "-", 4)[, 3],
  replicate  = str_split_fixed(colnames(axx_A1_mat), "-", 4)[, 4]
)
axx_A1_coldata$pop_tissue <- factor(paste(axx_A1_coldata$population, axx_A1_coldata$tissue, sep = "_"))

axx_A1_keep <- rowSums(axx_A1_mat >= 10) >= 2
axx_A1_dds  <- DESeqDataSetFromMatrix(countData = axx_A1_mat[axx_A1_keep, ],
                                      colData   = axx_A1_coldata,
                                      design    = ~ pop_tissue)
axx_A1_vsd  <- vst(axx_A1_dds, blind = TRUE)

plotPCA(axx_A1_vsd, intgroup = c("population", "tissue")) +
  geom_text_repel(aes(label = name), size = 2.5, max.overlaps = 20) +
  theme_bw() +
  ggtitle("AXX mapped to A1")

# ── AXX A3 ────────────────────────────────────────────────────────────────────

axx_A3_mat <- as.matrix(axx_A3_counts[, 7:ncol(axx_A3_counts)])
rownames(axx_A3_mat) <- axx_A3_counts$Geneid

axx_A3_coldata <- data.frame(
  row.names  = colnames(axx_A3_mat),
  population = str_split_fixed(colnames(axx_A3_mat), "-", 4)[, 2],
  tissue     = str_split_fixed(colnames(axx_A3_mat), "-", 4)[, 3],
  replicate  = str_split_fixed(colnames(axx_A3_mat), "-", 4)[, 4]
)
axx_A3_coldata$pop_tissue <- factor(paste(axx_A3_coldata$population, axx_A3_coldata$tissue, sep = "_"))

axx_A3_keep <- rowSums(axx_A3_mat >= 10) >= 2
axx_A3_dds  <- DESeqDataSetFromMatrix(countData = axx_A3_mat[axx_A3_keep, ],
                                      colData   = axx_A3_coldata,
                                      design    = ~ pop_tissue)
axx_A3_vsd  <- vst(axx_A3_dds, blind = TRUE)

plotPCA(axx_A3_vsd, intgroup = c("population", "tissue")) +
  geom_text_repel(aes(label = name), size = 2.5, max.overlaps = 20) +
  theme_bw() +
  ggtitle("AXX mapped to A3")


# Load TPM df of Acanthoxyla & Clitarchus --------------------------------

tpm_dir_ax <- "/nesi/nobackup/ga02470/rnaseq_map/counts/2.eagle.acanthoxyla"
tpm_dir_cli <- "/nesi/nobackup/ga02470/rnaseq_map/counts/tpm_cli"

tpm_files <- list(
  axg_A1 = file.path(tpm_dir_ax, "axg_A1_eagle_gene_counts_tpm.txt"),
  axg_B = file.path(tpm_dir_ax, "axg_B_eagle_gene_counts_tpm.txt"),
  axp_A1 = file.path(tpm_dir_ax, "axp_A1_eagle_gene_counts_updated_tpm.txt"),
  axp_B = file.path(tpm_dir_ax, "axp_B_eagle_gene_counts_updated_tpm.txt"),
  axi_A = file.path(tpm_dir_ax, "axi_A_eagle_gene_counts_tpm.txt"),
  axi_B1 = file.path(tpm_dir_ax, "axi_B1_eagle_gene_counts_tpm.txt"),
  axx_A1 = file.path(tpm_dir_ax, "axx_A1_eagle_gene_counts_updated_tpm.txt"),
  axx_A3 = file.path(tpm_dir_ax, "axx_A3_eagle_gene_counts_updated_tpm.txt"),
  cli_TP = file.path(tpm_dir_cli, "cli_female_sexual_gene_counts_cleaned_tpm.txt"),
  cli_CK = file.path(tpm_dir_cli, "cli_partheno_gene_counts_cleaned_tpm.txt")
)

# Function to load df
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
for (genome in names(tpm_files)){
  assign(paste0("tpm_", genome), load_tpm(tpm_files[[genome]], genome))
}

# Save cleaned TPM df
#for (obj in ls(pattern = "^tpm_")) {
  
  df <- get(obj)
  
  out_file <- paste0(obj, ".tsv")
  
  # save
  write_tsv(
    df,
    file.path(
      "/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned",
      out_file
    )
  )
#}


# Subset to single population per lineage ---------------------------------

colnames(tpm_axi_A) #WB pop
colnames(tpm_axg_A1) #AB pop
colnames(tpm_axp_A1) 
colnames(tpm_axx_A1) 

# Subset axp to MK population
mk_cols_A1 <- grep("\\.AXP\\.MK\\.", colnames(tpm_axp_A1), value = TRUE)
mk_cols_B <- grep("\\.AXP\\.MK\\.", colnames(tpm_axp_B), value = TRUE)

tpm_axp_A1 <- tpm_axp_A1 %>%
  select(Geneid, Chr, all_of(mk_cols_A1))

tpm_axp_B <- tpm_axp_B %>%
  select(Geneid, Chr, all_of(mk_cols_B))

colnames(tpm_axp_A1)
colnames(tpm_axp_B)

# Subset axx to TA population
ta_cols_A1 <- grep("\\.AXX\\.TA\\.", colnames(tpm_axx_A1), value = TRUE)
ta_cols_A3 <- grep("\\.AXX\\.TA\\.", colnames(tpm_axx_A3), value = TRUE)

tpm_axx_A1 <- tpm_axx_A1 %>%
  select(Geneid, Chr, all_of(ta_cols_A1))

tpm_axx_A3 <- tpm_axx_A3 %>%
  select(Geneid, Chr, all_of(ta_cols_A3))

colnames(tpm_axx_A1)
colnames(tpm_axx_A3)

## fixing a weird sample name in axx df
colnames(tpm_axx_A1)[8] <- "axx_A1.AXX.TA.O.F.A1"
colnames(tpm_axx_A3)[8] <- "axx_A1.AXX.TA.O.F.A1"


# Define samples ----------------------------------------------------------

## axg_A1
axg_A1_L <- grep("\\.AXG\\.[^.]+\\.L\\.", colnames(tpm_axg_A1), value = TRUE)
axg_A1_O <- grep("\\.AXG\\.[^.]+\\.O\\.", colnames(tpm_axg_A1), value = TRUE)

## axg_B
axg_B_L <- grep("\\.AXG\\.[^.]+\\.L\\.", colnames(tpm_axg_B), value = TRUE)
axg_B_O <- grep("\\.AXG\\.[^.]+\\.O\\.", colnames(tpm_axg_B), value = TRUE)

## axp_A1
axp_A1_L <- grep("\\.AXP\\.[^.]+\\.L\\.", colnames(tpm_axp_A1), value = TRUE)
axp_A1_O <- grep("\\.AXP\\.[^.]+\\.O\\.", colnames(tpm_axp_A1), value = TRUE)

## axp_B
axp_B_L <- grep("\\.AXP\\.[^.]+\\.L\\.", colnames(tpm_axp_B), value = TRUE)
axp_B_O <- grep("\\.AXP\\.[^.]+\\.O\\.", colnames(tpm_axp_B), value = TRUE)

## axi_A
axi_A_L <- grep("\\.AXI\\.[^.]+\\.L\\.", colnames(tpm_axi_A), value = TRUE)
axi_A_O <- grep("\\.AXI\\.[^.]+\\.O\\.", colnames(tpm_axi_A), value = TRUE)

## axi_B1
axi_B1_L <- grep("\\.AXI\\.[^.]+\\.L\\.", colnames(tpm_axi_B1), value = TRUE)
axi_B1_O <- grep("\\.AXI\\.[^.]+\\.O\\.", colnames(tpm_axi_B1), value = TRUE)

## axx_A1
axx_A1_L <- grep("\\.AXX\\.[^.]+\\.L\\.", colnames(tpm_axx_A1), value = TRUE)
axx_A1_O <- grep("\\.AXX\\.[^.]+\\.O\\.", colnames(tpm_axx_A1), value = TRUE)

## axx_A3
axx_A3_L <- grep("\\.AXX\\.[^.]+\\.L\\.", colnames(tpm_axx_A3), value = TRUE)
axx_A3_O <- grep("\\.AXX\\.[^.]+\\.O\\.", colnames(tpm_axx_A3), value = TRUE)

## cli
cli_CK_L <- grep("\\.CLF\\.[^.]+\\.L\\.", colnames(tpm_cli_CK), value = TRUE)
cli_CK_O <- grep("\\.CLF\\.[^.]+\\.O\\.", colnames(tpm_cli_CK), value = TRUE)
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
axp_A1_filt  <- filter_genes(tpm_axp_A1,  axp_A1_L,  axp_A1_O)
axp_B_filt   <- filter_genes(tpm_axp_B,   axp_B_L,   axp_B_O)
axi_A_filt   <- filter_genes(tpm_axi_A,   axi_A_L,   axi_A_O)
axi_B1_filt  <- filter_genes(tpm_axi_B1,  axi_B1_L,  axi_B1_O)
axx_A1_filt  <- filter_genes(tpm_axx_A1,  axx_A1_L,  axx_A1_O)
axx_A3_filt  <- filter_genes(tpm_axx_A3,  axx_A3_L,  axx_A3_O)
cli_CK_filt  <- filter_genes(tpm_cli_CK,  cli_CK_L,  cli_CK_O)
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
  gene_counts(tpm_axg_A1, axg_A1_filt, "axg_A1"),
  gene_counts(tpm_axg_B,  axg_B_filt,  "axg_B"),
  gene_counts(tpm_axp_A1, axp_A1_filt, "axp_A1"),
  gene_counts(tpm_axp_B,  axp_B_filt,  "axp_B"),
  gene_counts(tpm_axi_A,  axi_A_filt,  "axi_A"),
  gene_counts(tpm_axi_B1, axi_B1_filt, "axi_B1"),
  gene_counts(tpm_axx_A1, axx_A1_filt, "axx_A1"),
  gene_counts(tpm_axx_A3, axx_A3_filt, "axx_A3"),
  gene_counts(tpm_cli_CK, cli_CK_filt, "cli_CK"),
  gene_counts(tpm_cli_TP, cli_TP_filt, "cli_TP")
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
axg_A1_avg  <- avg_tpm(axg_A1_filt,  axg_A1_L,  axg_A1_O)
axg_B_avg   <- avg_tpm(axg_B_filt,   axg_B_L,   axg_B_O)
axp_A1_avg  <- avg_tpm(axp_A1_filt,  axp_A1_L,  axp_A1_O)
axp_B_avg   <- avg_tpm(axp_B_filt,   axp_B_L,   axp_B_O)
axi_A_avg   <- avg_tpm(axi_A_filt,   axi_A_L,   axi_A_O)
axi_B1_avg  <- avg_tpm(axi_B1_filt,  axi_B1_L,  axi_B1_O)
axx_A1_avg  <- avg_tpm(axx_A1_filt,  axx_A1_L,  axx_A1_O)
axx_A3_avg  <- avg_tpm(axx_A3_filt,  axx_A3_L,  axx_A3_O)
cli_CK_avg  <- avg_tpm(cli_CK_filt,  cli_CK_L,  cli_CK_O)
cli_TP_avg  <- avg_tpm(cli_TP_filt,  cli_TP_L,  cli_TP_O)

# Summarize mean/median TPM per dataset x ChrType x tissues

summary_avg_tpm <- bind_rows(
  axg_A1 = axg_A1_avg, axg_B  = axg_B_avg,
  axp_A1 = axp_A1_avg, axp_B  = axp_B_avg,
  axi_A  = axi_A_avg,  axi_B1 = axi_B1_avg,
  axx_A1 = axx_A1_avg, axx_A3 = axx_A3_avg,
  cli_CK = cli_CK_avg, cli_TP = cli_TP_avg, .id = "dataset") %>% 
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


# Log2TPM + 0.5 ---------------------------------------------------------------

log2_avg <- function(df){
  df %>% 
    mutate(log2_L = log2(avg_L + 0.5), log2_O = log2(avg_O + 0.5))
}

axg_A1_log2  <- log2_avg(axg_A1_avg)
axg_B_log2   <- log2_avg(axg_B_avg)
axp_A1_log2  <- log2_avg(axp_A1_avg)
axp_B_log2   <- log2_avg(axp_B_avg)
axi_A_log2   <- log2_avg(axi_A_avg)
axi_B1_log2  <- log2_avg(axi_B1_avg)
axx_A1_log2  <- log2_avg(axx_A1_avg)
axx_A3_log2  <- log2_avg(axx_A3_avg)
cli_CK_log2  <- log2_avg(cli_CK_avg)
cli_TP_log2  <- log2_avg(cli_TP_avg)

# Save log2 TPM dfs
#write_tsv(axg_A1_log2, file.path("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned", "axg_A1_eagle_gene_counts_cleaned_log2TPM.tsv"))
#write_tsv(axg_B_log2, file.path("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned", "axg_B_eagle_gene_counts_cleaned_log2TPM.tsv"))
#write_tsv(axp_A1_log2, file.path("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned", "axp_A1_eagle_gene_counts_cleaned_log2TPM.tsv"))
#write_tsv(axp_B_log2, file.path("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned", "axp_B_eagle_gene_counts_cleaned_log2TPM.tsv"))
#write_tsv(axi_A_log2, file.path("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned", "axi_A_eagle_gene_counts_cleaned_log2TPM.tsv"))
#write_tsv(axi_B1_log2, file.path("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned", "axi_B1_eagle_gene_counts_cleaned_log2TPM.tsv"))
#write_tsv(axx_A1_log2, file.path("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned", "axx_A1_eagle_gene_counts_cleaned_log2TPM.tsv"))
#write_tsv(axx_A3_log2, file.path("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned", "axx_A3_eagle_gene_counts_cleaned_log2TPM.tsv"))
#write_tsv(cli_CK_log2, file.path("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned", "cli_CK_eagle_gene_counts_cleaned_log2TPM.tsv"))
#write_tsv(cli_TP_log2, file.path("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned", "cli_TP_eagle_gene_counts_cleaned_log2TPM.tsv"))


# Subset to single-copy homoeologous genes per lineage ----------------------------

# Read single copy orthologs 
axg_ogs_A1vB <- read_delim("/nesi/nobackup/ga02470/collinearity/orthofinder/results/Results_Apr08/Orthogroups/axg_ogs_A1vB.tsv",
                       delim = "\t") %>% as.data.frame()
axi_ogs_AvB1 <- read_delim("/nesi/nobackup/ga02470/collinearity/orthofinder/results/Results_Apr08/Orthogroups/axi_ogs_AvB1.tsv",
                           delim = "\t") %>% as.data.frame()
axp_ogs_A1vB <- read_delim("/nesi/nobackup/ga02470/collinearity/orthofinder/results/Results_Apr08/Orthogroups/axp_ogs_A1vB.tsv",
                           delim = "\t") %>% as.data.frame()
axx_ogs_A1vA3 <- read_delim("/nesi/nobackup/ga02470/collinearity/orthofinder/results/Results_Apr08/Orthogroups/axx_ogs_A1vA3.tsv",
                           delim = "\t") %>% as.data.frame()

head(axg_ogs_A1vB)

# cleaning the ortholog df by removing transcript IDs (.t1) from gene IDs 
# also including only the cols of interest
axg_ogs_A1vB <- axg_ogs_A1vB %>%
  mutate(across(-Orthogroup, ~str_remove(.x, "\\.t\\d+$"))) %>% 
  select(c("Orthogroup", "axg_A1", "axg_A3_B"))

head(axg_ogs_A1vB)

axi_ogs_AvB1 <- axi_ogs_AvB1 %>%
  mutate(across(-Orthogroup, ~str_remove(.x, "\\.t\\d+$"))) %>% 
  select(c("Orthogroup", "axi_A", "axi_B1"))

head(axi_ogs_AvB1)

axp_ogs_A1vB <- axp_ogs_A1vB %>%
  mutate(across(-Orthogroup, ~str_remove(.x, "\\.t\\d+$"))) %>% 
  select(c("Orthogroup", "axp_A1", "axp_B"))

head(axp_ogs_A1vB)

axx_ogs_A1vA3 <- axx_ogs_A1vA3 %>%
  mutate(across(-Orthogroup, ~str_remove(.x, "\\.t\\d+$"))) %>% 
  select(c("Orthogroup", "axx_A1", "axx_A3"))

head(axx_ogs_A1vA3)

# Function to subset log2 df to single-copy orthologs from pairwise OG table
subset_ortho <- function(log2_df, og_table, col) {
  og_table %>%
    select(Orthogroup, Geneid = all_of(col)) %>%
    filter(!is.na(Geneid), Geneid != "") %>%
    inner_join(log2_df, by = "Geneid")
}

## AXG
axg_A1_ortho <- subset_ortho(axg_A1_log2, axg_ogs_A1vB, "axg_A1")
axg_B_ortho <- subset_ortho(axg_B_log2, axg_ogs_A1vB, "axg_A3_B")
shared_axg <- intersect(axg_A1_ortho$Orthogroup, axg_B_ortho$Orthogroup)
axg_A1_ortho <- axg_A1_ortho %>% filter(Orthogroup %in% shared_axg)
axg_B_ortho  <- axg_B_ortho  %>% filter(Orthogroup %in% shared_axg)

## AXP
axp_A1_ortho <- subset_ortho(axp_A1_log2, axp_ogs_A1vB, "axp_A1")
axp_B_ortho  <- subset_ortho(axp_B_log2,  axp_ogs_A1vB, "axp_B")
shared_axp <- intersect(axp_A1_ortho$Orthogroup, axp_B_ortho$Orthogroup)
axp_A1_ortho <- axp_A1_ortho %>% filter(Orthogroup %in% shared_axp)
axp_B_ortho  <- axp_B_ortho  %>% filter(Orthogroup %in% shared_axp)

## AXI
axi_A_ortho <- subset_ortho(axi_A_log2, axi_ogs_AvB1, "axi_A")
axi_B1_ortho <- subset_ortho(axi_B1_log2, axi_ogs_AvB1, "axi_B1")
shared_axi <- intersect(axi_A_ortho$Orthogroup, axi_B1_ortho$Orthogroup)
axi_A_ortho  <- axi_A_ortho %>% filter(Orthogroup %in% shared_axi)
axi_B1_ortho <- axi_B1_ortho %>% filter(Orthogroup %in% shared_axi)

## AXX
axx_A1_ortho <- subset_ortho(axx_A1_log2, axx_ogs_A1vA3, "axx_A1")
axx_A3_ortho <- subset_ortho(axx_A3_log2, axx_ogs_A1vA3, "axx_A3")
shared_axx <- intersect(axx_A1_ortho$Orthogroup, axx_A3_ortho$Orthogroup)
axx_A1_ortho <- axx_A1_ortho %>% filter(Orthogroup %in% shared_axx)
axx_A3_ortho <- axx_A3_ortho %>% filter(Orthogroup %in% shared_axx)

# Count genes retained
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
  gene_counts(tpm_axg_A1, axg_A1_ortho, "axg_A1"),
  gene_counts(tpm_axg_B,  axg_B_ortho,  "axg_B"),
  gene_counts(tpm_axp_A1, axp_A1_ortho, "axp_A1"),
  gene_counts(tpm_axp_B,  axp_B_ortho,  "axp_B"),
  gene_counts(tpm_axi_A,  axi_A_ortho,  "axi_A"),
  gene_counts(tpm_axi_B1, axi_B1_ortho, "axi_B1"),
  gene_counts(tpm_axx_A1, axx_A1_ortho, "axx_A1"),
  gene_counts(tpm_axx_A3, axx_A3_ortho, "axx_A3")
)

gene_count_summary


# Plot log2(TPM) between haps ---------------------------------------------

# Combine all into one long df
all_ortho_TPM <- bind_rows(
  axg_A1_ortho %>% mutate(lineage = "AXG", subgenome = "A1"),
  axg_B_ortho %>% mutate(lineage = "AXG", subgenome = "B"),
  axp_A1_ortho %>% mutate(lineage = "AXP", subgenome = "A1"),
  axp_B_ortho  %>% mutate(lineage = "AXP", subgenome = "B"),
  axi_A_ortho  %>% mutate(lineage = "AXI", subgenome = "A"),
  axi_B1_ortho %>% mutate(lineage = "AXI", subgenome = "B1"),
  axx_A1_ortho %>% mutate(lineage = "AXX", subgenome = "A1"),
  axx_A3_ortho %>% mutate(lineage = "AXX", subgenome = "A3")
)

all_ortho_TPM_long <- all_ortho_TPM %>% 
  pivot_longer(cols = c(log2_L, log2_O), 
               names_to = "tissue", values_to = "log2TPM") %>% 
  mutate(tissue = recode(tissue, log2_L = "Leg", log2_O = "Ovary"),
         group = paste(lineage, subgenome, sep = "_"))

head(all_ortho_TPM_long)

# Split by tissue
all_ortho_TPM_long_leg <- all_ortho_TPM_long %>% 
  filter(tissue == "Leg")

all_ortho_TPM_long_ovary <- all_ortho_TPM_long %>% 
  filter(tissue == "Ovary")

head(all_ortho_TPM_long_leg)
head(all_ortho_TPM_long_ovary)

# N orthologs retained per pairwise comparison
n_label_leg <- all_ortho_TPM_long_leg %>% 
  group_by(group) %>% 
  summarise(n = n_distinct(Orthogroup), .groups = "drop") %>% 
  mutate(x_label = paste0(group, "\nN = ", scales::comma(n)))

n_label_ovary <- all_ortho_TPM_long_ovary %>% 
  group_by(group) %>% 
  summarise(n = n_distinct(Orthogroup), .groups = "drop") %>% 
  mutate(x_label = paste0(group, "\nN = ", scales::comma(n)))

head(n_label_leg)
head(n_label_ovary)

leg_labels <- setNames(n_label_leg$x_label, n_label_leg$group)
ovary_labels <- setNames(n_label_ovary$x_label, n_label_ovary$group)

leg_labels
ovary_labels

# Wilcoxon test with BH correction
pvals_leg <- all_ortho_TPM_long_leg %>% 
  group_by(lineage) %>% 
  summarise(p = wilcox.test(log2TPM ~ subgenome, exact = FALSE)$p.value,
    .groups = "drop") %>%
  mutate(p_adj = p.adjust(p, method = "BH"),
    label = paste0("Padj = ", signif(p_adj, 2)))

pvals_ovary <- all_ortho_TPM_long_ovary %>% 
  group_by(lineage) %>% 
  summarise(p = wilcox.test(log2TPM ~ subgenome, exact = FALSE)$p.value,
            .groups = "drop") %>%
  mutate(p_adj = p.adjust(p, method = "BH"),
         label = paste0("Padj = ", signif(p_adj, 2)))

pvals_leg
pvals_ovary


# Add x-position for p-value annotations (one per lineage, centred between the two subgenome groups)
pval_x_leg <- all_ortho_TPM_long_leg %>%
  group_by(lineage) %>%
  summarise(x_pos = mean(as.numeric(factor(group, levels = unique(all_ortho_TPM_long_leg$group)))),
            .groups = "drop") %>%
  left_join(pvals_leg, by = "lineage")

pval_x_ovary <- all_ortho_TPM_long_ovary %>%
  group_by(lineage) %>%
  summarise(x_pos = mean(as.numeric(factor(group, levels = unique(all_ortho_TPM_long_ovary$group)))),
            .groups = "drop") %>%
  left_join(pvals_ovary, by = "lineage")


# Plot
plot_leg_log2TPM <- ggplot(all_ortho_TPM_long_leg, aes(x = group, y = log2TPM)) +
  geom_boxplot(fill = "grey90", colour = "black", width = 0.6, outlier.size = 0.5) +
  scale_x_discrete(labels = leg_labels) +
  scale_y_continuous(breaks = seq(floor(min(all_ortho_TPM_long_leg$log2TPM, na.rm = TRUE)),
                                  ceiling(max(all_ortho_TPM_long_leg$log2TPM, na.rm = TRUE)),
                                  by = 2)) +  
  geom_text(data = pval_x_leg,
            aes(x = x_pos, y = ceiling(max(all_ortho_TPM_long_leg$log2TPM, na.rm = TRUE)) + 0.5,
                label = label),
            inherit.aes = FALSE, size = 3) +
  labs(x = NULL, y = "log2(TPM+0.5)", title = "Legs") +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

plot_ovary_log2TPM <- ggplot(all_ortho_TPM_long_ovary, aes(x = group, y = log2TPM)) +
  geom_boxplot(fill = "grey90", colour = "black", width = 0.6, outlier.size = 0.5) +
  scale_x_discrete(labels = ovary_labels) +
  scale_y_continuous(breaks = seq(floor(min(all_ortho_TPM_long_ovary$log2TPM, na.rm = TRUE)),
                                  ceiling(max(all_ortho_TPM_long_ovary$log2TPM, na.rm = TRUE)),
                                  by = 2)) +
  geom_text(data = pval_x_ovary,
            aes(x = x_pos, y = ceiling(max(all_ortho_TPM_long_ovary$log2TPM, na.rm = TRUE)) + 0.5,
                label = label),
            inherit.aes = FALSE, size = 3) +
  labs(x = NULL, y = "log2(TPM+0.5)", title = "Ovaries") +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

plot_leg_log2TPM
plot_ovary_log2TPM

#ggsave("./acanthoxyla_expr/acanthoxyla_leg_log2TPM.pdf", plot = plot_leg_log2TPM, width = 10, height = 6)
#ggsave("./acanthoxyla_expr/acanthoxyla_ovary_log2TPM.pdf", plot = plot_ovary_log2TPM, width = 10, height = 6)



# Expression bias ---------------------------------------------------------

#========== AXG ==========

axg_ortho <- left_join(axg_A1_ortho, axg_B_ortho, by = "Orthogroup",
                       suffix = c("_A1hap", "_Bhap"))

## compute dosage-corrected expression bias
## EB = log2 ((TPM_A_hap+0.5) / (2 * TPM_B_hap+0.5)) = log2(TPM_A1+0.5) - (1 + log2(TPM_B+0.5))

axg_ortho$EB_L <- axg_ortho$log2_L_A1hap - axg_ortho$log2_L_Bhap - 1
axg_ortho$EB_O <- axg_ortho$log2_O_A1hap - axg_ortho$log2_O_Bhap - 1

## classify bias

classify_bias <- function(x) {
  ifelse(x > 1, "A-dominant",
         ifelse(x < -1, "B-dominant", "Nondominant"))
}

axg_ortho$bias_L <- classify_bias(axg_ortho$EB_L)
axg_ortho$bias_O <- classify_bias(axg_ortho$EB_O)

## long format for plotting

axg_ortho_long <- axg_ortho %>% 
  select(Orthogroup, EB_L, EB_O, bias_L, bias_O) %>% 
  pivot_longer(cols = c(EB_L, EB_O), names_to = "Tissue", values_to = "EB") %>% 
  mutate(Tissue = recode(Tissue, "EB_L" = "Leg", "EB_O" = "Ovary"),
         bias = ifelse(Tissue == "Leg", bias_L, bias_O))

## Bias counts per tissue for labels

axg_bias_counts <- axg_ortho_long %>% 
  group_by(Tissue, bias) %>% 
  summarise(n = n(), .groups = "drop") %>% 
  mutate(label = paste0(bias, "\nn=", n))

## Plot

ggplot(axg_ortho_long, aes(x = EB, fill = bias)) +
  geom_histogram(binwidth = 0.2, colour = "white", linewidth = 0.1) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", colour = "grey30") +
  geom_vline(xintercept = 0, linetype = "solid", colour = "black", linewidth = 0.4) +
  scale_fill_manual(values = c("A-dominant" = "#2166ac",
                               "B-dominant"  = "#d6604d",
                               "Nondominant" = "grey70")) +
  facet_wrap(~ Tissue, ncol = 1) +
  geom_text(
    data = axg_bias_counts,
    aes(x = c(-3, 0, 3)[match(bias, c("B-dominant", "Nondominant", "A-dominant"))],
        y = Inf, label = paste0(bias, "\nn=", n)),
    vjust = 1.5, size = 3.5, inherit.aes = FALSE
  ) +
  labs(
    x = "Expression bias (EB)",
    y = "Number of homoeologous pairs",
    title = "AXG subgenome expression bias",
    fill = "Bias class"
  ) +
  theme_bw(base_size = 12) +
  theme(strip.background = element_rect(fill = "grey90"))



#======== AXP ==========

axp_ortho <- left_join(axp_A1_ortho, axp_B_ortho, by = "Orthogroup",
                       suffix = c("_A1hap", "_Bhap"))

## compute dosage-corrected expression bias
## EB = log2 ((TPM_A_hap+0.5) / (2 * TPM_B_hap+0.5)) = log2(TPM_A1+0.5) - (1 + log2(TPM_B+0.5))

axp_ortho$EB_L <- axp_ortho$log2_L_A1hap - axp_ortho$log2_L_Bhap - 1
axp_ortho$EB_O <- axp_ortho$log2_O_A1hap - axp_ortho$log2_O_Bhap - 1

## classify bias

classify_bias <- function(x) {
  ifelse(x > 1, "A-dominant",
         ifelse(x < -1, "B-dominant", "Nondominant"))
}

axp_ortho$bias_L <- classify_bias(axp_ortho$EB_L)
axp_ortho$bias_O <- classify_bias(axp_ortho$EB_O)

## long format for plotting

axp_ortho_long <- axp_ortho %>% 
  select(Orthogroup, EB_L, EB_O, bias_L, bias_O) %>% 
  pivot_longer(cols = c(EB_L, EB_O), names_to = "Tissue", values_to = "EB") %>% 
  mutate(Tissue = recode(Tissue, "EB_L" = "Leg", "EB_O" = "Ovary"),
         bias = ifelse(Tissue == "Leg", bias_L, bias_O))

## Bias counts per tissue for labels

axp_bias_counts <- axp_ortho_long %>% 
  group_by(Tissue, bias) %>% 
  summarise(n = n(), .groups = "drop") %>% 
  mutate(label = paste0(bias, "\nn=", n))

## Plot

ggplot(axp_ortho_long, aes(x = EB, fill = bias)) +
  geom_histogram(binwidth = 0.2, colour = "white", linewidth = 0.1) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", colour = "grey30") +
  geom_vline(xintercept = 0, linetype = "solid", colour = "black", linewidth = 0.4) +
  scale_fill_manual(values = c("A-dominant" = "#2166ac",
                               "B-dominant"  = "#d6604d",
                               "Nondominant" = "grey70")) +
  facet_wrap(~ Tissue, ncol = 1) +
  geom_text(
    data = axp_bias_counts,
    aes(x = c(-3, 0, 3)[match(bias, c("B-dominant", "Nondominant", "A-dominant"))],
        y = Inf, label = paste0(bias, "\nn=", n)),
    vjust = 1.5, size = 3.5, inherit.aes = FALSE
  ) +
  labs(
    x = "Expression bias (EB)",
    y = "Number of homoeologous pairs",
    title = "AXP subgenome expression bias",
    fill = "Bias class"
  ) +
  theme_bw(base_size = 12) +
  theme(strip.background = element_rect(fill = "grey90"))



#========== AXI =============

axi_ortho <- left_join(axi_A_ortho, axi_B1_ortho, by = "Orthogroup",
                       suffix = c("_Ahap", "_B1hap"))

## compute dosage-corrected expression bias
## EB = log2(2 * TPM_A / TPM_B) = log2(2) + log2_A - log2_B = 1 + log2_A - log2_B

axi_ortho$EB_L <- 1 + axi_ortho$log2_L_Ahap - axi_ortho$log2_L_B1hap
axi_ortho$EB_O <- 1 + axi_ortho$log2_O_Ahap - axi_ortho$log2_O_B1hap

## classify bias

classify_bias <- function(x) {
  ifelse(x > 1, "A-dominant",
         ifelse(x < -1, "B-dominant", "Nondominant"))
}

axi_ortho$bias_L <- classify_bias(axi_ortho$EB_L)
axi_ortho$bias_O <- classify_bias(axi_ortho$EB_O)

## long format for plotting

axi_ortho_long <- axi_ortho %>% 
  select(Orthogroup, EB_L, EB_O, bias_L, bias_O) %>% 
  pivot_longer(cols = c(EB_L, EB_O), names_to = "Tissue", values_to = "EB") %>% 
  mutate(Tissue = recode(Tissue, "EB_L" = "Leg", "EB_O" = "Ovary"),
         bias = ifelse(Tissue == "Leg", bias_L, bias_O))

## Bias counts per tissue for labels

axi_bias_counts <- axi_ortho_long %>% 
  group_by(Tissue, bias) %>% 
  summarise(n = n(), .groups = "drop") %>% 
  mutate(label = paste0(bias, "\nn=", n))

## Plot

ggplot(axi_ortho_long, aes(x = EB, fill = bias)) +
  geom_histogram(binwidth = 0.2, colour = "white", linewidth = 0.1) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", colour = "grey30") +
  geom_vline(xintercept = 0, linetype = "solid", colour = "black", linewidth = 0.4) +
  scale_fill_manual(values = c("A-dominant" = "#2166ac",
                               "B-dominant"  = "#d6604d",
                               "Nondominant" = "grey70")) +
  facet_wrap(~ Tissue, ncol = 1) +
  geom_text(
    data = axi_bias_counts,
    aes(x = c(-3, 0, 3)[match(bias, c("B-dominant", "Nondominant", "A-dominant"))],
        y = Inf, label = paste0(bias, "\nn=", n)),
    vjust = 1.5, size = 3.5, inherit.aes = FALSE
  ) +
  labs(
    x = "Expression bias (EB)",
    y = "Number of homoeologous pairs",
    title = "AXI subgenome expression bias",
    fill = "Bias class"
  ) +
  theme_bw(base_size = 12) +
  theme(strip.background = element_rect(fill = "grey90"))



# AXX: EB = log2 ((TPM_A1_hap + 1) / (TPM_A3_hap + 1))

axx_ortho <- left_join(axx_A1_ortho, axx_A3_ortho, by = "Orthogroup",
                       suffix = c("_A1hap", "_A3hap"))

## compute dosage-corrected expression bias
## EB = log2 ((TPM_A + 1) / (TPM_B + 1))  =  log2_TPM_A - log2_TPM_B

axx_ortho$EB_L <- axx_ortho$log2_L_A1hap - axx_ortho$log2_L_A3hap
axx_ortho$EB_O <- axx_ortho$log2_O_A1hap - axx_ortho$log2_O_A3hap

## classify bias

classify_bias <- function(x) {
  ifelse(x > 1, "A1-dominant",
         ifelse(x < -1, "A3-dominant", "Nondominant"))
}

axx_ortho$bias_L <- classify_bias(axx_ortho$EB_L)
axx_ortho$bias_O <- classify_bias(axx_ortho$EB_O)

## long format for plotting

axx_ortho_long <- axx_ortho %>% 
  select(Orthogroup, EB_L, EB_O, bias_L, bias_O) %>% 
  pivot_longer(cols = c(EB_L, EB_O), names_to = "Tissue", values_to = "EB") %>% 
  mutate(Tissue = recode(Tissue, "EB_L" = "Leg", "EB_O" = "Ovary"),
         bias = ifelse(Tissue == "Leg", bias_L, bias_O))

## Bias counts per tissue for labels

axx_bias_counts <- axx_ortho_long %>% 
  group_by(Tissue, bias) %>% 
  summarise(n = n(), .groups = "drop") %>% 
  mutate(label = paste0(bias, "\nn=", n))

## Plot

ggplot(axx_ortho_long, aes(x = EB, fill = bias)) +
  geom_histogram(binwidth = 0.2, colour = "white", linewidth = 0.1) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", colour = "grey30") +
  geom_vline(xintercept = 0, linetype = "solid", colour = "black", linewidth = 0.4) +
  scale_fill_manual(values = c("A1-dominant" = "#2166ac",
                               "A3-dominant"  = "#d6604d",
                               "Nondominant" = "grey70")) +
  facet_wrap(~ Tissue, ncol = 1) +
  geom_text(
    data = axp_bias_counts,
    aes(x = c(-3, 0, 3)[match(bias, c("A1-dominant", "Nondominant", "A3-dominant"))],
        y = Inf, label = paste0(bias, "\nn=", n)),
    vjust = 1.5, size = 3.5, inherit.aes = FALSE
  ) +
  labs(
    x = "Expression bias (EB)",
    y = "Number of homoeologous pairs",
    title = "AXX subgenome expression bias",
    fill = "Bias class"
  ) +
  theme_bw(base_size = 12) +
  theme(strip.background = element_rect(fill = "grey90"))

# Annotate chromosomes in log2TPM df ----------------------------------------------------

# Clitarchus - X, chr11, chr13, chr17, autosomes

annotate_cli <- function(tpm){
  keep_scf <- paste0("scaffold_", 1:18)
  tpm %>% 
    filter(Chr %in% keep_scf) %>% 
    mutate(ChrType = case_when(
      Chr == "scaffold_2" ~ "X",
      Chr == "scaffold_11" ~ "chr11",
      Chr == "scaffold_13" ~ "chr13",
      Chr == "scaffold_17" ~ "chr17",
      TRUE ~ "Autosomes"
    ))
}


# Clitarchus - X, autosomes

annotate_cli <- function(tpm){
  keep_scf <- paste0("scaffold_", 1:18)
  tpm %>% 
    filter(Chr %in% keep_scf) %>% 
    mutate(ChrType = if_else(Chr %in% "scaffold_2", "X", "Autosome"))
}

cli_TP_log2tpm_annotated <- annotate_cli(cli_CK_log2) 
cli_CK_log2tpm_annotated <- annotate_cli(cli_TP_log2)


# Acanthoxyla B haps - X, chr11, chr13, chr17, autosomes

annotate_B <- function(tpm) {
  tpm %>%
    mutate(chrnum = as.integer(sub("^chr0*(\\d+).*", "\\1", Chr))) %>%
    filter(!is.na(chrnum)) %>%
    mutate(ChrType = case_when(
      chrnum == 2  ~ "X",
      chrnum == 11 ~ "chr11",
      chrnum == 13 ~ "chr13",
      chrnum == 17 ~ "chr17",
      TRUE         ~ "Autosomes"
    )) %>%
    select(-chrnum)
}

# Acanthoxyla B haps - X, autosomes

annotate_B <- function(tpm) {
  tpm %>%
    mutate(chrnum = as.integer(sub("^chr0*(\\d+).*", "\\1", Chr))) %>%
    filter(!is.na(chrnum)) %>%
    mutate(ChrType = if_else(chrnum == 2, "X", "Autosome")) %>%
    select(-chrnum)
}

axg_B_log2tpm_annotated <- annotate_B(axg_B_log2)
axi_B1_log2tpm_annotated <- annotate_B(axi_B1_log2)
axp_B_log2tpm_annotated <- annotate_B(axp_B_log2)


# Acanthoxyla A haps - neoX, autosomes

annotate_A <- function(tpm) {
  tpm %>%
    mutate(chrnum = as.integer(sub("^chr0*(\\d+).*", "\\1", Chr))) %>%
    filter(!is.na(chrnum)) %>%
    mutate(ChrType = if_else(chrnum == 2, "neo-X", "Autosome")) %>%
    select(-chrnum)
}

axg_A1_log2tpm_annotated <- annotate_A(axg_A1_log2)
axi_A_log2tpm_annotated <- annotate_A(axi_A_log2)
axp_A1_log2tpm_annotated <- annotate_A(axp_A1_log2)
axx_A1_log2tpm_annotated <- annotate_A(axx_A1_log2)
axx_A3_log2tpm_annotated <- annotate_A(axx_A3_log2)


# Save annotated TPM dfs
#write_tsv(axg_A1_log2tpm_annotated, file.path("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned", "axg_A1_log2tpm_annotated.tsv"))
#write_tsv(axg_B_log2tpm_annotated, file.path("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned", "axg_B_log2tpm_annotated.tsv"))
#write_tsv(axp_A1_log2tpm_annotated, file.path("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned", "axp_A1_log2tpm_annotated.tsv"))
#write_tsv(axp_B_log2tpm_annotated, file.path("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned", "axp_B_log2tpm_annotated.tsv"))
#write_tsv(axi_A_log2tpm_annotated, file.path("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned", "axi_A_log2tpm_annotated.tsv"))
#write_tsv(axi_B1_log2tpm_annotated, file.path("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned", "axi_B1_log2tpm_annotated.tsv"))
#write_tsv(axx_A1_log2tpm_annotated, file.path("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned", "axx_A1_log2tpm_annotated.tsv"))
#write_tsv(axx_A3_log2tpm_annotated, file.path("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned", "axx_A3_log2tpm_annotated.tsv"))
#write_tsv(cli_CK_log2tpm_annotated, file.path("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned", "cli_CK_log2tpm_annotated.tsv"))
#write_tsv(cli_TP_log2tpm_annotated, file.path("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned", "cli_TP_log2tpm_annotated.tsv"))



# Plot log2TPM between subgenomes split by ChrType -------------------------------------------

# Create grouping variable (lineage_hap_ChrType)
all_ortho_TPM_long_leg <- all_ortho_TPM_long_leg %>% 
  mutate(group_chr = paste(subgenome, ChrType, sep = "_"))

all_ortho_TPM_long_ovary <- all_ortho_TPM_long_ovary %>% 
  mutate(group_chr = paste(subgenome, ChrType, sep = "_"))


# Plotting functions
plot_leg <- function(lin, title = NULL){
  ggbetweenstats(
    data = all_ortho_TPM_long_leg %>% filter(lineage == lin),
    x = group_chr,
    y = log2TPM,
    xlab = "",
    ylab = "log2(TPM + 0.5)",
    type = "np",
    plot.type = "box",
    pairwise.display = "significant",
    p.adjust.method = "BH",
    title = title,
    package = "ggsci",
    palette = "nrc_npg",
    results.subtitle = FALSE
  ) +
    scale_y_continuous(breaks = seq(
      floor(min(all_ortho_TPM_long_leg$log2TPM, na.rm = TRUE)),
      ceiling(max(all_ortho_TPM_long_leg$log2TPM, na.rm = TRUE)),
      by = 2)) +
    theme(plot.title = element_text(size = 14, face = "bold", hjust = 0.5))
}

plot_ovary <- function(lin, title = NULL) {
  ggbetweenstats(
    data = all_ortho_TPM_long_ovary %>% filter(lineage == lin),
    x = group_chr,
    y = log2TPM,
    xlab = "",
    ylab = "log2(TPM + 0.5)",
    type = "np",
    plot.type = "box",
    pairwise.display = "significant",
    p.adjust.method = "BH",
    title = title,
    package = "ggsci",
    palette = "nrc_npg",
    results.subtitle = FALSE
  ) +
    scale_y_continuous(breaks = seq(
      floor(min(all_ortho_TPM_long_ovary$log2TPM, na.rm = TRUE)),
      ceiling(max(all_ortho_TPM_long_ovary$log2TPM, na.rm = TRUE)),
      by = 2)) +
    theme(plot.title = element_text(size = 14, face = "bold", hjust = 0.5))
}

p1 <- plot_leg("AXG", title = "AXG Legs")
p2 <- plot_ovary("AXG", title = "AXG Ovaries")

p3 <- plot_leg("AXP", title = "AXP Legs")
p4 <- plot_ovary("AXP", title = "AXP Ovaries")

p5 <- plot_leg("AXI", title = "AXI Legs")
p6 <- plot_ovary("AXI", title = "AXI Ovaries")

p7 <- plot_leg("AXX", title = "AXX Legs")
p8 <- plot_ovary("AXX", title = "AXX Ovaries")

# Save
ggsave("./acanthoxyla_expr/axg_legs_log2TPM.pdf", plot = p1, width = 10, height = 6)
ggsave("./acanthoxyla_expr/axg_ov_log2TPM.pdf", plot = p2, width = 10, height = 6)
ggsave("./acanthoxyla_expr/axp_legs_log2TPM.pdf", plot = p3, width = 10, height = 6)
ggsave("./acanthoxyla_expr/axp_ov_log2TPM.pdf", plot = p4, width = 10, height = 6)
ggsave("./acanthoxyla_expr/axi_legs_log2TPM.pdf", plot = p5, width = 10, height = 6)
ggsave("./acanthoxyla_expr/axi_ov_log2TPM.pdf", plot = p6, width = 10, height = 6)
ggsave("./acanthoxyla_expr/axx_legs_log2TPM.pdf", plot = p7, width = 10, height = 6)
ggsave("./acanthoxyla_expr/axx_ov_log2TPM.pdf", plot = p8, width = 10, height = 6)













