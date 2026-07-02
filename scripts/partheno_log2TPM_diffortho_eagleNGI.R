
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


# Load raw counts of Acanthoxyla -----------------------------------------

# Function to read and clean the count df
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
  write_tsv(df, file.path("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned/cleaned_counts", out_file))
  
  return(df)
}

# run on all raw count files
axg_A1_counts <- clean_one_file("/nesi/nobackup/ga02470/rnaseq_map/counts/2.eagle.acanthoxyla/axg_A1_eagle_gene_counts.txt")
axg_B_counts  <- clean_one_file("/nesi/nobackup/ga02470/rnaseq_map/counts/2.eagle.acanthoxyla/axg_B_eagle_gene_counts.txt")
axi_A_WB_counts  <- clean_one_file("/nesi/nobackup/ga02470/rnaseq_map/axi_round2/3.counts.AvB1/axi_A_eagle_gene_counts.txt")
axi_B1_WB_counts <- clean_one_file("/nesi/nobackup/ga02470/rnaseq_map/axi_round2/3.counts.AvB1/axi_B1_eagle_gene_counts.txt")
axi_A_PG_counts  <- clean_one_file("/nesi/nobackup/ga02470/rnaseq_map/axi/axi_PG_3_counts/axi_A_eagle_gene_counts.txt")
axi_B1_PG_counts <- clean_one_file("/nesi/nobackup/ga02470/rnaseq_map/axi/axi_PG_3_counts/axi_B1_eagle_gene_counts.txt")
axp_A1_counts <- clean_one_file("/nesi/nobackup/ga02470/rnaseq_map/counts/2.eagle.acanthoxyla/axp_A1_eagle_gene_counts.txt")
axp_B_counts  <- clean_one_file("/nesi/nobackup/ga02470/rnaseq_map/counts/2.eagle.acanthoxyla/axp_B_eagle_gene_counts.txt")
axx_A1_counts <- clean_one_file("/nesi/nobackup/ga02470/rnaseq_map/counts/2.eagle.acanthoxyla/axx_A1_eagle_gene_counts.txt")
axx_A3_counts <- clean_one_file("/nesi/nobackup/ga02470/rnaseq_map/counts/2.eagle.acanthoxyla/axx_A3_eagle_gene_counts.txt")

# SAVED CLEAN DF
# To load again, run:
#axg_A1_counts <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned/cleaned_counts/axg_A1_eagle_gene_counts_cleaned.tsv", delim = "\t") %>% as.data.frame()
#axg_B_counts  <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned/cleaned_counts/axg_B_eagle_gene_counts_cleaned.tsv", delim = "\t") %>% as.data.frame()
#axi_A_WB_counts  <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned/cleaned_counts/axi_A_WB_eagle_gene_counts_cleaned.tsv", delim = "\t") %>% as.data.frame()
#axi_B1_WB_counts <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned/cleaned_counts/axi_B1_WB_eagle_gene_counts_cleaned.tsv", delim = "\t") %>% as.data.frame()
#axi_A_PG_counts  <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned/cleaned_counts/axi_A_PG_eagle_gene_counts_cleaned.tsv", delim = "\t") %>% as.data.frame()
#axi_B1_PG_counts <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned/cleaned_counts/axi_B1_PG_eagle_gene_counts_cleaned.tsv", delim = "\t") %>% as.data.frame()
#axp_A1_counts <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned/cleaned_counts/axp_A1_eagle_gene_counts_cleaned.tsv", delim = "\t") %>% as.data.frame()
#axp_B_counts  <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned/cleaned_counts/axp_B_eagle_gene_counts_cleaned.tsv", delim = "\t") %>% as.data.frame()
#axx_A1_counts <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned/cleaned_counts/axx_A1_eagle_gene_counts_cleaned.tsv", delim = "\t") %>% as.data.frame()
#axx_A3_counts <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned/cleaned_counts/axx_A3_eagle_gene_counts_cleaned.tsv", delim = "\t") %>% as.data.frame()


# QC library size ---------------------------------------------------------

# Function to extract library size
get_libsizes <- function(df, file_name) {
  df %>%
    select(Geneid, where(is.numeric)) %>%
    pivot_longer(-Geneid, names_to = "sample", values_to = "count") %>%
    group_by(sample) %>%
    summarise(lib_size = sum(count, na.rm = TRUE)) %>%
    mutate(file = file_name)
}

 
# Run on all counts df
qc_df <- bind_rows(
  get_libsizes(axg_A1_counts,    "axg_A1"),
  get_libsizes(axg_B_counts,     "axg_B"),
  get_libsizes(axi_A_WB_counts,  "axi_A_WB"),
  get_libsizes(axi_B1_WB_counts, "axi_B1_WB"),
  get_libsizes(axi_A_PG_counts,  "axi_A_PG"),
  get_libsizes(axi_B1_PG_counts, "axi_B1_PG"),
  get_libsizes(axp_A1_counts,    "axp_A1"),
  get_libsizes(axp_B_counts,     "axp_B"),
  get_libsizes(axx_A1_counts,    "axx_A1"),
  get_libsizes(axx_A3_counts,    "axx_A3"))

# Extract meta data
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

# Dotplot of raw counts per sample

p1 <- ggplot(qc_df, aes(x = file, y = lib_size,
                       colour = pop_tissue)) +
  geom_point(position = position_jitter(width = 0.25, height = 0),
             size = 2.5, alpha = 0.7) +
  scale_y_log10(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
  theme_bw() +
  labs(x = "Lineage_subgenome", y = "N reads mapped to genes (log10+1)") ## in log10 scale


p2 <- ggplot(qc_df, aes(x = file, y = lib_size,
                        colour = pop_tissue)) +
  geom_point(position = position_jitter(width = 0.25, height = 0),
             size = 2.5, alpha = 0.7) +
  #scale_y_log10(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
  theme_bw() +
  labs(x = "Lineage_subgenome", y = "N reads mapped to genes") ## only raw counts


p1
p2

#ggsave("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/qc_plots/acanthoxyla_QC_raw_log10counts.pdf", plot = p1, width = 10, height = 6)
#ggsave("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/qc_plots/acanthoxyla_QC_raw_counts.pdf", plot = p2, width = 10, height = 6)



# QC with PCA plot --------------------------------------------------------


# AXG A1

axg_A1_mat <- as.matrix(axg_A1_counts[, 7:ncol(axg_A1_counts)])
rownames(axg_A1_mat) <- axg_A1_counts$Geneid

axg_A1_coldata <- data.frame(
  row.names  = colnames(axg_A1_mat),
  population = str_split_fixed(colnames(axg_A1_mat), "-", 4)[, 2],
  tissue     = str_split_fixed(colnames(axg_A1_mat), "-", 4)[, 3],
  replicate  = str_split_fixed(colnames(axg_A1_mat), "-", 4)[, 4]
)
axg_A1_coldata$pop_tissue <- factor(paste(axg_A1_coldata$population, axg_A1_coldata$tissue, sep = "_"))

axg_A1_keep <- rowSums(axg_A1_mat >= 0) >= 2 #keeping genes expressed in atleast 2 reps
axg_A1_dds  <- DESeqDataSetFromMatrix(countData = axg_A1_mat[axg_A1_keep, ],
                                      colData   = axg_A1_coldata,
                                      design    = ~ pop_tissue)
axg_A1_vsd  <- vst(axg_A1_dds, blind = TRUE)

p <- plotPCA(axg_A1_vsd, intgroup = c("population", "tissue")) +
  geom_text_repel(aes(label = name), size = 2.5, max.overlaps = 20) +
  theme_bw() +
  ggtitle("AXG mapped to A1")

#ggsave("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/qc_plots/PCA_axg_A1.pdf", p, width = 7, height = 5)

# AXG B 

axg_B_mat <- as.matrix(axg_B_counts[, 7:ncol(axg_B_counts)])
rownames(axg_B_mat) <- axg_B_counts$Geneid

axg_B_coldata <- data.frame(
  row.names  = colnames(axg_B_mat),
  population = str_split_fixed(colnames(axg_B_mat), "-", 4)[, 2],
  tissue     = str_split_fixed(colnames(axg_B_mat), "-", 4)[, 3],
  replicate  = str_split_fixed(colnames(axg_B_mat), "-", 4)[, 4]
)
axg_B_coldata$pop_tissue <- factor(paste(axg_B_coldata$population, axg_B_coldata$tissue, sep = "_"))

axg_B_keep <- rowSums(axg_B_mat >= 0) >= 2
axg_B_dds  <- DESeqDataSetFromMatrix(countData = axg_B_mat[axg_B_keep, ],
                                     colData   = axg_B_coldata,
                                     design    = ~ pop_tissue)
axg_B_vsd  <- vst(axg_B_dds, blind = TRUE)

p <- plotPCA(axg_B_vsd, intgroup = c("population", "tissue")) +
  geom_text_repel(aes(label = name), size = 2.5, max.overlaps = 20) +
  theme_bw() +
  ggtitle("AXG mapped to B")

#ggsave("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/qc_plots/PCA_axg_B.pdf", p, width = 7, height = 5)


# AXI A - WB population
axi_A_WB_mat <- as.matrix(axi_A_WB_counts[, 7:ncol(axi_A_WB_counts)])
rownames(axi_A_WB_mat) <- axi_A_WB_counts$Geneid
axi_A_WB_coldata <- data.frame(
  row.names  = colnames(axi_A_WB_mat),
  population = str_split_fixed(colnames(axi_A_WB_mat), "-", 4)[, 2],
  tissue     = str_split_fixed(colnames(axi_A_WB_mat), "-", 4)[, 3],
  replicate  = str_split_fixed(colnames(axi_A_WB_mat), "-", 4)[, 4]
)
axi_A_WB_coldata$pop_tissue <- factor(paste(axi_A_WB_coldata$population, axi_A_WB_coldata$tissue, sep = "_"))
axi_A_WB_keep <- rowSums(axi_A_WB_mat >= 0) >= 2
axi_A_WB_dds  <- DESeqDataSetFromMatrix(countData = axi_A_WB_mat[axi_A_WB_keep, ],
                                        colData   = axi_A_WB_coldata,
                                        design    = ~ pop_tissue)
axi_A_WB_vsd  <- vst(axi_A_WB_dds, blind = TRUE)
p <- plotPCA(axi_A_WB_vsd, intgroup = c("population", "tissue")) +
  geom_text_repel(aes(label = name), size = 2.5, max.overlaps = 20) +
  theme_bw() +
  ggtitle("AXI mapped to A - WB population")

#ggsave("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/qc_plots/PCA_axi_A_WB.pdf", p, width = 7, height = 5)


# AXI B1 - WB population
axi_B1_WB_mat <- as.matrix(axi_B1_WB_counts[, 7:ncol(axi_B1_WB_counts)])
rownames(axi_B1_WB_mat) <- axi_B1_WB_counts$Geneid
axi_B1_WB_coldata <- data.frame(
  row.names  = colnames(axi_B1_WB_mat),
  population = str_split_fixed(colnames(axi_B1_WB_mat), "-", 4)[, 2],
  tissue     = str_split_fixed(colnames(axi_B1_WB_mat), "-", 4)[, 3],
  replicate  = str_split_fixed(colnames(axi_B1_WB_mat), "-", 4)[, 4]
)
axi_B1_WB_coldata$pop_tissue <- factor(paste(axi_B1_WB_coldata$population, axi_B1_WB_coldata$tissue, sep = "_"))
axi_B1_WB_keep <- rowSums(axi_B1_WB_mat >= 0) >= 2
axi_B1_WB_dds  <- DESeqDataSetFromMatrix(countData = axi_B1_WB_mat[axi_B1_WB_keep, ],
                                         colData   = axi_B1_WB_coldata,
                                         design    = ~ pop_tissue)
axi_B1_WB_vsd  <- vst(axi_B1_WB_dds, blind = TRUE)
p <- plotPCA(axi_B1_WB_vsd, intgroup = c("population", "tissue")) +
  geom_text_repel(aes(label = name), size = 2.5, max.overlaps = 20) +
  theme_bw() +
  ggtitle("AXI mapped to B1 - WB population")

#ggsave("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/qc_plots/PCA_axi_B1_WB.pdf", p, width = 7, height = 5)


# AXI A - PG population
axi_A_PG_mat <- as.matrix(axi_A_PG_counts[, 7:ncol(axi_A_PG_counts)])
rownames(axi_A_PG_mat) <- axi_A_PG_counts$Geneid
axi_A_PG_coldata <- data.frame(
  row.names  = colnames(axi_A_PG_mat),
  population = str_split_fixed(colnames(axi_A_PG_mat), "-", 4)[, 2],
  tissue     = str_split_fixed(colnames(axi_A_PG_mat), "-", 4)[, 3],
  replicate  = str_split_fixed(colnames(axi_A_PG_mat), "-", 4)[, 4]
)
axi_A_PG_coldata$pop_tissue <- factor(paste(axi_A_PG_coldata$population, axi_A_PG_coldata$tissue, sep = "_"))
axi_A_PG_keep <- rowSums(axi_A_PG_mat >= 0) >= 2
axi_A_PG_dds  <- DESeqDataSetFromMatrix(countData = axi_A_PG_mat[axi_A_PG_keep, ],
                                        colData   = axi_A_PG_coldata,
                                        design    = ~ pop_tissue)
axi_A_PG_vsd  <- vst(axi_A_PG_dds, blind = TRUE)
p <- plotPCA(axi_A_PG_vsd, intgroup = c("population", "tissue")) +
  geom_text_repel(aes(label = name), size = 2.5, max.overlaps = 20) +
  theme_bw() +
  ggtitle("AXI mapped to A - PG population")

#ggsave("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/qc_plots/PCA_axi_A_PG.pdf", p, width = 7, height = 5)


# AXI B1 - PG population
axi_B1_PG_mat <- as.matrix(axi_B1_PG_counts[, 7:ncol(axi_B1_PG_counts)])
rownames(axi_B1_PG_mat) <- axi_B1_PG_counts$Geneid
axi_B1_PG_coldata <- data.frame(
  row.names  = colnames(axi_B1_PG_mat),
  population = str_split_fixed(colnames(axi_B1_PG_mat), "-", 4)[, 2],
  tissue     = str_split_fixed(colnames(axi_B1_PG_mat), "-", 4)[, 3],
  replicate  = str_split_fixed(colnames(axi_B1_PG_mat), "-", 4)[, 4]
)
axi_B1_PG_coldata$pop_tissue <- factor(paste(axi_B1_PG_coldata$population, axi_B1_PG_coldata$tissue, sep = "_"))
axi_B1_PG_keep <- rowSums(axi_B1_PG_mat >= 0) >= 2
axi_B1_PG_dds  <- DESeqDataSetFromMatrix(countData = axi_B1_PG_mat[axi_B1_PG_keep, ],
                                         colData   = axi_B1_PG_coldata,
                                         design    = ~ pop_tissue)
axi_B1_PG_vsd  <- vst(axi_B1_PG_dds, blind = TRUE)
p <- plotPCA(axi_B1_PG_vsd, intgroup = c("population", "tissue")) +
  geom_text_repel(aes(label = name), size = 2.5, max.overlaps = 20) +
  theme_bw() +
  ggtitle("AXI mapped to B1 - PG population")

#ggsave("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/qc_plots/PCA_axi_B1_PG.pdf", p, width = 7, height = 5)

# AXP A1

axp_A1_mat <- as.matrix(axp_A1_counts[, 7:ncol(axp_A1_counts)])
rownames(axp_A1_mat) <- axp_A1_counts$Geneid

axp_A1_coldata <- data.frame(
  row.names  = colnames(axp_A1_mat),
  population = str_split_fixed(colnames(axp_A1_mat), "-", 4)[, 2],
  tissue     = str_split_fixed(colnames(axp_A1_mat), "-", 4)[, 3],
  replicate  = str_split_fixed(colnames(axp_A1_mat), "-", 4)[, 4]
)
axp_A1_coldata$pop_tissue <- factor(paste(axp_A1_coldata$population, axp_A1_coldata$tissue, sep = "_"))

axp_A1_keep <- rowSums(axp_A1_mat >= 0) >= 2
axp_A1_dds  <- DESeqDataSetFromMatrix(countData = axp_A1_mat[axp_A1_keep, ],
                                      colData   = axp_A1_coldata,
                                      design    = ~ pop_tissue)
axp_A1_vsd  <- vst(axp_A1_dds, blind = TRUE)

p <- plotPCA(axp_A1_vsd, intgroup = c("population", "tissue")) +
  geom_text_repel(aes(label = name), size = 2.5, max.overlaps = 20) +
  theme_bw() +
  ggtitle("AXP mapped to A1")

#ggsave("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/qc_plots/PCA_axp_A1.pdf", p, width = 7, height = 5)

# AXP B

axp_B_mat <- as.matrix(axp_B_counts[, 7:ncol(axp_B_counts)])
rownames(axp_B_mat) <- axp_B_counts$Geneid

axp_B_coldata <- data.frame(
  row.names  = colnames(axp_B_mat),
  population = str_split_fixed(colnames(axp_B_mat), "-", 4)[, 2],
  tissue     = str_split_fixed(colnames(axp_B_mat), "-", 4)[, 3],
  replicate  = str_split_fixed(colnames(axp_B_mat), "-", 4)[, 4]
)
axp_B_coldata$pop_tissue <- factor(paste(axp_B_coldata$population, axp_B_coldata$tissue, sep = "_"))

axp_B_keep <- rowSums(axp_B_mat >= 0) >= 2
axp_B_dds  <- DESeqDataSetFromMatrix(countData = axp_B_mat[axp_B_keep, ],
                                     colData   = axp_B_coldata,
                                     design    = ~ pop_tissue)
axp_B_vsd  <- vst(axp_B_dds, blind = TRUE)

p <- plotPCA(axp_B_vsd, intgroup = c("population", "tissue")) +
  geom_text_repel(aes(label = name), size = 2.5, max.overlaps = 20) +
  theme_bw() +
  ggtitle("AXP mapped to B")

#ggsave("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/qc_plots/PCA_axp_B.pdf", p, width = 7, height = 5)

# AXX A1 

axx_A1_mat <- as.matrix(axx_A1_counts[, 7:ncol(axx_A1_counts)])
rownames(axx_A1_mat) <- axx_A1_counts$Geneid

axx_A1_coldata <- data.frame(
  row.names  = colnames(axx_A1_mat),
  population = str_split_fixed(colnames(axx_A1_mat), "-", 4)[, 2],
  tissue     = str_split_fixed(colnames(axx_A1_mat), "-", 4)[, 3],
  replicate  = str_split_fixed(colnames(axx_A1_mat), "-", 4)[, 4]
)
axx_A1_coldata$pop_tissue <- factor(paste(axx_A1_coldata$population, axx_A1_coldata$tissue, sep = "_"))

axx_A1_keep <- rowSums(axx_A1_mat >= 0) >= 2
axx_A1_dds  <- DESeqDataSetFromMatrix(countData = axx_A1_mat[axx_A1_keep, ],
                                      colData   = axx_A1_coldata,
                                      design    = ~ pop_tissue)
axx_A1_vsd  <- vst(axx_A1_dds, blind = TRUE)

p <- plotPCA(axx_A1_vsd, intgroup = c("population", "tissue")) +
  geom_text_repel(aes(label = name), size = 2.5, max.overlaps = 20) +
  theme_bw() +
  ggtitle("AXX mapped to A1")

#ggsave("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/qc_plots/PCA_axx_A1.pdf", p, width = 10, height = 9)

# AXX A3 

axx_A3_mat <- as.matrix(axx_A3_counts[, 7:ncol(axx_A3_counts)])
rownames(axx_A3_mat) <- axx_A3_counts$Geneid

axx_A3_coldata <- data.frame(
  row.names  = colnames(axx_A3_mat),
  population = str_split_fixed(colnames(axx_A3_mat), "-", 4)[, 2],
  tissue     = str_split_fixed(colnames(axx_A3_mat), "-", 4)[, 3],
  replicate  = str_split_fixed(colnames(axx_A3_mat), "-", 4)[, 4]
)
axx_A3_coldata$pop_tissue <- factor(paste(axx_A3_coldata$population, axx_A3_coldata$tissue, sep = "_"))

axx_A3_keep <- rowSums(axx_A3_mat >= 0) >= 2
axx_A3_dds  <- DESeqDataSetFromMatrix(countData = axx_A3_mat[axx_A3_keep, ],
                                      colData   = axx_A3_coldata,
                                      design    = ~ pop_tissue)
axx_A3_vsd  <- vst(axx_A3_dds, blind = TRUE)

plotPCA(axx_A3_vsd, intgroup = c("population", "tissue")) +
  geom_text_repel(aes(label = name), size = 2.5, max.overlaps = 20) +
  theme_bw() +
  ggtitle("AXX mapped to A3")

#ggsave("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/qc_plots/PCA_axx_A3.pdf", p, width = 10, height = 9)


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

# Read single copy orthologs 
axg_ogs_A1vB <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/orthofinder/results/Results_May02/Orthogroups/SCO_axg_A1vA2vB.tsv",
                           delim = "\t") %>% as.data.frame()
axi_ogs_AvB1 <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/orthofinder/results/Results_May02/Orthogroups/SCO_axi_AvB1vB2.tsv",
                           delim = "\t") %>% as.data.frame()
axp_ogs_A1vB <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/orthofinder/results/Results_May02/Orthogroups/SCO_axp_A1vA2vB.tsv",
                           delim = "\t") %>% as.data.frame()
axx_ogs_A1vA3 <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/orthofinder/results/Results_May02/Orthogroups/SCO_axx_A1vA2vA3.tsv",
                            delim = "\t") %>% as.data.frame()

# cleaning the ortholog df by removing transcript IDs (.t1) from gene IDs 
# also including only the cols of interest
axg_ogs_A1vB <- axg_ogs_A1vB %>%
  mutate(across(-Orthogroup, ~str_remove(.x, "\\.t\\d+$"))) 

head(axg_ogs_A1vB)

axi_ogs_AvB1 <- axi_ogs_AvB1 %>%
  mutate(across(-Orthogroup, ~str_remove(.x, "\\.t\\d+$")))

head(axi_ogs_AvB1)

axp_ogs_A1vB <- axp_ogs_A1vB %>%
  mutate(across(-Orthogroup, ~str_remove(.x, "\\.t\\d+$"))) 

head(axp_ogs_A1vB)

axx_ogs_A1vA3 <- axx_ogs_A1vA3 %>%
  mutate(across(-Orthogroup, ~str_remove(.x, "\\.t\\d+$"))) 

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

## AXP - MK
axp_A1_MK_ortho <- subset_ortho(axp_A1_MK_log2, axp_ogs_A1vB, "axp_A1")
axp_B_MK_ortho  <- subset_ortho(axp_B_MK_log2,  axp_ogs_A1vB, "axp_B")
shared_axp_MK   <- intersect(axp_A1_MK_ortho$Orthogroup, axp_B_MK_ortho$Orthogroup)
axp_A1_MK_ortho <- axp_A1_MK_ortho %>% filter(Orthogroup %in% shared_axp_MK)
axp_B_MK_ortho  <- axp_B_MK_ortho  %>% filter(Orthogroup %in% shared_axp_MK)

## AXP - WB
axp_A1_WB_ortho <- subset_ortho(axp_A1_WB_log2, axp_ogs_A1vB, "axp_A1")
axp_B_WB_ortho  <- subset_ortho(axp_B_WB_log2,  axp_ogs_A1vB, "axp_B")
shared_axp_WB   <- intersect(axp_A1_WB_ortho$Orthogroup, axp_B_WB_ortho$Orthogroup)
axp_A1_WB_ortho <- axp_A1_WB_ortho %>% filter(Orthogroup %in% shared_axp_WB)
axp_B_WB_ortho  <- axp_B_WB_ortho  %>% filter(Orthogroup %in% shared_axp_WB)

## AXI - WB
axi_WB_A_ortho  <- subset_ortho(axi_WB_A_log2,  axi_ogs_AvB1, "axi_A")
axi_WB_B1_ortho <- subset_ortho(axi_WB_B1_log2, axi_ogs_AvB1, "axi_B1")
shared_axi_WB   <- intersect(axi_WB_A_ortho$Orthogroup, axi_WB_B1_ortho$Orthogroup)
axi_WB_A_ortho  <- axi_WB_A_ortho  %>% filter(Orthogroup %in% shared_axi_WB)
axi_WB_B1_ortho <- axi_WB_B1_ortho %>% filter(Orthogroup %in% shared_axi_WB)

## AXI - PG
axi_PG_A_ortho  <- subset_ortho(axi_PG_A_log2,  axi_ogs_AvB1, "axi_A")
axi_PG_B1_ortho <- subset_ortho(axi_PG_B1_log2, axi_ogs_AvB1, "axi_B1")
shared_axi_PG   <- intersect(axi_PG_A_ortho$Orthogroup, axi_PG_B1_ortho$Orthogroup)
axi_PG_A_ortho  <- axi_PG_A_ortho  %>% filter(Orthogroup %in% shared_axi_PG)
axi_PG_B1_ortho <- axi_PG_B1_ortho %>% filter(Orthogroup %in% shared_axi_PG)

## AXX - TA
axx_A1_TA_ortho <- subset_ortho(axx_A1_TA_log2, axx_ogs_A1vA3, "axx_A1")
axx_A3_TA_ortho <- subset_ortho(axx_A3_TA_log2, axx_ogs_A1vA3, "axx_A3")
shared_axx_TA   <- intersect(axx_A1_TA_ortho$Orthogroup, axx_A3_TA_ortho$Orthogroup)
axx_A1_TA_ortho <- axx_A1_TA_ortho %>% filter(Orthogroup %in% shared_axx_TA)
axx_A3_TA_ortho <- axx_A3_TA_ortho %>% filter(Orthogroup %in% shared_axx_TA)

## AXX - AB
axx_A1_AB_ortho <- subset_ortho(axx_A1_AB_log2, axx_ogs_A1vA3, "axx_A1")
axx_A3_AB_ortho <- subset_ortho(axx_A3_AB_log2, axx_ogs_A1vA3, "axx_A3")
shared_axx_AB   <- intersect(axx_A1_AB_ortho$Orthogroup, axx_A3_AB_ortho$Orthogroup)
axx_A1_AB_ortho <- axx_A1_AB_ortho %>% filter(Orthogroup %in% shared_axx_AB)
axx_A3_AB_ortho <- axx_A3_AB_ortho %>% filter(Orthogroup %in% shared_axx_AB)

## AXX - WB
axx_A1_WB_ortho <- subset_ortho(axx_A1_WB_log2, axx_ogs_A1vA3, "axx_A1")
axx_A3_WB_ortho <- subset_ortho(axx_A3_WB_log2, axx_ogs_A1vA3, "axx_A3")
shared_axx_WB   <- intersect(axx_A1_WB_ortho$Orthogroup, axx_A3_WB_ortho$Orthogroup)
axx_A1_WB_ortho <- axx_A1_WB_ortho %>% filter(Orthogroup %in% shared_axx_WB)
axx_A3_WB_ortho <- axx_A3_WB_ortho %>% filter(Orthogroup %in% shared_axx_WB)


# Save log2 TPM ortho dfs
#write_tsv(axg_A1_ortho, file.path("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/intermediate_df", "log2TPM_axg_A1_ortho.tsv"))
#write_tsv(axg_B_ortho, file.path("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/intermediate_df", "log2TPM_axg_B_ortho.tsv"))


# Count genes retained
gene_counts <- function(raw, filt, name) {
  tibble(
    dataset  = name,
    n_log2TPM_df  = nrow(raw),
    n_ortho_log2TPM_df  = nrow(filt),
    n_removed = n_log2TPM_df - n_ortho_log2TPM_df,
    pct_kept = round(n_ortho_log2TPM_df / n_log2TPM_df * 100, 1)
  )
}

gene_count_summary <- bind_rows(
  gene_counts(axg_A1_log2,     axg_A1_ortho,     "axg_A1"),
  gene_counts(axg_B_log2,      axg_B_ortho,      "axg_B"),
  gene_counts(axp_A1_MK_log2,  axp_A1_MK_ortho,  "axp_A1_MK"),
  gene_counts(axp_A1_WB_log2,  axp_A1_WB_ortho,  "axp_A1_WB"),
  gene_counts(axp_B_MK_log2,   axp_B_MK_ortho,   "axp_B_MK"),
  gene_counts(axp_B_WB_log2,   axp_B_WB_ortho,   "axp_B_WB"),
  gene_counts(axi_WB_A_log2,   axi_WB_A_ortho,   "axi_WB_A"),
  gene_counts(axi_WB_B1_log2,  axi_WB_B1_ortho,  "axi_WB_B1"),
  gene_counts(axi_PG_A_log2,   axi_PG_A_ortho,   "axi_PG_A"),
  gene_counts(axi_PG_B1_log2,  axi_PG_B1_ortho,  "axi_PG_B1"),
  gene_counts(axx_A1_TA_log2,  axx_A1_TA_ortho,  "axx_A1_TA"),
  gene_counts(axx_A1_AB_log2,  axx_A1_AB_ortho,  "axx_A1_AB"),
  gene_counts(axx_A1_WB_log2,  axx_A1_WB_ortho,  "axx_A1_WB"),
  gene_counts(axx_A3_TA_log2,  axx_A3_TA_ortho,  "axx_A3_TA"),
  gene_counts(axx_A3_AB_log2,  axx_A3_AB_ortho,  "axx_A3_AB"),
  gene_counts(axx_A3_WB_log2,  axx_A3_WB_ortho,  "axx_A3_WB")
)

print(gene_count_summary)


# Plot log2TPM using diff orthologs per lineage - boxplot ---------------------------------------------

# Combine all into one long df
all_ortho_TPM <- bind_rows(
  axg_A1_ortho    %>% mutate(lineage = "AXG",    subgenome = "A1"),
  axg_B_ortho     %>% mutate(lineage = "AXG",    subgenome = "B"),
  axp_A1_MK_ortho %>% mutate(lineage = "AXP_MK", subgenome = "A1"),
  axp_B_MK_ortho  %>% mutate(lineage = "AXP_MK", subgenome = "B"),
  axp_A1_WB_ortho %>% mutate(lineage = "AXP_WB", subgenome = "A1"),
  axp_B_WB_ortho  %>% mutate(lineage = "AXP_WB", subgenome = "B"),
  axi_WB_A_ortho  %>% mutate(lineage = "AXI_WB", subgenome = "A"),
  axi_WB_B1_ortho %>% mutate(lineage = "AXI_WB", subgenome = "B1"),
  axi_PG_A_ortho  %>% mutate(lineage = "AXI_PG", subgenome = "A"),
  axi_PG_B1_ortho %>% mutate(lineage = "AXI_PG", subgenome = "B1"),
  axx_A1_TA_ortho %>% mutate(lineage = "AXX_TA", subgenome = "A1"),
  axx_A3_TA_ortho %>% mutate(lineage = "AXX_TA", subgenome = "A3"),
  axx_A1_AB_ortho %>% mutate(lineage = "AXX_AB", subgenome = "A1"),
  axx_A3_AB_ortho %>% mutate(lineage = "AXX_AB", subgenome = "A3"),
  axx_A1_WB_ortho %>% mutate(lineage = "AXX_WB", subgenome = "A1"),
  axx_A3_WB_ortho %>% mutate(lineage = "AXX_WB", subgenome = "A3")
)

# Convert to long df
all_ortho_TPM_long <- all_ortho_TPM %>%
  pivot_longer(cols = c(log2_L, log2_O),
               names_to = "tissue", values_to = "log2TPM") %>%
  mutate(
    tissue  = recode(tissue, log2_L = "Leg", log2_O = "Ovary"),
    group   = paste(lineage, subgenome, sep = "_"),
    group   = factor(group, levels = c(
      "AXG_A1",    "AXG_B",
      "AXP_MK_A1", "AXP_MK_B",
      "AXP_WB_A1", "AXP_WB_B",
      "AXI_WB_A",  "AXI_WB_B1",
      "AXI_PG_A",  "AXI_PG_B1",
      "AXX_TA_A1", "AXX_TA_A3",
      "AXX_AB_A1", "AXX_AB_A3",
      "AXX_WB_A1", "AXX_WB_A3"
    )),
    lineage = factor(lineage, levels = c("AXG", "AXP_MK", "AXP_WB", "AXI_WB", "AXI_PG", "AXX_TA", "AXX_AB", "AXX_WB"))
  )

head(all_ortho_TPM_long)
unique(all_ortho_TPM_long$group)

# Split by tissue
all_ortho_TPM_long_leg <- all_ortho_TPM_long %>% filter(tissue == "Leg")
all_ortho_TPM_long_ovary <- all_ortho_TPM_long %>% filter(tissue == "Ovary")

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

leg_labels   <- setNames(n_label_leg$x_label,   n_label_leg$group)
ovary_labels <- setNames(n_label_ovary$x_label, n_label_ovary$group)

leg_labels
ovary_labels


# Wilcoxon test with BH correction
pvals_leg <- all_ortho_TPM_long_leg %>% 
  group_by(lineage) %>% 
  summarise(p = wilcox.test(log2TPM ~ subgenome, exact = FALSE)$p.value,
            .groups = "drop") %>%
  mutate(p_adj = p.adjust(p, method = "BH"),
         label = paste0("Padj = ", formatC(p_adj, format = "e", digits = 1)))

effsize_leg <- all_ortho_TPM_long_leg %>%
  group_by(lineage) %>%
  wilcox_effsize(log2TPM ~ subgenome) %>%
  select(lineage, effsize, magnitude)

pvals_ovary <- all_ortho_TPM_long_ovary %>% 
  group_by(lineage) %>% 
  summarise(p = wilcox.test(log2TPM ~ subgenome, exact = FALSE)$p.value,
            .groups = "drop") %>%
  mutate(p_adj = p.adjust(p, method = "BH"),
         label = paste0("Padj = ", formatC(p_adj, format = "e", digits = 1)))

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
  labs(x = NULL, y = "log2(TPM+1)", title = "Legs") +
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
  labs(x = NULL, y = "log2(TPM+1)", title = "Ovaries") +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

plot_leg_log2TPM
plot_ovary_log2TPM

ggsave("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/2_log2TPM_plots/acanthoxyla_leg_log2TPM.pdf", plot = plot_leg_log2TPM, width = 12, height = 6)
ggsave("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/2_log2TPM_plots/acanthoxyla_ovary_log2TPM.pdf", plot = plot_ovary_log2TPM, width = 12, height = 6)



# Plot log2TPM using diff orthologs per lineage - violin plot -----------------------------------------------------

# Filter to each species group
axg_long <- all_ortho_TPM_long %>% filter(grepl("^AXG", lineage))
axp_long <- all_ortho_TPM_long %>% filter(grepl("^AXP", lineage))
axi_long <- all_ortho_TPM_long %>% filter(grepl("^AXI", lineage))
axx_long <- all_ortho_TPM_long %>% filter(grepl("^AXX", lineage))

# Colour pallette
hap_colours <- c(
  "A1" = "#4A7BB7",  "A"  = "#4A7BB7",  "A3" = "#F0A500",
  "B"  = "#D76C6C",  "B1" = "#D76C6C"
)

# For axp/axi/axx where x = group not subgenome
hap_colours_group <- c(
  "AXG_A1"    = "#4A7BB7", "AXG_B"     = "#D76C6C",
  "AXP_MK_A1" = "#4A7BB7", "AXP_MK_B"  = "#D76C6C",
  "AXP_WB_A1" = "#4A7BB7", "AXP_WB_B"  = "#D76C6C",
  "AXI_WB_A"  = "#4A7BB7", "AXI_WB_B1" = "#D76C6C",
  "AXI_PG_A"  = "#4A7BB7", "AXI_PG_B1" = "#D76C6C",
  "AXX_TA_A1" = "#4A7BB7", "AXX_TA_A3" = "#F0A500",
  "AXX_AB_A1" = "#4A7BB7", "AXX_AB_A3" = "#F0A500",
  "AXX_WB_A1" = "#4A7BB7", "AXX_WB_A3" = "#F0A500"
)


# ── AXG : A1 vs B ───────────────────────────────────────────────────────
axg_stats <- axg_long %>%
  group_by(tissue) %>%
  group_modify(~ {
    wt <- wilcox_test(.x, log2TPM ~ subgenome, exact = FALSE)
    ef <- wilcox_effsize(.x, log2TPM ~ subgenome)
    bind_cols(wt, ef %>% select(effsize, magnitude))
  }) %>%
  ungroup() %>%
  mutate(p_adj = p.adjust(p, method = "BH"),
         label = paste0("Padj=", formatC(p_adj, format = "e", digits = 2),
                        "\nr=", round(effsize, 2)))

axg_stats

comparisons_axg <- list(c("A1", "B"))

make_axg_plot <- function(tissue_val) {
  dat    <- axg_long %>% filter(tissue == tissue_val)
  stats  <- axg_stats %>% filter(tissue == tissue_val)
  
  ggbetweenstats(
    data                 = dat,
    x                    = subgenome,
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
    title                = paste("AXG -", tissue_val),
    ggtheme              = theme_classic(base_size = 12)
  ) +
    scale_color_manual(values = hap_colours) +
    scale_fill_manual(values  = hap_colours) +
    geom_signif(
      comparisons      = comparisons_axg,
      annotations      = stats$label,
      map_signif_level = FALSE,
      tip_length       = 0.02,
      textsize         = 3
    )
}

plot_axg_leg   <- make_axg_plot("Leg")
plot_axg_ovary <- make_axg_plot("Ovary")


# ── AXP : A1 vs B per population ────────────────────────────────────────
axp_stats <- axp_long %>%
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

axp_stats

comparisons_axp <- list(
  c("AXP_MK_A1", "AXP_MK_B"),
  c("AXP_WB_A1", "AXP_WB_B")
)

make_axp_plot <- function(tissue_val) {
  dat    <- axp_long %>% filter(tissue == tissue_val)
  stats  <- axp_stats %>% filter(tissue == tissue_val)
  labels <- stats$label  # order: MK, WB
  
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
    title                = paste("AXP -", tissue_val),
    ggtheme              = theme_classic(base_size = 12)
  ) +
    scale_color_manual(values = hap_colours_group) +
    scale_fill_manual(values  = hap_colours_group) +
    geom_signif(
      comparisons      = comparisons_axp,
      annotations      = labels,
      map_signif_level = FALSE,
      step_increase    = 0.08,
      tip_length       = 0.02,
      textsize         = 3
    )
}

plot_axp_leg   <- make_axp_plot("Leg")
plot_axp_ovary <- make_axp_plot("Ovary")



# ── AXI : A vs B1 per population ────────────────────────────────────────
axi_stats <- axi_long %>%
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

axi_stats

comparisons_axi <- list(
  c("AXI_WB_A", "AXI_WB_B1"),
  c("AXI_PG_A", "AXI_PG_B1")
)

make_axi_plot <- function(tissue_val) {
  dat    <- axi_long %>% filter(tissue == tissue_val)
  stats  <- axi_stats %>% filter(tissue == tissue_val)
  labels <- stats$label  # order: WB, PG
  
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
    title                = paste("AXI -", tissue_val),
    ggtheme              = theme_classic(base_size = 12)
  ) + 
    scale_color_manual(values = hap_colours_group) +
    scale_fill_manual(values  = hap_colours_group) +
    geom_signif(
      comparisons      = comparisons_axi,
      annotations      = labels,
      map_signif_level = FALSE,
      step_increase    = 0.08,
      tip_length       = 0.02,
      textsize         = 3
    )
}

plot_axi_leg   <- make_axi_plot("Leg")
plot_axi_ovary <- make_axi_plot("Ovary")



# ── AXX : A1 vs A3 per population ───────────────────────────────────────
axx_stats <- axx_long %>%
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

axx_stats

comparisons_axx <- list(
  c("AXX_TA_A1", "AXX_TA_A3"),
  c("AXX_AB_A1", "AXX_AB_A3"),
  c("AXX_WB_A1", "AXX_WB_A3")
)

make_axx_plot <- function(tissue_val) {
  dat    <- axx_long %>% filter(tissue == tissue_val)
  stats  <- axx_stats %>% filter(tissue == tissue_val)
  labels <- stats$label  # order: TA, AB, WB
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
    title                = paste("AXX -", tissue_val),
    ggtheme              = theme_classic(base_size = 12)
  ) +
    scale_color_manual(values = hap_colours_group) +
    scale_fill_manual(values  = hap_colours_group) +
    geom_signif(
      comparisons      = comparisons_axx,
      annotations      = labels,
      map_signif_level = FALSE,
      step_increase    = 0.08,
      tip_length       = 0.02,
      textsize         = 3
    )
}

plot_axx_leg   <- make_axx_plot("Leg")
plot_axx_ovary <- make_axx_plot("Ovary")


# Combine leg/ovary per lineage with patchwork

p1 <- plot_axg_leg + plot_axg_ovary
ggsave("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/2_log2TPM_plots/axg_log2TPM.pdf", p1, width = 12, height = 9)

p2 <- plot_axp_leg + plot_axp_ovary
ggsave("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/2_log2TPM_plots/axp_log2TPM.pdf", p2, width = 12, height = 9)

p3 <- plot_axi_leg + plot_axi_ovary
ggsave("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/2_log2TPM_plots/axi_log2TPM.pdf", p3, width = 12, height = 9)

p4 <- plot_axx_leg + plot_axx_ovary
ggsave("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/2_log2TPM_plots/axx_log2TPM.pdf", p4, width = 14, height = 9)


# ── AXG, AXP, AXI plot ────────────────────────────────────────

axg_axp_axi_long <- bind_rows(axg_long, axp_long, axi_long)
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

#write.table(stats_axg_axp_axi, "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/2_log2TPM_plots/stats_axg_axp_axi.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

make_axg_axp_axi_plot <- function(tissue_val) {
  dat    <- axg_axp_axi_long %>% filter(tissue == tissue_val)
  labels <- stats_axg_axp_axi %>% filter(tissue == tissue_val) %>% 
    arrange(lineage) %>% pull(label)
  
  y_max <- max(dat$log2TPM, na.rm = TRUE)
  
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
      y_position       = rep(y_max + 1.5, 5),  # all at same height
      map_signif_level = FALSE,
      tip_length       = 0.02,
      textsize         = 2.8
    ) +
    coord_cartesian(ylim = c(0, y_max + 4))  # ensure room for annotations
}


plot1 <- make_axg_axp_axi_plot("Leg")
plot2 <- make_axg_axp_axi_plot("Ovary")
ggsave("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/2_log2TPM_plots/axg_axp_axi_log2TPM_leg.pdf", plot1, width = 12, height = 7)
ggsave("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/2_log2TPM_plots/axg_axp_axi_log2TPM_ovary.pdf", plot2, width = 12, height = 7)


# DISCONTINUED: Log2TPM in X, auto, XL, XR ----------------------------------------------

# Read single copy orthologs shared with Clitarchus
SCO <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/orthofinder/results/Results_May02/Orthogroups/SCO_comparison1.tsv",
                           delim = "\t") %>% as.data.frame()

# Read BED file
cli_bed <- read.table("/nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/cli/cli_superscf_AGcombined.cds.bed",
                      header = FALSE, sep = "\t",
                      col.names = c("scaffold", "start", "end", "geneID", "score", "strand"))

# Join scaffold identity onto single copy orthologs df
cli_lookup <- cli_bed %>% 
  select(geneID, scaffold) %>% 
  distinct(geneID, .keep_all = TRUE)

SCO <- SCO %>% 
  left_join(cli_lookup, by = c("cli" = "geneID")) %>% 
  dplyr::rename(cli_scaffold = scaffold) %>% 
  filter(!is.na(cli_scaffold))


# Orthogroups where cli gene is on scaffold_2 (= X)
cli_X_ogs <- SCO$Orthogroup[SCO$cli_scaffold == "scaffold_2"]
length(cli_X_ogs) #643 single-copy orthologs shared with Clitarchus X


# Annotate XL, XR, autosomes in Acanthoxyla A haps
## axg_A1
axg_A1_ortho_annot <- axg_A1_ortho %>%
  mutate(ChrType = case_when(
    Chr == "chr02_A1" & Orthogroup %in% cli_X_ogs ~ "XL",
    Chr == "chr02_A1" & !Orthogroup %in% cli_X_ogs ~ "XR",
    TRUE ~ "Autosome"
  ))

## axp_A1
axp_A1_ortho_annot <- axp_A1_ortho %>%
  mutate(ChrType = case_when(
    Chr == "chr02_A1" & Orthogroup %in% cli_X_ogs ~ "XL",
    Chr == "chr02_A1" & !Orthogroup %in% cli_X_ogs ~ "XR",
    TRUE ~ "Autosome"
  ))

## axi_A 
axi_A_ortho_annot <- axi_A_ortho %>%
  mutate(ChrType = case_when(
    Chr == "chr02_A" & Orthogroup %in% cli_X_ogs ~ "XL",
    Chr == "chr02_A" & !Orthogroup %in% cli_X_ogs ~ "XR",
    TRUE ~ "Autosome"
  ))

## axx_A1
axx_A1_ortho_annot <- axx_A1_ortho %>%
  mutate(ChrType = case_when(
    Chr == "chr02_A1" & Orthogroup %in% cli_X_ogs ~ "XL",
    Chr == "chr02_A1" & !Orthogroup %in% cli_X_ogs ~ "XR",
    TRUE ~ "Autosome"
  ))


# Annotate X and auto for Clitarchus
cli_TP_log2_annot <-  cli_TP_log2 %>% 
  filter(Chr %in% paste0("scaffold_", 1:18)) %>% 
  mutate(ChrType = if_else(Chr %in% "scaffold_2", "X", "Autosome"))

head(cli_TP_log2_annot)


# Annotate X, chr11, chr13, chr17 and auto for B haps
axg_B_ortho_annot <- axg_B_ortho %>%
  mutate(ChrType = case_when(
    Chr == "chr02_B" ~ "X",
    Chr == "chr13_B" ~ "chr13",
    Chr == "chr11_B" ~ "chr11",
    Chr == "chr17_B" ~ "chr17",
    TRUE ~ "Autosome"
  ))
  
axp_B_ortho_annot <- axp_B_ortho %>%
  mutate(ChrType = case_when(
    Chr == "chr02_B" ~ "X",
    Chr == "chr13_B" ~ "chr13",
    Chr == "chr11_B" ~ "chr11",
    Chr == "chr17_B" ~ "chr17",
    TRUE ~ "Autosome"
  ))

axi_B1_ortho_annot <- axi_B1_ortho %>%
  mutate(ChrType = case_when(
    Chr == "chr02_B1" ~ "X",
    Chr == "chr13_B1" ~ "chr13",
    Chr == "chr11_B1" ~ "chr11",
    Chr == "chr17_B1" ~ "chr17",
    TRUE ~ "Autosome"
  ))


# Combine all hybrids into one table & then plot ?
combined <- bind_rows(
  axg_A1_ortho_annot %>% mutate(Sample = "axg_A1"),
  axp_A1_ortho_annot %>% mutate(Sample = "axp_A1"),
  axi_A_ortho_annot  %>% mutate(Sample = "axi_A"),
  axx_A1_ortho_annot %>% mutate(Sample = "axx_A1"),
  axg_B_ortho_annot  %>% mutate(Sample = "axg_B"),
  axp_B_ortho_annot  %>% mutate(Sample = "axp_B"),
  axi_B1_ortho_annot %>% mutate(Sample = "axi_B1"),
  cli_TP_log2_annot  %>% mutate(Sample = "cli")) %>%
  mutate(ChrType = factor(ChrType, levels = c("XL", "XR", "X", "chr11", "chr13", "chr17", "Autosome"))) %>% 
  #add species column
  mutate(Species = case_when(
    grepl("^axg", Sample) ~ "axg",
    grepl("^axp", Sample) ~ "axp",
    grepl("^axx", Sample) ~ "axx",
    grepl("^axi", Sample) ~ "axi",
    Sample == "cli" ~ "cli"), Sample_ChrType = paste(Sample, ChrType, sep = "_"))

# Leg plot
ggplot(combined, aes(x = Sample_ChrType, y = log2_L, fill = ChrType)) +
  geom_violin(trim = TRUE, alpha = 0.7) +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", alpha = 0.7) +
  facet_wrap(~ Species, nrow = 1, scales = "free_x") +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
    strip.text = element_text(size = 9),
    legend.position = "bottom"
  ) +
  scale_y_continuous(breaks = seq(0, ceiling(max(combined$log2_L, na.rm = TRUE)), by = 2)) +
  labs(x = NULL, y = "log2(TPM+1)", title = "Leg expression by chromosome type")

# Ovary plot
ggplot(combined, aes(x = Sample_ChrType, y = log2_O, fill = ChrType)) +
  geom_violin(trim = TRUE, alpha = 0.7) +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", alpha = 0.7) +
  facet_wrap(~ Species, nrow = 1, scales = "free_x") +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
    strip.text = element_text(size = 9),
    legend.position = "bottom"
  ) +
  scale_y_continuous(breaks = seq(0, ceiling(max(combined$log2_L, na.rm = TRUE)), by = 2)) +
  labs(x = NULL, y = "log2(TPM+1)", title = "Ovary expression by chromosome type")




# DISCONTINUED: HEB log2TPM plot - not normalized for dosage -------------------------------------------------------

# --- Compute bias ---
axg_bias <- axg_A1_ortho %>%
  inner_join(axg_B_ortho, by = "Orthogroup", suffix = c("_A1", "_B")) %>%
  mutate(
    bias_leg   = log2((avg_L_A1 + 1) / (avg_L_B + 1)),
    bias_ovary = log2((avg_O_A1 + 1) / (avg_O_B + 1)),
    dom_leg = case_when(
      bias_leg   >  2 ~ "A_dominant",
      bias_leg   <  0 ~ "B_dominant",
      TRUE            ~ "Nondominant"),
    dom_ovary = case_when(
      bias_ovary >  2 ~ "A_dominant",
      bias_ovary <  0 ~ "B_dominant",
      TRUE            ~ "Nondominant"),
    lineage = "AXG")

axp_MK_bias <- axp_A1_MK_ortho %>%
  inner_join(axp_B_MK_ortho, by = "Orthogroup", suffix = c("_A1", "_B")) %>%
  mutate(
    bias_leg   = log2((avg_L_A1 + 1) / (avg_L_B + 1)),
    bias_ovary = log2((avg_O_A1 + 1) / (avg_O_B + 1)),
    dom_leg = case_when(
      bias_leg   >  2 ~ "A_dominant",
      bias_leg   <  0 ~ "B_dominant",
      TRUE            ~ "Nondominant"),
    dom_ovary = case_when(
      bias_ovary >  2 ~ "A_dominant",
      bias_ovary <  0 ~ "B_dominant",
      TRUE            ~ "Nondominant"),
    lineage = "AXP (MK)")

axp_WB_bias <- axp_A1_WB_ortho %>%
  inner_join(axp_B_WB_ortho, by = "Orthogroup", suffix = c("_A1", "_B")) %>%
  mutate(
    bias_leg   = log2((avg_L_A1 + 1) / (avg_L_B + 1)),
    bias_ovary = log2((avg_O_A1 + 1) / (avg_O_B + 1)),
    dom_leg = case_when(
      bias_leg   >  2 ~ "A_dominant",
      bias_leg   <  0 ~ "B_dominant",
      TRUE            ~ "Nondominant"),
    dom_ovary = case_when(
      bias_ovary >  2 ~ "A_dominant",
      bias_ovary <  0 ~ "B_dominant",
      TRUE            ~ "Nondominant"),
    lineage = "AXP (WB)")

# AXI is ABB: A vs B1, thresholds flipped (>0 = A_dominant, < -2 = B_dominant)
axi_WB_bias <- axi_WB_A_ortho %>%
  inner_join(axi_WB_B1_ortho, by = "Orthogroup", suffix = c("_A", "_B1")) %>%
  mutate(
    bias_leg   = log2((avg_L_A + 1) / (avg_L_B1 + 1)),
    bias_ovary = log2((avg_O_A + 1) / (avg_O_B1 + 1)),
    dom_leg = case_when(
      bias_leg   >  0 ~ "A_dominant",
      bias_leg   < -2 ~ "B_dominant",
      TRUE            ~ "Nondominant"),
    dom_ovary = case_when(
      bias_ovary >  0 ~ "A_dominant",
      bias_ovary < -2 ~ "B_dominant",
      TRUE            ~ "Nondominant"),
    lineage = "AXI (WB)")

axi_PG_bias <- axi_PG_A_ortho %>%
  inner_join(axi_PG_B1_ortho, by = "Orthogroup", suffix = c("_A", "_B")) %>%
  mutate(
    bias_leg   = log2((avg_L_A + 1) / (avg_L_B + 1)),
    bias_ovary = log2((avg_O_A + 1) / (avg_O_B + 1)),
    dom_leg = case_when(
      bias_leg   >  1 ~ "A_dominant",
      bias_leg   < -1 ~ "B_dominant",
      TRUE            ~ "Nondominant"),
    dom_ovary = case_when(
      bias_ovary >  1 ~ "A_dominant",
      bias_ovary < -1 ~ "B_dominant",
      TRUE            ~ "Nondominant"),
    lineage = "AXI (PG)")

# AXX is AAA: A1 vs A3, symmetric thresholds
axx_bias <- axx_A1_ortho %>%
  inner_join(axx_A3_ortho, by = "Orthogroup", suffix = c("_A1", "_A3")) %>%
  mutate(
    bias_leg   = log2((avg_L_A1 + 1) / (avg_L_A3 + 1)),
    bias_ovary = log2((avg_O_A1 + 1) / (avg_O_A3 + 1)),
    dom_leg = case_when(
      bias_leg   >  1 ~ "A1_dominant",
      bias_leg   < -1 ~ "A3_dominant",
      TRUE            ~ "Nondominant"),
    dom_ovary = case_when(
      bias_ovary >  1 ~ "A1_dominant",
      bias_ovary < -1 ~ "A3_dominant",
      TRUE            ~ "Nondominant"),
    lineage = "AXX")

# --- Combine ---
all_bias <- bind_rows(axg_bias, axp_MK_bias, axp_WB_bias, axi_WB_bias, axi_PG_bias, axx_bias) %>%
  mutate(lineage = factor(lineage, levels = c("AXG", "AXP (MK)", "AXP (WB)", "AXI (WB)", "AXI (PG)", "AXX")))

# --- Plot leg ---
vline_levels <- c("AXG", "AXP (MK)", "AXP (WB)", "AXI (WB)", "AXI (PG)", "AXX")

p_leg <- ggplot(all_bias, aes(x = bias_leg, fill = dom_leg)) +
  geom_histogram(binwidth = 0.1, color = NA) +
  geom_vline(data = data.frame(
    lineage = factor(vline_levels, levels = vline_levels),
    centre  = c(1, 1, 1, -1, 0, 0)),
    aes(xintercept = centre), linetype = "solid", linewidth = 0.7, inherit.aes = FALSE) +
  geom_vline(data = data.frame(
    lineage = factor(vline_levels, levels = vline_levels),
    upper   = c(2, 2, 2, 0, 1, 1)),
    aes(xintercept = upper), linetype = "dotted", linewidth = 0.6, inherit.aes = FALSE) +
  geom_vline(data = data.frame(
    lineage = factor(vline_levels, levels = vline_levels),
    lower   = c(0, 0, 0, -2, -1, -1)),
    aes(xintercept = lower), linetype = "dotted", linewidth = 0.6, inherit.aes = FALSE) +
  facet_wrap(~ lineage, scales = "free_y", ncol = 1) +
  scale_x_continuous(breaks = seq(-6, 6, by = 1)) +
  scale_fill_manual(values = c("A_dominant"  = "#2166ac",
                               "A1_dominant" = "#2146ac",
                               "B_dominant"  = "#d6604d",
                               "A3_dominant" = "#76324d",
                               "Nondominant" = "grey70")) +
  labs(title = "Homeologous expression bias - Leg",
       x = expression(Log[2] * "Fold change"),
       y = "N orthologs", fill = "Dominance") +
  theme_classic()

p_leg

ggsave("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/2_log2TPM_plots/HEB_leg_histogram_unnormalized.pdf", p_leg, width = 10, height = 10)


# --- Plot ovary ---
p_ovary <- ggplot(all_bias, aes(x = bias_ovary, fill = dom_ovary)) +
  geom_histogram(binwidth = 0.1, color = NA) +
  geom_vline(data = data.frame(
    lineage = factor(vline_levels, levels = vline_levels),
    centre  = c(1, 1, 1, -1, 0, 0)),
    aes(xintercept = centre), linetype = "solid", linewidth = 0.7, inherit.aes = FALSE) +
  geom_vline(data = data.frame(
    lineage = factor(vline_levels, levels = vline_levels),
    upper   = c(2, 2, 2, 0, 1, 1)),
    aes(xintercept = upper), linetype = "dotted", linewidth = 0.6, inherit.aes = FALSE) +
  geom_vline(data = data.frame(
    lineage = factor(vline_levels, levels = vline_levels),
    lower   = c(0, 0, 0, -2, -1, -1)),
    aes(xintercept = lower), linetype = "dotted", linewidth = 0.6, inherit.aes = FALSE) +
  facet_wrap(~ lineage, scales = "free_y", ncol = 1) +
  scale_x_continuous(breaks = seq(-6, 6, by = 1)) +
  scale_fill_manual(values = c("A_dominant"  = "#2166ac",
                               "A1_dominant" = "#2146ac",
                               "B_dominant"  = "#d6604d",
                               "A3_dominant" = "#76324d",
                               "Nondominant" = "grey70")) +
  labs(title = "Homeologous expression bias - Ovary",
       x = expression(Log[2] * "Fold change"),
       y = "N orthologs", fill = "Dominance") +
  theme_classic()

p_ovary

ggsave("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/2_log2TPM_plots/HEB_ovary_histogram_unnormalized.pdf", p_ovary, width = 10, height = 10)

#  DISCONTINUED: HEB log2TPM plot - normalize for dosage -------------------------------------------------------

# --- Compute bias ---
axg_bias_2 <- axg_A1_ortho %>%
  inner_join(axg_B_ortho, by = "Orthogroup", suffix = c("_A1", "_B")) %>%
  mutate(
    bias_leg   = log2(((avg_L_A1 + 1)/2) / (avg_L_B + 1)),
    bias_ovary = log2(((avg_O_A1 + 1)/2) / (avg_O_B + 1)),
    dom_leg = case_when(
      bias_leg   >  1 ~ "A_dominant",
      bias_leg   <  -1 ~ "B_dominant",
      TRUE            ~ "Nondominant"),
    dom_ovary = case_when(
      bias_ovary >  1 ~ "A_dominant",
      bias_ovary <  -1 ~ "B_dominant",
      TRUE            ~ "Nondominant"),
    lineage = "AXG")

axp_MK_bias_2 <- axp_A1_MK_ortho %>%
  inner_join(axp_B_MK_ortho, by = "Orthogroup", suffix = c("_A1", "_B")) %>%
  mutate(
    bias_leg   = log2(((avg_L_A1 + 1)/2) / (avg_L_B + 1)),
    bias_ovary = log2(((avg_O_A1 + 1)/2) / (avg_O_B + 1)),
    dom_leg = case_when(
      bias_leg   >  1 ~ "A_dominant",
      bias_leg   <  -1 ~ "B_dominant",
      TRUE            ~ "Nondominant"),
    dom_ovary = case_when(
      bias_ovary >  1 ~ "A_dominant",
      bias_ovary <  -1 ~ "B_dominant",
      TRUE            ~ "Nondominant"),
    lineage = "AXP (MK)")

axp_WB_bias_2 <- axp_A1_WB_ortho %>%
  inner_join(axp_B_WB_ortho, by = "Orthogroup", suffix = c("_A1", "_B")) %>%
  mutate(
    bias_leg   = log2(((avg_L_A1 + 1)/2) / (avg_L_B + 1)),
    bias_ovary = log2(((avg_O_A1 + 1)/2) / (avg_O_B + 1)),
    dom_leg = case_when(
      bias_leg   >  1 ~ "A_dominant",
      bias_leg   <  -1 ~ "B_dominant",
      TRUE            ~ "Nondominant"),
    dom_ovary = case_when(
      bias_ovary >  1 ~ "A_dominant",
      bias_ovary <  -1 ~ "B_dominant",
      TRUE            ~ "Nondominant"),
    lineage = "AXP (WB)")

# AXI is ABB: A vs B1, thresholds flipped (>0 = A_dominant, < -2 = B_dominant)
axi_WB_bias_2 <- axi_WB_A_ortho %>%
  inner_join(axi_WB_B1_ortho, by = "Orthogroup", suffix = c("_A", "_B1")) %>%
  mutate(
    bias_leg   = log2((avg_L_A + 1) / ((avg_L_B1 + 1)/2)),
    bias_ovary = log2((avg_O_A + 1) / ((avg_O_B1 + 1)/2)),
    dom_leg = case_when(
      bias_leg   >  1 ~ "A_dominant",
      bias_leg   < -1 ~ "B_dominant",
      TRUE            ~ "Nondominant"),
    dom_ovary = case_when(
      bias_ovary >  1 ~ "A_dominant",
      bias_ovary < -1 ~ "B_dominant",
      TRUE            ~ "Nondominant"),
    lineage = "AXI (WB)")

axi_PG_bias_2 <- axi_PG_A_ortho %>%
  inner_join(axi_PG_B1_ortho, by = "Orthogroup", suffix = c("_A", "_B1")) %>%
  mutate(
    bias_leg   = log2((avg_L_A + 1) / ((avg_L_B1 + 1))),
    bias_ovary = log2((avg_O_A + 1) / ((avg_O_B1 + 1))),
    dom_leg = case_when(
      bias_leg   >  1 ~ "A_dominant",
      bias_leg   < -1 ~ "B_dominant",
      TRUE            ~ "Nondominant"),
    dom_ovary = case_when(
      bias_ovary >  1 ~ "A_dominant",
      bias_ovary < -1 ~ "B_dominant",
      TRUE            ~ "Nondominant"),
    lineage = "AXI (PG)")


# AXX is AAA: A1 vs A3, symmetric thresholds
axx_bias_2 <- axx_A1_ortho %>%
  inner_join(axx_A3_ortho, by = "Orthogroup", suffix = c("_A1", "_A3")) %>%
  mutate(
    bias_leg   = log2((avg_L_A1 + 1) / (avg_L_A3 + 1)),
    bias_ovary = log2((avg_O_A1 + 1) / (avg_O_A3 + 1)),
    dom_leg = case_when(
      bias_leg   >  1 ~ "A1_dominant",
      bias_leg   < -1 ~ "A3_dominant",
      TRUE            ~ "Nondominant"),
    dom_ovary = case_when(
      bias_ovary >  1 ~ "A1_dominant",
      bias_ovary < -1 ~ "A3_dominant",
      TRUE            ~ "Nondominant"),
    lineage = "AXX")

# --- Combine (use _2 objects) ---
all_bias_2 <- bind_rows(axg_bias_2, axp_MK_bias_2, axp_WB_bias_2, axi_WB_bias_2, axi_PG_bias_2, axx_bias_2) %>%
  mutate(lineage = factor(lineage, levels = c("AXG", "AXP (MK)", "AXP (WB)", "AXI (WB)", 
                                              "AXI (PG)", "AXX")))

# --- Plot leg ---
p_leg2 <- ggplot(all_bias_2, aes(x = bias_leg, fill = dom_leg)) +
  geom_histogram(binwidth = 0.1, color = NA) +
  geom_vline(xintercept = 0,  linetype = "solid",  linewidth = 0.6) +
  geom_vline(xintercept =  1, linetype = "dotted", linewidth = 0.6) +
  geom_vline(xintercept = -1, linetype = "dotted", linewidth = 0.6) +
  facet_wrap(~ lineage, scales = "free_y", ncol = 1) +
  scale_fill_manual(values = c("A_dominant"  = "#2166ac",
                               "A1_dominant" = "#2146ac",
                               "B_dominant"  = "#d6604d",
                               "A3_dominant" = "#76324d",
                               "Nondominant" = "grey70")) +
  scale_x_continuous(breaks = seq(-6, 6, by = 1)) +
  labs(title = "Homeologous expression bias - Leg",
       x = expression(Log[2] * " fold change (dosage normalised)"),
       y = "N orthologs", fill = "Dominance") +
  theme_classic()

p_leg2

ggsave("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/2_log2TPM_plots/HEB_leg_histogram_normalized.pdf", p_leg2, width = 10, height = 10)


# --- Plot ovary ---
p_ovary2 <- ggplot(all_bias_2, aes(x = bias_ovary, fill = dom_ovary)) +
  geom_histogram(binwidth = 0.1, color = NA) +
  geom_vline(xintercept = 0,  linetype = "solid",  linewidth = 0.6) +
  geom_vline(xintercept =  1, linetype = "dotted", linewidth = 0.6) +
  geom_vline(xintercept = -1, linetype = "dotted", linewidth = 0.6) +
  facet_wrap(~ lineage, scales = "free_y", ncol = 1) +
  scale_fill_manual(values = c("A_dominant"  = "#2166ac",
                               "A1_dominant" = "#2146ac",
                               "B_dominant"  = "#d6604d",
                               "A3_dominant" = "#76324d",
                               "Nondominant" = "grey70")) +
  scale_x_continuous(breaks = seq(-6, 6, by = 1)) +
  labs(title = "Homeologous expression bias - Ovary",
       x = expression(Log[2] * " fold change (dosage normalised)"),
       y = "N orthologs", fill = "Dominance") +
  theme_classic()

p_ovary2

ggsave("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/2_log2TPM_plots/HEB_ovary_histogram_normalized.pdf", p_ovary2, width = 10, height = 10)







