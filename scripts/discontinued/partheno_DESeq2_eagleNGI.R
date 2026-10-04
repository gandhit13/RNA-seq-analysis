# Below script used NGI method for read classification 
# And then trialled log2TPM and DESeq2 using default and empirical normalisation methods
# E.g.: For AAB tried DESeq2 with 2:1 model, and so on
# I discontinued this because NGI classification was unreliable and DESeq2 default is the way to go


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
axx_A1_counts <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned/cleaned_counts/axx_A1_eagle_gene_counts_cleaned.tsv", delim = "\t") %>% as.data.frame()
axx_A3_counts <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned/cleaned_counts/axx_A3_eagle_gene_counts_cleaned.tsv", delim = "\t") %>% as.data.frame()


# Subset to single-copy orthologs -----------------------------------------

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


# Intersect counts with orthologs -----------------------------------------

##========AXG===========

# Subset counts to genes in orthogroup table

axg_A1_counts_SCO <- axg_A1_counts %>% 
  filter(Geneid %in% axg_ogs_A1vB$axg_A1) %>% 
  left_join(axg_ogs_A1vB %>% select(Orthogroup, axg_A1), by = c("Geneid" = "axg_A1"))

axg_B_counts_SCO <- axg_B_counts %>% 
  filter(Geneid %in% axg_ogs_A1vB$axg_A3_B) %>% 
  left_join(axg_ogs_A1vB %>% select(Orthogroup, axg_A3_B), by = c("Geneid" = "axg_A3_B"))

# Drop rows with NAs
axg_sample_cols <- grep("^AXG-", colnames(axg_A1_counts), value = TRUE)
axg_A1_counts_SCO <- axg_A1_counts_SCO[!rowSums(is.na(axg_A1_counts_SCO[, axg_sample_cols])) > 0, ]
axg_B_counts_SCO  <- axg_B_counts_SCO[!rowSums(is.na(axg_B_counts_SCO[, axg_sample_cols])) > 0, ]

# Keep only common orthogroups
axg_common_ogs <- intersect(axg_A1_counts_SCO$Orthogroup, axg_B_counts_SCO$Orthogroup) ## 10817
axg_A1 <- axg_A1_counts_SCO[match(axg_common_ogs, axg_A1_counts_SCO$Orthogroup), axg_sample_cols]
axg_B <- axg_B_counts_SCO[match(axg_common_ogs, axg_B_counts_SCO$Orthogroup), axg_sample_cols]

# Add hap information to column names
colnames(axg_A1) <- paste0(axg_sample_cols, "_A1")
colnames(axg_B) <- paste0(axg_sample_cols, "_B")

# Combine haps into a single matrix and add Orthogroups as rownames
axg_counts_matrix <- as.matrix(cbind(axg_A1, axg_B))

# Separate matrix for tissues
axg_l_cols <- grep("-L-", colnames(axg_counts_matrix), value = TRUE)
axg_o_cols <- grep("-O-", colnames(axg_counts_matrix), value = TRUE)
axg_counts_matrix_legs <- axg_counts_matrix[, axg_l_cols]
axg_counts_matrix_ovary <- axg_counts_matrix[, axg_o_cols]


##======== AXP =========

# Subset counts to genes in orthogroup table
axp_A1_counts_SCO <- axp_A1_counts %>% 
  filter(Geneid %in% axp_ogs_A1vB$axp_A1) %>% 
  left_join(axp_ogs_A1vB %>% select(Orthogroup, axp_A1), by = c("Geneid" = "axp_A1"))

axp_B_counts_SCO <- axp_B_counts %>% 
  filter(Geneid %in% axp_ogs_A1vB$axp_B) %>% 
  left_join(axp_ogs_A1vB %>% select(Orthogroup, axp_B), by = c("Geneid" = "axp_B"))


# Drop rows with NAs
axp_sample_cols <- grep("^AXP-", colnames(axp_A1_counts), value = TRUE)
axp_A1_counts_SCO <- axp_A1_counts_SCO[!rowSums(is.na(axp_A1_counts_SCO[, axp_sample_cols])) > 0, ]
axp_B_counts_SCO  <- axp_B_counts_SCO[!rowSums(is.na(axp_B_counts_SCO[, axp_sample_cols])) > 0, ]


# Keep only common orthogroups
axp_common_ogs <- intersect(axp_A1_counts_SCO$Orthogroup, axp_B_counts_SCO$Orthogroup) ## 13,204
axp_A1 <- axp_A1_counts_SCO[match(axp_common_ogs, axp_A1_counts_SCO$Orthogroup), axp_sample_cols]
axp_B <- axp_B_counts_SCO[match(axp_common_ogs, axp_B_counts_SCO$Orthogroup), axp_sample_cols]


# Add hap information to column names
colnames(axp_A1) <- paste0(axp_sample_cols, "_A1")
colnames(axp_B) <- paste0(axp_sample_cols, "_B")


# Combine haps into a single matrix and add Orthogroups as rownames
axp_counts_matrix <- as.matrix(cbind(axp_A1, axp_B))
rownames(axp_counts_matrix) <- axp_common_ogs

# Separate matrix for tissues
axp_l_cols <- grep("-L-", colnames(axp_counts_matrix), value = TRUE)
axp_o_cols <- grep("-O-", colnames(axp_counts_matrix), value = TRUE)
axp_counts_matrix_legs <- axp_counts_matrix[, axp_l_cols]
axp_counts_matrix_ovary <- axp_counts_matrix[, axp_o_cols]

# Subset to MK population

subset_population <- function(counts_matrix, col_data, pop) {
  pop_cols <- rownames(col_data)[col_data$population == pop]
  list(
    counts  = counts_matrix[, pop_cols],
    coldata = col_data[pop_cols, ]
  )
}

axp_MK_sub_legs  <- subset_population(axp_counts_matrix_legs,  axp_col_data_legs,  "MK")
axp_MK_sub_ovary <- subset_population(axp_counts_matrix_ovary, axp_col_data_ovary, "MK")

# Subset to WB population
axp_WB_sub_legs  <- subset_population(axp_counts_matrix_legs,  axp_col_data_legs,  "WB")
axp_WB_sub_ovary <- subset_population(axp_counts_matrix_ovary, axp_col_data_ovary, "WB")

#axp_counts_matrix_legs_WB <- axp_counts_matrix_legs[, grepl("WB", colnames(axp_counts_matrix_legs))]
#axp_counts_matrix_ovary_WB <- axp_counts_matrix_ovary[, grepl("WB", colnames(axp_counts_matrix_ovary))]


##======== AXI - WB population ===========

axi_A_WB_counts_SCO <- axi_A_WB_counts %>%
  filter(Geneid %in% axi_ogs_AvB1$axi_A) %>%
  left_join(axi_ogs_AvB1 %>% select(Orthogroup, axi_A), by = c("Geneid" = "axi_A"))

axi_B1_WB_counts_SCO <- axi_B1_WB_counts %>%
  filter(Geneid %in% axi_ogs_AvB1$axi_B1) %>%
  left_join(axi_ogs_AvB1 %>% select(Orthogroup, axi_B1), by = c("Geneid" = "axi_B1"))

axi_WB_sample_cols <- grep("^AXI-WB-", colnames(axi_A_WB_counts), value = TRUE)

axi_A_WB_counts_SCO  <- axi_A_WB_counts_SCO[!rowSums(is.na(axi_A_WB_counts_SCO[, axi_WB_sample_cols]))  > 0, ]
axi_B1_WB_counts_SCO <- axi_B1_WB_counts_SCO[!rowSums(is.na(axi_B1_WB_counts_SCO[, axi_WB_sample_cols])) > 0, ]

axi_WB_common_ogs <- intersect(axi_A_WB_counts_SCO$Orthogroup, axi_B1_WB_counts_SCO$Orthogroup)

axi_WB_A  <- axi_A_WB_counts_SCO[match(axi_WB_common_ogs,  axi_A_WB_counts_SCO$Orthogroup),  axi_WB_sample_cols]
axi_WB_B1 <- axi_B1_WB_counts_SCO[match(axi_WB_common_ogs, axi_B1_WB_counts_SCO$Orthogroup), axi_WB_sample_cols]

colnames(axi_WB_A)  <- paste0(axi_WB_sample_cols, "_A")
colnames(axi_WB_B1) <- paste0(axi_WB_sample_cols, "_B1")

axi_WB_counts_matrix <- as.matrix(cbind(axi_WB_A, axi_WB_B1))
rownames(axi_WB_counts_matrix) <- axi_WB_common_ogs

axi_WB_l_cols <- grep("-L-", colnames(axi_WB_counts_matrix), value = TRUE)
axi_WB_o_cols <- grep("-O-", colnames(axi_WB_counts_matrix), value = TRUE)
axi_WB_counts_matrix_legs  <- axi_WB_counts_matrix[, axi_WB_l_cols]
axi_WB_counts_matrix_ovary <- axi_WB_counts_matrix[, axi_WB_o_cols]

dim(axi_WB_counts_matrix)
length(axi_WB_common_ogs)


##======== AXI - PG population ===========

axi_A_PG_counts_SCO <- axi_A_PG_counts %>%
  filter(Geneid %in% axi_ogs_AvB1$axi_A) %>%
  left_join(axi_ogs_AvB1 %>% select(Orthogroup, axi_A), by = c("Geneid" = "axi_A"))

axi_B1_PG_counts_SCO <- axi_B1_PG_counts %>%
  filter(Geneid %in% axi_ogs_AvB1$axi_B1) %>%
  left_join(axi_ogs_AvB1 %>% select(Orthogroup, axi_B1), by = c("Geneid" = "axi_B1"))

axi_PG_sample_cols <- grep("^AXI-PG-", colnames(axi_A_PG_counts), value = TRUE)

axi_A_PG_counts_SCO  <- axi_A_PG_counts_SCO[!rowSums(is.na(axi_A_PG_counts_SCO[, axi_PG_sample_cols]))  > 0, ]
axi_B1_PG_counts_SCO <- axi_B1_PG_counts_SCO[!rowSums(is.na(axi_B1_PG_counts_SCO[, axi_PG_sample_cols])) > 0, ]

axi_PG_common_ogs <- intersect(axi_A_PG_counts_SCO$Orthogroup, axi_B1_PG_counts_SCO$Orthogroup)

axi_PG_A  <- axi_A_PG_counts_SCO[match(axi_PG_common_ogs,  axi_A_PG_counts_SCO$Orthogroup),  axi_PG_sample_cols]
axi_PG_B1 <- axi_B1_PG_counts_SCO[match(axi_PG_common_ogs, axi_B1_PG_counts_SCO$Orthogroup), axi_PG_sample_cols]

colnames(axi_PG_A)  <- paste0(axi_PG_sample_cols, "_A")
colnames(axi_PG_B1) <- paste0(axi_PG_sample_cols, "_B1")

axi_PG_counts_matrix <- as.matrix(cbind(axi_PG_A, axi_PG_B1))
rownames(axi_PG_counts_matrix) <- axi_PG_common_ogs

axi_PG_l_cols <- grep("-L-", colnames(axi_PG_counts_matrix), value = TRUE)
axi_PG_o_cols <- grep("-O-", colnames(axi_PG_counts_matrix), value = TRUE)
axi_PG_counts_matrix_legs  <- axi_PG_counts_matrix[, axi_PG_l_cols]
axi_PG_counts_matrix_ovary <- axi_PG_counts_matrix[, axi_PG_o_cols]

dim(axi_PG_counts_matrix)
length(axi_PG_common_ogs)


##========= AXX ===========

# Drop BG samples then subset to orthogroups 
axx_A1_counts <- axx_A1_counts %>% 
  select(-grep("^AXX-BG-", colnames(axx_A1_counts), value = TRUE))

axx_A3_counts <- axx_A3_counts %>% 
  select(-grep("^AXX-BG-", colnames(axx_A3_counts), value = TRUE))

axx_A1_counts_SCO <- axx_A1_counts %>%
  filter(Geneid %in% axx_ogs_A1vA3$axx_A1) %>%
  left_join(axx_ogs_A1vA3 %>% select(Orthogroup, axx_A1), by = c("Geneid" = "axx_A1"))

axx_A3_counts_SCO <- axx_A3_counts %>%
  filter(Geneid %in% axx_ogs_A1vA3$axx_A3) %>%
  left_join(axx_ogs_A1vA3 %>% select(Orthogroup, axx_A3), by = c("Geneid" = "axx_A3"))

axx_sample_cols <- grep("^AXX-", colnames(axx_A1_counts), value = TRUE)
axx_A1_counts_SCO <- axx_A1_counts_SCO[!rowSums(is.na(axx_A1_counts_SCO[, axx_sample_cols])) > 0, ]
axx_A3_counts_SCO <- axx_A3_counts_SCO[!rowSums(is.na(axx_A3_counts_SCO[, axx_sample_cols])) > 0, ]

axx_common_ogs <- intersect(axx_A1_counts_SCO$Orthogroup, axx_A3_counts_SCO$Orthogroup)

axx_A1_mat <- axx_A1_counts_SCO[match(axx_common_ogs, axx_A1_counts_SCO$Orthogroup), axx_sample_cols]
axx_A3_mat <- axx_A3_counts_SCO[match(axx_common_ogs, axx_A3_counts_SCO$Orthogroup), axx_sample_cols]

colnames(axx_A1_mat) <- paste0(axx_sample_cols, "_A1")
colnames(axx_A3_mat) <- paste0(axx_sample_cols, "_A3")

axx_counts_matrix <- as.matrix(cbind(axx_A1_mat, axx_A3_mat))
rownames(axx_counts_matrix) <- axx_common_ogs

axx_l_cols <- grep("-L-", colnames(axx_counts_matrix), value = TRUE)
axx_o_cols <- grep("-O-", colnames(axx_counts_matrix), value = TRUE)
axx_counts_matrix_legs  <- axx_counts_matrix[, axx_l_cols]
axx_counts_matrix_ovary <- axx_counts_matrix[, axx_o_cols]

cat("AXX common OGs:", length(axx_common_ogs), "\n")
dim(axx_counts_matrix)
dim(axx_counts_matrix_legs)
dim(axx_counts_matrix_ovary)


# Subset axx by population
axx_TA_sub_legs  <- subset_population(axx_counts_matrix_legs,  axx_col_data_legs,  "TA")
axx_TA_sub_ovary <- subset_population(axx_counts_matrix_ovary, axx_col_data_ovary, "TA")

axx_AB_sub_legs  <- subset_population(axx_counts_matrix_legs,  axx_col_data_legs,  "AB")
axx_AB_sub_ovary <- subset_population(axx_counts_matrix_ovary, axx_col_data_ovary, "AB")

axx_WB_sub_legs  <- subset_population(axx_counts_matrix_legs,  axx_col_data_legs,  "WB")
axx_WB_sub_ovary <- subset_population(axx_counts_matrix_ovary, axx_col_data_ovary, "WB")

# Make ColData ------------------------------------------------------------

##========== AXG ==============

axg_col_data_legs <- data.frame(
  haplotype = ifelse(grepl("_A1$", axg_l_cols), "A1", "B"),
  population = "AB",
  sample_id = sub("_(A1|B)$", "", axg_l_cols),
  row.names = axg_l_cols
)

axg_col_data_ovary <- data.frame(
  haplotype = ifelse(grepl("_A1$", axg_o_cols), "A1", "B"),
  population = "AB",
  sample_id = sub("_(A1|B)$", "", axg_o_cols),
  row.names = axg_o_cols
)


##=========== AXP ==============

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

axp_col_data_legs
axp_col_data_ovary


##======== AXI - WB population ============

axi_WB_l_cols <- grep("WB", colnames(axi_WB_counts_matrix_legs),  value = TRUE)
axi_WB_o_cols <- grep("WB", colnames(axi_WB_counts_matrix_ovary), value = TRUE)

axi_WB_col_data_legs <- data.frame(
  haplotype  = ifelse(grepl("_A$", axi_WB_l_cols), "A", "B1"),
  population = "WB",
  sample_id  = sub("_(A|B1)$", "", axi_WB_l_cols),
  row.names  = axi_WB_l_cols
)

axi_WB_col_data_ovary <- data.frame(
  haplotype  = ifelse(grepl("_A$", axi_WB_o_cols), "A", "B1"),
  population = "WB",
  sample_id  = sub("_(A|B1)$", "", axi_WB_o_cols),
  row.names  = axi_WB_o_cols
)



##======== AXI - PG population ============

axi_PG_l_cols <- grep("PG", colnames(axi_PG_counts_matrix_legs),  value = TRUE)
axi_PG_o_cols <- grep("PG", colnames(axi_PG_counts_matrix_ovary), value = TRUE)

axi_PG_col_data_legs <- data.frame(
  haplotype  = ifelse(grepl("_A$", axi_PG_l_cols), "A", "B1"),
  population = "PG",
  sample_id  = sub("_(A|B1)$", "", axi_PG_l_cols),
  row.names  = axi_PG_l_cols
)

axi_PG_col_data_ovary <- data.frame(
  haplotype  = ifelse(grepl("_A$", axi_PG_o_cols), "A", "B1"),
  population = "PG",
  sample_id  = sub("_(A|B1)$", "", axi_PG_o_cols),
  row.names  = axi_PG_o_cols
)


##======== AXX  ============

axx_col_data_legs <- data.frame(
  haplotype  = ifelse(grepl("_A1$", axx_l_cols), "A1", "A3"),
  population = gsub("AXX-([A-Z]+)-.*", "\\1", axx_l_cols),
  sample_id  = sub("_(A1|A3)$", "", axx_l_cols),
  row.names  = axx_l_cols
)

axx_col_data_ovary <- data.frame(
  haplotype  = ifelse(grepl("_A1$", axx_o_cols), "A1", "A3"),
  population = gsub("AXX-([A-Z]+)-.*", "\\1", axx_o_cols),
  sample_id  = sub("_(A1|A3)$", "", axx_o_cols),
  row.names  = axx_o_cols
)

axx_col_data_legs
axx_col_data_ovary


# HEB tests in AXG ----------------------------------------------------------------


##======= 1. DESeq2 default ==========

axg_dds_legs <- DESeqDataSetFromMatrix(axg_counts_matrix_legs, 
                                       axg_col_data_legs, 
                                       design = ~ sample_id + haplotype)

axg_dds_legs$haplotype <- relevel(axg_dds_legs$haplotype, ref = "B") 
axg_dds_legs <- DESeq(axg_dds_legs)

axg_res_legs <- results(axg_dds_legs, contrast = c("haplotype", "A1", "B"), alpha = 0.05)

bmab <- sapply(levels(axg_dds_legs$haplotype), function(lvl) rowMeans(counts(axg_dds_legs, normalized = TRUE)[, axg_dds_legs$haplotype == lvl]))
bmab <- bmab[rownames(axg_res_legs), ]
axg_res_legs_df <- cbind(Orthogroup = rownames(axg_res_legs), bmab, as.data.frame(axg_res_legs))
axg_res_legs_df$padj[!is.na(axg_res_legs_df$pvalue) & axg_res_legs_df$pvalue == 1] <- 1 # Ensure genes with pvalue = 1 are not treated as false positives

axg_res_legs_df$dominance<-"Nondominant"

axg_res_legs_df$dominance[axg_res_legs_df$padj<0.05&
                            axg_res_legs_df$log2FoldChange > 1]<-"A_dominant"

axg_res_legs_df$dominance[axg_res_legs_df$padj<0.05&
                            axg_res_legs_df$log2FoldChange < -1]<-"B_dominant"

dim(axg_res_legs) ## 10817     
sum(axg_res_legs$padj <= 0.05, na.rm = TRUE) ## 580
table(axg_res_legs_df$dominance) ## 147         112       10558

ggplot(axg_res_legs_df, aes(x = log2FoldChange, fill = dominance)) + geom_histogram(binwidth = 0.1)

ggplot(axg_res_legs_df, aes(x = log2FoldChange, y = -log10(padj), color = dominance)) +
  geom_point(data = subset(axg_res_legs_df, dominance == "Nondominant"),
             color = "grey80", alpha = 0.5, size = 1) +
  geom_point(data = subset(axg_res_legs_df, dominance != "Nondominant"),
             size = 2) +
  geom_vline(xintercept = c(-1, 0, 1), linetype = c("dashed", "solid", "dashed"), linewidth = 0.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.5) +
  scale_color_manual(values = c("A_dominant" = "#2166ac", "B_dominant" = "#d6604d")) +
  scale_x_continuous(breaks = seq(-6, 6, 1), expand = expansion(add = 0.25)) +
  labs(title = "Subgenome expression bias in AXG leg",
       x = expression(Log[2] * "fold change"),
       y = expression(-Log[10] * "(padj)")) +
  coord_cartesian(clip = "off") +
  theme_classic()


##======= 2. DESeq2 with lfcthreshold = 1 ==========

axg_dds_legs <- DESeqDataSetFromMatrix(axg_counts_matrix_legs, 
                                       axg_col_data_legs, 
                                       design = ~ sample_id + haplotype)

axg_dds_legs$haplotype <- relevel(axg_dds_legs$haplotype, ref = "B") 
axg_dds_legs <- DESeq(axg_dds_legs)
axg_res_legs_2 <- results(axg_dds_legs, contrast = c("haplotype", "A1", "B"), alpha = 0.05,
                          lfcThreshold = 1, altHypothesis = "greaterAbs")

bmab <- sapply(levels(axg_dds_legs$haplotype), function(lvl) rowMeans(counts(axg_dds_legs, normalized = TRUE)[, axg_dds_legs$haplotype == lvl]))
bmab <- bmab[rownames(axg_res_legs_2), ]
axg_res_legs_2_df <- cbind(Orthogroup = rownames(axg_res_legs_2), bmab, as.data.frame(axg_res_legs_2))
axg_res_legs_2_df$padj[!is.na(axg_res_legs_2_df$pvalue) & axg_res_legs_2_df$pvalue == 1] <- 1 # Ensure genes with pvalue = 1 are not treated as false positives

axg_res_legs_2_df$dominance<-"Nondominant"

axg_res_legs_2_df$dominance[axg_res_legs_2_df$padj<0.05&
                              axg_res_legs_2_df$log2FoldChange > 1]<-"A_dominant"

axg_res_legs_2_df$dominance[axg_res_legs_2_df$padj<0.05&
                              axg_res_legs_2_df$log2FoldChange < -1]<-"B_dominant"

dim(axg_res_legs_2_df) ## 10817    
sum(axg_res_legs_2_df$padj <= 0.05, na.rm = TRUE) ## 55
table(axg_res_legs_2_df$dominance) ##  26          29       10762

ggplot(axg_res_legs_2_df, aes(x = log2FoldChange, fill = dominance)) + geom_histogram(binwidth = 0.1)

ggplot(axg_res_legs_2_df, aes(x = log2FoldChange, y = -log10(padj), color = dominance)) +
  geom_point(data = subset(axg_res_legs_2_df, dominance == "Nondominant"),
             color = "grey80", alpha = 0.5, size = 1) +
  geom_point(data = subset(axg_res_legs_2_df, dominance != "Nondominant"),
             size = 2) +
  geom_vline(xintercept = c(-1, 0, 1), linetype = c("dashed", "solid", "dashed"), linewidth = 0.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.5) +
  scale_color_manual(values = c("A_dominant" = "#2166ac", "B_dominant" = "#d6604d")) +
  scale_x_continuous(breaks = seq(-6, 6, 1), expand = expansion(add = 0.25)) +
  labs(title = "Subgenome expression bias in AXG leg",
       x = expression(Log[2] * "fold change"),
       y = expression(-Log[10] * "(padj)")) +
  coord_cartesian(clip = "off") +
  theme_classic()


##======= 3. Log2TPM ratio ========

# Read TPM df
axg_A1_tpm_ortho <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/intermediate_df/log2TPM_axg_A1_ortho.tsv", delim = "\t") %>% as.data.frame()
axg_B_tpm_ortho  <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/intermediate_df/log2TPM_axg_B_ortho.tsv", delim = "\t") %>% as.data.frame()

# Combine
axg_tpm_ortho_combined <- axg_A1_tpm_ortho %>% 
  select(Orthogroup, avg_L_A1 = avg_L) %>% 
  left_join(axg_B_tpm_ortho %>% select(Orthogroup, avg_L_B = avg_L), by = "Orthogroup") %>% 
  mutate(log2FC = log2((avg_L_A1 + 1)/(avg_L_B + 1)))

dim(axg_tpm_ortho_combined) ## 6319

# Classify
axg_tpm_ortho_combined$dominance<-"Nondominant"
axg_tpm_ortho_combined$dominance[axg_tpm_ortho_combined$log2FC > 2]<-"A_dominant"
axg_tpm_ortho_combined$dominance[axg_tpm_ortho_combined$log2FC < 0]<-"B_dominant"
table(axg_tpm_ortho_combined$dominance)

# Plot
ggplot(axg_tpm_ortho_combined, aes(x = log2FC, fill = dominance)) + geom_histogram(binwidth = 0.1)


##======= 4. default DESeq2 with min counts=10 ==========

axg_dds_legs <- DESeqDataSetFromMatrix(axg_counts_matrix_legs, 
                                       axg_col_data_legs, 
                                       design = ~ sample_id + haplotype)

axg_dds_legs$haplotype <- relevel(axg_dds_legs$haplotype, ref = "B") 

# filter low counts - Keep genes with >=10 counts in at least 4 samples
keep <- rowSums(counts(axg_dds_legs) >= 10) >= 4
axg_dds_legs <- axg_dds_legs[keep, ]
cat("Genes retained:", nrow(axg_dds_legs), "\n")

axg_dds_legs <- DESeq(axg_dds_legs)
axg_res_legs <- results(axg_dds_legs, contrast = c("haplotype", "A1", "B"), alpha = 0.05)

bmab <- sapply(levels(axg_dds_legs$haplotype), function(lvl) rowMeans(counts(axg_dds_legs, normalized = TRUE)[, axg_dds_legs$haplotype == lvl]))
bmab <- bmab[rownames(axg_res_legs), ]
axg_res_legs_df <- cbind(Orthogroup = rownames(axg_res_legs), bmab, as.data.frame(axg_res_legs))
axg_res_legs_df$padj[!is.na(axg_res_legs_df$pvalue) & axg_res_legs_df$pvalue == 1] <- 1 # Ensure genes with pvalue = 1 are not treated as false positives

axg_res_legs_df$dominance<-"Nondominant"

axg_res_legs_df$dominance[axg_res_legs_df$padj<0.05&
                            axg_res_legs_df$log2FoldChange > 1]<-"A_dominant"

axg_res_legs_df$dominance[axg_res_legs_df$padj<0.05&
                            axg_res_legs_df$log2FoldChange < -1]<-"B_dominant"

dim(axg_res_legs) ## 5226 
sum(axg_res_legs$padj <= 0.05, na.rm = TRUE) ## 542
table(axg_res_legs_df$dominance) ##   140         112        5268

ggplot(axg_res_legs_df, aes(x = log2FoldChange, fill = dominance)) + geom_histogram(binwidth = 0.1)

ggplot(axg_res_legs_df, aes(x = log2FoldChange, y = -log10(padj), color = dominance)) +
  geom_point(data = subset(axg_res_legs_df, dominance == "Nondominant"),
             color = "grey80", alpha = 0.5, size = 1) +
  geom_point(data = subset(axg_res_legs_df, dominance != "Nondominant"),
             size = 2) +
  geom_vline(xintercept = c(-1, 0, 1), linetype = c("dashed", "solid", "dashed"), linewidth = 0.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.5) +
  scale_color_manual(values = c("A_dominant" = "#2166ac", "B_dominant" = "#d6604d")) +
  scale_x_continuous(breaks = seq(-6, 6, 1), expand = expansion(add = 0.25)) +
  labs(title = "Subgenome expression bias in AXG leg",
       x = expression(Log[2] * "fold change"),
       y = expression(-Log[10] * "(padj)")) +
  coord_cartesian(clip = "off") +
  theme_classic()


##======= 5. DESeq2 with lfcthreshold = 1, min counts = 10 ==========

axg_dds_legs <- DESeqDataSetFromMatrix(axg_counts_matrix_legs, 
                                       axg_col_data_legs, 
                                       design = ~ sample_id + haplotype)

axg_dds_legs$haplotype <- relevel(axg_dds_legs$haplotype, ref = "B") 

# filter low counts - Keep genes with >=10 counts in at least 4 samples
keep <- rowSums(counts(axg_dds_legs) >= 10) >= 4
axg_dds_legs <- axg_dds_legs[keep, ]
cat("Genes retained:", nrow(axg_dds_legs), "\n")

axg_dds_legs <- DESeq(axg_dds_legs)
axg_res_legs_2 <- results(axg_dds_legs, contrast = c("haplotype", "A1", "B"), alpha = 0.05,
                          lfcThreshold = 1, altHypothesis = "greaterAbs")

bmab <- sapply(levels(axg_dds_legs$haplotype), function(lvl) rowMeans(counts(axg_dds_legs, normalized = TRUE)[, axg_dds_legs$haplotype == lvl]))
bmab <- bmab[rownames(axg_res_legs_2), ]
axg_res_legs_2_df <- cbind(Orthogroup = rownames(axg_res_legs_2), bmab, as.data.frame(axg_res_legs_2))
axg_res_legs_2_df$padj[!is.na(axg_res_legs_2_df$pvalue) & axg_res_legs_2_df$pvalue == 1] <- 1 # Ensure genes with pvalue = 1 are not treated as false positives

axg_res_legs_2_df$dominance<-"Nondominant"

axg_res_legs_2_df$dominance[axg_res_legs_2_df$padj<0.05&
                              axg_res_legs_2_df$log2FoldChange > 1]<-"A_dominant"

axg_res_legs_2_df$dominance[axg_res_legs_2_df$padj<0.05& 
                              axg_res_legs_2_df$log2FoldChange < -1]<-"B_dominant"

dim(axg_res_legs_2_df) ## 5226   
sum(axg_res_legs_2_df$padj <= 0.05, na.rm = TRUE) ## 57
table(axg_res_legs_2_df$dominance) ##   34          38        5448 

ggplot(axg_res_legs_2_df, aes(x = log2FoldChange, fill = dominance)) + geom_histogram(binwidth = 0.1)

ggplot(axg_res_legs_2_df, aes(x = log2FoldChange, y = -log10(padj), color = dominance)) +
  geom_point(data = subset(axg_res_legs_2_df, dominance == "Nondominant"),
             color = "grey80", alpha = 0.5, size = 1) +
  geom_point(data = subset(axg_res_legs_2_df, dominance != "Nondominant"),
             size = 2) +
  geom_vline(xintercept = c(-1, 0, 1), linetype = c("dashed", "solid", "dashed"), linewidth = 0.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.5) +
  scale_color_manual(values = c("A_dominant" = "#2166ac", "B_dominant" = "#d6604d")) +
  scale_x_continuous(breaks = seq(-6, 6, 1), expand = expansion(add = 0.25)) +
  labs(title = "Subgenome expression bias in AXG leg",
       x = expression(Log[2] * "fold change"),
       y = expression(-Log[10] * "(padj)")) +
  coord_cartesian(clip = "off") +
  theme_classic()


##======= 6. DESeq2 default with log2FC threshold = 0.5 ==========

axg_dds_legs <- DESeqDataSetFromMatrix(axg_counts_matrix_legs, 
                                       axg_col_data_legs, 
                                       design = ~ sample_id + haplotype)

axg_dds_legs$haplotype <- relevel(axg_dds_legs$haplotype, ref = "B") 
axg_dds_legs <- DESeq(axg_dds_legs)

axg_res_legs <- results(axg_dds_legs, contrast = c("haplotype", "A1", "B"), alpha = 0.05)

bmab <- sapply(levels(axg_dds_legs$haplotype), function(lvl) rowMeans(counts(axg_dds_legs, normalized = TRUE)[, axg_dds_legs$haplotype == lvl]))
bmab <- bmab[rownames(axg_res_legs), ]
axg_res_legs_df <- cbind(Orthogroup = rownames(axg_res_legs), bmab, as.data.frame(axg_res_legs))
axg_res_legs_df$padj[!is.na(axg_res_legs_df$pvalue) & axg_res_legs_df$pvalue == 1] <- 1 # Ensure genes with pvalue = 1 are not treated as false positives

axg_res_legs_df$dominance<-"Nondominant"

axg_res_legs_df$dominance[axg_res_legs_df$padj<0.05&
                            axg_res_legs_df$log2FoldChange > 0.5]<-"A_dominant"

axg_res_legs_df$dominance[axg_res_legs_df$padj<0.05&
                            axg_res_legs_df$log2FoldChange < -0.5]<-"B_dominant"

dim(axg_res_legs) ## 10817     
sum(axg_res_legs$padj <= 0.05, na.rm = TRUE) ## 580
table(axg_res_legs_df$dominance) ## 258         174       10385

ggplot(axg_res_legs_df, aes(x = log2FoldChange, fill = dominance)) + geom_histogram(binwidth = 0.1)

ggplot(axg_res_legs_df, aes(x = log2FoldChange, y = -log10(padj), color = dominance)) +
  geom_point(data = subset(axg_res_legs_df, dominance == "Nondominant"),
             color = "grey80", alpha = 0.5, size = 1) +
  geom_point(data = subset(axg_res_legs_df, dominance != "Nondominant"),
             size = 2) +
  geom_vline(xintercept = c(-0.5, 0, 0.5), linetype = c("dashed", "solid", "dashed"), linewidth = 0.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.5) +
  scale_color_manual(values = c("A_dominant" = "#2166ac", "B_dominant" = "#d6604d")) +
  scale_x_continuous(breaks = seq(-6, 6, 1), expand = expansion(add = 0.25)) +
  labs(title = "Subgenome expression bias in AXG leg",
       x = expression(Log[2] * "fold change"),
       y = expression(-Log[10] * "(padj)")) +
  coord_cartesian(clip = "off") +
  theme_classic()


##========= 7. Offset / Prior counts approach ============

axg_dds_legs <- DESeqDataSetFromMatrix(axg_counts_matrix_legs, 
                                       axg_col_data_legs, 
                                       design = ~ sample_id + haplotype)

# After creating dds but BEFORE running DESeq()
axg_dds_legs <- DESeqDataSetFromMatrix(axg_counts_matrix_legs, 
                                       axg_col_data_legs, 
                                       design = ~ sample_id + haplotype)

# Build a normalization factor matrix (genes x samples)
# A haplotype samples get factor 1, B haplotype samples get factor 0.5
# (because B has half the dosage, so we scale up its counts by 2)
norm_factors <- matrix(1, 
                       nrow = nrow(axg_dds_legs), 
                       ncol = ncol(axg_dds_legs),
                       dimnames = list(rownames(axg_dds_legs), colnames(axg_dds_legs)))

# Scale B samples up by 2x (equivalent to expecting 2:1 A:B under null)
b_samples <- axg_col_data_legs$haplotype == "B"
norm_factors[, b_samples] <- 0.5  # dividing B's effective library size by 2

normalizationFactors(axg_dds_legs) <- norm_factors

axg_dds_legs$haplotype <- relevel(axg_dds_legs$haplotype, ref = "B")
axg_dds_legs <- DESeq(axg_dds_legs)

axg_res_legs <- results(axg_dds_legs, contrast = c("haplotype", "A1", "B"), alpha = 0.05)

bmab <- sapply(levels(axg_dds_legs$haplotype), function(lvl) rowMeans(counts(axg_dds_legs, normalized = TRUE)[, axg_dds_legs$haplotype == lvl]))
bmab <- bmab[rownames(axg_res_legs), ]
axg_res_legs_df <- cbind(Orthogroup = rownames(axg_res_legs), bmab, as.data.frame(axg_res_legs))
axg_res_legs_df$padj[!is.na(axg_res_legs_df$pvalue) & axg_res_legs_df$pvalue == 1] <- 1 # Ensure genes with pvalue = 1 are not treated as false positives

axg_res_legs_df$dominance <- "Nondominant"
axg_res_legs_df$dominance[axg_res_legs_df$padj < 0.05 &
                            axg_res_legs_df$log2FoldChange > 1] <- "A_dominant"
axg_res_legs_df$dominance[axg_res_legs_df$padj < 0.05 &
                            axg_res_legs_df$log2FoldChange < -1] <- "B_dominant"

dim(axg_res_legs) ## 10817     
sum(axg_res_legs$padj <= 0.05, na.rm = TRUE) ## 4726
table(axg_res_legs_df$dominance) ## 52        4674        6091 

ggplot(axg_res_legs_df, aes(x = log2FoldChange, fill = dominance)) + geom_histogram(binwidth = 0.1)

ggplot(axg_res_legs_df, aes(x = log2FoldChange, y = -log10(padj), color = dominance)) +
  geom_point(data = subset(axg_res_legs_df, dominance == "Nondominant"),
             color = "grey80", alpha = 0.5, size = 1) +
  geom_point(data = subset(axg_res_legs_df, dominance != "Nondominant"),
             size = 2) +
  geom_vline(xintercept = c(-0.5, 0, 0.5), linetype = c("dashed", "solid", "dashed"), linewidth = 0.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.5) +
  scale_color_manual(values = c("A_dominant" = "#2166ac", "B_dominant" = "#d6604d")) +
  scale_x_continuous(breaks = seq(-6, 6, 1), expand = expansion(add = 0.25)) +
  labs(title = "Subgenome expression bias in AXG leg",
       x = expression(Log[2] * "fold change"),
       y = expression(-Log[10] * "(padj)")) +
  coord_cartesian(clip = "off") +
  theme_classic()






# HEB tests in AXI --------------------------------------------------------

##======== 1. DESeq2 default  ============

axi_dds_legs <- DESeqDataSetFromMatrix(axi_counts_matrix_legs, 
                                       axi_col_data_legs, 
                                       design = ~ sample_id + haplotype)
axi_dds_legs$haplotype <- relevel(axi_dds_legs$haplotype, ref = "B1") 
axi_dds_legs <- DESeq(axi_dds_legs)
axi_res_legs <- results(axi_dds_legs, contrast = c("haplotype", "A", "B1"), alpha = 0.05)

bmab <- sapply(levels(axi_dds_legs$haplotype), function(lvl) rowMeans(counts(axi_dds_legs, normalized = TRUE)[, axi_dds_legs$haplotype == lvl]))
bmab <- bmab[rownames(axi_dds_legs), ]
axi_res_legs_df <- cbind(Orthogroup = rownames(axi_res_legs), bmab, as.data.frame(axi_res_legs))
axi_res_legs_df$padj[!is.na(axi_res_legs_df$pvalue) & axi_res_legs_df$pvalue == 1] <- 1 # Ensure genes with pvalue = 1 are not treated as false positives

axi_res_legs_df$dominance<-"Nondominant"
axi_res_legs_df$dominance[axi_res_legs_df$padj<0.05&
                            axi_res_legs_df$log2FoldChange > 1]<-"A_dominant"
axi_res_legs_df$dominance[axi_res_legs_df$padj<0.05&
                            axi_res_legs_df$log2FoldChange < -1]<-"B_dominant"

dim(axi_res_legs) ## 11952     
sum(axi_res_legs$padj <= 0.05, na.rm = TRUE) ## 442
table(axi_res_legs_df$dominance) ## 121          87       11744 

ggplot(axi_res_legs_df, aes(x = log2FoldChange, fill = dominance)) + geom_histogram(binwidth = 0.1)

ggplot(axi_res_legs_df, aes(x = log2FoldChange, y = -log10(padj), color = dominance)) +
  geom_point(data = subset(axi_res_legs_df, dominance == "Nondominant"),
             color = "grey80", alpha = 0.5, size = 1) +
  geom_point(data = subset(axi_res_legs_df, dominance != "Nondominant"),
             size = 2) +
  geom_vline(xintercept = c(-1, 0, 1), linetype = c("dashed", "solid", "dashed"), linewidth = 0.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.5) +
  scale_color_manual(values = c("A_dominant" = "#2166ac", "B_dominant" = "#d6604d")) +
  scale_x_continuous(breaks = seq(-6, 6, 1), expand = expansion(add = 0.25)) +
  labs(title = "Subgenome expression bias in AXI leg",
       x = expression(Log[2] * "fold change"),
       y = expression(-Log[10] * "(padj)")) +
  coord_cartesian(clip = "off") +
  theme_classic()


##========= 2. Offset / Prior counts approach ============

axi_dds_legs <- DESeqDataSetFromMatrix(axi_counts_matrix_legs, 
                                       axi_col_data_legs, 
                                       design = ~ sample_id + haplotype)
# After creating dds but BEFORE running DESeq()
axi_dds_legs <- DESeqDataSetFromMatrix(axi_counts_matrix_legs, 
                                       axi_col_data_legs, 
                                       design = ~ sample_id + haplotype)

# Build a normalization factor matrix (genes x samples)
# A haplotype samples get factor 1, B haplotype samples get factor 0.5
# (because B has half the dosage, so we scale up its counts by 2)
norm_factors <- matrix(1, 
                       nrow = nrow(axi_dds_legs), 
                       ncol = ncol(axi_dds_legs),
                       dimnames = list(rownames(axi_dds_legs), colnames(axi_dds_legs)))

# Scale A samples up by 2x (equivalent to expecting 1:2 A:B under null)
b_samples <- axi_col_data_legs$haplotype == "B"
norm_factors[, !b_samples] <- 0.5  # A samples get 0.5, B samples stay at 1


normalizationFactors(axi_dds_legs) <- norm_factors
axi_dds_legs$haplotype <- relevel(axi_dds_legs$haplotype, ref = "B1")
axi_dds_legs <- DESeq(axi_dds_legs)

axi_res_legs <- results(axi_dds_legs, contrast = c("haplotype", "A", "B1"), alpha = 0.05)
bmab <- sapply(levels(axi_dds_legs$haplotype), function(lvl) rowMeans(counts(axi_dds_legs, normalized = TRUE)[, axi_dds_legs$haplotype == lvl]))
bmab <- bmab[rownames(axi_res_legs), ]
axi_res_legs_df <- cbind(Orthogroup = rownames(axi_res_legs), bmab, as.data.frame(axi_res_legs))
axi_res_legs_df$padj[!is.na(axi_res_legs_df$pvalue) & axi_res_legs_df$pvalue == 1] <- 1 # Ensure genes with pvalue = 1 are not treated as false positives

axi_res_legs_df$dominance <- "Nondominant"
axi_res_legs_df$dominance[axi_res_legs_df$padj < 0.05 &
                            axi_res_legs_df$log2FoldChange > 1] <- "A_dominant"
axi_res_legs_df$dominance[axi_res_legs_df$padj < 0.05 &
                            axi_res_legs_df$log2FoldChange < -1] <- "B_dominant"

dim(axi_res_legs) ## 10817     
sum(axi_res_legs$padj <= 0.05, na.rm = TRUE) ## 796
table(axi_res_legs_df$dominance) ## 242         554       11156 

ggplot(axi_res_legs_df, aes(x = log2FoldChange, fill = dominance)) + geom_histogram(binwidth = 0.1)


ggplot(axi_res_legs_df, aes(x = log2FoldChange, y = -log10(padj), color = dominance)) +
  geom_point(data = subset(axi_res_legs_df, dominance == "Nondominant"),
             color = "grey80", alpha = 0.5, size = 1) +
  geom_point(data = subset(axi_res_legs_df, dominance != "Nondominant"),
             size = 2) +
  geom_vline(xintercept = c(-0.5, 0, 0.5), linetype = c("dashed", "solid", "dashed"), linewidth = 0.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.5) +
  scale_color_manual(values = c("A_dominant" = "#2166ac", "B_dominant" = "#d6604d")) +
  scale_x_continuous(breaks = seq(-6, 6, 1), expand = expansion(add = 0.25)) +
  labs(title = "Subgenome expression bias in AXI leg",
       x = expression(Log[2] * "fold change"),
       y = expression(-Log[10] * "(padj)")) +
  coord_cartesian(clip = "off") +
  theme_classic()



##======= 3. DESeq2 with lfcthreshold = 1, min counts = 10 ==========

axi_dds_legs <- DESeqDataSetFromMatrix(axi_counts_matrix_legs, 
                                       axi_col_data_legs, 
                                       design = ~ sample_id + haplotype)
axi_dds_legs$haplotype <- relevel(axi_dds_legs$haplotype, ref = "A") 

# filter low counts - Keep genes with >=10 counts in at least 4 samples
keep <- rowSums(counts(axi_dds_legs) >= 10) >= 4
axi_dds_legs <- axi_dds_legs[keep, ]
cat("Genes retained:", nrow(axi_dds_legs), "\n")

axi_dds_legs <- DESeq(axi_dds_legs)
axi_res_legs_2 <- results(axi_dds_legs, contrast = c("haplotype", "B1", "A"), alpha = 0.05,
                          lfcThreshold = 1, altHypothesis = "greaterAbs")

bmab <- sapply(levels(axi_dds_legs$haplotype), function(lvl) rowMeans(counts(axi_dds_legs, normalized = TRUE)[, axi_dds_legs$haplotype == lvl]))
bmab <- bmab[rownames(axi_res_legs_2), ]
axi_res_legs_2_df <- cbind(Orthogroup = rownames(axi_res_legs_2), bmab, as.data.frame(axi_res_legs_2))
axi_res_legs_2_df$padj[!is.na(axi_res_legs_2_df$pvalue) & axi_res_legs_2_df$pvalue == 1] <- 1 # Ensure genes with pvalue = 1 are not treated as false positives

axi_res_legs_2_df$dominance<-"Nondominant"
axi_res_legs_2_df$dominance[axi_res_legs_2_df$padj<0.05&
                              axi_res_legs_2_df$log2FoldChange > 1]<-"B_dominant"
axi_res_legs_2_df$dominance[axi_res_legs_2_df$padj<0.05& 
                              axi_res_legs_2_df$log2FoldChange < -1]<-"A_dominant"

dim(axi_res_legs_2_df) ## 4985   
sum(axi_res_legs_2_df$padj <= 0.05, na.rm = TRUE) ## 25
table(axi_res_legs_2_df$dominance) ##   11          14        4960 

ggplot(axi_res_legs_2_df, aes(x = log2FoldChange, fill = dominance)) + geom_histogram(binwidth = 0.1)

ggplot(axi_res_legs_2_df, aes(x = log2FoldChange, y = -log10(padj), color = dominance)) +
  geom_point(data = subset(axi_res_legs_2_df, dominance == "Nondominant"),
             color = "grey80", alpha = 0.5, size = 1) +
  geom_point(data = subset(axi_res_legs_2_df, dominance != "Nondominant"),
             size = 2) +
  geom_vline(xintercept = c(-1, 0, 1), linetype = c("dashed", "solid", "dashed"), linewidth = 0.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.5) +
  scale_color_manual(values = c("A_dominant" = "#2166ac", "B_dominant" = "#d6604d")) +
  scale_x_continuous(breaks = seq(-6, 6, 1), expand = expansion(add = 0.25)) +
  labs(title = "Subgenome expression bias in AXI leg",
       x = expression(Log[2] * "fold change"),
       y = expression(-Log[10] * "(padj)")) +
  coord_cartesian(clip = "off") +
  theme_classic()










# DESeq2 1:1 model (AB or AAA genomes) --------------------------------------------------------


run_deseq2_1v1_model <- function(counts_matrix, col_data, hap_ref, hap_test, 
                                 design_formula, output_prefix = NULL, 
                                 output_dir = "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/3_deseq2_lineage_specific_orthologs/") {
  
  dds <- DESeqDataSetFromMatrix(counts_matrix, col_data, design = as.formula(design_formula))
  dds$haplotype <- relevel(dds$haplotype, ref = hap_ref)
  dds <- DESeq(dds)
  
  res <- results(dds, contrast = c("haplotype", hap_test, hap_ref), alpha = 0.05)
  
  # Per-haplotype mean normalized counts (bmab)
  bmab <- sapply(levels(dds$haplotype), function(lvl)
    rowMeans(counts(dds, normalized = TRUE)[, dds$haplotype == lvl]))
  bmab <- bmab[rownames(dds), ]
  colnames(bmab) <- paste0("mean_norm_", colnames(bmab))
  
  res_df <- cbind(
    Orthogroup = rownames(res),
    bmab,
    as.data.frame(res)
  )
  
  res_df$padj[!is.na(res_df$pvalue) & res_df$pvalue == 1] <- 1
  res_df$dominance <- "Nondominant"
  res_df$dominance[res_df$padj <= 0.05 & res_df$log2FoldChange >  1] <- paste0(hap_test, "_dominant")
  res_df$dominance[res_df$padj <= 0.05 & res_df$log2FoldChange < -1] <- paste0(hap_ref,  "_dominant")
  
  # Summary stats
  total        <- nrow(res_df)
  n_test_dom   <- sum(res_df$dominance == paste0(hap_test, "_dominant"), na.rm = TRUE)
  n_ref_dom    <- sum(res_df$dominance == paste0(hap_ref,  "_dominant"), na.rm = TRUE)
  n_sig        <- sum(res_df$padj <= 0.05, na.rm = TRUE)
  pct_test_dom <- round(n_test_dom / total * 100, 2)
  pct_ref_dom  <- round(n_ref_dom  / total * 100, 2)
  pct_sig      <- round(n_sig      / total * 100, 2)
  
  cat("Total genes:", total, "\n")
  cat("padj <= 0.05:", n_sig, "(", pct_sig, "%)\n")
  cat(hap_test, "dominant:", n_test_dom, "(", pct_test_dom, "% of total)\n")
  cat(hap_ref,  "dominant:", n_ref_dom,  "(", pct_ref_dom,  "% of total)\n")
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


# Run on AXI_PG and AXX

axi_PG_deseq2_legs <- run_deseq2_1v1_model(
  axi_PG_counts_matrix_legs, axi_PG_col_data_legs,
  hap_ref = "B1", hap_test = "A",
  design_formula = "~ sample_id + haplotype",
  output_prefix = "axi_PG_legs"
)

axi_PG_deseq2_ovary <- run_deseq2_1v1_model(
  axi_PG_counts_matrix_ovary, axi_PG_col_data_ovary,
  hap_ref = "B1", hap_test = "A",
  design_formula = "~ sample_id + haplotype",
  output_prefix = "axi_PG_ovary"
)

axx_TA_deseq2_legs <- run_deseq2_1v1_model(
  axx_TA_sub_legs$counts, axx_TA_sub_legs$coldata,
  hap_ref = "A3", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix = "axx_TA_legs"
)

axx_TA_deseq2_ovary <- run_deseq2_1v1_model(
  axx_TA_sub_ovary$counts, axx_TA_sub_ovary$coldata,
  hap_ref = "A3", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix = "axx_TA_ovary"
)

axx_AB_deseq2_legs <- run_deseq2_1v1_model(
  axx_AB_sub_legs$counts, axx_AB_sub_legs$coldata,
  hap_ref = "A3", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix = "axx_AB_legs"
)

axx_AB_deseq2_ovary <- run_deseq2_1v1_model(
  axx_AB_sub_ovary$counts, axx_AB_sub_ovary$coldata,
  hap_ref = "A3", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix = "axx_AB_ovary"
)

axx_WB_deseq2_legs <- run_deseq2_1v1_model(
  axx_WB_sub_legs$counts, axx_WB_sub_legs$coldata,
  hap_ref = "A3", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix = "axx_WB_legs"
)

axx_WB_deseq2_ovary <- run_deseq2_1v1_model(
  axx_WB_sub_ovary$counts, axx_WB_sub_ovary$coldata,
  hap_ref = "A3", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix = "axx_WB_ovary"
)



# DESeq2 2:1 model (AAB genomes) ------------------------------------------

run_deseq2_2v1_AAB_model <- function(counts_matrix, col_data, hap_ref, hap_test,
                                 design_formula, output_prefix = NULL,
                                 output_dir = "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/3_deseq2_lineage_specific_orthologs/") {
  
  dds <- DESeqDataSetFromMatrix(counts_matrix, col_data, design = as.formula(design_formula))
  dds$haplotype <- relevel(dds$haplotype, ref = hap_ref)
  
  # Ploidy normalization via normalizationFactors
  # A = diploid (AA), B = haploid, so under null expect 2:1 A:B raw counts
  # Setting B norm factor to 0.5 scales B effective library up by 2x
  # making 2:1 raw ratio the new baseline of equal per-copy expression
  norm_factors <- matrix(1,
                         nrow = nrow(dds),
                         ncol = ncol(dds),
                         dimnames = list(rownames(dds), colnames(dds)))
  b_samples <- col_data$haplotype == hap_ref  # B is the reference (haploid)
  norm_factors[, b_samples] <- 0.5 # dividing B's effective library size by 2
  normalizationFactors(dds) <- norm_factors
  
  dds <- DESeq(dds)
  res <- results(dds, contrast = c("haplotype", hap_test, hap_ref), alpha = 0.05)
  
  bmab <- sapply(levels(dds$haplotype), function(lvl)
    rowMeans(counts(dds, normalized = TRUE)[, dds$haplotype == lvl]))
  bmab <- bmab[rownames(dds), ]
  colnames(bmab) <- paste0("mean_norm_", colnames(bmab))
  
  res_df <- cbind(
    Orthogroup = rownames(res),
    bmab,
    as.data.frame(res)
  )
  
  res_df$padj[!is.na(res_df$pvalue) & res_df$pvalue == 1] <- 1
  res_df$dominance <- "Nondominant"
  res_df$dominance[res_df$padj <= 0.05 & res_df$log2FoldChange >  1] <- paste0(hap_test, "_dominant")
  res_df$dominance[res_df$padj <= 0.05 & res_df$log2FoldChange < -1] <- paste0(hap_ref,  "_dominant")
  
  # Summary stats
  total        <- nrow(res_df)
  n_test_dom   <- sum(res_df$dominance == paste0(hap_test, "_dominant"), na.rm = TRUE)
  n_ref_dom    <- sum(res_df$dominance == paste0(hap_ref,  "_dominant"), na.rm = TRUE)
  n_sig        <- sum(res_df$padj <= 0.05, na.rm = TRUE)
  pct_test_dom <- round(n_test_dom / total * 100, 2)
  pct_ref_dom  <- round(n_ref_dom  / total * 100, 2)
  pct_sig      <- round(n_sig      / total * 100, 2)
  
  cat("Total genes:", total, "\n")
  cat("padj <= 0.05:", n_sig, "(", pct_sig, "%)\n")
  cat(hap_test, "dominant:", n_test_dom, "(", pct_test_dom, "% of total)\n")
  cat(hap_ref,  "dominant:", n_ref_dom,  "(", pct_ref_dom,  "% of total)\n")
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

# AXG

axg_deseq2_legs <- run_deseq2_2v1_AAB_model(
  axg_counts_matrix_legs, axg_col_data_legs,
  hap_ref = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix = "axg_AB_legs"
)

axg_deseq2_ovary <- run_deseq2_2v1_AAB_model(
  axg_counts_matrix_ovary, axg_col_data_ovary,
  hap_ref = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix = "axg_AB_ovary"
)


# AXP - MK

axp_MK_deseq2_legs <- run_deseq2_2v1_AAB_model(
  axp_MK_sub_legs$counts, axp_MK_sub_legs$coldata,
  hap_ref = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axp_MK_legs"
)

axp_MK_deseq2_ovary <- run_deseq2_2v1_AAB_model(
  axp_MK_sub_ovary$counts, axp_MK_sub_ovary$coldata,
  hap_ref = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axp_MK_ovary"
)

# AXP - WB

axp_WB_deseq2_legs <- run_deseq2_2v1_AAB_model(
  axp_WB_sub_legs$counts, axp_WB_sub_legs$coldata,
  hap_ref = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axp_WB_legs"
)

axp_WB_deseq2_ovary <- run_deseq2_2v1_AAB_model(
  axp_WB_sub_ovary$counts, axp_WB_sub_ovary$coldata,
  hap_ref = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axp_WB_ovary"
)



# DESeq2 1:2 model (ABB genome) -----------------------------------------------------------------


run_deseq2_1v2_ABB_model <- function(counts_matrix, col_data, hap_ref, hap_test,
                                 design_formula, output_prefix = NULL,
                                 output_dir = "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/acanthoxyla_expr/3_deseq2_lineage_specific_orthologs/") {
  
  dds <- DESeqDataSetFromMatrix(counts_matrix, col_data, design = as.formula(design_formula))
  dds$haplotype <- relevel(dds$haplotype, ref = hap_ref)
  
  # Ploidy normalization for ABB 
  # B = diploid (BB, 2 copies), A = haploid (1 copy)
  # Under null expect raw B:A = 2:1
  # Set A samples to 0.5 so 2:1 B:A ratio becomes per-copy baseline
  norm_factors <- matrix(1,
                         nrow = nrow(dds),
                         ncol = ncol(dds),
                         dimnames = list(rownames(dds), colnames(dds)))
  a_samples <- col_data$haplotype == hap_test  # A is the haploid test haplotype
  norm_factors[, a_samples] <- 0.5 # dividing A's effective library size by 2
  normalizationFactors(dds) <- norm_factors
  
  dds <- DESeq(dds, fitType = "local")
  res <- results(dds, contrast = c("haplotype", hap_test, hap_ref), alpha = 0.05)
  
  # Per-haplotype mean normalized counts (ploidy-corrected)
  bmab <- sapply(levels(dds$haplotype), function(lvl)
    rowMeans(counts(dds, normalized = TRUE)[, dds$haplotype == lvl]))
  bmab <- bmab[rownames(dds), ]
  colnames(bmab) <- paste0("mean_norm_", colnames(bmab))
  
  res_df <- cbind(
    Orthogroup = rownames(res),
    bmab,
    as.data.frame(res)
  )
  
  res_df$padj[!is.na(res_df$pvalue) & res_df$pvalue == 1] <- 1
  res_df$dominance <- "Nondominant"
  res_df$dominance[res_df$padj <= 0.05 & res_df$log2FoldChange >  1] <- paste0(hap_test, "_dominant")
  res_df$dominance[res_df$padj <= 0.05 & res_df$log2FoldChange < -1] <- paste0(hap_ref,  "_dominant")
  
  # Summary stats
  total        <- nrow(res_df)
  n_test_dom   <- sum(res_df$dominance == paste0(hap_test, "_dominant"), na.rm = TRUE)
  n_ref_dom    <- sum(res_df$dominance == paste0(hap_ref,  "_dominant"), na.rm = TRUE)
  n_sig        <- sum(res_df$padj <= 0.05, na.rm = TRUE)
  pct_test_dom <- round(n_test_dom / total * 100, 2)
  pct_ref_dom  <- round(n_ref_dom  / total * 100, 2)
  pct_sig      <- round(n_sig      / total * 100, 2)
  
  cat("Total genes:", total, "\n")
  cat("padj < 0.05:", n_sig, "(", pct_sig, "%)\n")
  cat(hap_test, "dominant:", n_test_dom, "(", pct_test_dom, "% of total)\n")
  cat(hap_ref,  "dominant:", n_ref_dom,  "(", pct_ref_dom,  "% of total)\n")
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

axi_WB_deseq2_legs <- run_deseq2_1v2_ABB_model(
  axi_WB_counts_matrix_legs, axi_WB_col_data_legs,
  hap_ref = "B1", hap_test = "A",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axi_WB_legs"
)

axi_WB_deseq2_ovary <- run_deseq2_1v2_ABB_model(
  axi_WB_counts_matrix_ovary, axi_WB_col_data_ovary,
  hap_ref = "B1", hap_test = "A",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axi_WB_ovary"
)


# Plot log2FC histogram with expected dosage ---------------------------------------------------


# Define null expectation per lineage 
# AAB (2:1): null LFC = 0 after correction (correction shifts 2:1 to 0)
# AB  (1:1): null LFC = 0
# ABB (1:2): null LFC = 0 after correction
# All should be centred at 0 after correction - but we add expected
# uncorrected line to show what it would look like without correction

null_lfc <- list(
  axg_deseq2_legs     = 0, axg_deseq2_ovary     = 0,  # AAB corrected
  axp_MK_deseq2_legs  = 0, axp_MK_deseq2_ovary  = 0,  # AAB corrected
  axp_WB_deseq2_legs  = 0, axp_WB_deseq2_ovary  = 0,  # AAB corrected
  axi_PG_deseq2_legs  = 0, axi_PG_deseq2_ovary  = 0,  # AB  1:1
  axi_WB_deseq2_legs  = 0, axi_WB_deseq2_ovary  = 0,  # ABB corrected
  axx_TA_deseq2_legs  = 0, axx_TA_deseq2_ovary  = 0,  # AA  1:1
  axx_AB_deseq2_legs  = 0, axx_AB_deseq2_ovary  = 0,  # AA  1:1
  axx_WB_deseq2_legs  = 0, axx_WB_deseq2_ovary  = 0   # AA  1:1
)

model_type <- list(
  axg_deseq2_legs     = "AAB (2:1)", axg_deseq2_ovary     = "AAB (2:1)",
  axp_MK_deseq2_legs  = "AAB (2:1)", axp_MK_deseq2_ovary  = "AAB (2:1)",
  axp_WB_deseq2_legs  = "AAB (2:1)", axp_WB_deseq2_ovary  = "AAB (2:1)",
  axi_PG_deseq2_legs  = "AB (1:1)",  axi_PG_deseq2_ovary  = "AB (1:1)",
  axi_WB_deseq2_legs  = "ABB (1:2)", axi_WB_deseq2_ovary  = "ABB (1:2)",
  axx_TA_deseq2_legs  = "AA (1:1)",  axx_TA_deseq2_ovary  = "AA (1:1)",
  axx_AB_deseq2_legs  = "AA (1:1)",  axx_AB_deseq2_ovary  = "AA (1:1)",
  axx_WB_deseq2_legs  = "AA (1:1)",  axx_WB_deseq2_ovary  = "AA (1:1)"
)

# Plot function
plot_lfc_hist <- function(deseq2_obj, name, null_lfc, model) {
  
  df <- deseq2_obj$res_df %>%
    filter(!is.na(log2FoldChange))
  
  n_total    <- nrow(df)
  n_sig      <- sum(df$padj <= 0.05, na.rm = TRUE)
  med_lfc    <- round(median(df$log2FoldChange, na.rm = TRUE), 3)
  
  # Dominance counts
  dom_table  <- table(df$dominance)
  
  # Label
  subtitle <- paste0(
    "n = ", n_total, " | sig (padj≤0.05) = ", n_sig,
    " | median LFC = ", med_lfc,
    "\n", paste(names(dom_table), dom_table, sep = ": ", collapse = " | ")
  )
  
  ggplot(df, aes(x = log2FoldChange)) +
    geom_histogram(binwidth = 0.1, fill = "grey70", colour = "black", linewidth = 0.2) +
    geom_vline(xintercept = null_lfc, linetype = "dashed", colour = "red",    linewidth = 0.8) +
    geom_vline(xintercept =  1,       linetype = "dashed", colour = "#4A7BB7", linewidth = 0.6) +
    geom_vline(xintercept = -1,       linetype = "dashed", colour = "#D76C6C", linewidth = 0.6) +
    annotate("text", x = null_lfc, y = Inf, label = "null",      vjust = 2, colour = "red",     size = 3) +
    annotate("text", x =  1,       y = Inf, label = "A dom",     vjust = 2, colour = "#4A7BB7", size = 3) +
    annotate("text", x = -1,       y = Inf, label = "B dom",     vjust = 2, colour = "#D76C6C", size = 3) +
    labs(
      title    = gsub("_deseq2_", " ", name),
      subtitle = subtitle,
      x        = "log2FoldChange (A vs B, dosage-corrected)",
      y        = "Number of orthologous genes",
      caption  = paste("Model:", model)
    ) +
    theme_classic(base_size = 11) +
    theme(plot.subtitle = element_text(size = 8))
}

# Generate all plots
deseq2_names <- ls(pattern = "_deseq2_")
deseq2_names <- deseq2_names[sapply(deseq2_names, function(name) is.list(get(name)))]
deseq2_names

lfc_plots <- lapply(deseq2_names, function(name) {
  obj  <- get(name)
  plot_lfc_hist(obj, name, null_lfc[[name]], model_type[[name]])
})
names(lfc_plots) <- deseq2_names

# View histogram plots
lfc_plots$axg_deseq2_legs
lfc_plots$axg_deseq2_ovary
lfc_plots$axp_MK_deseq2_legs
lfc_plots$axp_MK_deseq2_ovary
lfc_plots$axp_WB_deseq2_legs
lfc_plots$axp_WB_deseq2_ovary

lfc_plots$axi_PG_deseq2_legs
lfc_plots$axi_PG_deseq2_ovary

lfc_plots$axi_WB_deseq2_legs
lfc_plots$axi_WB_deseq2_ovary

lfc_plots$axx_TA_deseq2_legs
lfc_plots$axx_TA_deseq2_ovary
lfc_plots$axx_AB_deseq2_legs
lfc_plots$axx_AB_deseq2_ovary
lfc_plots$axx_WB_deseq2_legs
lfc_plots$axx_WB_deseq2_ovary


# Combined panels by lineage
library(patchwork)

wrap_plots(lfc_plots$axg_deseq2_legs,     lfc_plots$axg_deseq2_ovary,     ncol = 2) + plot_annotation(title = "AXG")
wrap_plots(lfc_plots$axp_MK_deseq2_legs,  lfc_plots$axp_MK_deseq2_ovary,
           lfc_plots$axp_WB_deseq2_legs,  lfc_plots$axp_WB_deseq2_ovary,  ncol = 2) + plot_annotation(title = "AXP")
wrap_plots(lfc_plots$axi_PG_deseq2_legs,  lfc_plots$axi_PG_deseq2_ovary,
           lfc_plots$axi_WB_deseq2_legs,  lfc_plots$axi_WB_deseq2_ovary,  ncol = 2) + plot_annotation(title = "AXI")
wrap_plots(lfc_plots$axx_TA_deseq2_legs,  lfc_plots$axx_TA_deseq2_ovary,
           lfc_plots$axx_AB_deseq2_legs,  lfc_plots$axx_AB_deseq2_ovary,
           lfc_plots$axx_WB_deseq2_legs,  lfc_plots$axx_WB_deseq2_ovary,  ncol = 2) + plot_annotation(title = "AXX")



# Quantify empirical offsets from raw counts ----------------------------------

# For each lineage, calculate observed A:B ratio from count matrix
# This is the empirical dosage after EAGLE-RC

get_obs_ratio <- function(counts_matrix, col_data, hap_test, hap_ref) {
  
  sample_ids <- unique(col_data$sample_id)
  
  ratios <- sapply(sample_ids, function(sid) {
    a_col <- paste0(sid, "_", hap_test)
    b_col <- paste0(sid, "_", hap_ref)
    if (a_col %in% colnames(counts_matrix) & b_col %in% colnames(counts_matrix)) {
      sum(counts_matrix[, a_col]) / sum(counts_matrix[, b_col])
    } else NA
  })
  
  cat("Per-sample A:B ratios:\n")
  print(round(ratios, 3))
  cat("Mean ratio:  ", round(mean(ratios,   na.rm = TRUE), 3), "\n")
  cat("Median ratio:", round(median(ratios, na.rm = TRUE), 3), "\n")
  
  # Use median as more robust estimate
  median_ratio <- median(ratios, na.rm = TRUE)
  cat("Using median. Suggested norm factor for", hap_ref, ":", round(1/median_ratio, 3), "\n")
  
  median_ratio
}

# Get empirical ratios for each lineage
## legs:
axg_obs_ratio_legs <- get_obs_ratio(axg_counts_matrix_legs, axg_col_data_legs, "A1", "B")
axp_MK_obs_ratio_legs <- get_obs_ratio(axp_MK_sub_legs$counts, axp_MK_sub_legs$coldata, "A1", "B")
axp_WB_obs_ratio_legs <- get_obs_ratio(axp_WB_sub_legs$counts, axp_WB_sub_legs$coldata, "A1", "B")
axi_WB_obs_ratio_legs <- get_obs_ratio(axi_WB_counts_matrix_legs, axi_WB_col_data_legs, "A", "B1")
axi_PG_obs_ratio_legs <- get_obs_ratio(axi_PG_counts_matrix_legs, axi_PG_col_data_legs, "A", "B1")

## ovary:
axg_obs_ratio_ovary <- get_obs_ratio(axg_counts_matrix_ovary, axg_col_data_ovary, "A1", "B")
axp_MK_obs_ratio_ovary <- get_obs_ratio(axp_MK_sub_ovary$counts, axp_MK_sub_ovary$coldata, "A1", "B")
axp_WB_obs_ratio_ovary <- get_obs_ratio(axp_WB_sub_ovary$counts, axp_WB_sub_ovary$coldata, "A1", "B")
axi_WB_obs_ratio_ovary <- get_obs_ratio(axi_WB_counts_matrix_ovary, axi_WB_col_data_ovary, "A", "B1")
axi_PG_obs_ratio_ovary <- get_obs_ratio(axi_PG_counts_matrix_ovary, axi_PG_col_data_ovary, "A", "B1")


obs_ratio_summary <- data.frame(
  lineage       = c("AXG", "AXP_MK", "AXP_WB", "AXI_WB", "AXI_PG"),
  ploidy        = c("AAB", "AAB", "AAB", "ABB", "AB"),
  theoretical   = c(2.0, 2.0, 2.0, 0.5, 1),
  obs_ratio_legs  = c(axg_obs_ratio_legs, axp_MK_obs_ratio_legs,
                      axp_WB_obs_ratio_legs, axi_WB_obs_ratio_legs, axi_PG_obs_ratio_legs),
  obs_ratio_ovary = c(axg_obs_ratio_ovary, axp_MK_obs_ratio_ovary,
                      axp_WB_obs_ratio_ovary, axi_WB_obs_ratio_ovary, axi_PG_obs_ratio_ovary)
) %>%
  mutate(
    norm_factor_legs  = round(1 / obs_ratio_legs,  3),
    norm_factor_ovary = round(1 / obs_ratio_ovary, 3)
  )

print(obs_ratio_summary)
write.csv(obs_ratio_summary,
          file.path("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_empirical_ratio_from_counts",
                    "observed_AB_ratio_summary.csv"),
          row.names = FALSE)

# DESeq2 with empirical factors from counts --------------------


run_deseq2_empirical <- function(counts_matrix, col_data, hap_ref, hap_test,
                                 design_formula, norm_factor, norm_haplotype,
                                 output_prefix = NULL,
                                 output_dir    = "deseq2_empirical_ratio_from_counts") {
  
  dds <- DESeqDataSetFromMatrix(counts_matrix, col_data, design = as.formula(design_formula))
  dds$haplotype <- relevel(dds$haplotype, ref = hap_ref)
  
  # Standard pre-filter before DESeq()
  keep <- rowSums(counts(dds)) >= 10
  cat("Genes before filter:", nrow(dds), "\n")
  dds <- dds[keep, ]
  cat("Genes after filter: ", nrow(dds), "\n")
  
  # Apply norm factor to specified haplotype AFTER filtering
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

# AXG: apply norm_factor to B (haploid ref)
axg_deseq2_legs <- run_deseq2_empirical(
  axg_counts_matrix_legs, axg_col_data_legs, hap_ref = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype", 
  norm_factor    = 0.882, norm_haplotype = "B",
  output_prefix  = "axg_legs"
)

axg_deseq2_ovary <- run_deseq2_empirical(
  axg_counts_matrix_ovary, axg_col_data_ovary, hap_ref = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype", 
  norm_factor    = 0.894, norm_haplotype = "B",
  output_prefix  = "axg_ovary"
)

# AXP_MK: apply norm_factor to B (haploid ref)
axp_MK_deseq2_legs <- run_deseq2_empirical(
  axp_MK_sub_legs$counts, axp_MK_sub_legs$coldata,
  hap_ref = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  norm_factor    = 0.926, norm_haplotype = "B",
  output_prefix  = "axp_MK_legs"
)

axp_MK_deseq2_ovary <- run_deseq2_empirical(
  axp_MK_sub_ovary$counts, axp_MK_sub_ovary$coldata,
  hap_ref = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  norm_factor    = 0.923, norm_haplotype = "B",
  output_prefix  = "axp_MK_ovary"
)

# AXP_WB: apply norm_factor to B (haploid ref)

axp_WB_deseq2_legs <- run_deseq2_empirical(
  axp_WB_sub_legs$counts, axp_WB_sub_legs$coldata,
  hap_ref = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  norm_factor    = 0.892, norm_haplotype = "B",
  output_prefix  = "axp_WB_legs"
)

axp_WB_deseq2_ovary <- run_deseq2_empirical(
  axp_WB_sub_ovary$counts, axp_WB_sub_ovary$coldata,
  hap_ref = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  norm_factor    = 0.901, norm_haplotype = "B",
  output_prefix  = "axp_WB_ovary"
)

# AXI_WB: apply norm_factor to scale up B
axi_WB_deseq2_legs <- run_deseq2_empirical(
  axi_WB_counts_matrix_legs, axi_WB_col_data_legs, hap_ref = "B1", hap_test = "A",
  design_formula = "~ sample_id + haplotype",
  norm_factor    = 0.848, norm_haplotype = "B1",
  output_prefix  = "axi_WB_legs"
)

axi_WB_deseq2_ovary <- run_deseq2_empirical(
  axi_WB_counts_matrix_ovary, axi_WB_col_data_ovary, hap_ref = "B1", hap_test = "A",
  design_formula = "~ sample_id + haplotype",
  norm_factor    = 0.897, norm_haplotype = "B1",
  output_prefix  = "axi_WB_ovary"
)

# AXI_PG : apply norm_factor to scale up B
axi_PG_deseq2_legs <- run_deseq2_empirical(
  axi_PG_counts_matrix_legs, axi_PG_col_data_legs, hap_ref = "B1", hap_test = "A",
  design_formula = "~ sample_id + haplotype",
  norm_factor    = 0.86, norm_haplotype = "B1",
  output_prefix  = "axi_PG_legs"
)

axi_PG_deseq2_ovary <- run_deseq2_empirical(
  axi_PG_counts_matrix_ovary, axi_PG_col_data_ovary, hap_ref = "B1", hap_test = "A",
  design_formula = "~ sample_id + haplotype",
  norm_factor    = 0.896, norm_haplotype = "B1",
  output_prefix  = "axi_PG_ovary"
)


# Plot log2FC

plot_lfc_hist_v2 <- function(deseq2_obj, name, model) {
  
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

lfc_plots_v2 <- lapply(deseq2_names, function(name) {
  obj   <- get(name)
  model <- model_type[[name]]
  plot_lfc_hist_v2(obj, name, model)
})
names(lfc_plots_v2) <- deseq2_names

lfc_plots_v2$axg_deseq2_legs    
lfc_plots_v2$axg_deseq2_ovary

lfc_plots_v2$axp_MK_deseq2_legs 
lfc_plots_v2$axp_MK_deseq2_ovary

lfc_plots_v2$axp_WB_deseq2_legs 
lfc_plots_v2$axp_WB_deseq2_ovary

lfc_plots_v2$axi_WB_deseq2_legs 
lfc_plots_v2$axi_WB_deseq2_ovary

lfc_plots_v2$axi_PG_deseq2_legs 
lfc_plots_v2$axi_PG_deseq2_ovary


# DESeq2 with empirical offsets from log2TPM plots ------------------------

# TPM-based offset calculator
tpm_offset <- function(median_log2tpm_test, median_log2tpm_ref) {
  # Convert log2TPM medians back to ratio
  ratio <- 2^(median_log2tpm_test - median_log2tpm_ref)
  norm_factor <- 1 / ratio
  cat("Median log2TPM test:", median_log2tpm_test, "\n")
  cat("Median log2TPM ref: ", median_log2tpm_ref,  "\n")
  cat("Ratio (test/ref):   ", round(ratio, 3),       "\n")
  cat("Norm factor for ref:", round(norm_factor, 3),  "\n")
  norm_factor
}

# Calculate norm factors from TPM medians

## AXG
axg_nf_legs  <- tpm_offset(median_log2tpm_test = 3.91, median_log2tpm_ref = 3.12)
axg_nf_ovary <- tpm_offset(median_log2tpm_test = 4.66, median_log2tpm_ref = 3.85)

## AXP_MK
axp_MK_nf_legs  <- tpm_offset(median_log2tpm_test = 3.99, median_log2tpm_ref = 3)
axp_MK_nf_ovary <- tpm_offset(median_log2tpm_test = 4.97, median_log2tpm_ref = 3.99)

## AXP_WB
axp_WB_nf_legs  <- tpm_offset(median_log2tpm_test = 3.75, median_log2tpm_ref = 2.73)
axp_WB_nf_ovary <- tpm_offset(median_log2tpm_test = 4.84, median_log2tpm_ref = 3.74)

## AXI_WB
axi_WB_nf_legs  <- tpm_offset(median_log2tpm_test = 4.01, median_log2tpm_ref = 3.16)
axi_WB_nf_ovary <- tpm_offset(median_log2tpm_test = 4.89, median_log2tpm_ref = 4.26)

## AXI_PG
axi_PG_nf_legs  <- tpm_offset(median_log2tpm_test = 3.98, median_log2tpm_ref = 2.99)
axi_PG_nf_ovary <- tpm_offset(median_log2tpm_test = 4.77, median_log2tpm_ref = 3.92)


# Run DESeq2 with norm factors

run_deseq2_empirical2 <- function(counts_matrix, col_data, hap_ref, hap_test,
                                 design_formula, norm_factor, norm_haplotype,
                                 output_prefix = NULL,
                                 output_dir    = "deseq2_empirical_ratio_from_log2TPM") {
  
  dds <- DESeqDataSetFromMatrix(counts_matrix, col_data, design = as.formula(design_formula))
  dds$haplotype <- relevel(dds$haplotype, ref = hap_ref)
  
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


# AXG: apply norm_factor to B (haploid ref)
axg_deseq2_legs <- run_deseq2_empirical2(
  axg_counts_matrix_legs, axg_col_data_legs, hap_ref = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype", 
  norm_factor    = 0.578, norm_haplotype = "B",
  output_prefix  = "axg_legs"
)

axg_deseq2_ovary <- run_deseq2_empirical2(
  axg_counts_matrix_ovary, axg_col_data_ovary, hap_ref = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype", 
  norm_factor    = 0.57, norm_haplotype = "B",
  output_prefix  = "axg_ovary"
)

# AXP_MK: apply norm_factor to B (haploid ref)
axp_MK_deseq2_legs <- run_deseq2_empirical2(
  axp_MK_sub_legs$counts, axp_MK_sub_legs$coldata,
  hap_ref = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  norm_factor    = 0.503, norm_haplotype = "B",
  output_prefix  = "axp_MK_legs"
)

axp_MK_deseq2_ovary <- run_deseq2_empirical2(
  axp_MK_sub_ovary$counts, axp_MK_sub_ovary$coldata,
  hap_ref = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  norm_factor    = 0.507, norm_haplotype = "B",
  output_prefix  = "axp_MK_ovary"
)

# AXP_WB: apply norm_factor to B (haploid ref)
axp_WB_deseq2_legs <- run_deseq2_empirical2(
  axp_WB_sub_legs$counts, axp_WB_sub_legs$coldata,
  hap_ref = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  norm_factor    = 0.493, norm_haplotype = "B",
  output_prefix  = "axp_WB_legs"
)

axp_WB_deseq2_ovary <- run_deseq2_empirical2(
  axp_WB_sub_ovary$counts, axp_WB_sub_ovary$coldata,
  hap_ref = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  norm_factor    = 0.467, norm_haplotype = "B",
  output_prefix  = "axp_WB_ovary"
)


# AXI_WB: apply norm_factor to B (haploid ref) to scale it down
axi_WB_deseq2_legs <- run_deseq2_empirical2(
  axp_WB_sub_legs$counts, axp_WB_sub_legs$coldata,
  hap_ref = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  norm_factor    = 0.555, norm_haplotype = "B",
  output_prefix  = "axi_WB_legs"
)

axi_WB_deseq2_ovary <- run_deseq2_empirical2(
  axp_WB_sub_ovary$counts, axp_WB_sub_ovary$coldata,
  hap_ref = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  norm_factor    = 0.646, norm_haplotype = "B",
  output_prefix  = "axi_WB_ovary"
)

# AXI_PG: apply norm_factor to A (haploid ref)

axi_PG_deseq2_legs <- run_deseq2_empirical2(
  axi_PG_counts_matrix_legs, axi_PG_col_data_legs,
  hap_ref  = "B1", hap_test = "A",
  design_formula = "~ sample_id + haplotype",
  norm_factor    = 0.503, norm_haplotype = "B",  # scale B down
  output_prefix  = "axi_PG_legs"
)

axi_PG_deseq2_ovary <- run_deseq2_empirical2(
  axi_PG_counts_matrix_ovary, axi_PG_col_data_ovary,
  hap_ref  = "B1", hap_test = "A",
  design_formula = "~ sample_id + haplotype",
  norm_factor    = 0.555, norm_haplotype = "B",  # scale B down
  output_prefix  = "axi_PG_ovary"
)


# PLOT

deseq2_names <- ls(pattern = "_deseq2_") %>%
  keep(~ !is.function(get(.x)))

model_type <- setNames(
  lapply(deseq2_names, function(name) {
    if      (grepl("axg|axp", name)) "AAB (2:1) - empirical norm"
    else if (grepl("axi_WB",  name)) "ABB (1:2) - empirical norm"
    else if (grepl("axi_PG",  name)) "AB (1:1) - empirical norm"
    else if (grepl("axx",     name)) "AA (1:1)"
    else                             "unknown"
  }),
  deseq2_names
)

lfc_plots_v2 <- lapply(deseq2_names, function(name) {
  obj   <- get(name)
  model <- model_type[[name]]
  plot_lfc_hist_v2(obj, name, model)
})
names(lfc_plots_v2) <- deseq2_names

out_dir <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_empirical_ratio_from_log2TPM/lfc_histograms"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

pdf(file.path(out_dir, "all_lfc_histograms.pdf"), width = 8, height = 5)
lapply(lfc_plots_v2, print)
dev.off()




# DESeq2 using default library sizes --------------------------------------

run_deseq2_default <- function(counts_matrix, col_data, hap_ref, hap_test,
                               design_formula, output_prefix = NULL,
                               output_dir = "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_default") {

  dds <- DESeqDataSetFromMatrix(counts_matrix, col_data, design = as.formula(design_formula))
  dds$haplotype <- relevel(dds$haplotype, ref = hap_ref)
  dds <- DESeq(dds)
  
  # Keeps only genes with at least 5 counts in at least as many samples as the smaller haplotype group
  keep <- rowSums(counts(dds) >= 5) >= min(table(col_data$haplotype))
  dds  <- dds[keep, ]
  cat("Genes retained after filtering:", nrow(dds), "\n")
  
  # Extract size factors per sample and summarise by haplotype
  sf <- sizeFactors(dds)
  sf_df <- data.frame(
    sample    = names(sf),
    size_factor = sf,
    haplotype = col_data[names(sf), "haplotype"]
  )
  sf_summary <- sf_df %>%
    group_by(haplotype) %>%
    summarise(
      n          = n(),
      median_sf  = median(size_factor),
      mean_sf    = mean(size_factor),
      min_sf     = min(size_factor),
      max_sf     = max(size_factor),
      .groups    = "drop"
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
    pct_ref_dominant  = pct_ref_dom
  )
  
  result <- list(dds = dds, res = res, res_df = res_df, bmab = bmab,
                 dominance_summary = dominance_summary,
                 size_factors      = sf_df,        # per-sample
                 sf_summary        = sf_summary)   # per-haplotype summary
  
  if (!is.null(output_prefix)) {
    dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
    saveRDS(result, file.path(output_dir, paste0(output_prefix, "_full.rds")))
    write.csv(res_df,            file.path(output_dir, paste0(output_prefix, "_res_df.csv")),  row.names = FALSE)
    write.csv(dominance_summary, file.path(output_dir, paste0(output_prefix, "_dominance_summary.csv")), row.names = FALSE)
    write.csv(sf_df,             file.path(output_dir, paste0(output_prefix, "_size_factors.csv")), row.names = FALSE)
    cat("Saved to", output_dir, "with prefix", output_prefix, "\n")
  }
  
  result
}
 

# AAB genomes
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

# ABB genome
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

# AB genome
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

# AA genome
axx_TA_deseq2_legs <- run_deseq2_default(
  axx_TA_sub_legs$counts, axx_TA_sub_legs$coldata,
  hap_ref = "A3", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axx_TA_legs"
)

axx_TA_deseq2_ovary <- run_deseq2_1v1_model(
  axx_TA_sub_ovary$counts, axx_TA_sub_ovary$coldata,
  hap_ref = "A3", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axx_TA_ovary"
)

axx_AB_deseq2_legs <- run_deseq2_default(
  axx_AB_sub_legs$counts, axx_AB_sub_legs$coldata,
  hap_ref = "A3", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axx_AB_legs"
)

axx_AB_deseq2_ovary <- run_deseq2_default(
  axx_AB_sub_ovary$counts, axx_AB_sub_ovary$coldata,
  hap_ref = "A3", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axx_AB_ovary"
)

axx_WB_deseq2_legs <- run_deseq2_1v1_model(
  axx_WB_sub_legs$counts, axx_WB_sub_legs$coldata,
  hap_ref = "A3", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axx_WB_legs"
)

axx_WB_deseq2_ovary <- run_deseq2_default(
  axx_WB_sub_ovary$counts, axx_WB_sub_ovary$coldata,
  hap_ref = "A3", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axx_WB_ovary"
)

# Plot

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
  plot_lfc_hist_v2(obj, name, model)
})
names(lfc_plots_v2) <- deseq2_names

out_dir <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_default/lfc_histograms"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

lapply(deseq2_names, function(name) {
  ggsave(
    filename = file.path(out_dir, paste0(name, "_lfc_hist.pdf")),
    plot     = lfc_plots_v2[[name]],
    width    = 8, height = 5
  )
})










































