
# 1. Load libraries ----------------------------------------------------------

library(vcfR)
library(factoextra)
library(tidyverse)
library(patchwork)
library(FactoMineR)
library(RColorBrewer)
library(ggrepel)


# 2. PCA using Eagle VCF files --------------------------------------------

## a. Load counts from Eagle-VCF to get gene coordinates ---------------------

COUNT_DIR <- "/nesi/nobackup/ga02470/rnaseq_map/counts_eagleVCF/raw_counts"

read_coords_only <- function(f) {
  read_delim(f, delim = "\t", comment = "#", col_types = cols()) %>%
    dplyr::select(Geneid, Chr, Start, End) %>%
    mutate(
      Chr   = map_chr(str_split(Chr,   ";"), 1),
      Start = map_dbl(str_split(Start, ";"), ~min(as.numeric(.x))),
      End   = map_dbl(str_split(End,   ";"), ~max(as.numeric(.x)))
    )
}

coords_axg_A1 <- read_coords_only(file.path(COUNT_DIR, "axg_A1_eagleVCF_gene_counts.txt"))
coords_axp_A1 <- read_coords_only(file.path(COUNT_DIR, "axp_A1_eagleVCF_gene_counts.txt"))
coords_axi_A  <- read_coords_only(file.path(COUNT_DIR, "axi_WB_A_eagleVCF_gene_counts.txt"))
coords_axx_A1 <- read_coords_only(file.path(COUNT_DIR, "axx_A1_eagleVCF_gene_counts.txt"))

cat("Coord rows — AXG:", nrow(coords_axg_A1),
    "AXP:", nrow(coords_axp_A1),
    "AXI:", nrow(coords_axi_A),
    "AXX:", nrow(coords_axx_A1), "\n")
# Coord rows — AXG: 32582 AXP: 31413 AXI: 33403 AXX: 32003


## b. Load SCO between AXP, AXG, AXI, AXX ------------------------------------

sco <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/orthofinder/results/Results_May02/Orthogroups/SCO_comparison2_allhaps.tsv",
                  delim = "\t") %>%
  as.data.frame() %>%
  mutate(across(-Orthogroup, ~str_remove(.x, "\\.t\\d+$")))

cat("SCO dimensions:", dim(sco), "\n") #6571
colnames(sco)
head(sco)


## c. Get common OG gene coordinates per lineage ------------------------------
# Map orthogroup → gene ID → chromosome coordinates
# Used to build BED files for bcftools region intersection

get_og_coords <- function(coords_df, sco_col) {
  sco %>%
    dplyr::select(Orthogroup, gene = all_of(sco_col)) %>%
    left_join(coords_df, by = c("gene" = "Geneid")) %>%
    filter(!is.na(Chr) & !is.na(Start) & !is.na(End)) %>%
    dplyr::select(Orthogroup, Chr, Start, End)
}

og_coords_axg <- get_og_coords(coords_axg_A1, "axg_A1")
og_coords_axp <- get_og_coords(coords_axp_A1, "axp_A1")
og_coords_axi <- get_og_coords(coords_axi_A,  "axi_A")
og_coords_axx <- get_og_coords(coords_axx_A1, "axx_A1")


## d. Write OG BED files ------------------------------------------------------

BED_DIR <- "/nesi/nobackup/ga02470/rnaseq_map/eagle_vcf/snp_pca_Ahap/OG_bed"
dir.create(BED_DIR, showWarnings = FALSE, recursive = TRUE)

write_bed <- function(coords_df, outfile) {
  coords_df %>%
    mutate(
      Chr   = as.character(Chr),
      Start = as.integer(Start) - 1,  # BED is 0-based
      End   = as.integer(End)
    ) %>%
    dplyr::select(Chr, Start, End, Orthogroup) %>%
    filter(!is.na(Chr) & !is.na(Start) & !is.na(End)) %>%
    arrange(Chr, Start) %>%
    write_tsv(outfile, col_names = FALSE)
  cat("Written:", outfile, "\n")
}

write_bed(og_coords_axg, file.path(BED_DIR, "axg_common_ogs.bed"))
write_bed(og_coords_axp, file.path(BED_DIR, "axp_common_ogs.bed"))
write_bed(og_coords_axi, file.path(BED_DIR, "axi_common_ogs.bed"))
write_bed(og_coords_axx, file.path(BED_DIR, "axx_common_ogs.bed"))


## e. EagleVCF SNP PCA --------------------------------------------------------

OG_DIR  <- "/nesi/nobackup/ga02470/rnaseq_map/eagle_vcf/snp_pca_Ahap/og_snps"
BED_DIR <- "/nesi/nobackup/ga02470/rnaseq_map/eagle_vcf/snp_pca_Ahap/OG_bed/"
OUT_PCA_EAGLE <- "/nesi/nobackup/ga02470/rnaseq_map/eagle_vcf/snp_pca_Ahap/plots"
dir.create(OUT_PCA_EAGLE, showWarnings = FALSE)

# Step 1: Load BED files
read_bed <- function(f) {
  read_tsv(f, col_names = c("Chr", "Start", "End", "Orthogroup"), col_types = cols())
}

bed_axg <- read_bed(file.path(BED_DIR, "axg_common_ogs.bed"))
bed_axp <- read_bed(file.path(BED_DIR, "axp_common_ogs.bed"))
bed_axi <- read_bed(file.path(BED_DIR, "axi_common_ogs.bed"))
bed_axx <- read_bed(file.path(BED_DIR, "axx_common_ogs.bed"))

# Step 2: Load filtered VCFs
vcf_axg_minDP5    <- read.vcfR(file.path(OG_DIR, "axg_biSNP_OGregions_minDP5.vcf.gz"))
vcf_axp_minDP5    <- read.vcfR(file.path(OG_DIR, "axp_biSNP_OGregions_minDP5.vcf.gz"))
vcf_axi_WB_minDP5 <- read.vcfR(file.path(OG_DIR, "axi_WB_biSNP_OGregions_minDP5.vcf.gz"))
vcf_axi_PG_minDP5 <- read.vcfR(file.path(OG_DIR, "axi_PG_biSNP_OGregions_minDP5.vcf.gz"))
vcf_axx_minDP5    <- read.vcfR(file.path(OG_DIR, "axx_biSNP_OGregions_minDP5.vcf.gz"))

vcf_axg_minDP2    <- read.vcfR(file.path(OG_DIR, "axg_biSNP_OGregions_minDP2.vcf.gz"))
vcf_axp_minDP2    <- read.vcfR(file.path(OG_DIR, "axp_biSNP_OGregions_minDP2.vcf.gz"))
vcf_axi_WB_minDP2 <- read.vcfR(file.path(OG_DIR, "axi_WB_biSNP_OGregions_minDP2.vcf.gz"))
vcf_axi_PG_minDP2 <- read.vcfR(file.path(OG_DIR, "axi_PG_biSNP_OGregions_minDP2.vcf.gz"))
vcf_axx_minDP2    <- read.vcfR(file.path(OG_DIR, "axx_biSNP_OGregions_minDP2.vcf.gz"))


# Step 3: Clean sample names and convert GT to numeric dosage
clean_names <- function(x) str_extract(x, "[A-Z]{3}-[A-Z]+-[A-Z]-[0-9]+")

gt_to_numeric <- function(vcf_obj, lineage) {
  gt <- extract.gt(vcf_obj, element = "GT", as.numeric = FALSE)
  colnames(gt) <- clean_names(colnames(gt))
  num <- apply(gt, 2, function(x) {
    case_when(
      x == "0/0" ~ 0,
      x == "0/1" ~ 1,
      x == "1/0" ~ 1,
      x == "1/1" ~ 2,
      TRUE        ~ NA_real_
    )
  })
  rownames(num) <- paste0(getCHROM(vcf_obj), "_", getPOS(vcf_obj))
  cat(lineage, "- SNPs:", nrow(num), "Samples:", ncol(num), "\n")
  num
}

num_axg_minDP5    <- gt_to_numeric(vcf_axg_minDP5,    "AXG")    #AXG — SNPs: 7765 Samples: 10
num_axp_minDP5    <- gt_to_numeric(vcf_axp_minDP5,    "AXP")    #AXP — SNPs: 31427 Samples: 18
num_axi_WB_minDP5 <- gt_to_numeric(vcf_axi_WB_minDP5, "AXI_WB") #AXI_WB — SNPs: 1376 Samples: 7
num_axi_PG_minDP5 <- gt_to_numeric(vcf_axi_PG_minDP5, "AXI_PG") #AXI_PG — SNPs: 2417 Samples: 10
num_axx_minDP5    <- gt_to_numeric(vcf_axx_minDP5,    "AXX")    #AXX — SNPs: 32491 Samples: 40

num_axg_minDP2    <- gt_to_numeric(vcf_axg_minDP2,    "AXG")    #AXG — SNPs: 9797 Samples: 10
num_axp_minDP2    <- gt_to_numeric(vcf_axp_minDP2,    "AXP")    #AXP — SNPs: 37121 Samples: 18
num_axi_WB_minDP2 <- gt_to_numeric(vcf_axi_WB_minDP2, "AXI_WB") #AXI_WB — SNPs: 2105 Samples: 7
num_axi_PG_minDP2 <- gt_to_numeric(vcf_axi_PG_minDP2, "AXI_PG") #AXI_PG — SNPs: 3616 Samples: 10
num_axx_minDP2    <- gt_to_numeric(vcf_axx_minDP2,    "AXX")    #AXX — SNPs: 37249 Samples: 40


# Step 4: Map SNPs to orthogroups
map_snps_to_ogs <- function(num_mat, bed_df, lineage) {
  snp_df <- data.frame(
    snp_id = rownames(num_mat),
    CHROM  = str_remove(rownames(num_mat), "_[0-9]+$"),
    POS    = as.numeric(str_extract(rownames(num_mat), "[0-9]+$"))
  )
  snp_og <- snp_df %>%
    left_join(bed_df %>% mutate(Chr = as.character(Chr)),
              by = c("CHROM" = "Chr"), relationship = "many-to-many") %>%
    filter(POS >= Start & POS <= End) %>%
    dplyr::select(snp_id, Orthogroup) %>%
    distinct()
  cat(lineage, "- SNPs mapped to OGs:", nrow(snp_og),
      "| unique OGs:", n_distinct(snp_og$Orthogroup), "\n")
  og_dosage <- snp_og %>%
    group_by(Orthogroup) %>%
    group_map(~{
      snps <- .x$snp_id
      if (length(snps) == 1) {
        num_mat[snps, , drop = FALSE]
      } else {
        matrix(colMeans(num_mat[snps, , drop = FALSE], na.rm = TRUE), nrow = 1)
      }
    }) %>%
    do.call(rbind, .)
  rownames(og_dosage) <- unique(snp_og$Orthogroup[order(snp_og$Orthogroup)])
  colnames(og_dosage) <- colnames(num_mat)
  cat(lineage, "- OG dosage matrix:", nrow(og_dosage), "OGs x", ncol(og_dosage), "samples\n")
  og_dosage
}

og_axg_minDP5    <- map_snps_to_ogs(num_axg_minDP5,    bed_axg, "AXG")    #AXG - OG dosage matrix: 2077 OGs x 10 samples
og_axp_minDP5    <- map_snps_to_ogs(num_axp_minDP5,    bed_axp, "AXP")    #AXP - OG dosage matrix: 4153 OGs x 18 samples
og_axi_WB_minDP5 <- map_snps_to_ogs(num_axi_WB_minDP5, bed_axi, "AXI_WB") #AXI_WB - OG dosage matrix: 538 OGs x 7 samples
og_axi_PG_minDP5 <- map_snps_to_ogs(num_axi_PG_minDP5, bed_axi, "AXI_PG") #AXI_PG - OG dosage matrix: 846 OGs x 10 samples
og_axx_minDP5    <- map_snps_to_ogs(num_axx_minDP5,    bed_axx, "AXX")    #AXX - OG dosage matrix: 3353 OGs x 40 samples

og_axg_minDP2    <- map_snps_to_ogs(num_axg_minDP2,    bed_axg, "AXG")    #AXG - OG dosage matrix: 2375 OGs x 10 samples
og_axp_minDP2    <- map_snps_to_ogs(num_axp_minDP2,    bed_axp, "AXP")    #AXP - OG dosage matrix: 4440 OGs x 18 samples
og_axi_WB_minDP2 <- map_snps_to_ogs(num_axi_WB_minDP2, bed_axi, "AXI_WB") #AXI_WB - OG dosage matrix: 756 OGs x 7 samples
og_axi_PG_minDP2 <- map_snps_to_ogs(num_axi_PG_minDP2, bed_axi, "AXI_PG") #AXI_PG - OG dosage matrix: 1103 OGs x 10 samples
og_axx_minDP2    <- map_snps_to_ogs(num_axx_minDP2,    bed_axx, "AXX")    #AXX - OG dosage matrix: 3557 OGs x 40 samples


# Step 5: Average legs and ovary per individual
average_tissues <- function(og_mat) {
  indiv_ids    <- str_replace(colnames(og_mat), "-[LO]-", "-")
  unique_indivs <- unique(indiv_ids)
  cat("Samples:", ncol(og_mat), "-> Individuals:", length(unique_indivs), "\n")
  avg_mat <- sapply(unique_indivs, function(ind) {
    cols <- which(indiv_ids == ind)
    if (length(cols) == 1) og_mat[, cols] else rowMeans(og_mat[, cols], na.rm = TRUE)
  })
  colnames(avg_mat) <- unique_indivs
  avg_mat
}

og_axg_minDP5_avg    <- average_tissues(og_axg_minDP5)
og_axp_minDP5_avg    <- average_tissues(og_axp_minDP5)
og_axi_WB_minDP5_avg <- average_tissues(og_axi_WB_minDP5)
og_axi_PG_minDP5_avg <- average_tissues(og_axi_PG_minDP5)
og_axx_minDP5_avg    <- average_tissues(og_axx_minDP5)

og_axg_minDP2_avg    <- average_tissues(og_axg_minDP2)
og_axp_minDP2_avg    <- average_tissues(og_axp_minDP2)
og_axi_WB_minDP2_avg <- average_tissues(og_axi_WB_minDP2)
og_axi_PG_minDP2_avg <- average_tissues(og_axi_PG_minDP2)
og_axx_minDP2_avg    <- average_tissues(og_axx_minDP2)


# Step 6: Find common OGs across all lineages
common_ogs_pca_minDP5 <- Reduce(intersect, list(
  rownames(og_axg_minDP5_avg), rownames(og_axp_minDP5_avg),
  rownames(og_axi_WB_minDP5_avg), rownames(og_axi_PG_minDP5_avg),
  rownames(og_axx_minDP5_avg)
))
cat("Common OGs for combined PCA (minDP5):", length(common_ogs_pca_minDP5), "\n") #167

common_ogs_pca_minDP2 <- Reduce(intersect, list(
  rownames(og_axg_minDP2_avg), rownames(og_axp_minDP2_avg),
  rownames(og_axi_WB_minDP2_avg), rownames(og_axi_PG_minDP2_avg),
  rownames(og_axx_minDP2_avg)
))
cat("Common OGs for combined PCA (minDP2):", length(common_ogs_pca_minDP2), "\n") #255


# Step 7: Subset to common OGs and combine all samples
combined_mat_minDP5 <- cbind(
  og_axg_minDP5_avg[common_ogs_pca_minDP5,    ],
  og_axp_minDP5_avg[common_ogs_pca_minDP5,    ],
  og_axi_WB_minDP5_avg[common_ogs_pca_minDP5, ],
  og_axi_PG_minDP5_avg[common_ogs_pca_minDP5, ],
  og_axx_minDP5_avg[common_ogs_pca_minDP5,    ]
)
cat("Combined matrix (minDP5):", nrow(combined_mat_minDP5), "OGs x", ncol(combined_mat_minDP5), "individuals\n")

combined_mat_minDP2 <- cbind(
  og_axg_minDP2_avg[common_ogs_pca_minDP2,    ],
  og_axp_minDP2_avg[common_ogs_pca_minDP2,    ],
  og_axi_WB_minDP2_avg[common_ogs_pca_minDP2, ],
  og_axi_PG_minDP2_avg[common_ogs_pca_minDP2, ],
  og_axx_minDP2_avg[common_ogs_pca_minDP2,    ]
)
cat("Combined matrix (minDP2):", nrow(combined_mat_minDP2), "OGs x", ncol(combined_mat_minDP2), "individuals\n")


# Step 8: Transpose, impute missing, remove invariant OGs
combined_t_minDP5 <- t(combined_mat_minDP5)
combined_t_minDP2 <- t(combined_mat_minDP2)

impute_cols <- function(mat) {
  for (i in seq_len(ncol(mat))) {
    na_idx <- is.na(mat[, i])
    if (any(na_idx)) mat[na_idx, i] <- mean(mat[, i], na.rm = TRUE)
  }
  mat
}

combined_t_minDP5 <- impute_cols(combined_t_minDP5)
combined_t_minDP2 <- impute_cols(combined_t_minDP2)

combined_t_minDP5 <- combined_t_minDP5[, apply(combined_t_minDP5, 2, var) > 0]
combined_t_minDP2 <- combined_t_minDP2[, apply(combined_t_minDP2, 2, var) > 0]
cat("Variant OGs (minDP5):", ncol(combined_t_minDP5), "\n") #167
cat("Variant OGs (minDP2):", ncol(combined_t_minDP2), "\n") #255


# Step 9: PCA
pca_eagle_minDP5 <- prcomp(combined_t_minDP5, scale. = TRUE, center = TRUE)
pca_eagle_minDP2 <- prcomp(combined_t_minDP2, scale. = TRUE, center = TRUE)

var_exp_eagle_minDP5 <- summary(pca_eagle_minDP5)$importance[2, 1:5] * 100
var_exp_eagle_minDP2 <- summary(pca_eagle_minDP2)$importance[2, 1:5] * 100
cat("Variance explained PC1-5 (minDP5):", round(var_exp_eagle_minDP5, 1), "\n")
cat("Variance explained PC1-5 (minDP2):", round(var_exp_eagle_minDP2, 1), "\n")


# Step 10: Metadata for EagleVCF PCA
meta_eagle <- data.frame(
  sample     = rownames(combined_t_minDP2),
  population = str_extract(rownames(combined_t_minDP2), "(?<=[A-Z]{3}-)([A-Z]+)(?=-)"),
  lineage    = str_extract(rownames(combined_t_minDP2), "^[A-Z]{3}"),
  row.names  = rownames(combined_t_minDP2)
) %>%
  mutate(lineage_pop = paste0(lineage, "_", population))

print(meta_eagle)


# Step 11: Plot EagleVCF PCA
scores_eagle_minDP5 <- as.data.frame(pca_eagle_minDP5$x[, 1:2]) %>%
  rownames_to_column("sample") %>%
  left_join(meta_eagle, by = "sample")

scores_eagle_minDP2 <- as.data.frame(pca_eagle_minDP2$x[, 1:2]) %>%
  rownames_to_column("sample") %>%
  left_join(meta_eagle, by = "sample")

p_eagle_minDP5 <- ggplot(scores_eagle_minDP5,
                          aes(x = PC1, y = PC2, colour = lineage_pop, label = sample)) +
  geom_vline(xintercept = 0, linetype = "dotted", colour = "grey50", linewidth = 0.5) +
  geom_hline(yintercept = 0, linetype = "dotted", colour = "grey50", linewidth = 0.5) +
  geom_point(size = 3, alpha = 0.8) +
  geom_text(size = 2.5, vjust = -0.8) +
  theme_classic(base_size = 12) +
  labs(title  = "SNP PCA from EagleVCF A haps - all lineages (167 orthogroups, minDP5)",
       x      = paste0("PC1 (", round(var_exp_eagle_minDP5[1], 1), "%)"),
       y      = paste0("PC2 (", round(var_exp_eagle_minDP5[2], 1), "%)"),
       colour = "Lineage / Population") +
  theme(legend.position = "right")

p_eagle_minDP2 <- ggplot(scores_eagle_minDP2,
                          aes(x = PC1, y = PC2, colour = lineage_pop, label = sample)) +
  geom_vline(xintercept = 0, linetype = "dotted", colour = "grey50", linewidth = 0.5) +
  geom_hline(yintercept = 0, linetype = "dotted", colour = "grey50", linewidth = 0.5) +
  geom_point(size = 3, alpha = 0.8) +
  geom_text(size = 2.5, vjust = -0.8) +
  theme_classic(base_size = 12) +
  labs(title  = "SNP PCA from EagleVCF A haps - all lineages (255 orthogroups, minDP2)",
       x      = paste0("PC1 (", round(var_exp_eagle_minDP2[1], 1), "%)"),
       y      = paste0("PC2 (", round(var_exp_eagle_minDP2[2], 1), "%)"),
       colour = "Lineage / Population") +
  theme(legend.position = "right")

p_eagle_minDP5
p_eagle_minDP2

ggsave(file.path(OUT_PCA_EAGLE, "pca_EagleVCF_Ahap_alllineages_OGspace_minDP5.pdf"), p_eagle_minDP5, width = 10, height = 8)
ggsave(file.path(OUT_PCA_EAGLE, "pca_EagleVCF_Ahap_alllineages_OGspace_minDP2.pdf"), p_eagle_minDP2, width = 10, height = 8)


# 3. PCA with CLI reference ----------------------------------------------------


## (A) VCF stats plots - CLI reference ---------------------------------------

CLI_STATS_DIR <- "/nesi/nobackup/ga02470/rnaseq_map/bcftools_cli/vcf/vcf_stats"

# Site quality
cli_var_qual <- read_delim(file.path(CLI_STATS_DIR, "subset.lqual"), delim = "\t",
                           col_names = c("chr", "pos", "qual"), skip = 1)

cli_p_qual <- ggplot(cli_var_qual, aes(qual)) +
  geom_density(fill = "dodgerblue1", colour = "black", alpha = 0.3) +
  geom_vline(xintercept = 30, linetype = "dashed", colour = "red") +
  annotate("text", x = 35, y = Inf, label = "Q30", colour = "red", vjust = 2, hjust = 0, size = 3) +
  theme_classic() + xlim(0, 1000) +
  labs(title = "CLI ref — site quality", x = "Phred quality score", y = "Density")

cli_p_qual
ggsave(file.path(CLI_STATS_DIR, "p_qual.pdf"), cli_p_qual, width = 10, height = 8)

# Mean depth per site
cli_var_depth <- read_delim(file.path(CLI_STATS_DIR, "subset.ldepth.mean"), delim = "\t",
                            col_names = c("chr", "pos", "mean_depth", "var_depth"), skip = 1)
cat("CLI depth summary:\n"); print(summary(cli_var_depth$mean_depth))

cli_p_depth <- ggplot(cli_var_depth, aes(mean_depth)) +
  geom_density(fill = "dodgerblue1", colour = "black", alpha = 0.3) +
  geom_vline(xintercept = c(5, 200), linetype = "dashed", colour = "red") +
  annotate("text", x = 6,   y = Inf, label = "min", colour = "red", vjust = 2, hjust = 0, size = 3) +
  annotate("text", x = 201, y = Inf, label = "max", colour = "red", vjust = 2, hjust = 0, size = 3) +
  theme_classic() +
  xlim(0, quantile(cli_var_depth$mean_depth, 0.99)) +
  labs(title = "CLI ref — mean depth per site", x = "Mean depth", y = "Density")

cli_p_depth
ggsave(file.path(CLI_STATS_DIR, "p_depth.pdf"), cli_p_depth, width = 10, height = 8)

# Missingness per site
cli_var_miss <- read_delim(file.path(CLI_STATS_DIR, "subset.lmiss"), delim = "\t",
                           col_names = c("chr", "pos", "nchr", "nfiltered", "nmiss", "fmiss"), skip = 1)
cat("CLI site missingness summary:\n"); print(summary(cli_var_miss$fmiss))

cli_p_miss_site <- ggplot(cli_var_miss, aes(fmiss)) +
  geom_density(fill = "dodgerblue1", colour = "black", alpha = 0.3) +
  theme_classic() +
  labs(title = "CLI ref — missingness per site", x = "Proportion missing", y = "Density")

cli_p_miss_site
ggsave(file.path(CLI_STATS_DIR, "p_miss_site.pdf"), cli_p_miss_site, width = 10, height = 8)

# MAF
cli_var_freq <- read_delim(file.path(CLI_STATS_DIR, "subset.frq"), delim = "\t",
                           col_names = c("chr", "pos", "nalleles", "nchr", "a1", "a2"), skip = 1)
cli_var_freq$maf <- cli_var_freq %>% dplyr::select(a1, a2) %>% apply(1, function(z) min(z))
cat("CLI MAF summary:\n"); print(summary(cli_var_freq$maf))

cli_p_maf <- ggplot(cli_var_freq, aes(maf)) +
  geom_density(fill = "dodgerblue1", colour = "black", alpha = 0.3) +
  theme_classic() +
  labs(title = "CLI ref — minor allele frequency", x = "MAF", y = "Density")

cli_p_maf
ggsave(file.path(CLI_STATS_DIR, "p_maf.pdf"), cli_p_maf, width = 10, height = 8)

# Mean depth per individual
cli_ind_depth <- read_delim(file.path(CLI_STATS_DIR, "subset.idepth"), delim = "\t",
                            col_names = c("ind", "nsites", "depth"), skip = 1) %>%
  mutate(lineage = case_when(
    grepl("AXG", ind) ~ "AXG", grepl("AXP", ind) ~ "AXP",
    grepl("AXI", ind) ~ "AXI", grepl("AXX", ind) ~ "AXX",
    grepl("CLF", ind) ~ "CLF", grepl("CLM", ind) ~ "CLM",
    TRUE ~ "Other"
  ))
cat("CLI individual depth summary:\n"); print(summary(cli_ind_depth$depth))

cli_p_ind_depth <- ggplot(cli_ind_depth, aes(x = reorder(ind, lineage), y = depth, fill = lineage)) +
  geom_col(alpha = 0.8) +
  scale_fill_brewer(palette = "Set2") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 5)) +
  ylim(0, 2) +
  labs(title = "CLI ref — mean depth per individual", x = NULL, y = "Mean depth", fill = "Lineage")

cli_p_ind_depth
ggsave(file.path(CLI_STATS_DIR, "p_ind_depth.pdf"), cli_p_ind_depth, width = 14, height = 8)

# Inbreeding coefficient
cli_ind_het <- read_delim(file.path(CLI_STATS_DIR, "subset.het"), delim = "\t",
                          col_names = c("ind", "ho", "he", "nsites", "f"), skip = 1) %>%
  mutate(lineage = case_when(
    grepl("AXG", ind) ~ "AXG", grepl("AXP", ind) ~ "AXP",
    grepl("AXI", ind) ~ "AXI", grepl("AXX", ind) ~ "AXX",
    grepl("CLF", ind) ~ "CLF", grepl("CLM", ind) ~ "CLM",
    TRUE ~ "Other"
  ))
cat("CLI inbreeding F summary:\n"); print(summary(cli_ind_het$f))

cli_p_het <- ggplot(cli_ind_het, aes(x = reorder(ind, f), y = f, fill = lineage)) +
  geom_col(alpha = 0.8) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "black") +
  scale_fill_brewer(palette = "Set2") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 5)) +
  labs(title = "CLI ref — inbreeding coefficient per individual", x = NULL, y = "F", fill = "Lineage")

cli_p_het
ggsave(file.path(CLI_STATS_DIR, "p_het.pdf"), cli_p_het, width = 14, height = 8)


## (B) PCA all populations - CLI reference ---------------------------------------------------

CLI_VCF  <- "/nesi/nobackup/ga02470/rnaseq_map/bcftools_cli/vcf/filtered/all_samples_legs_noCLM_minDP10_maxDP200_miss80.recode.vcf.gz"
CLI_VCF2  <- "/nesi/nobackup/ga02470/rnaseq_map/bcftools_cli/vcf/filtered/all_samples_legs_noCLM_minDP3_maxDP200_miss50.recode.vcf.gz"

OUT_PCA_CLI <- "/nesi/nobackup/ga02470/rnaseq_map/bcftools_cli/pca"
dir.create(OUT_PCA_CLI, showWarnings = FALSE, recursive = TRUE)

# Shared colour palette — defined once for both CLI and AXX PCA sections
pop_colours <- c(
  "AXG_AB" = "#E41A1C", "AXP_WB" = "#377EB8", "AXP_MK" = "#4DAF4A",
  "AXI_WB" = "#984EA3", "AXI_PG" = "#FF7F00", "AXX_AB" = "#A65628",
  "AXX_TA" = "#F781BF", "AXX_WB" = "#999999", "AXX_BG" = "#66C2A5",
  "CLF_LK" = "#FC8D62", "CLF_TP" = "#8DA0CB", "CLF_CK" = "#E78AC3",
  "CLF_OV" = "#A6D854"
)

# Helper: convert vcfR GT (genotype) into numeric dosage matrix
gt_to_dosage <- function(vcf_filt) {
  gt <- extract.gt(vcf_filt, element = "GT", as.numeric = FALSE) #extract the genotype field in vcfR object
  num <- apply(gt, 2, function(x) { #convert genotypes into dosage
    x[x == "./."] <- NA
    x[x == "0/0"] <- 0 # homozygous ref
    x[x == "0/1"] <- 1 # heterozygous
    x[x == "1/0"] <- 1 # heterozygous
    x[x == "1/1"] <- 2 # homozygous alternate
    as.numeric(x)
  })
  rownames(num) <- rownames(gt) #keeps SNP IDs as row names
  num
}

# Helper: filter missingness, impute, run PCA
run_vcf_pca <- function(gt_num, miss_threshold = 0.8, label = "") {
  #calculate missingness per SNP
  miss_per_site <- rowMeans(is.na(gt_num))
  # remove SNPs with >80% missing data
  gt_filt <- gt_num[miss_per_site <= miss_threshold, ]
  cat(label, "SNPs after", miss_threshold*100, "% missingness filter:", nrow(gt_filt), "\n")
  # impute missing values because PCA can't handle missing values
  gt_imp <- apply(gt_filt, 1, function(x) { x[is.na(x)] <- mean(x, na.rm = TRUE); x })
  cat(label, "PCA matrix:", nrow(gt_imp), "samples x", ncol(gt_imp), "SNPs\n")
  list(
    # run PCA from FactoMineR - don't standardise SNPs, calculate first 5 PCs, don't plot
    pca          = PCA(gt_imp, scale.unit = FALSE, ncp = 5, graph = FALSE),
    gt_imp       = gt_imp,
    miss_per_site = miss_per_site
  )
}

# Helper: build metadata from sample rownames
build_meta <- function(sample_names) {
  data.frame(sample = sample_names) %>%
    mutate(
      population = case_when(
        grepl("AXG",    sample) ~ "AXG_AB",
        grepl("AXP-WB", sample) ~ "AXP_WB",
        grepl("AXP-MK", sample) ~ "AXP_MK",
        grepl("AXI-WB", sample) ~ "AXI_WB",
        grepl("AXI-PG", sample) ~ "AXI_PG",
        grepl("AXX-AB", sample) ~ "AXX_AB",
        grepl("AXX-TA", sample) ~ "AXX_TA",
        grepl("AXX-WB", sample) ~ "AXX_WB",
        grepl("AXX-BG", sample) ~ "AXX_BG",
        grepl("CLF-LK", sample) ~ "CLF_LK",
        grepl("CLF-TP", sample) ~ "CLF_TP",
        grepl("CLF-CK", sample) ~ "CLF_CK",
        grepl("CLF-OV", sample) ~ "CLF_OV",
        TRUE ~ "Other"
      )
    )
}

# Helper: plot PCA
plot_vcf_pca <- function(pca_obj, meta, var_exp, title, subtitle = "") {
  pca_df <- as.data.frame(pca_obj$ind$coord[, 1:3]) %>%
    rownames_to_column("sample") %>%
    left_join(meta, by = "sample") %>%
    mutate(group = ifelse(grepl("CLF", population), "CLF", "Acanthoxyla"))
  
  centroids <- pca_df %>%
    group_by(population, group) %>%
    summarise(Dim.1 = mean(Dim.1), Dim.2 = mean(Dim.2), .groups = "drop")
  
  ggplot(pca_df, aes(x = Dim.1, y = Dim.2, colour = population)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey70", linewidth = 0.3) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey70", linewidth = 0.3) +
    geom_point(aes(shape = group), size = 3, alpha = 0.8) +
    geom_text_repel(
      data              = centroids,
      aes(label        = population),
      size              = 3.5,
      fontface          = "bold",
      show.legend       = FALSE,
      max.overlaps      = 100,
      force             = 5,       # force of repulsion between labels
      force_pull        = 0.5,     # force pulling label toward centroid
      point.padding     = 2,       # padding around centroid point
      box.padding       = 0.6,     # padding around label box
      min.segment.length = 0,      # always draw segment
      segment.colour    = "grey40",
      segment.size      = 0.4,
      seed              = 42       # reproducible label placement
    ) +
    scale_colour_manual(values = pop_colours, name = "Population") +
    scale_shape_manual(values = c("Acanthoxyla" = 16, "CLF" = 17),
                       name = "Group") +
    theme_classic(base_size = 12) +
    theme(legend.position = "right") +
    labs(x        = paste0("PC1 (", var_exp[1], "%)"),
         y        = paste0("PC2 (", var_exp[2], "%)"),
         title    = title,
         subtitle = subtitle)
}

# 1. Load CLI VCF
cat("Loading CLI VCF...\n")
cli_vcf <- read.vcfR(CLI_VCF, verbose = TRUE)
cli_vcf2 <- read.vcfR(CLI_VCF2, verbose = TRUE)
cat("Variants:", nrow(cli_vcf@gt), "| Samples:", ncol(cli_vcf@gt) - 1, "\n") #178295
cat("Variants:", nrow(cli_vcf2@gt), "| Samples:", ncol(cli_vcf2@gt) - 1, "\n") #260192

# 2. Filter samples
cli_samples <- colnames(cli_vcf@gt)[-1]
cli_keep <- cli_samples[!grepl("-H-", cli_samples) & !grepl("-M-", cli_samples) & cli_samples != "AXP-WB-L"]
cat("CLI kept:", length(cli_keep), "| Removed:", length(cli_samples) - length(cli_keep), "\n")
cat("CLI removed:\n"); print(setdiff(cli_samples, cli_keep))

cli_vcf_filt <- cli_vcf[, c("FORMAT", cli_keep)]
cli_vcf_filt2 <- cli_vcf2[, c("FORMAT", cli_keep)]

# 3. Convert to numeric
cli_gt_num <- gt_to_dosage(cli_vcf_filt)
cli_gt_num2 <- gt_to_dosage(cli_vcf_filt2)
cat("CLI missing data proportion:", round(mean(is.na(cli_gt_num)), 3), "\n")

# 4 & 5. Filter missingness, impute, run PCA - 80% and 50% thresholds
cli_pca80 <- run_vcf_pca(cli_gt_num, miss_threshold = 0.8, label = "CLI miss80")
cli_pca50 <- run_vcf_pca(cli_gt_num, miss_threshold = 0.5, label = "CLI miss50")
cli_pca50_minDP3 <- run_vcf_pca(cli_gt_num2, miss_threshold = 0.5, label = "CLI miss50")

cli_var_exp80 <- round(get_eig(cli_pca80$pca)[1:5, "variance.percent"], 1)
cli_var_exp50 <- round(get_eig(cli_pca50$pca)[1:5, "variance.percent"], 1)
cli_var_exp50_minDP3 <- round(get_eig(cli_pca50_minDP3$pca)[1:5, "variance.percent"], 1)

cat("CLI miss80 variance explained (PC1-5):", cli_var_exp80, "\n") #49.7 5.3 4.2 3.8 3.2
cat("CLI miss50 variance explained (PC1-5):", cli_var_exp50, "\n") #61.2 4.9 3.8 3.5 2.9 
cat("CLI miss50 variance explained (PC1-5):", cli_var_exp50_minDP3, "\n") #61.2 4.9 3.8 3.5 2.9 

# 6. Metadata
cli_meta <- build_meta(rownames(cli_pca80$gt_imp))

# 7. Plot
cli_p_pca12_80 <- plot_vcf_pca(
  cli_pca80$pca, cli_meta, cli_var_exp80,
  title    = "CLI ref PCA (minDP10_maxDP200_miss80_minQ30)",
  subtitle = paste0(ncol(cli_pca80$gt_imp), " SNPs | ", nrow(cli_pca80$gt_imp), " samples")
)

cli_p_pca12_50 <- plot_vcf_pca(
  cli_pca50$pca, cli_meta, cli_var_exp50,
  title    = "CLI ref PCA (minDP10_maxDP200_miss50_minQ30)",
  subtitle = paste0(ncol(cli_pca50$gt_imp), " SNPs | ", nrow(cli_pca50$gt_imp), " samples")
)

cli_p_pca12_50_minDP3 <- plot_vcf_pca(
  cli_pca50_minDP3$pca, cli_meta, cli_var_exp50_minDP3,
  title    = "CLI ref PCA (minDP3_maxDP200_miss50_minQ30)",
  subtitle = paste0(ncol(cli_pca50_minDP3$gt_imp), " SNPs | ", nrow(cli_pca50_minDP3$gt_imp), " samples")
)


cli_p_pca12_80
cli_p_pca12_50
cli_p_pca12_50_minDP3

ggsave(file.path(OUT_PCA_CLI, "Cli_minDP10_maxDP200_miss80_minQ30_PCA_PC1v2.pdf"), cli_p_pca12_80, width = 10, height = 8)
ggsave(file.path(OUT_PCA_CLI, "Cli_minDP10_maxDP200_miss50_minQ30_PCA_PC1v2.pdf"), cli_p_pca12_50, width = 10, height = 8)
ggsave(file.path(OUT_PCA_CLI, "Cli_minDP3_maxDP200_miss50_minQ30_PCA_PC1v2.pdf"), cli_p_pca12_50_minDP3, width = 10, height = 8)

saveRDS(list(pca80 = cli_pca80$pca, pca50 = cli_pca50$pca, meta = cli_meta),
        file.path(OUT_PCA_CLI, "Cli_minDP10_maxDP200_minQ30_pca_results.rds"))


## (C) PCA with RNA-seq populations - CLI ref --------------

CLI_VCF  <- "/nesi/nobackup/ga02470/rnaseq_map/bcftools_cli/vcf/filtered/all_samples_legs_noCLM_minDP10_maxDP200_miss80.recode.vcf.gz"
CLI_VCF2 <- "/nesi/nobackup/ga02470/rnaseq_map/bcftools_cli/vcf/filtered/all_samples_legs_noCLM_minDP3_maxDP200_miss50.recode.vcf.gz"

OUT_PCA_CLI <- "/nesi/nobackup/ga02470/rnaseq_map/bcftools_cli/pca_RNAseq_pop"
dir.create(OUT_PCA_CLI, showWarnings = FALSE, recursive = TRUE)

# Shared colour palette
pop_colours <- c(
  "AXG_AB" = "#E41A1C", "AXP_WB" = "#377EB8", "AXP_MK" = "#4DAF4A",
  "AXI_WB" = "#984EA3", "AXI_PG" = "#FF7F00", "AXX_AB" = "#A65628",
  "AXX_TA" = "#F781BF", "AXX_WB" = "#999999", "CLF_TP" = "#8DA0CB"  # removed CLF_LK, CLF_CK, CLF_OV, "AXX_BG
)

# Populations to exclude
POPS_REMOVE <- c("CLF_OV", "CLF_LK", "CLF_CK", "AXX_BG")

# Helper: convert vcfR GT to numeric dosage matrix
gt_to_dosage <- function(vcf_filt) {
  gt <- extract.gt(vcf_filt, element = "GT", as.numeric = FALSE)
  num <- apply(gt, 2, function(x) {
    x[x == "./."] <- NA
    x[x == "0/0"] <- 0
    x[x == "0/1"] <- 1
    x[x == "1/0"] <- 1
    x[x == "1/1"] <- 2
    as.numeric(x)
  })
  rownames(num) <- rownames(gt)
  num
}

# Helper: filter missingness, impute, run PCA
run_vcf_pca <- function(gt_num, miss_threshold = 0.8, label = "") {
  miss_per_site <- rowMeans(is.na(gt_num))
  gt_filt <- gt_num[miss_per_site <= miss_threshold, ]
  cat(label, "SNPs after", miss_threshold * 100, "% missingness filter:", nrow(gt_filt), "\n")
  gt_imp <- apply(gt_filt, 1, function(x) { x[is.na(x)] <- mean(x, na.rm = TRUE); x })
  cat(label, "PCA matrix:", nrow(gt_imp), "samples x", ncol(gt_imp), "SNPs\n")
  list(
    pca           = PCA(gt_imp, scale.unit = FALSE, ncp = 5, graph = FALSE),
    gt_imp        = gt_imp,
    miss_per_site = miss_per_site
  )
}

# Helper: build metadata from sample names
build_meta <- function(sample_names) {
  data.frame(sample = sample_names) %>%
    mutate(
      population = case_when(
        grepl("AXG",    sample) ~ "AXG_AB",
        grepl("AXP-WB", sample) ~ "AXP_WB",
        grepl("AXP-MK", sample) ~ "AXP_MK",
        grepl("AXI-WB", sample) ~ "AXI_WB",
        grepl("AXI-PG", sample) ~ "AXI_PG",
        grepl("AXX-AB", sample) ~ "AXX_AB",
        grepl("AXX-TA", sample) ~ "AXX_TA",
        grepl("AXX-WB", sample) ~ "AXX_WB",
        grepl("AXX-BG", sample) ~ "AXX_BG",
        grepl("CLF-LK", sample) ~ "CLF_LK",
        grepl("CLF-TP", sample) ~ "CLF_TP",
        grepl("CLF-CK", sample) ~ "CLF_CK",
        grepl("CLF-OV", sample) ~ "CLF_OV",
        TRUE ~ "Other"
      )
    )
}

# Helper: plot PCA
plot_vcf_pca_big <- function(pca_obj, meta, var_exp, title, subtitle = "") {
  pca_df <- as.data.frame(pca_obj$ind$coord[, 1:3]) %>%
    rownames_to_column("sample") %>%
    left_join(meta, by = "sample") %>%
    mutate(group = ifelse(grepl("CLF", population), "CLF", "Acanthoxyla"))
  
  centroids <- pca_df %>%
    group_by(population, group) %>%
    summarise(Dim.1 = mean(Dim.1), Dim.2 = mean(Dim.2), .groups = "drop")
  
  ggplot(pca_df, aes(x = Dim.1, y = Dim.2, colour = population)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey70", linewidth = 0.3) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey70", linewidth = 0.3) +
    geom_point(aes(shape = group), size = 3, alpha = 0.8) +
    geom_text_repel(
      data               = centroids,
      aes(label          = population),
      size               = 5,
      fontface           = "bold",
      show.legend        = FALSE,
      max.overlaps       = 100,
      force              = 8,
      force_pull         = 0.3,
      point.padding      = 3,
      box.padding        = 1,
      min.segment.length = 0,
      segment.colour     = "grey40",
      segment.size       = 0.4,
      seed               = 42,
      xlim               = c(-Inf, Inf),
      ylim               = c(-Inf, Inf)
    ) +
    scale_colour_manual(values = pop_colours, name = "Population") +
    scale_shape_manual(values = c("Acanthoxyla" = 16, "CLF" = 17), name = "Group") +
    theme_classic(base_size = 12) +
    theme(
      legend.position = "right",
      plot.margin     = margin(20, 40, 20, 40)
    ) +
    coord_cartesian(clip = "off") +               # prevent clipping of geoms
    labs(x        = paste0("PC1 (", var_exp[1], "%)"),
         y        = paste0("PC2 (", var_exp[2], "%)"),
         title    = title,
         subtitle = subtitle)
}

# 1. Load VCFs
cat("Loading CLI VCFs...\n")
cli_vcf  <- read.vcfR(CLI_VCF,  verbose = TRUE)
cli_vcf2 <- read.vcfR(CLI_VCF2, verbose = TRUE)
cat("VCF1 variants:", nrow(cli_vcf@gt),  "| Samples:", ncol(cli_vcf@gt)  - 1, "\n") #VCF1 variants: 178295 | Samples: 74 
cat("VCF2 variants:", nrow(cli_vcf2@gt), "| Samples:", ncol(cli_vcf2@gt) - 1, "\n") #VCF2 variants: 260192 | Samples: 74 

# 2. Filter samples — remove -H-, -M-, rogue AXP-WB-L, and unwanted populations
cli_samples <- colnames(cli_vcf@gt)[-1]

# build initial meta to identify populations to remove
cli_meta_all <- build_meta(cli_samples)
pops_to_drop <- cli_meta_all$sample[cli_meta_all$population %in% POPS_REMOVE]

cli_keep <- cli_samples[
  !grepl("-H-", cli_samples) &
    !grepl("-M-", cli_samples) &
    cli_samples != "AXP-WB-L" &
    !cli_samples %in% pops_to_drop
]

cat("CLI kept:", length(cli_keep), "| Removed:", length(cli_samples) - length(cli_keep), "\n")
cat("Removed samples:\n"); print(setdiff(cli_samples, cli_keep))

cli_vcf_filt  <- cli_vcf[,  c("FORMAT", cli_keep)]
cli_vcf_filt2 <- cli_vcf2[, c("FORMAT", cli_keep)]

# 3. Convert to numeric dosage
cli_gt_num  <- gt_to_dosage(cli_vcf_filt)
cli_gt_num2 <- gt_to_dosage(cli_vcf_filt2)
cat("CLI VCF1 missing proportion:", round(mean(is.na(cli_gt_num)),  3), "\n") #0.488
cat("CLI VCF2 missing proportion:", round(mean(is.na(cli_gt_num2)), 3), "\n") #0.219

# Check SNP availability at different missingness thresholds
cat("\nSNP counts at different missingness thresholds (VCF1):\n")
miss1 <- rowMeans(is.na(cli_gt_num))
cat("< 20% missing:", sum(miss1 < 0.20), "\n") #< 20% missing: 31635 
cat("< 30% missing:", sum(miss1 < 0.30), "\n") #< 30% missing: 47513 
cat("< 50% missing:", sum(miss1 < 0.50), "\n") #< 50% missing: 78856 
cat("< 80% missing:", sum(miss1 < 0.80), "\n") #< 80% missing: 169662 

# 4 & 5. Run PCA at multiple missingness thresholds
cli_pca80         <- run_vcf_pca(cli_gt_num,  miss_threshold = 0.8, label = "CLI minDP10 miss80")
cli_pca50         <- run_vcf_pca(cli_gt_num,  miss_threshold = 0.5, label = "CLI minDP10 miss50")
cli_pca30         <- run_vcf_pca(cli_gt_num,  miss_threshold = 0.3, label = "CLI minDP10 miss30")
cli_pca50_minDP3  <- run_vcf_pca(cli_gt_num2, miss_threshold = 0.5, label = "CLI minDP3 miss50")
cli_pca30_minDP3  <- run_vcf_pca(cli_gt_num2, miss_threshold = 0.3, label = "CLI minDP3 miss30")

cli_var_exp80        <- round(get_eig(cli_pca80$pca)[1:5,        "variance.percent"], 1)
cli_var_exp50        <- round(get_eig(cli_pca50$pca)[1:5,        "variance.percent"], 1)
cli_var_exp30        <- round(get_eig(cli_pca30$pca)[1:5,        "variance.percent"], 1)
cli_var_exp50_minDP3 <- round(get_eig(cli_pca50_minDP3$pca)[1:5, "variance.percent"], 1)
cli_var_exp30_minDP3 <- round(get_eig(cli_pca30_minDP3$pca)[1:5, "variance.percent"], 1)

cat("minDP10 miss80 variance explained (PC1-5):", cli_var_exp80,        "\n") #45.9 6.1 4.8 4.2 3.8 
cat("minDP10 miss50 variance explained (PC1-5):", cli_var_exp50,        "\n") #54 6.1 4.8 3.9 3.6 
cat("minDP10 miss30 variance explained (PC1-5):", cli_var_exp30,        "\n") #60.1 6.1 5 3.7 3.7
cat("minDP3  miss50 variance explained (PC1-5):", cli_var_exp50_minDP3, "\n") #53.9 5.6 4.2 3.4 3.2
cat("minDP3  miss30 variance explained (PC1-5):", cli_var_exp30_minDP3, "\n") #57.2 5.7 4.4 3.6 3.3

# 6. Metadata — built from kept samples only
cli_meta <- build_meta(rownames(cli_pca80$gt_imp))

# 7. Plot
cli_p_pca12_80 <- plot_vcf_pca(
  cli_pca80$pca, cli_meta, cli_var_exp80,
  title    = "CLI ref PCA (minDP10_maxDP200_miss80_minQ30)",
  subtitle = paste0(ncol(cli_pca80$gt_imp), " SNPs | ", nrow(cli_pca80$gt_imp), " samples")
)

cli_p_pca12_50 <- plot_vcf_pca(
  cli_pca50$pca, cli_meta, cli_var_exp50,
  title    = "CLI ref PCA (minDP10_maxDP200_miss50_minQ30)",
  subtitle = paste0(ncol(cli_pca50$gt_imp), " SNPs | ", nrow(cli_pca50$gt_imp), " samples")
)

cli_p_pca12_30 <- plot_vcf_pca(
  cli_pca30$pca, cli_meta, cli_var_exp30,
  title    = "CLI ref PCA (minDP10_maxDP200_miss30_minQ30)",
  subtitle = paste0(ncol(cli_pca30$gt_imp), " SNPs | ", nrow(cli_pca30$gt_imp), " samples")
)

cli_p_pca12_50_minDP3 <- plot_vcf_pca(
  cli_pca50_minDP3$pca, cli_meta, cli_var_exp50_minDP3,
  title    = "CLI ref PCA (minDP3_maxDP200_miss50_minQ30)",
  subtitle = paste0(ncol(cli_pca50_minDP3$gt_imp), " SNPs | ", nrow(cli_pca50_minDP3$gt_imp), " samples")
)

cli_p_pca12_30_minDP3 <- plot_vcf_pca(
  cli_pca30_minDP3$pca, cli_meta, cli_var_exp30_minDP3,
  title    = "CLI ref PCA (minDP3_maxDP200_miss30_minQ30)",
  subtitle = paste0(ncol(cli_pca30_minDP3$gt_imp), " SNPs | ", nrow(cli_pca30_minDP3$gt_imp), " samples")
)

cli_p_pca12_80
cli_p_pca12_50
cli_p_pca12_30
cli_p_pca12_50_minDP3
cli_p_pca12_30_minDP3

ggsave(file.path(OUT_PCA_CLI, "Cli_minDP10_maxDP200_miss80_minQ30_PCA_PC1v2.png"),  cli_p_pca12_80,        width = 6, height = 8, dpi = 300)
ggsave(file.path(OUT_PCA_CLI, "Cli_minDP10_maxDP200_miss50_minQ30_PCA_PC1v2.png"),  cli_p_pca12_50,        width = 10, height = 8, dpi = 300)
ggsave(file.path(OUT_PCA_CLI, "Cli_minDP10_maxDP200_miss30_minQ30_PCA_PC1v2.png"),  cli_p_pca12_30,        width = 10, height = 8, dpi = 300)
ggsave(file.path(OUT_PCA_CLI, "Cli_minDP3_maxDP200_miss50_minQ30_PCA_PC1v2.png"),   cli_p_pca12_50_minDP3, width = 10, height = 8, dpi = 300)
ggsave(file.path(OUT_PCA_CLI, "Cli_minDP3_maxDP200_miss30_minQ30_PCA_PC1v2.png"),   cli_p_pca12_30_minDP3, width = 10, height = 8, dpi = 300)

saveRDS(
  list(pca80 = cli_pca80$pca, pca50 = cli_pca50$pca,
       pca30 = cli_pca30$pca, meta  = cli_meta),
  file.path(OUT_PCA_CLI, "Cli_minDP10_maxDP200_minQ30_pca_results.rds")
)

# Load saved CLI PCA results
cli_pca_results <- readRDS(file.path(OUT_PCA_CLI, "Cli_minDP10_maxDP200_minQ30_pca_results.rds"))

cli_pca80 <- list(pca = cli_pca_results$pca80)
cli_pca50 <- list(pca = cli_pca_results$pca50)
cli_pca30 <- list(pca = cli_pca_results$pca30)
cli_meta  <- cli_pca_results$meta

# Recompute variance explained
cli_var_exp80 <- round(get_eig(cli_pca80$pca)[1:5, "variance.percent"], 1)
cli_var_exp50 <- round(get_eig(cli_pca50$pca)[1:5, "variance.percent"], 1)
cli_var_exp30 <- round(get_eig(cli_pca30$pca)[1:5, "variance.percent"], 1)

cat("CLI miss80 variance explained (PC1-5):", cli_var_exp80, "\n")
cat("CLI miss50 variance explained (PC1-5):", cli_var_exp50, "\n")
cat("CLI miss30 variance explained (PC1-5):", cli_var_exp30, "\n")

# Remove outlier samples
OUTLIERS <- c("V350313931_L03_34_AXX-WB-L-1", "V350293866_L02_33_AXX-WB-L-2")

# Remove outliers
cli_keep_filt <- cli_keep[!cli_keep %in% OUTLIERS]
cat("CLI samples remaining:", length(cli_keep_filt), "\n")

cli_vcf_filt_clean  <- cli_vcf[,  c("FORMAT", cli_keep_filt)]
cli_vcf_filt2_clean <- cli_vcf2[, c("FORMAT", cli_keep_filt)]

cli_gt_num_clean  <- gt_to_dosage(cli_vcf_filt_clean)
cli_gt_num2_clean <- gt_to_dosage(cli_vcf_filt2_clean)

cli_pca30_clean        <- run_vcf_pca(cli_gt_num_clean,  miss_threshold = 0.3, label = "CLI minDP10 miss30 no outliers")
cli_pca30_minDP3_clean <- run_vcf_pca(cli_gt_num2_clean, miss_threshold = 0.3, label = "CLI minDP3 miss30 no outliers")

cli_var_exp30_clean        <- round(get_eig(cli_pca30_clean$pca)[1:5,        "variance.percent"], 1)
cli_var_exp30_minDP3_clean <- round(get_eig(cli_pca30_minDP3_clean$pca)[1:5, "variance.percent"], 1)

cat("CLI minDP10 miss30 no outliers variance explained (PC1-5):", cli_var_exp30_clean,        "\n")
cat("CLI minDP3  miss30 no outliers variance explained (PC1-5):", cli_var_exp30_minDP3_clean, "\n")

cli_meta_clean <- build_meta(rownames(cli_pca30_clean$gt_imp))

cli_p_pca12_30_clean <- plot_vcf_pca_big(
  cli_pca30_clean$pca, cli_meta_clean, cli_var_exp30_clean,
  title    = "CLI ref PCA (minDP10_maxDP200_miss30_minQ30) - AXX_WB_L_1, AXX_WB_L_2 outliers removed",
  subtitle = paste0(ncol(cli_pca30_clean$gt_imp), " SNPs | ", nrow(cli_pca30_clean$gt_imp), " samples")
)

cli_p_pca12_30_minDP3_clean <- plot_vcf_pca_big(
  cli_pca30_minDP3_clean$pca, cli_meta_clean, cli_var_exp30_minDP3_clean,
  title    = "CLI ref PCA (minDP3_maxDP200_miss30_minQ30) - AXX_WB_L_1, AXX_WB_L_2 outliers removed",
  subtitle = paste0(ncol(cli_pca30_minDP3_clean$gt_imp), " SNPs | ", nrow(cli_pca30_minDP3_clean$gt_imp), " samples")
)

cli_p_pca12_30_clean
cli_p_pca12_30_minDP3_clean

ggsave(file.path(OUT_PCA_CLI, "Cli_minDP10_maxDP200_miss30_minQ30_noOutliers_PCA_PC1v2.png"),
       cli_p_pca12_30_clean, width = 13, height = 10, dpi = 300)
ggsave(file.path(OUT_PCA_CLI, "Cli_minDP3_maxDP200_miss30_minQ30_noOutliers_PCA_PC1v2.png"),
       cli_p_pca12_30_minDP3_clean, width = 12, height = 10, dpi = 300)



## (D) PCA with RNA-seq samples, AXX, CLF-TP ----------------------------------

CLI_VCF_MISS90 <- "/nesi/nobackup/ga02470/rnaseq_map/bcftools_cli/vcf/filtered/all_samples_legs_noCLM_minDP10_maxDP200_miss90.recode.vcf.gz"
OUT_PCA_CLI_RETAINED <- "/nesi/nobackup/ga02470/rnaseq_map/bcftools_cli/pca_retainedPops"
dir.create(OUT_PCA_CLI_RETAINED, showWarnings = FALSE, recursive = TRUE)

# Keeping following populations for PCA plot
POPS_KEEP <- c("AXP_WB", "AXG_AB", "AXI_PG", "AXI_WB", "CLF_TP",
               "AXX_AB", "AXX_TA", "AXP_MK")

pop_colours_retained <- pop_colours[names(pop_colours) %in% POPS_KEEP]

# 1. Load VCF
cat("Loading CLI VCF (miss90)...\n")
cli_vcf_r90 <- read.vcfR(CLI_VCF_MISS90, verbose = TRUE)
cat("Variants:", nrow(cli_vcf_r90@gt), "| Samples:", ncol(cli_vcf_r90@gt) - 1, "\n")
# Variants: 299179 | Samples: 74 

# 2. Filter samples to retained populations only (only legs)
cli_samples_r90  <- colnames(cli_vcf_r90@gt)[-1]
cli_meta_all_r90 <- build_meta(cli_samples_r90)
cli_meta_all_r90

cli_keep_r90 <- cli_meta_all_r90$sample[
  cli_meta_all_r90$population %in% POPS_KEEP &
    !grepl("-H-|-M-", cli_meta_all_r90$sample) &
    cli_meta_all_r90$sample != "AXP-WB-L"
]
cli_keep_r90

cat("CLI populations kept:\n"); print(table(cli_meta_all_r90$population[cli_meta_all_r90$sample %in% cli_keep_r90]))
## AXG_AB AXI_PG AXI_WB AXP_MK AXP_WB AXX_AB AXX_TA CLF_TP 
## 5      5      4      4      5      5      5     5 

cli_vcf_filt_r90 <- cli_vcf_r90[, c("FORMAT", cli_keep_r90)]
cli_vcf_filt_r90

# 3. Convert to numeric dosage
cli_gt_num_r90 <- gt_to_dosage(cli_vcf_filt_r90)
cat("CLI missing data proportion:", round(mean(is.na(cli_gt_num_r90)), 3), "\n")

# 4. Run PCA filtering to miss90 at site level
cli_pca_r90 <- run_vcf_pca(cli_gt_num_r90, miss_threshold = 0.1, label = "CLI retainedPops miss90")
## CLI retainedPops miss90 PCA matrix: 38 samples x 23561 SNPs

cli_var_exp_r90 <- round(get_eig(cli_pca_r90$pca)[1:5, "variance.percent"], 1)
cat("CLI retainedPops variance explained (PC1-5):", cli_var_exp_r90, "\n")

# 5. Metadata
cli_meta_r90 <- build_meta(rownames(cli_pca_r90$gt_imp))

# 6. Plot
# Define shape groups for the ones used for RNA-seq HEB analysis and those not used
SHAPE_GROUP_A <- c("AXP_WB", "AXG_AB", "AXI_WB", "AXI_PG")

# Custom plot function with two shape groups
plot_vcf_pca_retained <- function(pca_obj, meta, var_exp, title, subtitle = "") {
  pca_df <- as.data.frame(pca_obj$ind$coord[, 1:3]) %>%
    rownames_to_column("sample") %>%
    left_join(meta, by = "sample") %>%
    mutate(shape_group = ifelse(population %in% SHAPE_GROUP_A,
                                "Downstream HEB analysis", "Other populations"))
  
  ggplot(pca_df, aes(x = Dim.1, y = Dim.2, colour = population)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey70", linewidth = 0.3) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey70", linewidth = 0.3) +
    geom_point(aes(shape = shape_group), size = 3, alpha = 0.8) +
    scale_colour_manual(values = pop_colours_retained, name = "Population") +
    scale_shape_manual(values = c("Downstream HEB analysis" = 17, "Other populations" = 16),
                       name = "Group") +
    theme_classic(base_size = 12) +
    theme(legend.position = "right") +
    labs(x        = paste0("PC1 (", var_exp[1], "%)"),
         y        = paste0("PC2 (", var_exp[2], "%)"),
         title    = title,
         subtitle = subtitle)
}

cli_p_pca_r90 <- plot_vcf_pca_retained(
  cli_pca_r90$pca, cli_meta_r90, cli_var_exp_r90,
  title    = "CLI ref PCA - retained populations (minDP10_maxDP200_miss90_minQ30)",
  subtitle = paste0(ncol(cli_pca_r90$gt_imp), " SNPs | ", nrow(cli_pca_r90$gt_imp), " samples")
)

cli_p_pca_r90

ggsave(file.path(OUT_PCA_CLI_RETAINED, "Cli_retainedPops_minDP10_maxDP200_miss90_minQ30_PCA_PC1v2.pdf"),
       cli_p_pca_r90, width = 10, height = 8)
saveRDS(list(pca = cli_pca_r90$pca, meta = cli_meta_r90),
        file.path(OUT_PCA_CLI_RETAINED, "Cli_retainedPops_minDP10_maxDP200_miss90_minQ30_pca_results.rds"))



# 4. PCA with AXX_A1 reference -------------------------------------------------


## (A) VCF stats plots - AXX_A1 reference ------------------------------------

AXX_STATS_DIR <- "/nesi/nobackup/ga02470/rnaseq_map/bcftools_axxA1/vcf/vcf_stats"

axx_var_qual <- read_delim(file.path(AXX_STATS_DIR, "subset.lqual"), delim = "\t",
                           col_names = c("chr", "pos", "qual"), skip = 1)

axx_p_qual <- ggplot(axx_var_qual, aes(qual)) +
  geom_density(fill = "dodgerblue1", colour = "black", alpha = 0.3) +
  geom_vline(xintercept = 30, linetype = "dashed", colour = "red") +
  annotate("text", x = 35, y = Inf, label = "Q30", colour = "red", vjust = 2, hjust = 0, size = 3) +
  theme_classic() + xlim(0, 1000) +
  labs(title = "AXX_A1 ref — site quality", x = "Phred quality score", y = "Density")

axx_p_qual
ggsave(file.path(AXX_STATS_DIR, "p_qual.pdf"), axx_p_qual, width = 10, height = 8)

axx_var_depth <- read_delim(file.path(AXX_STATS_DIR, "subset.ldepth.mean"), delim = "\t",
                            col_names = c("chr", "pos", "mean_depth", "var_depth"), skip = 1)
cat("AXX depth summary:\n"); print(summary(axx_var_depth$mean_depth))

axx_p_depth <- ggplot(axx_var_depth, aes(mean_depth)) +
  geom_density(fill = "dodgerblue1", colour = "black", alpha = 0.3) +
  geom_vline(xintercept = c(5, 200), linetype = "dashed", colour = "red") +
  annotate("text", x = 6,   y = Inf, label = "min", colour = "red", vjust = 2, hjust = 0, size = 3) +
  annotate("text", x = 201, y = Inf, label = "max", colour = "red", vjust = 2, hjust = 0, size = 3) +
  theme_classic() +
  xlim(0, quantile(axx_var_depth$mean_depth, 0.99)) +
  labs(title = "AXX_A1 ref — mean depth per site", x = "Mean depth", y = "Density")

axx_p_depth
ggsave(file.path(AXX_STATS_DIR, "p_depth.pdf"), axx_p_depth, width = 10, height = 8)

axx_var_miss <- read_delim(file.path(AXX_STATS_DIR, "subset.lmiss"), delim = "\t",
                           col_names = c("chr", "pos", "nchr", "nfiltered", "nmiss", "fmiss"), skip = 1)
cat("AXX site missingness summary:\n"); print(summary(axx_var_miss$fmiss))

axx_p_miss_site <- ggplot(axx_var_miss, aes(fmiss)) +
  geom_density(fill = "dodgerblue1", colour = "black", alpha = 0.3) +
  theme_classic() +
  labs(title = "AXX_A1 ref — missingness per site", x = "Proportion missing", y = "Density")

axx_p_miss_site
ggsave(file.path(AXX_STATS_DIR, "p_miss_site.pdf"), axx_p_miss_site, width = 10, height = 8)

axx_var_freq <- read_delim(file.path(AXX_STATS_DIR, "subset.frq"), delim = "\t",
                           col_names = c("chr", "pos", "nalleles", "nchr", "a1", "a2"), skip = 1)
axx_var_freq$maf <- axx_var_freq %>% dplyr::select(a1, a2) %>% apply(1, function(z) min(z))
cat("AXX MAF summary:\n"); print(summary(axx_var_freq$maf))

axx_p_maf <- ggplot(axx_var_freq, aes(maf)) +
  geom_density(fill = "dodgerblue1", colour = "black", alpha = 0.3) +
  theme_classic() +
  labs(title = "AXX_A1 ref — minor allele frequency", x = "MAF", y = "Density")

axx_p_maf
ggsave(file.path(AXX_STATS_DIR, "p_maf.pdf"), axx_p_maf, width = 10, height = 8)

axx_ind_depth <- read_delim(file.path(AXX_STATS_DIR, "subset.idepth"), delim = "\t",
                            col_names = c("ind", "nsites", "depth"), skip = 1) %>%
  mutate(lineage = case_when(
    grepl("AXG", ind) ~ "AXG", grepl("AXP", ind) ~ "AXP",
    grepl("AXI", ind) ~ "AXI", grepl("AXX", ind) ~ "AXX",
    grepl("CLF", ind) ~ "CLF", grepl("CLM", ind) ~ "CLM",
    TRUE ~ "Other"
  ))
cat("AXX individual depth summary:\n"); print(summary(axx_ind_depth$depth))

axx_p_ind_depth <- ggplot(axx_ind_depth, aes(x = reorder(ind, lineage), y = depth, fill = lineage)) +
  geom_col(alpha = 0.8) +
  scale_fill_brewer(palette = "Set2") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 5)) +
  ylim(0, 2) +
  labs(title = "AXX_A1 ref — mean depth per individual", x = NULL, y = "Mean depth", fill = "Lineage")

axx_p_ind_depth
ggsave(file.path(AXX_STATS_DIR, "p_ind_depth.pdf"), axx_p_ind_depth, width = 14, height = 8)

# Heterozygosity
axx_ind_het <- read_delim(file.path(AXX_STATS_DIR, "subset.het"), delim = "\t",
                          col_names = c("ind", "ho", "he", "nsites", "f"), skip = 1) %>%
  mutate(lineage = case_when(
    grepl("AXG", ind) ~ "AXG", grepl("AXP", ind) ~ "AXP",
    grepl("AXI", ind) ~ "AXI", grepl("AXX", ind) ~ "AXX",
    grepl("CLF", ind) ~ "CLF", grepl("CLM", ind) ~ "CLM",
    TRUE ~ "Other"
  ))
cat("AXX inbreeding F summary:\n"); print(summary(axx_ind_het$f))

axx_p_het <- ggplot(axx_ind_het, aes(x = reorder(ind, f), y = f, fill = lineage)) +
  geom_col(alpha = 0.8) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "black") +
  scale_fill_brewer(palette = "Set2") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 5)) +
  labs(title = "AXX_A1 ref — inbreeding coefficient per individual", x = NULL, y = "F", fill = "Lineage")

axx_p_het
ggsave(file.path(AXX_STATS_DIR, "p_het.pdf"), axx_p_het, width = 14, height = 8)


## (B) PCA all populations - AXX_A1 reference ------------

AXX_VCF <- "/nesi/nobackup/ga02470/rnaseq_map/bcftools_axxA1/vcf/filtered/all_samples_legs_noCLM_minDP10_maxDP200_miss80.recode.vcf.gz"
AXX_VCF2  <- "/nesi/nobackup/ga02470/rnaseq_map/bcftools_axxA1/vcf/filtered/all_samples_legs_noCLM_minDP3_maxDP200_miss50.recode.vcf.gz"


OUT_PCA_AXX <- "/nesi/nobackup/ga02470/rnaseq_map/bcftools_axxA1/pca"
dir.create(OUT_PCA_AXX, showWarnings = FALSE, recursive = TRUE)

# 1. Load AXX VCF
cat("Loading AXX_A1 VCF...\n")
axx_vcf <- read.vcfR(AXX_VCF, verbose = TRUE)
axx_vcf2 <- read.vcfR(AXX_VCF2, verbose = TRUE)

cat("Variants:", nrow(axx_vcf@gt), "| Samples:", ncol(axx_vcf@gt) - 1, "\n") #Variants: 166246 | Samples: 74 
cat("Variants:", nrow(axx_vcf2@gt), "| Samples:", ncol(axx_vcf2@gt) - 1, "\n") #Variants: 248160 | Samples: 74 

# 2. Filter samples
axx_samples <- colnames(axx_vcf@gt)[-1]
axx_keep <- axx_samples[!grepl("-H-", axx_samples) & !grepl("-M-", axx_samples) & axx_samples != "AXP-WB-L"]
cat("AXX kept:", length(axx_keep), "| Removed:", length(axx_samples) - length(axx_keep), "\n")
cat("AXX removed:\n"); print(setdiff(axx_samples, axx_keep))

axx_vcf_filt <- axx_vcf[, c("FORMAT", axx_keep)]
axx_vcf_filt2 <- axx_vcf2[, c("FORMAT", axx_keep)]

# 3. Convert to numeric
axx_gt_num <- gt_to_dosage(axx_vcf_filt)
axx_gt_num2 <- gt_to_dosage(axx_vcf_filt2)

cat("AXX missing data proportion:", round(mean(is.na(axx_gt_num)), 3), "\n") #0.547
cat("AXX missing data proportion:", round(mean(is.na(axx_gt_num2)), 3), "\n") #0.327


# 4 & 5. Filter missingness, impute, run PCA — 80% and 50% thresholds
axx_pca80 <- run_vcf_pca(axx_gt_num, miss_threshold = 0.8, label = "AXX miss80")
axx_pca50 <- run_vcf_pca(axx_gt_num, miss_threshold = 0.5, label = "AXX miss50")
axx_pca50_minDP3 <- run_vcf_pca(axx_gt_num2, miss_threshold = 0.5, label = "AXX miss50")

axx_var_exp80 <- round(get_eig(axx_pca80$pca)[1:5, "variance.percent"], 1)
axx_var_exp50 <- round(get_eig(axx_pca50$pca)[1:5, "variance.percent"], 1)
axx_var_exp50_minDP3 <- round(get_eig(axx_pca50_minDP3$pca)[1:5, "variance.percent"], 1)

cat("AXX miss80 variance explained (PC1-5):", axx_var_exp80, "\n") #47.9 5.7 4.2 4.1 3.3 
cat("AXX miss50 variance explained (PC1-5):", axx_var_exp50, "\n") #58.8 5.5 4.1 3.7 3.1
cat("AXX miss50 variance explained (PC1-5):", axx_var_exp50_minDP3, "\n") #57.3 5 3.6 3.4 2.8


# 6. Metadata
axx_meta <- build_meta(rownames(axx_pca80$gt_imp))

# 7. Plot
axx_p_pca12_80 <- plot_vcf_pca(
  axx_pca80$pca, axx_meta, axx_var_exp80,
  title    = "AXX_A1 ref PCA (minDP10_maxDP200_miss80_minQ30)",
  subtitle = paste0(ncol(axx_pca80$gt_imp), " SNPs | ", nrow(axx_pca80$gt_imp), " samples")
)

axx_p_pca12_50 <- plot_vcf_pca(
  axx_pca50$pca, axx_meta, axx_var_exp50,
  title    = "AXX_A1 ref PCA (minDP10_maxDP200_miss50_minQ30)",
  subtitle = paste0(ncol(axx_pca50$gt_imp), " SNPs | ", nrow(axx_pca50$gt_imp), " samples")
)

axx_p_pca12_50_minDP3 <- plot_vcf_pca(
  axx_pca50_minDP3$pca, axx_meta, axx_var_exp50_minDP3,
  title    = "AXX_A1 ref PCA (minDP10_maxDP200_miss50_minQ30)",
  subtitle = paste0(ncol(axx_pca50_minDP3$gt_imp), " SNPs | ", nrow(axx_pca50_minDP3$gt_imp), " samples")
)

axx_p_pca12_80
axx_p_pca12_50
axx_p_pca12_50_minDP3

ggsave(file.path(OUT_PCA_AXX, "AxxA1_minDP10_maxDP200_miss80_minQ30_PCA_PC1v2.pdf"), axx_p_pca12_80, width = 10, height = 8)
ggsave(file.path(OUT_PCA_AXX, "AxxA1_minDP10_maxDP200_miss50_minQ30_PCA_PC1v2.pdf"), axx_p_pca12_50, width = 10, height = 8)


## (C) PCA RNA-seq samples - AXX_A1 ref -----------

AXX_VCF  <- "/nesi/nobackup/ga02470/rnaseq_map/bcftools_axxA1/vcf/filtered/all_samples_legs_noCLM_minDP10_maxDP200_miss80.recode.vcf.gz"
AXX_VCF2 <- "/nesi/nobackup/ga02470/rnaseq_map/bcftools_axxA1/vcf/filtered/all_samples_legs_noCLM_minDP3_maxDP200_miss50.recode.vcf.gz"

OUT_PCA_AXX <- "/nesi/nobackup/ga02470/rnaseq_map/bcftools_axxA1/pca_RNAseq_pop"
dir.create(OUT_PCA_AXX, showWarnings = FALSE, recursive = TRUE)

# Populations to exclude
POPS_REMOVE <- c("CLF_OV", "CLF_LK", "CLF_CK", "AXX_BG")

# 1. Load AXX VCFs
cat("Loading AXX_A1 VCFs...\n")
axx_vcf  <- read.vcfR(AXX_VCF,  verbose = TRUE)
axx_vcf2 <- read.vcfR(AXX_VCF2, verbose = TRUE)
cat("VCF1 variants:", nrow(axx_vcf@gt),  "| Samples:", ncol(axx_vcf@gt)  - 1, "\n") #166246 | 74
cat("VCF2 variants:", nrow(axx_vcf2@gt), "| Samples:", ncol(axx_vcf2@gt) - 1, "\n") #248160 | 74

# 2. Filter samples — remove -H-, -M-, rogue AXP-WB-L, and unwanted populations
axx_samples     <- colnames(axx_vcf@gt)[-1]
axx_meta_all    <- build_meta(axx_samples)
pops_to_drop    <- axx_meta_all$sample[axx_meta_all$population %in% POPS_REMOVE]

axx_keep <- axx_samples[
  !grepl("-H-", axx_samples) &
    !grepl("-M-", axx_samples) &
    axx_samples != "AXP-WB-L" &
    !axx_samples %in% pops_to_drop
]

cat("AXX kept:", length(axx_keep), "| Removed:", length(axx_samples) - length(axx_keep), "\n")
cat("AXX removed:\n"); print(setdiff(axx_samples, axx_keep))

axx_vcf_filt  <- axx_vcf[,  c("FORMAT", axx_keep)]
axx_vcf_filt2 <- axx_vcf2[, c("FORMAT", axx_keep)]

# 3. Convert to numeric dosage
axx_gt_num  <- gt_to_dosage(axx_vcf_filt)
axx_gt_num2 <- gt_to_dosage(axx_vcf_filt2)
cat("AXX VCF1 missing proportion:", round(mean(is.na(axx_gt_num)),  3), "\n") #0.547
cat("AXX VCF2 missing proportion:", round(mean(is.na(axx_gt_num2)), 3), "\n") #0.327

# Check SNP availability at different missingness thresholds
cat("\nSNP counts at different missingness thresholds (VCF1):\n")
miss1 <- rowMeans(is.na(axx_gt_num))
cat("< 20% missing:", sum(miss1 < 0.20), "\n")
cat("< 30% missing:", sum(miss1 < 0.30), "\n")
cat("< 50% missing:", sum(miss1 < 0.50), "\n")
cat("< 80% missing:", sum(miss1 < 0.80), "\n")

# 4 & 5. Run PCA at multiple missingness thresholds
axx_pca80        <- run_vcf_pca(axx_gt_num,  miss_threshold = 0.8, label = "AXX minDP10 miss80")
axx_pca50        <- run_vcf_pca(axx_gt_num,  miss_threshold = 0.5, label = "AXX minDP10 miss50")
axx_pca30        <- run_vcf_pca(axx_gt_num,  miss_threshold = 0.3, label = "AXX minDP10 miss30")
axx_pca50_minDP3 <- run_vcf_pca(axx_gt_num2, miss_threshold = 0.5, label = "AXX minDP3  miss50")
axx_pca30_minDP3 <- run_vcf_pca(axx_gt_num2, miss_threshold = 0.3, label = "AXX minDP3  miss30")

axx_var_exp80        <- round(get_eig(axx_pca80$pca)[1:5,        "variance.percent"], 1)
axx_var_exp50        <- round(get_eig(axx_pca50$pca)[1:5,        "variance.percent"], 1)
axx_var_exp30        <- round(get_eig(axx_pca30$pca)[1:5,        "variance.percent"], 1)
axx_var_exp50_minDP3 <- round(get_eig(axx_pca50_minDP3$pca)[1:5, "variance.percent"], 1)
axx_var_exp30_minDP3 <- round(get_eig(axx_pca30_minDP3$pca)[1:5, "variance.percent"], 1)

cat("minDP10 miss80 variance explained (PC1-5):", axx_var_exp80,        "\n")
cat("minDP10 miss50 variance explained (PC1-5):", axx_var_exp50,        "\n")
cat("minDP10 miss30 variance explained (PC1-5):", axx_var_exp30,        "\n")
cat("minDP3  miss50 variance explained (PC1-5):", axx_var_exp50_minDP3, "\n")
cat("minDP3  miss30 variance explained (PC1-5):", axx_var_exp30_minDP3, "\n")

# 6. Metadata
axx_meta <- build_meta(rownames(axx_pca80$gt_imp))

# 7. Plot
axx_p_pca12_80 <- plot_vcf_pca(
  axx_pca80$pca, axx_meta, axx_var_exp80,
  title    = "AXX_A1 ref PCA (minDP10_maxDP200_miss80_minQ30)",
  subtitle = paste0(ncol(axx_pca80$gt_imp), " SNPs | ", nrow(axx_pca80$gt_imp), " samples")
)

axx_p_pca12_50 <- plot_vcf_pca(
  axx_pca50$pca, axx_meta, axx_var_exp50,
  title    = "AXX_A1 ref PCA (minDP10_maxDP200_miss50_minQ30)",
  subtitle = paste0(ncol(axx_pca50$gt_imp), " SNPs | ", nrow(axx_pca50$gt_imp), " samples")
)

axx_p_pca12_30 <- plot_vcf_pca(
  axx_pca30$pca, axx_meta, axx_var_exp30,
  title    = "AXX_A1 ref PCA (minDP10_maxDP200_miss30_minQ30)",
  subtitle = paste0(ncol(axx_pca30$gt_imp), " SNPs | ", nrow(axx_pca30$gt_imp), " samples")
)

axx_p_pca12_50_minDP3 <- plot_vcf_pca(
  axx_pca50_minDP3$pca, axx_meta, axx_var_exp50_minDP3,
  title    = "AXX_A1 ref PCA (minDP3_maxDP200_miss50_minQ30)",
  subtitle = paste0(ncol(axx_pca50_minDP3$gt_imp), " SNPs | ", nrow(axx_pca50_minDP3$gt_imp), " samples")
)

axx_p_pca12_30_minDP3 <- plot_vcf_pca(
  axx_pca30_minDP3$pca, axx_meta, axx_var_exp30_minDP3,
  title    = "AXX_A1 ref PCA (minDP3_maxDP200_miss30_minQ30)",
  subtitle = paste0(ncol(axx_pca30_minDP3$gt_imp), " SNPs | ", nrow(axx_pca30_minDP3$gt_imp), " samples")
)

axx_p_pca12_80
axx_p_pca12_50
axx_p_pca12_30
axx_p_pca12_50_minDP3
axx_p_pca12_30_minDP3

ggsave(file.path(OUT_PCA_AXX, "AxxA1_minDP10_maxDP200_miss80_minQ30_PCA_PC1v2.png"), axx_p_pca12_80,        width = 10, height = 8, dpi = 300)
ggsave(file.path(OUT_PCA_AXX, "AxxA1_minDP10_maxDP200_miss50_minQ30_PCA_PC1v2.png"), axx_p_pca12_50,        width = 10, height = 8, dpi = 300)
ggsave(file.path(OUT_PCA_AXX, "AxxA1_minDP10_maxDP200_miss30_minQ30_PCA_PC1v2.png"), axx_p_pca12_30,        width = 10, height = 8, dpi = 300)
ggsave(file.path(OUT_PCA_AXX, "AxxA1_minDP3_maxDP200_miss50_minQ30_PCA_PC1v2.png"),  axx_p_pca12_50_minDP3, width = 10, height = 8, dpi = 300)
ggsave(file.path(OUT_PCA_AXX, "AxxA1_minDP3_maxDP200_miss30_minQ30_PCA_PC1v2.png"),  axx_p_pca12_30_minDP3, width = 10, height = 8, dpi = 300)

saveRDS(
  list(pca80 = axx_pca80$pca, pca50 = axx_pca50$pca,
       pca30 = axx_pca30$pca, meta  = axx_meta),
  file.path(OUT_PCA_AXX, "AxxA1_minDP10_maxDP200_minQ30_pca_results.rds")
)

## (D) PCA with RNA-seq samples, AXX, CLF-TP - AXX_A1 ref ---------------------

AXX_VCF_MISS90 <- "/nesi/nobackup/ga02470/rnaseq_map/bcftools_axxA1/vcf/filtered/all_samples_legs_noCLM_minDP10_maxDP200_miss90.recode.vcf.gz"

OUT_PCA_AXX_RETAINED <- "/nesi/nobackup/ga02470/rnaseq_map/bcftools_axxA1/pca_retainedPops"
dir.create(OUT_PCA_AXX_RETAINED, showWarnings = FALSE, recursive = TRUE)

# Keeping following populations for PCA plot
POPS_KEEP <- c("AXP_WB", "AXG_AB", "AXI_PG", "AXI_WB", "CLF_TP",
               "AXX_AB", "AXX_TA", "AXP_MK")

pop_colours_retained <- pop_colours[names(pop_colours) %in% POPS_KEEP]

# 1. Load VCF
axx_vcf_r90 <- read.vcfR(AXX_VCF_MISS90, verbose = TRUE)
cat("Variants:", nrow(axx_vcf_r90@gt), "| Samples:", ncol(axx_vcf_r90@gt) - 1, "\n")
## Variants: 285896 | Samples: 74 

# 2. Filter samples to retained populations only (only legs)
axx_samples_r90  <- colnames(axx_vcf_r90@gt)[-1]
axx_meta_all_r90 <- build_meta(axx_samples_r90)
axx_meta_all_r90

axx_keep_r90 <- axx_meta_all_r90$sample[
  axx_meta_all_r90$population %in% POPS_KEEP &
    !grepl("-H-|-M-", axx_meta_all_r90$sample) &
    axx_meta_all_r90$sample != "AXP-WB-L"
]
axx_keep_r90

cat("AXX populations kept:\n"); print(table(axx_meta_all_r90$population[axx_meta_all_r90$sample %in% axx_keep_r90]))
#AXG_AB AXI_PG AXI_WB AXP_MK AXP_WB AXX_AB AXX_TA CLF_TP 
#5      5      4      4      5      5      5      5

axx_vcf_filt_r90 <- axx_vcf_r90[, c("FORMAT", axx_keep_r90)]
axx_vcf_filt_r90

# 3. Convert to numeric dosage
axx_gt_num_r90 <- gt_to_dosage(axx_vcf_filt_r90)
cat("AXX missing data proportion:", round(mean(is.na(axx_gt_num_r90)), 3), "\n")

# 4. Run PCA filtering to miss90 at site level
axx_pca_r90 <- run_vcf_pca(axx_gt_num_r90, miss_threshold = 0.1, label = "AXX retainedPops miss90")
# AXX retainedPops miss90 PCA matrix: 38 samples x 22357 SNPs
axx_var_exp_r90 <- round(get_eig(axx_pca_r90$pca)[1:5, "variance.percent"], 1)
cat("AXX retainedPops variance explained (PC1-5):", axx_var_exp_r90, "\n")
# AXX retainedPops variance explained (PC1-5): 64.5 6.9 6.1 5 3.7 


# 5. Metadata
axx_meta_r90 <- build_meta(rownames(axx_pca_r90$gt_imp))

# 6. Plot (reuses SHAPE_GROUP_A and plot_vcf_pca_retained() already defined above)
axx_p_pca_r90 <- plot_vcf_pca_retained(
  axx_pca_r90$pca, axx_meta_r90, axx_var_exp_r90,
  title    = "AXX_A1 ref PCA - retained populations (minDP10_maxDP200_miss90_minQ30)",
  subtitle = paste0(ncol(axx_pca_r90$gt_imp), " SNPs | ", nrow(axx_pca_r90$gt_imp), " samples")
)

axx_p_pca_r90

ggsave(file.path(OUT_PCA_AXX_RETAINED, "AxxA1_retainedPops_minDP10_maxDP200_miss90_minQ30_PCA_PC1v2.pdf"),
       axx_p_pca_r90, width = 10, height = 8)

saveRDS(list(pca = axx_pca_r90$pca, meta = axx_meta_r90),
        file.path(OUT_PCA_AXX_RETAINED, "AxxA1_retainedPops_minDP10_maxDP200_miss90_minQ30_pca_results.rds"))



# 5. PCA - Only Acanthoxyla --------------------------------------------------

axx_raw_vcf <- "/nesi/nobackup/ga02470/rnaseq_map/bcftools_axxA1/vcf/filtered/all_samples_legs_noCLM_noAXXBG_minDP10_maxDP200_miss50.recode.vcf"
cli_raw_vcf <- "/nesi/nobackup/ga02470/rnaseq_map/bcftools_cli/vcf/filtered/all_samples_legs_noCLM_noAXXBG_minDP10_maxDP200_miss50.recode.vcf"

# CLF_*/AXX_BG already removed at the VCF level via vcftools --keep — this
# list is a safety net for anything that slipped through
POPS_REMOVE <- c("CLF_OV", "CLF_LK", "CLF_CK", "AXX_BG")

run_full_pca_pipeline <- function(vcf_path, out_dir, ref_label) {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  
  # 1. Load VCF
  cat("\n==", ref_label, "==\n")
  cat("Loading filtered VCF (no CLF/AXX-BG, minDP10_maxDP200_miss50)...\n")
  vcf <- read.vcfR(vcf_path, verbose = TRUE)
  cat("Variants:", nrow(vcf@gt), "| Samples:", ncol(vcf@gt) - 1, "\n")
  
  # 2. Filter samples — remove -H-, -M-, rogue AXP-WB-L, and any remaining unwanted pops
  samples  <- colnames(vcf@gt)[-1]
  meta_all <- build_meta(samples)
  pops_to_drop <- meta_all$sample[meta_all$population %in% POPS_REMOVE]
  
  keep <- samples[
    !grepl("-H-", samples) &
      !grepl("-M-", samples) &
      samples != "AXP-WB-L" &
      !samples %in% pops_to_drop
  ]
  
  cat("Kept:", length(keep), "| Removed:", length(samples) - length(keep), "\n")
  cat("Removed:\n"); print(setdiff(samples, keep))
  
  vcf_filt <- vcf[, c("FORMAT", keep)]
  
  # 3. Convert to numeric dosage
  gt_num <- gt_to_dosage(vcf_filt)
  cat("Missing proportion:", round(mean(is.na(gt_num)), 3), "\n")
  
  miss <- rowMeans(is.na(gt_num))
  cat("\nSNP counts at different missingness thresholds:\n")
  cat("< 20% missing:", sum(miss < 0.20), "\n")
  cat("< 30% missing:", sum(miss < 0.30), "\n")
  cat("< 50% missing:", sum(miss < 0.50), "\n")
  
  # 4 & 5. Run PCA at multiple missingness thresholds
  pca50 <- run_vcf_pca(gt_num, miss_threshold = 0.5, label = paste(ref_label, "minDP10 miss50"))
  pca30 <- run_vcf_pca(gt_num, miss_threshold = 0.3, label = paste(ref_label, "minDP10 miss30"))
  pca20 <- run_vcf_pca(gt_num, miss_threshold = 0.2, label = paste(ref_label, "minDP10 miss20"))
  pca10 <- run_vcf_pca(gt_num, miss_threshold = 0.1, label = paste(ref_label, "minDP10 miss10"))
  
  var_exp50 <- round(get_eig(pca50$pca)[1:5, "variance.percent"], 1)
  var_exp30 <- round(get_eig(pca30$pca)[1:5, "variance.percent"], 1)
  var_exp20 <- round(get_eig(pca20$pca)[1:5, "variance.percent"], 1)
  var_exp10 <- round(get_eig(pca10$pca)[1:5, "variance.percent"], 1)
  
  cat("minDP10 miss50 variance explained (PC1-5):", var_exp50, "\n")
  cat("minDP10 miss30 variance explained (PC1-5):", var_exp30, "\n")
  cat("minDP10 miss20 variance explained (PC1-5):", var_exp20, "\n")
  cat("minDP10 miss10 variance explained (PC1-5):", var_exp10, "\n")
  
  # 6. Metadata
  meta <- build_meta(rownames(pca50$gt_imp))
  
  # 7. Plot
  p_pca12_50 <- plot_vcf_pca(
    pca50$pca, meta, var_exp50,
    title    = paste0(ref_label, " ref PCA - no CLF/AXX-BG (minDP10_maxDP200_miss50_minQ30)"),
    subtitle = paste0(ncol(pca50$gt_imp), " SNPs | ", nrow(pca50$gt_imp), " samples")
  )
  p_pca12_30 <- plot_vcf_pca(
    pca30$pca, meta, var_exp30,
    title    = paste0(ref_label, " ref PCA - no CLF/AXX-BG (minDP10_maxDP200_miss30_minQ30)"),
    subtitle = paste0(ncol(pca30$gt_imp), " SNPs | ", nrow(pca30$gt_imp), " samples")
  )
  p_pca12_20 <- plot_vcf_pca(
    pca20$pca, meta, var_exp20,
    title    = paste0(ref_label, " ref PCA - no CLF/AXX-BG (minDP10_maxDP200_miss20_minQ30)"),
    subtitle = paste0(ncol(pca20$gt_imp), " SNPs | ", nrow(pca20$gt_imp), " samples")
  )
  
  p_pca12_10 <- plot_vcf_pca(
    pca10$pca, meta, var_exp10,
    title    = paste0(ref_label, " ref PCA - no CLF/AXX-BG (minDP10_maxDP200_miss10_minQ30)"),
    subtitle = paste0(ncol(pca10$gt_imp), " SNPs | ", nrow(pca10$gt_imp), " samples")
  )
  
  print(p_pca12_50); print(p_pca12_30); print(p_pca12_20); print(p_pca12_10)
  
  ggsave(file.path(out_dir, paste0(ref_label, "_onlyAcanthoxyla_minDP10_maxDP200_miss50_minQ30_PCA_PC1v2.png")), p_pca12_50, width = 10, height = 8, dpi = 300)
  ggsave(file.path(out_dir, paste0(ref_label, "_onlyAcanthoxyla_minDP10_maxDP200_miss30_minQ30_PCA_PC1v2.png")), p_pca12_30, width = 10, height = 8, dpi = 300)
  ggsave(file.path(out_dir, paste0(ref_label, "_onlyAcanthoxyla_minDP10_maxDP200_miss20_minQ30_PCA_PC1v2.png")), p_pca12_20, width = 10, height = 8, dpi = 300)
  ggsave(file.path(out_dir, paste0(ref_label, "_onlyAcanthoxyla_minDP10_maxDP200_miss10_minQ30_PCA_PC1v2.png")), p_pca12_10, width = 10, height = 8, dpi = 300)
  
  saveRDS(
    list(pca50 = pca50$pca, pca30 = pca30$pca, pca20 = pca20$pca, pca10 = pca10$pca, meta = meta),
    file.path(out_dir, paste0(ref_label, "_noCLF_noAXXBG_minDP10_maxDP200_minQ30_pca_results.rds"))
  )
  
  list(pca50 = pca50, pca30 = pca30, pca20 = pca20, pca10 = pca10, meta = meta,
       plots = list(p50 = p_pca12_50, p30 = p_pca12_30, p20 = p_pca12_20, p10 = p_pca12_10))
}


axx_results <- run_full_pca_pipeline(
  vcf_path = axx_raw_vcf,
  out_dir  = "/nesi/nobackup/ga02470/rnaseq_map/bcftools_axxA1/pca_RNAseq_pop",
  ref_label = "AxxA1"
)

cli_results <- run_full_pca_pipeline(
  vcf_path = cli_raw_vcf,
  out_dir  = "/nesi/nobackup/ga02470/rnaseq_map/bcftools_cli/pca_RNAseq_pop",
  ref_label = "Cli"
)


# 6. Check missingness -------------------------------------------------------

OUT_MISSINGNESS <- "/nesi/nobackup/ga02470/rnaseq_map/vcf_missingness_reports"
dir.create(OUT_MISSINGNESS, showWarnings = FALSE, recursive = TRUE)

check_missingness <- function(vcf_path, out_dir, label) {
  cat("\n==", label, "==\n")
  cat("Loading:", vcf_path, "\n")
  
  vcf <- read.vcfR(vcf_path)
  
  # Extract the genotype matrix (rows = SNPs, cols = samples)
  genos <- extract.gt(vcf, element = "GT", as.numeric = FALSE)
  
  # Per-sample missingness

  count_missing <- function(gt) sum(gt == "./." | is.na(gt))
  total_snps    <- nrow(genos)
  
  missing_counts  <- apply(genos, 2, count_missing)
  percent_missing <- (missing_counts / total_snps) * 100
  
  results_df <- data.frame(
    Taxon               = colnames(genos),
    Missing_Characters  = missing_counts,
    Total_SNPs          = total_snps,
    Percent_Missing     = round(percent_missing, 2)
  )
  

  # Per-SNP missingness

  snp_missing_counts <- apply(genos, 1, function(gt) sum(gt == "./." | is.na(gt)))
  
  snp_missing_summary <- data.frame(
    Min_Missing  = min(snp_missing_counts),
    Max_Missing  = max(snp_missing_counts),
    Mean_Missing = round(mean(snp_missing_counts), 2)
  )
  

  # Output results

  cat("\nPer-sample missingness:\n"); print(results_df)
  cat("\nPer-SNP missingness summary:\n"); print(snp_missing_summary)
  
  write.csv(results_df, file = file.path(out_dir, paste0(label, "_perSample.csv")), row.names = FALSE)
  write.csv(snp_missing_summary, file = file.path(out_dir, paste0(label, "_perSNP.csv")), row.names = FALSE)
  
  list(per_sample = results_df, per_snp = snp_missing_summary)
}

## run on both filtered VCFs -----------------------------------------------

axx_missingness <- check_missingness(
  vcf_path = axx_raw_vcf,
  out_dir  = OUT_MISSINGNESS,
  label    = "AxxA1_noCLF_noAXXBG_minDP10_maxDP200_miss50"
)

cli_missingness <- check_missingness(
  vcf_path = cli_raw_vcf,
  out_dir  = OUT_MISSINGNESS,
  label    = "Cli_noCLF_noAXXBG_minDP10_maxDP200_miss50"
)



































