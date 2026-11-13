# Replicate sensitivity: DESeq2 and binomial GLMM with vs without suspect leg reps ----
# Standalone script: loads counts, functions and MAIN DESeq2 results from scratch
#
# Suspect reps (all legs)
#   AXI_WB_8 (S39)             = AXI-WB-L-1
#   AXP_WB_March2021-7 (S32)   = AXP-WB-L-1
#   AXP_WB_Jan2021-12 (S30)    = AXP-WB-L-3


# 1. Load libraries ----------------------------------------------------------

library(tidyverse)
library(DESeq2)
library(glmmTMB)   # binomial GLMM
library(emmeans)   # model estimates as proportions
library(car)       # Anova()
library(writexl)   # saves Excel files

setwd("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC")

# Output directories
OUT_DESEQ2 <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/2_commonOrtho_paj0.5_min10counts"
OUT_REPS   <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/rep_sensitivity"
dir.create(OUT_REPS, showWarnings = FALSE, recursive = TRUE)

REPS_DROP_AXI_WB <- c("AXI-WB-L-1")
REPS_DROP_AXP_WB <- c("AXP-WB-L-1", "AXP-WB-L-3")


# 2. Load and clean raw counts from Eagle-VCF (MAIN section 2) --------------------------------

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


# 3. Load single-copy orthologs between AXP, AXG, AXI (MAIN section 4) ------------------------------

sco <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/orthofinder/results/Results_May02/Orthogroups/SCO_axg_axp_axi_allhaps.tsv",
                  delim = "\t") %>%
  as.data.frame() %>%
  mutate(across(-Orthogroup, ~str_remove(.x, "\\.t\\d+$")))

cat("SCO dimensions:", dim(sco), "\n") #8807


# 4. Subset counts to SCO genes (MAIN section 5) ---------------------------------------------------

# Define sample cols
axg_sample_cols    <- grep("^AXG-",     colnames(axg_A1_vcf_counts),    value = TRUE)
axp_WB_sample_cols <- grep("^AXP-WB-",  colnames(axp_A1_vcf_counts),    value = TRUE)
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
axi_WB_A_sco  <- subset_to_sco(axi_WB_A_vcf_counts,  sco, "axi_A",    axi_WB_sample_cols)
axi_WB_B1_sco <- subset_to_sco(axi_WB_B1_vcf_counts, sco, "axi_B1",   axi_WB_sample_cols)
axi_PG_A_sco  <- subset_to_sco(axi_PG_A_vcf_counts,  sco, "axi_A",    axi_PG_sample_cols)
axi_PG_B1_sco <- subset_to_sco(axi_PG_B1_vcf_counts, sco, "axi_B1",   axi_PG_sample_cols)


# 5. Filter to common orthogroups and remove non-monophyletic OGs (MAIN sections 6-7) -------------
## all 8 haplotype sets are needed here so the OG set matches the MAIN analysis

common_ogs_vcf <- Reduce(intersect, list(
  axg_A1_sco$Orthogroup,    axg_B_sco$Orthogroup,
  axp_A1_WB_sco$Orthogroup, axp_B_WB_sco$Orthogroup,
  axi_WB_A_sco$Orthogroup,  axi_WB_B1_sco$Orthogroup,
  axi_PG_A_sco$Orthogroup,  axi_PG_B1_sco$Orthogroup
))
cat("Common SCO orthogroups AXG + AXP_WB + AXI:", length(common_ogs_vcf), "\n") #7526

og_remove <- readLines("/nesi/nobackup/ga02470/gene_trees/rephasing_HEB_OGgenes/OGs_to_remove_from_DESeq2.txt")
og_remove <- og_remove[og_remove != ""]  # drop any blank lines
length(og_remove) # 998

common_ogs_vcf <- common_ogs_vcf[!common_ogs_vcf %in% og_remove]
cat("OGs after phylo filter: ", length(common_ogs_vcf), "\n") #6,528

# Filter to common orthologs
filter_common <- function(df, ogs) {
  df %>% filter(Orthogroup %in% ogs) %>%
    arrange(match(Orthogroup, ogs))
}

axp_A1_WB_sco <- filter_common(axp_A1_WB_sco, common_ogs_vcf)
axp_B_WB_sco  <- filter_common(axp_B_WB_sco,  common_ogs_vcf)
axi_WB_A_sco  <- filter_common(axi_WB_A_sco,  common_ogs_vcf)
axi_WB_B1_sco <- filter_common(axi_WB_B1_sco, common_ogs_vcf)

# Verify orthogroup order matches across haplotypes
all(axp_A1_WB_sco$Orthogroup == axp_B_WB_sco$Orthogroup)
all(axi_WB_A_sco$Orthogroup  == axi_WB_B1_sco$Orthogroup)


# 6. Count matrices and functions (MAIN sections 8-11) ---------------------------------

# Convert to integer matrices with Orthogroup as rownames
make_count_matrix_sco <- function(df) {
  mat <- as.matrix(df[, -1])
  rownames(mat) <- df$Orthogroup
  mode(mat) <- "integer"
  mat
}

axp_A1_WB_sco_mat <- make_count_matrix_sco(axp_A1_WB_sco)
axp_B_WB_sco_mat  <- make_count_matrix_sco(axp_B_WB_sco)
axi_WB_A_sco_mat  <- make_count_matrix_sco(axi_WB_A_sco)
axi_WB_B1_sco_mat <- make_count_matrix_sco(axi_WB_B1_sco)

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

remove_samples <- function(mat, samples) {
  # Strip haplotype suffix from colnames before matching
  # e.g. "AXI-WB-L-1_A" -> "AXI-WB-L-1"
  keep <- !gsub("_(A1|B1|A|B)$", "", colnames(mat)) %in% samples
  cat("  Removed:", sum(!keep), "| Kept:", sum(keep), "\n")
  mat[, keep, drop = FALSE]
}

make_col_data_tissue <- function(mat, hap_ref, hap_test) {
  samples <- colnames(mat)
  data.frame(
    haplotype = factor(ifelse(str_detect(samples, paste0("_", hap_test, "$")),
                              hap_test, hap_ref)),
    sample_id = str_remove(samples, paste0("_(", hap_ref, "|", hap_test, ")$")),
    row.names = samples
  )
}

run_deseq2_default_padj <- function(counts_matrix, col_data, hap_ref, hap_test,
                                    design_formula, output_prefix = NULL,
                                    output_dir = OUT_REPS) {
  
  dds <- DESeqDataSetFromMatrix(counts_matrix, col_data, design = as.formula(design_formula))
  dds$haplotype <- relevel(dds$haplotype, ref = hap_ref)
  
  # Pre-filter: >= 10 counts in at least smallestGroupSize samples
  group_sizes <- table(col_data$haplotype)
  smallestGroupSize <- min(group_sizes)
  keep <- rowSums(counts(dds) >= 10) >= smallestGroupSize
  cat("Genes before filter:", nrow(dds), "| after filter:", sum(keep), "\n")
  dds <- dds[keep, ]
  
  dds <- DESeq(dds)
  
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
  print(table(res_df$dominance))
  
  if (!is.null(output_prefix)) {
    write.csv(res_df, file.path(output_dir, paste0(output_prefix, "_res_df.csv")), row.names = FALSE)
  }
  list(dds = dds, res = res, res_df = res_df)
}


# 7. Leg count matrices with and without suspect reps ----------------------------------

## With all reps
axp_WB_mats_all <- prepare_tissue_mats(axp_A1_WB_sco_mat, axp_B_WB_sco_mat,
                                       "A1", "B",  "AXP-WB-L", "AXP-WB-O")
axi_WB_mats_all <- prepare_tissue_mats(axi_WB_A_sco_mat,  axi_WB_B1_sco_mat,
                                       "A",  "B1", "AXI-WB-L", "AXI-WB-O")

colnames(axp_WB_mats_all$legs)
colnames(axi_WB_mats_all$legs)

## Without suspect reps
cat("AXI-WB legs:\n"); axi_WB_legs_drop <- remove_samples(axi_WB_mats_all$legs, REPS_DROP_AXI_WB)
cat("AXP-WB legs:\n"); axp_WB_legs_drop <- remove_samples(axp_WB_mats_all$legs, REPS_DROP_AXP_WB)


# 8. DESeq2 with and without suspect reps ----------------------------------------------
## results saved to OUT_REPS, so MAIN results are not overwritten

## All reps
axi_WB_legs_all <- run_deseq2_default_padj(
  counts_matrix  = axi_WB_mats_all$legs,
  col_data       = make_col_data_tissue(axi_WB_mats_all$legs, "B1", "A"),
  hap_ref        = "B1", hap_test = "A",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axi_WB_legs_all")

axp_WB_legs_all <- run_deseq2_default_padj(
  counts_matrix  = axp_WB_mats_all$legs,
  col_data       = make_col_data_tissue(axp_WB_mats_all$legs, "B", "A1"),
  hap_ref        = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axp_WB_legs_all")

## Suspect reps removed
axi_WB_legs_rm <- run_deseq2_default_padj(
  counts_matrix  = axi_WB_legs_drop,
  col_data       = make_col_data_tissue(axi_WB_legs_drop, "B1", "A"),
  hap_ref        = "B1", hap_test = "A",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axi_WB_legs_rm")

axp_WB_legs_rm <- run_deseq2_default_padj(
  counts_matrix  = axp_WB_legs_drop,
  col_data       = make_col_data_tissue(axp_WB_legs_drop, "B", "A1"),
  hap_ref        = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axp_WB_legs_rm")


# 9. Compare log2FC with vs without reps -----------------------------------------------

## Join results by orthogroup
axi_WB_cmp <- dplyr::inner_join(
  dplyr::select(axi_WB_legs_all$res_df, Orthogroup, lfc_all = log2FoldChange,
                padj_all = padj, dom_all = dominance),
  dplyr::select(axi_WB_legs_rm$res_df,  Orthogroup, lfc_rm  = log2FoldChange,
                padj_rm  = padj, dom_rm  = dominance),
  by = "Orthogroup")

axp_WB_cmp <- dplyr::inner_join(
  dplyr::select(axp_WB_legs_all$res_df, Orthogroup, lfc_all = log2FoldChange,
                padj_all = padj, dom_all = dominance),
  dplyr::select(axp_WB_legs_rm$res_df,  Orthogroup, lfc_rm  = log2FoldChange,
                padj_rm  = padj, dom_rm  = dominance),
  by = "Orthogroup")

# HEB call agreement (rows = all reps, cols = reps removed)
table(all = axi_WB_cmp$dom_all, removed = axi_WB_cmp$dom_rm)
table(all = axp_WB_cmp$dom_all, removed = axp_WB_cmp$dom_rm)

# Spearman correlation of log2FC
cor(axi_WB_cmp$lfc_all, axi_WB_cmp$lfc_rm, method = "spearman")
cor(axp_WB_cmp$lfc_all, axp_WB_cmp$lfc_rm, method = "spearman")

## Correlation plots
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

pdf(file.path(OUT_REPS, "log2FC_with_vs_without_reps_legs.pdf"), width = 10, height = 5)
par(mfrow = c(1, 2))
plot_r2(axi_WB_cmp, "lfc_all", "lfc_rm",
        xlab = "log2FC (all replicates)", ylab = "log2FC (replicate removed)",
        main = "AXI-WB legs - with and without AXI-WB-L-1")
plot_r2(axp_WB_cmp, "lfc_all", "lfc_rm",
        xlab = "log2FC (all replicates)", ylab = "log2FC (replicates removed)",
        main = "AXP legs - with and without AXP-WB-L-1, AXP-WB-L-3" )
par(mfrow = c(1, 1))
dev.off()


# 10. HEB summary table: with vs without reps ----------------------------------

## Counts per run
heb_summary <- function(res_df, run_label) {
  dom   <- res_df$dominance
  n     <- length(dom)
  n_A   <- sum(grepl("^A", dom) & dom != "Nondominant")
  n_B   <- sum(grepl("^B", dom) & dom != "Nondominant")
  n_un  <- sum(dom == "Nondominant")
  chi   <- chisq.test(c(n_A, n_B))      # A vs B against 50:50
  tibble::tibble(
    Run                 = run_label,
    `Orthologs tested`  = n,
    `Total HEB (%)`     = paste0(n_A + n_B, " (", round(100 * (n_A + n_B) / n, 1), ")"),
    `A-biased (%)`      = paste0(n_A, " (", round(100 * n_A / n, 1), ")"),
    `B-biased (%)`      = paste0(n_B, " (", round(100 * n_B / n, 1), ")"),
    `Unbiased (%)`      = paste0(n_un, " (", round(100 * n_un / n, 1), ")"),
    `χ²`                = round(unname(chi$statistic), 2),
    P                   = chi$p.value
  )
}

## One row per run
heb_rep_tbl <- dplyr::bind_rows(
  heb_summary(axi_WB_legs_all$res_df, "AXI-WB legs, all reps"),
  heb_summary(axi_WB_legs_rm$res_df,  "AXI-WB legs, L-1 removed"),
  heb_summary(axp_WB_legs_all$res_df, "AXP legs, all reps"),
  heb_summary(axp_WB_legs_rm$res_df,  "AXP legs, L-1 and L-3 removed")
) %>%
  dplyr::mutate(Padj = p.adjust(P, method = "BH"))   # exact P values

heb_rep_tbl

## Save
writexl::write_xlsx(heb_rep_tbl, file.path(OUT_REPS, "HEB_summary_with_vs_without_reps.xlsx"))


# 11. Binomial GLMM: A-subgenome dominance with vs without reps ---------------------------
## Swap the rep-removed leg results into the full dataset (all populations and
## tissues) and refit the same model as GLMM_direction.R:
## dir_A ~ Population * Tissue + (1 | OG)

## Sum-to-zero contrasts are needed for type III tests
## (set here, after DESeq2, so DESeq2 is not affected)
options(contrasts = c("contr.sum", "contr.poly"))

POP_ORDER <- c("axi_PG", "axg", "axp_WB", "axi_WB")

## Keep significant A- or B-biased genes; 1 = A-biased, 0 = B-biased
get_heb <- function(df, pop, tissue) {
  df %>%
    dplyr::rename(OG = Orthogroup) %>%
    filter(!is.na(padj), padj < 0.05, grepl("^[AB]", dominance)) %>%
    transmute(OG, Population = pop, Tissue = tissue,
              dir_A = ifelse(grepl("^A", dominance), 1, 0))
}

## HEB genes from MAIN results (all reps, all populations and tissues)
heb_main <- expand_grid(pop = POP_ORDER, tissue = c("legs", "ovary")) %>%
  pmap_dfr(function(pop, tissue) {
    read_csv(file.path(OUT_DESEQ2, glue::glue("{pop}_vcf_{tissue}_res_df.csv")),
             show_col_types = FALSE) %>%
      get_heb(pop, tissue)
  })

nrow(heb_main) # should be 4386

## Swap in the rep-removed leg results
swap_legs <- function(dat, pop, new_res) {
  dat %>%
    filter(!(Population == pop & Tissue == "legs")) %>%
    bind_rows(get_heb(new_res, pop, "legs"))
}

runs <- list(
  "All reps"                      = heb_main,
  "AXI-WB legs, L-1 removed"      = swap_legs(heb_main, "axi_WB", axi_WB_legs_rm$res_df),
  "AXP legs, L-1 and L-3 removed" = swap_legs(heb_main, "axp_WB", axp_WB_legs_rm$res_df)
)

## Fit the model for each run
fit_dir <- function(dat, run_label) {
  dat <- dat %>%
    mutate(Population = factor(Population, levels = POP_ORDER),
           Tissue     = factor(Tissue),
           OG         = factor(OG))
  
  m  <- glmmTMB(dir_A ~ Population * Tissue + (1 | OG), family = binomial, data = dat)
  av <- car::Anova(m, type = 3)
  ov <- as.data.frame(summary(emmeans(m, ~ 1, type = "response"), infer = TRUE))
  gr <- as.data.frame(summary(emmeans(m, ~ Population * Tissue, type = "response"), infer = TRUE)) %>%
    mutate(p.BH = p.adjust(p.value, method = "BH"))
  
  ### overall result and fixed effects
  overall_row <- tibble(
    Run                         = run_label,
    `HEB genes`                 = nrow(dat),
    `A-biased, n`               = sum(dat$dir_A),
    `B-biased, n`               = sum(dat$dir_A == 0),
    `Proportion A-biased`       = round(ov$prob, 2),
    `95% CI`                    = paste0(sprintf("%.2f", ov$asymp.LCL), "–", sprintf("%.2f", ov$asymp.UCL)),
    z                           = round(ov$z.ratio, 2),
    P                           = ov$p.value,
    `Population χ²(3)`          = round(av["Population", "Chisq"], 2),
    `P (Population)`            = av["Population", "Pr(>Chisq)"],
    `Tissue χ²(1)`              = round(av["Tissue", "Chisq"], 2),
    `P (Tissue)`                = av["Tissue", "Pr(>Chisq)"],
    `Population × Tissue χ²(3)` = round(av["Population:Tissue", "Chisq"], 2),
    `P (Population × Tissue)`   = av["Population:Tissue", "Pr(>Chisq)"]
  )
  
  ### the two leg groups affected by the suspect reps
  group_rows <- gr %>%
    filter(Tissue == "legs", Population %in% c("axi_WB", "axp_WB")) %>%
    transmute(Run = run_label,
              Group                 = dplyr::recode(as.character(Population),
                                                    axi_WB = "AXI-WB legs", axp_WB = "AXP legs"),
              `A-biased, n`         = NA_integer_,
              `Proportion A-biased` = round(prob, 2),
              `95% CI`              = paste0(sprintf("%.2f", asymp.LCL), "–", sprintf("%.2f", asymp.UCL)),
              z                     = round(z.ratio, 2),
              `P (BH)`              = p.BH)
  
  ### add the A- and B-biased counts for these groups
  counts <- dat %>%
    filter(Tissue == "legs", Population %in% c("axi_WB", "axp_WB")) %>%
    group_by(Population) %>%
    summarise(A = sum(dir_A), B = sum(dir_A == 0), .groups = "drop") %>%
    mutate(Group = dplyr::recode(as.character(Population),
                                 axi_WB = "AXI-WB legs", axp_WB = "AXP legs"))
  
  group_rows <- group_rows %>%
    select(-`A-biased, n`) %>%
    left_join(counts %>% select(Group, `A-biased, n` = A, `B-biased, n` = B), by = "Group") %>%
    relocate(`A-biased, n`, `B-biased, n`, .after = Group)
  
  list(overall = overall_row, groups = group_rows)
}

fits <- imap(runs, fit_dir)

## Tables
dir_rep_overall <- map_dfr(fits, "overall")
dir_rep_groups  <- map_dfr(fits, "groups")

dir_rep_overall
dir_rep_groups

## Save
writexl::write_xlsx(list(`Overall and fixed effects` = dir_rep_overall,
                         `AXI-WB and AXP legs`       = dir_rep_groups),
                    file.path(OUT_REPS, "direction_glmm_with_vs_without_reps.xlsx"))

## Reset contrasts to the R default
options(contrasts = c("contr.treatment", "contr.poly"))


# 12. Summary table: HEB counts + binomial GLMM, with vs without reps -------------------------
## Same model as the main analysis (dir_A ~ Population * Tissue + (1 | OG)) fitted to all
## populations and tissues, with the rep-removed leg results swapped in.
## Estimated proportion A-biased for AXI-WB and AXP legs is taken from each model,
## Padj is BH across the 8 population x tissue groups within that model (as in the main table)

fit_glmm <- function(dat) {
  dat <- dat %>%
    mutate(Population = factor(Population, levels = POP_ORDER),
           Tissue     = factor(Tissue),
           OG         = factor(OG))
  glmmTMB(dir_A ~ Population * Tissue + (1 | OG), family = binomial, data = dat)
}

m_dir_all      <- fit_glmm(runs[["All reps"]])
m_dir_axiwb_rm <- fit_glmm(runs[["AXI-WB legs, L-1 removed"]])
m_dir_axp_rm   <- fit_glmm(runs[["AXP legs, L-1 and L-3 removed"]])

## Proportion A-biased per population x tissue, BH across the 8 groups
emm_groups <- function(m) {
  as.data.frame(summary(emmeans(m, ~ Population * Tissue, type = "response"), infer = TRUE)) %>%
    mutate(p.BH = p.adjust(p.value, method = "BH"))
}

em_dir_all      <- emm_groups(m_dir_all)
em_dir_axiwb_rm <- emm_groups(m_dir_axiwb_rm)
em_dir_axp_rm   <- emm_groups(m_dir_axp_rm)

## Pick the leg row for one population from one model
glmm_row <- function(em, pop) {
  em %>%
    filter(Population == pop, Tissue == "legs") %>%
    transmute(`Estimated proportion A-biased (95% CI)` =
                paste0(sprintf("%.2f", prob), " (", sprintf("%.2f", asymp.LCL), "–",
                       sprintf("%.2f", asymp.UCL), ")"),
              `Z score` = round(z.ratio, 2),
              Padj      = p.BH)                        # exact P
}

## HEB counts from the DESeq2 results
heb_counts <- function(res_df) {
  dom  <- res_df$dominance
  n    <- length(dom)
  n_A  <- sum(grepl("^A", dom) & dom != "Nondominant")
  n_B  <- sum(grepl("^B", dom) & dom != "Nondominant")
  n_un <- sum(dom == "Nondominant")
  tibble(`Orthologs tested` = n,
         `Total HEB (%)`    = paste0(n_A + n_B, " (", round(100 * (n_A + n_B) / n, 1), ")"),
         `A-biased (%)`     = paste0(n_A, " (", round(100 * n_A / n, 1), ")"),
         `B-biased (%)`     = paste0(n_B, " (", round(100 * n_B / n, 1), ")"),
         `Unbiased (%)`     = paste0(n_un, " (", round(100 * n_un / n, 1), ")"))
}

## One row per run
rep_glmm_tbl <- bind_rows(
  bind_cols(Run = "AXI-WB legs, all reps",
            heb_counts(axi_WB_legs_all$res_df), glmm_row(em_dir_all, "axi_WB")),
  bind_cols(Run = "AXI-WB legs, leg replicate 1 removed",
            heb_counts(axi_WB_legs_rm$res_df),  glmm_row(em_dir_axiwb_rm, "axi_WB")),
  bind_cols(Run = "AXP legs, all reps",
            heb_counts(axp_WB_legs_all$res_df), glmm_row(em_dir_all, "axp_WB")),
  bind_cols(Run = "AXP legs, leg replicates 1 & 3 removed",
            heb_counts(axp_WB_legs_rm$res_df),  glmm_row(em_dir_axp_rm, "axp_WB"))
)
rep_glmm_tbl

## Save
readr::write_tsv(rep_glmm_tbl, file.path(OUT_REPS, "HEB_glmm_with_vs_without_reps.tsv"))
writexl::write_xlsx(rep_glmm_tbl, file.path(OUT_REPS, "HEB_glmm_with_vs_without_reps.xlsx"))






