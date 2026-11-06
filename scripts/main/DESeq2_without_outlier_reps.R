# Replicate sensitivity: DESeq2 with vs without suspect leg reps ------------
# Run after MAIN sections 1-8, 10 and 11 (needs the *_sco_mat objects,
# prepare_tissue_mats, remove_samples, make_col_data_tissue, run_deseq2_default_padj)
#
# Suspect reps (all legs)
#   AXI_WB_8 (S39)             = AXI-WB-L-1
#   AXP_WB_March2021-7 (S32)   = AXP-WB-L-1
#   AXP_WB_Jan2021-12 (S30)    = AXP-WB-L-3

OUT_REPS <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/rep_sensitivity"
dir.create(OUT_REPS, showWarnings = FALSE, recursive = TRUE)

REPS_DROP_AXI_WB <- c("AXI-WB-L-1")
REPS_DROP_AXP_WB <- c("AXP-WB-L-1", "AXP-WB-L-3")


## 1. Leg count matrices with all reps (rebuilt, as MAIN section 9 edits in place) ----

axp_WB_mats_all <- prepare_tissue_mats(axp_A1_WB_sco_mat, axp_B_WB_sco_mat,
                                       "A1", "B",  "AXP-WB-L", "AXP-WB-O")
axi_WB_mats_all <- prepare_tissue_mats(axi_WB_A_sco_mat,  axi_WB_B1_sco_mat,
                                       "A",  "B1", "AXI-WB-L", "AXI-WB-O")

colnames(axp_WB_mats_all$legs)
colnames(axi_WB_mats_all$legs)

## 2. Leg count matrices without suspect reps ----

cat("AXI-WB legs:\n"); axi_WB_legs_drop <- remove_samples(axi_WB_mats_all$legs, REPS_DROP_AXI_WB)
cat("AXP-WB legs:\n"); axp_WB_legs_drop <- remove_samples(axp_WB_mats_all$legs, REPS_DROP_AXP_WB)


## 3. DESeq2 with all reps ----
# no output_prefix so MAIN results are not overwritten

axi_WB_legs_all <- run_deseq2_default_padj(
  counts_matrix  = axi_WB_mats_all$legs,
  col_data       = make_col_data_tissue(axi_WB_mats_all$legs, "B1", "A"),
  hap_ref        = "B1", hap_test = "A",
  design_formula = "~ sample_id + haplotype")

axp_WB_legs_all <- run_deseq2_default_padj(
  counts_matrix  = axp_WB_mats_all$legs,
  col_data       = make_col_data_tissue(axp_WB_mats_all$legs, "B", "A1"),
  hap_ref        = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype")


## 4. DESeq2 without suspect reps ----

axi_WB_legs_rm <- run_deseq2_default_padj(
  counts_matrix  = axi_WB_legs_drop,
  col_data       = make_col_data_tissue(axi_WB_legs_drop, "B1", "A"),
  hap_ref        = "B1", hap_test = "A",
  design_formula = "~ sample_id + haplotype")

axp_WB_legs_rm <- run_deseq2_default_padj(
  counts_matrix  = axp_WB_legs_drop,
  col_data       = make_col_data_tissue(axp_WB_legs_drop, "B", "A1"),
  hap_ref        = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype")


## 5. Join results by orthogroup ----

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


## 6. Correlation plots ----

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




# HEB summary table: with vs without reps ----------------------------------

## 1. Counts per run ----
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

## 2. One row per run ----
heb_rep_tbl <- dplyr::bind_rows(
  heb_summary(axi_WB_legs_all$res_df, "AXI-WB legs, all reps"),
  heb_summary(axi_WB_legs_rm$res_df,  "AXI-WB legs, L-1 removed"),
  heb_summary(axp_WB_legs_all$res_df, "AXP legs, all reps"),
  heb_summary(axp_WB_legs_rm$res_df,  "AXP legs, L-1 and L-3 removed")
) %>%
  dplyr::mutate(Padj = p.adjust(P, method = "BH"))   # exact P values

heb_rep_tbl

## 3. Save ----
writexl::write_xlsx(heb_rep_tbl, file.path(OUT_REPS, "HEB_summary_with_vs_without_reps.xlsx"))

