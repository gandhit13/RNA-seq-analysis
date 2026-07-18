library(tidyverse)
library(DESeq2)
library(ggstatsplot)

# ── 0. Load raw counts ───────────────────────────────────────────────────────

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

axg_B_vcf_counts     <- clean_one_file_vcf(file.path(COUNT_DIR, "axg_B_eagleVCF_gene_counts.txt"))
axp_B_vcf_counts     <- clean_one_file_vcf(file.path(COUNT_DIR, "axp_B_eagleVCF_gene_counts.txt"))
axi_WB_B1_vcf_counts <- clean_one_file_vcf(file.path(COUNT_DIR, "axi_WB_B1_eagleVCF_gene_counts.txt"))
axi_PG_B1_vcf_counts <- clean_one_file_vcf(file.path(COUNT_DIR, "axi_PG_B1_eagleVCF_gene_counts.txt"))

cli_female_sexual_counts <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/counts_eagleNGI/cleaned/cleaned_counts/cli_female_sexual_gene_counts_cleaned.tsv",
                                       delim = "\t") %>% as.data.frame()

# ── 1. Ortholog table ────────────────────────────────────────────────────────

raw_ortho_df <- read_delim("/nesi/nobackup/ga02470/collinearity/orthofinder/results/Results_Apr08/Orthogroups/single_copy_orthologs_comparison1.tsv",
                           delim = "\t") %>% as.data.frame()

ortho_clean <- raw_ortho_df %>%
  dplyr::rename(axg_B = axg_A3_B) %>%
  dplyr::select(-any_of(c("axx_A1", "axx_A3"))) %>%
  mutate(across(-Orthogroup, ~stringr::str_remove(.x, "\\.t\\d+$")))

# ── 2. Subset raw counts to orthologs, keyed by Orthogroup ──────────────────
# Works for any table with Geneid + (Chr/Start/End/Strand/Length) + sample cols

subset_to_ortho <- function(counts_df, ortho_col) {
  meta_cols   <- intersect(c("Chr","Start","End","Strand","Length"), colnames(counts_df))
  sample_cols <- setdiff(colnames(counts_df), c("Geneid", meta_cols))
  counts_df %>%
    inner_join(ortho_clean %>% select(Orthogroup, Geneid = all_of(ortho_col)), by = "Geneid") %>%
    select(Orthogroup, all_of(sample_cols)) %>%
    column_to_rownames("Orthogroup")
}

axg_B_counts_ortho      <- subset_to_ortho(axg_B_vcf_counts,     "axg_B")
axp_B_counts_ortho      <- subset_to_ortho(axp_B_vcf_counts,     "axp_B")
axi_WB_B1_counts_ortho  <- subset_to_ortho(axi_WB_B1_vcf_counts, "axi_B1")
axi_PG_B1_counts_ortho  <- subset_to_ortho(axi_PG_B1_vcf_counts, "axi_B1")
cli_sexual_counts_ortho <- subset_to_ortho(cli_female_sexual_counts, "cli")

# sanity check — counts should now be raw integers, not TPM
cat("axg_B ortho counts range:", range(axg_B_counts_ortho, na.rm = TRUE), "\n")
cat("cli ortho counts range:  ", range(cli_sexual_counts_ortho, na.rm = TRUE), "\n")

# ── 3. colData: tissue + repro_mode from sample names ───────────────────────
# axg/axp/axi samples use "-L-"/"-O-"; cli samples use "-L-"/"-O-" too (CLF-TP-L-2 etc)

make_coldata <- function(counts_ortho, repro_mode) {
  data.frame(
    sample     = colnames(counts_ortho),
    tissue     = ifelse(grepl("-L-", colnames(counts_ortho)), "legs", "ovaries"),
    repro_mode = repro_mode
  ) %>% column_to_rownames("sample")
}

coldata_axg_B     <- make_coldata(axg_B_counts_ortho,     "obligate_partheno")
coldata_axp_B     <- make_coldata(axp_B_counts_ortho,     "obligate_partheno")
coldata_axi_WB_B1 <- make_coldata(axi_WB_B1_counts_ortho, "obligate_partheno")
coldata_axi_PG_B1 <- make_coldata(axi_PG_B1_counts_ortho, "obligate_partheno")
coldata_cli_sex   <- make_coldata(cli_sexual_counts_ortho, "sexual")

# ── 4. Gene filter: present in majority of reps in BOTH groups ──────────────

filter_genes_majority <- function(counts, par_cols, sex_cols) {
  min_reps <- function(n) ifelse(n >= 4, 3, 2)
  keep <- rowSums(counts[, par_cols] > 1) >= min_reps(length(par_cols)) &
    rowSums(counts[, sex_cols] > 1) >= min_reps(length(sex_cols))
  counts[keep, ]
}

# ── 5. Run DESeq2: partheno vs Cli, ONE TISSUE AT A TIME (never pooled) ─────

run_deseq_vs_cli <- function(partheno_counts_ortho, partheno_coldata, tissue_name, lineage_label) {
  
  par_samples <- rownames(partheno_coldata)[partheno_coldata$tissue == tissue_name]
  cli_samples <- rownames(coldata_cli_sex)[coldata_cli_sex$tissue == tissue_name]
  
  shared_ogs <- intersect(rownames(partheno_counts_ortho), rownames(cli_sexual_counts_ortho))
  cat(lineage_label, tissue_name, "- shared orthologs with Cli:", length(shared_ogs), "\n")
  
  combined_cts <- cbind(
    partheno_counts_ortho[shared_ogs, par_samples, drop = FALSE],
    cli_sexual_counts_ortho[shared_ogs, cli_samples, drop = FALSE]
  )
  combined_cd <- bind_rows(
    partheno_coldata[par_samples, , drop = FALSE],
    coldata_cli_sex[cli_samples, , drop = FALSE]
  )
  combined_cd <- combined_cd[colnames(combined_cts), ]
  
  filtered_cts <- filter_genes_majority(combined_cts, par_samples, cli_samples)
  cat(lineage_label, tissue_name, "- genes before/after filter:",
      nrow(combined_cts), "->", nrow(filtered_cts), "\n")
  
  # convert data.frame -> matrix, then to integer storage mode (DESeq2 requires this)
  filtered_cts <- as.matrix(filtered_cts)
  storage.mode(filtered_cts) <- "integer"
  
  dds <- DESeqDataSetFromMatrix(countData = filtered_cts,
                                colData   = combined_cd,
                                design    = ~ repro_mode)
  dds$repro_mode <- relevel(dds$repro_mode, ref = "sexual")
  dds <- DESeq(dds)
  
  res <- results(dds, alpha = 0.05,
                 contrast = c("repro_mode", "obligate_partheno", "sexual")) %>%
    as.data.frame() %>%
    rownames_to_column("Orthogroup") %>%
    mutate(lineage = lineage_label, tissue = tissue_name)
  
  res$padj[!is.na(res$pvalue) & res$pvalue == 1] <- 1
  res
}

# ── 6. Run for every B haplotype × both tissues ─────────────────────────────

res_axg_B_legs     <- run_deseq_vs_cli(axg_B_counts_ortho,     coldata_axg_B,     "legs",    "axg_B")
res_axg_B_ovary    <- run_deseq_vs_cli(axg_B_counts_ortho,     coldata_axg_B,     "ovaries", "axg_B")
res_axp_B_legs     <- run_deseq_vs_cli(axp_B_counts_ortho,     coldata_axp_B,     "legs",    "axp_B")
res_axp_B_ovary    <- run_deseq_vs_cli(axp_B_counts_ortho,     coldata_axp_B,     "ovaries", "axp_B")
res_axiWB_B1_legs  <- run_deseq_vs_cli(axi_WB_B1_counts_ortho, coldata_axi_WB_B1, "legs",    "axi_WB_B1")
res_axiWB_B1_ovary <- run_deseq_vs_cli(axi_WB_B1_counts_ortho, coldata_axi_WB_B1, "ovaries", "axi_WB_B1")
res_axiPG_B1_legs  <- run_deseq_vs_cli(axi_PG_B1_counts_ortho, coldata_axi_PG_B1, "legs",    "axi_PG_B1")
res_axiPG_B1_ovary <- run_deseq_vs_cli(axi_PG_B1_counts_ortho, coldata_axi_PG_B1, "ovaries", "axi_PG_B1")

res_all <- bind_rows(res_axg_B_legs, res_axg_B_ovary,
                     res_axp_B_legs, res_axp_B_ovary,
                     res_axiWB_B1_legs, res_axiWB_B1_ovary,
                     res_axiPG_B1_legs, res_axiPG_B1_ovary)



# ── 7. Attach Cli sex-bias category (legs -> z_legs, ovaries -> z_gonads) ───

attach_sex_bias <- function(res_df) {
  sbg_lookup <- bind_rows(
    z_legs   %>% mutate(tissue = "legs"),
    z_gonads %>% mutate(tissue = "ovaries")
  ) %>% select(gene_id, sex_bias, tissue)
  
  res_df %>%
    left_join(ortho_clean %>% select(Orthogroup, cli), by = "Orthogroup") %>%
    left_join(sbg_lookup, by = c("cli" = "gene_id", "tissue")) %>%
    filter(!is.na(sex_bias), !is.na(log2FoldChange)) %>%
    mutate(sex_bias = factor(sex_bias, levels = c("unbiased","male-biased","female-biased")))
}

res_all_sb <- attach_sex_bias(res_all)

# n per group (paper's threshold: >=20 SBGs before trusting a comparison)
res_all_sb %>% dplyr::count(lineage, tissue, sex_bias)


# n per tissue x sex_bias, pooled across all lineages (paper's threshold: >=20 SBGs)
res_all_sb %>% dplyr::count(tissue, sex_bias)


# ── 8. plot ──────────────────────────

sex_bias_order <- c("unbiased", "male-biased", "female-biased")
res_all_sb <- res_all_sb %>% mutate(sex_bias = factor(sex_bias, levels = sex_bias_order))

plot_lineage_sexbias <- function(df, lineage_name, tissue_name, title) {
  ggbetweenstats(
    data = df %>% filter(lineage == lineage_name, tissue == tissue_name),
    x = sex_bias, y = log2FoldChange,
    type = "nonparametric", p.adjust.method = "BH",
    title = title,
    ylab = "log2FC (partheno vs Cli)"
  )
}

p_axg_B_legs     <- plot_lineage_sexbias(res_all_sb, "axg_B",     "legs",    "AXG-B legs")
p_axg_B_ovary    <- plot_lineage_sexbias(res_all_sb, "axg_B",     "ovaries", "AXG-B gonads")
p_axp_B_legs     <- plot_lineage_sexbias(res_all_sb, "axp_B",     "legs",    "AXP-B legs")
p_axp_B_ovary    <- plot_lineage_sexbias(res_all_sb, "axp_B",     "ovaries", "AXP-B gonads")
p_axiWB_B1_legs  <- plot_lineage_sexbias(res_all_sb, "axi_WB_B1", "legs",    "AXI-WB-B1 legs")
p_axiWB_B1_ovary <- plot_lineage_sexbias(res_all_sb, "axi_WB_B1", "ovaries", "AXI-WB-B1 gonads")
p_axiPG_B1_legs  <- plot_lineage_sexbias(res_all_sb, "axi_PG_B1", "legs",    "AXI-PG-B1 legs")
p_axiPG_B1_ovary <- plot_lineage_sexbias(res_all_sb, "axi_PG_B1", "ovaries", "AXI-PG-B1 gonads")

# save

OUT_PLOT <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/__sex_bias_partheno"

plot_lineage_sexbias_list <- list(
  axg_B_legs      = p_axg_B_legs,
  axg_B_ovary     = p_axg_B_ovary,
  axp_B_legs      = p_axp_B_legs,
  axp_B_ovary     = p_axp_B_ovary,
  axi_WB_B1_legs  = p_axiWB_B1_legs,
  axi_WB_B1_ovary = p_axiWB_B1_ovary,
  axi_PG_B1_legs  = p_axiPG_B1_legs,
  axi_PG_B1_ovary = p_axiPG_B1_ovary
)

iwalk(plot_lineage_sexbias_list, function(p, name) {
  ggsave(
    filename = file.path(OUT_PLOT, paste0("DEG_vs_Cli_sexbias_", name, ".pdf")),
    plot = p, width = 10, height = 7, dpi = 300
  )
})



# ── ChrType annotation for B haps + Cli only (X vs Autosomes) ───────────────

ortho_ann_B <- ortho_clean %>%
  left_join(cli_female_sexual_counts %>% select(Geneid, cli_scaffold = Chr),
            by = c("cli" = "Geneid")) %>%
  mutate(
    cli_ChrType    = ifelse(cli_scaffold == "scaffold_2", "X", "Autosomes"),
    axg_B_ChrType  = ifelse(grepl("^chr02_", axg_B),  "X", "Autosomes"),
    axp_B_ChrType  = ifelse(grepl("^chr02_", axp_B),  "X", "Autosomes"),
    axi_B1_ChrType = ifelse(grepl("^chr02_", axi_B1), "X", "Autosomes")
  ) %>%
  # duplicate axi_B1's ChrType onto both WB and PG population labels used in res_all_sb$lineage
  mutate(
    axi_WB_B1_ChrType = axi_B1_ChrType,
    axi_PG_B1_ChrType = axi_B1_ChrType
  )

# Reshape to (Orthogroup, lineage, ChrType) so it joins directly on res_all_sb's `lineage` column
chrtype_lookup_B <- ortho_ann_B %>%
  select(Orthogroup, axg_B_ChrType, axp_B_ChrType, axi_WB_B1_ChrType, axi_PG_B1_ChrType) %>%
  pivot_longer(-Orthogroup, names_to = "lineage", values_to = "ChrType") %>%
  mutate(lineage = sub("_ChrType$", "", lineage))

# Attach to results
res_all_sb_chr <- res_all_sb %>%
  left_join(chrtype_lookup_B, by = c("Orthogroup", "lineage")) %>%
  filter(!is.na(ChrType)) %>%
  mutate(ChrType = factor(ChrType, levels = c("X", "Autosomes")))

# n per lineage x tissue x sex_bias x ChrType — check before trusting small cells
res_all_sb_chr %>% dplyr::count(lineage, tissue, sex_bias, ChrType)

# PLOT

plot_lineage_tissue_chrtype_combined <- function(df, lineage_name, tissue_name, title) {
  
  plot_df <- df %>%
    filter(lineage == lineage_name, tissue == tissue_name) %>%
    mutate(
      group = interaction(sex_bias, ChrType, sep = " - "),
      group = factor(group, levels = c(
        "unbiased - X",       "unbiased - Autosomes",
        "male-biased - X",    "male-biased - Autosomes",
        "female-biased - X",  "female-biased - Autosomes"
      ))
    )
  
  ggbetweenstats(
    data = plot_df,
    x = group, y = log2FoldChange,
    type = "nonparametric", p.adjust.method = "BH",
    title = title,
    ylab = "log2FC (partheno vs Cli)",
    xlab = "Sex-bias category x ChrType"
  ) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}

lineage_tissue_combos <- list(
  list(lineage = "axg_B",     tissue = "legs",    title = "AXG-B legs: sex-bias x ChrType"),
  list(lineage = "axg_B",     tissue = "ovaries", title = "AXG-B gonads: sex-bias x ChrType"),
  list(lineage = "axp_B",     tissue = "legs",    title = "AXP-B legs: sex-bias x ChrType"),
  list(lineage = "axp_B",     tissue = "ovaries", title = "AXP-B gonads: sex-bias x ChrType"),
  list(lineage = "axi_WB_B1", tissue = "legs",    title = "AXI-WB-B1 legs: sex-bias x ChrType"),
  list(lineage = "axi_WB_B1", tissue = "ovaries", title = "AXI-WB-B1 gonads: sex-bias x ChrType"),
  list(lineage = "axi_PG_B1", tissue = "legs",    title = "AXI-PG-B1 legs: sex-bias x ChrType"),
  list(lineage = "axi_PG_B1", tissue = "ovaries", title = "AXI-PG-B1 gonads: sex-bias x ChrType")
)

chrtype_combined_plots <- map(lineage_tissue_combos, function(x) {
  plot_lineage_tissue_chrtype_combined(res_all_sb_chr, x$lineage, x$tissue, x$title)
})

# name the list so files/objects are identifiable
names(chrtype_combined_plots) <- map_chr(lineage_tissue_combos, ~ paste0(.x$lineage, "_", .x$tissue))

# save all 8

iwalk(chrtype_combined_plots, function(p, name) {
  ggsave(
    filename = file.path(OUT_PLOT, paste0("DEG_vs_Cli_sexbias_ChrType_", name, ".pdf")),
    plot = p, width = 12, height = 8, dpi = 300
  )
})



# Plot across all lineages
lineage_order <- c("axg_B", "axp_B", "axi_WB_B1", "axi_PG_B1")
res_all_sb <- res_all_sb %>% mutate(lineage = factor(lineage, levels = lineage_order))

plot_bias_across_lineages <- function(df, bias_cat, tissue_name, title) {
  ggbetweenstats(
    data = df %>% filter(sex_bias == bias_cat, tissue == tissue_name),
    x = lineage, y = log2FoldChange,
    type = "nonparametric", p.adjust.method = "BH",
    title = title,
    ylab = "log2FC (partheno vs Cli)"
  )
}

# 6 plots: 3 sex_bias categories x 2 tissues
p_unbiased_legs   <- plot_bias_across_lineages(res_all_sb, "unbiased",      "legs",    "Unbiased genes - Legs")
p_male_legs       <- plot_bias_across_lineages(res_all_sb, "male-biased",   "legs",    "Male-biased genes - Legs")
p_female_legs     <- plot_bias_across_lineages(res_all_sb, "female-biased", "legs",    "Female-biased genes - Legs")

p_unbiased_gonads <- plot_bias_across_lineages(res_all_sb, "unbiased",      "ovaries", "Unbiased genes - Gonads")
p_male_gonads     <- plot_bias_across_lineages(res_all_sb, "male-biased",   "ovaries", "Male-biased genes - Gonads")
p_female_gonads   <- plot_bias_across_lineages(res_all_sb, "female-biased", "ovaries", "Female-biased genes - Gonads")







