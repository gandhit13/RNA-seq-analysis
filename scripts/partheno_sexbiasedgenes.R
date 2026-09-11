library(tidyverse)
library(DESeq2)
library(ggstatsplot)

# 1. Load raw counts -------------------------------------------------------------

# EAGLE-RC VCF-classified raw gene count files for each haplotype
COUNT_DIR <- "/nesi/nobackup/ga02470/rnaseq_map/counts_eagleVCF/raw_counts"

# Reads a single featureCounts-style count file and cleans up sample column names
# by extracting the standardised sample ID pattern (e.g. AXG-WB-L-1) from the BAM
# file names used as column headers. Also collapses Chr/Strand fields that may
# contain multiple ';'-separated values down to just the first value.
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

# Load and clean raw counts for each partheno lineage's B haplotype
axg_B_vcf_counts     <- clean_one_file_vcf(file.path(COUNT_DIR, "axg_B_eagleVCF_gene_counts.txt"))
axp_B_vcf_counts     <- clean_one_file_vcf(file.path(COUNT_DIR, "axp_B_eagleVCF_gene_counts.txt"))
axi_WB_B1_vcf_counts <- clean_one_file_vcf(file.path(COUNT_DIR, "axi_WB_B1_eagleVCF_gene_counts.txt"))
axi_PG_B1_vcf_counts <- clean_one_file_vcf(file.path(COUNT_DIR, "axi_PG_B1_eagleVCF_gene_counts.txt"))

# A haplotype counts (needed for Section B: A vs B homeolog expression)
axg_A1_vcf_counts    <- clean_one_file_vcf(file.path(COUNT_DIR, "axg_A1_eagleVCF_gene_counts.txt"))
axp_A1_vcf_counts    <- clean_one_file_vcf(file.path(COUNT_DIR, "axp_A1_eagleVCF_gene_counts.txt"))
axi_WB_A_vcf_counts  <- clean_one_file_vcf(file.path(COUNT_DIR, "axi_WB_A_eagleVCF_gene_counts.txt"))
axi_PG_A_vcf_counts  <- clean_one_file_vcf(file.path(COUNT_DIR, "axi_PG_A_eagleVCF_gene_counts.txt"))

# Restrict AXP to the WB population only — axp_B/axp_A1 count files contain
# both AXP-WB and AXP-MK samples pooled together
axp_B_vcf_counts  <- axp_B_vcf_counts  %>% select(Geneid, Chr, Start, End, Strand, Length, matches("^AXP-WB-"))
axp_A1_vcf_counts <- axp_A1_vcf_counts %>% select(Geneid, Chr, Start, End, Strand, Length, matches("^AXP-WB-"))

# Load counts for the sexual Clitarchus hookeri females (outgroup comparison)
cli_female_sexual_counts <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/counts_eagleNGI/cleaned/cleaned_counts/cli_female_sexual_gene_counts_cleaned.tsv",
                                       delim = "\t") %>% as.data.frame()

# Cli male-vs-female sex-bias classification (produced separately by the
# DEG_MvF_cli_sexual.R script — DESeq2 sex ~ Male/Female per tissue, genes
# classified unbiased/male-biased/female-biased at |log2FC|>2 & padj<0.05).
# Needed by attach_sex_bias() below to label each Orthogroup's Cli ortholog.
z_legs   <- read_tsv("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/results_df/DEG_MvF_legs_cli_sexual.tsv")
z_gonads <- read_tsv("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/results_df/DEG_MvF_gonads_cli_sexual.tsv")


# 2. Ortholog table --------------------------------------------------------------

# Single-copy ortholog table from OrthoFinder linking Orthogroup IDs to
# haplotype-specific gene IDs across all lineages
raw_ortho_df <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/orthofinder/results/Results_May02/Orthogroups/SCO_axg_axp_axi_allhaps_withCli.tsv",
                           delim = "\t") %>% as.data.frame()

# Standardise column naming (axg_A3_B -> axg_B), drop unused axx columns,
# and strip the ".t1"-style transcript suffix from every gene ID column
ortho_clean <- raw_ortho_df %>%
  dplyr::rename(axg_B = axg_A3_B) %>%
  mutate(across(-Orthogroup, ~stringr::str_remove(.x, "\\.t\\d+$")))

cat("Ortholog table (pre monophyly filter):", nrow(ortho_clean), "OGs\n")
# 8,602 orthologs


# Drop OGs flagged as non-reciprocally-monophyletic in gene-tree validation
# same phasing-artefact filter used in partheno_DESeq2_eagleVCF_filtOG.R.
# Filtering here (once, on the ortholog table itself) means every count table
# built from ortho_clean downstream — in both Section A and Section B — is
# automatically restricted to the filtered OG set.
og_remove <- readLines("/nesi/nobackup/ga02470/gene_trees/rephasing_HEB_OGgenes/OGs_to_remove_from_DESeq2.txt")
og_remove <- og_remove[og_remove != ""]
cat("OGs flagged non-monophyletic:", length(og_remove), "\n") #998

ortho_clean <- ortho_clean %>% filter(!Orthogroup %in% og_remove)
cat("Ortholog table (post monophyly filter):", nrow(ortho_clean), "OGs\n") #7,617 OGs


# 3. Subset raw counts to orthologs, keyed by Orthogroup -------------------------

# Works for any table with Geneid + (Chr/Start/End/Strand/Length) + sample cols

# Joins a raw count table onto the ortholog table (matching on the lineage-specific
# gene ID column) and re-keys rows by Orthogroup ID instead of Geneid, dropping
# the featureCounts metadata columns so only sample columns remain
subset_to_ortho <- function(counts_df, ortho_col) {
  meta_cols   <- intersect(c("Chr","Start","End","Strand","Length"), colnames(counts_df))
  sample_cols <- setdiff(colnames(counts_df), c("Geneid", meta_cols))
  counts_df %>%
    inner_join(ortho_clean %>% select(Orthogroup, Geneid = all_of(ortho_col)), by = "Geneid") %>%
    select(Orthogroup, all_of(sample_cols)) %>%
    column_to_rownames("Orthogroup")
}

# B haplotypes + Cli 
axg_B_counts_ortho      <- subset_to_ortho(axg_B_vcf_counts,     "axg_B")
axp_B_counts_ortho      <- subset_to_ortho(axp_B_vcf_counts,     "axp_B")
axi_WB_B1_counts_ortho  <- subset_to_ortho(axi_WB_B1_vcf_counts, "axi_B1")
axi_PG_B1_counts_ortho  <- subset_to_ortho(axi_PG_B1_vcf_counts, "axi_B1")
cli_sexual_counts_ortho <- subset_to_ortho(cli_female_sexual_counts, "cli")

# A haplotypes 
axg_A1_counts_ortho     <- subset_to_ortho(axg_A1_vcf_counts,    "axg_A1")
axp_A1_counts_ortho     <- subset_to_ortho(axp_A1_vcf_counts,    "axp_A1")
axi_WB_A_counts_ortho   <- subset_to_ortho(axi_WB_A_vcf_counts,  "axi_A")
axi_PG_A_counts_ortho   <- subset_to_ortho(axi_PG_A_vcf_counts,  "axi_A")


# 4. Common ortholog sets across haplotype groups --------------------------------

# Filter a list of Orthogroup-keyed count data frames down to a fixed OG set
filter_to_ogs <- function(counts_ortho, ogs) {
  counts_ortho[rownames(counts_ortho) %in% ogs, , drop = FALSE]
}

## Set 1: common across all B haplotypes + Cli (used in Section A) ----
common_ogs_B_cli <- Reduce(intersect, list(
  rownames(axg_B_counts_ortho),
  rownames(axp_B_counts_ortho),
  rownames(axi_WB_B1_counts_ortho),
  rownames(axi_PG_B1_counts_ortho),
  rownames(cli_sexual_counts_ortho)
))
cat("Common OGs across all B haps + Cli (set1):", length(common_ogs_B_cli), "\n")
# 6508 


## Set 2: common across all A haplotypes ----
common_ogs_A <- Reduce(intersect, list(
  rownames(axg_A1_counts_ortho),
  rownames(axp_A1_counts_ortho),
  rownames(axi_WB_A_counts_ortho),
  rownames(axi_PG_A_counts_ortho)
))
cat("Common OGs across all A haps (set2):", length(common_ogs_A), "\n")
# 7240


## Set 3: common across all A + B haplotypes + Cli (used in Section B) ----
common_ogs_AB_cli <- intersect(common_ogs_B_cli, common_ogs_A)
cat("Common OGs across all A+B haps + Cli (set3):", length(common_ogs_AB_cli), "\n")
# 6343


# B haps + Cli filtered to set1 (n = 6508)
axg_B_ortho_setA     <- filter_to_ogs(axg_B_counts_ortho,     common_ogs_B_cli)
axp_B_ortho_setA     <- filter_to_ogs(axp_B_counts_ortho,     common_ogs_B_cli)
axi_WB_B1_ortho_setA <- filter_to_ogs(axi_WB_B1_counts_ortho, common_ogs_B_cli)
axi_PG_B1_ortho_setA <- filter_to_ogs(axi_PG_B1_counts_ortho, common_ogs_B_cli)
cli_ortho_setA       <- filter_to_ogs(cli_sexual_counts_ortho, common_ogs_B_cli)

# A and B haps filtered to set3 (n = 6343)
axg_A1_ortho_setB    <- filter_to_ogs(axg_A1_counts_ortho,    common_ogs_AB_cli)
axg_B_ortho_setB     <- filter_to_ogs(axg_B_counts_ortho,     common_ogs_AB_cli)
axp_A1_ortho_setB    <- filter_to_ogs(axp_A1_counts_ortho,    common_ogs_AB_cli)
axp_B_ortho_setB     <- filter_to_ogs(axp_B_counts_ortho,     common_ogs_AB_cli)
axi_WB_A_ortho_setB  <- filter_to_ogs(axi_WB_A_counts_ortho,  common_ogs_AB_cli)
axi_WB_B1_ortho_setB <- filter_to_ogs(axi_WB_B1_counts_ortho, common_ogs_AB_cli)
axi_PG_A_ortho_setB  <- filter_to_ogs(axi_PG_A_counts_ortho,  common_ogs_AB_cli)
axi_PG_B1_ortho_setB <- filter_to_ogs(axi_PG_B1_counts_ortho, common_ogs_AB_cli)



# 5. colData: tissue + repro_mode from sample names -------------------------------
# axg/axp/axi samples use "-L-"/"-O-"; cli samples use "-L-"/"-O-" too (CLF-TP-L-2 etc)
# Builds a DESeq2-style colData data frame from sample names: infers tissue
# (legs vs ovaries) from the "-L-" substring, and tags every sample with the
# supplied reproductive mode label
make_coldata <- function(counts_ortho, repro_mode) {
  data.frame(
    sample     = colnames(counts_ortho),
    tissue     = ifelse(grepl("-L-", colnames(counts_ortho)), "legs", "ovaries"),
    repro_mode = repro_mode
  ) %>% column_to_rownames("sample")
}

# Build colData for each partheno lineage (all obligate_partheno) and for Cli (sexual)
coldata_axg_B     <- make_coldata(axg_B_counts_ortho,     "obligate_partheno")
coldata_axp_B     <- make_coldata(axp_B_counts_ortho,     "obligate_partheno")
coldata_axi_WB_B1 <- make_coldata(axi_WB_B1_counts_ortho, "obligate_partheno")
coldata_axi_PG_B1 <- make_coldata(axi_PG_B1_counts_ortho, "obligate_partheno")
coldata_cli_sex   <- make_coldata(cli_sexual_counts_ortho, "sexual")

OUT_PLOT <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/sex_bias_partheno"


# 6. Output folders -----------------------------------------------------------------

# Top-level output dir, with a results/ and plots/ subfolder for each section,
# so DESeq2 result tables and their plots don't all end up mixed together in
# one flat directory
OUT_DIR       <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/sex_bias_partheno"
OUT_A_RESULTS <- file.path(OUT_DIR, "B_vs_Cli",       "results")
OUT_A_PLOTS   <- file.path(OUT_DIR, "B_vs_Cli",       "plots")
OUT_B_RESULTS <- file.path(OUT_DIR, "A_vs_B_homeolog", "results")
OUT_B_PLOTS   <- file.path(OUT_DIR, "A_vs_B_homeolog", "plots")

for (d in c(OUT_A_RESULTS, OUT_A_PLOTS, OUT_B_RESULTS, OUT_B_PLOTS)) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}


# 7. B haplotypes vs Clitarchus ------------------------------------------------------

## Gene filter: present in majority of reps in BOTH groups ----

# Keep OG if it has >= 10 counts in at least smallestGroupSize samples,
# pooled across both groups — as recommended by the DESeq2 vignette
filter_genes_majority <- function(counts, par_cols, sex_cols) {
  smallestGroupSize <- min(length(par_cols), length(sex_cols))
  keep <- rowSums(counts[, c(par_cols, sex_cols)] >= 10) >= smallestGroupSize
  counts[keep, ]
}

## DESeq2 pipeline ----

run_deseq_vs_cli <- function(partheno_counts_ortho, partheno_coldata, cli_counts_ortho, tissue_name, lineage_label) {
  
  # get the sample names for this tissue separately for each partheno_B and Cli
  par_samples <- rownames(partheno_coldata)[partheno_coldata$tissue == tissue_name]
  cli_samples <- rownames(coldata_cli_sex)[coldata_cli_sex$tissue == tissue_name]
  
  # restrict to orthologs present in both the partheno_B and Cli count tables
  shared_ogs <- intersect(rownames(partheno_counts_ortho), rownames(cli_counts_ortho))
  cat(lineage_label, tissue_name, "- shared orthologs with Cli:", length(shared_ogs), "\n")
  
  # combine partheno + Cli counts into one matrix, restricted to shared OGs and this tissue's samples
  combined_cts <- cbind(
    partheno_counts_ortho[shared_ogs, par_samples, drop = FALSE],
    cli_counts_ortho[shared_ogs, cli_samples, drop = FALSE]
  )
  
  # combine the matching colData for both groups, in the same sample order as combined_cts
  combined_cd <- bind_rows(
    partheno_coldata[par_samples, , drop = FALSE],
    coldata_cli_sex[cli_samples, , drop = FALSE]
  )
  combined_cd <- combined_cd[colnames(combined_cts), ]
  
  # pre-filter low-count genes before running DESeq2
  filtered_cts <- filter_genes_majority(combined_cts, par_samples, cli_samples)
  cat(lineage_label, tissue_name, "- genes before/after filter:",
      nrow(combined_cts), "->", nrow(filtered_cts), "\n")
  
  # convert data.frame -> matrix, then to integer storage mode (DESeq2 requires this)
  filtered_cts <- as.matrix(filtered_cts)
  storage.mode(filtered_cts) <- "integer"
  
  # build the DESeq2 object: one factor (repro_mode: obligate_partheno vs sexual)
  dds <- DESeqDataSetFromMatrix(countData = filtered_cts,
                                colData   = combined_cd,
                                design    = ~ repro_mode)
  # set "sexual" (Cli) as the reference level, so results are partheno-vs-Cli
  dds$repro_mode <- relevel(dds$repro_mode, ref = "sexual")
  # fit the model (size factors, dispersions, Wald test)
  dds <- DESeq(dds)
  
  # mean normalized expression per group, for reference alongside log2FC
  bmab <- sapply(levels(dds$repro_mode), function(lvl)
    rowMeans(counts(dds, normalized = TRUE)[, dds$repro_mode == lvl]))
  bmab <- bmab[rownames(dds), ]
  colnames(bmab) <- paste0("mean_norm_", colnames(bmab))
  
  # extract results for the partheno-vs-Cli contrast, tidy, tag with lineage/tissue
  res <- results(dds, alpha = 0.05,
                 contrast = c("repro_mode", "obligate_partheno", "sexual")) %>%
    as.data.frame() %>%
    cbind(bmab, .) %>%
    rownames_to_column("Orthogroup") %>%
    mutate(lineage = lineage_label, tissue = tissue_name)
  
  # genes with pvalue == 1 get padj set to 1 rather than left as NA
  res$padj[!is.na(res$pvalue) & res$pvalue == 1] <- 1
  res
}


## Run for every B haplotype x both tissues ----
# All calls pass the set1-filtered B-hap and Cli tables, so every lineage x
# tissue comparison here is drawn from the same OG universe.

res_axg_B_legs     <- run_deseq_vs_cli(axg_B_ortho_setA,     coldata_axg_B,     cli_ortho_setA, "legs",    "axg_B")
res_axg_B_ovary    <- run_deseq_vs_cli(axg_B_ortho_setA,     coldata_axg_B,     cli_ortho_setA, "ovaries", "axg_B")
res_axp_B_legs     <- run_deseq_vs_cli(axp_B_ortho_setA,     coldata_axp_B,     cli_ortho_setA, "legs",    "axp_B")
res_axp_B_ovary    <- run_deseq_vs_cli(axp_B_ortho_setA,     coldata_axp_B,     cli_ortho_setA, "ovaries", "axp_B")
res_axiWB_B1_legs  <- run_deseq_vs_cli(axi_WB_B1_ortho_setA, coldata_axi_WB_B1, cli_ortho_setA, "legs",    "axi_WB_B1")
res_axiWB_B1_ovary <- run_deseq_vs_cli(axi_WB_B1_ortho_setA, coldata_axi_WB_B1, cli_ortho_setA, "ovaries", "axi_WB_B1")
res_axiPG_B1_legs  <- run_deseq_vs_cli(axi_PG_B1_ortho_setA, coldata_axi_PG_B1, cli_ortho_setA, "legs",    "axi_PG_B1")
res_axiPG_B1_ovary <- run_deseq_vs_cli(axi_PG_B1_ortho_setA, coldata_axi_PG_B1, cli_ortho_setA, "ovaries", "axi_PG_B1")

# Combine all 8 lineage x tissue result tables into one long data frame
res_all <- bind_rows(res_axg_B_legs, res_axg_B_ovary,
                     res_axp_B_legs, res_axp_B_ovary,
                     res_axiWB_B1_legs, res_axiWB_B1_ovary,
                     res_axiPG_B1_legs, res_axiPG_B1_ovary)

# save the raw partheno-vs-Cli results
saveRDS(res_all, file.path(OUT_A_RESULTS, "res_all_B_vs_Cli.rds"))
write.csv(res_all, file.path(OUT_A_RESULTS, "res_all_B_vs_Cli.csv"), row.names = FALSE)



## Attach Cli sex-bias category (legs -> z_legs, ovaries -> z_gonads) ----

# Joins each Orthogroup's DESeq2 result to its Clitarchus sex-bias category
# (unbiased / male-biased / female-biased), using the tissue-appropriate
# sex-bias lookup table (z_legs for legs, z_gonads for ovaries). ortho_clean
# carries `cli` natively from the withCli SCO table. Drops rows with no
# sex-bias annotation or no log2FC value.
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

# save the sex-bias-annotated results
saveRDS(res_all_sb, file.path(OUT_A_RESULTS, "res_all_sb_B_vs_Cli.rds"))
write.csv(res_all_sb, file.path(OUT_A_RESULTS, "res_all_sb_B_vs_Cli.csv"), row.names = FALSE)




## Plot: log2FC by sex-bias category, per lineage x tissue ----

# Fix factor level order for sex-bias category so plots are consistently ordered
sex_bias_order <- c("unbiased", "male-biased", "female-biased")
res_all_sb <- res_all_sb %>% mutate(sex_bias = factor(sex_bias, levels = sex_bias_order))

# Draws a non-parametric between-groups comparison (ggbetweenstats) of
# log2FC (partheno vs Cli) across sex-bias categories, for one lineage x tissue combo
plot_lineage_sexbias <- function(df, lineage_name, tissue_name, title) {
  ggbetweenstats(
    data = df %>% filter(lineage == lineage_name, tissue == tissue_name),
    x = sex_bias, y = log2FoldChange,
    type = "nonparametric", p.adjust.method = "BH",
    title = title,
    ylab = "log2FC (partheno vs Cli)"
  )
}

# Generate one plot per lineage x tissue combination (8 total)
p_axg_B_legs     <- plot_lineage_sexbias(res_all_sb, "axg_B",     "legs",    "AXG-B legs")
p_axg_B_ovary    <- plot_lineage_sexbias(res_all_sb, "axg_B",     "ovaries", "AXG-B gonads")
p_axp_B_legs     <- plot_lineage_sexbias(res_all_sb, "axp_B",     "legs",    "AXP-B legs")
p_axp_B_ovary    <- plot_lineage_sexbias(res_all_sb, "axp_B",     "ovaries", "AXP-B gonads")
p_axiWB_B1_legs  <- plot_lineage_sexbias(res_all_sb, "axi_WB_B1", "legs",    "AXI-WB-B1 legs")
p_axiWB_B1_ovary <- plot_lineage_sexbias(res_all_sb, "axi_WB_B1", "ovaries", "AXI-WB-B1 gonads")
p_axiPG_B1_legs  <- plot_lineage_sexbias(res_all_sb, "axi_PG_B1", "legs",    "AXI-PG-B1 legs")
p_axiPG_B1_ovary <- plot_lineage_sexbias(res_all_sb, "axi_PG_B1", "ovaries", "AXI-PG-B1 gonads")

# Bundle the 8 plots into a named list so filenames can be derived from list names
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

# Save each plot to PDF, one file per lineage x tissue combo
iwalk(plot_lineage_sexbias_list, function(p, name) {
  ggsave(
    filename = file.path(OUT_A_PLOTS, paste0("DEG_vs_Cli_sexbias_", name, ".pdf")),
    plot = p, width = 10, height = 7, dpi = 300
  )
})


## ChrType annotation for B haps + Cli only (X vs Autosomes) ----

# Annotates each Orthogroup with chromosome type (X vs Autosomes) for Cli and
# for each partheno B haplotype. Cli's X is scaffold_2; for the partheno
# lineages, X-linked genes are identified by a "chr02_" prefix in the gene ID.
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

# Attach ChrType (X vs Autosomes) onto the sex-bias results table
res_all_sb_chr <- res_all_sb %>%
  left_join(chrtype_lookup_B, by = c("Orthogroup", "lineage")) %>%
  filter(!is.na(ChrType)) %>%
  mutate(ChrType = factor(ChrType, levels = c("X", "Autosomes")))

# n per lineage x tissue x sex_bias x ChrType — check before trusting small cells
res_all_sb_chr %>% dplyr::count(lineage, tissue, sex_bias, ChrType)

# save the ChrType-annotated results
saveRDS(res_all_sb_chr, file.path(OUT_A_RESULTS, "res_all_sb_chr_B_vs_Cli.rds"))
write.csv(res_all_sb_chr, file.path(OUT_A_RESULTS, "res_all_sb_chr_B_vs_Cli.csv"), row.names = FALSE)


## Plot: log2FC by sex-bias category x ChrType ----

# Draws log2FC (partheno vs Cli) split jointly by sex-bias category AND
# chromosome type (X vs Autosomes), for one lineage x tissue combo, as a
# 6-level combined grouping variable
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

# Define the 8 lineage x tissue combinations and their plot titles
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

# Generate all 8 combined sex-bias x ChrType plots
chrtype_combined_plots <- map(lineage_tissue_combos, function(x) {
  plot_lineage_tissue_chrtype_combined(res_all_sb_chr, x$lineage, x$tissue, x$title)
})

# name the list so files/objects are identifiable
names(chrtype_combined_plots) <- map_chr(lineage_tissue_combos, ~ paste0(.x$lineage, "_", .x$tissue))

# Save each combined sex-bias x ChrType plot to PDF
iwalk(chrtype_combined_plots, function(p, name) {
  ggsave(
    filename = file.path(OUT_A_PLOTS, paste0("DEG_vs_Cli_sexbias_ChrType_", name, ".pdf")),
    plot = p, width = 12, height = 8, dpi = 300
  )
})


## Plot: log2FC across all lineages, per sex-bias category ----

# Fix lineage factor order so cross-lineage plots display in a consistent sequence
lineage_order <- c("axg_B", "axp_B", "axi_WB_B1", "axi_PG_B1")
res_all_sb <- res_all_sb %>% mutate(lineage = factor(lineage, levels = lineage_order))

# For a single sex-bias category and tissue, compares log2FC (partheno vs Cli)
# across all four lineages side by side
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

# Bundle and save the 6 cross-lineage plots
plot_bias_across_lineages_list <- list(
  unbiased_legs   = p_unbiased_legs,
  male_legs       = p_male_legs,
  female_legs     = p_female_legs,
  unbiased_gonads = p_unbiased_gonads,
  male_gonads     = p_male_gonads,
  female_gonads   = p_female_gonads
)

iwalk(plot_bias_across_lineages_list, function(p, name) {
  ggsave(
    filename = file.path(OUT_A_PLOTS, paste0("DEG_vs_Cli_sexbias_acrossLineages_", name, ".pdf")),
    plot = p, width = 10, height = 7, dpi = 300
  )
})












