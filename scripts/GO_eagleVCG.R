# Load libraries ----------------------------------------------------------

# THIS IS A BACK UP

library(tidyverse)
library(stringr)
library(ggrepel)
library(ggplot2)
library(ggpubr)
library(ggstatsplot)
library(ggsignif)
library(DESeq2)
library(tidyr)
library(clusterProfiler)
library(tidyr)
library(ontologyIndex)
library(readr)

setwd("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC")


# GO for padj0.5_min10counts ----------------------------------------------

## Load Rdata -----
OUT_DIR_VCF <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF/commonOrtho_paj0.5_min10counts"

axg_vcf_legs   <- readRDS(file.path(OUT_DIR_VCF, "axg_vcf_legs_full.rds"))
axg_vcf_ovary  <- readRDS(file.path(OUT_DIR_VCF, "axg_vcf_ovary_full.rds"))

axp_WB_vcf_legs   <- readRDS(file.path(OUT_DIR_VCF, "axp_WB_vcf_legs_full.rds"))
axp_WB_vcf_ovary  <- readRDS(file.path(OUT_DIR_VCF, "axp_WB_vcf_ovary_full.rds"))

axi_WB_vcf_legs   <- readRDS(file.path(OUT_DIR_VCF, "axi_WB_vcf_legs_full.rds"))
axi_WB_vcf_ovary  <- readRDS(file.path(OUT_DIR_VCF, "axi_WB_vcf_ovary_full.rds"))

axi_PG_vcf_legs   <- readRDS(file.path(OUT_DIR_VCF, "axi_PG_vcf_legs_full.rds"))
axi_PG_vcf_ovary  <- readRDS(file.path(OUT_DIR_VCF, "axi_PG_vcf_ovary_full.rds"))


## Load GO ontology database -----
# The .obo file contains the full GO database with term IDs, names and relationships

go_obo <- "/nesi/nobackup/ga02470/annotation/go.obo"
if (!file.exists(go_obo)) {
  download.file("https://purl.obolibrary.org/obo/go.obo", go_obo)
}

# prepare the term to name table
ontology <- get_ontology(
  file                    = go_obo,
  propagate_relationships = "is_a",
  extract_tags            = "everything",
  merge_equivalent_terms  = TRUE) #collapse synonymous GO terms


cat("Ontology loaded:", length(ontology$id), "terms\n") #48,332 GO terms


## Build GO term tables from eggNOG annotations -------

EGGNOG_DIR <- "/nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/eggnog_whole_genomes"

build_go_tables <- function(emapper_file) {
  eggnog <- read_tsv(emapper_file, comment = "##", col_types = cols()) %>%
    rename(query = `#query`) %>%
    dplyr::select(query, GOs) %>%
    dplyr::filter(GOs != "-") %>%
    separate_rows(GOs, sep = ",") %>% #split GO terms into one row per GO term per gene
    mutate(gene = gsub("\\.t\\d+$", "", query)) %>% #remove transcript id
    dplyr::select(term = GOs, gene) %>%
    distinct() %>%
    drop_na()
  
  # human-readable names for GO terms
  term2name <- eggnog %>%
    mutate(name = ontology$name[term]) %>%
    dplyr::select(term, name) %>%
    distinct() %>%
    drop_na() %>%
    filter(!grepl("obsolete", name)) #remove deprecated GO terms
  
  # genes associated with those GO terms
  term2gene <- eggnog %>%
    filter(term %in% term2name$term) #keep term2gene and term2name consistent
  
  list(term2gene = term2gene, term2name = term2name)
}

go_axg <- build_go_tables(file.path(EGGNOG_DIR, "axg_annevo_gemoma_combined.emapper.annotations"))
go_axp <- build_go_tables(file.path(EGGNOG_DIR, "axp_annevo_gemoma_combined.emapper.annotations"))
go_axi <- build_go_tables(file.path(EGGNOG_DIR, "axi_annevo_gemoma_combined.emapper.annotations"))

head(go_axg)


## Build background gene set ----
## Using common homoeolog pairs ~7,526 tested across all lineages
## Same OG set, but the gene IDs are different across lineages and haplotypes

background_genes_axg_A1 <- sco %>% filter(Orthogroup %in% common_ogs_vcf) %>% pull(axg_A1)   %>% na.omit() %>% gsub("\\.t\\d+$", "", .)
background_genes_axg_B  <- sco %>% filter(Orthogroup %in% common_ogs_vcf) %>% pull(axg_A3_B) %>% na.omit() %>% gsub("\\.t\\d+$", "", .)
background_genes_axp_A1 <- sco %>% filter(Orthogroup %in% common_ogs_vcf) %>% pull(axp_A1)   %>% na.omit() %>% gsub("\\.t\\d+$", "", .)
background_genes_axp_B  <- sco %>% filter(Orthogroup %in% common_ogs_vcf) %>% pull(axp_B)    %>% na.omit() %>% gsub("\\.t\\d+$", "", .)
background_genes_axi_A  <- sco %>% filter(Orthogroup %in% common_ogs_vcf) %>% pull(axi_A)    %>% na.omit() %>% gsub("\\.t\\d+$", "", .)
background_genes_axi_B1 <- sco %>% filter(Orthogroup %in% common_ogs_vcf) %>% pull(axi_B1)   %>% na.omit() %>% gsub("\\.t\\d+$", "", .)

head(background_genes_axg_A1)

# sanity check: should be 7526 genes
cat("AXG A1:", length(background_genes_axg_A1), "B:", length(background_genes_axg_B),  "\n")
cat("AXP A1:", length(background_genes_axp_A1), "B:", length(background_genes_axp_B),  "\n")
cat("AXI A: ", length(background_genes_axi_A),  "B1:",length(background_genes_axi_B1), "\n")


## Extract dominant gene sets -----

get_dom_genes <- function(deseq_obj, dom_type, sco_col) {
  deseq_obj$res_df %>%
    filter(!is.na(padj)) %>%
    standardise_dominance() %>%
    filter(dominance == dom_type) %>%
    pull(Orthogroup) %>%
    # find OG in the SCO table and search its corresponding gene IDs
    { sco[[sco_col]][match(., sco$Orthogroup)] } %>%
    na.omit() %>%
    gsub("\\.t\\d+$", "", .)
}

# AXG
axg_legs_A_genes   <- get_dom_genes(axg_vcf_legs,  "A_dominant", "axg_A1")
axg_legs_B_genes   <- get_dom_genes(axg_vcf_legs,  "B_dominant", "axg_A3_B")
axg_ovary_A_genes  <- get_dom_genes(axg_vcf_ovary, "A_dominant", "axg_A1")
axg_ovary_B_genes  <- get_dom_genes(axg_vcf_ovary, "B_dominant", "axg_A3_B")

# AXP WB
axp_legs_A_genes   <- get_dom_genes(axp_WB_vcf_legs,  "A_dominant", "axp_A1")
axp_legs_B_genes   <- get_dom_genes(axp_WB_vcf_legs,  "B_dominant", "axp_B")
axp_ovary_A_genes  <- get_dom_genes(axp_WB_vcf_ovary, "A_dominant", "axp_A1")
axp_ovary_B_genes  <- get_dom_genes(axp_WB_vcf_ovary, "B_dominant", "axp_B")

# AXI WB
axi_WB_legs_A_genes  <- get_dom_genes(axi_WB_vcf_legs,  "A_dominant", "axi_A")
axi_WB_legs_B_genes  <- get_dom_genes(axi_WB_vcf_legs,  "B_dominant", "axi_B1")
axi_WB_ovary_A_genes <- get_dom_genes(axi_WB_vcf_ovary, "A_dominant", "axi_A")
axi_WB_ovary_B_genes <- get_dom_genes(axi_WB_vcf_ovary, "B_dominant", "axi_B1")

# AXI PG
axi_PG_legs_A_genes  <- get_dom_genes(axi_PG_vcf_legs,  "A_dominant", "axi_A")
axi_PG_legs_B_genes  <- get_dom_genes(axi_PG_vcf_legs,  "B_dominant", "axi_B1")
axi_PG_ovary_A_genes <- get_dom_genes(axi_PG_vcf_ovary, "A_dominant", "axi_A")
axi_PG_ovary_B_genes <- get_dom_genes(axi_PG_vcf_ovary, "B_dominant", "axi_B1")

cat("\nGene set sizes:\n")
cat("AXG   legs  A:", length(axg_legs_A_genes),    "B:", length(axg_legs_B_genes),    "\n")
cat("AXG   ovary A:", length(axg_ovary_A_genes),   "B:", length(axg_ovary_B_genes),   "\n")
cat("AXP   legs  A:", length(axp_legs_A_genes),    "B:", length(axp_legs_B_genes),    "\n")
cat("AXP   ovary A:", length(axp_ovary_A_genes),   "B:", length(axp_ovary_B_genes),   "\n")
cat("AXI WB legs  A:", length(axi_WB_legs_A_genes),"B:", length(axi_WB_legs_B_genes),"\n")
cat("AXI WB ovary A:", length(axi_WB_ovary_A_genes),"B:",length(axi_WB_ovary_B_genes),"\n")
cat("AXI PG legs  A:", length(axi_PG_legs_A_genes),"B:", length(axi_PG_legs_B_genes),"\n")
cat("AXI PG ovary A:", length(axi_PG_ovary_A_genes),"B:",length(axi_PG_ovary_B_genes),"\n")


## ORA (Over-Representation Analysis) ----

OUT_GO <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF/commonOrtho_paj0.5_min10counts/GO_analysis"
dir.create(OUT_GO, showWarnings = FALSE, recursive = TRUE)

run_ora <- function(genes, background, term2gene, term2name, label) {
  
  cat("Running ORA:", label, "— n genes:", length(genes), "\n")
  
  # Only run ORA if atleast 5 genes in the set
  if (length(genes) < 5) {
    cat("  Skipping — too few genes\n")
    return(NULL)
  }
  
  enrich <- enricher(
    gene         = genes,
    TERM2GENE    = term2gene,
    TERM2NAME    = term2name,
    universe     = background,
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.05,
    pAdjustMethod = "BH",
    minGSSize     = 5,    # min genes in background for a term to be tested
    maxGSSize     = 200   # exclude very broad terms with >500 background genes
  )
  
  if (is.null(enrich) || nrow(enrich@result) == 0) {
    cat("  No enrichment results\n")
    return(NULL)
  }
  
  # Save results
  write.csv(enrich@result,
            file.path(OUT_GO, paste0(label, "_GO_ORA.csv")),
            row.names = FALSE)
  
  # Plot if significant results
  if (any(enrich@result$p.adjust <= 0.05)) {
    p <- dotplot(enrich,
                 x            = "GeneRatio",
                 color        = "p.adjust",
                 orderBy      = "x",
                 showCategory = 100, #show max 100 terms
                 font.size    = 8) +
      ggtitle(paste("GO -", gsub("_", " ", label)))
    
    ggsave(file.path(OUT_GO, paste0(label, "_GO_dotplot.pdf")),
           p, width = 10, height = 8)
    
    cat("  Significant terms:", sum(enrich@result$p.adjust <= 0.05), "\n")
  } else {
    cat("  No significant terms after BH correction\n")
  }
  
  enrich
}


go_results <- list(
  # AXG
  axg_legs_A  = run_ora(axg_legs_A_genes,  background_genes_axg_A1, go_axg$term2gene, go_axg$term2name, "axg_legs_A_dominant"),
  axg_legs_B  = run_ora(axg_legs_B_genes,  background_genes_axg_B,  go_axg$term2gene, go_axg$term2name, "axg_legs_B_dominant"),
  axg_ovary_A = run_ora(axg_ovary_A_genes, background_genes_axg_A1, go_axg$term2gene, go_axg$term2name, "axg_ovary_A_dominant"),
  axg_ovary_B = run_ora(axg_ovary_B_genes, background_genes_axg_B,  go_axg$term2gene, go_axg$term2name, "axg_ovary_B_dominant"),
  
  # AXP WB
  axp_legs_A  = run_ora(axp_legs_A_genes,  background_genes_axp_A1, go_axp$term2gene, go_axp$term2name, "axp_WB_legs_A_dominant"),
  axp_legs_B  = run_ora(axp_legs_B_genes,  background_genes_axp_B,  go_axp$term2gene, go_axp$term2name, "axp_WB_legs_B_dominant"),
  axp_ovary_A = run_ora(axp_ovary_A_genes, background_genes_axp_A1, go_axp$term2gene, go_axp$term2name, "axp_WB_ovary_A_dominant"),
  axp_ovary_B = run_ora(axp_ovary_B_genes, background_genes_axp_B,  go_axp$term2gene, go_axp$term2name, "axp_WB_ovary_B_dominant"),
  
  # AXI WB
  axi_WB_legs_A  = run_ora(axi_WB_legs_A_genes,  background_genes_axi_A,  go_axi$term2gene, go_axi$term2name, "axi_WB_legs_A_dominant"),
  axi_WB_legs_B  = run_ora(axi_WB_legs_B_genes,  background_genes_axi_B1, go_axi$term2gene, go_axi$term2name, "axi_WB_legs_B_dominant"),
  axi_WB_ovary_A = run_ora(axi_WB_ovary_A_genes, background_genes_axi_A,  go_axi$term2gene, go_axi$term2name, "axi_WB_ovary_A_dominant"),
  axi_WB_ovary_B = run_ora(axi_WB_ovary_B_genes, background_genes_axi_B1, go_axi$term2gene, go_axi$term2name, "axi_WB_ovary_B_dominant"),
  
  # AXI PG
  axi_PG_legs_A  = run_ora(axi_PG_legs_A_genes,  background_genes_axi_A,  go_axi$term2gene, go_axi$term2name, "axi_PG_legs_A_dominant"),
  axi_PG_legs_B  = run_ora(axi_PG_legs_B_genes,  background_genes_axi_B1, go_axi$term2gene, go_axi$term2name, "axi_PG_legs_B_dominant"),
  axi_PG_ovary_A = run_ora(axi_PG_ovary_A_genes, background_genes_axi_A,  go_axi$term2gene, go_axi$term2name, "axi_PG_ovary_A_dominant"),
  axi_PG_ovary_B = run_ora(axi_PG_ovary_B_genes, background_genes_axi_B1, go_axi$term2gene, go_axi$term2name, "axi_PG_ovary_B_dominant")
)


# getENRICH --------------------------------------------------------------


OUT <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF/commonOrtho_paj0.5_min10counts/getENRICH/axg_ovary_A"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# Background genes (no header needed for bash, we'll add "gene" header for getENRICH later)
writeLines(background_genes_axg_A1, file.path(OUT, "background_genes.txt"))

# A-dominant foreground
writeLines(axg_ovary_A_genes, file.path(OUT, "genes_of_interest.txt"))

# Verify files written correctly
cat("Background:", length(readLines(file.path(OUT, "background_genes.txt"))), "lines\n")
cat("Foreground:", length(readLines(file.path(OUT, "genes_of_interest.txt"))), "lines\n")









# 11b. DESeq2 (padj0.5, lfc1, min10 counts) --------------------------------------------------------------


run_deseq2_default_padj_lfc1 <- function(counts_matrix, col_data, hap_ref, hap_test,
                                         design_formula, output_prefix = NULL,
                                         output_dir = "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF/commonOrtho_paj0.5_lfc1_min10counts") {
  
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
  res_df$dominance[res_df$padj <= 0.05 & res_df$log2FoldChange > 1] <- paste0(hap_test, "_dominant")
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

# AXG
axg_vcf_legs_lfc1 <- run_deseq2_default_padj_lfc1(
  counts_matrix  = axg_mats$legs,
  col_data       = axg_col_data_legs,
  hap_ref        = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axg_vcf_legs")

axg_vcf_ovary_lfc1 <- run_deseq2_default_padj_lfc1(
  counts_matrix  = axg_mats$ovary,
  col_data       = axg_col_data_ovary,
  hap_ref        = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axg_vcf_ovary")

# AXP
axp_WB_vcf_legs_lfc1 <- run_deseq2_default_padj_lfc1(
  counts_matrix  = axp_WB_mats$legs,
  col_data       = axp_WB_col_data_legs,
  hap_ref        = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axp_WB_vcf_legs")

axp_WB_vcf_ovary_lfc1 <- run_deseq2_default_padj_lfc1(
  counts_matrix  = axp_WB_mats$ovary,
  col_data       = axp_WB_col_data_ovary,
  hap_ref        = "B", hap_test = "A1",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axp_WB_vcf_ovary")

# AXI
axi_WB_vcf_legs_lfc1 <- run_deseq2_default_padj_lfc1(
  counts_matrix  = axi_WB_mats$legs,
  col_data       = axi_WB_col_data_legs,
  hap_ref        = "B1", hap_test = "A",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axi_WB_vcf_legs")

axi_WB_vcf_ovary_lfc1 <- run_deseq2_default_padj_lfc1(
  counts_matrix  = axi_WB_mats$ovary,
  col_data       = axi_WB_col_data_ovary,
  hap_ref        = "B1", hap_test = "A",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axi_WB_vcf_ovary")

axi_PG_vcf_legs_lfc1 <- run_deseq2_default_padj_lfc1(
  counts_matrix  = axi_PG_mats$legs,
  col_data       = axi_PG_col_data_legs,
  hap_ref        = "B1", hap_test = "A",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axi_PG_vcf_legs")

axi_PG_vcf_ovary_lfc1 <- run_deseq2_default_padj_lfc1(
  counts_matrix  = axi_PG_mats$ovary,
  col_data       = axi_PG_col_data_ovary,
  hap_ref        = "B1", hap_test = "A",
  design_formula = "~ sample_id + haplotype",
  output_prefix  = "axi_PG_vcf_ovary")



## Volcano plots --------
p_axg_legs_lfc1     <- plot_volcano_padj(axg_vcf_legs_lfc1,     "axg_vcf_legs")
p_axg_ovary_lfc1    <- plot_volcano_padj(axg_vcf_ovary_lfc1,    "axg_vcf_ovary")
p_axp_WB_legs_lfc1  <- plot_volcano_padj(axp_WB_vcf_legs_lfc1,  "axp_WB_vcf_legs")
p_axp_WB_ovary_lfc1 <- plot_volcano_padj(axp_WB_vcf_ovary_lfc1, "axp_WB_vcf_ovary")
p_axi_WB_legs_lfc1  <- plot_volcano_padj(axi_WB_vcf_legs_lfc1,  "axi_WB_vcf_legs")
p_axi_WB_ovary_lfc1 <- plot_volcano_padj(axi_WB_vcf_ovary_lfc1, "axi_WB_vcf_ovary")
p_axi_PG_legs_lfc1  <- plot_volcano_padj(axi_PG_vcf_legs_lfc1,  "axi_PG_vcf_legs")
p_axi_PG_ovary_lfc1 <- plot_volcano_padj(axi_PG_vcf_ovary_lfc1, "axi_PG_vcf_ovary")

# 2x4 panel — legs top row, ovary bottom row
library(patchwork)

(p_axg_legs_lfc1  | p_axp_WB_legs_lfc1  | p_axi_WB_legs_lfc1  | p_axi_PG_legs_lfc1) /
  (p_axg_ovary_lfc1 | p_axp_WB_ovary_lfc1 | p_axi_WB_ovary_lfc1 | p_axi_PG_ovary_lfc1) +
  plot_annotation(
    title    = "Eagle-VCF DESeq2 - A vs B haplotype",
    subtitle = "Legs (top) | Ovary (bottom)",
    theme    = theme(plot.title    = element_text(size = 13, face = "bold"),
                     plot.subtitle = element_text(size = 10))
  )

ggsave("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF/commonOrtho_paj0.5_lfc1_min10counts/volcano_2x4.pdf",
       width = 20, height = 15)


## Upset plot for shared HEB genes -------

# Define datasets
datasets_legs_lfc1 <- list(
  axg_legs_lfc1    = axg_vcf_legs_lfc1$res_df,
  axp_WB_legs_lfc1 = axp_WB_vcf_legs_lfc1$res_df,
  axi_WB_legs_lfc1 = axi_WB_vcf_legs_lfc1$res_df,
  axi_PG_legs_lfc1 = axi_PG_vcf_legs_lfc1$res_df
)

datasets_ovary_lfc1 <- list(
  axg_ovary_lfc1    = axg_vcf_ovary_lfc1$res_df,
  axp_WB_ovary_lfc1 = axp_WB_vcf_ovary_lfc1$res_df,
  axi_WB_ovary_lfc1 = axi_WB_vcf_ovary_lfc1$res_df,
  axi_PG_ovary_lfc1 = axi_PG_vcf_ovary_lfc1$res_df
)

# Standardize dominance labels
standardise_dominance <- function(res_df) {
  res_df %>%
    mutate(dominance = case_when(
      grepl("^A", dominance) ~ "A_dominant",
      grepl("^B", dominance) ~ "B_dominant",
      TRUE ~ "Nondominant"
    ))
}

# Extract dominant orthologs
get_dominant_sets <- function(datasets, dominance_type) {
  lapply(datasets, function(df) {
    df <- standardise_dominance(df)
    df$Orthogroup[df$dominance == dominance_type]
  })
}

# Build binary membership matrix
make_combined_mat <- function(dominance_type) {
  sets_legs  <- get_dominant_sets(datasets_legs,  dominance_type)
  sets_ovary <- get_dominant_sets(datasets_ovary, dominance_type)
  combined   <- c(sets_legs, sets_ovary)
  names(combined) <- c(names(datasets_legs), names(datasets_ovary))
  fromList(combined)
}

A_mat_lfc1 <- make_combined_mat("A_dominant")
B_mat_lfc1 <- make_combined_mat("B_dominant")

cat("A_dominant orthogroups per set:\n")
print(colSums(A_mat_lfc1))
cat("\nB_dominant orthogroups per set:\n")
print(colSums(B_mat_lfc1))

# Plot
set_order <- c(
  "axi_PG_ovary", "axi_WB_ovary", "axp_WB_ovary", "axg_ovary",
  "axi_PG_legs",  "axi_WB_legs",  "axp_WB_legs",  "axg_legs"
)


plot_upset <- function(mat, title_text, sets_label = "Total orthogroups") {
  upset(
    mat,
    sets            = set_order,
    keep.order      = TRUE,
    order.by        = "freq",
    decreasing      = TRUE,
    mb.ratio        = c(0.6, 0.4),
    text.scale      = c(1.4, 1.2, 1, 1, 1.2, 1),
    point.size      = 3,
    line.size       = 1,
    mainbar.y.label = "Intersection Size",
    sets.x.label    = sets_label
  )
}

pdf("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF/commonOrtho_paj0.5_lfc1_min10counts//upset_HEB.pdf", 
    width = 14, height = 8)
plot_upset(A_mat_lfc1, sets_label = "A-dominant orthologs")
plot_upset(B_mat_lfc1, sets_label = "B-dominant orthologs")
dev.off()













