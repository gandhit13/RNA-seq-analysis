# Plotting sequence divergence between haps across all 5 populations
# To see how many variants per kb were identified for EAGLE-VCF classification
# Showed the AB hybrids had the same distribution of variants between A and B
# But AXX had fewer variants between the haps
# DISCONTINUED AXX analysis
# Dont need to show the plots below bc I'll report on the variants instead


library(tidyverse)
setwd("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/axx_deseq2_eagleVCF/QC")

# Read tsv with gene ID and how many SNPs found between homoeologs
read_variant_counts <- function(f) read_tsv(f, col_names = c("gene_id", "n_variants"), col_types = "ci")


# Read MAF-derived length file
read_transcript_lengths <- function(f) {
  # two column tsv with gene ID and length
  read_tsv(f, col_names = c("gene_id", "length"), col_types = "ci") %>%
    # single gene can be represented across multiple MAF alignments - this sums those blocks into one total aligned length per gene
    group_by(gene_id) %>% summarise(length = sum(length), .groups = "drop")
}


build_divergence <- function(variants, lengths, system_label) {
  # join n variants per gene to gene lengths
  # genes with no variants become NAs
  lengths %>%
    left_join(variants, by = "gene_id") %>%
    # replace missing values with 0
    mutate(n_variants = replace_na(n_variants, 0),
           # calculate SNP density as number of variants per kb
           variants_per_kb = n_variants / (length / 1000),
           # add a column indicating which population this row belongs to
           system = system_label)
}

 
# -- Load sco + all DESeq2 result objects ------------------------------------

sco <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/orthofinder/results/Results_May02/Orthogroups/SCO_comparison2_allhaps.tsv",
                  delim = "\t") %>%
  as.data.frame() %>%
  mutate(across(-Orthogroup, ~str_remove(.x, "\\.t\\d+$")))

DESEQ2_DIR <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/5pop_deseq2_eagleVCF"

axg_vcf_legs    <- readRDS(file.path(DESEQ2_DIR, "axg_vcf_legs_5pop_full.rds"))
axp_WB_vcf_legs <- readRDS(file.path(DESEQ2_DIR, "axp_WB_vcf_legs_5pop_full.rds"))
axi_WB_vcf_legs <- readRDS(file.path(DESEQ2_DIR, "axi_WB_vcf_legs_5pop_full.rds"))
axi_PG_vcf_legs <- readRDS(file.path(DESEQ2_DIR, "axi_PG_vcf_legs_5pop_full.rds"))
axx_WB_vcf_legs <- readRDS(file.path(DESEQ2_DIR, "axx_WB_vcf_legs_5pop_full.rds"))


# -- Define all 5 systems in one table ---------------------------------------
# AXI_WB and AXI_PG share the same variant/length files (same genome
# comparison, different sample sets) but different DESeq2 result objects

EAGLE_DIR <- "/nesi/nobackup/ga02470/rnaseq_map/eagle_vcf"

# Creates a tables describing each comparison
# Each row contains: label, variant file, transcript length file, SCO col, DESeq2 object
systems <- tribble(
  ~label,                    ~variant_file,                                                  ~length_file,                                                    ~sco_col,  ~deseq_obj,
  "AXG (A1 vs B)",           file.path(EAGLE_DIR, "axg/axg_A1_variants_per_transcript.tsv"), file.path(EAGLE_DIR, "axg/axg_A1_transcript_lengths.tsv"),      "axg_A1",  list(axg_vcf_legs),
  "AXP_WB (A1 vs B)",        file.path(EAGLE_DIR, "axp/axp_A1_variants_per_transcript.tsv"), file.path(EAGLE_DIR, "axp/axp_A1_transcript_lengths.tsv"),      "axp_A1",  list(axp_WB_vcf_legs),
  "AXI_WB (A vs B1)",        file.path(EAGLE_DIR, "axi_WB/axi_A_variants_per_transcript.tsv"),  file.path(EAGLE_DIR, "axi_WB/axi_A_transcript_lengths.tsv"),       "axi_A",   list(axi_WB_vcf_legs),
  "AXI_PG (A vs B1)",        file.path(EAGLE_DIR, "axi_WB/axi_A_variants_per_transcript.tsv"),  file.path(EAGLE_DIR, "axi_WB/axi_A_transcript_lengths.tsv"),       "axi_A",   list(axi_PG_vcf_legs),
  "AXX_WB (A1 vs A3)",       file.path(EAGLE_DIR, "axx/a1_vs_a3/axx_A1_variants_per_transcript.tsv"), file.path(EAGLE_DIR, "axx/a1_vs_a3/axx_A1_transcript_lengths.tsv"), "axx_A1", list(axx_WB_vcf_legs)
)

# tribble can't hold list-columns directly via that syntax cleanly across R
# Creates a list-column containing the DESeq2 objects, so each row now contains the correct DESeq2 object
systems$deseq_obj <- list(axg_vcf_legs, axp_WB_vcf_legs, axi_WB_vcf_legs, axi_PG_vcf_legs, axx_WB_vcf_legs)


# -- Build divergence + link to Orthogroup/log2FC for each system -----------

# Runs the following on each DESeq2 object
div_lfc_list <- pmap(systems, function(label, variant_file, length_file, sco_col, deseq_obj) {
  cat("\n==", label, "==\n")
  
  # read variant counts
  variants <- read_variant_counts(variant_file)
  # read transcript/gene lengths
  lengths  <- read_transcript_lengths(length_file)
  # calculate variants per kb
  div      <- build_divergence(variants, lengths, label)
  # removes transcript suffixes again
  div_clean <- div %>% mutate(gene_id_clean = str_remove(gene_id, "\\.t\\d+$"))
  
  # Join to the common orthogroups from sco table
  annot <- div_clean %>%
    left_join(sco %>% dplyr::select(Orthogroup, !!sco_col), by = c("gene_id_clean" = sco_col)) %>%
    # Add LFC and padj from DESeq2 results
    left_join(deseq_obj$res_df %>% dplyr::select(Orthogroup, log2FoldChange, padj), by = "Orthogroup")
  
  cat("Matched to Orthogroup:", sum(!is.na(annot$Orthogroup)), "/", nrow(annot), "\n")
  annot %>% mutate(system = label)
})

# stack all 5 tables together and remove any NAs
div_lfc_combined <- bind_rows(div_lfc_list) %>% filter(!is.na(log2FoldChange))

cat("\nFinal combined table:\n")
print(table(div_lfc_combined$system))


# -- Plot 1: divergence distributions, all systems ---------------------------

p_div <- ggplot(div_lfc_combined, aes(x = variants_per_kb, fill = system)) +
  geom_density(alpha = 0.4) +
  #scale_x_log10() +
  labs(title = "Local sequence divergence across all 5 populations",
       x = "Variants per kb", y = "Density") +
  theme_bw()
p_div

ggsave("homeolog_divergence_comparison_all5pop.pdf", p_div, width = 9, height = 5)
#ggsave("homeolog_divergence_comparison_all5pop_log10.pdf", p_div, width = 9, height = 5)


# -- Plot 2: divergence vs |log2FC|, all systems -----------------------------

p_diag <- ggplot(div_lfc_combined, aes(x = variants_per_kb, y = abs(log2FoldChange))) +
  geom_point(alpha = 0.1, size = 0.5) +
  geom_smooth(method = "loess", color = "red") +
  #scale_x_log10() +
  facet_wrap(~ system, scales = "free_x", nrow = 2) +
  labs(title = "Local divergence vs HEB magnitude, all 5 populations using common OG set",
       x = "Variants per kb", y = "abs(log2FoldChange)") +
  theme_bw()
p_diag

ggsave("divergence_vs_logFC_diagnostic_all5pop.pdf", p_diag, width = 14, height = 8)


# -- Plot 3: % significant genes by divergence quqntile, all systems --------

div_lfc_binned <- div_lfc_combined %>%
  group_by(system) %>%
  mutate(div_bin = cut(variants_per_kb, breaks = quantile(variants_per_kb, probs = seq(0, 1, 0.2), na.rm = TRUE),
                       include.lowest = TRUE, labels = paste0("Q", 1:5))) %>%
  group_by(system, div_bin) %>%
  summarise(pct_sig = mean(padj <= 0.05, na.rm = TRUE) * 100, n = n(), .groups = "drop")

p_sig_bin <- ggplot(div_lfc_binned, aes(x = div_bin, y = pct_sig, fill = system)) +
  geom_col(position = "dodge") +
  labs(title = "% significant genes by local divergence quqntile, all 5 populations",
       x = "Divergence quintile (Q1 = lowest divergence)", y = "% genes with padj <= 0.05") +
  theme_bw()
p_sig_bin

ggsave("pct_sig_by_divergence_bin_all5pop.pdf", p_sig_bin, width = 10, height = 5)






