# Hsp83: A vs B normalised counts per lineage ------------------------------

library(tidyverse)
library(DESeq2)
library(clusterProfiler)

## 1. Paths
OUT_DIR_VCF   <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/2_commonOrtho_paj0.5_min10counts/"
OUT_GO_POOLED <- file.path(OUT_DIR_VCF, "GO_analysis", "clusterProfiler_pooled_lineages")
EGGNOG_DIR    <- "/nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/eggnog_whole_genomes"
SCO_FILE      <- "/nesi/nobackup/ga02470/rnaseq_map/orthofinder/results/Results_May02/Orthogroups/SCO_axg_axp_axi_allhaps.tsv"

TISSUE <- "ovary"   
pops <- c("axi_PG" = "AXI-PG", "axg" = "AXG", "axp_WB" = "AXP", "axi_WB" = "AXI-WB")

## 2. Gene names from eggNOG
build_gene_name_lookup <- function(emapper_file) {
  read_tsv(emapper_file, comment = "##", col_types = cols()) %>%
    dplyr::rename(query = `#query`) %>%
    transmute(gene      = gsub("\\.t\\d+$", "", query),
              gene_name = na_if(Preferred_name, "-")) %>%
    drop_na() %>%
    distinct(gene, .keep_all = TRUE)
}

all_names <- bind_rows(
  build_gene_name_lookup(file.path(EGGNOG_DIR, "axg_annevo_gemoma_combined.emapper.annotations")) %>% mutate(lineage = "axg"),
  build_gene_name_lookup(file.path(EGGNOG_DIR, "axp_annevo_gemoma_combined.emapper.annotations")) %>% mutate(lineage = "axp"),
  build_gene_name_lookup(file.path(EGGNOG_DIR, "axi_annevo_gemoma_combined.emapper.annotations")) %>% mutate(lineage = "axi")
)

## 3. SCO table filtered to the 6,528 OGs used in DESeq2 (common OGs, NRM removed)
sco <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/codeml/SCO_common.tsv",
                  delim = "\t", show_col_types = FALSE) %>%
  as.data.frame() %>%
  mutate(across(-Orthogroup, ~ str_remove(.x, "\\.t\\d+$")))

dim(sco)   # should be 6528 x 7


## 4. Hsp83 genes in the pooled A-biased ovary GO results (pole plasm / oocyte terms)
go_pooled_results <- readRDS(file.path(OUT_GO_POOLED, "GO_results_pooled.rds"))

hsp83_ids <- go_pooled_results$ovary_A@result %>%
  filter(p.adjust <= 0.05,
         str_detect(Description, regex("pole plasm|oocyte", ignore_case = TRUE))) %>%
  separate_rows(geneID, sep = "/") %>%
  separate(geneID, into = c("lineage", "gene"), sep = "\\|") %>%
  left_join(all_names, by = c("gene", "lineage")) %>%
  filter(str_detect(gene_name, regex("^hsp83$", ignore_case = TRUE))) %>%
  distinct(lineage, gene, gene_name)
hsp83_ids


## 5. Orthogroup (match each gene to its own lineage's A column)
HSP_OG <- sco %>%
  filter(axg_A1 %in% hsp83_ids$gene[hsp83_ids$lineage == "axg"] |
           axp_A1 %in% hsp83_ids$gene[hsp83_ids$lineage == "axp"] |
           axi_A  %in% hsp83_ids$gene[hsp83_ids$lineage == "axi"]) %>%
  pull(Orthogroup) %>%
  unique()
HSP_OG   # OG0004358


## 6. Normalised counts from the DESeq2 objects
hsp_expr <- map_dfr(names(pops), function(pop) {
  obj <- readRDS(file.path(OUT_DIR_VCF, paste0(pop, "_vcf_", TISSUE, "_full.rds")))
  if (!HSP_OG %in% rownames(obj$dds)) return(NULL)
  res <- obj$res_df %>% filter(Orthogroup == HSP_OG)
  tibble(sample = colnames(obj$dds),
         norm   = counts(obj$dds, normalized = TRUE)[HSP_OG, ]) %>%
    mutate(Population = pops[[pop]],
           subgenome  = ifelse(str_detect(sample, "_A1?$"), "A", "B"),
           individual = str_remove(sample, "_(A1|A|B1|B)$"),
           log2FC     = res$log2FoldChange,
           padj       = res$padj)
}) %>%
  mutate(Population = factor(Population, levels = pops))

## 7. Panel labels with log2FC and padj
panel_labels <- hsp_expr %>%
  distinct(Population, log2FC, padj) %>%
  mutate(lab = sprintf("log2FC = %.2f\npadj = %s", log2FC,
                       ifelse(padj < 0.001, formatC(padj, format = "e", digits = 1),
                              sprintf("%.3f", padj))))

## 8. Plot: one panel per lineage, each with its own y-axis
fig_hsp83 <- ggplot(hsp_expr, aes(subgenome, norm, group = individual)) +
  geom_line(colour = "grey70") +
  geom_point(aes(colour = subgenome), size = 2.5) +
  geom_text(data = panel_labels, aes(x = 1.5, y = Inf, label = lab),
            inherit.aes = FALSE, vjust = 1.3, size = 3.2) +
  facet_wrap(~ Population, nrow = 1, scales = "free_y") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.3))) +
  labs(x = NULL, y = "Normalised counts",
       title = paste0("Hsp83 (", HSP_OG, ") - ", TISSUE)) +
  theme_bw(base_size = 12) +
  theme(legend.position = "none")
fig_hsp83

ggsave(file.path(OUT_DIR_VCF, paste0("Hsp83_", TISSUE, "_A_vs_B_normcounts.pdf")),
       fig_hsp83, width = 9, height = 3.5)




## 9. Raw and normalised counts from the DESeq2 objects
hsp_expr <- map_dfr(names(pops), function(pop) {
  obj <- readRDS(file.path(OUT_DIR_VCF, paste0(pop, "_vcf_", TISSUE, "_full.rds")))
  if (!HSP_OG %in% rownames(obj$dds)) return(NULL)
  res <- obj$res_df %>% filter(Orthogroup == HSP_OG)
  tibble(sample = colnames(obj$dds),
         raw    = counts(obj$dds)[HSP_OG, ],
         norm   = round(counts(obj$dds, normalized = TRUE)[HSP_OG, ]),
         size_factor = round(sizeFactors(obj$dds), 3)) %>%
    mutate(Population = pops[[pop]],
           subgenome  = ifelse(str_detect(sample, "_A1?$"), "A", "B"),
           individual = str_remove(sample, "_(A1|A|B1|B)$"),
           log2FC     = res$log2FoldChange,
           padj       = res$padj)
}) %>%
  mutate(Population = factor(Population, levels = pops))

## All samples: raw, normalised and size factor
hsp_expr %>%
  dplyr::select(Population, individual, subgenome, raw, size_factor, norm) %>%
  arrange(Population, individual, subgenome) %>%
  print(n = Inf)

## One row per individual: A and B side by side
hsp_by_ind <- hsp_expr %>%
  dplyr::select(Population, individual, subgenome, raw, norm) %>%
  pivot_wider(names_from = subgenome, values_from = c(raw, norm)) %>%
  mutate(raw_A_B  = round(raw_A / raw_B, 2),
         norm_A_B = round(norm_A / norm_B, 2)) %>%
  arrange(Population, individual)
hsp_by_ind %>% print(n = Inf)

write_csv(hsp_by_ind, file.path(OUT_DIR_VCF, paste0("Hsp83_", TISSUE, "_counts_by_individual.csv")))






