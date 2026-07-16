library(tidyverse)
library(glue)
library(patchwork)

setwd("/nesi/nobackup/ga02470/rnaseq_map/codeml")

# 1. Load inputs -------------------------------------------------------------

# define lineages and input directories for this analysis
lineages <- c("AXG", "AXP", "AXI")
codeml_dir <- "/nesi/nobackup/ga02470/rnaseq_map/codeml/parsed_results"
deseq2_dir <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/commonOrtho_paj0.5_min10counts"
common_og_path <- file.path("/nesi/nobackup/ga02470/rnaseq_map/codeml", "common_ogs_vcf_filtOG.txt")

# output directory for this analysis
out_dir <- file.path(codeml_dir, "dNdS_HEB_analysis")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Load common ortholog list
common_ogs <- readLines(common_og_path)
head(common_ogs)
length(common_ogs) #6,528

# Load codeml results
codeml_raw <- read_tsv(file.path(codeml_dir, "all_lineages_AvB_dNdS_combined.tsv"))
str(codeml_raw)


# 2. Filter codeml output ---------------------------------------------------------

# QC thresholds for pairwise dN/dS 
DS_MIN     <- 0   # drop dS == 0 (uninformative / no synonymous changes)
DS_MAX     <- 3   # drop saturated dS estimates (unreliable maximum likelihood fit)
MIN_SITES  <- 90  # drop alignments < 30 codons 
DNDS_MAX   <- 10  # drop nonsensical / non-converged omega estimates

# Inspect how many pass/fail QC
codeml_qc <- codeml_raw %>%
  mutate(
    passes_qc = dS > DS_MIN & dS < DS_MAX &
      (S + N) > MIN_SITES &
      dN_dS < DNDS_MAX
  )

# How many passed or failed QC
n_total  <- nrow(codeml_qc)
n_passed <- sum(codeml_qc$passes_qc)
message(glue("codeml QC: {n_passed}/{n_total} OG-lineage rows passed filtering ({round(100*n_passed/n_total,1)}%)"))

# Inspect the OGs that failed QC
#codeml_qc %>% filter(passes_qc == FALSE) %>% View

# Filter to those OGs that passed QC
codeml_filtered <- codeml_qc %>% filter(passes_qc)


# 3. Combine DESeq2 HEB results for all populations -------------------------------------------

# DESeq2 results prefix
populations <- tribble(
  ~Lineage, ~deseq2_prefix,
  "AXG",    "axg",
  "AXP",    "axp_WB",
  "AXI",    "axi_WB",
  "AXI",    "axi_PG"
)

tissues <- c("legs", "ovary")

# Load DES
load_deseq2_results <- function(lineage, prefix, tissue) {
  # Path of deseq2 results df
  path <- file.path(deseq2_dir, glue("{prefix}_vcf_{tissue}_res_df.csv"))
  
  if (!file.exists(path)) {
    message(glue("  WARNING: {path} not found, skipping"))
    return(NULL)
  }
  
  # Extract OG, LFC, padj, dominance from results
  read_csv(path, show_col_types = FALSE) %>%
    rename(OG = 1) %>%
    select(OG, log2FoldChange, padj, dominance, baseMean) %>%
    mutate(Lineage = lineage, Population = prefix, Tissue = tissue)
}

# Return the DESeq2 results
heb_raw <- populations %>%
  expand_grid(tissue = tissues) %>%
  pmap_dfr(function(Lineage, deseq2_prefix, tissue)
    load_deseq2_results(Lineage, deseq2_prefix, tissue))

head(heb_raw)
dim(heb_raw)

# quick sanity check before merging
heb_raw %>% count(Lineage, Tissue)


# 4. Merge codeml and HEB results -------------------------------------------

# Create merged df
merged <- codeml_filtered %>%
  inner_join(heb_raw, by = c("OG", "Lineage")) %>%
  mutate(
    # magnitude of log2FC
    abs_lfc = abs(log2FoldChange),
    # keep OG with padj < 0.05 and remove NAs
    sig = !is.na(padj) & padj <= 0.05,
    # category into unbias, weak and strong bias
    heb_category = if_else(sig, "Biased", "Unbiased") %>%
      factor(levels = c("Unbiased", "Biased"))
  )

message(glue("Merged dataset: {nrow(merged)} OG-lineage-tissue rows with both dN/dS and HEB data"))
head(merged)
heb_raw %>% count(Lineage, Population, Tissue)

#write_tsv(merged, file.path(out_dir, "merged_dNdS_HEB.tsv"))


# 5. Correlation tests, per population x tissue only -------------------------

# Spearmann correlation between absolute log2FC and dN/dS for each population x tissue

# +1 = perfect positive correlation
# -1 = perfect negative correlation
# 0 = no monotonic (proportional) relationship 
# pval tests the null hypothesis that correlation = 0
# n = no of genes in that group
cor_by_group <- merged %>%
  group_by(Lineage, Population, Tissue) %>%
  summarise(
    rho = suppressWarnings(cor.test(abs_lfc, dN_dS, method = "spearman"))$estimate,
    p   = suppressWarnings(cor.test(abs_lfc, dN_dS, method = "spearman"))$p.value,
    n   = n(),
    .groups = "drop"
  ) %>%
  mutate(p_adj = p.adjust(p, method = "BH")) 

print(cor_by_group)
write_tsv(cor_by_group, file.path(out_dir, "correlation_by_population_tissue.tsv"))

# Spearmann correlation between absolute log2(mean expression) and dN/dS for each population x tissue 

expr_corr_stats <- merged %>%
  filter(!is.na(dN_dS), !is.na(baseMean)) %>%
  # add +1 to prevent log0 error
  mutate(log2_expr = log2(baseMean + 1)) %>%
  group_by(Lineage, Population, Tissue) %>%
  summarise(
    rho = suppressWarnings(cor.test(dN_dS, log2_expr, method = "spearman"))$estimate,
    p   = suppressWarnings(cor.test(dN_dS, log2_expr, method = "spearman"))$p.value,
    n   = n(),
    .groups = "drop"
  ) %>%
  mutate(p_adj = p.adjust(p, method = "BH"))

print(expr_corr_stats)
write_tsv(expr_corr_stats, file.path(out_dir, "stats_expr_vs_dNdS.tsv"))


# Wilcoxon rank-sum test (Mann-Whitney U test)
# tests whether dN/dS differs between expression-bias categories for each population x tissue

wilcox_by_group <- merged %>%
  group_by(Lineage, Population, Tissue) %>%
  # cleaning the categories col
  mutate(heb_cat_clean = droplevels(heb_category)) %>%
  summarise(
    n_categories = length(table(heb_cat_clean)[table(heb_cat_clean) > 0]),
    wilcox_p = if (n_categories >= 2) {
      tryCatch(
        # compares distribution of dN/dS for each HEB category
        wilcox.test(dN_dS ~ heb_cat_clean)$p.value,
        error = function(e) NA_real_
      )
    } else {
      NA_real_
    },
    n_unbiased = sum(heb_cat_clean == "Unbiased"),
    n_biased   = sum(heb_cat_clean == "Biased"),
    .groups = "drop"
  ) %>%
  mutate(wilcox_p_adj = p.adjust(wilcox_p, method = "BH"))

print(wilcox_by_group)
write_tsv(wilcox_by_group, file.path(out_dir, "wilcoxon_by_population_tissue.tsv"))



# 6. Plot: expression vs dN/dS -----------------------------------------------------------------

# Report actual pval in plot
rmat_pval_full <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 0.0001) {
    formatC(p, format = "e", digits = 2)   # e.g. "3.21e-08"
  } else {
    formatC(p, format = "f", digits = 4)   # e.g. "0.0021"
  }
}

# Creates table with population x tissue combinations sorted alphabetically
group_keys <- merged %>% distinct(Population, Tissue) %>% arrange(Population, Tissue)


# PLOT: expression vs dN/dS (uses expr_corr_stats)

plot_expression_vs_dnds <- function(df, stats_row, panel_title = NULL) {
  df <- df %>%
    filter(!is.na(dN_dS), !is.na(baseMean)) %>%
    mutate(log2_expr = log2(baseMean + 1))
  
  max_x <- max(df$dN_dS, na.rm = TRUE)
  x_breaks <- pretty(c(0, max_x), n = 6)
  x_breaks <- x_breaks[x_breaks >= 0 & x_breaks <= max_x * 1.02]
  
  label_text <- glue("\u03C1 = {round(stats_row$rho, 3)}\nP(BH) = {format_pval_full(stats_row$p_adj)}")
  
  ggplot(df, aes(x = dN_dS, y = log2_expr)) +
    geom_point(aes(color = heb_category), size = 1, alpha = 0.5) +
    geom_smooth(method = "lm", color = "#B0413E", se = TRUE, linewidth = 0.7) +
    scale_color_manual(values = c("Unbiased" = "grey80", "Biased" = "#4472C4"), name = "Gene category") +
    scale_x_continuous(breaks = x_breaks, limits = c(0, max_x * 1.02), expand = expansion(mult = c(0.02, 0.03))) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +
    labs(x = "average dN/dS", y = "log2(mean expression)", title = panel_title) +
    annotate("text", x = Inf, y = Inf, label = label_text, hjust = 1.05, vjust = 1.1,
             size = 3.4, fontface = "italic", lineheight = 0.9) +
    theme_bw(base_size = 13) +
    theme(panel.grid = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
          plot.title = element_text(hjust = 0.5, size = 13),
          plot.margin = margin(t = 10, r = 15, b = 10, l = 10),
          axis.text = element_text(color = "black"), legend.position = "bottom")
}

expr_dnds_plots <- pmap(group_keys, function(Population, Tissue) {
  df_sub <- merged %>% filter(Population == !!Population, Tissue == !!Tissue)
  stats_row <- expr_corr_stats %>% filter(Population == !!Population, Tissue == !!Tissue)
  plot_expression_vs_dnds(df_sub, stats_row, panel_title = glue("{Population} ({Tissue})"))
})
names(expr_dnds_plots) <- glue("{group_keys$Population}_{group_keys$Tissue}")

walk2(expr_dnds_plots, names(expr_dnds_plots), function(p, name)
  ggsave(file.path(out_dir, glue("expr_vs_dNdS_{name}.png")), p, width = 6, height = 5, dpi = 300))

combined_fig <- wrap_plots(expr_dnds_plots, ncol = 2) + plot_layout(guides = "collect") & theme(legend.position = "right")
combined_fig

ggsave(file.path(out_dir, "expr_vs_dNdS_all_panels.png"), combined_fig, width = 12, height = 14, dpi = 300)



# 7. Plot: dN/dS vs log2FC ------------------------------------------------

# PLOT: dN/dS vs log2FC (uses cor_by_group)

plot_dnds_vs_lfc <- function(df, stats_row, panel_title = NULL) {
  df <- df %>% filter(!is.na(dN_dS), !is.na(abs_lfc))
  
  label_text <- glue("\u03C1 = {round(stats_row$rho, 3)}\nP(BH) = {format_pval_full(stats_row$p_adj)}")
  
  ggplot(df, aes(x = abs_lfc, y = dN_dS)) +
    geom_point(aes(color = heb_category), size = 1, alpha = 0.5) +
    geom_smooth(method = "lm", color = "#B0413E", se = TRUE, linewidth = 0.7) +
    # no geom_vline at 0 anymore - abs_lfc is bounded at 0 by definition,
    # there's no "unbiased midpoint" to mark since 0 is just the axis start
    scale_color_manual(values = c("Unbiased" = "grey80", "Biased" = "#4472C4"), name = "Gene category") +
    scale_y_continuous(expand = expansion(mult = c(0.03, 0.12))) +
    scale_x_continuous(expand = expansion(mult = c(0.02, 0.05))) +
    labs(x = "|log2 fold change| (A vs B)", y = "dN/dS", title = panel_title) +
    annotate("text", x = Inf, y = Inf, label = label_text, hjust = 1.05, vjust = 1.1,
             size = 3.4, fontface = "italic", lineheight = 0.9) +
    theme_bw(base_size = 13) +
    theme(panel.grid = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
          plot.title = element_text(hjust = 0.5, size = 13),
          plot.margin = margin(t = 10, r = 15, b = 10, l = 10),
          axis.text = element_text(color = "black"), legend.position = "bottom")
}

dnds_lfc_plots <- pmap(group_keys, function(Population, Tissue) {
  df_sub <- merged %>% filter(Population == !!Population, Tissue == !!Tissue)
  stats_row <- cor_by_group %>% filter(Population == !!Population, Tissue == !!Tissue)
  plot_dnds_vs_lfc(df_sub, stats_row, panel_title = glue("{Population} ({Tissue})"))
})
names(dnds_lfc_plots) <- glue("{group_keys$Population}_{group_keys$Tissue}")

walk2(dnds_lfc_plots, names(dnds_lfc_plots), function(p, name)
  ggsave(file.path(out_dir, glue("dNdS_vs_LFC_{name}.png")), p, width = 6, height = 5, dpi = 300))

combined_lfc_fig <- wrap_plots(dnds_lfc_plots, ncol = 2) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
combined_lfc_fig

ggsave(file.path(out_dir, "dNdS_vs_LFC_all_panels.png"), combined_lfc_fig, width = 12, height = 14, dpi = 300)




# 8. Plot: dN/dS vs HEB category as bar plot ---------------------------

# PLOT: uses wilcox_by_group

plot_dNdS_dots_median <- function(df, stats_row, y_label = "dN/dS", title = NULL,
                                  colors = c("Unbiased" = "grey80", "Biased" = "#4472C4")) {
  df <- df %>% filter(!is.na(dN_dS)) %>% mutate(heb_category = droplevels(heb_category))
  medians <- df %>% group_by(heb_category) %>% summarise(median_val = median(dN_dS), .groups = "drop")
  y_max <- max(df$dN_dS, na.rm = TRUE)
  
  p_label <- glue("P(BH) = {format_pval_full(stats_row$wilcox_p_adj)}")
  
  ggplot(df, aes(x = heb_category, y = dN_dS)) +
    geom_jitter(aes(color = heb_category), width = 0.15, alpha = 0.5, size = 1) +
    stat_summary(fun = median, geom = "crossbar", width = 0.4, fatten = 0, color = "black", linewidth = 0.7) +
    geom_text(data = medians, aes(x = heb_category, y = y_max * 1.1, label = paste0("Median: ", round(median_val, 2))),
              inherit.aes = FALSE, fontface = "bold", size = 3.6) +
    annotate("text", x = 1.5, y = y_max * 1.25, label = p_label, size = 3.4, fontface = "italic") +
    scale_color_manual(values = colors) +
    scale_y_continuous(expand = expansion(mult = c(0.03, 0.3))) +
    labs(x = NULL, y = y_label, title = title) +
    theme_bw(base_size = 13) +
    theme(legend.position = "none", panel.grid = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
          plot.title = element_text(hjust = 0.5, size = 13),
          axis.text = element_text(color = "black"))
}

dots_median_plots <- pmap(group_keys, function(Population, Tissue) {
  df_sub <- merged %>% filter(Population == !!Population, Tissue == !!Tissue)
  stats_row <- wilcox_by_group %>% filter(Population == !!Population, Tissue == !!Tissue)
  plot_dNdS_dots_median(df_sub, stats_row, title = glue("{Population} ({Tissue})"))
})
names(dots_median_plots) <- glue("{group_keys$Population}_{group_keys$Tissue}")

# combined figure for legs only (4 populations)
legs_plots <- dots_median_plots[str_detect(names(dots_median_plots), "_legs$")]
combined_dots_fig_legs <- wrap_plots(legs_plots, ncol = 2)
combined_dots_fig_legs

ggsave(file.path(out_dir, "dNdS_dots_median_legs.png"), combined_dots_fig_legs, width = 10, height = 8, dpi = 300)

# combined figure for ovary only (4 populations)
ovary_plots <- dots_median_plots[str_detect(names(dots_median_plots), "_ovary$")]
combined_dots_fig_ovary <- wrap_plots(ovary_plots, ncol = 2)
combined_dots_fig_ovary

ggsave(file.path(out_dir, "dNdS_dots_median_ovary.png"), combined_dots_fig_ovary, width = 10, height = 8, dpi = 300)
























