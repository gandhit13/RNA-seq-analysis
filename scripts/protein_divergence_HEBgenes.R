library(tidyverse)
library(glue)
library(patchwork)
library(ggstatsplot)

setwd("/nesi/nobackup/ga02470/rnaseq_map/codeml")

# 1. Load inputs -------------------------------------------------------------

# define lineages and input directories for this analysis
lineages <- c("AXG", "AXP", "AXI")
codeml_dir <- "/nesi/nobackup/ga02470/rnaseq_map/codeml/parsed_results"
deseq2_dir <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/2_commonOrtho_paj0.5_min10counts"
common_og_path <- file.path("/nesi/nobackup/ga02470/rnaseq_map/codeml", "common_ogs_vcf_filtOG.txt")

# output directory for this analysis
out_dir <- file.path(codeml_dir, "2_dNdS_HEB_analysis")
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
codeml_qc %>% filter(passes_qc == FALSE) %>% View

# Filter to those OGs that passed QC
codeml_filtered <- codeml_qc %>% filter(passes_qc)
#write_tsv(codeml_filtered, file.path(out_dir, "codeml_filtered_dNdS.tsv"))

# How many OGs have dS<0.1 in each lineage
codeml_qc %>% filter(passes_qc == FALSE) %>% filter(dS < 0.1) %>% group_by(Lineage) %>% summarise(count = n())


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
dim(heb_raw) # 23416 x 8

# quick sanity check before merging
heb_raw %>% dplyr::count(Lineage, Tissue)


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
colnames(merged)
heb_raw %>% dplyr::count(Lineage, Population, Tissue)

#write_tsv(merged, file.path(out_dir, "merged_dNdS_HEB.tsv"))



# 5. dN/dS analysis ----------------------------------------------------------------

## a. Correlation tests, per population x tissue only -------------------------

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
#write_tsv(cor_by_group, file.path(out_dir, "correlation_by_population_tissue.tsv"))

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
#write_tsv(expr_corr_stats, file.path(out_dir, "correlation_log2meanexpr_vs_dNdS.tsv"))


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



## b. Plot: expression vs dN/dS -----------------------------------------------------------------

# Report actual pval in plot
format_pval_full <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 0.0001) {
    formatC(p, format = "e", digits = 2)
  } else {
    formatC(p, format = "f", digits = 4)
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



## c. Plot: dN/dS vs log2FC ------------------------------------------------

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




## d. Plot: dN/dS vs HEB category as bar plot ---------------------------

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


# 6. dN analysis -------------------------------------------------------------------

format_pval_full <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 0.0001) {
    formatC(p, format = "e", digits = 2)
  } else {
    formatC(p, format = "f", digits = 4)
  }
}

group_keys <- merged %>% distinct(Population, Tissue) %>% arrange(Population, Tissue)

dN_out_dir <- file.path(out_dir, "dN_results")
dir.create(dN_out_dir, showWarnings = FALSE, recursive = TRUE)

## a. Correlation: dN vs |log2FC| for all genes ----------
cor_by_group_dN <- merged %>%
  filter(!is.na(dN), !is.na(abs_lfc)) %>%
  group_by(Lineage, Population, Tissue) %>%
  summarise(
    rho = suppressWarnings(cor.test(abs_lfc, dN, method = "spearman"))$estimate,
    p   = suppressWarnings(cor.test(abs_lfc, dN, method = "spearman"))$p.value,
    n   = n(),
    .groups = "drop"
  ) %>%
  mutate(p_adj = p.adjust(p, method = "BH"))

print(cor_by_group_dN)
write_tsv(cor_by_group_dN, file.path(dN_out_dir, "correlation_dN_vs_LFC_allgenes.tsv"))
ggsave(file.path(dN_out_dir, "a_dN_vs_LFC_allgenes_all_panels.png"), combined_lfc_fig_dN_all, width = 12, height = 14, dpi = 300)

plot_dn_vs_lfc_allgenes <- function(df, stats_row, panel_title = NULL) {
  df <- df %>% filter(!is.na(dN), !is.na(abs_lfc))
  
  label_text <- glue("\u03C1 = {round(stats_row$rho, 3)}\nP(BH) = {format_pval_full(stats_row$p_adj)}\nn = {stats_row$n}")
  
  ggplot(df, aes(x = abs_lfc, y = dN)) +
    geom_point(aes(color = heb_category), size = 1, alpha = 0.5) +
    geom_smooth(method = "lm", color = "#B0413E", se = TRUE, linewidth = 0.7) +
    scale_color_manual(values = c("Unbiased" = "grey80", "Biased" = "#4472C4"), name = "Gene category") +
    scale_y_continuous(expand = expansion(mult = c(0.03, 0.12))) +
    scale_x_continuous(expand = expansion(mult = c(0.02, 0.05))) +
    labs(x = "|log2 fold change| (A vs B)", y = "dN", title = panel_title) +
    annotate("text", x = Inf, y = Inf, label = label_text, hjust = 1.05, vjust = 1.1,
             size = 3.4, fontface = "italic", lineheight = 0.9) +
    theme_bw(base_size = 13) +
    theme(panel.grid = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
          plot.title = element_text(hjust = 0.5, size = 13),
          plot.margin = margin(t = 10, r = 15, b = 10, l = 10),
          axis.text = element_text(color = "black"), legend.position = "bottom")
}

dn_lfc_plots_allgenes <- pmap(group_keys, function(Population, Tissue) {
  df_sub <- merged %>% filter(Population == !!Population, Tissue == !!Tissue)
  stats_row <- cor_by_group_dN %>% filter(Population == !!Population, Tissue == !!Tissue)
  plot_dn_vs_lfc_allgenes(df_sub, stats_row, panel_title = glue("{Population} ({Tissue})"))
})
names(dn_lfc_plots_allgenes) <- glue("{group_keys$Population}_{group_keys$Tissue}")

combined_lfc_fig_dN_all <- wrap_plots(dn_lfc_plots_allgenes, ncol = 2) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
combined_lfc_fig_dN_all
ggsave(file.path(dN_out_dir, "dN_vs_LFC_allgenes_all_panels.png"), combined_lfc_fig_dN_all, width = 12, height = 14, dpi = 300)


## b. Correlation: dN vs |log2FC|, HEB (Biased) genes only -------------------

cor_by_group_dN_hebonly <- merged %>%
  filter(!is.na(dN), !is.na(abs_lfc), heb_category == "Biased") %>%
  group_by(Lineage, Population, Tissue) %>%
  summarise(
    rho = suppressWarnings(cor.test(abs_lfc, dN, method = "spearman"))$estimate,
    p   = suppressWarnings(cor.test(abs_lfc, dN, method = "spearman"))$p.value,
    n   = n(),
    .groups = "drop"
  ) %>%
  mutate(p_adj = p.adjust(p, method = "BH"))

print(cor_by_group_dN_hebonly)
write_tsv(cor_by_group_dN_hebonly, file.path(dN_out_dir, "correlation_dN_vs_LFC_HEBonly.tsv"))

plot_dn_vs_lfc_hebonly <- function(df, stats_row, panel_title = NULL) {
  df <- df %>% filter(!is.na(dN), !is.na(abs_lfc), heb_category == "Biased")
  
  label_text <- glue("\u03C1 = {round(stats_row$rho, 3)}\nP(BH) = {format_pval_full(stats_row$p_adj)}\nn = {stats_row$n}")
  
  ggplot(df, aes(x = abs_lfc, y = dN)) +
    geom_point(color = "#4472C4", size = 1, alpha = 0.5) +
    geom_smooth(method = "lm", color = "#B0413E", se = TRUE, linewidth = 0.7) +
    scale_y_continuous(expand = expansion(mult = c(0.03, 0.12))) +
    scale_x_continuous(expand = expansion(mult = c(0.02, 0.05))) +
    labs(x = "|log2 fold change| (A vs B)", y = "dN", title = panel_title) +
    annotate("text", x = Inf, y = Inf, label = label_text, hjust = 1.05, vjust = 1.1,
             size = 3.4, fontface = "italic", lineheight = 0.9) +
    theme_bw(base_size = 13) +
    theme(panel.grid = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
          plot.title = element_text(hjust = 0.5, size = 13),
          plot.margin = margin(t = 10, r = 15, b = 10, l = 10),
          axis.text = element_text(color = "black"))
}

dn_lfc_plots_hebonly <- pmap(group_keys, function(Population, Tissue) {
  df_sub <- merged %>% filter(Population == !!Population, Tissue == !!Tissue)
  stats_row <- cor_by_group_dN_hebonly %>% filter(Population == !!Population, Tissue == !!Tissue)
  plot_dn_vs_lfc_hebonly(df_sub, stats_row, panel_title = glue("{Population} ({Tissue})"))
})
names(dn_lfc_plots_hebonly) <- glue("{group_keys$Population}_{group_keys$Tissue}")

combined_lfc_fig_dN_hebonly <- wrap_plots(dn_lfc_plots_hebonly, ncol = 2)
combined_lfc_fig_dN_hebonly
ggsave(file.path(dN_out_dir, "b_dN_vs_LFC_HEBonly_all_panels.png"), combined_lfc_fig_dN_hebonly, width = 12, height = 14, dpi = 300)


## c. Bar plot: mean dN, Biased vs Unbiased, one panel per tissue ------------
## Wilcoxon rank-sum test used for significance (dN is right-skewed, not normal,
## so comparing means directly with a t-test would be inappropriate; Wilcoxon
## compares rank distributions instead and is reported here as P(BH))

wilcox_by_group_dN <- merged %>%
  filter(!is.na(dN)) %>%
  group_by(Lineage, Population, Tissue) %>%
  mutate(heb_cat_clean = droplevels(heb_category)) %>%
  summarise(
    n_categories = length(table(heb_cat_clean)[table(heb_cat_clean) > 0]),
    wilcox_p = if (n_categories >= 2) {
      tryCatch(wilcox.test(dN ~ heb_cat_clean)$p.value, error = function(e) NA_real_)
    } else {
      NA_real_
    },
    n_unbiased = sum(heb_cat_clean == "Unbiased"),
    n_biased   = sum(heb_cat_clean == "Biased"),
    .groups = "drop"
  ) %>%
  mutate(wilcox_p_adj = p.adjust(wilcox_p, method = "BH"))

print(wilcox_by_group_dN)
write_tsv(wilcox_by_group_dN, file.path(dN_out_dir, "wilcoxon_dN_by_population_tissue.tsv"))

summary_dN <- merged %>%
  filter(!is.na(dN)) %>%
  mutate(heb_category = droplevels(heb_category)) %>%
  group_by(Population, Tissue, heb_category) %>%
  summarise(
    mean_val = mean(dN),
    median_val = median(dN),
    se_val = sd(dN) / sqrt(n()),
    n = n(),
    .groups = "drop"
  )

wilcox_labels_dN <- wilcox_by_group_dN %>%
  mutate(p_label = glue("P = {map_chr(wilcox_p_adj, format_pval_full)}"))

plot_mean_bar_dN_by_tissue <- function(tissue_name) {
  df_sub <- summary_dN %>% filter(Tissue == tissue_name)
  p_labs <- wilcox_labels_dN %>% filter(Tissue == tissue_name)
  
  y_max <- max(df_sub$mean_val + df_sub$se_val, na.rm = TRUE)
  y_upper <- y_max * 1.35
  
  ggplot(df_sub, aes(x = Population, y = mean_val, fill = heb_category)) +
    geom_col(position = position_dodge(width = 0.7), width = 0.6, color = "black", linewidth = 0.4) +
    geom_errorbar(aes(ymin = mean_val - se_val, ymax = mean_val + se_val),
                  position = position_dodge(width = 0.7), width = 0.15, linewidth = 0.5) +
    geom_point(aes(y = median_val, group = heb_category), position = position_dodge(width = 0.7),
               shape = 23, size = 2, fill = "white", color = "black", stroke = 0.5) +
    geom_text(aes(y = mean_val + se_val, label = paste0("n=", n)),
              position = position_dodge(width = 0.7), vjust = -0.6, size = 2.2) +
    geom_text(data = p_labs, aes(x = Population, y = y_max * 1.2, label = p_label),
              inherit.aes = FALSE, size = 2.4, fontface = "italic") +
    scale_fill_manual(values = c("Unbiased" = "grey80", "Biased" = "#4472C4"), name = "Gene category") +
    scale_y_continuous(limits = c(0, y_upper), expand = expansion(mult = c(0, 0.02))) +
    labs(x = NULL, y = "dN",
         title = glue("dN vs HEB category - {tissue_name}")) +
    theme_bw(base_size = 9) +
    theme(panel.grid = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
          plot.title = element_text(hjust = 0.5, size = 10),
          axis.text = element_text(color = "black", size = 8),
          axis.title = element_text(size = 9),
          legend.position = "bottom",
          legend.text = element_text(size = 8),
          legend.title = element_text(size = 8))
}

mean_bar_legs_dN  <- plot_mean_bar_dN_by_tissue("legs")
mean_bar_ovary_dN <- plot_mean_bar_dN_by_tissue("ovary")

ggsave(file.path(dN_out_dir, "c_dN_bar_mean_legs.png"), mean_bar_legs_dN, width = 9, height = 6, dpi = 300)
ggsave(file.path(dN_out_dir, "c_dN_bar_mean_ovary.png"), mean_bar_ovary_dN, width = 9, height = 6, dpi = 300)

## Combined bar plot: 4 bars per population (Legs-Unbiased, Legs-Biased, Ovary-Unbiased, Ovary-Biased)

summary_dN_combined <- merged %>%
  filter(!is.na(dN)) %>%
  mutate(heb_category = droplevels(heb_category)) %>%
  group_by(Population, Tissue, heb_category) %>%
  summarise(
    mean_val = mean(dN),
    median_val = median(dN),
    se_val = sd(dN) / sqrt(n()),
    n = n(),
    .groups = "drop"
  ) %>%
  mutate(group_label = interaction(Tissue, heb_category, sep = " - "),
         group_label = factor(group_label,
                              levels = c("legs - Unbiased", "legs - Biased",
                                         "ovary - Unbiased", "ovary - Biased")))

wilcox_labels_combined <- wilcox_by_group_dN %>%
  mutate(p_label = glue("P={map_chr(wilcox_p_adj, format_pval_full)}"))

y_max_combined <- max(summary_dN_combined$mean_val + summary_dN_combined$se_val, na.rm = TRUE)
y_upper_combined <- y_max_combined * 1.35

dodge_pos <- position_dodge(width = 0.8)

bar_dN_combined <- ggplot(summary_dN_combined, aes(x = Population, y = mean_val, fill = group_label, group = group_label)) +
  geom_col(position = dodge_pos, width = 0.7, color = "black", linewidth = 0.4) +
  geom_errorbar(aes(ymin = mean_val - se_val, ymax = mean_val + se_val),
                position = dodge_pos, width = 0.15, linewidth = 0.5) +
  geom_point(aes(y = median_val), position = dodge_pos,
             shape = 23, size = 1.8, fill = "white", color = "black", stroke = 0.5) +
  geom_text(aes(y = mean_val + se_val, label = paste0("n=", n)),
            position = dodge_pos, vjust = -0.6, size = 2) +
  scale_fill_manual(values = c(
    "legs - Unbiased"  = "grey85",
    "legs - Biased"    = "#4472C4",
    "ovary - Unbiased" = "grey60",
    "ovary - Biased"   = "#B0413E"
  ), name = "Tissue - Category") +
  scale_y_continuous(limits = c(0, y_upper_combined), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "mean dN",
       title = "dN by HEB category, population and tissue") +
  theme_bw(base_size = 10) +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
        plot.title = element_text(hjust = 0.5, size = 11),
        axis.text = element_text(color = "black", size = 9),
        axis.title = element_text(size = 10),
        legend.position = "bottom",
        legend.text = element_text(size = 8),
        legend.title = element_text(size = 8))

bar_dN_combined

ggsave(file.path(dN_out_dir, "c_dN_bar_combined_population_tissue.png"), bar_dN_combined, width = 11, height = 7, dpi = 300)



## d. ggbetweenstats violin plots -------------------------------------------

merged_dN_grouped <- merged %>%
  filter(!is.na(dN)) %>%
  mutate(
    heb_category = droplevels(heb_category),
    group_label = interaction(Tissue, heb_category, sep = " - "),
    group_label = factor(group_label,
                         levels = c("legs - Unbiased", "legs - Biased",
                                    "ovary - Unbiased", "ovary - Biased"))
  )

plot_dN_ggbetween_pop <- function(pop) {
  df_sub <- merged_dN_grouped %>% filter(Population == pop)
  
  ggbetweenstats(
    data = df_sub,
    x = group_label,
    y = dN,
    type = "nonparametric",
    centrality.type = "nonparametric",
    centrality.plotting = TRUE,
    pairwise.comparisons = TRUE,
    pairwise.display = "significant",
    point.args = list(
      alpha = 0.25,
      size = 0.6,
      position = ggplot2::position_jitterdodge(jitter.width = 0.3, jitter.height = 0)
    ),
    xlab = NULL,
    ylab = "dN",
    title = pop
  ) +
    theme_bw(base_size = 10) +
    theme(plot.title = element_text(hjust = 0.5, size = 12))
}

fig_dN_axg     <- plot_dN_ggbetween_pop("axg")
fig_dN_axi_PG  <- plot_dN_ggbetween_pop("axi_PG")
fig_dN_axi_WB  <- plot_dN_ggbetween_pop("axi_WB")
fig_dN_axp_WB  <- plot_dN_ggbetween_pop("axp_WB")

fig_dN_axg
fig_dN_axi_PG
fig_dN_axi_WB
fig_dN_axp_WB

ggsave(file.path(dN_out_dir, "d_dN_ggbetween_axg.png"), fig_dN_axg, width = 10, height = 6, dpi = 300)
ggsave(file.path(dN_out_dir, "d_dN_ggbetween_axi_PG.png"), fig_dN_axi_PG, width = 10, height = 6, dpi = 300)
ggsave(file.path(dN_out_dir, "d_dN_ggbetween_axi_WB.png"), fig_dN_axi_WB, width = 10, height = 6, dpi = 300)
ggsave(file.path(dN_out_dir, "d_dN_ggbetween_axp_WB.png"), fig_dN_axp_WB, width = 10, height = 6, dpi = 300)



## Log-scale versions 
## Check for zero dN values first - log scale silently drops zeros
sum(merged_dN_grouped$dN == 0, na.rm = TRUE)

fig_dN_axg_log     <- fig_dN_axg + scale_y_log10()
fig_dN_axi_PG_log  <- fig_dN_axi_PG + scale_y_log10()
fig_dN_axi_WB_log  <- fig_dN_axi_WB + scale_y_log10()
fig_dN_axp_WB_log  <- fig_dN_axp_WB + scale_y_log10()

fig_dN_axg_log
fig_dN_axi_PG_log
fig_dN_axi_WB_log
fig_dN_axp_WB_log

ggsave(file.path(dN_out_dir, "d_dN_ggbetween_axg_log10.png"), fig_dN_axg_log, width = 10, height = 6, dpi = 300)
ggsave(file.path(dN_out_dir, "d_dN_ggbetween_axi_PG_log10.png"), fig_dN_axi_PG_log, width = 10, height = 6, dpi = 300)
ggsave(file.path(dN_out_dir, "d_dN_ggbetween_axi_WB_log10.png"), fig_dN_axi_WB_log, width = 10, height = 6, dpi = 300)
ggsave(file.path(dN_out_dir, "d_dN_ggbetween_axp_WB_log10.png"), fig_dN_axp_WB_log, width = 10, height = 6, dpi = 300)


# 7. discontinued - Saving the gene list with dN values ----------------------------------------------------------

dN_ranked <- merged %>%
  filter(!is.na(dN)) %>%
  distinct(OG, Lineage, Population, Tissue, dN) %>%
  arrange(desc(dN))

sco <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/orthofinder/results/Results_May02/Orthogroups/SCO_axg_axp_axi_allhaps.tsv",
                  delim = "\t") %>%
  as.data.frame() %>%
  mutate(across(-Orthogroup, ~str_remove(.x, "\\.t\\d+$")))

EGGNOG_DIR <- "/nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/eggnog_whole_genomes"


# Gene name lookup
build_gene_name_lookup <- function(emapper_file) {
  read_tsv(emapper_file, comment = "##", col_types = cols()) %>%
    rename(query = `#query`) %>%
    dplyr::select(query, Preferred_name, Description) %>%
    mutate(
      gene        = gsub("\\.t\\d+$", "", query),
      gene_name   = ifelse(Preferred_name == "-" | is.na(Preferred_name),
                           NA_character_, Preferred_name),
      description = ifelse(Description == "-" | is.na(Description),
                           NA_character_, Description)
    ) %>%
    dplyr::select(gene, gene_name, description) %>%
    distinct() %>%
    filter(!(is.na(gene_name) & is.na(description)))  # drop rows with neither
}

gene_names_axg <- build_gene_name_lookup(file.path(EGGNOG_DIR, "axg_annevo_gemoma_combined.emapper.annotations"))
gene_names_axp <- build_gene_name_lookup(file.path(EGGNOG_DIR, "axp_annevo_gemoma_combined.emapper.annotations"))
gene_names_axi <- build_gene_name_lookup(file.path(EGGNOG_DIR, "axi_annevo_gemoma_combined.emapper.annotations"))


# Lineage -> A and B haplotype SCO columns
lineage_lookup <- list(AXG = gene_names_axg, AXP = gene_names_axp, AXI = gene_names_axi)

annotate_dN_ranked <- function(df) {
  df %>%
    group_by(Lineage) %>%
    group_modify(~ {
      cols   <- lineage_sco_cols[[.y$Lineage[1]]]
      lookup <- lineage_lookup[[.y$Lineage[1]]]
      
      gene_id_A <- gsub("\\.t\\d+$", "", sco[[cols["A"]]][match(.x$OG, sco$Orthogroup)])
      gene_id_B <- gsub("\\.t\\d+$", "", sco[[cols["B"]]][match(.x$OG, sco$Orthogroup)])
      
      name_A <- lookup$gene_name[match(gene_id_A, lookup$gene)]
      name_B <- lookup$gene_name[match(gene_id_B, lookup$gene)]
      
      desc_A <- lookup$description[match(gene_id_A, lookup$gene)]
      desc_B <- lookup$description[match(gene_id_B, lookup$gene)]
      
      .x %>%
        mutate(
          gene_id_A   = gene_id_A,
          gene_id_B   = gene_id_B,
          gene_name   = ifelse(!is.na(name_A), name_A, name_B),
          description = ifelse(!is.na(desc_A), desc_A, desc_B),
          name_source = case_when(
            !is.na(name_A) ~ "A",
            !is.na(name_B) ~ "B",
            TRUE            ~ NA_character_
          ),
          desc_source = case_when(
            !is.na(desc_A) ~ "A",
            !is.na(desc_B) ~ "B",
            TRUE            ~ NA_character_
          )
        )
    }) %>%
    ungroup() %>%
    arrange(desc(dN))
}

dN_ranked_annotated <- annotate_dN_ranked(dN_ranked)
head(dN_ranked_annotated, 20)
table(is.na(dN_ranked_annotated$gene_name)) #5384 with gene name, 18013 without gene name, so ~23% have gene names
table(is.na(dN_ranked_annotated$description)) #20351 with description, 18013 without description, so ~87% have functional description

write_tsv(dN_ranked_annotated, file.path(dN_out_dir, "OG_dN_ranked_annotated.tsv"))
















