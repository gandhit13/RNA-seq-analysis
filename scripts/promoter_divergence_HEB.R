
# Load libraries ----------------------------------------------------------

library(ape)
library(tidyverse)
library(glue)
library(patchwork)

setwd("/nesi/nobackup/ga02470/rnaseq_map/promoter_divergence")

# ATTEMPTED BELOW SCRIPT WITH 500 BP AND 2000 BP PUTATIVE PROMOTER LENGTH
# Note:  

# Set directories -------------------------------------------------------------

lineages <- c("AXG", "AXP", "AXI")
aligned_root <- "/nesi/nobackup/ga02470/rnaseq_map/promoter_divergence/promoter_500bp/aligned"
qc_dir <- "/nesi/nobackup/ga02470/rnaseq_map/promoter_divergence/promoter_500bp/qc"
out_dir <- "/nesi/nobackup/ga02470/rnaseq_map/promoter_divergence/promoter_500bp/outputs"
deseq2_dir <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/commonOrtho_paj0.5_min10counts"

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)


# Load HEB results --------------------------------------------------------

# DESeq2 results prefix
lineages <- c("AXG", "AXP", "AXI")

populations <- tribble(
  ~Lineage, ~deseq2_prefix,
  "AXG",    "axg",
  "AXP",    "axp_WB",
  "AXI",    "axi_WB",
  "AXI",    "axi_PG"
)

tissues <- c("legs", "ovary")

# Load DESeq2 results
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

# Combine for the 4 pops
heb_raw <- populations %>%
  expand_grid(tissue = tissues) %>%
  pmap_dfr(function(Lineage, deseq2_prefix, tissue)
    load_deseq2_results(Lineage, deseq2_prefix, tissue))

head(heb_raw)
dim(heb_raw)



# QC alignments before filtering -----------------------------------------------------------

compute_qc_for_lineage <- function(lineage) {
  aligned_dir <- file.path(aligned_root, lineage)
  files <- list.files(aligned_dir, pattern = "_aligned\\.fasta$", full.names = TRUE)
  message(glue("{lineage}: {length(files)} aligned pairs found"))
  
  # loops through each alignment
  map_dfr(files, function(f) {
    # extract OG ID
    og <- str_remove(basename(f), "_aligned\\.fasta$")
    # read alignment with read.dna
    aln <- tryCatch(read.dna(f, format = "fasta"), error = function(e) NULL)
    # if reading fails (NULL) or <2 sequences in alignment, then a return NA
    if (is.null(aln) || nrow(as.matrix(aln)) != 2) {
      return(tibble(OG = og, Lineage = lineage, aln_length = NA_integer_,
                    valid_sites = NA_integer_, coverage = NA_real_,
                    gap_proportion = NA_real_, pct_identity = NA_real_))
    }
    
    # convert alignment to character matrix and stores the two sequences separately
    # matrix: rows are position and columns are nucleotide
    m <- as.character(as.matrix(aln))
    seqA <- m[1, ]
    seqB <- m[2, ]
    
    # total alignment length
    aln_length <- length(seqA)
    # identify gaps
    is_gap <- seqA == "-" | seqB == "-"
    # count aligned sites without gaps
    valid_sites <- sum(!is_gap)
    # calculate proportion of gaps in the alignments
    gap_proportion <- mean(is_gap)
    
    # count ungapped sites in each sequences
    len_A_ungapped <- sum(seqA != "-")
    len_B_ungapped <- sum(seqB != "-")
    # use the longer sequence as reference
    longer_len <- max(len_A_ungapped, len_B_ungapped)
    # calculate coverage: n aligned bases / length of the longer sequence
    coverage <- if (longer_len > 0) valid_sites / longer_len else NA_real_
    
    # use only non-gap columns to calculate pct identity
    # note: this is the standard pairwise identity after excluding gaps
    pct_identity <- if (valid_sites > 0) {
      100 * sum(seqA[!is_gap] == seqB[!is_gap]) / valid_sites
    } else {
      NA_real_
    }
    
    # return QC table with these stats
    tibble(
      OG = og, Lineage = lineage,
      aln_length = aln_length,
      valid_sites = valid_sites,
      coverage = coverage,
      gap_proportion = gap_proportion,
      pct_identity = pct_identity
    )
  })
}

qc_table <- map_dfr(lineages, compute_qc_for_lineage)
qc_table

write_tsv(qc_table, file.path(out_dir, "promoter_alignment_qc.tsv"))

qc_table %>%
  group_by(Lineage) %>%
  summarise(
    n = n(),
    median_coverage = median(coverage, na.rm = TRUE),
    median_gap_prop = median(gap_proportion, na.rm = TRUE),
    median_valid_sites = median(valid_sites, na.rm = TRUE),
    median_pct_identity = median(pct_identity, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  print()

ggplot(qc_table, aes(x = coverage)) +
  geom_histogram(bins = 60) +
  facet_wrap(~Lineage) +
  labs(title = "Coverage - before filtering") +
  theme_bw()

ggsave(file.path(qc_dir, "qc_coverage_histogram.png"), width = 10, height = 8, dpi = 300)


ggplot(qc_table, aes(x = pct_identity)) +
  geom_histogram(bins = 60) +
  facet_wrap(~Lineage) +
  labs(title = "Percent identity - before filtering") +
  theme_bw()

ggsave(file.path(qc_dir, "qc_pct_identity_histogram.png"), width = 10, height = 6, dpi = 300)


ggplot(qc_table, aes(x = valid_sites)) +
  geom_histogram(bins = 60) +
  facet_wrap(~Lineage) +
  labs(title = "Valid sites - before filtering") +
  theme_bw()

ggsave(file.path(qc_dir, "qc_valid_sites_histogram.png"), width = 10, height = 6, dpi = 300)


# QC after filtering ------------------------------------------------------

# Apply filter: 1000 bp retained, pct identity > 50
qc_table_filtered <- qc_table %>%
  filter(valid_sites > 250, pct_identity > 50)

# check retention
nrow(qc_table_filtered)
nrow(qc_table_filtered) / nrow(qc_table)

qc_table_filtered %>%
  group_by(Lineage) %>%
  summarise(n = n(), pct_retained = round(100*n/6528, 1))

# Summary and plot AFTER filtering
qc_table_filtered %>%
  group_by(Lineage) %>%
  summarise(
    n = n(),
    median_coverage = median(coverage, na.rm = TRUE),
    median_gap_prop = median(gap_proportion, na.rm = TRUE),
    median_valid_sites = median(valid_sites, na.rm = TRUE),
    median_pct_identity = median(pct_identity, na.rm = TRUE)
  )

ggplot(qc_table_filtered, aes(x = coverage)) +
  geom_histogram(bins = 60) +
  facet_wrap(~Lineage) +
  labs(title = "Coverage - after filtering") +
  theme_bw()

ggplot(qc_table_filtered, aes(x = pct_identity)) +
  geom_histogram(bins = 60) +
  facet_wrap(~Lineage) +
  labs(title = "Percent identity - after filtering") +
  theme_bw()

ggsave(file.path(qc_dir, "filt_qc_pct_identity_histogram.png"), width = 10, height = 6, dpi = 300)

ggplot(qc_table_filtered, aes(x = valid_sites)) +
  geom_histogram(bins = 60) +
  facet_wrap(~Lineage) +
  labs(title = "Valid sites - after filtering") +
  theme_bw()



# Nucleotide distance -----------------------------------------------------

# Compute distances (p-distance, JC69, K80) for every alignment
compute_distances_for_lineage <- function(lineage) {
  aligned_dir <- file.path(aligned_root, lineage)
  files <- list.files(aligned_dir, pattern = "_aligned\\.fasta$", full.names = TRUE)
  
  # read alignments
  map_dfr(files, function(f) {
    og <- str_remove(basename(f), "_aligned\\.fasta$")
    aln <- tryCatch(read.dna(f, format = "fasta"), error = function(e) NULL)
    
    # if empty alignments or not 2 sequences, then report as NA
    if (is.null(aln) || nrow(as.matrix(aln)) != 2) {
      return(tibble(OG = og, Lineage = lineage, p_distance = NA_real_,
                    jc69_distance = NA_real_, k80_distance = NA_real_))
    }
    
    # wraps dist.dna so it can be called with three different models
    # without repeating the tryCatch each time
    get_dist <- function(model) {
      tryCatch(
        dist.dna(aln, model = model, pairwise.deletion = TRUE, as.matrix = TRUE)[1, 2],
        error = function(e) NA_real_
      )
    }
    
    tibble(
      OG = og, Lineage = lineage,
      p_distance = get_dist("raw"),
      jc69_distance = get_dist("JC69"),
      k80_distance = get_dist("K80")
    )
  })
}

promoter_divergence <- map_dfr(lineages, compute_distances_for_lineage)
promoter_divergence


# Distance-value filter

K80_MIN <- 0     # drop k80_distance == 0 (uninformative, no divergence detected)
K80_MAX <- 1.0   # drop saturated/unstable K80 estimates (near the 0.75 p-distance
# ceiling, K80 can blow up toward infinity - unreliable past this point)

promoter_divergence <- promoter_divergence %>%
  mutate(
    passes_distance_qc = !is.na(k80_distance) &
      k80_distance > K80_MIN &
      k80_distance < K80_MAX
  )

n_total  <- nrow(promoter_divergence)
n_passed <- sum(promoter_divergence$passes_distance_qc)
message(glue("Distance QC: {n_passed}/{n_total} pass ({round(100*n_passed/n_total,1)}%)")) #Distance QC: 11565/19584 pass (59.1%)


# Combine alignment-quality QC (qc_table_filtered) and distance-value QC ------
# to get the final filtered set - both layers must pass

divergence_unfiltered <- promoter_divergence

divergence_filtered <- promoter_divergence %>%
  filter(passes_distance_qc) %>%
  semi_join(qc_table_filtered, by = c("OG", "Lineage"))

nrow(divergence_filtered)
nrow(divergence_filtered) / nrow(promoter_divergence) #0.53

divergence_filtered %>%
  group_by(Lineage) %>%
  summarise(n = n(), pct_retained = round(100*n/6528, 1))

write_tsv(divergence_filtered, file.path(out_dir, "promoter_divergence_filtered.tsv"))


# Summary and histograms: unfiltered vs filtered k80_distance -----------------

divergence_unfiltered %>%
  group_by(Lineage) %>%
  summarise(n = n(), median_p = median(p_distance, na.rm = TRUE),
            median_jc69 = median(jc69_distance, na.rm = TRUE),
            median_k80 = median(k80_distance, na.rm = TRUE), 
            max_p = max(p_distance, na.rm = TRUE))

ggplot(divergence_unfiltered, aes(x = k80_distance)) +
  geom_histogram(bins = 60) +
  geom_vline(xintercept = K80_MAX, linetype = "dashed", color = "red") +
  facet_wrap(~Lineage) +
  labs(title = "k80-distance - unfiltered") +
  theme_bw()

ggsave(file.path(out_dir, "k80_distance_unfiltered.png"), width = 10, height = 4, dpi = 300)

divergence_filtered %>%
  group_by(Lineage) %>%
  summarise(n = n(), median_p = median(p_distance, na.rm = TRUE),
            median_jc69 = median(jc69_distance, na.rm = TRUE),
            median_k80 = median(k80_distance, na.rm = TRUE), max_p = max(p_distance, na.rm = TRUE))

ggplot(divergence_filtered, aes(x = k80_distance)) +
  geom_histogram(bins = 60) +
  facet_wrap(~Lineage) +
  labs(title = "k80-distance - filtered") +
  theme_bw()

ggsave(file.path(out_dir, "k80_distance_filtered.png"), width = 10, height = 4, dpi = 300)


# Combine unfiltered and filtered distances, tagged by dataset ----------------

divergence_unfiltered <- divergence_unfiltered %>% mutate(dataset = "Unfiltered")
divergence_filtered   <- divergence_filtered   %>% mutate(dataset = "Filtered")

divergence_combined <- bind_rows(divergence_unfiltered, divergence_filtered) %>%
  mutate(dataset = factor(dataset, levels = c("Unfiltered", "Filtered")))

divergence_combined$dataset %>% table()


# Merge with HEB results -------------------------------------------------------

merged <- divergence_combined %>%
  inner_join(heb_raw, by = c("OG", "Lineage"), relationship = "many-to-many") %>%
  mutate(
    abs_lfc = abs(log2FoldChange),
    sig = !is.na(padj) & padj <= 0.05,
    heb_category = if_else(sig, "Biased", "Unbiased") %>%
      factor(levels = c("Unbiased", "Biased"))
  )

message(glue("Merged dataset: {nrow(merged)} rows across Unfiltered + Filtered"))


# Correlation tests, per dataset x population x tissue ------------------------

cor_by_group <- merged %>%
  filter(!is.na(k80_distance), !is.na(abs_lfc)) %>%
  group_by(dataset, Lineage, Population, Tissue) %>%
  summarise(
    rho = suppressWarnings(cor.test(abs_lfc, k80_distance, method = "spearman"))$estimate,
    p   = suppressWarnings(cor.test(abs_lfc, k80_distance, method = "spearman"))$p.value,
    n   = n(),
    .groups = "drop"
  ) %>%
  group_by(dataset) %>%
  mutate(p_adj = p.adjust(p, method = "BH")) %>%
  ungroup()

print(cor_by_group)
write_tsv(cor_by_group, file.path(out_dir, "correlation_by_dataset_population_tissue.tsv"))


wilcox_by_group <- merged %>%
  filter(!is.na(k80_distance)) %>%
  group_by(dataset, Lineage, Population, Tissue) %>%
  mutate(heb_cat_clean = droplevels(heb_category)) %>%
  summarise(
    n_categories = length(table(heb_cat_clean)[table(heb_cat_clean) > 0]),
    wilcox_p = if (n_categories >= 2) {
      tryCatch(wilcox.test(k80_distance ~ heb_cat_clean)$p.value, error = function(e) NA_real_)
    } else {
      NA_real_
    },
    n_unbiased = sum(heb_cat_clean == "Unbiased"),
    n_biased   = sum(heb_cat_clean == "Biased"),
    .groups = "drop"
  ) %>%
  group_by(dataset) %>%
  mutate(wilcox_p_adj = p.adjust(wilcox_p, method = "BH")) %>%
  ungroup()

print(wilcox_by_group)
write_tsv(wilcox_by_group, file.path(out_dir, "wilcoxon_by_dataset_population_tissue.tsv"))




# Plot: promoter divergence vs log2FC, one figure per dataset ------------------

format_pval_full <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 0.0001) {
    formatC(p, format = "e", digits = 2)
  } else {
    formatC(p, format = "f", digits = 4)
  }
}

og_groups <- merged %>% distinct(dataset, Population, Tissue) %>% arrange(dataset, Population, Tissue)


plot_divergence_vs_lfc <- function(df, stats_row, panel_title = NULL) {
  df <- df %>% filter(!is.na(k80_distance), !is.na(abs_lfc))
  
  label_text <- glue("\u03C1 = {round(stats_row$rho, 3)}\nP(BH) = {format_pval_full(stats_row$p_adj)}")
  
  ggplot(df, aes(x = abs_lfc, y = k80_distance)) +
    geom_point(aes(color = heb_category), size = 1, alpha = 0.5) +
    geom_smooth(method = "lm", color = "#B0413E", se = TRUE, linewidth = 0.7) +
    scale_color_manual(values = c("Unbiased" = "grey80", "Biased" = "#4472C4"), name = "Gene category") +
    scale_y_continuous(expand = expansion(mult = c(0.03, 0.12))) +
    scale_x_continuous(expand = expansion(mult = c(0.02, 0.05))) +
    labs(x = "|log2 fold change| (A vs B)", y = "promoter K80 distance", title = panel_title) +
    annotate("text", x = Inf, y = Inf, label = label_text, hjust = 1.05, vjust = 1.1,
             size = 3.4, fontface = "italic", lineheight = 0.9) +
    theme_bw(base_size = 13) +
    theme(panel.grid = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
          plot.title = element_text(hjust = 0.5, size = 13),
          plot.margin = margin(t = 10, r = 15, b = 10, l = 10),
          axis.text = element_text(color = "black"), legend.position = "bottom")
}

divergence_lfc_plots <- pmap(og_groups, function(dataset, Population, Tissue) {
  df_sub <- merged %>% filter(dataset == !!dataset, Population == !!Population, Tissue == !!Tissue)
  stats_row <- cor_by_group %>% filter(dataset == !!dataset, Population == !!Population, Tissue == !!Tissue)
  plot_divergence_vs_lfc(df_sub, stats_row, panel_title = glue("{dataset}: {Population} ({Tissue})"))
})
names(divergence_lfc_plots) <- glue("{og_groups$dataset}_{og_groups$Population}_{og_groups$Tissue}")

walk2(divergence_lfc_plots, names(divergence_lfc_plots), function(p, name)
  ggsave(file.path(out_dir, glue("promoter_divergence_vs_LFC_{name}.png")), p, width = 6, height = 5, dpi = 300))

for (ds in c("Unfiltered", "Filtered")) {
  ds_plots <- divergence_lfc_plots[str_detect(names(divergence_lfc_plots), paste0("^", ds, "_"))]
  fig <- wrap_plots(ds_plots, ncol = 2) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
  ggsave(file.path(out_dir, glue("promoter_divergence_vs_LFC_{ds}_all_panels.png")), fig, width = 12, height = 14, dpi = 300)
}


# Plot: promoter divergence vs HEB category, dots + median, per dataset --------

plot_divergence_dots_median <- function(df, stats_row, y_label = "promoter K80 distance", title = NULL,
                                        colors = c("Unbiased" = "grey80", "Biased" = "#4472C4")) {
  df <- df %>% filter(!is.na(k80_distance)) %>% mutate(heb_category = droplevels(heb_category))
  medians <- df %>% group_by(heb_category) %>% summarise(median_val = median(k80_distance), .groups = "drop")
  y_max <- max(df$k80_distance, na.rm = TRUE)
  
  p_label <- glue("P(BH) = {format_pval_full(stats_row$wilcox_p_adj)}")
  
  ggplot(df, aes(x = heb_category, y = k80_distance)) +
    geom_jitter(aes(color = heb_category), width = 0.15, alpha = 0.5, size = 1) +
    stat_summary(fun = median, geom = "crossbar", width = 0.4, fatten = 0, color = "black", linewidth = 0.7) +
    geom_text(data = medians, aes(x = heb_category, y = y_max * 1.1, label = paste0("Median: ", round(median_val, 3))),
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

dots_median_plots <- pmap(og_groups, function(dataset, Population, Tissue) {
  df_sub <- merged %>% filter(dataset == !!dataset, Population == !!Population, Tissue == !!Tissue)
  stats_row <- wilcox_by_group %>% filter(dataset == !!dataset, Population == !!Population, Tissue == !!Tissue)
  plot_divergence_dots_median(df_sub, stats_row, title = glue("{dataset}: {Population} ({Tissue})"))
})
names(dots_median_plots) <- glue("{og_groups$dataset}_{og_groups$Population}_{og_groups$Tissue}")

for (ds in c("Unfiltered", "Filtered")) {
  for (tis in c("legs", "ovary")) {
    subset_plots <- dots_median_plots[str_detect(names(dots_median_plots), glue("^{ds}_.*_{tis}$"))]
    fig <- wrap_plots(subset_plots, ncol = 2)
    ggsave(file.path(out_dir, glue("promoter_divergence_dots_median_{ds}_{tis}.png")), fig, width = 10, height = 8, dpi = 300)
  }
}











