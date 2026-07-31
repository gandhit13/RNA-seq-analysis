
# Load libraries ----------------------------------------------------------

library(ape)
library(tidyverse)
library(glue)
library(patchwork)

setwd("/nesi/nobackup/ga02470/rnaseq_map/promoter_divergence")

# ATTEMPTED BELOW SCRIPT WITH 500 BP AND 2000 BP PUTATIVE PROMOTER LENGTH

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



# TRIAL WITH 200 bp -------------------------------------------------------


#   1. Proximal vs distal window distances (test whether TSS-adjacent
#      sequence shows a correlation the bulk 2000bp window doesn't)
#   2. Indel divergence (rate + length), separate from substitution
#      distance, since dist.dna(pairwise.deletion=TRUE) ignores gaps
#      entirely and so carries zero indel information


# --- Alignment files that passed alignment-quality QC 
# (restrict both new analyses to the same clean, alignable set used for
# the filtered K80 analysis, rather than the raw/unfiltered pairs)

passing_files <- qc_table_filtered %>%
  transmute(Lineage, OG, path = file.path(aligned_root, Lineage, glue("{OG}_aligned.fasta")))


# 1. Proximal vs distal window distances
# Promoter fastas are oriented 5'->3' relative to the gene (bedtools flank
# -s + getfasta -s), so within each alignment the TSS-proximal end is the
# LAST columns and the distal end is the FIRST columns, regardless of
# strand. Double-check this on a couple of known +/- strand genes before
# trusting it blindly.

WINDOW_BP <- 200  # size of proximal/distal window to test; adjust as needed

get_window_distances <- function(path, og, lineage, window_bp = WINDOW_BP) {
  # read aln fasta
  aln <- tryCatch(read.dna(path, format = "fasta"), error = function(e) NULL)
  # if there aren't 2 seqences then skip
  if (is.null(aln) || nrow(as.matrix(aln)) != 2) return(NULL)
  
  # convert alignment to character matrix and stores the two sequences separately
  # matrix: rows are position and columns are nucleotide 
  total_cols <- ncol(as.matrix(aln))
  n <- min(window_bp, total_cols)
  
  # proximal = 200 bp of promoter aln closest to the gene's TSS
  proximal_idx <- (total_cols - n + 1):total_cols
  # distal = 200 bp farthest from the TSS i.e., near position ~2000bp (or ~500bp) 
  distal_idx   <- 1:n
  
  get_dist_for <- function(idx) {
    sub_aln <- aln[, idx]
    tryCatch(
      list(
        p    = dist.dna(sub_aln, model = "raw",  pairwise.deletion = TRUE, as.matrix = TRUE)[1, 2],
        jc69 = dist.dna(sub_aln, model = "JC69", pairwise.deletion = TRUE, as.matrix = TRUE)[1, 2],
        k80  = dist.dna(sub_aln, model = "K80",  pairwise.deletion = TRUE, as.matrix = TRUE)[1, 2]
      ),
      error = function(e) list(p = NA_real_, jc69 = NA_real_, k80 = NA_real_)
    )
  }
  
  prox  <- get_dist_for(proximal_idx)
  dist_ <- get_dist_for(distal_idx)
  
  tibble(
    OG = og, Lineage = lineage,
    proximal_p = prox$p, proximal_jc69 = prox$jc69, proximal_k80 = prox$k80,
    distal_p   = dist_$p, distal_jc69   = dist_$jc69, distal_k80   = dist_$k80
  )
}

window_distances <- passing_files %>%
  pmap_dfr(function(Lineage, OG, path) get_window_distances(path, OG, Lineage))

head(window_distances)

##write_tsv(window_distances, file.path(out_dir, "promoter_window_distances.tsv"))

window_distances %>%
  group_by(Lineage) %>%
  summarise(
    n = n(),
    median_proximal_k80 = median(proximal_k80, na.rm = TRUE),
    median_distal_k80   = median(distal_k80, na.rm = TRUE)
  ) %>%
  print()

# reshape to long form: one row per OG x window(proximal/distal)
window_merged <- window_distances %>%
  pivot_longer(
    cols = c(proximal_p, proximal_jc69, proximal_k80, distal_p, distal_jc69, distal_k80),
    names_to = c("window", "metric"),
    names_pattern = "(proximal|distal)_(.*)",
    values_to = "distance"
  ) %>%
  filter(metric == "k80") %>%
  inner_join(heb_raw, by = c("OG", "Lineage"), relationship = "many-to-many") %>%
  mutate(
    abs_lfc = abs(log2FoldChange),
    sig = !is.na(padj) & padj <= 0.05,
    heb_category = if_else(sig, "Biased", "Unbiased") %>%
      factor(levels = c("Unbiased", "Biased"))
  )

head(window_merged)

# correlation, proximal vs distal, per population x tissue
window_cor <- window_merged %>%
  filter(!is.na(distance), !is.na(abs_lfc)) %>%
  group_by(window, Lineage, Population, Tissue) %>%
  summarise(
    rho = suppressWarnings(cor.test(abs_lfc, distance, method = "spearman"))$estimate,
    p   = suppressWarnings(cor.test(abs_lfc, distance, method = "spearman"))$p.value,
    n   = n(),
    .groups = "drop"
  ) %>%
  group_by(window) %>%
  mutate(p_adj = p.adjust(p, method = "BH")) %>%
  ungroup()

print(window_cor)

# HEB category comparison, proximal vs distal
window_wilcox <- window_merged %>%
  filter(!is.na(distance)) %>%
  group_by(window, Lineage, Population, Tissue) %>%
  mutate(heb_cat_clean = droplevels(heb_category)) %>%
  summarise(
    n_categories = length(table(heb_cat_clean)[table(heb_cat_clean) > 0]),
    wilcox_p = if (n_categories >= 2) {
      tryCatch(wilcox.test(distance ~ heb_cat_clean)$p.value, error = function(e) NA_real_)
    } else {
      NA_real_
    },
    n_unbiased = sum(heb_cat_clean == "Unbiased"),
    n_biased   = sum(heb_cat_clean == "Biased"),
    .groups = "drop"
  ) %>%
  group_by(window) %>%
  mutate(wilcox_p_adj = p.adjust(wilcox_p, method = "BH")) %>%
  ungroup()

print(window_wilcox)

# quick visual: proximal vs distal, faceted by population/tissue
ggplot(window_merged, aes(x = abs_lfc, y = distance, color = heb_category)) +
  geom_point(size = 1, alpha = 0.5) +
  geom_smooth(method = "lm", se = TRUE, color = "#B0413E", linewidth = 0.7) +
  facet_grid(window ~ Population + Tissue, scales = "free_y") +
  scale_color_manual(values = c("Unbiased" = "grey80", "Biased" = "#4472C4"), name = "Gene category") +
  labs(x = "|log2 fold change| (A vs B)", y = glue("K80 distance ({WINDOW_BP}bp window)")) +
  theme_bw(base_size = 11) +
  theme(panel.grid = element_blank(), legend.position = "bottom",
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6))

# 2. Indel divergence: event count + total length, per pair
# dist.dna(..., pairwise.deletion = TRUE) drops every gap column, so the
# k80/jc69/p distances computed earlier carry zero indel information.
# This counts contiguous gap runs (indel events) in each sequence and
# their total length, independent of the substitution-based metrics.

compute_indel_stats <- function(path, og, lineage) {
  aln <- tryCatch(read.dna(path, format = "fasta"), error = function(e) NULL)
  if (is.null(aln) || nrow(as.matrix(aln)) != 2) {
    return(tibble(OG = og, Lineage = lineage, n_indel_events = NA_integer_,
                  indel_length_total = NA_integer_, indel_rate = NA_real_,
                  indel_len_prop = NA_real_))
  }
  
  # pulls 2 seqebces as character vectors
  m <- as.character(as.matrix(aln))
  seqA <- m[1, ]; seqB <- m[2, ]
  aln_length <- length(seqA)
  
  # count contiguous gap runs (indels) and their total length
  count_runs <- function(gap_vec) {
    rl <- rle(gap_vec)
    tibble(n = sum(rl$values), len = sum(rl$lengths[rl$values]))
  }
  
  # a gap run in seqA = an insertion in seqB relative to seqA, and vice versa
  # count both directions to get total indel burden for the pair
  rA <- count_runs(seqA == "-")
  rB <- count_runs(seqB == "-")
  
  n_indel_events     <- rA$n + rB$n
  indel_length_total <- rA$len + rB$len
  
  tibble(
    OG = og, Lineage = lineage,
    n_indel_events = n_indel_events,
    indel_length_total = indel_length_total,
    indel_rate = n_indel_events / aln_length,          # indel events per aligned bp
    indel_len_prop = indel_length_total / aln_length   # proportion of alignment that is indel sequence
  )
}

indel_stats <- passing_files %>%
  pmap_dfr(function(Lineage, OG, path) compute_indel_stats(path, OG, Lineage))

head(indel_stats)

indel_stats %>%
  group_by(Lineage) %>%
  summarise(
    n = n(),
    median_n_events = median(n_indel_events, na.rm = TRUE),
    median_indel_len_prop = median(indel_len_prop, na.rm = TRUE)
  ) %>%
  print()

ggplot(indel_stats, aes(x = indel_len_prop)) +
  geom_histogram(bins = 60) +
  facet_wrap(~Lineage) +
  labs(title = "Indel length proportion of alignment", x = "indel_len_prop") +
  theme_bw()

# merge with HEB, same pattern as the k80 analysis
indel_merged <- indel_stats %>%
  inner_join(heb_raw, by = c("OG", "Lineage"), relationship = "many-to-many") %>%
  mutate(
    abs_lfc = abs(log2FoldChange),
    sig = !is.na(padj) & padj <= 0.05,
    heb_category = if_else(sig, "Biased", "Unbiased") %>%
      factor(levels = c("Unbiased", "Biased"))
  )

indel_cor <- indel_merged %>%
  filter(!is.na(indel_len_prop), !is.na(abs_lfc)) %>%
  group_by(Lineage, Population, Tissue) %>%
  summarise(
    rho = suppressWarnings(cor.test(abs_lfc, indel_len_prop, method = "spearman"))$estimate,
    p   = suppressWarnings(cor.test(abs_lfc, indel_len_prop, method = "spearman"))$p.value,
    n   = n(),
    .groups = "drop"
  ) %>%
  mutate(p_adj = p.adjust(p, method = "BH"))

print(indel_cor)

indel_wilcox <- indel_merged %>%
  filter(!is.na(indel_len_prop)) %>%
  group_by(Lineage, Population, Tissue) %>%
  mutate(heb_cat_clean = droplevels(heb_category)) %>%
  summarise(
    n_categories = length(table(heb_cat_clean)[table(heb_cat_clean) > 0]),
    wilcox_p = if (n_categories >= 2) {
      tryCatch(wilcox.test(indel_len_prop ~ heb_cat_clean)$p.value, error = function(e) NA_real_)
    } else {
      NA_real_
    },
    n_unbiased = sum(heb_cat_clean == "Unbiased"),
    n_biased   = sum(heb_cat_clean == "Biased"),
    .groups = "drop"
  ) %>%
  mutate(wilcox_p_adj = p.adjust(wilcox_p, method = "BH"))

print(indel_wilcox)



# TO DO: Motif-based promoter divergence analysis --------------------------------

# Parses FIMO output for A and B haplotype promoters, computes motif
# turnover (Jaccard) per OG, and tests correlation with HEB - same pattern as the k80/indel analyses.
# Assumes heb_raw already exists (from promoter_divergence_HEB.R) and
# run_fimo_promoters.sh has already been run.

library(tidyverse)
library(glue)

prom_len <- 2000
promdir  <- glue("/nesi/nobackup/ga02470/rnaseq_map/promoter_divergence/promoter_{prom_len}bp")
fimo_dir <- file.path(promdir, "fimo")
sco_dir  <- "/nesi/nobackup/ga02470/rnaseq_map/promoter_divergence"
out_dir  <- file.path(promdir, "outputs")
lineages <- c("AXG", "AXP", "AXI")

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)


# --- gene_id <-> OG lookup, reusing the SCO tables you already built for pairing ---
sco_files <- c(AXG = "AXG_SCO_promoter.tsv", AXP = "AXP_SCO_promoter.tsv", AXI = "AXI_WB_SCO_promoter.tsv")

load_sco_map <- function(lineage) {
  read_tsv(file.path(sco_dir, sco_files[[lineage]]), show_col_types = FALSE) %>%
    rename(OG = 1, geneA = 2, geneB = 3) %>%
    mutate(Lineage = lineage) %>%
    select(Lineage, OG, geneA, geneB)
}

sco_map <- map_dfr(lineages, load_sco_map)

gene_to_og <- bind_rows(
  sco_map %>% transmute(Lineage, OG, hap = "A", gene_id = geneA),
  sco_map %>% transmute(Lineage, OG, hap = "B", gene_id = geneB)
)


# --- read FIMO hits for every lineage x haplotype ---
read_fimo <- function(lineage, hap) {
  path <- file.path(fimo_dir, glue("{lineage}_{hap}"), "fimo.tsv")
  if (!file.exists(path)) {
    message(glue("MISSING: {path}"))
    return(NULL)
  }
  read_tsv(path, comment = "#", show_col_types = FALSE) %>%
    filter(!is.na(motif_id)) %>%  # drop trailing blank rows some FIMO versions append
    transmute(Lineage = lineage, hap = hap, gene_id = sequence_name,
              motif_id, score, `p-value`, `q-value`)
}

fimo_hits <- expand_grid(lineage = lineages, hap = c("A", "B")) %>%
  pmap_dfr(~ read_fimo(..1, ..2))

write_tsv(fimo_hits, file.path(out_dir, "fimo_hits_raw.tsv"))

fimo_hits_og <- fimo_hits %>%
  inner_join(gene_to_og, by = c("Lineage", "hap", "gene_id"))


# --- per-OG motif content, one set per haplotype copy ---
motif_sets <- fimo_hits_og %>%
  distinct(Lineage, OG, hap, motif_id) %>%
  group_by(Lineage, OG, hap) %>%
  summarise(motifs = list(unique(motif_id)), .groups = "drop")

# --- Jaccard turnover per OG ---
motif_divergence <- motif_sets %>%
  pivot_wider(names_from = hap, values_from = motifs) %>%
  filter(!map_lgl(A, is.null), !map_lgl(B, is.null)) %>%
  mutate(
    n_A = map_int(A, length),
    n_B = map_int(B, length),
    n_shared = map2_int(A, B, ~ length(intersect(.x, .y))),
    n_union  = map2_int(A, B, ~ length(union(.x, .y))),
    jaccard = if_else(n_union > 0, n_shared / n_union, NA_real_),
    motif_turnover = 1 - jaccard
  ) %>%
  select(Lineage, OG, n_A, n_B, n_shared, n_union, jaccard, motif_turnover)

write_tsv(motif_divergence, file.path(out_dir, "motif_divergence.tsv"))

motif_divergence %>%
  group_by(Lineage) %>%
  summarise(n = n(), median_jaccard = median(jaccard, na.rm = TRUE),
            median_turnover = median(motif_turnover, na.rm = TRUE)) %>%
  print()


# --- optional finer metric: score divergence for motifs shared by both copies ---
shared_motif_scores <- fimo_hits_og %>%
  group_by(Lineage, OG, hap, motif_id) %>%
  summarise(best_score = max(score), .groups = "drop") %>%
  pivot_wider(names_from = hap, values_from = best_score, names_prefix = "score_") %>%
  filter(!is.na(score_A), !is.na(score_B)) %>%
  mutate(score_delta = abs(score_A - score_B))

motif_score_divergence <- shared_motif_scores %>%
  group_by(Lineage, OG) %>%
  summarise(mean_score_delta = mean(score_delta), n_shared_motifs = n(), .groups = "drop")

write_tsv(motif_score_divergence, file.path(out_dir, "motif_score_divergence.tsv"))


# --- merge with HEB and test, same pattern as k80/indel analyses ---
merged_motif <- motif_divergence %>%
  left_join(motif_score_divergence, by = c("Lineage", "OG")) %>%
  inner_join(heb_raw, by = c("OG", "Lineage"), relationship = "many-to-many") %>%
  mutate(
    abs_lfc = abs(log2FoldChange),
    sig = !is.na(padj) & padj <= 0.05,
    heb_category = if_else(sig, "Biased", "Unbiased") %>%
      factor(levels = c("Unbiased", "Biased"))
  )

motif_cor <- merged_motif %>%
  filter(!is.na(motif_turnover), !is.na(abs_lfc)) %>%
  group_by(Lineage, Population, Tissue) %>%
  summarise(
    rho = suppressWarnings(cor.test(abs_lfc, motif_turnover, method = "spearman"))$estimate,
    p   = suppressWarnings(cor.test(abs_lfc, motif_turnover, method = "spearman"))$p.value,
    n   = n(), .groups = "drop"
  ) %>%
  mutate(p_adj = p.adjust(p, method = "BH"))

print(motif_cor)
write_tsv(motif_cor, file.path(out_dir, "correlation_motif_turnover.tsv"))

motif_wilcox <- merged_motif %>%
  filter(!is.na(motif_turnover)) %>%
  group_by(Lineage, Population, Tissue) %>%
  mutate(heb_cat_clean = droplevels(heb_category)) %>%
  summarise(
    n_categories = length(table(heb_cat_clean)[table(heb_cat_clean) > 0]),
    wilcox_p = if (n_categories >= 2) {
      tryCatch(wilcox.test(motif_turnover ~ heb_cat_clean)$p.value, error = function(e) NA_real_)
    } else {
      NA_real_
    },
    n_unbiased = sum(heb_cat_clean == "Unbiased"),
    n_biased   = sum(heb_cat_clean == "Biased"),
    .groups = "drop"
  ) %>%
  mutate(wilcox_p_adj = p.adjust(wilcox_p, method = "BH"))

print(motif_wilcox)
write_tsv(motif_wilcox, file.path(out_dir, "wilcoxon_motif_turnover.tsv"))

ggplot(merged_motif %>% filter(!is.na(motif_turnover)),
       aes(x = heb_category, y = motif_turnover, color = heb_category)) +
  geom_jitter(width = 0.15, alpha = 0.5, size = 1) +
  stat_summary(fun = median, geom = "crossbar", width = 0.4, fatten = 0, color = "black") +
  facet_grid(Population ~ Tissue) +
  scale_color_manual(values = c("Unbiased" = "grey80", "Biased" = "#4472C4")) +
  labs(x = NULL, y = "motif turnover (1 - Jaccard)") +
  theme_bw(base_size = 12) +
  theme(legend.position = "none", panel.grid = element_blank())

ggsave(file.path(out_dir, "motif_turnover_by_heb_category.png"), width = 10, height = 8, dpi = 300)





