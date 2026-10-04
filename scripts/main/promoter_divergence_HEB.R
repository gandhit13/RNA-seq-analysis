# ATTEMPTED BELOW SCRIPT WITH 500 BP AND 2000 BP PUTATIVE PROMOTER LENGTH

# Load libraries ----------------------------------------------------------

library(ape)
library(tidyverse)
library(glue)
library(patchwork)
library(phangorn)

setwd("/nesi/nobackup/ga02470/rnaseq_map/promoter_divergence")

# Load HEB results --------------------------------------------------------

deseq2_dir <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/2_commonOrtho_paj0.5_min10counts"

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
dim(heb_raw) # 23416 x 8

# Consistent naming of HEB genes
heb_raw <- heb_raw %>%
  mutate(dominance_clean = case_when(
    str_detect(dominance, "^A1?_dominant$") ~ "A_dominant",
    str_detect(dominance, "^B1?_dominant$") ~ "B_dominant",
    dominance == "Nondominant" ~ "Nondominant",
    TRUE ~ dominance
  ))

heb_raw %>% dplyr::count(Population, dominance_clean)


# Shared thresholds and helper functions (used across 500bp/1000bp/2000bp) --

# Distance-value filter
TN93_MIN <- 0.01     # drop tn93_distance < 0.01 (uninformative, no divergence detected)
TN93_MAX <- 1.0   # drop saturated/unstable TN93 estimates - unreliable past this point

# Report actual pval in plot
format_pval_full <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 0.0001) {
    formatC(p, format = "e", digits = 2)
  } else {
    formatC(p, format = "f", digits = 4)
  }
}

# Scatter plot: |log2FC| vs TN93 promoter divergence for all genes
plot_divergence_vs_lfc <- function(df, stats_row, panel_title = NULL) {
  df <- df %>% filter(!is.na(tn93_distance), !is.na(abs_lfc))
  
  label_text <- glue("\u03C1 = {round(stats_row$rho, 3)}\nP(BH) = {format_pval_full(stats_row$p_adj)}")
  
  ggplot(df, aes(x = abs_lfc, y = tn93_distance)) +
    geom_point(aes(color = heb_category), size = 1, alpha = 0.5) +
    geom_smooth(method = "lm", color = "#B0413E", se = TRUE, linewidth = 0.7) +
    scale_color_manual(values = c("Unbiased" = "grey80", "Biased" = "#4472C4"), name = "Gene category") +
    scale_y_continuous(expand = expansion(mult = c(0.03, 0.12))) +
    scale_x_continuous(expand = expansion(mult = c(0.02, 0.05))) +
    labs(x = "|log2 fold change| (A vs B)", y = "promoter TN93 distance", title = panel_title) +
    annotate("text", x = Inf, y = Inf, label = label_text, hjust = 1.05, vjust = 1.1,
             size = 3.4, fontface = "italic", lineheight = 0.9) +
    theme_bw(base_size = 13) +
    theme(panel.grid = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
          plot.title = element_text(hjust = 0.5, size = 13),
          plot.margin = margin(t = 10, r = 15, b = 10, l = 10),
          axis.text = element_text(color = "black"), legend.position = "bottom")
}

# Plot: promoter divergence vs |HEB| for HEB genes only
# x = tn93_distance, y = abs_lfc, n = no of orthologs

plot_hebonly_swapped <- function(df, stats_row, panel_title = NULL) {
  df <- df %>% filter(!is.na(tn93_distance), !is.na(abs_lfc), heb_category == "Biased")
  
  label_text <- glue("\u03C1 = {round(stats_row$rho, 3)}\nP(BH) = {format_pval_full(stats_row$p_adj)}\nn = {stats_row$n}")
  
  ggplot(df, aes(x = tn93_distance, y = abs_lfc)) +
    geom_point(color = "#4472C4", size = 1, alpha = 0.5) +
    geom_smooth(method = "lm", color = "#B0413E", se = TRUE, linewidth = 0.7) +
    scale_y_continuous(expand = expansion(mult = c(0.03, 0.12))) +
    scale_x_continuous(expand = expansion(mult = c(0.02, 0.05))) +
    labs(x = "promoter TN93 distance", y = "|log2 fold change| (A vs B)", title = panel_title) +
    annotate("text", x = Inf, y = Inf, label = label_text, hjust = 1.05, vjust = 1.1,
             size = 3.4, fontface = "italic", lineheight = 0.9) +
    theme_bw(base_size = 13) +
    theme(panel.grid = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
          plot.title = element_text(hjust = 0.5, size = 13),
          plot.margin = margin(t = 10, r = 15, b = 10, l = 10),
          axis.text = element_text(color = "black"))
}


# 500 bp PROMOTER DIVERGENCE  --------------------------------------------

aligned_root_500 <- "/nesi/nobackup/ga02470/rnaseq_map/promoter_divergence/promoter_500bp/gblocks/"
qc_dir_500 <- "/nesi/nobackup/ga02470/rnaseq_map/promoter_divergence/promoter_500bp/qc"
out_dir_500 <- "/nesi/nobackup/ga02470/rnaseq_map/promoter_divergence/promoter_500bp/3_outputs_gblocks/"

dir.create(out_dir_500, showWarnings = FALSE, recursive = TRUE)


## 1. QC alignments before filtering ---------------------------------------

compute_qc_for_lineage_500 <- function(lineage) {
  aligned_dir <- file.path(aligned_root_500, lineage)
  files <- list.files(aligned_dir, pattern = "_promoter_gb\\.fas$", full.names = TRUE)
  message(glue("{lineage}: {length(files)} aligned pairs found"))
  
  # loops through each alignment
  map_dfr(seq_along(files), function(i) {
    f <- files[i]
    if (i %% 500 == 0) message(glue("  {i}/{length(files)}"))
    # extract OG ID
    og <- str_remove(basename(f), "_promoter_gb\\.fas$")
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

qc_table_500 <- read_tsv(file.path(out_dir_500, "promoter500bp_alignment_qc.tsv"), show_col_types = FALSE)
#qc_table_500 <- map_dfr(lineages, compute_qc_for_lineage_500)
qc_table_500
#write_tsv(qc_table_500, file.path(out_dir_500, "promoter500bp_alignment_qc.tsv"))

qc_table_500 %>%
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

# how much is ungapped
ggplot(qc_table_500, aes(x = coverage)) +
  geom_histogram(bins = 60) +
  facet_wrap(~Lineage) +
  labs(title = "Coverage - before filtering (500bp)") +
  theme_bw()
#ggsave(file.path(qc_dir_500, "qc_coverage_histogram.png"), width = 10, height = 8, dpi = 300)


# how similar/dissimilar are the two sequences
ggplot(qc_table_500, aes(x = pct_identity)) +
  geom_histogram(bins = 60) +
  facet_wrap(~Lineage) +
  labs(title = "Percent identity - before filtering (500bp)") +
  theme_bw()
#ggsave(file.path(qc_dir_500, "qc_pct_identity_histogram.png"), width = 10, height = 6, dpi = 300)


# how many are informative (ungapped, aligned) sites that can be used for divergence estimation 
ggplot(qc_table_500, aes(x = valid_sites)) +
  geom_histogram(bins = 60) +
  facet_wrap(~Lineage) +
  labs(title = "Valid sites - before filtering (500bp)") +
  theme_bw()
#ggsave(file.path(qc_dir_500, "qc_valid_sites_histogram.png"), width = 10, height = 6, dpi = 300)


## 2. QC after filtering --------------------------------------------

# Where does the retention curve bend - 200 bp is less conservative so I'll try that
retention_by_threshold <- tibble(threshold = seq(0, 500, by = 25)) %>%
  rowwise() %>%
  mutate(n_retained = sum(qc_table_500$valid_sites > threshold, na.rm = TRUE)) %>%
  ungroup()

ggplot(retention_by_threshold, aes(x = threshold, y = n_retained)) +
  geom_line() + geom_point() +
  labs(x = "valid_sites threshold", y = "N alignments retained",
       title = "Retention vs valid_sites threshold (500bp)") +
  theme_bw()

# Filtering for 200 bp 
VALID_SITES_MIN_500 <- 200

qc_table_filtered_500 <- qc_table_500 %>%
  filter(valid_sites > VALID_SITES_MIN_500, pct_identity > 70)

nrow(qc_table_filtered_500) #9739
nrow(qc_table_filtered_500) / nrow(qc_table_500) #~50% retained

qc_table_filtered_500 %>%
  group_by(Lineage) %>%
  summarise(n = n(), pct_retained = round(100*n/6528, 1))

qc_table_filtered_500 %>%
  group_by(Lineage) %>%
  summarise(
    n = n(),
    median_coverage = median(coverage, na.rm = TRUE),
    median_gap_prop = median(gap_proportion, na.rm = TRUE),
    median_valid_sites = median(valid_sites, na.rm = TRUE),
    median_pct_identity = median(pct_identity, na.rm = TRUE)
  )

ggplot(qc_table_filtered_500, aes(x = coverage)) +
  geom_histogram(bins = 60) +
  facet_wrap(~Lineage) +
  labs(title = "Coverage - after filtering (500bp)") +
  theme_bw()

ggplot(qc_table_filtered_500, aes(x = pct_identity)) +
  geom_histogram(bins = 60) +
  facet_wrap(~Lineage) +
  labs(title = "Percent identity - after filtering (500bp)") +
  theme_bw()

#ggsave(file.path(qc_dir_500, "filt_qc_pct_identity_histogram.png"), width = 10, height = 6, dpi = 300)

ggplot(qc_table_filtered_500, aes(x = valid_sites)) +
  geom_histogram(bins = 60) +
  facet_wrap(~Lineage) +
  labs(title = "Valid sites - after filtering (500bp)") +
  theme_bw()


## 3. Nucleotide distance -----------------------------------------------

compute_distances_for_lineage_500 <- function(lineage) {
  aligned_dir <- file.path(aligned_root_500, lineage)
  files <- list.files(aligned_dir, pattern = "_promoter_gb\\.fas$", full.names = TRUE)
  
  map_dfr(files, function(f) {
    og <- str_remove(basename(f), "_promoter_gb\\.fas$")
    aln <- tryCatch(read.dna(f, format = "fasta"), error = function(e) NULL)
    
    if (is.null(aln) || nrow(as.matrix(aln)) != 2) {
      return(tibble(OG = og, Lineage = lineage, p_distance = NA_real_,
                    jc69_distance = NA_real_, k80_distance = NA_real_))
    }
    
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
      k80_distance = get_dist("K80"),
      tn93_distance = get_dist("TN93")
    )
  })
}

promoter_divergence_500 <- map_dfr(lineages, compute_distances_for_lineage_500)
promoter_divergence_500


# Distance-value filter - 500bp
promoter_divergence_500 <- promoter_divergence_500 %>%
  mutate(
    passes_distance_qc = !is.na(tn93_distance) &
      tn93_distance > TN93_MIN &
      tn93_distance < TN93_MAX
  )

n_total_500  <- nrow(promoter_divergence_500)
n_passed_500 <- sum(promoter_divergence_500$passes_distance_qc)
message(glue("Distance QC (500bp): {n_passed_500}/{n_total_500} pass ({round(100*n_passed_500/n_total_500,1)}%)"))


# Combine alignment-quality QC and distance-value QC 
divergence_unfiltered_500 <- promoter_divergence_500

divergence_filtered_500 <- promoter_divergence_500 %>%
  filter(passes_distance_qc) %>%
  semi_join(qc_table_filtered_500, by = c("OG", "Lineage"))

nrow(divergence_filtered_500) #9634
nrow(divergence_filtered_500) / nrow(promoter_divergence_500) #~50%

divergence_filtered_500 %>%
  group_by(Lineage) %>%
  summarise(n = n(), pct_retained = round(100*n/6528, 1))

write_tsv(divergence_filtered_500, file.path(out_dir_500, "promoter_divergence_filtered.tsv"))



## 3b. discontinued - GTR+Gamma distance --------------------------------------------------------

# phangorn::dist.ml, alpha fixed at 0.5 applied to the Gblocks-trimmed 500bp promoter alignments 

compute_gtr_gamma_for_lineage_500 <- function(lineage) {
  aligned_dir <- file.path(aligned_root_500, lineage)
  files <- list.files(aligned_dir, pattern = "_promoter_gb\\.fas$", full.names = TRUE)
  
  map_dfr(files, function(f) {
    # extract file basename
    og <- str_remove(basename(f), "_promoter_gb\\.fas$")
    # read fasta sequences in the alignments
    aln <- tryCatch(read.dna(f, format = "fasta"), error = function(e) NULL)
    
    # check that alignment is not empty and that there's two orthologs aligned, or else return NA
    if (is.null(aln) || nrow(as.matrix(aln)) != 2) {
      return(tibble(OG = og, Lineage = lineage, gtr_gamma_distance = NA_real_))
    }
    
    # compute GTR-gamma distances
    gtr_gamma_dist <- tryCatch({
      # transforms DNA sequence into phyDat format
      phy_aln <- as.phyDat(aln, type = "DNA")
      # calculates distance using GTR substitution model
      # k=4 means it is approximated using 4 discrete rate categories based on how fast/slow they evolve
      # gamma shape parameter *which accounts for different substitution rates at different sites) is set to 0.5
      d <- dist.ml(phy_aln, model = "GTR", k = 4, shape = 0.5)
      # extract the distance between the first and second sequence
      as.matrix(d)[1, 2]
    }, error = function(e) NA_real_)
    
    tibble(OG = og, Lineage = lineage, gtr_gamma_distance = gtr_gamma_dist)
  })
}

promoter_gtr_gamma_500 <- map_dfr(lineages, compute_gtr_gamma_for_lineage_500)
promoter_gtr_gamma_500
# Shows all NAs........
#write_tsv(promoter_gtr_gamma_500, file.path(out_dir_500, "promoter_gtr_gamma_distances.tsv"))

## 4. Summary: unfiltered vs filtered k80_distance --------------------

divergence_unfiltered_500 %>%
  group_by(Lineage) %>%
  summarise(n = n(), median_p = median(p_distance, na.rm = TRUE),
            median_jc69 = median(jc69_distance, na.rm = TRUE),
            median_k80 = median(k80_distance, na.rm = TRUE), 
            max_p = max(p_distance, na.rm = TRUE))

ggplot(divergence_unfiltered_500, aes(x = k80_distance)) +
  geom_histogram(bins = 60) +
  geom_vline(xintercept = K80_MAX, linetype = "dashed", color = "red") +
  facet_wrap(~Lineage) +
  labs(title = "k80-distance - unfiltered (500bp)") +
  theme_bw()

#ggsave(file.path(out_dir_500, "k80_distance_unfiltered.png"), width = 10, height = 4, dpi = 300)

divergence_filtered_500 %>%
  group_by(Lineage) %>%
  summarise(n = n(), median_p = median(p_distance, na.rm = TRUE),
            median_jc69 = median(jc69_distance, na.rm = TRUE),
            median_k80 = median(k80_distance, na.rm = TRUE), 
            median_t93 = median(tn93_distance, na.rm = TRUE), 
            max_p = max(p_distance, na.rm = TRUE))

ggplot(divergence_filtered_500, aes(x = tn93_distance)) +
  geom_histogram(bins = 60) +
  facet_wrap(~Lineage) +
  labs(title = "t93-distance - filtered (500bp)") +
  theme_bw()

#ggsave(file.path(out_dir_500, "t93_distance_filtered.png"), width = 10, height = 4, dpi = 300)


# Combine unfiltered and filtered distances

divergence_unfiltered_500 <- divergence_unfiltered_500 %>% mutate(dataset = "Unfiltered")
divergence_filtered_500   <- divergence_filtered_500   %>% mutate(dataset = "Filtered")

divergence_combined_500 <- bind_rows(divergence_unfiltered_500, divergence_filtered_500) %>%
  mutate(dataset = factor(dataset, levels = c("Unfiltered", "Filtered")))

divergence_combined_500$dataset %>% table()


## 5. Merge with HEB results ---------------------------------------------

merged_500 <- divergence_combined_500 %>%
  inner_join(heb_raw, by = c("OG", "Lineage"), relationship = "many-to-many") %>%
  mutate(
    abs_lfc = abs(log2FoldChange),
    sig = !is.na(padj) & padj <= 0.05,
    heb_category = if_else(sig, "Biased", "Unbiased") %>%
      factor(levels = c("Unbiased", "Biased"))
  )

message(glue("Merged dataset (500bp): {nrow(merged_500)} rows across Unfiltered + Filtered"))


## 6. Correlation tests ------------------------------------------------------

cor_by_group_500 <- merged_500 %>%
  filter(!is.na(tn93_distance), !is.na(abs_lfc)) %>%
  group_by(dataset, Lineage, Population, Tissue) %>%
  summarise(
    rho = suppressWarnings(cor.test(abs_lfc, tn93_distance, method = "spearman"))$estimate,
    p   = suppressWarnings(cor.test(abs_lfc, tn93_distance, method = "spearman"))$p.value,
    n   = n(),
    .groups = "drop"
  ) %>%
  group_by(dataset) %>%
  mutate(p_adj = p.adjust(p, method = "BH")) %>%
  ungroup()

print(cor_by_group_500)
write_tsv(cor_by_group_500, file.path(out_dir_500, "correlation_by_dataset_population_tissue.tsv"))


wilcox_by_group_500 <- merged_500 %>%
  filter(!is.na(tn93_distance)) %>%
  group_by(dataset, Lineage, Population, Tissue) %>%
  mutate(heb_cat_clean = droplevels(heb_category)) %>%
  summarise(
    n_categories = length(table(heb_cat_clean)[table(heb_cat_clean) > 0]),
    wilcox_p = if (n_categories >= 2) {
      tryCatch(wilcox.test(tn93_distance ~ heb_cat_clean)$p.value, error = function(e) NA_real_)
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

print(wilcox_by_group_500)
#write_tsv(wilcox_by_group_500, file.path(out_dir_500, "wilcoxon_by_dataset_population_tissue.tsv"))


## 7. Plots --------------------------------------------------------------------

# Scatter plot: all genes
og_groups_500 <- merged_500 %>% distinct(dataset, Population, Tissue) %>% arrange(dataset, Population, Tissue)

divergence_lfc_plots_500 <- pmap(og_groups_500, function(dataset, Population, Tissue) {
  df_sub <- merged_500 %>% filter(dataset == !!dataset, Population == !!Population, Tissue == !!Tissue)
  stats_row <- cor_by_group_500 %>% filter(dataset == !!dataset, Population == !!Population, Tissue == !!Tissue)
  plot_divergence_vs_lfc(df_sub, stats_row, panel_title = glue("{dataset}: {Population} ({Tissue})"))
})
names(divergence_lfc_plots_500) <- glue("{og_groups_500$dataset}_{og_groups_500$Population}_{og_groups_500$Tissue}")

for (ds in c("Unfiltered", "Filtered")) {
  ds_plots <- divergence_lfc_plots_500[str_detect(names(divergence_lfc_plots_500), paste0("^", ds, "_"))]
  fig <- wrap_plots(ds_plots, ncol = 2) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
  ggsave(file.path(out_dir_500, glue("promoter_divergence_vs_LFC_{ds}_all_panels.png")), fig, width = 12, height = 14, dpi = 300)
}


# Bar plot: promoter divergence vs HEB category 

DATASET_TO_PLOT_500 <- "Filtered"

plot_data_500 <- merged_500 %>%
  filter(dataset == DATASET_TO_PLOT_500, !is.na(tn93_distance)) %>%
  mutate(heb_category = droplevels(heb_category))

summary_all_500 <- plot_data_500 %>%
  group_by(Population, Tissue, heb_category) %>%
  summarise(
    mean_val = mean(tn93_distance),
    median_val = median(tn93_distance),
    se_val = sd(tn93_distance) / sqrt(n()),
    n = n(),
    .groups = "drop"
  )

wilcox_labels_500 <- wilcox_by_group_500 %>%
  filter(dataset == DATASET_TO_PLOT_500) %>%
  mutate(p_label = glue("P = {map_chr(wilcox_p_adj, format_pval_full)}"))

plot_mean_bar_by_tissue_500 <- function(tissue_name) {
  df_sub <- summary_all_500 %>% filter(Tissue == tissue_name)
  p_labs <- wilcox_labels_500 %>% filter(Tissue == tissue_name)
  
  y_max <- max(df_sub$mean_val + df_sub$se_val, na.rm = TRUE)
  y_upper <- ceiling((y_max * 1.3) / 0.05) * 0.05
  
  ggplot(df_sub, aes(x = Population, y = mean_val, fill = heb_category)) +
    geom_col(position = position_dodge(width = 0.7), width = 0.6, color = "black", linewidth = 0.4) +
    geom_errorbar(aes(ymin = mean_val - se_val, ymax = mean_val + se_val),
                  position = position_dodge(width = 0.7), width = 0.15, linewidth = 0.5) +
    geom_point(aes(y = median_val, group = heb_category), position = position_dodge(width = 0.7),
               shape = 23, size = 2, fill = "white", color = "black", stroke = 0.5) +
    geom_text(aes(y = mean_val + se_val, label = paste0("n=", n)),
              position = position_dodge(width = 0.7), vjust = -0.6, size = 2.2) +
    geom_text(data = p_labs, aes(x = Population, y = y_max * 1.25, label = p_label),
              inherit.aes = FALSE, size = 2.4, fontface = "italic") +
    scale_fill_manual(values = c("Unbiased" = "grey80", "Biased" = "#4472C4"), name = "Gene category") +
    scale_y_continuous(breaks = seq(0, y_upper, by = 0.05), limits = c(0, y_upper), expand = expansion(mult = c(0, 0.02))) +
    labs(x = NULL, y = "promoter TN93 distance",
         title = glue("Promoter divergence vs HEB category - {tissue_name} ({DATASET_TO_PLOT_500} - min 70 pct_identity & 200 valid_sites, 500bp promoter)")) +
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

mean_bar_legs_500  <- plot_mean_bar_by_tissue_500("legs")
mean_bar_ovary_500 <- plot_mean_bar_by_tissue_500("ovary")

ggsave(file.path(out_dir_500, glue("promoter_divergence_bar_mean_legs_{DATASET_TO_PLOT_500}.png")), mean_bar_legs_500, width = 9, height = 6, dpi = 300)
ggsave(file.path(out_dir_500, glue("promoter_divergence_bar_mean_ovary_{DATASET_TO_PLOT_500}.png")), mean_bar_ovary_500, width = 9, height = 6, dpi = 300)

# Bar plot: all 4 bars per population (Legs-Unbiased, Legs-Biased, Ovary-Unbiased, Ovary-Biased)

summary_all_500_combined <- plot_data_500 %>%
  group_by(Population, Tissue, heb_category) %>%
  summarise(
    mean_val = mean(tn93_distance),
    median_val = median(tn93_distance),
    se_val = sd(tn93_distance) / sqrt(n()),
    n = n(),
    .groups = "drop"
  ) %>%
  mutate(group_label = interaction(Tissue, heb_category, sep = " - "),
         group_label = factor(group_label,
                              levels = c("legs - Unbiased", "legs - Biased",
                                         "ovary - Unbiased", "ovary - Biased")))

dodge_pos_500 <- position_dodge(width = 0.8)

# Compute label positions: legs pair sits left-of-center, ovary pair sits right-of-center
# within each Population's 4-bar dodge group
pop_levels <- levels(factor(summary_all_500_combined$Population))

wilcox_labels_500_combined <- wilcox_by_group_500 %>%
  filter(dataset == DATASET_TO_PLOT_500) %>%
  mutate(
    p_label = glue("P={map_chr(wilcox_p_adj, format_pval_full)}"),
    x_pos = as.numeric(factor(Population, levels = pop_levels)) +
      if_else(Tissue == "legs", -0.2, 0.2)
  )

# y position: just above the taller bar+SE in that Population x Tissue pair
label_y_500_combined <- summary_all_500_combined %>%
  group_by(Population, Tissue) %>%
  summarise(y_pos = max(mean_val + se_val, na.rm = TRUE) * 1.12, .groups = "drop")

wilcox_labels_500_combined <- wilcox_labels_500_combined %>%
  left_join(label_y_500_combined, by = c("Population", "Tissue"))

y_max_500_combined <- max(summary_all_500_combined$mean_val + summary_all_500_combined$se_val, na.rm = TRUE)
y_upper_500_combined <- y_max_500_combined * 1.35

bar_500_combined <- ggplot(summary_all_500_combined, aes(x = Population, y = mean_val, fill = group_label, group = group_label)) +
  geom_col(position = dodge_pos_500, width = 0.7, color = "black", linewidth = 0.4) +
  geom_errorbar(aes(ymin = mean_val - se_val, ymax = mean_val + se_val),
                position = dodge_pos_500, width = 0.15, linewidth = 0.5) +
  geom_point(aes(y = median_val), position = dodge_pos_500,
             shape = 23, size = 1.8, fill = "white", color = "black", stroke = 0.5) +
  geom_text(aes(y = mean_val + se_val, label = paste0("n=", n)),
            position = dodge_pos_500, vjust = -0.6, size = 2) +
  geom_text(data = wilcox_labels_500_combined, aes(x = x_pos, y = y_pos, label = p_label),
            inherit.aes = FALSE, size = 2.2, fontface = "italic") +
  scale_fill_manual(values = c(
    "legs - Unbiased"  = "grey85",
    "legs - Biased"    = "#4472C4",
    "ovary - Unbiased" = "grey60",
    "ovary - Biased"   = "#B0413E"
  ), name = "Tissue - Category") +
  scale_y_continuous(limits = c(0, y_upper_500_combined),
                     breaks = seq(0, y_upper_500_combined, by = 0.01),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "promoter TN93 distance",
       title = glue("Promoter divergence vs HEB category, all groups ({DATASET_TO_PLOT_500} - min 70 pct_identity & 200 valid_sites, 500bp promoter)")) +
  theme_bw(base_size = 10) +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
        plot.title = element_text(hjust = 0.5, size = 10),
        axis.text = element_text(color = "black", size = 9),
        axis.title = element_text(size = 10),
        legend.position = "right",
        legend.text = element_text(size = 8),
        legend.title = element_text(size = 8))

bar_500_combined

ggsave(file.path(out_dir_500, glue("promoter_divergence_bar_combined_{DATASET_TO_PLOT_500}.png")), bar_500_combined, width = 12, height = 7, dpi = 300)



# Plot: promoter divergence vs |HEB|, HEB genes only, with n (500bp)
# x = abs_lfc, y = tn93_distance
# restricted to Biased (significant HEB) genes only
# each panel annotated with rho, P(BH), and n

plot_hebonly_500 <- function(df, stats_row, panel_title = NULL) {
  df <- df %>% filter(!is.na(tn93_distance), !is.na(abs_lfc), heb_category == "Biased")
  
  label_text <- glue("\u03C1 = {round(stats_row$rho, 3)}\nP(BH) = {format_pval_full(stats_row$p_adj)}\nn = {stats_row$n}")
  
  ggplot(df, aes(x = abs_lfc, y = tn93_distance)) +
    geom_point(color = "#4472C4", size = 1, alpha = 0.5) +
    geom_smooth(method = "lm", color = "#B0413E", se = TRUE, linewidth = 0.7) +
    scale_y_continuous(expand = expansion(mult = c(0.03, 0.12))) +
    scale_x_continuous(expand = expansion(mult = c(0.02, 0.05))) +
    labs(x = "|log2 fold change| (A vs B)", y = "promoter TN93 distance", title = panel_title) +
    annotate("text", x = Inf, y = Inf, label = label_text, hjust = 1.05, vjust = 1.1,
             size = 3.4, fontface = "italic", lineheight = 0.9) +
    theme_bw(base_size = 13) +
    theme(panel.grid = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
          plot.title = element_text(hjust = 0.5, size = 13),
          plot.margin = margin(t = 10, r = 15, b = 10, l = 10),
          axis.text = element_text(color = "black"))
}

cor_by_group_hebonly_500 <- merged_500 %>%
  filter(!is.na(tn93_distance), !is.na(abs_lfc), heb_category == "Biased") %>%
  group_by(dataset, Lineage, Population, Tissue) %>%
  summarise(
    rho = suppressWarnings(cor.test(abs_lfc, tn93_distance, method = "spearman"))$estimate,
    p   = suppressWarnings(cor.test(abs_lfc, tn93_distance, method = "spearman"))$p.value,
    n   = n(),
    .groups = "drop"
  ) %>%
  group_by(dataset) %>%
  mutate(p_adj = p.adjust(p, method = "BH")) %>%
  ungroup()

print(cor_by_group_hebonly_500)
#write_tsv(cor_by_group_hebonly_500, file.path(out_dir_500, "correlation_HEBonly_by_dataset_population_tissue.tsv"))

hebonly_plots_500 <- pmap(og_groups_500, function(dataset, Population, Tissue) {
  df_sub <- merged_500 %>% filter(dataset == !!dataset, Population == !!Population, Tissue == !!Tissue)
  stats_row <- cor_by_group_hebonly_500 %>% filter(dataset == !!dataset, Population == !!Population, Tissue == !!Tissue)
  plot_hebonly_500(df_sub, stats_row, panel_title = glue("{dataset}: {Population} ({Tissue})"))
})

names(hebonly_plots_500) <- glue("{og_groups_500$dataset}_{og_groups_500$Population}_{og_groups_500$Tissue}")

for (ds in c("Unfiltered", "Filtered")) {
  ds_plots <- hebonly_plots_500[str_detect(names(hebonly_plots_500), paste0("^", ds, "_"))]
  fig <- wrap_plots(ds_plots, ncol = 2)
  ggsave(file.path(out_dir_500, glue("promoter_divergence_vs_HEBonly_{ds}_all_panels.png")), fig, width = 12, height = 14, dpi = 300)
}


# 1000 bp PROMOTER DIVERGENCE -------------------------------------------------

aligned_root_1000 <- "/nesi/nobackup/ga02470/rnaseq_map/promoter_divergence/promoter_1000bp/gblocks/"
qc_dir_1000 <- "/nesi/nobackup/ga02470/rnaseq_map/promoter_divergence/promoter_1000bp/qc"
out_dir_1000 <- "/nesi/nobackup/ga02470/rnaseq_map/promoter_divergence/promoter_1000bp/3_outputs_gblocks/"

dir.create(out_dir_1000, showWarnings = FALSE, recursive = TRUE)


## 1. QC alignments before filtering ---------------------------------------

compute_qc_for_lineage_1000 <- function(lineage) {
  aligned_dir <- file.path(aligned_root_1000, lineage)
  files <- list.files(aligned_dir, pattern = "_promoter_gb\\.fas$", full.names = TRUE)
  message(glue("{lineage}: {length(files)} aligned pairs found"))
  
  # loops through each alignment
  map_dfr(seq_along(files), function(i) {
    f <- files[i]
    if (i %% 500 == 0) message(glue("  {i}/{length(files)}"))
    # extract OG ID
    og <- str_remove(basename(f), "_promoter_gb\\.fas$")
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

qc_table_1000 <- map_dfr(lineages, compute_qc_for_lineage_1000)
qc_table_1000
#write_tsv(qc_table_1000, file.path(out_dir_1000, "promoter1000bp_alignment_qc.tsv"))

qc_table_1000 %>%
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

# how much is ungapped
ggplot(qc_table_1000, aes(x = coverage)) +
  geom_histogram(bins = 60) +
  facet_wrap(~Lineage) +
  labs(title = "Coverage - before filtering (1000bp)") +
  theme_bw()
#ggsave(file.path(qc_dir_1000, "qc_coverage_histogram.png"), width = 10, height = 8, dpi = 300)


# how similar/dissimilar are the two sequences
ggplot(qc_table_1000, aes(x = pct_identity)) +
  geom_histogram(bins = 60) +
  facet_wrap(~Lineage) +
  labs(title = "Percent identity - before filtering (1000bp)") +
  theme_bw()
#ggsave(file.path(qc_dir_1000, "qc_pct_identity_histogram.png"), width = 10, height = 6, dpi = 300)


# how many are informative (ungapped, aligned) sites that can be used for divergence estimation 
ggplot(qc_table_1000, aes(x = valid_sites)) +
  geom_histogram(bins = 60) +
  facet_wrap(~Lineage) +
  labs(title = "Valid sites - before filtering (1000bp)") +
  theme_bw()
#ggsave(file.path(qc_dir_1000, "qc_valid_sites_histogram.png"), width = 10, height = 6, dpi = 300)


## 2. QC after filtering --------------------------------------------

# Where does the retention curve bend - inspect this plot and set VALID_SITES_MIN_1000 manually below
retention_by_threshold_1000 <- tibble(threshold = seq(0, 1000, by = 25)) %>%
  rowwise() %>%
  mutate(n_retained = sum(qc_table_1000$valid_sites > threshold, na.rm = TRUE)) %>%
  ungroup()

ggplot(retention_by_threshold_1000, aes(x = threshold, y = n_retained)) +
  geom_line() + geom_point() +
  labs(x = "valid_sites threshold", y = "N alignments retained",
       title = "Retention vs valid_sites threshold (1000bp)") +
  theme_bw()

# Set based on the retention curve above
VALID_SITES_MIN_1000 <- 500

qc_table_filtered_1000 <- qc_table_1000 %>%
  filter(valid_sites > VALID_SITES_MIN_1000, pct_identity > 70) 

nrow(qc_table_filtered_1000) #8758
nrow(qc_table_filtered_1000) / nrow(qc_table_1000) #~45%

qc_table_filtered_1000 %>%
  group_by(Lineage) %>%
  summarise(n = n(), pct_retained = round(100*n/6528, 1))

qc_table_filtered_1000 %>%
  group_by(Lineage) %>%
  summarise(
    n = n(),
    median_coverage = median(coverage, na.rm = TRUE),
    median_gap_prop = median(gap_proportion, na.rm = TRUE),
    median_valid_sites = median(valid_sites, na.rm = TRUE),
    median_pct_identity = median(pct_identity, na.rm = TRUE)
  )

ggplot(qc_table_filtered_1000, aes(x = coverage)) +
  geom_histogram(bins = 60) +
  facet_wrap(~Lineage) +
  labs(title = "Coverage - after filtering (1000bp)") +
  theme_bw()

ggplot(qc_table_filtered_1000, aes(x = pct_identity)) +
  geom_histogram(bins = 60) +
  facet_wrap(~Lineage) +
  labs(title = "Percent identity - after filtering (1000bp)") +
  theme_bw()

#ggsave(file.path(qc_dir_1000, "filt_qc_pct_identity_histogram.png"), width = 10, height = 6, dpi = 300)

ggplot(qc_table_filtered_1000, aes(x = valid_sites)) +
  geom_histogram(bins = 60) +
  facet_wrap(~Lineage) +
  labs(title = "Valid sites - after filtering (1000bp)") +
  theme_bw()


## 3. Nucleotide distance -----------------------------------------------

compute_distances_for_lineage_1000 <- function(lineage) {
  aligned_dir <- file.path(aligned_root_1000, lineage)
  files <- list.files(aligned_dir, pattern = "_promoter_gb\\.fas$", full.names = TRUE)
  
  map_dfr(files, function(f) {
    og <- str_remove(basename(f), "_promoter_gb\\.fas$")
    aln <- tryCatch(read.dna(f, format = "fasta"), error = function(e) NULL)
    
    if (is.null(aln) || nrow(as.matrix(aln)) != 2) {
      return(tibble(OG = og, Lineage = lineage, p_distance = NA_real_,
                    jc69_distance = NA_real_, k80_distance = NA_real_))
    }
    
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
      k80_distance = get_dist("K80"),
      tn93_distance = get_dist("TN93")
    )
  })
}

promoter_divergence_1000 <- map_dfr(lineages, compute_distances_for_lineage_1000)
promoter_divergence_1000


# Distance-value filter - 1000bp
promoter_divergence_1000 <- promoter_divergence_1000 %>%
  mutate(
    passes_distance_qc = !is.na(tn93_distance) &
      tn93_distance > TN93_MIN &
      tn93_distance < TN93_MAX
  )

n_total_1000  <- nrow(promoter_divergence_1000)
n_passed_1000 <- sum(promoter_divergence_1000$passes_distance_qc)
message(glue("Distance QC (1000bp): {n_passed_1000}/{n_total_1000} pass ({round(100*n_passed_1000/n_total_1000,1)}%)"))


# Combine alignment-quality QC and distance-value QC 
divergence_filtered_1000 <- promoter_divergence_1000 %>%
  filter(passes_distance_qc) %>%
  semi_join(qc_table_filtered_1000, by = c("OG", "Lineage"))

nrow(divergence_filtered_1000) #8719
nrow(divergence_filtered_1000) / nrow(promoter_divergence_1000) # ~45%

divergence_filtered_1000 %>%
  group_by(Lineage) %>%
  summarise(n = n(), pct_retained = round(100*n/6528, 1))

write_tsv(divergence_filtered_1000, file.path(out_dir_1000, "promoter_divergence_filtered.tsv"))


## 4. Summary: filtered tn93_distance --------------------

divergence_filtered_1000 %>%
  group_by(Lineage) %>%
  summarise(n = n(), median_p = median(p_distance, na.rm = TRUE),
            median_jc69 = median(jc69_distance, na.rm = TRUE),
            median_k80 = median(k80_distance, na.rm = TRUE), 
            median_t93 = median(tn93_distance, na.rm = TRUE), 
            max_p = max(p_distance, na.rm = TRUE))

ggplot(divergence_filtered_1000, aes(x = tn93_distance)) +
  geom_histogram(bins = 60) +
  facet_wrap(~Lineage) +
  labs(title = "t93-distance - filtered (1000bp)") +
  theme_bw()

#ggsave(file.path(out_dir_1000, "t93_distance_filtered.png"), width = 10, height = 4, dpi = 300)


## 5. Merge with HEB results ---------------------------------------------

merged_1000 <- divergence_filtered_1000 %>%
  inner_join(heb_raw, by = c("OG", "Lineage"), relationship = "many-to-many") %>%
  mutate(
    abs_lfc = abs(log2FoldChange),
    sig = !is.na(padj) & padj <= 0.05,
    heb_category = if_else(sig, "Biased", "Unbiased") %>%
      factor(levels = c("Unbiased", "Biased"))
  )

message(glue("Merged dataset (1000bp): {nrow(merged_1000)} rows"))


## 6. Correlation tests ------------------------------------------------------

cor_by_group_1000 <- merged_1000 %>%
  filter(!is.na(tn93_distance), !is.na(abs_lfc)) %>%
  group_by(Lineage, Population, Tissue) %>%
  summarise(
    rho = suppressWarnings(cor.test(abs_lfc, tn93_distance, method = "spearman"))$estimate,
    p   = suppressWarnings(cor.test(abs_lfc, tn93_distance, method = "spearman"))$p.value,
    n   = n(),
    .groups = "drop"
  ) %>%
  mutate(p_adj = p.adjust(p, method = "BH"))

print(cor_by_group_1000)
write_tsv(cor_by_group_1000, file.path(out_dir_1000, "correlation_by_population_tissue.tsv"))


wilcox_by_group_1000 <- merged_1000 %>%
  filter(!is.na(tn93_distance)) %>%
  group_by(Lineage, Population, Tissue) %>%
  mutate(heb_cat_clean = droplevels(heb_category)) %>%
  summarise(
    n_categories = length(table(heb_cat_clean)[table(heb_cat_clean) > 0]),
    wilcox_p = if (n_categories >= 2) {
      tryCatch(wilcox.test(tn93_distance ~ heb_cat_clean)$p.value, error = function(e) NA_real_)
    } else {
      NA_real_
    },
    n_unbiased = sum(heb_cat_clean == "Unbiased"),
    n_biased   = sum(heb_cat_clean == "Biased"),
    .groups = "drop"
  ) %>%
  mutate(wilcox_p_adj = p.adjust(wilcox_p, method = "BH"))

print(wilcox_by_group_1000)
#write_tsv(wilcox_by_group_1000, file.path(out_dir_1000, "wilcoxon_by_population_tissue.tsv"))


## 7. Plots --------------------------------------------------------------------

# Scatter plot: all genes
og_groups_1000 <- merged_1000 %>% distinct(Population, Tissue) %>% arrange(Population, Tissue)

divergence_lfc_plots_1000 <- pmap(og_groups_1000, function(Population, Tissue) {
  df_sub <- merged_1000 %>% filter(Population == !!Population, Tissue == !!Tissue)
  stats_row <- cor_by_group_1000 %>% filter(Population == !!Population, Tissue == !!Tissue)
  plot_divergence_vs_lfc(df_sub, stats_row, panel_title = glue("{Population} ({Tissue})"))
})
names(divergence_lfc_plots_1000) <- glue("{og_groups_1000$Population}_{og_groups_1000$Tissue}")

fig_1000 <- wrap_plots(divergence_lfc_plots_1000, ncol = 2) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
fig_1000

ggsave(file.path(out_dir_1000, "promoter_divergence_vs_LFC_Filtered_all_panels.png"), fig_1000, width = 12, height = 14, dpi = 300)


# Bar plot: promoter divergence vs HEB category 

plot_data_1000 <- merged_1000 %>%
  filter(!is.na(tn93_distance)) %>%
  mutate(heb_category = droplevels(heb_category))

summary_all_1000 <- plot_data_1000 %>%
  group_by(Population, Tissue, heb_category) %>%
  summarise(
    mean_val = mean(tn93_distance),
    median_val = median(tn93_distance),
    se_val = sd(tn93_distance) / sqrt(n()),
    n = n(),
    .groups = "drop"
  )

wilcox_labels_1000 <- wilcox_by_group_1000 %>%
  mutate(p_label = glue("P = {map_chr(wilcox_p_adj, format_pval_full)}"))

plot_mean_bar_by_tissue_1000 <- function(tissue_name) {
  df_sub <- summary_all_1000 %>% filter(Tissue == tissue_name)
  p_labs <- wilcox_labels_1000 %>% filter(Tissue == tissue_name)
  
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
    scale_y_continuous(breaks = seq(0, y_upper, by = 0.01), limits = c(0, y_upper), expand = expansion(mult = c(0, 0.02))) +
    labs(x = NULL, y = "promoter TN93 distance",
         title = glue("Promoter divergence vs HEB category - {tissue_name} (Filtered, 1000bp promoter)")) +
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

mean_bar_legs_1000  <- plot_mean_bar_by_tissue_1000("legs")
mean_bar_ovary_1000 <- plot_mean_bar_by_tissue_1000("ovary")

ggsave(file.path(out_dir_1000, "promoter_divergence_bar_mean_legs_Filtered.png"), mean_bar_legs_1000, width = 9, height = 6, dpi = 300)
ggsave(file.path(out_dir_1000, "promoter_divergence_bar_mean_ovary_Filtered.png"), mean_bar_ovary_1000, width = 9, height = 6, dpi = 300)

# Bar plot: all 4 bars per population (Legs-Unbiased, Legs-Biased, Ovary-Unbiased, Ovary-Biased)

summary_all_1000_combined <- plot_data_1000 %>%
  group_by(Population, Tissue, heb_category) %>%
  summarise(
    mean_val = mean(tn93_distance),
    median_val = median(tn93_distance),
    se_val = sd(tn93_distance) / sqrt(n()),
    n = n(),
    .groups = "drop"
  ) %>%
  mutate(group_label = interaction(Tissue, heb_category, sep = " - "),
         group_label = factor(group_label,
                              levels = c("legs - Unbiased", "legs - Biased",
                                         "ovary - Unbiased", "ovary - Biased")))

dodge_pos_1000 <- position_dodge(width = 0.8)

pop_levels_1000 <- levels(factor(summary_all_1000_combined$Population))

wilcox_labels_1000_combined <- wilcox_by_group_1000 %>%
  mutate(
    p_label = glue("P={map_chr(wilcox_p_adj, format_pval_full)}"),
    x_pos = as.numeric(factor(Population, levels = pop_levels_1000)) +
      if_else(Tissue == "legs", -0.2, 0.2)
  )

label_y_1000_combined <- summary_all_1000_combined %>%
  group_by(Population, Tissue) %>%
  summarise(y_pos = max(mean_val + se_val, na.rm = TRUE) * 1.12, .groups = "drop")

wilcox_labels_1000_combined <- wilcox_labels_1000_combined %>%
  left_join(label_y_1000_combined, by = c("Population", "Tissue"))

y_max_1000_combined <- max(summary_all_1000_combined$mean_val + summary_all_1000_combined$se_val, na.rm = TRUE)
y_upper_1000_combined <- y_max_1000_combined * 1.35

bar_1000_combined <- ggplot(summary_all_1000_combined, aes(x = Population, y = mean_val, fill = group_label, group = group_label)) +
  geom_col(position = dodge_pos_1000, width = 0.7, color = "black", linewidth = 0.4) +
  geom_errorbar(aes(ymin = mean_val - se_val, ymax = mean_val + se_val),
                position = dodge_pos_1000, width = 0.15, linewidth = 0.5) +
  geom_point(aes(y = median_val), position = dodge_pos_1000,
             shape = 23, size = 1.8, fill = "white", color = "black", stroke = 0.5) +
  geom_text(aes(y = mean_val + se_val, label = paste0("n=", n)),
            position = dodge_pos_1000, vjust = -0.6, size = 2) +
  geom_text(data = wilcox_labels_1000_combined, aes(x = x_pos, y = y_pos, label = p_label),
            inherit.aes = FALSE, size = 2.2, fontface = "italic") +
  scale_fill_manual(values = c(
    "legs - Unbiased"  = "grey85",
    "legs - Biased"    = "#4472C4",
    "ovary - Unbiased" = "grey60",
    "ovary - Biased"   = "#B0413E"
  ), name = "Tissue - Category") +
  scale_y_continuous(limits = c(0, y_upper_1000_combined),
                     breaks = seq(0, y_upper_1000_combined, by = 0.01),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "promoter TN93 distance",
       title = "Promoter divergence vs HEB category, all groups (Filtered, 1000bp promoter)") +
  theme_bw(base_size = 10) +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
        plot.title = element_text(hjust = 0.5, size = 10),
        axis.text = element_text(color = "black", size = 9),
        axis.title = element_text(size = 10),
        legend.position = "right",
        legend.text = element_text(size = 8),
        legend.title = element_text(size = 8))

bar_1000_combined

ggsave(file.path(out_dir_1000, "promoter_divergence_bar_combined_Filtered.png"), bar_1000_combined, width = 12, height = 7, dpi = 300)


# Plot: promoter divergence vs |HEB|, HEB genes only, with n (1000bp)
# x = abs_lfc, y = tn93_distance
# restricted to Biased (significant HEB) genes only
# each panel annotated with rho, P(BH), and n

plot_hebonly_1000 <- function(df, stats_row, panel_title = NULL) {
  df <- df %>% filter(!is.na(tn93_distance), !is.na(abs_lfc), heb_category == "Biased")
  
  label_text <- glue("\u03C1 = {round(stats_row$rho, 3)}\nP(BH) = {format_pval_full(stats_row$p_adj)}\nn = {stats_row$n}")
  
  ggplot(df, aes(x = abs_lfc, y = tn93_distance)) +
    geom_point(color = "#4472C4", size = 1, alpha = 0.5) +
    geom_smooth(method = "lm", color = "#B0413E", se = TRUE, linewidth = 0.7) +
    scale_y_continuous(expand = expansion(mult = c(0.03, 0.12))) +
    scale_x_continuous(expand = expansion(mult = c(0.02, 0.05))) +
    labs(x = "|log2 fold change| (A vs B)", y = "promoter TN93 distance", title = panel_title) +
    annotate("text", x = Inf, y = Inf, label = label_text, hjust = 1.05, vjust = 1.1,
             size = 3.4, fontface = "italic", lineheight = 0.9) +
    theme_bw(base_size = 13) +
    theme(panel.grid = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
          plot.title = element_text(hjust = 0.5, size = 13),
          plot.margin = margin(t = 10, r = 15, b = 10, l = 10),
          axis.text = element_text(color = "black"))
}

cor_by_group_hebonly_1000 <- merged_1000 %>%
  filter(!is.na(tn93_distance), !is.na(abs_lfc), heb_category == "Biased") %>%
  group_by(Lineage, Population, Tissue) %>%
  summarise(
    rho = suppressWarnings(cor.test(abs_lfc, tn93_distance, method = "spearman"))$estimate,
    p   = suppressWarnings(cor.test(abs_lfc, tn93_distance, method = "spearman"))$p.value,
    n   = n(),
    .groups = "drop"
  ) %>%
  mutate(p_adj = p.adjust(p, method = "BH"))

print(cor_by_group_hebonly_1000)
#write_tsv(cor_by_group_hebonly_1000, file.path(out_dir_1000, "correlation_HEBonly_by_population_tissue.tsv"))

hebonly_plots_1000 <- pmap(og_groups_1000, function(Population, Tissue) {
  df_sub <- merged_1000 %>% filter(Population == !!Population, Tissue == !!Tissue)
  stats_row <- cor_by_group_hebonly_1000 %>% filter(Population == !!Population, Tissue == !!Tissue)
  plot_hebonly_1000(df_sub, stats_row, panel_title = glue("{Population} ({Tissue})"))
})

names(hebonly_plots_1000) <- glue("{og_groups_1000$Population}_{og_groups_1000$Tissue}")

fig_hebonly_1000 <- wrap_plots(hebonly_plots_1000, ncol = 2)
ggsave(file.path(out_dir_1000, "promoter_divergence_vs_HEBonly_Filtered_all_panels.png"), fig_hebonly_1000, width = 12, height = 14, dpi = 300)




# 2000 bp PROMOTER DIVERGENCE -------------------------------------------------

aligned_root_2000 <- "/nesi/nobackup/ga02470/rnaseq_map/promoter_divergence/promoter_2000bp/gblocks/"
qc_dir_2000 <- "/nesi/nobackup/ga02470/rnaseq_map/promoter_divergence/promoter_2000bp/qc"
out_dir_2000 <- "/nesi/nobackup/ga02470/rnaseq_map/promoter_divergence/promoter_2000bp/3_outputs_gblocks/"

dir.create(out_dir_2000, showWarnings = FALSE, recursive = TRUE)


## 1. QC alignments before filtering ---------------------------------------

compute_qc_for_lineage_2000 <- function(lineage) {
  aligned_dir <- file.path(aligned_root_2000, lineage)
  files <- list.files(aligned_dir, pattern = "_promoter_gb\\.fas$", full.names = TRUE)
  message(glue("{lineage}: {length(files)} aligned pairs found"))
  
  # loops through each alignment
  map_dfr(seq_along(files), function(i) {
    f <- files[i]
    if (i %% 500 == 0) message(glue("  {i}/{length(files)}"))
    # extract OG ID
    og <- str_remove(basename(f), "_promoter_gb\\.fas$")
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

qc_table_2000 <- map_dfr(lineages, compute_qc_for_lineage_2000)
qc_table_2000
#write_tsv(qc_table_2000, file.path(out_dir_2000, "promoter2000bp_alignment_qc.tsv"))

qc_table_2000 %>%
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

# how much is ungapped
ggplot(qc_table_2000, aes(x = coverage)) +
  geom_histogram(bins = 60) +
  facet_wrap(~Lineage) +
  labs(title = "Coverage - before filtering (2000bp)") +
  theme_bw()
#ggsave(file.path(qc_dir_2000, "qc_coverage_histogram.png"), width = 10, height = 8, dpi = 300)


# how similar/dissimilar are the two sequences
ggplot(qc_table_2000, aes(x = pct_identity)) +
  geom_histogram(bins = 60) +
  facet_wrap(~Lineage) +
  labs(title = "Percent identity - before filtering (2000bp)") +
  theme_bw()
#ggsave(file.path(qc_dir_2000, "qc_pct_identity_histogram.png"), width = 10, height = 6, dpi = 300)


# how many are informative (ungapped, aligned) sites that can be used for divergence estimation 
ggplot(qc_table_2000, aes(x = valid_sites)) +
  geom_histogram(bins = 60) +
  facet_wrap(~Lineage) +
  labs(title = "Valid sites - before filtering (2000bp)") +
  theme_bw()
#ggsave(file.path(qc_dir_2000, "qc_valid_sites_histogram.png"), width = 10, height = 6, dpi = 300)


## 2. QC after filtering --------------------------------------------

# Where does the retention curve bend - inspect this plot and set VALID_SITES_MIN_2000 manually below
retention_by_threshold_2000 <- tibble(threshold = seq(0, 2000, by = 25)) %>%
  rowwise() %>%
  mutate(n_retained = sum(qc_table_2000$valid_sites > threshold, na.rm = TRUE)) %>%
  ungroup()

ggplot(retention_by_threshold_2000, aes(x = threshold, y = n_retained)) +
  geom_line() + geom_point() +
  labs(x = "valid_sites threshold", y = "N alignments retained",
       title = "Retention vs valid_sites threshold (2000bp)") +
  theme_bw()

# Set based on the retention curve above
VALID_SITES_MIN_2000 <- 700

qc_table_filtered_2000 <- qc_table_2000 %>%
  filter(valid_sites > VALID_SITES_MIN_2000, pct_identity > 70)

nrow(qc_table_filtered_2000) #9625
nrow(qc_table_filtered_2000) / nrow(qc_table_2000) #~50%

qc_table_filtered_2000 %>%
  group_by(Lineage) %>%
  summarise(n = n(), pct_retained = round(100*n/6528, 1))

qc_table_filtered_2000 %>%
  group_by(Lineage) %>%
  summarise(
    n = n(),
    median_coverage = median(coverage, na.rm = TRUE),
    median_gap_prop = median(gap_proportion, na.rm = TRUE),
    median_valid_sites = median(valid_sites, na.rm = TRUE),
    median_pct_identity = median(pct_identity, na.rm = TRUE)
  )

ggplot(qc_table_filtered_2000, aes(x = coverage)) +
  geom_histogram(bins = 60) +
  facet_wrap(~Lineage) +
  labs(title = "Coverage - after filtering (2000bp)") +
  theme_bw()

ggplot(qc_table_filtered_2000, aes(x = pct_identity)) +
  geom_histogram(bins = 60) +
  facet_wrap(~Lineage) +
  labs(title = "Percent identity - after filtering (2000bp)") +
  theme_bw()

#ggsave(file.path(qc_dir_2000, "filt_qc_pct_identity_histogram.png"), width = 10, height = 6, dpi = 300)

ggplot(qc_table_filtered_2000, aes(x = valid_sites)) +
  geom_histogram(bins = 60) +
  facet_wrap(~Lineage) +
  labs(title = "Valid sites - after filtering (2000bp)") +
  theme_bw()


## 3. Nucleotide distance -----------------------------------------------

compute_distances_for_lineage_2000 <- function(lineage) {
  aligned_dir <- file.path(aligned_root_2000, lineage)
  files <- list.files(aligned_dir, pattern = "_promoter_gb\\.fas$", full.names = TRUE)
  
  map_dfr(files, function(f) {
    og <- str_remove(basename(f), "_promoter_gb\\.fas$")
    aln <- tryCatch(read.dna(f, format = "fasta"), error = function(e) NULL)
    
    if (is.null(aln) || nrow(as.matrix(aln)) != 2) {
      return(tibble(OG = og, Lineage = lineage, p_distance = NA_real_,
                    jc69_distance = NA_real_, k80_distance = NA_real_))
    }
    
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
      k80_distance = get_dist("K80"),
      tn93_distance = get_dist("TN93")
    )
  })
}

promoter_divergence_2000 <- map_dfr(lineages, compute_distances_for_lineage_2000)
promoter_divergence_2000


# Distance-value filter - 2000bp
promoter_divergence_2000 <- promoter_divergence_2000 %>%
  mutate(
    passes_distance_qc = !is.na(tn93_distance) &
      tn93_distance > TN93_MIN &
      tn93_distance < TN93_MAX
  )

n_total_2000  <- nrow(promoter_divergence_2000)
n_passed_2000 <- sum(promoter_divergence_2000$passes_distance_qc)
message(glue("Distance QC (2000bp): {n_passed_2000}/{n_total_2000} pass ({round(100*n_passed_2000/n_total_2000,1)}%)"))


# Combine alignment-quality QC and distance-value QC 
divergence_filtered_2000 <- promoter_divergence_2000 %>%
  filter(passes_distance_qc) %>%
  semi_join(qc_table_filtered_2000, by = c("OG", "Lineage"))

nrow(divergence_filtered_2000) #9597
nrow(divergence_filtered_2000) / nrow(promoter_divergence_2000) #~50%

divergence_filtered_2000 %>%
  group_by(Lineage) %>%
  summarise(n = n(), pct_retained = round(100*n/6528, 1))

write_tsv(divergence_filtered_2000, file.path(out_dir_2000, "promoter_divergence_filtered.tsv"))


## 4. Summary: filtered tn93_distance --------------------

divergence_filtered_2000 %>%
  group_by(Lineage) %>%
  summarise(n = n(), median_p = median(p_distance, na.rm = TRUE),
            median_jc69 = median(jc69_distance, na.rm = TRUE),
            median_k80 = median(k80_distance, na.rm = TRUE), 
            median_t93 = median(tn93_distance, na.rm = TRUE), 
            max_p = max(p_distance, na.rm = TRUE))

ggplot(divergence_filtered_2000, aes(x = tn93_distance)) +
  geom_histogram(bins = 60) +
  facet_wrap(~Lineage) +
  labs(title = "t93-distance - filtered (2000bp)") +
  theme_bw()

#ggsave(file.path(out_dir_2000, "t93_distance_filtered.png"), width = 10, height = 4, dpi = 300)


## 5. Merge with HEB results ---------------------------------------------

merged_2000 <- divergence_filtered_2000 %>%
  inner_join(heb_raw, by = c("OG", "Lineage"), relationship = "many-to-many") %>%
  mutate(
    abs_lfc = abs(log2FoldChange),
    sig = !is.na(padj) & padj <= 0.05,
    heb_category = if_else(sig, "Biased", "Unbiased") %>%
      factor(levels = c("Unbiased", "Biased"))
  )

message(glue("Merged dataset (2000bp): {nrow(merged_2000)} rows"))


## 6. Correlation tests ------------------------------------------------------

cor_by_group_2000 <- merged_2000 %>%
  filter(!is.na(tn93_distance), !is.na(abs_lfc)) %>%
  group_by(Lineage, Population, Tissue) %>%
  summarise(
    rho = suppressWarnings(cor.test(abs_lfc, tn93_distance, method = "spearman"))$estimate,
    p   = suppressWarnings(cor.test(abs_lfc, tn93_distance, method = "spearman"))$p.value,
    n   = n(),
    .groups = "drop"
  ) %>%
  mutate(p_adj = p.adjust(p, method = "BH"))

print(cor_by_group_2000)
write_tsv(cor_by_group_2000, file.path(out_dir_2000, "correlation_by_population_tissue.tsv"))


wilcox_by_group_2000 <- merged_2000 %>%
  filter(!is.na(tn93_distance)) %>%
  group_by(Lineage, Population, Tissue) %>%
  mutate(heb_cat_clean = droplevels(heb_category)) %>%
  summarise(
    n_categories = length(table(heb_cat_clean)[table(heb_cat_clean) > 0]),
    wilcox_p = if (n_categories >= 2) {
      tryCatch(wilcox.test(tn93_distance ~ heb_cat_clean)$p.value, error = function(e) NA_real_)
    } else {
      NA_real_
    },
    n_unbiased = sum(heb_cat_clean == "Unbiased"),
    n_biased   = sum(heb_cat_clean == "Biased"),
    .groups = "drop"
  ) %>%
  mutate(wilcox_p_adj = p.adjust(wilcox_p, method = "BH"))

print(wilcox_by_group_2000)
#write_tsv(wilcox_by_group_2000, file.path(out_dir_2000, "wilcoxon_by_population_tissue.tsv"))


## 7. Plots --------------------------------------------------------------------

# Scatter plot: all genes
og_groups_2000 <- merged_2000 %>% distinct(Population, Tissue) %>% arrange(Population, Tissue)

divergence_lfc_plots_2000 <- pmap(og_groups_2000, function(Population, Tissue) {
  df_sub <- merged_2000 %>% filter(Population == !!Population, Tissue == !!Tissue)
  stats_row <- cor_by_group_2000 %>% filter(Population == !!Population, Tissue == !!Tissue)
  plot_divergence_vs_lfc(df_sub, stats_row, panel_title = glue("{Population} ({Tissue})"))
})
names(divergence_lfc_plots_2000) <- glue("{og_groups_2000$Population}_{og_groups_2000$Tissue}")

fig_2000 <- wrap_plots(divergence_lfc_plots_2000, ncol = 2) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
ggsave(file.path(out_dir_2000, "promoter_divergence_vs_LFC_Filtered_all_panels.png"), fig_2000, width = 12, height = 14, dpi = 300)


# Bar plot: promoter divergence vs HEB category 

plot_data_2000 <- merged_2000 %>%
  filter(!is.na(tn93_distance)) %>%
  mutate(heb_category = droplevels(heb_category))

summary_all_2000 <- plot_data_2000 %>%
  group_by(Population, Tissue, heb_category) %>%
  summarise(
    mean_val = mean(tn93_distance),
    median_val = median(tn93_distance),
    se_val = sd(tn93_distance) / sqrt(n()),
    n = n(),
    .groups = "drop"
  )

wilcox_labels_2000 <- wilcox_by_group_2000 %>%
  mutate(p_label = glue("P = {map_chr(wilcox_p_adj, format_pval_full)}"))

plot_mean_bar_by_tissue_2000 <- function(tissue_name) {
  df_sub <- summary_all_2000 %>% filter(Tissue == tissue_name)
  p_labs <- wilcox_labels_2000 %>% filter(Tissue == tissue_name)
  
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
    scale_y_continuous(breaks = seq(0, y_upper, by = 0.01), limits = c(0, y_upper), expand = expansion(mult = c(0, 0.02))) +
    labs(x = NULL, y = "promoter TN93 distance",
         title = glue("Promoter divergence vs HEB category - {tissue_name} (Filtered, 2000bp promoter)")) +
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

mean_bar_legs_2000  <- plot_mean_bar_by_tissue_2000("legs")
mean_bar_ovary_2000 <- plot_mean_bar_by_tissue_2000("ovary")

ggsave(file.path(out_dir_2000, "promoter_divergence_bar_mean_legs_Filtered.png"), mean_bar_legs_2000, width = 9, height = 6, dpi = 300)
ggsave(file.path(out_dir_2000, "promoter_divergence_bar_mean_ovary_Filtered.png"), mean_bar_ovary_2000, width = 9, height = 6, dpi = 300)


# Bar plot: all 4 bars per population (Legs-Unbiased, Legs-Biased, Ovary-Unbiased, Ovary-Biased)
summary_all_2000_combined <- plot_data_2000 %>%
  group_by(Population, Tissue, heb_category) %>%
  summarise(
    mean_val = mean(tn93_distance),
    median_val = median(tn93_distance),
    se_val = sd(tn93_distance) / sqrt(n()),
    n = n(),
    .groups = "drop"
  ) %>%
  mutate(group_label = interaction(Tissue, heb_category, sep = " - "),
         group_label = factor(group_label,
                              levels = c("legs - Unbiased", "legs - Biased",
                                         "ovary - Unbiased", "ovary - Biased")))

dodge_pos_2000 <- position_dodge(width = 0.8)

pop_levels_2000 <- levels(factor(summary_all_2000_combined$Population))

wilcox_labels_2000_combined <- wilcox_by_group_2000 %>%
  mutate(
    p_label = glue("P={map_chr(wilcox_p_adj, format_pval_full)}"),
    x_pos = as.numeric(factor(Population, levels = pop_levels_2000)) +
      if_else(Tissue == "legs", -0.2, 0.2)
  )

label_y_2000_combined <- summary_all_2000_combined %>%
  group_by(Population, Tissue) %>%
  summarise(y_pos = max(mean_val + se_val, na.rm = TRUE) * 1.12, .groups = "drop")

wilcox_labels_2000_combined <- wilcox_labels_2000_combined %>%
  left_join(label_y_2000_combined, by = c("Population", "Tissue"))

y_max_2000_combined <- max(summary_all_2000_combined$mean_val + summary_all_2000_combined$se_val, na.rm = TRUE)
y_upper_2000_combined <- y_max_2000_combined * 1.35

bar_2000_combined <- ggplot(summary_all_2000_combined, aes(x = Population, y = mean_val, fill = group_label, group = group_label)) +
  geom_col(position = dodge_pos_2000, width = 0.7, color = "black", linewidth = 0.4) +
  geom_errorbar(aes(ymin = mean_val - se_val, ymax = mean_val + se_val),
                position = dodge_pos_2000, width = 0.15, linewidth = 0.5) +
  geom_point(aes(y = median_val), position = dodge_pos_2000,
             shape = 23, size = 1.8, fill = "white", color = "black", stroke = 0.5) +
  geom_text(aes(y = mean_val + se_val, label = paste0("n=", n)),
            position = dodge_pos_2000, vjust = -0.6, size = 2) +
  geom_text(data = wilcox_labels_2000_combined, aes(x = x_pos, y = y_pos, label = p_label),
            inherit.aes = FALSE, size = 2.2, fontface = "italic") +
  scale_fill_manual(values = c(
    "legs - Unbiased"  = "grey85",
    "legs - Biased"    = "#4472C4",
    "ovary - Unbiased" = "grey60",
    "ovary - Biased"   = "#B0413E"
  ), name = "Tissue - Category") +
  scale_y_continuous(limits = c(0, y_upper_2000_combined),
                     breaks = seq(0, y_upper_2000_combined, by = 0.01),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "promoter TN93 distance",
       title = "Promoter divergence vs HEB category, all groups (Filtered, 2000bp promoter)") +
  theme_bw(base_size = 10) +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
        plot.title = element_text(hjust = 0.5, size = 10),
        axis.text = element_text(color = "black", size = 9),
        axis.title = element_text(size = 10),
        legend.position = "right",
        legend.text = element_text(size = 8),
        legend.title = element_text(size = 8))

bar_2000_combined

ggsave(file.path(out_dir_2000, "promoter_divergence_bar_combined_Filtered.png"), bar_2000_combined, width = 12, height = 7, dpi = 300)


# Plot: promoter divergence vs |HEB|, HEB genes only, with n (2000bp)
# x = abs_lfc, y = tn93_distance
# restricted to Biased (significant HEB) genes only
# each panel annotated with rho, P(BH), and n

plot_hebonly_2000 <- function(df, stats_row, panel_title = NULL) {
  df <- df %>% filter(!is.na(tn93_distance), !is.na(abs_lfc), heb_category == "Biased")
  
  label_text <- glue("\u03C1 = {round(stats_row$rho, 3)}\nP(BH) = {format_pval_full(stats_row$p_adj)}\nn = {stats_row$n}")
  
  ggplot(df, aes(x = abs_lfc, y = tn93_distance)) +
    geom_point(color = "#4472C4", size = 1, alpha = 0.5) +
    geom_smooth(method = "lm", color = "#B0413E", se = TRUE, linewidth = 0.7) +
    scale_y_continuous(expand = expansion(mult = c(0.03, 0.12))) +
    scale_x_continuous(expand = expansion(mult = c(0.02, 0.05))) +
    labs(x = "|log2 fold change| (A vs B)", y = "promoter TN93 distance", title = panel_title) +
    annotate("text", x = Inf, y = Inf, label = label_text, hjust = 1.05, vjust = 1.1,
             size = 3.4, fontface = "italic", lineheight = 0.9) +
    theme_bw(base_size = 13) +
    theme(panel.grid = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
          plot.title = element_text(hjust = 0.5, size = 13),
          plot.margin = margin(t = 10, r = 15, b = 10, l = 10),
          axis.text = element_text(color = "black"))
}

cor_by_group_hebonly_2000 <- merged_2000 %>%
  filter(!is.na(tn93_distance), !is.na(abs_lfc), heb_category == "Biased") %>%
  group_by(Lineage, Population, Tissue) %>%
  summarise(
    rho = suppressWarnings(cor.test(abs_lfc, tn93_distance, method = "spearman"))$estimate,
    p   = suppressWarnings(cor.test(abs_lfc, tn93_distance, method = "spearman"))$p.value,
    n   = n(),
    .groups = "drop"
  ) %>%
  mutate(p_adj = p.adjust(p, method = "BH"))

print(cor_by_group_hebonly_2000)
write_tsv(cor_by_group_hebonly_2000, file.path(out_dir_2000, "correlation_HEBonly_by_population_tissue.tsv"))

hebonly_plots_2000 <- pmap(og_groups_2000, function(Population, Tissue) {
  df_sub <- merged_2000 %>% filter(Population == !!Population, Tissue == !!Tissue)
  stats_row <- cor_by_group_hebonly_2000 %>% filter(Population == !!Population, Tissue == !!Tissue)
  plot_hebonly_2000(df_sub, stats_row, panel_title = glue("{Population} ({Tissue})"))
})

names(hebonly_plots_2000) <- glue("{og_groups_2000$Population}_{og_groups_2000$Tissue}")

fig_hebonly_2000 <- wrap_plots(hebonly_plots_2000, ncol = 2)
ggsave(file.path(out_dir_2000, "promoter_divergence_vs_HEBonly_Filtered_all_panels.png"), fig_hebonly_2000, width = 12, height = 14, dpi = 300)















