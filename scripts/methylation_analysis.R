setwd("/nesi/nobackup/ga02470/methylation/5_gene_methylation")
library(tidyverse)
library(glue) 
library(zoo)


# Load single copy OG -----------------------------------------------------


sco_wide <- read_tsv("/nesi/nobackup/ga02470/rnaseq_map/codeml/SCO_common.tsv")

sco_long_all <- sco_wide %>%
  rename(orthogroup_id = Orthogroup) %>%
  pivot_longer(cols = -orthogroup_id, names_to = "haplotype_col", values_to = "gene_id") %>%
  mutate(
    gene_id   = str_remove(gene_id, "\\.t1$"),
    lineage   = str_extract(haplotype_col, "^ax[gpi]"),
    haplotype = case_when(
      str_detect(haplotype_col, "B1$|_B$") ~ "B",
      str_detect(haplotype_col, "A3_B$")   ~ "B",
      str_detect(haplotype_col, "A1$|A$")  ~ "A",
      TRUE ~ NA_character_
    )
  ) %>%
  select(orthogroup_id, lineage, haplotype, gene_id) %>%
  drop_na(gene_id)

sco_axi <- sco_long_all %>% filter(lineage == "axi")
head(sco_axi)


# Load gene-level methylation ---------------------------------------------

col_names <- c("chr","start","end","gene_id","score","strand",
               "sum_Nmod","sum_Ncanonical","n_sites")

meth_A <- read_tsv("/nesi/nobackup/ga02470/methylation/5_gene_methylation/axi_A_gene_methyl.mincov3.maxcov30.ndel60.bed",
                   col_names = col_names) %>%
  mutate(weighted_meth = sum_Nmod/(sum_Nmod+sum_Ncanonical), haplotype = "A")

meth_B <- read_tsv("/nesi/nobackup/ga02470/methylation/5_gene_methylation/axi_B1_gene_methyl.mincov3.maxcov30.ndel60.bed",
                   col_names = col_names) %>%
  mutate(weighted_meth = sum_Nmod/(sum_Nmod+sum_Ncanonical), haplotype = "B")

min_sites <- 10

meth_AB <- bind_rows(meth_A, meth_B) %>%
  filter(n_sites >= min_sites) %>%
  select(gene_id, haplotype, weighted_meth, n_sites) %>%
  inner_join(sco_axi, by = c("gene_id","haplotype")) %>%
  select(orthogroup_id, haplotype, weighted_meth, n_sites) %>%
  pivot_wider(names_from = haplotype, values_from = c(weighted_meth, n_sites)) %>%
  rename(meth_A = weighted_meth_A, meth_B = weighted_meth_B) %>%
  mutate(delta_meth = meth_A - meth_B, abs_delta_meth = abs(delta_meth)) %>%
  drop_na(meth_A, meth_B)



# Load HEB results --------------------------------------------------------

deseq2_dir <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/commonOrtho_paj0.5_min10counts"

heb_axi <- read_csv(file.path(deseq2_dir, "axi_WB_vcf_legs_res_df.csv"), show_col_types = FALSE) %>%
  rename(OG = 1) %>%
  select(orthogroup_id = OG, log2FC = log2FoldChange, padj, HEB_category = dominance)

heb_meth <- meth_AB %>%
  inner_join(heb_axi %>% select(orthogroup_id, log2FC, padj, HEB_category), by = "orthogroup_id")

heb_meth$HEB_category %>% table()   # A_dominant / B1_dominant / Nondominant

# --- write ortholog gene_id lists per category x haplotype ---
heb_gene_map <- heb_meth %>% select(orthogroup_id, HEB_category) %>%
  inner_join(sco_axi, by = "orthogroup_id")

outdir <- "/nesi/nobackup/ga02470/methylation/5_deeptools"
for (cat in unique(heb_gene_map$HEB_category)) {
  heb_gene_map %>% filter(HEB_category == cat, haplotype == "A") %>% pull(gene_id) %>%
    write_lines(glue("{outdir}/{cat}_genes_A.txt"))
  heb_gene_map %>% filter(HEB_category == cat, haplotype == "B") %>% pull(gene_id) %>%
    write_lines(glue("{outdir}/{cat}_genes_B.txt"))
}



# Plot over regions -------------------------------------------------------

heb_meth <- heb_meth %>%
  mutate(HEB_category = unlist(HEB_category))

heb_meth %>% dplyr::count(HEB_category)


read_dt_tab <- function(path, haplotype, category) {
  mat <- read_tsv(path, skip = 3, col_names = FALSE, na = c("", "NA", "nan"),
                  col_types = cols(.default = col_double()))
  bin_cols <- mat %>% select(-c(1:6))
  tibble(
    bin = seq_len(ncol(bin_cols)),
    mean_meth = colMeans(bin_cols, na.rm = TRUE),
    se_meth   = apply(bin_cols, 2, function(x) sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x)))),
    haplotype = haplotype, HEB_category = category
  )
}

categories <- c("A_dominant", "B1_dominant", "Nondominant")

profile_all <- bind_rows(
  map_dfr(categories, ~read_dt_tab(glue("../5_deeptools/{.x}_A_matrix.tab"), "A", .x)),
  map_dfr(categories, ~read_dt_tab(glue("../5_deeptools/{.x}_B_matrix.tab"), "B", .x))
) %>%
  mutate(HEB_category = recode(HEB_category,
                               "A_dominant" = "A-biased", "B1_dominant" = "B-biased", "Nondominant" = "Unbiased"))

n_labels <- heb_meth %>%
  dplyr::mutate(HEB_category = recode(HEB_category,
                                      "A_dominant" = "A-biased", "B1_dominant" = "B-biased", "Nondominant" = "Unbiased")) %>%
  dplyr::count(HEB_category) %>%
  dplyr::mutate(label = glue("{HEB_category} (n={n})"))

n_labels

# smooth both mean and SE with the same rolling window
profile_smooth <- profile_all %>%
  group_by(haplotype, HEB_category) %>%
  arrange(bin) %>%
  mutate(mean_meth_smooth = rollmean(mean_meth, k = 10, fill = NA, align = "center"),
         se_meth_smooth   = rollmean(se_meth, k = 10, fill = NA, align = "center")) %>%
  ungroup()  %>%
  dplyr::left_join(n_labels %>% select(HEB_category, label), by = "HEB_category")



# bin boundaries: upstream 2000, body 1000, downstream 2000, binSize 10
n_up <- 200; n_body <- 100; n_down <- 200

p <- ggplot(profile_smooth, aes(bin, mean_meth_smooth, color = haplotype, fill = haplotype)) +
  geom_ribbon(aes(ymin = mean_meth_smooth - se_meth_smooth,
                  ymax = mean_meth_smooth + se_meth_smooth),
              alpha = 0.15, color = NA) +
  geom_line(linewidth = 0.8) +
  geom_vline(xintercept = c(n_up, n_up + n_body), linetype = "dashed", color = "grey40", linewidth = 0.4) +
  scale_x_continuous(
    breaks = c(1, n_up/2, n_up, n_up + n_body, n_up + n_body + n_down/2, n_up + n_body + n_down),
    labels = c("-2kb", "-1kb", "TSS", "TES", "+1kb", "+2kb"),
    expand = c(0, 0)
  ) +
  scale_y_continuous(breaks = seq(0, 100, 10)) +
  scale_color_manual(values = c("A" = "#2a78d6", "B" = "#eb6834")) +
  scale_fill_manual(values = c("A" = "#2a78d6", "B" = "#eb6834")) +
  facet_wrap(~label) +
  labs(x = NULL, y = "mean % CpG methylation", color = "haplotype", fill = "haplotype") +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    strip.background = element_rect(fill = "grey95", color = NA),
    strip.text = element_text(face = "bold"),
    legend.position = "top",
    axis.text = element_text(color = "black")
  )

p

ggsave("/nesi/nobackup/ga02470/methylation/5_deeptools/axi_A_B_methylation_metagene_by_HEB.pdf",
       p, width = 12, height = 3.5, dpi = 300)
ggsave("/nesi/nobackup/ga02470/methylation/5_deeptools/axi_A_B_methylation_metagene_by_HEB.png",
       p, width = 12, height = 3.5, dpi = 300)



# Correlation with HEB ----------------------------------------------------

# Load gene and promoter methylation from bedtools map ------------------------------------

col_names <- c("chr","start","end","gene_id","score","strand",
               "sum_Nmod","sum_Ncanonical","n_sites")

load_meth <- function(path, region, haplotype) {
  read_tsv(path, col_names = col_names, show_col_types = FALSE) %>%
    mutate(weighted_meth = sum_Nmod / (sum_Nmod + sum_Ncanonical),
           region = region, haplotype = haplotype) %>%
    select(gene_id, haplotype, region, weighted_meth, n_sites)
}

meth_gene_A <- load_meth("axi_A_gene_methyl.mincov3.maxcov30.ndel60.bed", "Gene", "A")
meth_gene_B <- load_meth("axi_B1_gene_methyl.mincov3.maxcov30.ndel60.bed", "Gene", "B")
meth_prom_A <- load_meth("axi_A_promoter_methyl.mincov3.maxcov30.ndel60.bed", "Promoter", "A")
meth_prom_B <- load_meth("axi_B1_promoter_methyl.mincov3.maxcov30.ndel60.bed", "Promoter", "B")

# Filter genes with <10 CG sites
min_sites <- 10

meth_regions <- bind_rows(meth_gene_A, meth_gene_B, meth_prom_A, meth_prom_B) %>%
  filter(n_sites >= min_sites) %>%
  drop_na(weighted_meth)

meth_regions %>% head
table(meth_regions$region) 
# Gene Promoter 
# 59309    58861


# Density plot: methylation distribution in Promoter vs Gene, A vs B --------

p_density <- ggplot(meth_regions, aes(weighted_meth * 100, color = haplotype, fill = haplotype)) +
  geom_density(alpha = 0.3, adjust = 1) +
  facet_wrap(~region, ncol = 2) +
  scale_x_continuous(limits = c(0, 100), breaks = seq(0, 100, 25)) +
  scale_color_manual(values = c("A" = "#2a78d6", "B" = "#eb6834")) +
  scale_fill_manual(values = c("A" = "#2a78d6", "B" = "#eb6834")) +
  labs(x = "% methylation", y = "density", color = "haplotype", fill = "haplotype") +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "grey95", color = NA),
    strip.text = element_text(face = "bold"),
    legend.position = "top"
  )

p_density


# Stats: density distribution -------------------------------------------------

meth_regions %>%
  group_by(region, haplotype) %>%
  summarise(n = n(), 
            median_meth = median(weighted_meth), 
            mean_meth = mean(weighted_meth), .groups = "drop")

# Nonparametric test for difference in the medians of weighted_mean between 4 groups (gene_A, gene_B, promoter_A, promoter_B)
kruskal.test(weighted_meth ~ interaction(region, haplotype), data = meth_regions)
## Kruskal-Wallis chi-squared = 2943.3, df = 3, p-value < 2.2e-16 --> meaning there is a diff in methylation across these 4 groups
## expected because promoter and gene methylation is different

# does A vs B methylation differ within Gene body specifically?
wilcox.test(weighted_meth ~ haplotype, data = filter(meth_regions, region == "Gene")) ##p-value < 2.2e-16

# does A vs B methylation differ within Promoter specifically?
wilcox.test(weighted_meth ~ haplotype, data = filter(meth_regions, region == "Promoter")) ##p-value < 2.2e-16

# rank-biserial correlation as effect size for Wilcoxon (0 = no effect, 1 = complete separation)
meth_regions %>% filter(region == "Gene") %>%
  wilcox_effsize(weighted_meth ~ haplotype) #effsize = 0.0378 
meth_regions %>% filter(region == "Promoter") %>%
  wilcox_effsize(weighted_meth ~ haplotype)  #effsize = 0.0561 
## small effect size despite significance because of large no of sites being testes


# Save
outdir <- "/nesi/nobackup/ga02470/methylation/5_gene_methylation/"

ggsave(file.path(outdir, "axi_methylation_density_promoter_gene.pdf"),
       p_density, width = 8, height = 4, dpi = 300)



# Subset to orthologs -----------------------------------------------------

meth_regions_ortho <- meth_regions %>%
  inner_join(sco_axi, by = c("gene_id", "haplotype"))

head(meth_regions_ortho)
table(meth_regions_ortho$haplotype, meth_regions_ortho$region) # should drop from full gene set to ~6528 ortholog set

meth_regions_wide <- meth_regions_ortho %>%
  select(orthogroup_id, region, haplotype, weighted_meth) %>%
  pivot_wider(names_from = haplotype, values_from = weighted_meth, names_prefix = "meth_") %>%
  mutate(delta_meth = meth_A - meth_B, abs_delta_meth = abs(delta_meth)) %>%
  drop_na(meth_A, meth_B)

head(meth_regions_wide)


# Join methylation to HEB category --------------------------------------------

heb_region_meth <- meth_regions_wide %>%
  inner_join(heb_axi %>% select(orthogroup_id, log2FC, padj, HEB_category), by = "orthogroup_id") %>%
  mutate(HEB_category = recode(HEB_category,
                               "A_dominant" = "A-biased", "B1_dominant" = "B-biased", "Nondominant" = "Unbiased")) %>% 
  mutate(abs_LFC = abs(log2FC))

head(heb_region_meth)
table(heb_region_meth$region, heb_region_meth$HEB_category)

# Correlation: delta_meth (A-B) vs log2FC, per region ----------------------

cor_delta_results <- heb_region_meth %>%
  group_by(region) %>%
  summarise(
    n     = n(),
    rho   = cor(abs_delta_meth , abs_LFC, method = "spearman"),
    p_raw = cor.test(abs_delta_meth , abs_LFC, method = "spearman", exact = FALSE)$p.value,
    .groups = "drop"
  ) %>%
  mutate(p_adj = p.adjust(p_raw, method = "BH"), r2 = rho^2)

cor_delta_results

# Scatter plot: delta_meth vs log2FC, coloured by HEB category ------------

# build label text per region, using the corrected p-value already computed
label_df <- cor_delta_results %>%
  mutate(label = glue::glue("rho = {round(rho, 3)}\np_adj = {signif(p_adj, 3)}"))

p_delta_corr <- ggplot(heb_region_meth, aes(abs_LFC, abs_delta_meth  * 100, color = HEB_category)) +
  geom_point(alpha = 0.35, size = 0.7) +
  geom_smooth(method = "lm", se = TRUE, color = "black", linewidth = 0.6) +
  geom_text(data = label_df, aes(x = -Inf, y = Inf, label = label),
            inherit.aes = FALSE, hjust = -0.1, vjust = 1.2, size = 3.2, color = "black") +
  facet_wrap(~region) +
  scale_color_manual(values = c("A-biased" = "#2a78d6", "B-biased" = "#eb6834", "Unbiased" = "grey60")) +
  labs(x = "log2FC(A/B)",
       y = "Methylation % (A - B)",
       color = "HEB category") +
  theme_bw(base_size = 11) +
  theme(strip.background = element_rect(fill = "grey95", color = NA),
        strip.text = element_text(face = "bold"))

p_delta_corr

outdir <- "/nesi/nobackup/ga02470/methylation/5_gene_methylation/"
ggsave(file.path(outdir, "axi_deltameth_vs_log2FC_by_region.pdf"), p_delta_corr, width = 8, height = 4, dpi = 300)



# Subset to biased genes only (drop Unbiased) --------------------------------

heb_biased <- heb_region_meth %>%
  filter(HEB_category %in% c("A-biased", "B-biased")) %>%
  mutate(abs_log2FC = abs(log2FC))

heb_biased_A <- heb_biased %>% filter(HEB_category == "A-biased")
heb_biased_B <- heb_biased %>% filter(HEB_category == "B-biased")

# 1. A+B combined: abs_delta_meth vs abs_log2FC, all biased genes -----------

cor_both <- heb_biased %>%
  group_by(region) %>%
  summarise(n = n(),
            rho = cor(abs_delta_meth, abs_LFC, method = "spearman"),
            p_raw = cor.test(abs_delta_meth, abs_log2FC, method = "spearman", exact = FALSE)$p.value,
            .groups = "drop") %>%
  mutate(group = "A+B combined")

# 2. A-biased genes only ------------------------------------------------------

cor_A <- heb_biased_A %>%
  group_by(region) %>%
  summarise(n = n(),
            rho = cor(abs_delta_meth, abs_log2FC, method = "spearman"),
            p_raw = cor.test(abs_delta_meth, abs_log2FC, method = "spearman", exact = FALSE)$p.value,
            .groups = "drop") %>%
  mutate(group = "A-biased only")

# 3. B-biased genes only ------------------------------------------------------

cor_B <- heb_biased_B %>%
  group_by(region) %>%
  summarise(n = n(),
            rho = cor(abs_delta_meth, abs_log2FC, method = "spearman"),
            p_raw = cor.test(abs_delta_meth, abs_log2FC, method = "spearman", exact = FALSE)$p.value,
            .groups = "drop") %>%
  mutate(group = "B-biased only")

# Combine all 6 tests, correct once across the whole family -----------------

cor_summary <- bind_rows(cor_both, cor_A, cor_B) %>%
  mutate(p_adj = p.adjust(p_raw, method = "BH"), r2 = rho^2) %>%
  select(group, region, n, rho, p_raw, p_adj, r2)

cor_summary


# Labels for each plot -------------------------------------------------------

label_both <- cor_summary %>% filter(group == "A+B combined") %>%
  mutate(label = glue::glue("rho = {round(rho,3)}, p_adj = {signif(p_adj,3)}, n = {n}"))

label_A <- cor_summary %>% filter(group == "A-biased only") %>%
  mutate(label = glue::glue("rho = {round(rho,3)}, p_adj = {signif(p_adj,3)}, n = {n}"))

label_B <- cor_summary %>% filter(group == "B-biased only") %>%
  mutate(label = glue::glue("rho = {round(rho,3)}, p_adj = {signif(p_adj,3)}, n = {n}"))

# Plot 1: A+B combined ---------------------------------------------------------

p_both <- ggplot(heb_biased, aes(abs_log2FC, abs_delta_meth * 100, color = HEB_category)) +
  geom_point(alpha = 0.35, size = 0.7) +
  #geom_smooth(method = "lm", se = TRUE, color = "black", linewidth = 0.6) +
  #geom_smooth(method = "loess", se = TRUE, color = "black", linewidth = 0.6, span = 1) +
  geom_text(data = label_both, aes(x = -Inf, y = Inf, label = label),
            inherit.aes = FALSE, hjust = -0.05, vjust = 1.3, size = 3) +
  facet_wrap(~region) +
  scale_color_manual(values = c("A-biased" = "#2a78d6", "B-biased" = "#eb6834")) +
  labs(title = "A+B biased genes combined", x = "|log2FC|", y = "|Δ methylation| (%)",
       color = "HEB category") +
  theme_bw(base_size = 11) +
  theme(strip.background = element_rect(fill = "grey95", color = NA),
        strip.text = element_text(face = "bold"))

p_both

# Plot 2: A-biased genes only --------------------------------------------------

p_A <- ggplot(heb_biased_A, aes(abs_log2FC, abs_delta_meth * 100)) +
  geom_point(alpha = 0.35, size = 0.7, color = "#2a78d6") +
  geom_smooth(method = "lm", se = TRUE, color = "black", linewidth = 0.6) +
  geom_text(data = label_A, aes(x = -Inf, y = Inf, label = label),
            inherit.aes = FALSE, hjust = -0.05, vjust = 1.3, size = 3) +
  facet_wrap(~region) +
  labs(title = "A-biased genes only", x = "|log2FC|", y = "|Δ methylation| (%)") +
  theme_bw(base_size = 11) +
  theme(strip.background = element_rect(fill = "grey95", color = NA),
        strip.text = element_text(face = "bold"))

p_A

# Plot 3: B-biased genes only --------------------------------------------------

p_B <- ggplot(heb_biased_B, aes(abs_log2FC, abs_delta_meth * 100)) +
  geom_point(alpha = 0.35, size = 0.7, color = "#eb6834") +
  geom_smooth(method = "lm", se = TRUE, color = "black", linewidth = 0.6) +
  geom_text(data = label_B, aes(x = -Inf, y = Inf, label = label),
            inherit.aes = FALSE, hjust = -0.05, vjust = 1.3, size = 3) +
  facet_wrap(~region) +
  labs(title = "B-biased genes only", x = "|log2FC|", y = "|Δ methylation| (%)") +
  theme_bw(base_size = 11) +
  theme(strip.background = element_rect(fill = "grey95", color = NA),
        strip.text = element_text(face = "bold"))

p_B

# Save each plot separately ---------------------------------------------------

outdir <- "/nesi/nobackup/ga02470/methylation/5_gene_methylation/"

ggsave(file.path(outdir, "axi_AplusB_absdelta_vs_abslog2FC.pdf"), p_both, width = 8, height = 4, dpi = 300)
ggsave(file.path(outdir, "axi_Abiased_absdelta_vs_abslog2FC.pdf"), p_A, width = 8, height = 4, dpi = 300)
ggsave(file.path(outdir, "axi_Bbiased_absdelta_vs_abslog2FC.pdf"), p_B, width = 8, height = 4, dpi = 300)



# FIXING ------------------------------------------------------------------



# Correlation with HEB ----------------------------------------------------

# Load gene and promoter methylation from bedtools map ------------------------

load_meth <- function(path, region, haplotype) {
  read_tsv(path, col_names = col_names, show_col_types = FALSE) %>%
    mutate(weighted_meth = sum_Nmod / (sum_Nmod + sum_Ncanonical),
           region = region, haplotype = haplotype) %>%
    select(gene_id, haplotype, region, weighted_meth, n_sites)
}

meth_gene_A <- load_meth("axi_A_gene_methyl.mincov3.maxcov30.ndel60.bed", "Gene", "A")
meth_gene_B <- load_meth("axi_B1_gene_methyl.mincov3.maxcov30.ndel60.bed", "Gene", "B")
meth_prom_A <- load_meth("axi_A_promoter_methyl.mincov3.maxcov30.ndel60.bed", "Promoter", "A")
meth_prom_B <- load_meth("axi_B1_promoter_methyl.mincov3.maxcov30.ndel60.bed", "Promoter", "B")

meth_regions <- bind_rows(meth_gene_A, meth_gene_B, meth_prom_A, meth_prom_B) %>%
  filter(n_sites >= min_sites) %>%
  drop_na(weighted_meth)

table(meth_regions$region)

# Subset to orthologs ---------------------------------------------------------

meth_regions_ortho <- meth_regions %>%
  inner_join(sco_axi, by = c("gene_id", "haplotype"))

meth_regions_wide <- meth_regions_ortho %>%
  select(orthogroup_id, region, haplotype, weighted_meth) %>%
  pivot_wider(names_from = haplotype, values_from = weighted_meth, names_prefix = "meth_") %>%
  mutate(delta_meth = meth_A - meth_B, abs_delta_meth = abs(delta_meth)) %>%
  drop_na(meth_A, meth_B)

# Join methylation to HEB category --------------------------------------------

heb_region_meth <- meth_regions_wide %>%
  inner_join(heb_axi %>% select(orthogroup_id, log2FC, padj, HEB_category), by = "orthogroup_id") %>%
  mutate(HEB_category = recode(HEB_category,
                               "A_dominant" = "A-biased", "B1_dominant" = "B-biased", "Nondominant" = "Unbiased"),
         abs_log2FC = abs(log2FC))

outdir <- "/nesi/nobackup/ga02470/methylation/5_gene_methylation/"

# Correlation: abs_delta_meth vs abs_log2FC, ALL genes -------------------------

cor_delta_results <- heb_region_meth %>%
  group_by(region) %>%
  summarise(n = n(),
            rho = cor(abs_delta_meth, abs_log2FC, method = "spearman"),
            p_raw = cor.test(abs_delta_meth, abs_log2FC, method = "spearman", exact = FALSE)$p.value,
            .groups = "drop") %>%
  mutate(p_adj = p.adjust(p_raw, method = "BH"), r2 = rho^2)

cor_delta_results

label_df <- cor_delta_results %>%
  mutate(label = glue::glue("rho = {round(rho, 3)}, R2 = {round(r2, 4)}\np_adj = {signif(p_adj, 3)}, n = {n}"))

p_delta_corr <- ggplot(heb_region_meth, aes(abs_log2FC, abs_delta_meth * 100, color = HEB_category)) +
  geom_point(alpha = 0.35, size = 0.7) +
  geom_smooth(method = "lm", se = TRUE, color = "black", linewidth = 0.6, span = 1) +
  geom_text(data = label_df, aes(x = -Inf, y = Inf, label = label),
            inherit.aes = FALSE, hjust = -0.1, vjust = 1.2, size = 3.2, color = "black") +
  facet_wrap(~region) +
  scale_color_manual(values = c("A-biased" = "#1b4f8c", "B-biased" = "#b8460e", "Unbiased" = "grey80")) +
  labs(x = "|log2FC| (A vs B)", y = expression("|" * Delta * " methylation(A-B)| (%)"), color = "HEB category") +
  theme_bw(base_size = 11) +
  theme(strip.background = element_rect(fill = "grey95", color = NA),
        strip.text = element_text(face = "bold"))

p_delta_corr

ggsave(file.path(outdir, "axi_deltameth_vs_log2FC_allgenes.pdf"), p_delta_corr, width = 8, height = 4, dpi = 300)
ggsave(file.path(outdir, "axi_deltameth_vs_log2FC_allgenes.png"), p_delta_corr, width = 8, height = 4, dpi = 300)

# Subset to biased genes only (drop Unbiased) ---------------------------------

heb_biased   <- heb_region_meth %>% filter(HEB_category %in% c("A-biased", "B-biased"))
heb_biased_A <- heb_biased %>% filter(HEB_category == "A-biased")
heb_biased_B <- heb_biased %>% filter(HEB_category == "B-biased")

cor_both <- heb_biased %>%
  group_by(region) %>%
  summarise(n = n(),
            rho = cor(abs_delta_meth, abs_log2FC, method = "spearman"),
            p_raw = cor.test(abs_delta_meth, abs_log2FC, method = "spearman", exact = FALSE)$p.value,
            .groups = "drop") %>%
  mutate(group = "A+B combined")

cor_A <- heb_biased_A %>%
  group_by(region) %>%
  summarise(n = n(),
            rho = cor(abs_delta_meth, abs_log2FC, method = "spearman"),
            p_raw = cor.test(abs_delta_meth, abs_log2FC, method = "spearman", exact = FALSE)$p.value,
            .groups = "drop") %>%
  mutate(group = "A-biased only")

cor_B <- heb_biased_B %>%
  group_by(region) %>%
  summarise(n = n(),
            rho = cor(abs_delta_meth, abs_log2FC, method = "spearman"),
            p_raw = cor.test(abs_delta_meth, abs_log2FC, method = "spearman", exact = FALSE)$p.value,
            .groups = "drop") %>%
  mutate(group = "B-biased only")

cor_summary <- bind_rows(cor_both, cor_A, cor_B) %>%
  mutate(p_adj = p.adjust(p_raw, method = "BH"), r2 = rho^2) %>%
  select(group, region, n, rho, p_raw, p_adj, r2)

cor_summary

label_both <- cor_summary %>% filter(group == "A+B combined") %>%
  mutate(label = glue::glue("rho = {round(rho,3)}, R2 = {round(r2,4)}\np_adj = {signif(p_adj,3)}, n = {n}"))
label_A <- cor_summary %>% filter(group == "A-biased only") %>%
  mutate(label = glue::glue("rho = {round(rho,3)}, R2 = {round(r2,4)}\np_adj = {signif(p_adj,3)}, n = {n}"))
label_B <- cor_summary %>% filter(group == "B-biased only") %>%
  mutate(label = glue::glue("rho = {round(rho,3)}, R2 = {round(r2,4)}\np_adj = {signif(p_adj,3)}, n = {n}"))

p_both <- ggplot(heb_biased, aes(abs_log2FC, abs_delta_meth * 100, color = HEB_category)) +
  geom_point(alpha = 0.35, size = 0.7) +
  geom_smooth(method = "lm", se = TRUE, color = "black", linewidth = 0.6, span = 1) +
  geom_text(data = label_both, aes(x = -Inf, y = Inf, label = label),
            inherit.aes = FALSE, hjust = -0.1, vjust = 1.2, size = 3.2, color = "black") +
  facet_wrap(~region) +
  scale_color_manual(values = c("A-biased" = "#1b4f8c", "B-biased" = "#b8460e")) +
  labs(x = "|log2FC| (A vs B)", y = expression("|" * Delta * " methylation(A-B)| (%)"), color = "HEB category") +
  theme_bw(base_size = 11) +
  theme(strip.background = element_rect(fill = "grey95", color = NA),
        strip.text = element_text(face = "bold"))

p_A <- ggplot(heb_biased_A, aes(abs_log2FC, abs_delta_meth * 100)) +
  geom_point(alpha = 0.35, size = 0.7, color = "#1b4f8c") +
  geom_smooth(method = "lm", se = TRUE, color = "black", linewidth = 0.6, span = 1) +
  geom_text(data = label_A, aes(x = -Inf, y = Inf, label = label),
            inherit.aes = FALSE, hjust = -0.1, vjust = 1.2, size = 3.2, color = "black") +
  facet_wrap(~region) +
  labs(x = "|log2FC| (A vs B)", y = expression("|" * Delta * " methylation(A-B)| (%)"), color = "HEB category") +
  theme_bw(base_size = 11) +
  theme(strip.background = element_rect(fill = "grey95", color = NA),
        strip.text = element_text(face = "bold"))

p_B <- ggplot(heb_biased_B, aes(abs_log2FC, abs_delta_meth * 100)) +
  geom_point(alpha = 0.35, size = 0.7, color = "#b8460e") +
  geom_smooth(method = "lm", se = TRUE, color = "black", linewidth = 0.6, span = 1) +
  geom_text(data = label_B, aes(x = -Inf, y = Inf, label = label),
            inherit.aes = FALSE, hjust = -0.1, vjust = 1.2, size = 3.2, color = "black") +
  facet_wrap(~region) +
  labs(x = "|log2FC| (A vs B)", y = expression("|" * Delta * " methylation(A-B)| (%)"), color = "HEB category") +
  theme_bw(base_size = 11) +
  theme(strip.background = element_rect(fill = "grey95", color = NA),
        strip.text = element_text(face = "bold"))

p_both; p_A; p_B

ggsave(file.path(outdir, "axi_AplusB_biased_deltameth_vs_log2FC.pdf"), p_both, width = 10, height = 4, dpi = 300)
ggsave(file.path(outdir, "axi_Abiased_deltameth_vs_log2FC.pdf"), p_A, width = 10, height = 4, dpi = 300)
ggsave(file.path(outdir, "axi_Bbiased_deltameth_vs_log2FC.pdf"), p_B, width = 10, height = 4, dpi = 300)




