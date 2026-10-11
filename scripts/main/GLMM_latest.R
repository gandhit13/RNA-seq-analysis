
# 1. Setup ------------------------------------------------------------------------

setwd("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/2_commonOrtho_paj0.5_min10counts/models")
library(tidyverse)
library(lme4)
library(lmerTest)
library(sjPlot)
library(emmeans)
library(broom.mixed)
library(performance)
library(see)
library(predictmeans)
library(ggplot2)
library(glmmTMB)
library(car)
library(DHARMa)
library(glue)
library(ggeffects)

deseq2_dir <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/2_commonOrtho_paj0.5_min10counts"

populations <- tribble(
  ~Lineage, ~deseq2_prefix,
  "AXG",    "axg",
  "AXP",    "axp_WB",
  "AXI",    "axi_WB",
  "AXI",    "axi_PG"
)

tissues <- c("legs", "ovary")
POP_ORDER <- c("axi_PG", "axg", "axp_WB", "axi_WB")


# 2. Load DESeq2 results ------------------------------------------------------------

# Function to load the DESeq2 results
load_deseq2_results <- function(lineage, prefix, tissue) {
  path <- file.path(deseq2_dir, glue::glue("{prefix}_vcf_{tissue}_res_df.csv"))
  
  if (!file.exists(path)) {
    message(glue::glue("  WARNING: {path} not found, skipping"))
    return(NULL)
  }
  read_csv(path, show_col_types = FALSE) %>%
    rename(OG = 1) %>%
    select(OG, log2FoldChange, padj, dominance, baseMean, lfcSE) %>%
    mutate(Lineage = lineage, Population = prefix, Tissue = tissue)
}

heb_raw <- populations %>%
  expand_grid(tissue = tissues) %>%
  pmap_dfr(function(Lineage, deseq2_prefix, tissue)
    load_deseq2_results(Lineage, deseq2_prefix, tissue))

head(heb_raw)
dim(heb_raw) # 37564 x 9
table(heb_raw$Population, heb_raw$Tissue, heb_raw$dominance)  


# 3. Filter to HEB genes -------------------------------------------------------------

# HEB magnitude = |log2FC|; keep only significant (padj<0.05) genes
heb <- heb_raw %>%
  mutate(
    HEB_mag = abs(log2FoldChange),
    significant = padj < 0.05
  ) %>%
  filter(!is.na(padj)) %>%
  mutate(
    direction = case_when(
      str_detect(dominance, "^A") ~ "A_biased",
      str_detect(dominance, "^B") ~ "B_biased",
      dominance == "Nondominant"  ~ "Nondominant",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(significant == TRUE) %>%
  mutate(Population = as.factor(Population), Tissue = as.factor(Tissue))   # needed for predictmeans

dim(heb) # 4386 x 12
head(heb)

heb %>% dplyr::count(Population, Tissue, dominance)
# lower coverage in axi_WB legs than the other groups

# ortholog coverage across the 8 groups
heb %>% dplyr::count(OG) %>% dplyr::count(n)   
# majority are unique to a population x tissue


# 4. Explore data ---------------------------------------------------------------------

# Distribution of HEB_mag - right skewed, bell curve with positive values (right-skewed because few genes will be highly expressed)
ggplot(heb, aes(x = HEB_mag)) + geom_histogram(bins = 100) + facet_wrap(~ direction)

ggplot(heb, aes(x = HEB_mag, fill = direction)) +
  geom_histogram(bins = 50, alpha = 0.7, position = "identity") +
  labs(x = "HEB magnitude (|log2(A/B|)", y = "Number of genes") +
  theme_bw(base_size = 14)

heb %>%
  summarise(mean = mean(HEB_mag), median = median(HEB_mag), 
            sd = sd(HEB_mag), skew = e1071::skewness(HEB_mag)) 

# Group sizes
heb %>% dplyr::count(Population, Tissue, direction)
heb %>% dplyr::count(Lineage, Population)

# HEB variance between populations and tissues as box plot - higher mean and more spread seen for axi_WB
ggplot(heb, aes(x = Population, y = HEB_mag, fill = direction)) +
  geom_boxplot() +
  facet_wrap(~ Tissue)

# HEB_mag variance between populations and tissues as jitter points
ggplot(heb, aes(x = Population, y = HEB_mag, colour = direction)) +
  geom_jitter(alpha = 0.25, position = position_jitterdodge(dodge.width = 0.7, jitter.width = 0.15)) +
  stat_summary(fun = median, geom = "point", size = 3, colour = "black",
               position = position_dodge(width = 0.7)) +
  facet_wrap(~ Tissue) +
  labs(x = NULL, y = "HEB magnitude") +
  theme_bw(base_size = 14) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))


# How many OGs shared across population/tissue combos
heb %>% dplyr::count(OG) %>% dplyr::count(n) ## majority are in 1-4 pop x tissue combinations, only 10 orthologs shared in all 8 groups

# axi_WB has far fewer significant genes than the other populations
heb %>% dplyr::count(Population)

# axi_WB has higher baseMean overall
heb %>% group_by(Population) %>% 
  summarise(median_baseMean = median(baseMean), n = n())

ggplot(heb, aes(x = Population, y = log2(baseMean))) +
  geom_boxplot() +
  theme_bw()

ggplot(heb, aes(x = log2(baseMean))) +
  geom_histogram(bins = 60) +
  facet_wrap(~ Population) +
  theme_bw()

ggplot(heb, aes(x = HEB_mag)) +
  geom_histogram(bins = 60) +
  facet_wrap(~ Population) +
  theme_bw()


# 5. Model trials with pop, tissue, direction ----------------------------------------------------------

# 3-way interaction
m_glmm_dir_int <- glmmTMB(HEB_mag ~ Population * Tissue * direction + log2(baseMean) + (1 | OG),
                          data = heb, family = Gamma(link = "log"))
summary(m_glmm_dir_int)
check_collinearity(m_glmm_dir_int)
Anova(m_glmm_dir_int)


m_glmm_dir_2 <- glmmTMB(HEB_mag ~ (Population + Tissue + direction)^2 + log2(baseMean) + (1 | OG),
                        data = heb, family = Gamma(link = "log"))
summary(m_glmm_dir_2)
Anova(m_glmm_dir_2)

# LRT: does dropping the 3-way interaction cost you fit?
anova(m_glmm_dir_2, m_glmm_dir_int)
AIC(m_glmm_dir_2, m_glmm_dir_int)


m_glmm_dir_3 <- glmmTMB(HEB_mag ~ Population + Tissue + direction + Population:Tissue + Population:direction + log2(baseMean) + (1 | OG),
                        data = heb, family = Gamma(link = "log"))
Anova(m_glmm_dir_3)

# LRT: does dropping Tissue:direction cost you fit?
anova(m_glmm_dir_3, m_glmm_dir_2)
AIC(m_glmm_dir_3, m_glmm_dir_2)


m_glmm_dir_4 <- glmmTMB(HEB_mag ~ Population + Tissue + direction + Population:Tissue + log2(baseMean) + (1 | OG),
                        data = heb, family = Gamma(link = "log"))
Anova(m_glmm_dir_4)

# LRT: does dropping Population:direction cost you fit?
anova(m_glmm_dir_4, m_glmm_dir_3)
AIC(m_glmm_dir_4, m_glmm_dir_3)


m_glmm_dir_5 <- glmmTMB(HEB_mag ~ Population + Tissue + Population:Tissue + log2(baseMean) + (1 | OG),
                        data = heb, family = Gamma(link = "log"))
Anova(m_glmm_dir_5)

# LRT: does dropping the main effect 'direction' cost you fit?
anova(m_glmm_dir_5, m_glmm_dir_4)
AIC(m_glmm_dir_5, m_glmm_dir_4)

check_model(m_glmm_dir_5)
AIC(m_glmm_dir_5)
res <- simulateResiduals(fittedModel = m_glmm_dir_5)
plotResiduals(res, form = heb$Population)
plotResiduals(res, form = heb$Tissue)


# m_glmm_dir_6 
#same fixed structure as _5, adds dispersion formula
m_glmm_dir_6 <- glmmTMB(HEB_mag ~ Population + Tissue + Population:Tissue + log2(baseMean) + (1 | OG),
                        data = heb, family = Gamma(link = "log"), dispformula = ~Population*Tissue)
summary(m_glmm_dir_6)
Anova(m_glmm_dir_6)

# LRT: does modelling dispersion as a function of Population*Tissue improve fit?
anova(m_glmm_dir_5, m_glmm_dir_6)
AIC(m_glmm_dir_5, m_glmm_dir_6)


pdf("model_6/diagnostics_m_glmm_dir_6.pdf", width = 10, height = 15)
check_model(m_glmm_dir_6)
dev.off()

res <- simulateResiduals(fittedModel = m_glmm_dir_6)
plotResiduals(res, form = heb$Population)
plotResiduals(res, form = heb$Tissue)


# m_glmm_dir_7 ------------------------------------------------------------

dir.create("model_7", recursive = TRUE, showWarnings = FALSE)

## m_glmm_dir_7 has m_glmm_dir_4's fixed structure (keeps 'direction' main effect), plus m_glmm_dir_6's dispersion formula 

m_glmm_dir_7 <- glmmTMB(HEB_mag ~ Population + Tissue + direction + Population:Tissue + log2(baseMean) + (1 | OG),
                        data = heb, family = Gamma(link = "log"), dispformula = ~Population*Tissue)
summary(m_glmm_dir_7)
Anova(m_glmm_dir_7)
check_collinearity(m_glmm_dir_7)

# LRT: does adding dispersion structure to the '_4' fixed-effects model improve fit?
anova(m_glmm_dir_4, m_glmm_dir_7)

# LRT: does dropping 'direction' from '_7' cost you fit? (mirrors the m_glmm_dir_6 comparison)
anova(m_glmm_dir_6, m_glmm_dir_7)

pdf("model_7/diagnostics_m_glmm_dir_7.pdf", width = 10, height = 15)
check_model(m_glmm_dir_7)
dev.off()

res <- simulateResiduals(fittedModel = m_glmm_dir_7)
plotResiduals(res, form = heb$Population)
plotResiduals(res, form = heb$Tissue)


aic_table <- AIC(m_glmm_dir_int, m_glmm_dir_2, m_glmm_dir_3, m_glmm_dir_4, m_glmm_dir_5, m_glmm_dir_6, m_glmm_dir_7) %>%
  rownames_to_column("Model") %>%
  arrange(AIC) %>%
  mutate(delta_AIC = AIC - min(AIC))

aic_table


# emmeans / pairwise comparisons -- m_glmm_dir_7 (Population x Tissue + direction, dispformula) --

### a. Marginal emmeans (no interaction) ---------------------------------------

em_population_7 <- emmeans(m_glmm_dir_7, ~ Population, type = "response")
em_population_7
pairs(em_population_7, adjust = "tukey")

em_tissue_7 <- emmeans(m_glmm_dir_7, ~ Tissue, type = "response")
em_tissue_7
pairs(em_tissue_7)

em_direction_7 <- emmeans(m_glmm_dir_7, ~ direction, type = "response")
em_direction_7
pairs(em_direction_7, adjust = "tukey")

write_csv(as.data.frame(pairs(em_population_7, adjust = "tukey")), "model_7/contrasts_population.csv")
write_csv(as.data.frame(pairs(em_tissue_7)), "model_7/contrasts_tissue.csv")
write_csv(as.data.frame(pairs(em_direction_7, adjust = "tukey")), "model_7/contrasts_direction.csv")

### b. Interaction emmeans -------------------------------------------------

# Population | Tissue
em_pop_by_tissue_7 <- emmeans(m_glmm_dir_7, specs = pairwise ~ Population | Tissue,
                              type = "response", infer = TRUE)
em_pop_by_tissue_7$contrasts

# Tissue | Population
em_tissue_by_pop_7 <- emmeans(m_glmm_dir_7, specs = pairwise ~ Tissue | Population,
                              type = "response", infer = TRUE)
em_tissue_by_pop_7$contrasts

write_csv(as.data.frame(em_pop_by_tissue_7$contrasts), "model_7/contrasts_pop_by_tissue.csv")
write_csv(as.data.frame(em_tissue_by_pop_7$contrasts), "model_7/contrasts_tissue_by_pop.csv")


### c. Plots ----------------------------------------------------------------

# Coefficient plot
fig_coef_7 <- sjPlot::plot_model(m_glmm_dir_7, show.values = TRUE, value.offset = 0.3, title = "") +
  theme_bw(base_size = 12) + labs(y = "Estimate (log scale)")
fig_coef_7
ggsave("model_7/m_glmm_dir_7_coefficients.png", fig_coef_7, width = 8, height = 4, dpi = 300)

# Estimated means: Population, marginal
em_pop_df_7 <- as.data.frame(em_population_7)

fig_pop_7 <- ggplot(heb, aes(x = Population, y = HEB_mag)) +
  geom_jitter(alpha = 0.15, width = 0.15, size = 0.8, colour = "grey50") +
  geom_pointrange(data = em_pop_df_7, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL),
                  colour = "black", size = 0.6) +
  labs(x = NULL, y = "HEB magnitude (|log2FoldChange|)") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_pop_7
ggsave("model_7/estimated_means_population.png", fig_pop_7, width = 6, height = 4, dpi = 300)

# Estimated means: direction, marginal
em_dir_df_7 <- as.data.frame(em_direction_7)

fig_dir_7 <- ggplot(heb, aes(x = direction, y = HEB_mag)) +
  geom_jitter(alpha = 0.15, width = 0.15, size = 0.8, colour = "grey50") +
  geom_pointrange(data = em_dir_df_7, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL),
                  colour = "black", size = 0.6) +
  labs(x = NULL, y = "HEB magnitude (|log2FoldChange|)") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_dir_7
ggsave("model_7/estimated_means_direction.png", fig_dir_7, width = 5, height = 4, dpi = 300)

# Estimated means: Population x Tissue interaction
em_int_plot_7 <- emmeans(m_glmm_dir_7, ~ Population * Tissue, type = "response")
em_int_df_7 <- as.data.frame(em_int_plot_7)

fig_poptissue_7 <- ggplot(heb, aes(x = Population, y = HEB_mag, colour = Tissue)) +
  geom_jitter(alpha = 0.15, position = position_jitterdodge(dodge.width = 0.6, jitter.width = 0.15), size = 0.8) +
  geom_pointrange(data = em_int_df_7, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL, group = Tissue),
                  colour = "black", position = position_dodge(width = 0.6), size = 0.6) +
  labs(x = NULL, y = "HEB magnitude (|log2FoldChange|)") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_poptissue_7
ggsave("model_7/estimated_means_pop_by_tissue.png", fig_poptissue_7, width = 8, height = 4, dpi = 300)

# Interaction line plot: Population x Tissue
fig_interaction_7 <- ggplot(em_int_df_7, aes(x = Population, y = response, colour = Tissue, group = Tissue)) +
  geom_line(position = position_dodge(width = 0.2)) +
  geom_point(position = position_dodge(width = 0.2), size = 2) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.15,
                position = position_dodge(width = 0.2)) +
  labs(x = NULL, y = "HEB magnitude (|log2FC|)", colour = "Tissue") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_interaction_7
ggsave("model_7/interaction_plot.png", fig_interaction_7, width = 7, height = 4, dpi = 300)



# m_glmm_dir_8 -----------------------------------------------------------

dir.create("model_8", recursive = TRUE, showWarnings = FALSE)

# m_glmm_dir_7's fixed structure on the high-HEB-magnitude subset (HEB_mag > 1) instead of full 'heb'
heb_hebmag_high <- heb %>% filter(HEB_mag > 1)

dim(heb_hebmag_high)
heb_hebmag_high %>% dplyr::count(Population, Tissue)
heb_hebmag_high %>% dplyr::count(Population, Tissue, direction)

m_glmm_dir_8 <- glmmTMB(HEB_mag ~ Population + Tissue + direction + Population:Tissue + log2(baseMean) + (1 | OG),
                        data = heb_hebmag_high, family = Gamma(link = "log"),
                        dispformula = ~Population*Tissue)

summary(m_glmm_dir_8)
Anova(m_glmm_dir_8)
check_collinearity(m_glmm_dir_8)

pdf("model_8/diagnostics_m_glmm_dir_8.pdf", width = 10, height = 15)
check_model(m_glmm_dir_8)
dev.off()

res8 <- simulateResiduals(fittedModel = m_glmm_dir_8)
plotResiduals(res8, form = heb_hebmag_high$Population)
plotResiduals(res8, form = heb_hebmag_high$Tissue)


# emmeans / pairwise comparisons -- m_glmm_dir_8 (high-HEB-magnitude subset) --

### a. Marginal emmeans (no interaction) ---------------------------------------

em_population_8 <- emmeans(m_glmm_dir_8, ~ Population, type = "response")
em_population_8
pairs(em_population_8, adjust = "tukey")

em_tissue_8 <- emmeans(m_glmm_dir_8, ~ Tissue, type = "response")
em_tissue_8
pairs(em_tissue_8)

em_direction_8 <- emmeans(m_glmm_dir_8, ~ direction, type = "response")
em_direction_8
pairs(em_direction_8, adjust = "tukey")

write_csv(as.data.frame(pairs(em_population_8, adjust = "tukey")), "model_8/contrasts_population.csv")
write_csv(as.data.frame(pairs(em_tissue_8)), "model_8/contrasts_tissue.csv")
write_csv(as.data.frame(pairs(em_direction_8, adjust = "tukey")), "model_8/contrasts_direction.csv")

### b. Interaction emmeans -------------------------------------------------

# Population | Tissue
em_pop_by_tissue_8 <- emmeans(m_glmm_dir_8, specs = pairwise ~ Population | Tissue,
                              type = "response", infer = TRUE)
em_pop_by_tissue_8$contrasts

# Tissue | Population
em_tissue_by_pop_8 <- emmeans(m_glmm_dir_8, specs = pairwise ~ Tissue | Population,
                              type = "response", infer = TRUE)
em_tissue_by_pop_8$contrasts

write_csv(as.data.frame(em_pop_by_tissue_8$contrasts), "model_8/contrasts_pop_by_tissue.csv")
write_csv(as.data.frame(em_tissue_by_pop_8$contrasts), "model_8/contrasts_tissue_by_pop.csv")


### c. Plots ----------------------------------------------------------------

# Coefficient plot
fig_coef_8 <- sjPlot::plot_model(m_glmm_dir_8, show.values = TRUE, value.offset = 0.3, title = "") +
  theme_bw(base_size = 12) + labs(y = "Estimate (log scale)")
fig_coef_8
ggsave("model_8/m_glmm_dir_8_coefficients.png", fig_coef_8, width = 8, height = 4, dpi = 300)

# Estimated means: Population, marginal
em_pop_df_8 <- as.data.frame(em_population_8)

fig_pop_8 <- ggplot(heb_hebmag_high, aes(x = Population, y = HEB_mag)) +
  geom_jitter(alpha = 0.15, width = 0.15, size = 0.8, colour = "grey50") +
  geom_pointrange(data = em_pop_df_8, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL),
                  colour = "black", size = 0.6) +
  labs(x = NULL, y = "HEB magnitude (|log2FoldChange|), HEB_mag > 1") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_pop_8
ggsave("model_8/estimated_means_population.png", fig_pop_8, width = 6, height = 4, dpi = 300)

# Estimated means: direction, marginal
em_dir_df_8 <- as.data.frame(em_direction_8)

fig_dir_8 <- ggplot(heb_hebmag_high, aes(x = direction, y = HEB_mag)) +
  geom_jitter(alpha = 0.15, width = 0.15, size = 0.8, colour = "grey50") +
  geom_pointrange(data = em_dir_df_8, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL),
                  colour = "black", size = 0.6) +
  labs(x = NULL, y = "HEB magnitude (|log2FoldChange|), HEB_mag > 1") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_dir_8
ggsave("model_8/estimated_means_direction.png", fig_dir_8, width = 5, height = 4, dpi = 300)

# Estimated means: Population x Tissue interaction
em_int_plot_8 <- emmeans(m_glmm_dir_8, ~ Population * Tissue, type = "response")
em_int_df_8 <- as.data.frame(em_int_plot_8)

fig_poptissue_8 <- ggplot(heb_hebmag_high, aes(x = Population, y = HEB_mag, colour = Tissue)) +
  geom_jitter(alpha = 0.15, position = position_jitterdodge(dodge.width = 0.6, jitter.width = 0.15), size = 0.8) +
  geom_pointrange(data = em_int_df_8, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL, group = Tissue),
                  colour = "black", position = position_dodge(width = 0.6), size = 0.6) +
  labs(x = NULL, y = "HEB magnitude (|log2FoldChange|), HEB_mag > 1") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_poptissue_8
ggsave("model_8/estimated_means_pop_by_tissue.png", fig_poptissue_8, width = 8, height = 4, dpi = 300)

# Interaction line plot: Population x Tissue
fig_interaction_8 <- ggplot(em_int_df_8, aes(x = Population, y = response, colour = Tissue, group = Tissue)) +
  geom_line(position = position_dodge(width = 0.2)) +
  geom_point(position = position_dodge(width = 0.2), size = 2) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.15,
                position = position_dodge(width = 0.2)) +
  labs(x = NULL, y = "HEB magnitude (|log2FC|), HEB_mag > 1", colour = "Tissue") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_interaction_8
ggsave("model_8/interaction_plot.png", fig_interaction_8, width = 7, height = 4, dpi = 300)



# m_glmm_div with promoter and protein divergence ----------------------------

## Merge HEB with promoter divergence (500bp, Gblocks-cleaned) and dN/dS -----

promoter_div <- read_tsv("/nesi/nobackup/ga02470/rnaseq_map/promoter_divergence/promoter_500bp/3_outputs_gblocks/promoter_divergence_filtered.tsv") %>%
  select(OG, Lineage, tn93_distance)

head(promoter_div)
dim(promoter_div)
table(promoter_div$Lineage)

dnds_div <- read_tsv("/nesi/nobackup/ga02470/rnaseq_map/codeml/parsed_results/2_dNdS_HEB_analysis/codeml_filtered_dNdS.tsv") %>%
  select(OG, Lineage, dN, dS, dN_dS)

head(dnds_div)
dim(dnds_div)
table(dnds_div$Lineage)

heb_div <- heb %>%
  inner_join(promoter_div, by = c("OG", "Lineage")) %>%
  inner_join(dnds_div, by = c("OG", "Lineage"))
# note AXI divergence values match to both axi_WB and axi_PG

colnames(heb_div)
head(heb_div)
dim(heb_div) #2202
dim(heb) #4386
heb_div %>% dplyr::count(Population, Tissue)

# check collinearity between the two divergence measures before modelling
cor.test(heb_div$tn93_distance, heb_div$dN, method = "spearman")
# rho = 0.118 which is weak correlation between promoter_K80 nd dN


## Models ----------------------------------------------------------------------

dir.create("model_divergence", recursive = TRUE, showWarnings = FALSE)

## baseline refit on heb_div (same N as the three below, for fair comparison)
m_glmm_div_base <- glmmTMB(HEB_mag ~ Population * Tissue + direction +
                             log2(baseMean) + (1 | OG),
                           data = heb_div, family = Gamma(link = "log"),
                           dispformula = ~Population*Tissue)

## m_glmm_div_9: promoter divergence only
m_glmm_div_9 <- glmmTMB(HEB_mag ~ Population + Tissue + direction + Population:Tissue +
                          scale(tn93_distance) + log2(baseMean) + (1 | OG),
                        data = heb_div, family = Gamma(link = "log"),
                        dispformula = ~Population*Tissue)

## m_glmm_div_10: dN only
m_glmm_div_10 <- glmmTMB(HEB_mag ~ Population + Tissue + direction + Population:Tissue +
                           scale(dN) + log2(baseMean) + (1 | OG),
                         data = heb_div, family = Gamma(link = "log"),
                         dispformula = ~Population*Tissue)

## m_glmm_div_11: both divergence measures together
m_glmm_div_11 <- glmmTMB(HEB_mag ~ Population + Tissue + direction + Population:Tissue +
                           scale(tn93_distance) + scale(dN) + log2(baseMean) + (1 | OG),
                         data = heb_div, family = Gamma(link = "log"),
                         dispformula = ~Population*Tissue)

summary(m_glmm_div_base)
summary(m_glmm_div_9)
summary(m_glmm_div_10)
summary(m_glmm_div_11)

Anova(m_glmm_div_base)
Anova(m_glmm_div_9)
Anova(m_glmm_div_10)
Anova(m_glmm_div_11)

check_collinearity(m_glmm_div_11)   # confirm k80_distance and dN aren't too correlated to separate cleanly


## LRTs: does each divergence measure earn its place? ------------------------

anova(m_glmm_div_base, m_glmm_div_9)    # does promoter divergence improve fit over baseline?
anova(m_glmm_div_base, m_glmm_div_10)   # does dN improve fit over baseline?
anova(m_glmm_div_9, m_glmm_div_11)      # does dN add anything once promoter divergence is in?
anova(m_glmm_div_10, m_glmm_div_11)     # does promoter divergence add anything once dN is in?

aic_table_div <- AIC(m_glmm_div_base, m_glmm_div_9, m_glmm_div_10, m_glmm_div_11) %>%
  rownames_to_column("Model") %>%
  arrange(AIC) %>%
  mutate(delta_AIC = AIC - min(AIC))

aic_table_div
BIC(m_glmm_div_base, m_glmm_div_9, m_glmm_div_10, m_glmm_div_11)

# Diagnostics on the best-fitting model (update after checking aic_table_div) -

pdf("model_divergence/diagnostics_m_glmm_div_11.pdf", width = 10, height = 15)
check_model(m_glmm_div_11)
dev.off()

res_div <- simulateResiduals(fittedModel = m_glmm_div_11)
plotResiduals(res_div, form = heb_div$Population)
plotResiduals(res_div, form = heb_div$Tissue)

# Pull the scale(dN) coefficient from m_glmm_div_10 (dN-only model)
fixef(m_glmm_div_10)$cond["scale(dN)"]
confint(m_glmm_div_10, parm = "scale(dN)") # CI on the log scale

# Back-transform: since family=Gamma(link="log"), exponentiate to get the multiplicative effect on HEB_mag per 1-SD increase in dN
exp(fixef(m_glmm_div_10)$cond["scale(dN)"])
exp(confint(m_glmm_div_10, parm = "scale(dN)")) 
# shows 1-SD increase in dN is associated with ~3.8% increase in HEB magnitude


library(ggeffects)

pred_dN <- ggpredict(m_glmm_div_10, terms = "dN [all]")

fig_dN_effect_raw <- ggplot() +
  geom_jitter(data = heb_div, aes(x = dN, y = HEB_mag), alpha = 0.15, size = 0.8, colour = "grey50") +
  geom_line(data = pred_dN, aes(x = x, y = predicted), colour = "#4472C4", linewidth = 0.9) +
  geom_ribbon(data = pred_dN, aes(x = x, ymin = conf.low, ymax = conf.high), alpha = 0.2, fill = "#4472C4") +
  labs(x = "dN", y = "HEB magnitude (|log2FC|)",
       title = "Predicted effect of dN on HEB magnitude") +
  theme_bw(base_size = 12)

fig_dN_effect_raw
ggsave("model_divergence/predicted_HEB_vs_dN_with_raw.png", fig_dN_effect_raw, width = 6, height = 4, dpi = 300)

#pred_dN_bypop <- ggpredict(m_glmm_div_10, terms = c("dN [all]", "Population"))
#plot(pred_dN_bypop)


## Merge HEB with 1000bp promoter divergence (TN93) and dN/dS -----

promoter_div_1000 <- read_tsv("/nesi/nobackup/ga02470/rnaseq_map/promoter_divergence/promoter_1000bp/3_outputs_gblocks/promoter_divergence_filtered.tsv") %>%
  select(OG, Lineage, tn93_distance)

heb_div_1000 <- heb %>%
  inner_join(promoter_div_1000, by = c("OG", "Lineage")) %>%
  inner_join(dnds_div, by = c("OG", "Lineage"))

dim(heb_div_1000) #2010
heb_div_1000$OG %>% unique %>% length #1055
cor.test(heb_div_1000$tn93_distance, heb_div_1000$dN, method = "spearman") #0.09

m_glmm_div_12 <- glmmTMB(HEB_mag ~ Population + Tissue + direction + Population:Tissue +
                           scale(tn93_distance) + scale(dN) + log2(baseMean) + (1 | OG),
                         data = heb_div_1000, family = Gamma(link = "log"),
                         dispformula = ~Population*Tissue)

Anova(m_glmm_div_12)
check_collinearity(m_glmm_div_12)
AIC(m_glmm_div_12)
BIC(m_glmm_div_12)


## Merge HEB with 2000bp promoter divergence (TN93) and dN/dS -----

promoter_div_2000 <- read_tsv("/nesi/nobackup/ga02470/rnaseq_map/promoter_divergence/promoter_2000bp/3_outputs_gblocks/promoter_divergence_filtered.tsv") %>%
  select(OG, Lineage, tn93_distance)

heb_div_2000 <- heb %>%
  inner_join(promoter_div_2000, by = c("OG", "Lineage")) %>%
  inner_join(dnds_div, by = c("OG", "Lineage"))

dim(heb_div_2000) #2158
cor.test(heb_div_2000$tn93_distance, heb_div_2000$dN, method = "spearman") #0.04

m_glmm_div_13 <- glmmTMB(HEB_mag ~ Population + Tissue + direction + Population:Tissue +
                           scale(tn93_distance) + scale(dN) + log2(baseMean) + (1 | OG),
                         data = heb_div_2000, family = Gamma(link = "log"),
                         dispformula = ~Population*Tissue)

Anova(m_glmm_div_13)
check_collinearity(m_glmm_div_13)
AIC(m_glmm_div_13)
BIC(m_glmm_div_13)


# emmeans / pairwise comparisons -- m_glmm_div_13 (2000bp promoter divergence + dN, dispformula) --

dir.create("model_div_13", recursive = TRUE, showWarnings = FALSE)

pdf("model_div_13/diagnostics_m_glmm_div_13.pdf", width = 10, height = 15)
check_model(m_glmm_div_13)
dev.off()


### a. Marginal emmeans (no interaction) ---------------------------------------

em_population_13 <- emmeans(m_glmm_div_13, ~ Population, type = "response")
em_population_13
pairs(em_population_13, adjust = "tukey")

em_tissue_13 <- emmeans(m_glmm_div_13, ~ Tissue, type = "response")
em_tissue_13
pairs(em_tissue_13)

em_direction_13 <- emmeans(m_glmm_div_13, ~ direction, type = "response")
em_direction_13
pairs(em_direction_13, adjust = "tukey")

write_csv(as.data.frame(pairs(em_population_13, adjust = "tukey")), "model_div_13/contrasts_population.csv")
write_csv(as.data.frame(pairs(em_tissue_13)), "model_div_13/contrasts_tissue.csv")
write_csv(as.data.frame(pairs(em_direction_13, adjust = "tukey")), "model_div_13/contrasts_direction.csv")

### b. Interaction emmeans -------------------------------------------------

# Population | Tissue
em_pop_by_tissue_13 <- emmeans(m_glmm_div_13, specs = pairwise ~ Population | Tissue,
                               type = "response", infer = TRUE)
em_pop_by_tissue_13$contrasts

# Tissue | Population
em_tissue_by_pop_13 <- emmeans(m_glmm_div_13, specs = pairwise ~ Tissue | Population,
                               type = "response", infer = TRUE)
em_tissue_by_pop_13$contrasts

write_csv(as.data.frame(em_pop_by_tissue_13$contrasts), "model_div_13/contrasts_pop_by_tissue.csv")
write_csv(as.data.frame(em_tissue_by_pop_13$contrasts), "model_div_13/contrasts_tissue_by_pop.csv")

### c. Coefficient and estimated-means plots --------------------------------

# Coefficient plot
fig_coef_13 <- sjPlot::plot_model(m_glmm_div_13, show.values = TRUE, value.offset = 0.3, title = "") +
  theme_bw(base_size = 12) + labs(y = "Estimate (log scale)")
fig_coef_13
ggsave("model_div_13/m_glmm_div_13_coefficients.png", fig_coef_13, width = 8, height = 4, dpi = 300)

# Estimated means: Population, marginal
em_pop_df_13 <- as.data.frame(em_population_13)

fig_pop_13 <- ggplot(heb_div_2000, aes(x = Population, y = HEB_mag)) +
  geom_jitter(alpha = 0.15, width = 0.15, size = 0.8, colour = "grey50") +
  geom_pointrange(data = em_pop_df_13, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL),
                  colour = "black", size = 0.6) +
  labs(x = NULL, y = "HEB magnitude (|log2FoldChange|)") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_pop_13
ggsave("model_div_13/estimated_means_population.png", fig_pop_13, width = 6, height = 4, dpi = 300)

# Estimated means: direction, marginal
em_dir_df_13 <- as.data.frame(em_direction_13)

fig_dir_13 <- ggplot(heb_div_2000, aes(x = direction, y = HEB_mag)) +
  geom_jitter(alpha = 0.15, width = 0.15, size = 0.8, colour = "grey50") +
  geom_pointrange(data = em_dir_df_13, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL),
                  colour = "black", size = 0.6) +
  labs(x = NULL, y = "HEB magnitude (|log2FoldChange|)") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_dir_13
ggsave("model_div_13/estimated_means_direction.png", fig_dir_13, width = 5, height = 4, dpi = 300)

# Estimated means: Population x Tissue interaction
em_int_plot_13 <- emmeans(m_glmm_div_13, ~ Population * Tissue, type = "response")
em_int_df_13 <- as.data.frame(em_int_plot_13)

fig_poptissue_13 <- ggplot(heb_div_2000, aes(x = Population, y = HEB_mag, colour = Tissue)) +
  geom_jitter(alpha = 0.15, position = position_jitterdodge(dodge.width = 0.6, jitter.width = 0.15), size = 0.8) +
  geom_pointrange(data = em_int_df_13, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL, group = Tissue),
                  colour = "black", position = position_dodge(width = 0.6), size = 0.6) +
  labs(x = NULL, y = "HEB magnitude (|log2FoldChange|)") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_poptissue_13
ggsave("model_div_13/estimated_means_pop_by_tissue.png", fig_poptissue_13, width = 8, height = 4, dpi = 300)

# Interaction line plot: Population x Tissue
fig_interaction_13 <- ggplot(em_int_df_13, aes(x = Population, y = response, colour = Tissue, group = Tissue)) +
  geom_line(position = position_dodge(width = 0.2)) +
  geom_point(position = position_dodge(width = 0.2), size = 2) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.15,
                position = position_dodge(width = 0.2)) +
  labs(x = NULL, y = "HEB magnitude (|log2FC|)", colour = "Tissue") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_interaction_13
ggsave("model_div_13/interaction_plot.png", fig_interaction_13, width = 7, height = 4, dpi = 300)

### d. Continuous predictor effects: dN and 2000bp promoter TN93 divergence --

library(ggeffects)

# dN
pred_dN_13 <- ggpredict(m_glmm_div_13, terms = "dN [all]")

coef_dN_13 <- fixef(m_glmm_div_13)$cond["scale(dN)"]
ci_dN_13 <- confint(m_glmm_div_13, parm = "scale(dN)")
anova_13 <- Anova(m_glmm_div_13)
label_dN_13 <- glue("\u03B2 (scaled) = {round(coef_dN_13, 3)}\n95% CI [{round(ci_dN_13[1],3)}, {round(ci_dN_13[2],3)}]\n\u03C7\u00B2(1) = {round(anova_13['scale(dN)','Chisq'],2)}, P = {format_pval_full(anova_13['scale(dN)','Pr(>Chisq)'])}")

fig_dN_13 <- ggplot() +
  geom_jitter(data = heb_div_2000, aes(x = dN, y = HEB_mag), alpha = 0.15, size = 0.8, colour = "grey50") +
  geom_line(data = pred_dN_13, aes(x = x, y = predicted), colour = "#4472C4", linewidth = 0.9) +
  geom_ribbon(data = pred_dN_13, aes(x = x, ymin = conf.low, ymax = conf.high), alpha = 0.2, fill = "#4472C4") +
  annotate("text", x = Inf, y = Inf, label = label_dN_13, hjust = 1.05, vjust = 1.1,
           size = 3.4, fontface = "italic", lineheight = 0.9) +
  labs(x = "dN", y = "HEB magnitude (|log2FC|)",
       title = "Effect of dN on HEB magnitude (2000bp model)") +
  theme_bw(base_size = 12)
fig_dN_13
ggsave("model_div_13/predicted_HEB_vs_dN.png", fig_dN_13, width = 7, height = 5, dpi = 300)

# 2000bp promoter TN93 distance
pred_tn93_13 <- ggpredict(m_glmm_div_13, terms = "tn93_distance [all]")

coef_tn93_13 <- fixef(m_glmm_div_13)$cond["scale(tn93_distance)"]
ci_tn93_13 <- confint(m_glmm_div_13, parm = "scale(tn93_distance)")
label_tn93_13 <- glue("\u03B2 (scaled) = {round(coef_tn93_13, 3)}\n95% CI [{round(ci_tn93_13[1],3)}, {round(ci_tn93_13[2],3)}]\n\u03C7\u00B2(1) = {round(anova_13['scale(tn93_distance)','Chisq'],2)}, P = {format_pval_full(anova_13['scale(tn93_distance)','Pr(>Chisq)'])}")

fig_tn93_13 <- ggplot() +
  geom_jitter(data = heb_div_2000, aes(x = tn93_distance, y = HEB_mag), alpha = 0.15, size = 0.8, colour = "grey50") +
  geom_line(data = pred_tn93_13, aes(x = x, y = predicted), colour = "#B0413E", linewidth = 0.9) +
  geom_ribbon(data = pred_tn93_13, aes(x = x, ymin = conf.low, ymax = conf.high), alpha = 0.2, fill = "#B0413E") +
  annotate("text", x = Inf, y = Inf, label = label_tn93_13, hjust = 1.05, vjust = 1.1,
           size = 3.4, fontface = "italic", lineheight = 0.9) +
  labs(x = "promoter TN93 distance (2000bp)", y = "HEB magnitude (|log2FC|)",
       title = "Effect of promoter divergence on HEB magnitude (2000bp model)") +
  theme_bw(base_size = 12)
fig_tn93_13
ggsave("model_div_13/predicted_HEB_vs_tn93.png", fig_tn93_13, width = 7, height = 5, dpi = 300)



# m_glmm_div_14 with dN_dS and 2000bp promoter ----------------------------

m_glmm_div_14 <- glmmTMB(HEB_mag ~ Population + Tissue + direction + Population:Tissue +
                           scale(tn93_distance) + scale(dN_dS) + log2(baseMean) + (1 | OG),
                         data = heb_div_2000, family = Gamma(link = "log"),
                         dispformula = ~Population*Tissue)

Anova(m_glmm_div_14)
check_collinearity(m_glmm_div_14)
AIC(m_glmm_div_14)
BIC(m_glmm_div_14)

cor.test(heb_div_2000$tn93_distance, heb_div_2000$dN_dS, method = "spearman") #low negative correlation = -0.07



# m_glmm_15 all genes HEB -------------------------------------------------

dir.create("model_15", recursive = TRUE, showWarnings = FALSE)

head(heb_raw)
dim(heb_raw) # 23416 x 9

# Build the all-genes dataset, mirroring the 'heb' construction but WITHOUT filtering to significant == TRUE
heb_all <- heb_raw %>%
  mutate(
    all_genes_HEB_mag = abs(log2FoldChange),
    significant = padj < 0.05
  ) %>%
  filter(!is.na(padj)) %>%
  mutate(
    direction = case_when(
      log2FoldChange > 0  ~ "A_biased",
      log2FoldChange < 0  ~ "B_biased",
      TRUE ~ NA_character_   # covers log2FoldChange == 0 exactly, if any
    )
  ) %>%
  mutate(Population = as.factor(Population), Tissue = as.factor(Tissue))

dim(heb_all) #23263 x 12
dim(heb) # 4,386 x 12
heb_all$OG %>% unique %>% length #4,182
heb$OG %>% unique %>% length #2,035

heb_all %>% dplyr::count(Population, Tissue, direction)
heb_all %>% dplyr::count(significant) 
heb_all$Population <- factor(as.character(heb_all$Population), levels = POP_ORDER)

# Create base model
m_glmm_15 <- glmmTMB(all_genes_HEB_mag ~ Population * Tissue + direction + log2(baseMean) + (1 | OG),
                     data = heb_all, family = Gamma(link = "log"),
                     dispformula = ~Population*Tissue)

summary(m_glmm_15)
Anova(m_glmm_15)
check_collinearity(m_glmm_15)
AIC(m_glmm_15)
BIC(m_glmm_15)

pdf("model_15/diagnostics_m_glmm_15.pdf", width = 10, height = 15)
check_model(m_glmm_15)
dev.off()

res_15 <- simulateResiduals(fittedModel = m_glmm_15)
plotResiduals(res_15, form = heb_all$Population)
plotResiduals(res_15, form = heb_all$Tissue)


# emmeans / pairwise comparisons -- m_glmm_dir_7 (Population x Tissue + direction, dispformula) --

### a. Marginal emmeans (no interaction) ---------------------------------------

em_population_15 <- emmeans(m_glmm_15, ~ Population, type = "response")
em_population_15
pairs(em_population_15, adjust = "tukey")

em_tissue_15 <- emmeans(m_glmm_15, ~ Tissue, type = "response")
em_tissue_15
pairs(em_tissue_15)

em_direction_15 <- emmeans(m_glmm_15, ~ direction, type = "response")
em_direction_15
pairs(em_direction_15, adjust = "tukey")

write_csv(as.data.frame(pairs(em_population_15, adjust = "tukey")), "model_15/contrasts_population.csv")
write_csv(as.data.frame(pairs(em_tissue_15)), "model_15/contrasts_tissue.csv")
write_csv(as.data.frame(pairs(em_direction_15, adjust = "tukey")), "model_15/contrasts_direction.csv")

### b. Interaction emmeans -------------------------------------------------

# Population | Tissue
em_pop_by_tissue_15 <- emmeans(m_glmm_15, specs = pairwise ~ Population | Tissue,
                               type = "response", infer = TRUE)
em_pop_by_tissue_15$contrasts

# Tissue | Population
em_tissue_by_pop_15 <- emmeans(m_glmm_15, specs = pairwise ~ Tissue | Population,
                               type = "response", infer = TRUE)
em_tissue_by_pop_15$contrasts

write_csv(as.data.frame(em_pop_by_tissue_15$contrasts), "model_15/contrasts_pop_by_tissue.csv")
write_csv(as.data.frame(em_tissue_by_pop_15$contrasts), "model_15/contrasts_tissue_by_pop.csv")


### c. Plots ----------------------------------------------------------------

# Coefficient plot
fig_coef_15 <- sjPlot::plot_model(m_glmm_15, show.values = TRUE, value.offset = 0.3, title = "") +
  theme_bw(base_size = 12) + labs(y = "Estimate (log scale)")
fig_coef_15
ggsave("model_15/m_glmm_15_coefficients.png", fig_coef_15, width = 8, height = 4, dpi = 300)

# Estimated means: Population, marginal
em_pop_df_15 <- as.data.frame(em_population_15)

fig_pop_15 <- ggplot(heb_all, aes(x = Population, y = all_genes_HEB_mag)) +
  geom_jitter(alpha = 0.15, width = 0.15, size = 0.8, colour = "grey50") +
  geom_pointrange(data = em_pop_df_15, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL),
                  colour = "black", size = 0.6) +
  labs(x = NULL, y = "HEB magnitude (|log2FoldChange|), all genes") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_pop_15
ggsave("model_15/estimated_means_population.png", fig_pop_15, width = 6, height = 4, dpi = 300)

# Estimated means: direction, marginal
em_dir_df_15 <- as.data.frame(em_direction_15)

fig_dir_15 <- ggplot(heb_all, aes(x = direction, y = all_genes_HEB_mag)) +
  geom_jitter(alpha = 0.15, width = 0.15, size = 0.8, colour = "grey50") +
  geom_pointrange(data = em_dir_df_15, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL),
                  colour = "black", size = 0.6) +
  labs(x = NULL, y = "HEB magnitude (|log2FoldChange|), all genes") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_dir_15
ggsave("model_15/estimated_means_direction.png", fig_dir_15, width = 5, height = 4, dpi = 300)

# Estimated means: Population x Tissue interaction
em_int_plot_15 <- emmeans(m_glmm_15, ~ Population * Tissue, type = "response")
em_int_df_15 <- as.data.frame(em_int_plot_15)

fig_poptissue_15 <- ggplot(heb_all, aes(x = Population, y = all_genes_HEB_mag, colour = Tissue)) +
  geom_jitter(alpha = 0.15, position = position_jitterdodge(dodge.width = 0.6, jitter.width = 0.15), size = 0.8) +
  geom_pointrange(data = em_int_df_15, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL, group = Tissue),
                  colour = "black", position = position_dodge(width = 0.6), size = 0.6) +
  labs(x = NULL, y = "HEB magnitude (|log2FoldChange|), all genes") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_poptissue_15
ggsave("model_15/estimated_means_pop_by_tissue.png", fig_poptissue_15, width = 8, height = 4, dpi = 300)

# Interaction line plot: Population x Tissue
fig_interaction_15 <- ggplot(em_int_df_15, aes(x = Population, y = response, colour = Tissue, group = Tissue)) +
  geom_line(position = position_dodge(width = 0.2)) +
  geom_point(position = position_dodge(width = 0.2), size = 2) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.15,
                position = position_dodge(width = 0.2)) +
  labs(x = NULL, y = "HEB magnitude (|log2FC|), all genes", colour = "Tissue") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_interaction_15
ggsave("model_15/interaction_plot.png", fig_interaction_15, width = 7, height = 4, dpi = 300)



# m_glmm_16 ----------------------------------------------------------------
# all genes, with 2000bp promoter divergence + dN

dir.create("model_16", recursive = TRUE, showWarnings = FALSE)

## Merge heb_all with 2000bp promoter divergence (TN93) and dN/dS -----

promoter_div_2000 <- read_tsv("/nesi/nobackup/ga02470/rnaseq_map/promoter_divergence/promoter_2000bp/3_outputs_gblocks/promoter_divergence_filtered.tsv") %>%
  select(OG, Lineage, tn93_distance)

dnds_div <- read_tsv("/nesi/nobackup/ga02470/rnaseq_map/codeml/parsed_results/2_dNdS_HEB_analysis/codeml_filtered_dNdS.tsv") %>%
  select(OG, Lineage, dN, dS, dN_dS)

heb_all_div_2000 <- heb_all %>%
  inner_join(promoter_div_2000, by = c("OG", "Lineage")) %>%
  inner_join(dnds_div, by = c("OG", "Lineage"))
heb_all_div_2000$Population <- factor(as.character(heb_all_div_2000$Population), levels = POP_ORDER)

dim(heb_all_div_2000) #11438
dim(heb_all)   # 23263
heb_all_div_2000$OG %>% unique %>% length #2639
heb_all$OG %>% unique %>% length #4182

heb_all_div_2000 %>% dplyr::count(Population, Tissue)

cor.test(heb_all_div_2000$tn93_distance, heb_all_div_2000$dN, method = "spearman") #0.01559287 

## Model -------------------------------------------------------------------

m_glmm_16 <- glmmTMB(all_genes_HEB_mag ~ Population * Tissue +
                       scale(tn93_distance) + scale(dN) + log2(baseMean) + (1 | OG),
                     data = heb_all_div_2000, family = Gamma(link = "log"),
                     dispformula = ~Population*Tissue)

summary(m_glmm_16)
Anova(m_glmm_16)
check_collinearity(m_glmm_16)
AIC(m_glmm_16)
BIC(m_glmm_16)

pdf("model_16/diagnostics_m_glmm_16.pdf", width = 10, height = 15)
check_model(m_glmm_16)
dev.off()

res_16 <- simulateResiduals(fittedModel = m_glmm_16)
plotResiduals(res_16, form = heb_all_div_2000$Population)
plotResiduals(res_16, form = heb_all_div_2000$Tissue)

## emmeans / pairwise comparisons -- m_glmm_16 --------------------------------

### a. Marginal emmeans (no interaction) ---------------------------------------

em_population_16 <- emmeans(m_glmm_16, ~ Population, type = "response")
em_population_16
pairs(em_population_16, adjust = "tukey")

em_tissue_16 <- emmeans(m_glmm_16, ~ Tissue, type = "response")
em_tissue_16
pairs(em_tissue_16)

write_csv(as.data.frame(pairs(em_population_16, adjust = "tukey")), "model_16/contrasts_population.csv")
write_csv(as.data.frame(pairs(em_tissue_16)), "model_16/contrasts_tissue.csv")

### b. Interaction emmeans -------------------------------------------------

# Population | Tissue
em_pop_by_tissue_16 <- emmeans(m_glmm_16, specs = pairwise ~ Population | Tissue,
                               type = "response", infer = TRUE)
em_pop_by_tissue_16$contrasts

# Tissue | Population
em_tissue_by_pop_16 <- emmeans(m_glmm_16, specs = pairwise ~ Tissue | Population,
                               type = "response", infer = TRUE)
em_tissue_by_pop_16$contrasts

write_csv(as.data.frame(em_pop_by_tissue_16$contrasts), "model_16/contrasts_pop_by_tissue.csv")
write_csv(as.data.frame(em_tissue_by_pop_16$contrasts), "model_16/contrasts_tissue_by_pop.csv")


### c. Coefficient and estimated-means plots --------------------------------

# Coefficient plot
fig_coef_16 <- sjPlot::plot_model(m_glmm_16, show.values = TRUE, value.offset = 0.3, title = "") +
  theme_bw(base_size = 12) + labs(y = "Estimate (log scale)")
fig_coef_16
ggsave("model_16/m_glmm_16_coefficients.png", fig_coef_16, width = 8, height = 4, dpi = 300)

# Estimated means: Population, marginal
em_pop_df_16 <- as.data.frame(em_population_16)

fig_pop_16 <- ggplot(heb_all_div_2000, aes(x = Population, y = all_genes_HEB_mag)) +
  geom_jitter(alpha = 0.15, width = 0.15, size = 0.8, colour = "grey50") +
  geom_pointrange(data = em_pop_df_16, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL),
                  colour = "black", size = 0.6) +
  labs(x = NULL, y = "HEB magnitude (|log2FoldChange|), all genes") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_pop_16
ggsave("model_16/estimated_means_population.png", fig_pop_16, width = 6, height = 4, dpi = 300)

# Estimated means: Population x Tissue interaction
em_int_plot_16 <- emmeans(m_glmm_16, ~ Population * Tissue, type = "response")
em_int_df_16 <- as.data.frame(em_int_plot_16)

fig_poptissue_16 <- ggplot(heb_all_div_2000, aes(x = Population, y = all_genes_HEB_mag, colour = Tissue)) +
  geom_jitter(alpha = 0.15, position = position_jitterdodge(dodge.width = 0.6, jitter.width = 0.15), size = 0.8) +
  geom_pointrange(data = em_int_df_16, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL, group = Tissue),
                  colour = "black", position = position_dodge(width = 0.6), size = 0.6) +
  labs(x = NULL, y = "HEB magnitude (|log2FoldChange|), all genes") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_poptissue_16
ggsave("model_16/estimated_means_pop_by_tissue.png", fig_poptissue_16, width = 8, height = 4, dpi = 300)

# Interaction line plot: Population x Tissue
fig_interaction_16 <- ggplot(em_int_df_16, aes(x = Population, y = response, colour = Tissue, group = Tissue)) +
  geom_line(position = position_dodge(width = 0.2)) +
  geom_point(position = position_dodge(width = 0.2), size = 2) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.15,
                position = position_dodge(width = 0.2)) +
  labs(x = NULL, y = "HEB magnitude (|log2FC|), all genes", colour = "Tissue") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_interaction_16
ggsave("model_16/interaction_plot.png", fig_interaction_16, width = 7, height = 4, dpi = 300)


### d. Continuous predictor effects: dN and 2000bp promoter TN93 divergence --

anova_16 <- Anova(m_glmm_16)

# dN
pred_dN_16 <- ggpredict(m_glmm_16, terms = "dN [all]")

coef_dN_16 <- fixef(m_glmm_16)$cond["scale(dN)"]
ci_dN_16 <- confint(m_glmm_16, parm = "scale(dN)")
label_dN_16 <- glue("\u03B2 (scaled) = {round(coef_dN_16, 3)}\n95% CI [{round(ci_dN_16[1],3)}, {round(ci_dN_16[2],3)}]\n\u03C7\u00B2(1) = {round(anova_16['scale(dN)','Chisq'],2)}, P = {format_pval_full(anova_16['scale(dN)','Pr(>Chisq)'])}")

fig_dN_16 <- ggplot() +
  geom_point(data = heb_all_div_2000, aes(x = dN, y = all_genes_HEB_mag), alpha = 0.15, size = 0.8, colour = "grey50") +
  geom_line(data = pred_dN_16, aes(x = x, y = predicted), colour = "#4472C4", linewidth = 0.9) +
  geom_ribbon(data = pred_dN_16, aes(x = x, ymin = conf.low, ymax = conf.high), alpha = 0.2, fill = "#4472C4") +
  annotate("text", x = Inf, y = Inf, label = label_dN_16, hjust = 1.05, vjust = 1.1,
           size = 3.4, fontface = "italic", lineheight = 0.9) +
  labs(x = "dN", y = "HEB magnitude (|log2FC|), all genes",
       title = "Effect of dN on HEB magnitude, all genes (2000bp model)") +
  theme_bw(base_size = 12)
fig_dN_16
ggsave("model_16/predicted_HEB_vs_dN.png", fig_dN_16, width = 7, height = 5, dpi = 300)

# 2000bp promoter TN93 distance
pred_tn93_16 <- ggpredict(m_glmm_16, terms = "tn93_distance [all]")

coef_tn93_16 <- fixef(m_glmm_16)$cond["scale(tn93_distance)"]
ci_tn93_16 <- confint(m_glmm_16, parm = "scale(tn93_distance)")
label_tn93_16 <- glue("\u03B2 (scaled) = {round(coef_tn93_16, 3)}\n95% CI [{round(ci_tn93_16[1],3)}, {round(ci_tn93_16[2],3)}]\n\u03C7\u00B2(1) = {round(anova_16['scale(tn93_distance)','Chisq'],2)}, P = {format_pval_full(anova_16['scale(tn93_distance)','Pr(>Chisq)'])}")

fig_tn93_16 <- ggplot() +
  geom_point(data = heb_all_div_2000, aes(x = tn93_distance, y = all_genes_HEB_mag), alpha = 0.15, size = 0.8, colour = "grey50") +
  geom_line(data = pred_tn93_16, aes(x = x, y = predicted), colour = "#B0413E", linewidth = 0.9) +
  geom_ribbon(data = pred_tn93_16, aes(x = x, ymin = conf.low, ymax = conf.high), alpha = 0.2, fill = "#B0413E") +
  annotate("text", x = Inf, y = Inf, label = label_tn93_16, hjust = 1.05, vjust = 1.1,
           size = 3.4, fontface = "italic", lineheight = 0.9) +
  labs(x = "promoter TN93 distance (2000bp)", y = "HEB magnitude (|log2FC|), all genes",
       title = "Effect of promoter divergence on HEB magnitude, all genes (2000bp model)") +
  theme_bw(base_size = 12)
fig_tn93_16
ggsave("model_16/predicted_HEB_vs_tn93.png", fig_tn93_16, width = 7, height = 5, dpi = 300)


# m_glmm_17 ---------------------------------------------------------------------
# all genes, dN only (no promoter divergence, no direction

dir.create("model_17", recursive = TRUE, showWarnings = FALSE)

## Merge heb_all with dN/dS only -----

heb_all_dn <- heb_all %>%
  inner_join(dnds_div, by = c("OG", "Lineage"))

dim(heb_all_dn) #23244
dim(heb_all) #23263
heb_all_dn$OG %>% unique %>% length
heb_all_dn %>% dplyr::count(Population, Tissue)
heb_all_dn$Population <- factor(as.character(heb_all_dn$Population), levels = POP_ORDER)


## Model -------------------------------------------------------------------

m_glmm_17 <- glmmTMB(all_genes_HEB_mag ~ Population * Tissue +
                       scale(dN) + log2(baseMean) + (1 | OG),
                     data = heb_all_dn, family = Gamma(link = "log"),
                     dispformula = ~Population*Tissue)

summary(m_glmm_17)
Anova(m_glmm_17)
check_collinearity(m_glmm_17)
AIC(m_glmm_17)
BIC(m_glmm_17)

pdf("model_17/diagnostics_m_glmm_17.pdf", width = 10, height = 15)
check_model(m_glmm_17)
dev.off()

res_17 <- simulateResiduals(fittedModel = m_glmm_17)
plotResiduals(res_17, form = heb_all_dn$Population)
plotResiduals(res_17, form = heb_all_dn$Tissue)


## emmeans / pairwise comparisons -- m_glmm_17 --------------------------------

### a. Marginal emmeans (no interaction) ---------------------------------------

em_population_17 <- emmeans(m_glmm_17, ~ Population, type = "response")
em_population_17
pairs(em_population_17, adjust = "tukey")

em_tissue_17 <- emmeans(m_glmm_17, ~ Tissue, type = "response")
em_tissue_17
pairs(em_tissue_17)

write_csv(as.data.frame(pairs(em_population_17, adjust = "tukey")), "model_17/contrasts_population.csv")
write_csv(as.data.frame(pairs(em_tissue_17)), "model_17/contrasts_tissue.csv")

### b. Interaction emmeans -------------------------------------------------

# Population | Tissue
em_pop_by_tissue_17 <- emmeans(m_glmm_17, specs = pairwise ~ Population | Tissue,
                               type = "response", infer = TRUE)
em_pop_by_tissue_17$contrasts

# Tissue | Population
em_tissue_by_pop_17 <- emmeans(m_glmm_17, specs = pairwise ~ Tissue | Population,
                               type = "response", infer = TRUE)
em_tissue_by_pop_17$contrasts

write_csv(as.data.frame(em_pop_by_tissue_17$contrasts), "model_17/contrasts_pop_by_tissue.csv")
write_csv(as.data.frame(em_tissue_by_pop_17$contrasts), "model_17/contrasts_tissue_by_pop.csv")


### c. Coefficient and estimated-means plots --------------------------------

# Coefficient plot
fig_coef_17 <- sjPlot::plot_model(m_glmm_17, show.values = TRUE, value.offset = 0.3, title = "") +
  theme_bw(base_size = 12) + labs(y = "Estimate (log scale)")
fig_coef_17
ggsave("model_17/m_glmm_17_coefficients.png", fig_coef_17, width = 8, height = 8, dpi = 300)

# Estimated means: Population, marginal
em_pop_df_17 <- as.data.frame(em_population_17)

fig_pop_17 <- ggplot(heb_all_dn, aes(x = Population, y = all_genes_HEB_mag)) +
  geom_jitter(alpha = 0.15, width = 0.15, size = 0.8, colour = "grey50") +
  geom_pointrange(data = em_pop_df_17, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL),
                  colour = "black", size = 0.6) +
  labs(x = NULL, y = "HEB magnitude (|log2FoldChange|), all genes") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_pop_17
ggsave("model_17/estimated_means_population.png", fig_pop_17, width = 6, height = 4, dpi = 300)

# Estimated means: Population x Tissue interaction
em_int_plot_17 <- emmeans(m_glmm_17, ~ Population * Tissue, type = "response")
em_int_df_17 <- as.data.frame(em_int_plot_17)

fig_poptissue_17 <- ggplot(heb_all_dn, aes(x = Population, y = all_genes_HEB_mag, colour = Tissue)) +
  geom_jitter(alpha = 0.15, position = position_jitterdodge(dodge.width = 0.6, jitter.width = 0.15), size = 0.8) +
  geom_pointrange(data = em_int_df_17, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL, group = Tissue),
                  colour = "black", position = position_dodge(width = 0.6), size = 0.6) +
  labs(x = NULL, y = "HEB magnitude (|log2FoldChange|), all genes") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_poptissue_17
ggsave("model_17/estimated_means_pop_by_tissue.png", fig_poptissue_17, width = 8, height = 4, dpi = 300)

# Interaction line plot: Population x Tissue
fig_interaction_17 <- ggplot(em_int_df_17, aes(x = Population, y = response, colour = Tissue, group = Tissue)) +
  geom_line(position = position_dodge(width = 0.2)) +
  geom_point(position = position_dodge(width = 0.2), size = 2) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.15,
                position = position_dodge(width = 0.2)) +
  labs(x = NULL, y = "HEB magnitude (|log2FC|), all genes", colour = "Tissue") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_interaction_17
ggsave("model_17/interaction_plot.png", fig_interaction_17, width = 7, height = 4, dpi = 300)



### d. Continuous predictor effect: dN ---------------------------------------

anova_17 <- Anova(m_glmm_17)

pred_dN_17 <- ggpredict(m_glmm_17, terms = "dN [all]")

coef_dN_17 <- fixef(m_glmm_17)$cond["scale(dN)"]
ci_dN_17 <- confint(m_glmm_17, parm = "scale(dN)")
label_dN_17 <- glue("\u03B2 (scaled) = {round(coef_dN_17, 3)}\n95% CI [{round(ci_dN_17[1],3)}, {round(ci_dN_17[2],3)}]\n\u03C7\u00B2(1) = {round(anova_17['scale(dN)','Chisq'],2)}, P = {format_pval_full(anova_17['scale(dN)','Pr(>Chisq)'])}")

fig_dN_17 <- ggplot() +
  geom_point(data = heb_all_dn, aes(x = dN, y = all_genes_HEB_mag), alpha = 0.15, size = 0.8, colour = "grey50") +
  geom_line(data = pred_dN_17, aes(x = x, y = predicted), colour = "#4472C4", linewidth = 0.9) +
  geom_ribbon(data = pred_dN_17, aes(x = x, ymin = conf.low, ymax = conf.high), alpha = 0.2, fill = "#4472C4") +
  annotate("text", x = Inf, y = Inf, label = label_dN_17, hjust = 1.05, vjust = 1.1,
           size = 3.4, fontface = "italic", lineheight = 0.9) +
  labs(x = "dN", y = "HEB magnitude (|log2FC|), all genes",
       title = "Effect of dN on HEB magnitude, all genes") +
  theme_bw(base_size = 12)
fig_dN_17
ggsave("model_17/predicted_HEB_vs_dN.png", fig_dN_17, width = 7, height = 5, dpi = 300)


# Forest plot of pairwise contrasts -------------------------------------------

## 1. Build contrast tables (CI + p-value together via summary(infer=c(TRUE,TRUE)))

pop_marg <- as.data.frame(summary(pairs(em_population_17), infer = c(TRUE, TRUE))) %>%
  dplyr::mutate(Comparison_type = "Population (marginal)", Tissue = NA, Population = NA)

tissue_marg <- as.data.frame(summary(pairs(em_tissue_17), infer = c(TRUE, TRUE))) %>%
  dplyr::mutate(Comparison_type = "Tissue (marginal)", Tissue = NA, Population = NA)

pop_by_tissue <- as.data.frame(summary(em_pop_by_tissue_17$contrasts, infer = c(TRUE, TRUE))) %>%
  dplyr::mutate(Comparison_type = paste0("Population | ", Tissue), Population = NA)

tissue_by_pop <- as.data.frame(summary(em_tissue_by_pop_17$contrasts, infer = c(TRUE, TRUE))) %>%
  dplyr::mutate(Comparison_type = paste0("Tissue | ", Population), Tissue = NA)

## 2. Combine, attach significance --------------------------------------------

forest_df_ci <- bind_rows(pop_marg, tissue_marg, pop_by_tissue, tissue_by_pop) %>%
  dplyr::mutate(sig = case_when(p.value < 0.001 ~ "***",
                                p.value < 0.01  ~ "**",
                                p.value < 0.05  ~ "*",
                                TRUE ~ "ns"))

## 3. Build simplified labels --------------------------------------------

forest_df_ci <- forest_df_ci %>%
  dplyr::mutate(
    g1 = str_trim(str_split_fixed(contrast, " / ", 2)[,1]),
    g2 = str_trim(str_split_fixed(contrast, " / ", 2)[,2]),
    label = case_when(
      !is.na(Tissue)     ~ paste0(g1, "_", Tissue, " vs ", g2, "_", Tissue),
      !is.na(Population) ~ paste0(g1, "_", Population, " vs ", g2, "_", Population),
      TRUE               ~ paste0(g1, " vs ", g2)
    )
  )

forest_df_ci <- forest_df_ci %>%
  dplyr::mutate(
    group_order = case_when(
      Comparison_type == "Population (marginal)" ~ 1,
      Comparison_type == "Tissue (marginal)"      ~ 2,
      str_starts(Comparison_type, "Population \\|") ~ 3,
      str_starts(Comparison_type, "Tissue \\|")      ~ 4,
      TRUE ~ 5
    )
  ) %>%
  arrange(group_order, Comparison_type, desc(ratio)) %>%
  dplyr::mutate(label = forcats::fct_inorder(label))

## 4. Plot ----------------------------------------------------------------

fig_forest_17 <- ggplot(forest_df_ci, 
                        aes(x = ratio, y = label, colour = sig != "ns")) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_pointrange(aes(xmin = asymp.LCL, xmax = asymp.UCL)) +
  geom_text(aes(label = sig, x = asymp.UCL), hjust = -0.3, size = 3.5, colour = "black") +
  scale_colour_manual(values = c("TRUE" = "firebrick", "FALSE" = "grey50"), guide = "none") +
  scale_y_discrete(limits = rev(levels(forest_df_ci$label))) +   # keep block order top-to-bottom
  scale_x_log10() +
  labs(x = "Ratio (log scale)", y = NULL,
       title = "Pairwise contrasts: HEB magnitude") +
  theme_bw(base_size = 11)
fig_forest_17


ggsave("model_17/forest_plot_contrasts.png", fig_forest_17, width = 9, height = 8, dpi = 300)







# m_glmm_18 ------------------------------------------------------------------
# all genes, dN only, HEB_mag > 1 subset

dir.create("model_18", recursive = TRUE, showWarnings = FALSE)

## Subset to high-magnitude genes ---------------------------------------------

heb_all_dn_high <- heb_all_dn %>% filter(all_genes_HEB_mag > 1)

dim(heb_all_dn_high) #3679
dim(heb_all_dn)
heb_all_dn_high %>% dplyr::count(Population, Tissue)
heb_all_dn_high$OG |> unique() |> length() #1975
heb_all_dn_high$Population <- factor(as.character(heb_all_dn_high$Population), levels = POP_ORDER)


## Model -------------------------------------------------------------------

m_glmm_18 <- glmmTMB(all_genes_HEB_mag ~ Population * Tissue +
                       scale(dN) + log2(baseMean) + (1 | OG),
                     data = heb_all_dn_high, family = Gamma(link = "log"),
                     dispformula = ~Population*Tissue)

summary(m_glmm_18)
Anova(m_glmm_18)
check_collinearity(m_glmm_18)
AIC(m_glmm_18)
BIC(m_glmm_18)

pdf("model_18/diagnostics_m_glmm_18.pdf", width = 10, height = 15)
check_model(m_glmm_18)
dev.off()

res_18 <- simulateResiduals(fittedModel = m_glmm_18)
plotResiduals(res_18, form = heb_all_dn_high$Population)
plotResiduals(res_18, form = heb_all_dn_high$Tissue)


## emmeans / pairwise comparisons -- m_glmm_18 --------------------------------

### a. Marginal emmeans (no interaction) ---------------------------------------

em_population_18 <- emmeans(m_glmm_18, ~ Population, type = "response")
em_population_18
pairs(em_population_18, adjust = "tukey")

em_tissue_18 <- emmeans(m_glmm_18, ~ Tissue, type = "response")
em_tissue_18
pairs(em_tissue_18)

write_csv(as.data.frame(pairs(em_population_18, adjust = "tukey")), "model_18/contrasts_population.csv")
write_csv(as.data.frame(pairs(em_tissue_18)), "model_18/contrasts_tissue.csv")

### b. Interaction emmeans -------------------------------------------------

# Population | Tissue
em_pop_by_tissue_18 <- emmeans(m_glmm_18, specs = pairwise ~ Population | Tissue,
                               type = "response", infer = TRUE)
em_pop_by_tissue_18$contrasts

# Tissue | Population
em_tissue_by_pop_18 <- emmeans(m_glmm_18, specs = pairwise ~ Tissue | Population,
                               type = "response", infer = TRUE)
em_tissue_by_pop_18$contrasts

write_csv(as.data.frame(em_pop_by_tissue_18$contrasts), "model_18/contrasts_pop_by_tissue.csv")
write_csv(as.data.frame(em_tissue_by_pop_18$contrasts), "model_18/contrasts_tissue_by_pop.csv")


### c. Coefficient and estimated-means plots --------------------------------

# Coefficient plot
fig_coef_18 <- sjPlot::plot_model(m_glmm_18, show.values = TRUE, value.offset = 0.3, title = "") +
  theme_bw(base_size = 12) + labs(y = "Estimate (log scale)")
fig_coef_18
ggsave("model_18/m_glmm_18_coefficients.png", fig_coef_18, width = 8, height = 4, dpi = 300)

# Estimated means: Population, marginal
em_pop_df_18 <- as.data.frame(em_population_18)

fig_pop_18 <- ggplot(heb_all_dn_high, aes(x = Population, y = all_genes_HEB_mag)) +
  geom_jitter(alpha = 0.15, width = 0.15, size = 0.8, colour = "grey50") +
  geom_pointrange(data = em_pop_df_18, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL),
                  colour = "black", size = 0.6) +
  labs(x = NULL, y = "HEB magnitude (|log2FoldChange|), HEB_mag > 1") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_pop_18
ggsave("model_18/estimated_means_population.png", fig_pop_18, width = 6, height = 4, dpi = 300)

# Estimated means: Population x Tissue interaction
em_int_plot_18 <- emmeans(m_glmm_18, ~ Population * Tissue, type = "response")
em_int_df_18 <- as.data.frame(em_int_plot_18)

fig_poptissue_18 <- ggplot(heb_all_dn_high, aes(x = Population, y = all_genes_HEB_mag, colour = Tissue)) +
  geom_jitter(alpha = 0.15, position = position_jitterdodge(dodge.width = 0.6, jitter.width = 0.15), size = 0.8) +
  geom_pointrange(data = em_int_df_18, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL, group = Tissue),
                  colour = "black", position = position_dodge(width = 0.6), size = 0.6) +
  labs(x = NULL, y = "HEB magnitude (|log2FoldChange|), HEB_mag > 1") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_poptissue_18
ggsave("model_18/estimated_means_pop_by_tissue.png", fig_poptissue_18, width = 8, height = 4, dpi = 300)

# Interaction line plot: Population x Tissue
fig_interaction_18 <- ggplot(em_int_df_18, aes(x = Population, y = response, colour = Tissue, group = Tissue)) +
  geom_line(position = position_dodge(width = 0.2)) +
  geom_point(position = position_dodge(width = 0.2), size = 2) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.15,
                position = position_dodge(width = 0.2)) +
  labs(x = NULL, y = "HEB magnitude (|log2FC|), HEB_mag > 1", colour = "Tissue") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_interaction_18
ggsave("model_18/interaction_plot.png", fig_interaction_18, width = 7, height = 4, dpi = 300)


### d. Continuous predictor effect: dN ---------------------------------------

anova_18 <- Anova(m_glmm_18)

pred_dN_18 <- ggpredict(m_glmm_18, terms = "dN [all]")

coef_dN_18 <- fixef(m_glmm_18)$cond["scale(dN)"]
ci_dN_18 <- confint(m_glmm_18, parm = "scale(dN)")
label_dN_18 <- glue("\u03B2 (scaled) = {round(coef_dN_18, 3)}\n95% CI [{round(ci_dN_18[1],3)}, {round(ci_dN_18[2],3)}]\n\u03C7\u00B2(1) = {round(anova_18['scale(dN)','Chisq'],2)}, P = {format_pval_full(anova_18['scale(dN)','Pr(>Chisq)'])}")

fig_dN_18 <- ggplot() +
  geom_point(data = heb_all_dn_high, aes(x = dN, y = all_genes_HEB_mag), alpha = 0.15, size = 0.8, colour = "grey50") +
  geom_line(data = pred_dN_18, aes(x = x, y = predicted), colour = "#4472C4", linewidth = 0.9) +
  geom_ribbon(data = pred_dN_18, aes(x = x, ymin = conf.low, ymax = conf.high), alpha = 0.2, fill = "#4472C4") +
  annotate("text", x = Inf, y = Inf, label = label_dN_18, hjust = 1.05, vjust = 1.1,
           size = 3.4, fontface = "italic", lineheight = 0.9) +
  labs(x = "dN", y = "HEB magnitude (|log2FC|), HEB_mag > 1",
       title = "Effect of dN on HEB magnitude, HEB_mag > 1 subset") +
  theme_bw(base_size = 12)
fig_dN_18
ggsave("model_18/predicted_HEB_vs_dN.png", fig_dN_18, width = 7, height = 5, dpi = 300)


# m_glmm_19 ----------------------------------------------------------------
# all genes, with 2000bp promoter divergence only

dir.create("model_19", recursive = TRUE, showWarnings = FALSE)

## Merge heb_all with 2000bp promoter divergence (TN93) only -----
heb_all_tn93 <- heb_all %>%
  inner_join(promoter_div_2000, by = c("OG", "Lineage"))

dim(heb_all_tn93) #11448
dim(heb_all) #23263
heb_all_tn93 %>% dplyr::count(Population, Tissue)
heb_all_tn93$Population <- factor(as.character(heb_all_tn93$Population), levels = POP_ORDER)


## Model -------------------------------------------------------------------

m_glmm_19 <- glmmTMB(all_genes_HEB_mag ~ Population * Tissue +
                       scale(tn93_distance) + log2(baseMean) + (1 | OG),
                     data = heb_all_tn93, family = Gamma(link = "log"),
                     dispformula = ~Population*Tissue)

summary(m_glmm_19)
Anova(m_glmm_19)
check_collinearity(m_glmm_19)
AIC(m_glmm_19)
BIC(m_glmm_19)

pdf("model_19/diagnostics_m_glmm_19.pdf", width = 10, height = 15)
check_model(m_glmm_19)
dev.off()

res_19 <- simulateResiduals(fittedModel = m_glmm_19)
plotResiduals(res_19, form = heb_all_tn93$Population)
plotResiduals(res_19, form = heb_all_tn93$Tissue)


## emmeans / pairwise comparisons -- m_glmm_19 --------------------------------

### a. Marginal emmeans (no interaction) ---------------------------------------

em_population_19 <- emmeans(m_glmm_19, ~ Population, type = "response")
em_population_19
pairs(em_population_19, adjust = "tukey")

em_tissue_19 <- emmeans(m_glmm_19, ~ Tissue, type = "response")
em_tissue_19
pairs(em_tissue_19)

write_csv(as.data.frame(pairs(em_population_19, adjust = "tukey")), "model_19/contrasts_population.csv")
write_csv(as.data.frame(pairs(em_tissue_19)), "model_19/contrasts_tissue.csv")

### b. Interaction emmeans -------------------------------------------------

# Population | Tissue
em_pop_by_tissue_19 <- emmeans(m_glmm_19, specs = pairwise ~ Population | Tissue,
                               type = "response", infer = TRUE)
em_pop_by_tissue_19$contrasts

# Tissue | Population
em_tissue_by_pop_19 <- emmeans(m_glmm_19, specs = pairwise ~ Tissue | Population,
                               type = "response", infer = TRUE)
em_tissue_by_pop_19$contrasts

write_csv(as.data.frame(em_pop_by_tissue_19$contrasts), "model_19/contrasts_pop_by_tissue.csv")
write_csv(as.data.frame(em_tissue_by_pop_19$contrasts), "model_19/contrasts_tissue_by_pop.csv")


### c. Coefficient and estimated-means plots --------------------------------

# Coefficient plot
fig_coef_19 <- sjPlot::plot_model(m_glmm_19, show.values = TRUE, value.offset = 0.3, title = "") +
  theme_bw(base_size = 12) + labs(y = "Estimate (log scale)")
fig_coef_19
ggsave("model_19/m_glmm_19_coefficients.png", fig_coef_19, width = 8, height = 4, dpi = 300)

# Estimated means: Population, marginal
em_pop_df_19 <- as.data.frame(em_population_19)

fig_pop_19 <- ggplot(heb_all_tn93, aes(x = Population, y = all_genes_HEB_mag)) +
  geom_jitter(alpha = 0.15, width = 0.15, size = 0.8, colour = "grey50") +
  geom_pointrange(data = em_pop_df_19, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL),
                  colour = "black", size = 0.6) +
  labs(x = NULL, y = "HEB magnitude (|log2FoldChange|), all genes") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_pop_19
ggsave("model_19/estimated_means_population.png", fig_pop_19, width = 6, height = 4, dpi = 300)

# Estimated means: Population x Tissue interaction
em_int_plot_19 <- emmeans(m_glmm_19, ~ Population * Tissue, type = "response")
em_int_df_19 <- as.data.frame(em_int_plot_19)

fig_poptissue_19 <- ggplot(heb_all_tn93, aes(x = Population, y = all_genes_HEB_mag, colour = Tissue)) +
  geom_jitter(alpha = 0.15, position = position_jitterdodge(dodge.width = 0.6, jitter.width = 0.15), size = 0.8) +
  geom_pointrange(data = em_int_df_19, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL, group = Tissue),
                  colour = "black", position = position_dodge(width = 0.6), size = 0.6) +
  labs(x = NULL, y = "HEB magnitude (|log2FoldChange|), all genes") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_poptissue_19
ggsave("model_19/estimated_means_pop_by_tissue.png", fig_poptissue_19, width = 8, height = 4, dpi = 300)

# Interaction line plot: Population x Tissue
fig_interaction_19 <- ggplot(em_int_df_19, aes(x = Population, y = response, colour = Tissue, group = Tissue)) +
  geom_line(position = position_dodge(width = 0.2)) +
  geom_point(position = position_dodge(width = 0.2), size = 2) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.15,
                position = position_dodge(width = 0.2)) +
  labs(x = NULL, y = "HEB magnitude (|log2FC|), all genes", colour = "Tissue") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_interaction_19
ggsave("model_19/interaction_plot.png", fig_interaction_19, width = 7, height = 4, dpi = 300)


### d. Continuous predictor effect: promoter TN93 divergence ------------------

anova_19 <- Anova(m_glmm_19)

pred_tn93_19 <- ggpredict(m_glmm_19, terms = "tn93_distance [all]")

coef_tn93_19 <- fixef(m_glmm_19)$cond["scale(tn93_distance)"]
ci_tn93_19 <- confint(m_glmm_19, parm = "scale(tn93_distance)")
label_tn93_19 <- glue("\u03B2 (scaled) = {round(coef_tn93_19, 3)}\n95% CI [{round(ci_tn93_19[1],3)}, {round(ci_tn93_19[2],3)}]\n\u03C7\u00B2(1) = {round(anova_19['scale(tn93_distance)','Chisq'],2)}, P = {format_pval_full(anova_19['scale(tn93_distance)','Pr(>Chisq)'])}")

fig_tn93_19 <- ggplot() +
  geom_point(data = heb_all_tn93, aes(x = tn93_distance, y = all_genes_HEB_mag), alpha = 0.15, size = 0.8, colour = "grey50") +
  geom_line(data = pred_tn93_19, aes(x = x, y = predicted), colour = "#B0413E", linewidth = 0.9) +
  geom_ribbon(data = pred_tn93_19, aes(x = x, ymin = conf.low, ymax = conf.high), alpha = 0.2, fill = "#B0413E") +
  annotate("text", x = Inf, y = Inf, label = label_tn93_19, hjust = 1.05, vjust = 1.1,
           size = 3.4, fontface = "italic", lineheight = 0.9) +
  labs(x = "promoter TN93 distance (2000bp)", y = "HEB magnitude (|log2FC|), all genes",
       title = "Effect of promoter divergence on HEB magnitude, all genes (2000bp model)") +
  theme_bw(base_size = 12)
fig_tn93_19
ggsave("model_19/predicted_HEB_vs_tn93.png", fig_tn93_19, width = 7, height = 5, dpi = 300)


# m_glmm_20  --------------------------------------------------------------------

# all genes, 500bp promoter TN93 divergence only (no dN)
dir.create("model_20", recursive = TRUE, showWarnings = FALSE)

## Merge heb_all with 500bp promoter divergence (TN93) only -----
promoter_div <- read_tsv("/nesi/nobackup/ga02470/rnaseq_map/promoter_divergence/promoter_500bp/3_outputs_gblocks/promoter_divergence_filtered.tsv") %>%
  select(OG, Lineage, tn93_distance)

# Set the desired Population order once, before building emmeans objects
POP_ORDER <- c("axi_PG", "axg", "axp_WB", "axi_WB")

heb_all_tn93_500 <- heb_all %>%
  inner_join(promoter_div, by = c("OG", "Lineage"))
heb_all_tn93_500$Population <- factor(as.character(heb_all_tn93_500$Population), levels = POP_ORDER)

dim(heb_all_tn93_500) #11647    
dim(heb_all) #23263    
heb_all_tn93_500 %>% dplyr::count(Population, Tissue)
heb_all_tn93_500$OG |> unique() |> length() #2618

## Model -------------------------------------------------------------------

m_glmm_20 <- glmmTMB(all_genes_HEB_mag ~ Population * Tissue +
                       scale(tn93_distance) + log2(baseMean) + (1 | OG),
                     data = heb_all_tn93_500, family = Gamma(link = "log"),
                     dispformula = ~Population*Tissue)

summary(m_glmm_20)
Anova(m_glmm_20)
check_collinearity(m_glmm_20)
AIC(m_glmm_20)
BIC(m_glmm_20)

pdf("model_20/diagnostics_m_glmm_20.pdf", width = 10, height = 15)
check_model(m_glmm_20)
dev.off()

res_20 <- simulateResiduals(fittedModel = m_glmm_20)
plotResiduals(res_20, form = heb_all_tn93_500$Population)
plotResiduals(res_20, form = heb_all_tn93_500$Tissue)


## emmeans / pairwise comparisons -- m_glmm_20 --------------------------------

### a. Marginal emmeans (no interaction) ---------------------------------------

em_population_20 <- emmeans(m_glmm_20, ~ Population, type = "response")
em_population_20
pairs(em_population_20, adjust = "tukey")

em_tissue_20 <- emmeans(m_glmm_20, ~ Tissue, type = "response")
em_tissue_20
pairs(em_tissue_20)

write_csv(as.data.frame(pairs(em_population_20, adjust = "tukey")), "model_20/contrasts_population.csv")
write_csv(as.data.frame(pairs(em_tissue_20)), "model_20/contrasts_tissue.csv")

### b. Interaction emmeans -------------------------------------------------

# Population | Tissue
em_pop_by_tissue_20 <- emmeans(m_glmm_20, specs = pairwise ~ Population | Tissue,
                               type = "response", infer = TRUE)
em_pop_by_tissue_20$contrasts

# Tissue | Population
em_tissue_by_pop_20 <- emmeans(m_glmm_20, specs = pairwise ~ Tissue | Population,
                               type = "response", infer = TRUE)
em_tissue_by_pop_20$contrasts

write_csv(as.data.frame(em_pop_by_tissue_20$contrasts), "model_20/contrasts_pop_by_tissue.csv")
write_csv(as.data.frame(em_tissue_by_pop_20$contrasts), "model_20/contrasts_tissue_by_pop.csv")


### c. Coefficient and estimated-means plots --------------------------------

# Coefficient plot
fig_coef_20 <- sjPlot::plot_model(m_glmm_20, show.values = TRUE, value.offset = 0.3, title = "") +
  theme_bw(base_size = 12) + labs(y = "Estimate (log scale)")
fig_coef_20
ggsave("model_20/m_glmm_20_coefficients.png", fig_coef_20, width = 8, height = 4, dpi = 300)

# Estimated means: Population, marginal
em_pop_df_20 <- as.data.frame(em_population_20)

fig_pop_20 <- ggplot(heb_all_tn93_500, aes(x = Population, y = all_genes_HEB_mag)) +
  geom_jitter(alpha = 0.15, width = 0.15, size = 0.8, colour = "grey50") +
  geom_pointrange(data = em_pop_df_20, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL),
                  colour = "black", size = 0.6) +
  labs(x = NULL, y = "HEB magnitude (|log2FoldChange|), all genes") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_pop_20
ggsave("model_20/estimated_means_population.png", fig_pop_20, width = 6, height = 4, dpi = 300)

# Estimated means: Population x Tissue interaction
em_int_plot_20 <- emmeans(m_glmm_20, ~ Population * Tissue, type = "response")
em_int_df_20 <- as.data.frame(em_int_plot_20)

fig_poptissue_20 <- ggplot(heb_all_tn93_500, aes(x = Population, y = all_genes_HEB_mag, colour = Tissue)) +
  geom_jitter(alpha = 0.15, position = position_jitterdodge(dodge.width = 0.6, jitter.width = 0.15), size = 0.8) +
  geom_pointrange(data = em_int_df_20, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL, group = Tissue),
                  colour = "black", position = position_dodge(width = 0.6), size = 0.6) +
  labs(x = NULL, y = "HEB magnitude (|log2FoldChange|), all genes") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_poptissue_20
ggsave("model_20/estimated_means_pop_by_tissue.png", fig_poptissue_20, width = 8, height = 4, dpi = 300)

# Interaction line plot: Population x Tissue
fig_interaction_20 <- ggplot(em_int_df_20, aes(x = Population, y = response, colour = Tissue, group = Tissue)) +
  geom_line(position = position_dodge(width = 0.2)) +
  geom_point(position = position_dodge(width = 0.2), size = 2) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.15,
                position = position_dodge(width = 0.2)) +
  labs(x = NULL, y = "HEB magnitude (|log2FC|), all genes", colour = "Tissue") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_interaction_20
ggsave("model_20/interaction_plot.png", fig_interaction_20, width = 7, height = 4, dpi = 300)


### d. Continuous predictor effect: promoter TN93 divergence (500bp) --------

anova_20 <- Anova(m_glmm_20)

pred_tn93_20 <- ggpredict(m_glmm_20, terms = "tn93_distance [all]")

coef_tn93_20 <- fixef(m_glmm_20)$cond["scale(tn93_distance)"]
ci_tn93_20 <- confint(m_glmm_20, parm = "scale(tn93_distance)")
label_tn93_20 <- glue("\u03B2 (scaled) = {round(coef_tn93_20, 3)}\n95% CI [{round(ci_tn93_20[1],3)}, {round(ci_tn93_20[2],3)}]\n\u03C7\u00B2(1) = {round(anova_20['scale(tn93_distance)','Chisq'],2)}, P = {format_pval_full(anova_20['scale(tn93_distance)','Pr(>Chisq)'])}")

fig_tn93_20 <- ggplot() +
  geom_point(data = heb_all_tn93_500, aes(x = tn93_distance, y = all_genes_HEB_mag), alpha = 0.15, size = 0.8, colour = "grey50") +
  geom_line(data = pred_tn93_20, aes(x = x, y = predicted), colour = "#B0413E", linewidth = 0.9) +
  geom_ribbon(data = pred_tn93_20, aes(x = x, ymin = conf.low, ymax = conf.high), alpha = 0.2, fill = "#B0413E") +
  annotate("text", x = Inf, y = Inf, label = label_tn93_20, hjust = 1.05, vjust = 1.1,
           size = 3.4, fontface = "italic", lineheight = 0.9) +
  labs(x = "promoter TN93 distance (500bp)", y = "HEB magnitude (|log2FC|), all genes",
       title = "Effect of promoter divergence on HEB magnitude, all genes (500bp model)") +
  theme_bw(base_size = 12)
fig_tn93_20
ggsave("model_20/predicted_HEB_vs_tn93.png", fig_tn93_20, width = 7, height = 5, dpi = 300)


# m_glmm_21 ---------------------------------------------------------------------
# all genes, full 3-way Population x Tissue x direction interaction

dir.create("model_21", recursive = TRUE, showWarnings = FALSE)
head(heb_all)

# Model
m_glmm_21 <- glmmTMB(all_genes_HEB_mag ~ Population * Tissue * direction + log2(baseMean) + (1 | OG),
                     data = heb_all, family = Gamma(link = "log"),
                     dispformula = ~Population*Tissue)

summary(m_glmm_21)
Anova(m_glmm_21)
AIC(m_glmm_21)
BIC(m_glmm_21)

# Model diagnostics
check_collinearity(m_glmm_21)
pdf("model_21/diagnostics_m_glmm_21.pdf", width = 10, height = 15)
check_model(m_glmm_21)
dev.off()








