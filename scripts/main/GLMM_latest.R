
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



# HEB magnitude with ALL GENES --------------------------------------------


# m_glmm_15 ------------------------------------------------------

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
pdf("model_15/residuals_m_glmm_15.pdf", width = 10, height = 15)
plotResiduals(res_15, form = heb_all$Population)
plotResiduals(res_15, form = heb_all$Tissue)
dev.off()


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


# m_glmm_22 ---------------------------------------------------------------


# All 2-way interactions (drop Population:Tissue:direction)
m_glmm_22 <- glmmTMB(all_genes_HEB_mag ~ Population + Tissue + direction +
                       Population:Tissue + Population:direction + Tissue:direction +
                       log2(baseMean) + (1 | OG),
                     dispformula = ~ Population * Tissue,
                     family = Gamma(link = "log"), data = heb_all)

summary(m_glmm_22)
Anova(m_glmm_22)
AIC(m_glmm_22)
BIC(m_glmm_22)


# m_glmm_23 ---------------------------------------------------------------


dir.create("model_23", recursive = TRUE, showWarnings = FALSE)
head(heb_all)


# Drop Tissue:direction
m_glmm_23 <- glmmTMB(all_genes_HEB_mag ~ Population + Tissue + direction +
                       Population:Tissue + Population:direction +
                       log2(baseMean) + (1 | OG),
                     dispformula = ~ Population * Tissue,
                     family = Gamma(link = "log"), data = heb_all)

summary(m_glmm_23)
Anova(m_glmm_23)
AIC(m_glmm_23)
BIC(m_glmm_23)

check_collinearity(m_glmm_23)
pdf("model_23/diagnostics_m_glmm_23.pdf", width = 10, height = 15)
check_model(m_glmm_23)
dev.off()

res_23 <- simulateResiduals(fittedModel = m_glmm_23)
pdf("model_23/residuals_m_glmm_23.pdf", width = 10, height = 15)
plotResiduals(res_23, form = heb_all$Population)
plotResiduals(res_23, form = heb_all$Tissue)
dev.off()


## emmeans / pairwise comparisons -- m_glmm_23 --------------------------------
# Population x Tissue + Population x direction, dispformula ~ Population*Tissue
# Note: marginal emmeans (a) average over interacting terms, so emmeans will warn
# "Results may be misleading due to involvement in interactions". Interpret (b) first.

### a. Marginal emmeans (averaged over interactions) ---------------------------

em_population_23 <- emmeans(m_glmm_23, ~ Population, type = "response")
em_population_23
pairs(em_population_23, adjust = "tukey")

em_tissue_23 <- emmeans(m_glmm_23, ~ Tissue, type = "response")
em_tissue_23
pairs(em_tissue_23)

em_direction_23 <- emmeans(m_glmm_23, ~ direction, type = "response")
em_direction_23
pairs(em_direction_23)

write_csv(as.data.frame(pairs(em_population_23, adjust = "tukey")), "model_23/contrasts_population.csv")
write_csv(as.data.frame(pairs(em_tissue_23)), "model_23/contrasts_tissue.csv")
write_csv(as.data.frame(pairs(em_direction_23)), "model_23/contrasts_direction.csv")


### b. Interaction emmeans -------------------------------------------------

#### Population x Tissue ----

# Population | Tissue (populations compared within each tissue)
em_pop_by_tissue_23 <- emmeans(m_glmm_23, specs = pairwise ~ Population | Tissue,
                               type = "response", infer = TRUE)
em_pop_by_tissue_23$emmeans
em_pop_by_tissue_23$contrasts

# Tissue | Population (legs vs ovary within each population)
em_tissue_by_pop_23 <- emmeans(m_glmm_23, specs = pairwise ~ Tissue | Population,
                               type = "response", infer = TRUE)
em_tissue_by_pop_23$emmeans
em_tissue_by_pop_23$contrasts

# Interaction contrasts: does the legs/ovary ratio differ between populations?
int_pop_tissue_23 <- pairs(em_tissue_by_pop_23$contrasts, by = NULL, adjust = "BH")
int_pop_tissue_23

write_csv(as.data.frame(em_pop_by_tissue_23$contrasts), "model_23/contrasts_pop_by_tissue.csv")
write_csv(as.data.frame(em_tissue_by_pop_23$contrasts), "model_23/contrasts_tissue_by_pop.csv")
write_csv(as.data.frame(int_pop_tissue_23),             "model_23/interaction_contrasts_pop_x_tissue.csv")

#### Population x direction ----

# Population | direction (populations compared within A-biased and within B-biased genes)
em_pop_by_dir_23 <- emmeans(m_glmm_23, specs = pairwise ~ Population | direction,
                            type = "response", infer = TRUE)
em_pop_by_dir_23$emmeans
em_pop_by_dir_23$contrasts

# direction | Population (A vs B within each population)
em_dir_by_pop_23 <- emmeans(m_glmm_23, specs = pairwise ~ direction | Population,
                            type = "response", infer = TRUE)
em_dir_by_pop_23$emmeans
em_dir_by_pop_23$contrasts

# same A vs B tests, BH corrected across the 4 populations
dir_by_pop_BH_23 <- test(em_dir_by_pop_23$contrasts, by = NULL, adjust = "BH")
dir_by_pop_BH_23

# Interaction contrasts: does the A/B ratio differ between populations?
int_pop_dir_23 <- pairs(em_dir_by_pop_23$contrasts, by = NULL, adjust = "BH")
int_pop_dir_23

write_csv(as.data.frame(em_pop_by_dir_23$contrasts), "model_23/contrasts_pop_by_direction.csv")
write_csv(as.data.frame(em_dir_by_pop_23$contrasts), "model_23/contrasts_direction_by_pop.csv")
write_csv(as.data.frame(dir_by_pop_BH_23),           "model_23/contrasts_direction_by_pop_BH.csv")
write_csv(as.data.frame(int_pop_dir_23),             "model_23/interaction_contrasts_pop_x_direction.csv")


### c. Coefficient and estimated-means plots

# Coefficient plot
fig_coef_23 <- sjPlot::plot_model(m_glmm_23, show.values = TRUE, value.offset = 0.3, title = "") +
  theme_bw(base_size = 12) + labs(y = "Estimate (log scale)")
fig_coef_23
ggsave("model_23/m_glmm_23_coefficients.png", fig_coef_23, width = 8, height = 6, dpi = 300)

# Estimated means: Population x Tissue
em_int_df_23 <- as.data.frame(emmeans(m_glmm_23, ~ Population * Tissue, type = "response"))

fig_poptissue_23 <- ggplot(heb_all, aes(x = Population, y = all_genes_HEB_mag, colour = Tissue)) +
  geom_jitter(alpha = 0.15, position = position_jitterdodge(dodge.width = 0.6, jitter.width = 0.15), size = 0.8) +
  geom_pointrange(data = em_int_df_23, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL, group = Tissue),
                  colour = "black", position = position_dodge(width = 0.6), size = 0.6) +
  labs(x = NULL, y = "HEB magnitude (|log2FoldChange|), all genes") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_poptissue_23
#ggsave("model_23/estimated_means_pop_by_tissue.png", fig_poptissue_23, width = 8, height = 4, dpi = 300)

# Interaction line plot: Population x Tissue
fig_interaction_pt_23 <- ggplot(em_int_df_23, aes(x = Population, y = response, colour = Tissue, group = Tissue)) +
  geom_line(position = position_dodge(width = 0.2)) +
  geom_point(position = position_dodge(width = 0.2), size = 2) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.15,
                position = position_dodge(width = 0.2)) +
  labs(x = NULL, y = "HEB magnitude (|log2FC|), all genes", colour = "Tissue") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_interaction_pt_23
ggsave("model_23/interaction_plot_pop_x_tissue.png", fig_interaction_pt_23, width = 7, height = 4, dpi = 300)

# Estimated means: Population x direction
em_pd_df_23 <- as.data.frame(em_dir_by_pop_23$emmeans)

fig_popdir_23 <- ggplot(heb_all, aes(x = Population, y = all_genes_HEB_mag, colour = direction)) +
  geom_jitter(alpha = 0.15, position = position_jitterdodge(dodge.width = 0.6, jitter.width = 0.15), size = 0.8) +
  geom_pointrange(data = em_pd_df_23, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL, group = direction),
                  colour = "black", position = position_dodge(width = 0.6), size = 0.6) +
  scale_colour_manual(values = c(A_biased = "#0072B2", B_biased = "#D55E00")) +
  labs(x = NULL, y = "HEB magnitude (|log2FoldChange|), all genes") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_popdir_23
#ggsave("model_23/estimated_means_pop_by_direction.png", fig_popdir_23, width = 8, height = 4, dpi = 300)

# Interaction line plot: Population x direction
fig_interaction_pd_23 <- ggplot(em_pd_df_23, aes(x = Population, y = response, colour = direction, group = direction)) +
  geom_line(position = position_dodge(width = 0.2)) +
  geom_point(position = position_dodge(width = 0.2), size = 2) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.15,
                position = position_dodge(width = 0.2)) +
  scale_colour_manual(values = c(A_biased = "#0072B2", B_biased = "#D55E00")) +
  labs(x = NULL, y = "HEB magnitude (|log2FC|), all genes", colour = "Direction") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_interaction_pd_23
ggsave("model_23/interaction_plot_pop_x_direction.png", fig_interaction_pd_23, width = 7, height = 4, dpi = 300)


### e. ICC and R2 (latent scale, accounts for dispersion model) 

v_re_23  <- as.numeric(VarCorr(m_glmm_23)$cond$OG)                 # OG variance
v_fix_23 <- var(predict(m_glmm_23, type = "link", re.form = NA))   # fixed effects variance
v_res_23 <- mean(trigamma(1 / predict(m_glmm_23, type = "disp")^2)) # residual variance

icc_r2_23 <- tibble::tibble(
  ICC_adjusted   = v_re_23 / (v_re_23 + v_res_23),
  R2_marginal    = v_fix_23 / (v_fix_23 + v_re_23 + v_res_23),
  R2_conditional = (v_fix_23 + v_re_23) / (v_fix_23 + v_re_23 + v_res_23)
)
icc_r2_23
write_csv(icc_r2_23, "model_23/icc_r2.csv")


## Forest plot of pairwise contrasts -------------------------------------------

## 1. Build contrast tables (CI + p-value together via summary(infer=c(TRUE,TRUE)))

pop_marg_23 <- as.data.frame(summary(pairs(em_population_23), infer = c(TRUE, TRUE))) %>%
  dplyr::mutate(Comparison_type = "Population (marginal)")

tissue_marg_23 <- as.data.frame(summary(pairs(em_tissue_23), infer = c(TRUE, TRUE))) %>%
  dplyr::mutate(Comparison_type = "Tissue (marginal)")

dir_marg_23 <- as.data.frame(summary(pairs(em_direction_23), infer = c(TRUE, TRUE))) %>%
  dplyr::mutate(Comparison_type = "Direction (marginal)")

pop_by_tissue_23 <- as.data.frame(summary(em_pop_by_tissue_23$contrasts, infer = c(TRUE, TRUE))) %>%
  dplyr::mutate(Comparison_type = paste0("Population | ", Tissue))

tissue_by_pop_23 <- as.data.frame(summary(em_tissue_by_pop_23$contrasts, infer = c(TRUE, TRUE))) %>%
  dplyr::mutate(Comparison_type = paste0("Tissue | ", Population))

pop_by_dir_23 <- as.data.frame(summary(em_pop_by_dir_23$contrasts, infer = c(TRUE, TRUE))) %>%
  dplyr::mutate(Comparison_type = paste0("Population | ", direction))

dir_by_pop_23 <- as.data.frame(summary(em_dir_by_pop_23$contrasts, infer = c(TRUE, TRUE),
                                       by = NULL, adjust = "BH")) %>%
  dplyr::mutate(Comparison_type = paste0("Direction | ", Population))


##  Combine, attach significance 

forest_df_23 <- bind_rows(
  dplyr::mutate(pop_marg_23,      dplyr::across(dplyr::everything(), as.character)),
  dplyr::mutate(tissue_marg_23,   dplyr::across(dplyr::everything(), as.character)),
  dplyr::mutate(dir_marg_23,      dplyr::across(dplyr::everything(), as.character)),
  dplyr::mutate(pop_by_tissue_23, dplyr::across(dplyr::everything(), as.character)),
  dplyr::mutate(tissue_by_pop_23, dplyr::across(dplyr::everything(), as.character)),
  dplyr::mutate(pop_by_dir_23,    dplyr::across(dplyr::everything(), as.character)),
  dplyr::mutate(dir_by_pop_23,    dplyr::across(dplyr::everything(), as.character))
) %>%
  dplyr::mutate(dplyr::across(c(ratio, asymp.LCL, asymp.UCL, p.value), as.numeric),
                sig = case_when(p.value < 0.001 ~ "***",
                                p.value < 0.01  ~ "**",
                                p.value < 0.05  ~ "*",
                                TRUE ~ "ns"))

## Build simplified labels 

forest_df_23 <- forest_df_23 %>%
  dplyr::mutate(
    g1 = str_trim(str_split_fixed(contrast, " / ", 2)[,1]),
    g2 = str_trim(str_split_fixed(contrast, " / ", 2)[,2]),
    # the grouping variable for each block (NA for marginal contrasts)
    by = dplyr::coalesce(
      if ("Tissue"     %in% names(.)) Tissue     else NA_character_,
      if ("Population" %in% names(.)) Population else NA_character_,
      if ("direction"  %in% names(.)) direction  else NA_character_
    ),
    label = if_else(is.na(by),
                    paste0(g1, " vs ", g2),
                    paste0(g1, "_", by, " vs ", g2, "_", by)),
    group_order = case_when(
      Comparison_type == "Population (marginal)"         ~ 1,
      Comparison_type == "Tissue (marginal)"             ~ 2,
      Comparison_type == "Direction (marginal)"          ~ 3,
      str_detect(Comparison_type, "^Population \\| (legs|ovary)") ~ 4,
      str_starts(Comparison_type, "Tissue \\|")          ~ 5,
      str_detect(Comparison_type, "^Population \\| [AB]_biased")  ~ 6,
      str_starts(Comparison_type, "Direction \\|")       ~ 7,
      TRUE ~ 8
    )
  ) %>%
  arrange(group_order, Comparison_type, desc(ratio)) %>%
  dplyr::mutate(label = forcats::fct_inorder(label))

#write_csv(forest_df_23, "model_23/all_contrasts_forest_table.csv")

## Plot 

fig_forest_23 <- ggplot(forest_df_23,
                        aes(x = ratio, y = label, colour = sig != "ns")) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_pointrange(aes(xmin = asymp.LCL, xmax = asymp.UCL)) +
  geom_text(aes(label = sig, x = asymp.UCL), hjust = -0.3, size = 3.5, colour = "black") +
  scale_colour_manual(values = c("TRUE" = "firebrick", "FALSE" = "grey50"), guide = "none") +
  scale_y_discrete(limits = rev(levels(forest_df_23$label))) +   # keep block order top-to-bottom
  scale_x_log10(breaks = c(0.8, 0.9, 1, 1.1, 1.2, 1.3),
                expand = expansion(mult = c(0.02, 0.08))) +   # room for the stars
  labs(x = "Ratio (log scale)", y = NULL,
       title = "Pairwise contrasts: HEB magnitude (m_glmm_23)") +
  theme_bw(base_size = 11)
fig_forest_23

ggsave("model_23/forest_plot_contrasts.pdf", fig_forest_23, width = 9, height = 12, dpi = 300)



# m_glmm_24 ---------------------------------------------------------------
# all genes, final m_glmm_23 structure + scale(dN)

dir.create("model_24", recursive = TRUE, showWarnings = FALSE)

# heb_all_dn = heb_all joined to dN/dS (built in m_glmm_17 section)
heb_all_dn$Population <- factor(as.character(heb_all_dn$Population), levels = POP_ORDER)
dim(heb_all_dn)
heb_all_dn %>% dplyr::count(Population, Tissue, direction)

# Model
m_glmm_24 <- glmmTMB(all_genes_HEB_mag ~ Population + Tissue + direction +
                       Population:Tissue + Population:direction +
                       scale(dN) + log2(baseMean) + (1 | OG),
                     dispformula = ~ Population * Tissue,
                     family = Gamma(link = "log"), data = heb_all_dn)

summary(m_glmm_24)
Anova(m_glmm_24)
AIC(m_glmm_24)
BIC(m_glmm_24)

# Model diagnostics
check_collinearity(m_glmm_24)
pdf("model_24/diagnostics_m_glmm_24.pdf", width = 10, height = 15)
check_model(m_glmm_24)
plot(check_predictions(m_glmm_24)) + scale_x_log10()
dev.off()

res_24 <- simulateResiduals(fittedModel = m_glmm_24)
pdf("model_24/residuals_m_glmm_24.pdf", width = 10, height = 15)
plotResiduals(res_24)
plotResiduals(res_24, form = heb_all_dn$Population)
plotResiduals(res_24, form = heb_all_dn$Tissue)
dev.off()

### Posterior predictive check 
pp_24 <- check_predictions(m_glmm_24, iterations = 100)

fig_pp_24 <- plot(pp_24) +
  scale_x_log10() +                         # HEB magnitude is right-skewed
  labs(title = "e. Posterior predictive check",
       x = "HEB magnitude (|log2FC|, log scale)") +
  theme_bw(base_size = 12)
fig_pp_24
ggsave("model_24/ppcheck_m24.pdf", fig_pp_24, width = 6, height = 4.5)


## emmeans / pairwise comparisons -- m_glmm_24 --------------------------------
# Population x Tissue + Population x direction, dispformula ~ Population*Tissue
# Note: marginal emmeans (a) average over interacting terms, so emmeans will warn
# "Results may be misleading due to involvement in interactions". Interpret (b) first.

### a. Marginal emmeans (averaged over interactions) ---------------------------

em_population_24 <- emmeans(m_glmm_24, ~ Population, type = "response")
em_population_24
pairs(em_population_24, adjust = "tukey")

em_tissue_24 <- emmeans(m_glmm_24, ~ Tissue, type = "response")
em_tissue_24
pairs(em_tissue_24)

em_direction_24 <- emmeans(m_glmm_24, ~ direction, type = "response")
em_direction_24
pairs(em_direction_24)

write_csv(as.data.frame(pairs(em_population_24, adjust = "tukey")), "model_24/contrasts_population.csv")
write_csv(as.data.frame(pairs(em_tissue_24)), "model_24/contrasts_tissue.csv")
write_csv(as.data.frame(pairs(em_direction_24)), "model_24/contrasts_direction.csv")


### b. Interaction emmeans -------------------------------------------------

#### Population x Tissue ----

# Population | Tissue (populations compared within each tissue)
em_pop_by_tissue_24 <- emmeans(m_glmm_24, specs = pairwise ~ Population | Tissue,
                               type = "response", infer = TRUE)
em_pop_by_tissue_24$emmeans
em_pop_by_tissue_24$contrasts

# Tissue | Population (legs vs ovary within each population)
em_tissue_by_pop_24 <- emmeans(m_glmm_24, specs = pairwise ~ Tissue | Population,
                               type = "response", infer = TRUE)
em_tissue_by_pop_24$emmeans
em_tissue_by_pop_24$contrasts

# Interaction contrasts: does the legs/ovary ratio differ between populations?
int_pop_tissue_24 <- pairs(em_tissue_by_pop_24$contrasts, by = NULL, adjust = "BH")
int_pop_tissue_24

write_csv(as.data.frame(em_pop_by_tissue_24$contrasts), "model_24/contrasts_pop_by_tissue.csv")
write_csv(as.data.frame(em_tissue_by_pop_24$contrasts), "model_24/contrasts_tissue_by_pop.csv")
write_csv(as.data.frame(int_pop_tissue_24),             "model_24/interaction_contrasts_pop_x_tissue.csv")

#### Population x direction ----

# Population | direction (populations compared within A-biased and within B-biased genes)
em_pop_by_dir_24 <- emmeans(m_glmm_24, specs = pairwise ~ Population | direction,
                            type = "response", infer = TRUE)
em_pop_by_dir_24$emmeans
em_pop_by_dir_24$contrasts

# direction | Population (A vs B within each population)
em_dir_by_pop_24 <- emmeans(m_glmm_24, specs = pairwise ~ direction | Population,
                            type = "response", infer = TRUE)
em_dir_by_pop_24$emmeans
em_dir_by_pop_24$contrasts

# same A vs B tests, BH corrected across the 4 populations
dir_by_pop_BH_24 <- test(em_dir_by_pop_24$contrasts, by = NULL, adjust = "BH")
dir_by_pop_BH_24

# Interaction contrasts: does the A/B ratio differ between populations?
int_pop_dir_24 <- pairs(em_dir_by_pop_24$contrasts, by = NULL, adjust = "BH")
int_pop_dir_24

write_csv(as.data.frame(em_pop_by_dir_24$contrasts), "model_24/contrasts_pop_by_direction.csv")
write_csv(as.data.frame(em_dir_by_pop_24$contrasts), "model_24/contrasts_direction_by_pop.csv")
write_csv(as.data.frame(dir_by_pop_BH_24),           "model_24/contrasts_direction_by_pop_BH.csv")
write_csv(as.data.frame(int_pop_dir_24),             "model_24/interaction_contrasts_pop_x_direction.csv")


### c. Coefficient and estimated-means plots --------------------------------

# Coefficient plot
fig_coef_24 <- sjPlot::plot_model(m_glmm_24, show.values = TRUE, value.offset = 0.3, title = "") +
  theme_bw(base_size = 12) + labs(y = "Estimate (log scale)")
fig_coef_24
ggsave("model_24/m_glmm_24_coefficients.png", fig_coef_24, width = 8, height = 6, dpi = 300)

# Estimated means: Population x Tissue
em_int_df_24 <- as.data.frame(emmeans(m_glmm_24, ~ Population * Tissue, type = "response"))

fig_poptissue_24 <- ggplot(heb_all_dn, aes(x = Population, y = all_genes_HEB_mag, colour = Tissue)) +
  geom_jitter(alpha = 0.15, position = position_jitterdodge(dodge.width = 0.6, jitter.width = 0.15), size = 0.8) +
  geom_pointrange(data = em_int_df_24, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL, group = Tissue),
                  colour = "black", position = position_dodge(width = 0.6), size = 0.6) +
  labs(x = NULL, y = "HEB magnitude (|log2FC|)") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_poptissue_24
#ggsave("model_24/estimated_means_pop_by_tissue.png", fig_poptissue_24, width = 8, height = 4, dpi = 300)

# Interaction line plot: Population x Tissue
fig_interaction_pt_24 <- ggplot(em_int_df_24, aes(x = Population, y = response, colour = Tissue)) +
  geom_point(position = position_dodge(width = 0.4), size = 2) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.15,
                position = position_dodge(width = 0.4)) +
  scale_x_discrete(labels = pop_labs) +
  labs(x = NULL, y = "HEB magnitude (|log2FC|)", colour = "Tissue") +
  theme_bw(base_size = 12)
fig_interaction_pt_24
ggsave("model_24/interaction_plot_pop_x_tissue.pdf", fig_interaction_pt_24, width = 7, height = 4, dpi = 300)

# Estimated means: Population x direction
em_pd_df_24 <- as.data.frame(em_dir_by_pop_24$emmeans)

fig_popdir_24 <- ggplot(heb_all_dn, aes(x = Population, y = all_genes_HEB_mag, colour = direction)) +
  geom_jitter(alpha = 0.15, position = position_jitterdodge(dodge.width = 0.6, jitter.width = 0.15), size = 0.8) +
  geom_pointrange(data = em_pd_df_24, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL, group = direction),
                  colour = "black", position = position_dodge(width = 0.6), size = 0.6) +
  scale_colour_manual(values = c(A_biased = "#0072B2", B_biased = "#D55E00")) +
  labs(x = NULL, y = "HEB magnitude (|log2FC|)") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_popdir_24
#ggsave("model_24/estimated_means_pop_by_direction.png", fig_popdir_24, width = 8, height = 4, dpi = 300)

# Interaction line plot: Population x direction
fig_interaction_pd_24 <- ggplot(em_pd_df_24, aes(x = Population, y = response, colour = direction)) +
  geom_point(position = position_dodge(width = 0.4), size = 2) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.15,
                position = position_dodge(width = 0.4)) +
  scale_x_discrete(labels = pop_labs) +
  scale_colour_manual(values = c(A_biased = "#0072B2", B_biased = "#D55E00"),
                      labels = c(A_biased = "A-biased", B_biased = "B-biased")) +
  labs(x = NULL, y = "HEB magnitude (|log2FC|)", colour = "Direction") +
  theme_bw(base_size = 12)
fig_interaction_pd_24
ggsave("model_24/interaction_plot_pop_x_direction.pdf", fig_interaction_pd_24, width = 7, height = 4, dpi = 300)



### d. Continuous predictor effect: dN ---------------------------------------

anova_24 <- Anova(m_glmm_24)

## Helper: format P values for plot labels ----
format_pval_full <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 2.2e-16) return("< 2.2e-16")
  if (p < 0.0001) return(formatC(p, format = "e", digits = 2))   # e.g. 3.21e-08
  formatC(p, format = "f", digits = 4)                           # e.g. 0.0021
}

pred_dN_24 <- ggpredict(m_glmm_24, terms = "dN [all]")

coef_dN_24 <- fixef(m_glmm_24)$cond["scale(dN)"]
ci_dN_24   <- confint(m_glmm_24, parm = "scale(dN)")
# exp(coef) = multiplicative change in HEB magnitude per 1 SD increase in dN
label_dN_24 <- glue("\u03B2 (scaled) = {round(coef_dN_24, 3)} (\u00D7{round(exp(coef_dN_24), 3)} per SD)\n95% CI [{round(ci_dN_24[1],3)}, {round(ci_dN_24[2],3)}]\n\u03C7\u00B2(1) = {round(anova_24['scale(dN)','Chisq'],2)}, P = {format_pval_full(anova_24['scale(dN)','Pr(>Chisq)'])}")

fig_dN_24 <- ggplot() +
  geom_point(data = heb_all_dn, aes(x = dN, y = all_genes_HEB_mag), alpha = 0.15, size = 0.8, colour = "grey50") +
  geom_line(data = pred_dN_24, aes(x = x, y = predicted), colour = "#4472C4", linewidth = 0.9) +
  geom_ribbon(data = pred_dN_24, aes(x = x, ymin = conf.low, ymax = conf.high), alpha = 0.2, fill = "#4472C4") +
  annotate("text", x = Inf, y = Inf, label = label_dN_24, hjust = 1.05, vjust = 1.1,
           size = 3.4, fontface = "italic", lineheight = 0.9) +
  labs(x = "dN", y = "HEB magnitude (|log2FC|)",
       title = "Effect of dN on HEB magnitude, all genes") +
  theme_bw(base_size = 12)
fig_dN_24
ggsave("model_24/predicted_HEB_vs_dN.png", fig_dN_24, width = 7, height = 5, dpi = 300)


### e. ICC and R2 (latent scale, accounts for dispersion model) --------------

v_re_24  <- as.numeric(VarCorr(m_glmm_24)$cond$OG)                 # OG variance
v_fix_24 <- var(predict(m_glmm_24, type = "link", re.form = NA))   # fixed effects variance
v_res_24 <- mean(trigamma(1 / predict(m_glmm_24, type = "disp")^2)) # residual variance

icc_r2_24 <- tibble::tibble(
  ICC_adjusted   = v_re_24 / (v_re_24 + v_res_24),
  R2_marginal    = v_fix_24 / (v_fix_24 + v_re_24 + v_res_24),
  R2_conditional = (v_fix_24 + v_re_24) / (v_fix_24 + v_re_24 + v_res_24)
)
icc_r2_24
write_csv(icc_r2_24, "model_24/icc_r2.csv")


# Forest plot of pairwise contrasts -------------------------------------------

## 1. Build contrast tables (CI + p-value together via summary(infer=c(TRUE,TRUE)))

pop_marg_24 <- as.data.frame(summary(pairs(em_population_24), infer = c(TRUE, TRUE))) %>%
  dplyr::mutate(Comparison_type = "Population (marginal)")

tissue_marg_24 <- as.data.frame(summary(pairs(em_tissue_24), infer = c(TRUE, TRUE))) %>%
  dplyr::mutate(Comparison_type = "Tissue (marginal)")

dir_marg_24 <- as.data.frame(summary(pairs(em_direction_24), infer = c(TRUE, TRUE))) %>%
  dplyr::mutate(Comparison_type = "Direction (marginal)")

pop_by_tissue_24 <- as.data.frame(summary(em_pop_by_tissue_24$contrasts, infer = c(TRUE, TRUE))) %>%
  dplyr::mutate(Comparison_type = paste0("Population | ", Tissue))

tissue_by_pop_24 <- as.data.frame(summary(em_tissue_by_pop_24$contrasts, infer = c(TRUE, TRUE))) %>%
  dplyr::mutate(Comparison_type = paste0("Tissue | ", Population))

pop_by_dir_24 <- as.data.frame(summary(em_pop_by_dir_24$contrasts, infer = c(TRUE, TRUE))) %>%
  dplyr::mutate(Comparison_type = paste0("Population | ", direction))

dir_by_pop_24 <- as.data.frame(summary(em_dir_by_pop_24$contrasts, infer = c(TRUE, TRUE),
                                       by = NULL, adjust = "BH")) %>%
  dplyr::mutate(Comparison_type = paste0("Direction | ", Population))

## 2. Combine, attach significance --------------------------------------------

forest_df_24 <- bind_rows(
  dplyr::mutate(pop_marg_24,      dplyr::across(dplyr::everything(), as.character)),
  dplyr::mutate(tissue_marg_24,   dplyr::across(dplyr::everything(), as.character)),
  dplyr::mutate(dir_marg_24,      dplyr::across(dplyr::everything(), as.character)),
  dplyr::mutate(pop_by_tissue_24, dplyr::across(dplyr::everything(), as.character)),
  dplyr::mutate(tissue_by_pop_24, dplyr::across(dplyr::everything(), as.character)),
  dplyr::mutate(pop_by_dir_24,    dplyr::across(dplyr::everything(), as.character)),
  dplyr::mutate(dir_by_pop_24,    dplyr::across(dplyr::everything(), as.character))
) %>%
  dplyr::mutate(dplyr::across(c(ratio, asymp.LCL, asymp.UCL, p.value), as.numeric),
                sig = case_when(p.value < 0.001 ~ "***",
                                p.value < 0.01  ~ "**",
                                p.value < 0.05  ~ "*",
                                TRUE ~ "ns"))

## 3. Build simplified labels --------------------------------------------

forest_df_24 <- forest_df_24 %>%
  dplyr::mutate(
    g1 = str_trim(str_split_fixed(contrast, " / ", 2)[,1]),
    g2 = str_trim(str_split_fixed(contrast, " / ", 2)[,2]),
    # the grouping variable for each block (NA for marginal contrasts)
    by = dplyr::coalesce(
      if ("Tissue"     %in% names(.)) Tissue     else NA_character_,
      if ("Population" %in% names(.)) Population else NA_character_,
      if ("direction"  %in% names(.)) direction  else NA_character_
    ),
    label = if_else(is.na(by),
                    paste0(g1, " vs ", g2),
                    paste0(g1, "_", by, " vs ", g2, "_", by)),
    group_order = case_when(
      Comparison_type == "Population (marginal)"         ~ 1,
      Comparison_type == "Tissue (marginal)"             ~ 2,
      Comparison_type == "Direction (marginal)"          ~ 3,
      str_detect(Comparison_type, "^Population \\| (legs|ovary)") ~ 4,
      str_starts(Comparison_type, "Tissue \\|")          ~ 5,
      str_detect(Comparison_type, "^Population \\| [AB]_biased")  ~ 6,
      str_starts(Comparison_type, "Direction \\|")       ~ 7,
      TRUE ~ 8
    )
  ) %>%
  arrange(group_order, Comparison_type, desc(ratio)) %>%
  dplyr::mutate(label = forcats::fct_inorder(label))

write_csv(forest_df_24, "model_24/all_contrasts_forest_table.csv")

## 4. Plot ----------------------------------------------------------------

## Forest plot with labelled blocks (m_glmm_24) ----
nice <- c(axi_PG = "AXI-PG", axg = "AXG", axp_WB = "AXP", axi_WB = "AXI-WB",
          legs = "Legs", ovary = "Ovary", A_biased = "A-biased", B_biased = "B-biased")

block_levels <- c("Population", "Tissue", "Direction",
                  "Population\nin legs", "Population\nin ovary",
                  "Legs vs ovary\nwithin population",
                  "Population\nA-biased genes", "Population\nB-biased genes",
                  "A- vs B-biased\nwithin population")

forest_plot_df_24 <- forest_df_24 %>%
  dplyr::mutate(
    # block heading shown on the left
    block = dplyr::case_when(
      group_order == 1 ~ "Population",
      group_order == 2 ~ "Tissue",
      group_order == 3 ~ "Direction",
      group_order == 4 & by == "legs"     ~ "Population\nin legs",
      group_order == 4 & by == "ovary"    ~ "Population\nin ovary",
      group_order == 5 ~ "Legs vs ovary\nwithin population",
      group_order == 6 & by == "A_biased" ~ "Population\nA-biased genes",
      group_order == 6 & by == "B_biased" ~ "Population\nB-biased genes",
      group_order == 7 ~ "A- vs B-biased\nwithin population"
    ),
    block = factor(block, levels = block_levels),
    # short row label: population name when the block is "X vs Y within population"
    row_lab = dplyr::case_when(
      group_order %in% c(5, 7) ~ dplyr::recode(by, !!!nice),
      TRUE ~ paste(dplyr::recode(g1, !!!nice), "vs", dplyr::recode(g2, !!!nice))
    ),
    # unique y id per block (same label can appear in several blocks)
    y_id = paste(block, row_lab, sep = "___")
  ) %>%
  dplyr::arrange(block, dplyr::desc(ratio)) %>%
  dplyr::mutate(y_id = factor(y_id, levels = rev(unique(y_id))))

fig_forest_24 <- ggplot(forest_plot_df_24, aes(x = ratio, y = y_id, colour = sig != "ns")) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_pointrange(aes(xmin = asymp.LCL, xmax = asymp.UCL), size = 0.3) +
  geom_text(aes(label = sig, x = asymp.UCL), hjust = -0.3, size = 3.2, colour = "black") +
  facet_grid(block ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_y_discrete(labels = function(x) sub(".*___", "", x)) +   # drop the block prefix
  scale_colour_manual(values = c("TRUE" = "firebrick", "FALSE" = "grey50"), guide = "none") +
  scale_x_log10(breaks = c(0.8, 0.9, 1, 1.1, 1.2, 1.3),
                expand = expansion(mult = c(0.02, 0.08))) +
  labs(x = "Ratio (log scale)", y = NULL) +
  theme_bw(base_size = 11) +
  theme(strip.placement    = "outside",                          # headings left of row labels
        strip.text.y.left  = element_text(angle = 0, hjust = 1, face = "bold", size = 9),
        strip.background   = element_blank(),
        panel.spacing.y    = unit(4, "pt"),
        panel.grid.minor   = element_blank())

fig_forest_24
ggsave("model_24/forest_plot_contrasts.pdf", fig_forest_24, device = cairo_pdf, width = 8, height = 11)

# Pairwise contrasts table for Excel ----------------------------------------
nice <- c(axi_PG = "AXI-PG", axg = "AXG", axp_WB = "AXP", axi_WB = "AXI-WB",
          legs = "Legs", ovary = "Ovary", A_biased = "A-biased", B_biased = "B-biased")

## Main contrasts (from forest_df_24) ----
main_tbl_24 <- forest_df_24 %>%
  dplyr::mutate(
    Comparison = dplyr::case_when(
      group_order == 1 ~ "Population",
      group_order == 2 ~ "Tissue",
      group_order == 3 ~ "Direction",
      group_order == 4 ~ "Population within tissue",
      group_order == 5 ~ "Tissue within population",
      group_order == 6 ~ "Population within direction",
      group_order == 7 ~ "Direction within population"
    ),
    `Pairwise contrast` = paste(dplyr::recode(g1, !!!nice), "vs", dplyr::recode(g2, !!!nice)),
    Group      = ifelse(is.na(by), "All", dplyr::recode(by, !!!nice)),
    Adjustment = dplyr::case_when(group_order %in% c(1, 4, 6) ~ "Tukey",
                                  group_order == 7            ~ "BH",
                                  TRUE                        ~ "None (single contrast)"),
    SE      = as.numeric(SE),
    z.ratio = as.numeric(z.ratio)
  )

## A/B ratio between populations (Population x direction interaction) ----
int_dir_tbl_24 <- as.data.frame(int_pop_dir_24) %>%
  dplyr::mutate(
    p1 = str_match(contrast, "^\\(A_biased / B_biased (\\S+)\\)")[, 2],
    p2 = str_match(contrast, "\\(A_biased / B_biased (\\S+)\\)$")[, 2],
    Comparison          = "A/B ratio between populations",
    `Pairwise contrast` = paste(dplyr::recode(p1, !!!nice), "vs", dplyr::recode(p2, !!!nice)),
    Group      = "All",
    Adjustment = "BH"
  )

## Legs/ovary ratio between populations (Population x Tissue interaction) ----
int_tis_tbl_24 <- as.data.frame(int_pop_tissue_24) %>%
  dplyr::mutate(
    p1 = str_match(contrast, "^\\(legs / ovary (\\S+)\\)")[, 2],
    p2 = str_match(contrast, "\\(legs / ovary (\\S+)\\)$")[, 2],
    Comparison          = "Legs/ovary ratio between populations",
    `Pairwise contrast` = paste(dplyr::recode(p1, !!!nice), "vs", dplyr::recode(p2, !!!nice)),
    Group      = "All",
    Adjustment = "BH"
  )

## Combine and format ----
contrasts_excel_24 <- dplyr::bind_rows(
  dplyr::select(main_tbl_24,    Comparison, `Pairwise contrast`, Group, ratio, SE, z.ratio, p.value, Adjustment),
  dplyr::select(int_tis_tbl_24, Comparison, `Pairwise contrast`, Group, ratio, SE, z.ratio, p.value, Adjustment),
  dplyr::select(int_dir_tbl_24, Comparison, `Pairwise contrast`, Group, ratio, SE, z.ratio, p.value, Adjustment)
) %>%
  dplyr::transmute(
    Comparison, `Pairwise contrast`, Group,
    Ratio          = round(ratio, 3),
    SE             = round(SE, 3),
    `Z ratio`      = round(z.ratio, 2),
    `P (adjusted)` = p.value,                      # exact P values
    Adjustment,
    Significant    = ifelse(p.value < 0.05, "Yes", "No")
  )

contrasts_excel_24
writexl::write_xlsx(contrasts_excel_24, "model_24/m24_pairwise_contrasts.xlsx")



m_glmm_24_ln <- glmmTMB(all_genes_HEB_mag ~ Population + Tissue + direction +
                          Population:Tissue + Population:direction +
                          scale(dN) + log2(baseMean) + (1 | OG),
                        dispformula = ~ Population * Tissue,
                        family = lognormal(link = "log"), data = heb_all_dn)
Anova(m_glmm_24_ln)
testDispersion(simulateResiduals(m_glmm_24_ln))


# m_glmm_25 ---------------------------------------------------------------
# same formula as m_glmm_24 (incl. scale(dN)), HEB_mag > 1 subset

dir.create("model_25", recursive = TRUE, showWarnings = FALSE)

# Subset dN dataset to strongly biased orthologs (|log2FC| > 1, i.e. > 2-fold A vs B)
heb_all_dn_high <- heb_all_dn %>% dplyr::filter(all_genes_HEB_mag > 1)
heb_all_dn_high$Population <- factor(as.character(heb_all_dn_high$Population), levels = POP_ORDER)

dim(heb_all_dn_high)
heb_all_dn_high$OG %>% unique %>% length
heb_all_dn_high %>% dplyr::count(Population, Tissue, direction)

# Model
m_glmm_25 <- glmmTMB(all_genes_HEB_mag ~ Population + Tissue + direction +
                       Population:Tissue + Population:direction +
                       scale(dN) + log2(baseMean) + (1 | OG),
                     dispformula = ~ Population * Tissue,
                     family = Gamma(link = "log"), data = heb_all_dn_high)

summary(m_glmm_25)
Anova(m_glmm_25)
AIC(m_glmm_25)
BIC(m_glmm_25)

# Model diagnostics
check_collinearity(m_glmm_25)
pdf("model_25/diagnostics_m_glmm_25.pdf", width = 10, height = 15)
check_model(m_glmm_25)
dev.off()

res_25 <- simulateResiduals(fittedModel = m_glmm_25)
pdf("model_25/residuals_m_glmm_25.pdf", width = 10, height = 15)
plotResiduals(res_25, form = heb_all_dn_high$Population)
plotResiduals(res_25, form = heb_all_dn_high$Tissue)
plot(res_25)                              # QQ + residual vs predicted
dev.off()

testDispersion(res_25)
testOutliers(res_25, type = "bootstrap")


## emmeans / pairwise comparisons -- m_glmm_25 --------------------------------
# Population x Tissue + Population x direction, dispformula ~ Population*Tissue
# Note: marginal emmeans (a) average over interacting terms, so emmeans will warn
# "Results may be misleading due to involvement in interactions". Interpret (b) first.

### a. Marginal emmeans (averaged over interactions) ---------------------------

em_population_25 <- emmeans(m_glmm_25, ~ Population, type = "response")
em_population_25
pairs(em_population_25, adjust = "tukey")

em_tissue_25 <- emmeans(m_glmm_25, ~ Tissue, type = "response")
em_tissue_25
pairs(em_tissue_25)

em_direction_25 <- emmeans(m_glmm_25, ~ direction, type = "response")
em_direction_25
pairs(em_direction_25)

write_csv(as.data.frame(pairs(em_population_25, adjust = "tukey")), "model_25/contrasts_population.csv")
write_csv(as.data.frame(pairs(em_tissue_25)), "model_25/contrasts_tissue.csv")
write_csv(as.data.frame(pairs(em_direction_25)), "model_25/contrasts_direction.csv")


### b. Interaction emmeans -------------------------------------------------

#### Population x Tissue ----

# Population | Tissue (populations compared within each tissue)
em_pop_by_tissue_25 <- emmeans(m_glmm_25, specs = pairwise ~ Population | Tissue,
                               type = "response", infer = TRUE)
em_pop_by_tissue_25$emmeans
em_pop_by_tissue_25$contrasts

# Tissue | Population (legs vs ovary within each population)
em_tissue_by_pop_25 <- emmeans(m_glmm_25, specs = pairwise ~ Tissue | Population,
                               type = "response", infer = TRUE)
em_tissue_by_pop_25$emmeans
em_tissue_by_pop_25$contrasts

# Interaction contrasts: does the legs/ovary ratio differ between populations?
int_pop_tissue_25 <- pairs(em_tissue_by_pop_25$contrasts, by = NULL, adjust = "BH")
int_pop_tissue_25

write_csv(as.data.frame(em_pop_by_tissue_25$contrasts), "model_25/contrasts_pop_by_tissue.csv")
write_csv(as.data.frame(em_tissue_by_pop_25$contrasts), "model_25/contrasts_tissue_by_pop.csv")
write_csv(as.data.frame(int_pop_tissue_25),             "model_25/interaction_contrasts_pop_x_tissue.csv")

#### Population x direction ----

# Population | direction (populations compared within A-biased and within B-biased genes)
em_pop_by_dir_25 <- emmeans(m_glmm_25, specs = pairwise ~ Population | direction,
                            type = "response", infer = TRUE)
em_pop_by_dir_25$emmeans
em_pop_by_dir_25$contrasts

# direction | Population (A vs B within each population)
em_dir_by_pop_25 <- emmeans(m_glmm_25, specs = pairwise ~ direction | Population,
                            type = "response", infer = TRUE)
em_dir_by_pop_25$emmeans
em_dir_by_pop_25$contrasts

# same A vs B tests, BH corrected across the 4 populations
dir_by_pop_BH_25 <- test(em_dir_by_pop_25$contrasts, by = NULL, adjust = "BH")
dir_by_pop_BH_25

# Interaction contrasts: does the A/B ratio differ between populations?
int_pop_dir_25 <- pairs(em_dir_by_pop_25$contrasts, by = NULL, adjust = "BH")
int_pop_dir_25

write_csv(as.data.frame(em_pop_by_dir_25$contrasts), "model_25/contrasts_pop_by_direction.csv")
write_csv(as.data.frame(em_dir_by_pop_25$contrasts), "model_25/contrasts_direction_by_pop.csv")
write_csv(as.data.frame(dir_by_pop_BH_25),           "model_25/contrasts_direction_by_pop_BH.csv")
write_csv(as.data.frame(int_pop_dir_25),             "model_25/interaction_contrasts_pop_x_direction.csv")


### c. Coefficient and estimated-means plots --------------------------------

# Coefficient plot
fig_coef_25 <- sjPlot::plot_model(m_glmm_25, show.values = TRUE, value.offset = 0.3, title = "") +
  theme_bw(base_size = 12) + labs(y = "Estimate (log scale)")
fig_coef_25
ggsave("model_25/m_glmm_25_coefficients.png", fig_coef_25, width = 8, height = 6, dpi = 300)

# Estimated means: Population x Tissue
em_int_df_25 <- as.data.frame(emmeans(m_glmm_25, ~ Population * Tissue, type = "response"))

fig_poptissue_25 <- ggplot(heb_all_dn_high, aes(x = Population, y = all_genes_HEB_mag, colour = Tissue)) +
  geom_jitter(alpha = 0.15, position = position_jitterdodge(dodge.width = 0.6, jitter.width = 0.15), size = 0.8) +
  geom_pointrange(data = em_int_df_25, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL, group = Tissue),
                  colour = "black", position = position_dodge(width = 0.6), size = 0.6) +
  labs(x = NULL, y = "HEB magnitude (|log2FoldChange|), HEB_mag > 1") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_poptissue_25
ggsave("model_25/estimated_means_pop_by_tissue.png", fig_poptissue_25, width = 8, height = 4, dpi = 300)

# Interaction line plot: Population x Tissue
fig_interaction_pt_25 <- ggplot(em_int_df_25, aes(x = Population, y = response, colour = Tissue, group = Tissue)) +
  geom_line(position = position_dodge(width = 0.2)) +
  geom_point(position = position_dodge(width = 0.2), size = 2) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.15,
                position = position_dodge(width = 0.2)) +
  labs(x = NULL, y = "HEB magnitude (|log2FC|), HEB_mag > 1", colour = "Tissue") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_interaction_pt_25
ggsave("model_25/interaction_plot_pop_x_tissue.png", fig_interaction_pt_25, width = 7, height = 4, dpi = 300)

# Estimated means: Population x direction
em_pd_df_25 <- as.data.frame(em_dir_by_pop_25$emmeans)

fig_popdir_25 <- ggplot(heb_all_dn_high, aes(x = Population, y = all_genes_HEB_mag, colour = direction)) +
  geom_jitter(alpha = 0.15, position = position_jitterdodge(dodge.width = 0.6, jitter.width = 0.15), size = 0.8) +
  geom_pointrange(data = em_pd_df_25, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL, group = direction),
                  colour = "black", position = position_dodge(width = 0.6), size = 0.6) +
  scale_colour_manual(values = c(A_biased = "#0072B2", B_biased = "#D55E00")) +
  labs(x = NULL, y = "HEB magnitude (|log2FoldChange|), HEB_mag > 1") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_popdir_25
ggsave("model_25/estimated_means_pop_by_direction.png", fig_popdir_25, width = 8, height = 4, dpi = 300)

# Interaction line plot: Population x direction
fig_interaction_pd_25 <- ggplot(em_pd_df_25, aes(x = Population, y = response, colour = direction, group = direction)) +
  geom_line(position = position_dodge(width = 0.2)) +
  geom_point(position = position_dodge(width = 0.2), size = 2) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.15,
                position = position_dodge(width = 0.2)) +
  scale_colour_manual(values = c(A_biased = "#0072B2", B_biased = "#D55E00")) +
  labs(x = NULL, y = "HEB magnitude (|log2FC|), HEB_mag > 1", colour = "Direction") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_interaction_pd_25
ggsave("model_25/interaction_plot_pop_x_direction.png", fig_interaction_pd_25, width = 7, height = 4, dpi = 300)


### d. Continuous predictor effect: expression level (log2 baseMean) ---------

anova_25 <- Anova(m_glmm_25)
write_csv(tibble::rownames_to_column(as.data.frame(anova_25), "term"), "model_25/anova_typeII.csv")

pred_bm_25 <- ggpredict(m_glmm_25, terms = "baseMean [all]")

coef_bm_25 <- fixef(m_glmm_25)$cond["log2(baseMean)"]
ci_bm_25   <- confint(m_glmm_25, parm = "log2(baseMean)")
# exp(coef) = multiplicative change in HEB magnitude per doubling of baseMean
label_bm_25 <- glue("β = {round(coef_bm_25, 3)} (×{round(exp(coef_bm_25), 2)} per doubling)\n95% CI [{round(ci_bm_25[1],3)}, {round(ci_bm_25[2],3)}]\nχ²(1) = {round(anova_25['log2(baseMean)','Chisq'],2)}, P = {format_pval_full(anova_25['log2(baseMean)','Pr(>Chisq)'])}")

fig_bm_25 <- ggplot() +
  geom_point(data = heb_all_dn_high, aes(x = baseMean, y = all_genes_HEB_mag), alpha = 0.15, size = 0.8, colour = "grey50") +
  geom_line(data = pred_bm_25, aes(x = x, y = predicted), colour = "#4472C4", linewidth = 0.9) +
  geom_ribbon(data = pred_bm_25, aes(x = x, ymin = conf.low, ymax = conf.high), alpha = 0.2, fill = "#4472C4") +
  annotate("text", x = Inf, y = Inf, label = label_bm_25, hjust = 1.05, vjust = 1.1,
           size = 3.4, fontface = "italic", lineheight = 0.9) +
  scale_x_continuous(trans = "log2") +
  labs(x = "baseMean (log2 scale)", y = "HEB magnitude (|log2FC|), HEB_mag > 1",
       title = "Effect of expression level on HEB magnitude, HEB_mag > 1") +
  theme_bw(base_size = 12)
fig_bm_25
ggsave("model_25/predicted_HEB_vs_baseMean.png", fig_bm_25, width = 7, height = 5, dpi = 300)


### d2. Continuous predictor effect: dN ---------------------------------------

pred_dN_25 <- ggpredict(m_glmm_25, terms = "dN [all]")

coef_dN_25 <- fixef(m_glmm_25)$cond["scale(dN)"]
ci_dN_25   <- confint(m_glmm_25, parm = "scale(dN)")
# exp(coef) = multiplicative change in HEB magnitude per 1 SD increase in dN
label_dN_25 <- glue("\u03B2 (scaled) = {round(coef_dN_25, 3)} (\u00D7{round(exp(coef_dN_25), 3)} per SD)\n95% CI [{round(ci_dN_25[1],3)}, {round(ci_dN_25[2],3)}]\n\u03C7\u00B2(1) = {round(anova_25['scale(dN)','Chisq'],2)}, P = {format_pval_full(anova_25['scale(dN)','Pr(>Chisq)'])}")

fig_dN_25 <- ggplot() +
  geom_point(data = heb_all_dn_high, aes(x = dN, y = all_genes_HEB_mag), alpha = 0.15, size = 0.8, colour = "grey50") +
  geom_line(data = pred_dN_25, aes(x = x, y = predicted), colour = "#4472C4", linewidth = 0.9) +
  geom_ribbon(data = pred_dN_25, aes(x = x, ymin = conf.low, ymax = conf.high), alpha = 0.2, fill = "#4472C4") +
  annotate("text", x = Inf, y = Inf, label = label_dN_25, hjust = 1.05, vjust = 1.1,
           size = 3.4, fontface = "italic", lineheight = 0.9) +
  labs(x = "dN", y = "HEB magnitude (|log2FC|), HEB_mag > 1",
       title = "Effect of dN on HEB magnitude, HEB_mag > 1") +
  theme_bw(base_size = 12)
fig_dN_25
ggsave("model_25/predicted_HEB_vs_dN.png", fig_dN_25, width = 7, height = 5, dpi = 300)


### e. ICC and R2 (latent scale, accounts for dispersion model) --------------

v_re_25  <- as.numeric(VarCorr(m_glmm_25)$cond$OG)                 # OG variance
v_fix_25 <- var(predict(m_glmm_25, type = "link", re.form = NA))   # fixed effects variance
v_res_25 <- mean(trigamma(1 / predict(m_glmm_25, type = "disp")^2)) # residual variance

icc_r2_25 <- tibble::tibble(
  ICC_adjusted   = v_re_25 / (v_re_25 + v_res_25),
  R2_marginal    = v_fix_25 / (v_fix_25 + v_re_25 + v_res_25),
  R2_conditional = (v_fix_25 + v_re_25) / (v_fix_25 + v_re_25 + v_res_25)
)
icc_r2_25
write_csv(icc_r2_25, "model_25/icc_r2.csv")


# Forest plot of pairwise contrasts -------------------------------------------

## 1. Build contrast tables (CI + p-value together via summary(infer=c(TRUE,TRUE)))

pop_marg_25 <- as.data.frame(summary(pairs(em_population_25), infer = c(TRUE, TRUE))) %>%
  dplyr::mutate(Comparison_type = "Population (marginal)")

tissue_marg_25 <- as.data.frame(summary(pairs(em_tissue_25), infer = c(TRUE, TRUE))) %>%
  dplyr::mutate(Comparison_type = "Tissue (marginal)")

dir_marg_25 <- as.data.frame(summary(pairs(em_direction_25), infer = c(TRUE, TRUE))) %>%
  dplyr::mutate(Comparison_type = "Direction (marginal)")

pop_by_tissue_25 <- as.data.frame(summary(em_pop_by_tissue_25$contrasts, infer = c(TRUE, TRUE))) %>%
  dplyr::mutate(Comparison_type = paste0("Population | ", Tissue))

tissue_by_pop_25 <- as.data.frame(summary(em_tissue_by_pop_25$contrasts, infer = c(TRUE, TRUE))) %>%
  dplyr::mutate(Comparison_type = paste0("Tissue | ", Population))

pop_by_dir_25 <- as.data.frame(summary(em_pop_by_dir_25$contrasts, infer = c(TRUE, TRUE))) %>%
  dplyr::mutate(Comparison_type = paste0("Population | ", direction))

dir_by_pop_25 <- as.data.frame(summary(em_dir_by_pop_25$contrasts, infer = c(TRUE, TRUE),
                                       by = NULL, adjust = "BH")) %>%
  dplyr::mutate(Comparison_type = paste0("Direction | ", Population))

## 2. Combine, attach significance --------------------------------------------

forest_df_25 <- bind_rows(
  dplyr::mutate(pop_marg_25,      dplyr::across(dplyr::everything(), as.character)),
  dplyr::mutate(tissue_marg_25,   dplyr::across(dplyr::everything(), as.character)),
  dplyr::mutate(dir_marg_25,      dplyr::across(dplyr::everything(), as.character)),
  dplyr::mutate(pop_by_tissue_25, dplyr::across(dplyr::everything(), as.character)),
  dplyr::mutate(tissue_by_pop_25, dplyr::across(dplyr::everything(), as.character)),
  dplyr::mutate(pop_by_dir_25,    dplyr::across(dplyr::everything(), as.character)),
  dplyr::mutate(dir_by_pop_25,    dplyr::across(dplyr::everything(), as.character))
) %>%
  dplyr::mutate(dplyr::across(c(ratio, asymp.LCL, asymp.UCL, p.value), as.numeric),
                sig = case_when(p.value < 0.001 ~ "***",
                                p.value < 0.01  ~ "**",
                                p.value < 0.05  ~ "*",
                                TRUE ~ "ns"))

## 3. Build simplified labels --------------------------------------------

forest_df_25 <- forest_df_25 %>%
  dplyr::mutate(
    g1 = str_trim(str_split_fixed(contrast, " / ", 2)[,1]),
    g2 = str_trim(str_split_fixed(contrast, " / ", 2)[,2]),
    # the grouping variable for each block (NA for marginal contrasts)
    by = dplyr::coalesce(
      if ("Tissue"     %in% names(.)) Tissue     else NA_character_,
      if ("Population" %in% names(.)) Population else NA_character_,
      if ("direction"  %in% names(.)) direction  else NA_character_
    ),
    label = if_else(is.na(by),
                    paste0(g1, " vs ", g2),
                    paste0(g1, "_", by, " vs ", g2, "_", by)),
    group_order = case_when(
      Comparison_type == "Population (marginal)"         ~ 1,
      Comparison_type == "Tissue (marginal)"             ~ 2,
      Comparison_type == "Direction (marginal)"          ~ 3,
      str_detect(Comparison_type, "^Population \\| (legs|ovary)") ~ 4,
      str_starts(Comparison_type, "Tissue \\|")          ~ 5,
      str_detect(Comparison_type, "^Population \\| [AB]_biased")  ~ 6,
      str_starts(Comparison_type, "Direction \\|")       ~ 7,
      TRUE ~ 8
    )
  ) %>%
  arrange(group_order, Comparison_type, desc(ratio)) %>%
  dplyr::mutate(label = forcats::fct_inorder(label))

write_csv(forest_df_25, "model_25/all_contrasts_forest_table.csv")

## 4. Plot ----------------------------------------------------------------

fig_forest_25 <- ggplot(forest_df_25,
                        aes(x = ratio, y = label, colour = sig != "ns")) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_pointrange(aes(xmin = asymp.LCL, xmax = asymp.UCL)) +
  geom_text(aes(label = sig, x = asymp.UCL), hjust = -0.3, size = 3.5, colour = "black") +
  scale_colour_manual(values = c("TRUE" = "firebrick", "FALSE" = "grey50"), guide = "none") +
  scale_y_discrete(limits = rev(levels(forest_df_25$label))) +   # keep block order top-to-bottom
  scale_x_log10(breaks = c(0.8, 0.9, 1, 1.1, 1.2, 1.3),
                expand = expansion(mult = c(0.02, 0.08))) +   # room for the stars
  labs(x = "Ratio (log scale)", y = NULL,
       title = "Pairwise contrasts: HEB magnitude (m_glmm_25)") +
  theme_bw(base_size = 11)
fig_forest_25

ggsave("model_25/forest_plot_contrasts.png", fig_forest_25, width = 9, height = 12, dpi = 300)


# Pairwise contrasts table for Excel ----------------------------------------
nice <- c(axi_PG = "AXI-PG", axg = "AXG", axp_WB = "AXP", axi_WB = "AXI-WB",
          legs = "Legs", ovary = "Ovary", A_biased = "A-biased", B_biased = "B-biased")

## Main contrasts (from forest_df_25) ----
main_tbl_25 <- forest_df_25 %>%
  dplyr::mutate(
    Comparison = dplyr::case_when(
      group_order == 1 ~ "Population",
      group_order == 2 ~ "Tissue",
      group_order == 3 ~ "Direction",
      group_order == 4 ~ "Population within tissue",
      group_order == 5 ~ "Tissue within population",
      group_order == 6 ~ "Population within direction",
      group_order == 7 ~ "Direction within population"
    ),
    `Pairwise contrast` = paste(dplyr::recode(g1, !!!nice), "vs", dplyr::recode(g2, !!!nice)),
    Group      = ifelse(is.na(by), "All", dplyr::recode(by, !!!nice)),
    Adjustment = dplyr::case_when(group_order %in% c(1, 4, 6) ~ "Tukey",
                                  group_order == 7            ~ "BH",
                                  TRUE                        ~ "None (single contrast)"),
    SE      = as.numeric(SE),
    z.ratio = as.numeric(z.ratio)
  )

## A/B ratio between populations (Population x direction interaction) ----
int_dir_tbl_25 <- as.data.frame(int_pop_dir_25) %>%
  dplyr::mutate(
    p1 = str_match(contrast, "^\\(A_biased / B_biased (\\S+)\\)")[, 2],
    p2 = str_match(contrast, "\\(A_biased / B_biased (\\S+)\\)$")[, 2],
    Comparison          = "A/B ratio between populations",
    `Pairwise contrast` = paste(dplyr::recode(p1, !!!nice), "vs", dplyr::recode(p2, !!!nice)),
    Group      = "All",
    Adjustment = "BH"
  )

## Legs/ovary ratio between populations (Population x Tissue interaction) ----
int_tis_tbl_25 <- as.data.frame(int_pop_tissue_25) %>%
  dplyr::mutate(
    p1 = str_match(contrast, "^\\(legs / ovary (\\S+)\\)")[, 2],
    p2 = str_match(contrast, "\\(legs / ovary (\\S+)\\)$")[, 2],
    Comparison          = "Legs/ovary ratio between populations",
    `Pairwise contrast` = paste(dplyr::recode(p1, !!!nice), "vs", dplyr::recode(p2, !!!nice)),
    Group      = "All",
    Adjustment = "BH"
  )

## Combine and format ----
contrasts_excel_25 <- dplyr::bind_rows(
  dplyr::select(main_tbl_25,    Comparison, `Pairwise contrast`, Group, ratio, SE, z.ratio, p.value, Adjustment),
  dplyr::select(int_tis_tbl_25, Comparison, `Pairwise contrast`, Group, ratio, SE, z.ratio, p.value, Adjustment),
  dplyr::select(int_dir_tbl_25, Comparison, `Pairwise contrast`, Group, ratio, SE, z.ratio, p.value, Adjustment)
) %>%
  dplyr::transmute(
    Comparison, `Pairwise contrast`, Group,
    Ratio          = round(ratio, 3),
    SE             = round(SE, 3),
    `Z ratio`      = round(z.ratio, 2),
    `P (adjusted)` = p.value,                      # exact P values
    Adjustment,
    Significant    = ifelse(p.value < 0.05, "Yes", "No")
  )

contrasts_excel_25
## Estimated marginal means sheet ----
emm_excel_25 <- dplyr::bind_rows(
  as.data.frame(em_pop_by_tissue_25$emmeans) %>% dplyr::mutate(Effect = "Population x Tissue", Level = Tissue),
  as.data.frame(em_dir_by_pop_25$emmeans)    %>% dplyr::mutate(Effect = "Population x Direction", Level = direction)
) %>%
  dplyr::transmute(
    Effect,
    Population           = dplyr::recode(as.character(Population), !!!nice),
    Level                = dplyr::recode(as.character(Level), !!!nice),
    `Estimated |log2FC|` = round(response, 3),
    SE                   = round(SE, 4),
    `Lower 95% CI`       = round(asymp.LCL, 3),
    `Upper 95% CI`       = round(asymp.UCL, 3)
  )

writexl::write_xlsx(list(Contrasts = contrasts_excel_25, `Estimated means` = emm_excel_25),
                    "model_25/m25_pairwise_contrasts.xlsx")



# m_glmm_24_log2dn --------------------------------------------------------
# m_glmm_24 structure with log2(dN) instead of scale(dN)
# Step 1: m_glmm_24_log2dn_pop (dN slope varies by population)
# Step 2: m_glmm_24_log2dn     (single dN slope, final model)
# Paste after the m_glmm_24 section (needs heb_all_dn, POP_ORDER, format_pval_full)

dir.create("model_24_log2dn", recursive = TRUE, showWarnings = FALSE)

heb_all_dn$Population <- factor(as.character(heb_all_dn$Population), levels = POP_ORDER)

# display names for tables and plots
nice <- c(axi_PG = "AXI-PG", axg = "AXG", axp_WB = "AXP", axi_WB = "AXI-WB",
          legs = "Legs", ovary = "Ovary", A_biased = "A-biased", B_biased = "B-biased")
pop_labs <- c(axi_PG = "AXI-PG", axg = "AXG", axp_WB = "AXP", axi_WB = "AXI-WB")
pop_cols <- c(axi_PG = "#CC79A7", axg = "#009E73", axp_WB = "#E69F00", axi_WB = "#56B4E9")


## log2 dN ----
# 405 rows have dN = 0 (identical A and B proteins), so add half the smallest non-zero dN
dN_pseudo <- min(heb_all_dn$dN[heb_all_dn$dN > 0]) / 2
dN_pseudo
sum(heb_all_dn$dN == 0)

heb_all_dn <- heb_all_dn %>%
  dplyr::mutate(log2_dN = log2(dN + dN_pseudo))
sum(!is.finite(heb_all_dn$log2_dN))     # should be 0


# m_glmm_24_log2dn_pop ----------------------------------------------------
# dN slope allowed to differ between populations

m_glmm_24_log2dn_pop <- glmmTMB(all_genes_HEB_mag ~ Population + Tissue + direction +
                                  Population:Tissue + Population:direction +
                                  log2_dN + Population:log2_dN +
                                  log2(baseMean) + (1 | OG),
                                dispformula = ~ Population * Tissue,
                                family = Gamma(link = "log"), data = heb_all_dn)

summary(m_glmm_24_log2dn_pop)
Anova(m_glmm_24_log2dn_pop)
AIC(m_glmm_24_log2dn_pop)
BIC(m_glmm_24_log2dn_pop)

## dN slope per population ----
# slope = change in log HEB magnitude per doubling of dN
# exp(slope) = fold change in HEB magnitude per doubling of dN
dn_slopes_pop <- as.data.frame(emtrends(m_glmm_24_log2dn_pop, ~ Population, var = "log2_dN"))
dn_slopes_pop

dn_slopes_pairs <- as.data.frame(pairs(emtrends(m_glmm_24_log2dn_pop, ~ Population, var = "log2_dN")))
dn_slopes_pairs      # Tukey adjusted


## Plot: dN slope per population ----
pred_dN_pop <- as.data.frame(ggpredict(m_glmm_24_log2dn_pop,
                                       terms = c("log2_dN [-14:-1 by=0.25]", "Population"))) %>%
  dplyr::mutate(dN = 2^x - dN_pseudo) %>%
  dplyr::filter(dN >= min(heb_all_dn$dN[heb_all_dn$dN > 0]))

fig_dN_pop <- ggplot(pred_dN_pop, aes(x = dN, y = predicted, colour = group, fill = group)) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 1) +
  scale_x_log10(labels = scales::label_number(drop0trailing = TRUE)) +
  scale_colour_manual(values = pop_cols, labels = pop_labs, name = "Population") +
  scale_fill_manual(values = pop_cols, labels = pop_labs, name = "Population") +
  labs(x = "dN (log scale)", y = "Predicted HEB magnitude (|log2FC|)") +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(), legend.title = element_text(face = "bold"))
fig_dN_pop
ggsave("model_24_log2dn/dN_slope_per_population.pdf", fig_dN_pop, width = 6.5, height = 4.5)


# m_glmm_24_log2dn --------------------------------------------------------
# Final model: m_glmm_24 structure with a single log2(dN) slope
# Needs heb_all_dn with log2_dN and dN_pseudo (made in the m_glmm_24_log2dn_pop section)

dir.create("model_24_log2dn", recursive = TRUE, showWarnings = FALSE)

# display names, P value format and significance stars
nice <- c(axi_PG = "AXI-PG", axg = "AXG", axp_WB = "AXP", axi_WB = "AXI-WB",
          legs = "Legs", ovary = "Ovary", A_biased = "A-biased", B_biased = "B-biased")
pop_labs <- c(axi_PG = "AXI-PG", axg = "AXG", axp_WB = "AXP", axi_WB = "AXI-WB")

fmt_p <- function(p) dplyr::case_when(p < 2.2e-16 ~ "< 2.2e-16",
                                      p < 0.001   ~ formatC(p, format = "e", digits = 3),
                                      TRUE        ~ formatC(p, format = "f", digits = 4))
sig_stars <- function(p) dplyr::case_when(p < 0.001 ~ "***", p < 0.01 ~ "**",
                                          p < 0.05 ~ "*", TRUE ~ "ns")


## Model ----
m_glmm_24_log2dn <- glmmTMB(all_genes_HEB_mag ~ Population + Tissue + direction +
                              Population:Tissue + Population:direction +
                              log2_dN + log2(baseMean) + (1 | OG),
                            dispformula = ~ Population * Tissue,
                            family = Gamma(link = "log"), data = heb_all_dn)

summary(m_glmm_24_log2dn)
Anova(m_glmm_24_log2dn)

# log2(dN) vs scale(dN): same rows, lower AIC = better fit
AIC(m_glmm_24, m_glmm_24_log2dn)

# single vs population-specific dN slope (report chi2, df, P from row 2)
lrt_dnpop <- anova(m_glmm_24_log2dn, m_glmm_24_log2dn_pop)
lrt_dnpop
AIC(m_glmm_24_log2dn, m_glmm_24_log2dn_pop)


## Diagnostics ----
res_24_log2dn <- simulateResiduals(fittedModel = m_glmm_24_log2dn)
pdf("model_24_log2dn/residuals_m_glmm_24_log2dn.pdf", width = 10, height = 10)
plot(res_24_log2dn)
plotResiduals(res_24_log2dn, form = heb_all_dn$Population)
dev.off()
testDispersion(res_24_log2dn)

# ICC and R2 on the latent scale (accounts for dispersion model)
v_re_l2  <- as.numeric(VarCorr(m_glmm_24_log2dn)$cond$OG)                  # OG variance
v_fix_l2 <- var(predict(m_glmm_24_log2dn, type = "link", re.form = NA))    # fixed effects variance
v_res_l2 <- mean(trigamma(1 / predict(m_glmm_24_log2dn, type = "disp")^2)) # residual variance

icc_r2_l2 <- tibble::tibble(
  ICC_adjusted   = v_re_l2 / (v_re_l2 + v_res_l2),
  R2_marginal    = v_fix_l2 / (v_fix_l2 + v_re_l2 + v_res_l2),
  R2_conditional = (v_fix_l2 + v_re_l2) / (v_fix_l2 + v_re_l2 + v_res_l2)
)
icc_r2_l2


## Wald test table ----
term_labs <- c("Population"           = "Population",
               "Tissue"               = "Tissue",
               "direction"            = "Direction",
               "log2_dN"              = "log2 dN",
               "log2(baseMean)"       = "log2 baseMean",
               "Population:Tissue"    = "Population × Tissue",
               "Population:direction" = "Population × Direction")

anova_l2 <- as.data.frame(Anova(m_glmm_24_log2dn))

tbl_wald_l2 <- anova_l2 %>%
  tibble::rownames_to_column("term") %>%
  dplyr::transmute(
    Term   = dplyr::recode(term, !!!term_labs),
    Result = paste0("χ² (", Df, ") = ", formatC(Chisq, format = "f", digits = 4),
                    ", P = ", fmt_p(`Pr(>Chisq)`)),
    Sig    = sig_stars(`Pr(>Chisq)`)
  )
tbl_wald_l2
readr::write_tsv(tbl_wald_l2, "model_24_log2dn/m24_log2dn_wald_text.tsv")


## emmeans ----
# marginal (averaged over the other terms)
em_pop_l2 <- emmeans(m_glmm_24_log2dn, ~ Population, type = "response")
em_tis_l2 <- emmeans(m_glmm_24_log2dn, ~ Tissue,     type = "response")
em_dir_l2 <- emmeans(m_glmm_24_log2dn, ~ direction,  type = "response")

# Population x Tissue
em_pop_by_tis_l2 <- emmeans(m_glmm_24_log2dn, ~ Population | Tissue, type = "response")
em_tis_by_pop_l2 <- emmeans(m_glmm_24_log2dn, ~ Tissue | Population, type = "response")

# Population x direction
em_pop_by_dir_l2 <- emmeans(m_glmm_24_log2dn, ~ Population | direction, type = "response")
em_dir_by_pop_l2 <- emmeans(m_glmm_24_log2dn, ~ direction | Population, type = "response")


## Pairwise contrasts ----
# Tukey for populations, BH for within-population and A/B ratio contrasts,
# single tests (overall tissue, overall direction) need no correction

# Population (avg.)
c_pop <- as.data.frame(summary(pairs(em_pop_l2, adjust = "tukey"), infer = c(TRUE, TRUE))) %>%
  dplyr::transmute(Comparison = "Population (avg.)", contrast = as.character(contrast),
                   Group = "", ratio, SE, asymp.LCL, asymp.UCL, z.ratio, p.value,
                   Adjustment = "Tukey")

# Tissue (avg.)
c_tis <- as.data.frame(summary(pairs(em_tis_l2), infer = c(TRUE, TRUE))) %>%
  dplyr::transmute(Comparison = "Tissue (avg.)", contrast = as.character(contrast),
                   Group = "", ratio, SE, asymp.LCL, asymp.UCL, z.ratio, p.value,
                   Adjustment = "None (single test)")

# Direction (avg.)
c_dir <- as.data.frame(summary(pairs(em_dir_l2), infer = c(TRUE, TRUE))) %>%
  dplyr::transmute(Comparison = "Direction (avg.)", contrast = as.character(contrast),
                   Group = "", ratio, SE, asymp.LCL, asymp.UCL, z.ratio, p.value,
                   Adjustment = "None (single test)")

# Populations within legs and within ovary
c_pop_tis <- as.data.frame(summary(pairs(em_pop_by_tis_l2, adjust = "tukey"), infer = c(TRUE, TRUE))) %>%
  dplyr::transmute(Comparison = dplyr::recode(as.character(Tissue), !!!nice),
                   contrast = as.character(contrast),
                   Group = "", ratio, SE, asymp.LCL, asymp.UCL, z.ratio, p.value,
                   Adjustment = "Tukey")

# Legs vs ovary within each population (BH across the 4 populations)
c_tis_pop <- as.data.frame(summary(pairs(em_tis_by_pop_l2), infer = c(TRUE, TRUE),
                                   by = NULL, adjust = "BH")) %>%
  dplyr::transmute(Comparison = "Legs vs ovary",
                   contrast = dplyr::recode(as.character(Population), !!!nice),
                   Group = "", ratio, SE, asymp.LCL, asymp.UCL, z.ratio, p.value,
                   Adjustment = "BH")

# Populations within A-biased and within B-biased genes
c_pop_dir <- as.data.frame(summary(pairs(em_pop_by_dir_l2, adjust = "tukey"), infer = c(TRUE, TRUE))) %>%
  dplyr::transmute(Comparison = paste(dplyr::recode(as.character(direction), !!!nice), "genes"),
                   contrast = as.character(contrast),
                   Group = "", ratio, SE, asymp.LCL, asymp.UCL, z.ratio, p.value,
                   Adjustment = "Tukey")

# A- vs B-biased within each population (BH across the 4 populations)
c_dir_pop <- as.data.frame(summary(pairs(em_dir_by_pop_l2), infer = c(TRUE, TRUE),
                                   by = NULL, adjust = "BH")) %>%
  dplyr::transmute(Comparison = "A- vs B-biased within population",
                   contrast = dplyr::recode(as.character(Population), !!!nice),
                   Group = "", ratio, SE, asymp.LCL, asymp.UCL, z.ratio, p.value,
                   Adjustment = "BH")

# A/B ratio between populations (BH)
# contrast looks like "(A_biased / B_biased axi_PG) / (A_biased / B_biased axg)"
c_dir_between <- as.data.frame(summary(pairs(pairs(em_dir_by_pop_l2), by = NULL, adjust = "BH"),
                                       infer = c(TRUE, TRUE))) %>%
  dplyr::mutate(p1 = stringr::str_match(contrast, "^\\(A_biased / B_biased (\\S+)\\)")[, 2],
                p2 = stringr::str_match(contrast, "\\(A_biased / B_biased (\\S+)\\)$")[, 2]) %>%
  dplyr::transmute(Comparison = "A- vs B-biased between populations",
                   contrast = paste(p1, "/", p2),
                   Group = "", ratio, SE, asymp.LCL, asymp.UCL, z.ratio, p.value,
                   Adjustment = "BH")

# combine (used for both the table and the forest plot)
contrasts_l2 <- dplyr::bind_rows(c_pop, c_tis, c_dir, c_pop_tis, c_tis_pop,
                                 c_pop_dir, c_dir_pop, c_dir_between) %>%
  dplyr::mutate(
    g1 = stringr::str_trim(stringr::str_split_fixed(contrast, " / ", 2)[, 1]),
    g2 = stringr::str_trim(stringr::str_split_fixed(contrast, " / ", 2)[, 2]),
    Contrast = ifelse(g2 == "", dplyr::recode(g1, !!!nice),
                      paste(dplyr::recode(g1, !!!nice), "vs", dplyr::recode(g2, !!!nice)))
  )

tbl_contrasts_l2 <- contrasts_l2 %>%
  dplyr::transmute(
    Comparison,
    Contrast,
    Group,
    Ratio       = round(ratio, 3),
    SE          = round(SE, 3),
    `Z ratio`   = round(z.ratio, 2),
    Padj        = p.value,                       # exact P
    Adjustment,
    Significant = ifelse(p.value < 0.05, "Yes", "No"),
    `95% CI`    = paste0(round(asymp.LCL, 3), "–", round(asymp.UCL, 3))
  )
tbl_contrasts_l2
readr::write_tsv(tbl_contrasts_l2, "model_24_log2dn/m24_log2dn_all_contrasts.tsv")


## Emmeans plot ----
# (top) Population x Tissue, (bottom) Population x direction, shared y range
em_pt_df_l2 <- as.data.frame(em_pop_by_tis_l2)
em_pd_df_l2 <- as.data.frame(em_dir_by_pop_l2)

y_range_l2 <- range(c(em_pt_df_l2$asymp.LCL, em_pt_df_l2$asymp.UCL,
                      em_pd_df_l2$asymp.LCL, em_pd_df_l2$asymp.UCL))

fig_emm_pt_l2 <- ggplot(em_pt_df_l2, aes(x = Population, y = response, colour = Tissue)) +
  geom_point(position = position_dodge(width = 0.4), size = 2) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.15,
                position = position_dodge(width = 0.4)) +
  scale_x_discrete(labels = pop_labs) +
  scale_colour_discrete(labels = c(legs = "Legs", ovary = "Ovary")) +
  coord_cartesian(ylim = y_range_l2) +
  labs(x = NULL, y = "HEB magnitude (|log2FC|)", colour = "Tissue") +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(), legend.title = element_text(face = "bold"))

fig_emm_pd_l2 <- ggplot(em_pd_df_l2, aes(x = Population, y = response, colour = direction)) +
  geom_point(position = position_dodge(width = 0.4), size = 2) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.15,
                position = position_dodge(width = 0.4)) +
  scale_x_discrete(labels = pop_labs) +
  scale_colour_manual(values = c(A_biased = "#0072B2", B_biased = "#D55E00"),
                      labels = c(A_biased = "A-biased", B_biased = "B-biased")) +
  coord_cartesian(ylim = y_range_l2) +
  labs(x = NULL, y = "HEB magnitude (|log2FC|)", colour = "HEB") +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(), legend.title = element_text(face = "bold"))

fig_emm_l2 <- fig_emm_pt_l2 / fig_emm_pd_l2
fig_emm_l2
ggsave("model_24_log2dn/emmeans_interactions.pdf", fig_emm_l2, width = 7, height = 7, device = cairo_pdf)


## Forest plot ----
forest_l2 <- contrasts_l2 %>%
  dplyr::mutate(block = factor(Comparison, levels = unique(Comparison)),
                y_id  = paste0(block, "___", Contrast),
                sig   = dplyr::case_when(p.value < 0.001 ~ "***", p.value < 0.01 ~ "**",
                                         p.value < 0.05 ~ "*", TRUE ~ "")) %>%
  dplyr::mutate(y_id = factor(y_id, levels = rev(unique(y_id))))

fig_forest_l2 <- ggplot(forest_l2, aes(x = ratio, y = y_id, colour = p.value < 0.05)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_pointrange(aes(xmin = asymp.LCL, xmax = asymp.UCL), size = 0.3) +
  geom_text(aes(x = asymp.UCL, label = sig), hjust = -0.3, size = 3.5, colour = "black") +
  scale_colour_manual(values = c(`TRUE` = "firebrick", `FALSE` = "grey50"), guide = "none") +
  scale_y_discrete(labels = function(x) sub(".*___", "", x)) +
  scale_x_log10(breaks = c(0.8, 0.9, 1, 1.1, 1.2, 1.3),
                expand = expansion(mult = c(0.02, 0.08))) +
  facet_grid(block ~ ., scales = "free_y", space = "free_y", switch = "y") +
  labs(x = "Ratio (log scale)", y = NULL) +
  theme_bw(base_size = 11) +
  theme(strip.placement = "outside",
        strip.text.y.left = element_text(angle = 0, face = "bold", hjust = 1),
        strip.background = element_blank(),
        panel.grid.minor = element_blank())
fig_forest_l2
ggsave("model_24_log2dn/forest_plot_contrasts.pdf", fig_forest_l2, width = 9, height = 12, device = cairo_pdf)


## dN vs HEB magnitude plot ----
# model prediction averaged over population, tissue and direction, x on log2 scale
pred_dN_l2 <- as.data.frame(ggemmeans(m_glmm_24_log2dn, terms = "log2_dN [-14:-1 by=0.25]")) %>%
  dplyr::filter(x >= log2(0.0001), x <= max(heb_all_dn$log2_dN))

# slope label (log-link scale)
coef_dN_l2 <- fixef(m_glmm_24_log2dn)$cond["log2_dN"]
se_dN_l2   <- sqrt(diag(vcov(m_glmm_24_log2dn)$cond))["log2_dN"]

lab_dN_l2 <- paste0("β = ", round(coef_dN_l2, 3),
                    " (95% CI ", round(coef_dN_l2 - 1.96 * se_dN_l2, 3), "–",
                    round(coef_dN_l2 + 1.96 * se_dN_l2, 3), ")\n",
                    "χ²(1) = ", round(anova_l2["log2_dN", "Chisq"], 2),
                    ", P = ", fmt_p(anova_l2["log2_dN", "Pr(>Chisq)"]))

# % change in HEB magnitude per doubling of dN (for the text)
(exp(coef_dN_l2) - 1) * 100

fig_dN_l2 <- ggplot() +
  geom_point(data = heb_all_dn %>% dplyr::filter(dN > 0.0001),
             aes(x = log2_dN, y = all_genes_HEB_mag), colour = "grey50", alpha = 0.1, size = 0.6) +
  geom_ribbon(data = pred_dN_l2, aes(x = x, ymin = conf.low, ymax = conf.high),
              fill = "#4472C4", alpha = 0.3) +
  geom_line(data = pred_dN_l2, aes(x = x, y = predicted), colour = "#4472C4", linewidth = 1.1) +
  annotate("text", x = Inf, y = Inf, label = lab_dN_l2, hjust = 1.05, vjust = 1.3, size = 3.4) +
  scale_x_continuous(breaks = c(-12.5, -10, -7.5, -5, -2.5),
                     labels = function(x) signif(2^x, 1)) +
  coord_cartesian(ylim = c(0, 3)) +            # hides extreme tail from view only
  labs(x = "dN", y = "HEB magnitude (|log2FC|)") +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank())
fig_dN_l2
ggsave("model_24_log2dn/HEB_vs_dN.pdf", fig_dN_l2, width = 6.5, height = 4.5, device = cairo_pdf)

# number of orthologs hidden from the plot (for the caption)
heb_all_dn %>% dplyr::filter(dN <= 0.0001) %>% dplyr::distinct(OG) %>% nrow()














