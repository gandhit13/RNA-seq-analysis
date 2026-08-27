
# 1. Setup ------------------------------------------------------------------------

setwd("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/models")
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

deseq2_dir <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/commonOrtho_paj0.5_min10counts_unfiltered"

populations <- tribble(
  ~Lineage, ~deseq2_prefix,
  "AXG",    "axg",
  "AXP",    "axp_WB",
  "AXI",    "axi_WB",
  "AXI",    "axi_PG"
)

tissues <- c("legs", "ovary")

# Output sub-folders
dir.create("models/05_HEB_magnitude",      showWarnings = FALSE)
dir.create("models/06_HEB_magnitude_highbias", showWarnings = FALSE)
dir.create("models/07_overall_bias", showWarnings = FALSE)
dir.create("models/08_direction", showWarnings = FALSE)
dir.create("models/09_split_response", showWarnings = FALSE)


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
table(heb_raw$Population, heb_raw$Tissue)  # All pop x tissues have ~4500-5000 genes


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

dim(heb) # 4335 x 12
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
heb %>% group_by(Population) %>% summarise(median_baseMean = median(baseMean), n = n())

ggplot(heb, aes(x = Population, y = log10(baseMean))) +
  geom_boxplot() +
  theme_bw()

ggplot(heb, aes(x = HEB_mag)) +
  geom_histogram(bins = 60) +
  facet_wrap(~ Population) +
  theme_bw()


# 5. HEB magnitude --------------------------------------------------------------------------

## a. Models --------------------------------------------------------------------------

# LM 
m_lm <- lm(HEB_mag ~ Population * Tissue + log2(baseMean), data = heb)
summary(m_lm)

# LMM - Gaussian distribution 
m_lmer <- lmer(HEB_mag ~ Population * Tissue + log2(baseMean) + (1 | OG), data = heb)

summary(m_lmer)
icc(m_lmer)   # ~50% of variance due to between-OG variance

# GLMM - Gamma distribution (log link)
m_glmm <- glmmTMB(HEB_mag ~ Population * Tissue + log2(baseMean) + (1 | OG),
                  data = heb, family = Gamma(link = "log"))
m_glmm2 <- glmmTMB(HEB_mag ~ Population + Tissue + log2(baseMean) + (1 | OG),
                   data = heb, family = Gamma(link = "log"))

summary(m_glmm)
summary(m_glmm2)


## b. Diagnostics ------------------------------------------------------------------------

pdf("models/05_HEB_magnitude/diagnostics_m_lm.pdf", width = 10, height = 12)
check_model(m_lm)
dev.off()

pdf("models/05_HEB_magnitude/diagnostics_m_lmer.pdf", width = 10, height = 12)
check_model(m_lmer)
dev.off()

pdf("models/05_HEB_magnitude/diagnostics_m_glmm_interaction.pdf", width = 10, height = 12)
check_model(m_glmm)
dev.off()

pdf("models/05_HEB_magnitude/diagnostics_m_glmm_additive.pdf", width = 10, height = 12)
check_model(m_glmm2)
dev.off()

# DHARMa (more reliable than check_model() for GLMMs)
#res_glmm <- simulateResiduals(fittedModel = m_glmm2, n = 250)
#pdf("05_HEB_magnitude/dharma_m_glmm_additive.pdf", width = 8, height = 6)
#plot(res_glmm)
#dev.off()
#testOutliers(res_glmm, type = "bootstrap")
#plotResiduals(res_glmm, form = heb$Population)
#plotResiduals(res_glmm, form = heb$Tissue)

## c. Results tables ------------------------------------------------------------------

anova_lmer <- as.data.frame(anova(m_lmer, type = 2)) %>%
  rownames_to_column("Term") %>% mutate(Model = "LMM Gaussian (interaction)")
anova_glmm <- as.data.frame(car::Anova(m_glmm)) %>%
  rownames_to_column("Term") %>% rename(`F value` = Chisq, `Pr(>F)` = `Pr(>Chisq)`) %>%
  mutate(Model = "GLMM Gamma (interaction)")
anova_glmm2 <- as.data.frame(car::Anova(m_glmm2)) %>%
  rownames_to_column("Term") %>% rename(`F value` = Chisq, `Pr(>F)` = `Pr(>Chisq)`) %>%
  mutate(Model = "GLMM Gamma (additive)")

anova_table_s5 <- bind_rows(anova_lmer, anova_glmm, anova_glmm2) %>% select(Model, Term, everything())
write_csv(anova_table_s5, "models/05_HEB_magnitude/anova_results.csv")
anova_table_s5

# Interaction vs additive: is Population:Tissue worth keeping? (within Gamma family)
anova(m_glmm, m_glmm2)

# AIC/BIC 
model_comparison_s5 <- tibble(
  Model = c("m_lmer (Gaussian, interaction)", "m_glmm (Gamma, interaction)", "m_glmm2 (Gamma, additive)"),
  AIC = c(AIC(m_lmer), AIC(m_glmm), AIC(m_glmm2)),
  BIC = c(BIC(m_lmer), BIC(m_glmm), BIC(m_glmm2))
)
write_csv(model_comparison_s5, "models/05_HEB_magnitude/AIC_BIC_comparison.csv")
model_comparison_s5

sjPlot::tab_model(
  m_lmer, m_glmm, m_glmm2,
  show.re.var = TRUE, show.icc = TRUE,
  dv.labels = c("Gaussian (interaction)", "Gamma (interaction)", "Gamma (additive, FINAL)"),
  file = "models/05_HEB_magnitude/model_summary_table.doc"
)


## d. emmeans / pairwise comparisons ---------------------------------------------------

# FOR m_glmm (adjusted with tukey multiple testing correction)
# Comparing tissues within populations
em_tissue_within_pop_glmm <- emmeans(m_glmm, specs = pairwise ~ Tissue | Population,
                                     type = "response", infer = TRUE)
em_tissue_within_pop_glmm$emmeans #note: these p-values are not informative
em_tissue_within_pop_glmm$contrasts

# Comparing populations within tissues
em_pop_within_tissue_glmm <- emmeans(m_glmm, specs = pairwise ~ Population | Tissue,
                                     type = "response", infer = TRUE)
em_pop_within_tissue_glmm$emmeans
em_pop_within_tissue_glmm$contrasts

write_csv(as.data.frame(em_tissue_within_pop_glmm$emmeans), "models/05_HEB_magnitude/emmeans_tissue_within_pop_m_glmm.csv")
write_csv(as.data.frame(em_tissue_within_pop_glmm$contrasts), "models/05_HEB_magnitude/contrasts_tissue_within_pop_m_glmm.csv")
write_csv(as.data.frame(em_pop_within_tissue_glmm$emmeans), "models/05_HEB_magnitude/emmeans_pop_within_tissue_m_glmm.csv")
write_csv(as.data.frame(em_pop_within_tissue_glmm$contrasts), "models/05_HEB_magnitude/contrasts_pop_within_tissue_m_glmm.csv")


# FOR m_glmm2 (adjusted with tukey multiple testing correction)
em_tissue_overall_glmm2 <- emmeans(m_glmm2, ~ Tissue, type = "response")
em_tissue_overall_glmm2
pairs(em_tissue_overall_glmm2)

em_pop_overall_glmm2 <- emmeans(m_glmm2, specs = pairwise ~ Population, type = "response", infer = TRUE)
em_pop_overall_glmm2$emmeans
em_pop_overall_glmm2$contrasts

write_csv(as.data.frame(em_tissue_overall_glmm2), "models/05_HEB_magnitude/emmeans_tissue_m_glmm2.csv")
write_csv(as.data.frame(pairs(em_tissue_overall_glmm2)), "models/05_HEB_magnitude/contrasts_tissue_m_glmm2.csv")
write_csv(as.data.frame(em_pop_overall_glmm2$emmeans), "models/05_HEB_magnitude/emmeans_population_m_glmm2.csv")
write_csv(as.data.frame(em_pop_overall_glmm2$contrasts), "models/05_HEB_magnitude/contrasts_population_m_glmm2.csv")

## e. Plots -----------------------------------------------------------------------------

# Forest plot for m_glmm2
fig_coef_s5_m2 <- sjPlot::plot_model(m_glmm2, show.values = TRUE, value.offset = 0.3, title = "") +
  theme_bw(base_size = 12) + labs(y = "Estimate (log scale)")
fig_coef_s5_m2
ggsave("models/05_HEB_magnitude/m_glmm2_coefficients.png", fig_coef_s5_m2, width = 6, height = 4, dpi = 300)

# Forest plot for m_glmm
fig_coef_s5 <- sjPlot::plot_model(m_glmm, show.values = TRUE, value.offset = 0.3, title = "") +
  theme_bw(base_size = 12) + labs(y = "Estimate (log scale)")
fig_coef_s5
ggsave("models/05_HEB_magnitude/m_glmm_coefficients.png", fig_coef_s5, width = 6, height = 4, dpi = 300)

# Emmeans plot for m_glmm (interaction model — faceting is valid here)
em_df_s5 <- as.data.frame(em_pop_within_tissue_glmm$emmeans)
fig_means_s5 <- ggplot(heb, aes(x = Population, y = HEB_mag)) +
  geom_jitter(width = 0.15, alpha = 0.15, size = 0.8, colour = "grey50") +
  geom_pointrange(data = em_df_s5, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL),
                  colour = "firebrick", size = 0.6) +
  facet_wrap(~ Tissue) +
  labs(x = NULL, y = "HEB magnitude (|log2FoldChange|)") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_means_s5
ggsave("models/05_HEB_magnitude/m_glmm_estimated_means.png", fig_means_s5, width = 7, height = 4, dpi = 300)


## Emmeans plots for m_glmm2 (additive model — main effects only, no interaction) -------------

em_population_glmm2 <- emmeans(m_glmm2, specs = pairwise ~ Population, type = "response")
em_population_glmm2$emmeans
em_population_glmm2$contrasts

em_tissue_glmm2 <- emmeans(m_glmm2, specs = pairwise ~ Tissue, type = "response")
em_tissue_glmm2$emmeans
em_tissue_glmm2$contrasts

# Population main effect (marginal over Tissue)
em_df_population_glmm2 <- as.data.frame(em_population_glmm2$emmeans)

fig_means_s5_m2_pop <- ggplot(heb, aes(x = Population, y = HEB_mag)) +
  geom_jitter(width = 0.15, alpha = 0.15, size = 0.8, colour = "grey50") +
  geom_pointrange(data = em_df_population_glmm2, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL),
                  colour = "firebrick", size = 0.6) +
  labs(x = NULL, y = "HEB magnitude (|log2FoldChange|)") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_means_s5_m2_pop
ggsave("models/05_HEB_magnitude/m_glmm2_estimated_means_population.png", fig_means_s5_m2_pop, width = 6, height = 4, dpi = 300)

# Tissue main effect (marginal over Population)
em_df_tissue_glmm2 <- as.data.frame(em_tissue_glmm2$emmeans)

fig_means_s5_m2_tissue <- ggplot(heb, aes(x = Tissue, y = HEB_mag)) +
  geom_jitter(width = 0.15, alpha = 0.15, size = 0.8, colour = "grey50") +
  geom_pointrange(data = em_df_tissue_glmm2, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL),
                  colour = "firebrick", size = 0.6) +
  labs(x = NULL, y = "HEB magnitude (|log2FoldChange|)") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_means_s5_m2_tissue
ggsave("models/05_HEB_magnitude/m_glmm2_estimated_means_tissue.png", fig_means_s5_m2_tissue, width = 6, height = 4, dpi = 300)



# 6. HEB magnitude for strongly-biased genes (HEB_mag > 1.5) --------------

heb_hebmag_high <- heb %>% filter(HEB_mag > 1.5)
dim(heb_hebmag_high)
heb_hebmag_high %>% dplyr::count(Population, Tissue)   # all cells above 20-30 -- good to go


## a. GLMM on the filtered subset ------------------------------------------------------

m_glmm_hebhigh <- glmmTMB(HEB_mag ~ Population * Tissue + log2(baseMean) + (1 | OG),
                          data = heb_hebmag_high, family = Gamma(link = "log"))
m_glmm2_hebhigh <- glmmTMB(HEB_mag ~ Population + Tissue + log2(baseMean) + (1 | OG),
                           data = heb_hebmag_high, family = Gamma(link = "log"))

car::Anova(m_glmm_hebhigh)  # pop, tissue, pop:tissue significant
car::Anova(m_glmm2_hebhigh) # pop, tissue, pop:tissue significant
anova(m_glmm_hebhigh, m_glmm2_hebhigh)   # interaction significant here - use m_glmm_hebhigh as primary


## b. Diagnostics -------------------------------------------------------------------------

pdf("models/06_HEB_magnitude_highbias/diagnostics_m_glmm_hebmag_high.pdf", width = 10, height = 15)
check_model(m_glmm_hebhigh)
check_model(m_glmm2_hebhigh)
dev.off()


## c. Results tables ------------------------------------------------------------------------

anova_hebhigh <- as.data.frame(car::Anova(m_glmm_hebhigh)) %>%
  rownames_to_column("Term") %>% rename(`F value` = Chisq, `Pr(>F)` = `Pr(>Chisq)`) %>%
  mutate(Model = "GLMM Gamma (interaction, HEB_mag>1.5)")
anova_hebhigh2 <- as.data.frame(car::Anova(m_glmm2_hebhigh)) %>%
  rownames_to_column("Term") %>% rename(`F value` = Chisq, `Pr(>F)` = `Pr(>Chisq)`) %>%
  mutate(Model = "GLMM Gamma (additive, HEB_mag>1.5)")

anova_table_s6 <- bind_rows(anova_hebhigh, anova_hebhigh2) %>% select(Model, Term, everything())
anova_table_s6
write_csv(anova_table_s6, "models/06_HEB_magnitude_highbias/anova_results.csv")

model_comparison_s6 <- tibble(
  Model = c("m_glmm_hebhigh (interaction)", "m_glmm2_hebhigh (additive)"),
  AIC = c(AIC(m_glmm_hebhigh), AIC(m_glmm2_hebhigh)),
  BIC = c(BIC(m_glmm_hebhigh), BIC(m_glmm2_hebhigh))
)
model_comparison_s6
write_csv(model_comparison_s6, "models/06_HEB_magnitude_highbias/AIC_BIC_comparison.csv")

sjPlot::tab_model(
  m_glmm_hebhigh, m_glmm2_hebhigh,
  show.re.var = TRUE, show.icc = TRUE,
  dv.labels = c("Gamma (interaction)", "Gamma (additive)"),
  file = "models/06_HEB_magnitude_highbias/model_summary_table.html"
)


## d. emmeans (for m_glmm_hebhigh) -------------------

em_tissue_within_pop_hebhigh <- emmeans(m_glmm_hebhigh, specs = pairwise ~ Tissue | Population,
                                        type = "response", infer = TRUE)
em_tissue_within_pop_hebhigh$emmeans
em_tissue_within_pop_hebhigh$contrasts

em_pop_within_tissue_hebhigh <- emmeans(m_glmm_hebhigh, specs = pairwise ~ Population | Tissue,
                                        type = "response", infer = TRUE)
em_pop_within_tissue_hebhigh$emmeans
em_pop_within_tissue_hebhigh$contrasts

write_csv(as.data.frame(em_tissue_within_pop_hebhigh$emmeans), "models/06_HEB_magnitude_highbias/emmeans_tissue_within_pop.csv")
write_csv(as.data.frame(em_tissue_within_pop_hebhigh$contrasts), "models/06_HEB_magnitude_highbias/contrasts_tissue_within_pop.csv")
write_csv(as.data.frame(em_pop_within_tissue_hebhigh$emmeans), "models/06_HEB_magnitude_highbias/emmeans_pop_within_tissue.csv")
write_csv(as.data.frame(em_pop_within_tissue_hebhigh$contrasts), "models/06_HEB_magnitude_highbias/contrasts_pop_within_tissue.csv")


## e. plots (for m_glmm_hebhigh) -------------------

# pop within tissue
em_df_pop_within_tissue_hebhigh <- as.data.frame(em_pop_within_tissue_hebhigh$emmeans)

fig_means_hebhigh_pop <- ggplot(heb_hebmag_high, aes(x = Population, y = HEB_mag)) +
  geom_jitter(width = 0.15, alpha = 0.15, size = 0.8, colour = "grey50") +
  geom_pointrange(data = em_df_pop_within_tissue_hebhigh,
                  aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL),
                  colour = "firebrick", size = 0.6) +
  facet_wrap(~ Tissue) +
  labs(x = NULL, y = "HEB magnitude (HEB_mag > 1.5 only)") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_means_hebhigh_pop
ggsave("models/06_HEB_magnitude_highbias/m_glmm_hebhigh_estimated_means_pop_within_tissue.png",
       fig_means_hebhigh_pop, width = 7, height = 4, dpi = 300)

# tissue within pop
em_df_tissue_within_pop_hebhigh <- as.data.frame(em_tissue_within_pop_hebhigh$emmeans)

fig_means_hebhigh_tissue <- ggplot(heb_hebmag_high, aes(x = Tissue, y = HEB_mag)) +
  geom_jitter(width = 0.15, alpha = 0.15, size = 0.8, colour = "grey50") +
  geom_pointrange(data = em_df_tissue_within_pop_hebhigh,
                  aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL),
                  colour = "firebrick", size = 0.6) +
  facet_wrap(~ Population) +
  labs(x = NULL, y = "HEB magnitude (HEB_mag > 1.5 only)") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_means_hebhigh_tissue
ggsave("models/06_HEB_magnitude_highbias/m_glmm_hebhigh_estimated_means_tissue_within_pop.png",
       fig_means_hebhigh_tissue, width = 7, height = 4, dpi = 300)

# coefficient plot
fig_coef_s6 <- sjPlot::plot_model(m_glmm_hebhigh, show.values = TRUE, value.offset = 0.3, title = "") +
  theme_bw(base_size = 12) + labs(y = "Estimate (log scale)")
fig_coef_s6
ggsave("models/06_HEB_magnitude_highbias/m_glmm_hebhigh_coefficients.png", fig_coef_s6, width = 6, height = 4, dpi = 300)


## f. emmeans (for m_glmm2_hebhigh) -------------------

em_population_hebhigh2 <- emmeans(m_glmm2_hebhigh, specs = pairwise ~ Population,
                                  type = "response", infer = TRUE)
em_population_hebhigh2$emmeans
em_population_hebhigh2$contrasts

em_tissue_hebhigh2 <- emmeans(m_glmm2_hebhigh, specs = pairwise ~ Tissue,
                              type = "response", infer = TRUE)
em_tissue_hebhigh2$emmeans
em_tissue_hebhigh2$contrasts

write_csv(as.data.frame(em_population_hebhigh2$emmeans), "models/06_HEB_magnitude_highbias/emmeans_population_m2.csv")
write_csv(as.data.frame(em_population_hebhigh2$contrasts), "models/06_HEB_magnitude_highbias/contrasts_population_m2.csv")
write_csv(as.data.frame(em_tissue_hebhigh2$emmeans), "models/06_HEB_magnitude_highbias/emmeans_tissue_m2.csv")
write_csv(as.data.frame(em_tissue_hebhigh2$contrasts), "models/06_HEB_magnitude_highbias/contrasts_tissue_m2.csv")


## g. plots (for m_glmm2_hebhigh) -------------------

# Population main effect (marginal over Tissue)
em_df_population_hebhigh2 <- as.data.frame(em_population_hebhigh2$emmeans)

fig_means_hebhigh2_pop <- ggplot(heb_hebmag_high, aes(x = Population, y = HEB_mag)) +
  geom_jitter(width = 0.15, alpha = 0.15, size = 0.8, colour = "grey50") +
  geom_pointrange(data = em_df_population_hebhigh2,
                  aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL),
                  colour = "firebrick", size = 0.6) +
  labs(x = NULL, y = "HEB magnitude (HEB_mag > 1.5 only)") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_means_hebhigh2_pop
ggsave("models/06_HEB_magnitude_highbias/m_glmm2_hebhigh_estimated_means_population.png",
       fig_means_hebhigh2_pop, width = 6, height = 4, dpi = 300)

# Tissue main effect (marginal over Population)
em_df_tissue_hebhigh2 <- as.data.frame(em_tissue_hebhigh2$emmeans)

fig_means_hebhigh2_tissue <- ggplot(heb_hebmag_high, aes(x = Tissue, y = HEB_mag)) +
  geom_jitter(width = 0.15, alpha = 0.15, size = 0.8, colour = "grey50") +
  geom_pointrange(data = em_df_tissue_hebhigh2,
                  aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL),
                  colour = "firebrick", size = 0.6) +
  labs(x = NULL, y = "HEB magnitude (HEB_mag > 1.5 only)") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_means_hebhigh2_tissue
ggsave("models/06_HEB_magnitude_highbias/m_glmm2_hebhigh_estimated_means_tissue.png",
       fig_means_hebhigh2_tissue, width = 6, height = 4, dpi = 300)

# coefficient plot
fig_coef_s6_m2 <- sjPlot::plot_model(m_glmm2_hebhigh, show.values = TRUE, value.offset = 0.3, title = "") +
  theme_bw(base_size = 12) + labs(y = "Estimate (log scale)")
fig_coef_s6_m2
ggsave("models/06_HEB_magnitude_highbias/m_glmm2_hebhigh_coefficients.png", fig_coef_s6_m2, width = 6, height = 4, dpi = 300)



# 7. DISCONTINUED: Is A-biased status enriched by tissue or population? -----------------

heb <- heb %>% mutate(A_biased = ifelse(direction == "A_biased", 1, 0))
head(heb)
unique(heb$A_biased)

## a. Models --------------------------------------------------------------------------

m_enrich_int <- glmmTMB(A_biased ~ Tissue * Population + log10(baseMean) + (1 | OG),
                        data = heb, family = binomial)

m_enrich <- glmmTMB(A_biased ~ Tissue + Population + log10(baseMean) + (1 | OG),
                    data = heb, family = binomial)

## b. Diagnostics ------------------------------------------------------------------------

## TO DO:
res_enrich <- simulateResiduals(fittedModel = m_enrich_int, n = 250)
pdf("models/07_overall_bias/dharma_m_enrich_int.pdf", width = 8, height = 6)
plot(res_enrich)
dev.off()

## c. Results tables --------------------------------------------------------------------

anova_table_s8 <- as.data.frame(car::Anova(m_enrich_int)) %>%
  rownames_to_column("Term") %>% rename(`Chisq` = Chisq, `Pr(>Chisq)` = `Pr(>Chisq)`)
write_csv(anova_table_s8, "models/07_overall_bias/anova_results.csv")
anova_table_s8

anova(m_enrich_int, m_enrich)   # is the Tissue:Population interaction needed = no

## d. emmeans / pairwise comparisons ---------------------------------------------------

# Tissue within Population
em_enrich <- emmeans(m_enrich_int, ~ Tissue | Population, type = "response")
em_enrich
pairs(em_enrich, adjust = "tukey")

tidy_em_enrich <- broom::tidy(em_enrich, conf.int = TRUE)
tidy_pairs_enrich <- broom::tidy(pairs(em_enrich, adjust = "tukey"), conf.int = TRUE)
write_csv(tidy_em_enrich, "models/07_overall_bias/emmeans_tissue_within_pop.csv")
write_csv(tidy_pairs_enrich, "models/07_overall_bias/contrasts_tissue_within_pop.csv")

# Population within Tissue
em_enrich_pop <- emmeans(m_enrich_int, ~ Population | Tissue, type = "response")
em_enrich_pop
pairs(em_enrich_pop, adjust = "tukey")

tidy_em_enrich_pop <- broom::tidy(em_enrich_pop, conf.int = TRUE)
tidy_pairs_enrich_pop <- broom::tidy(pairs(em_enrich_pop, adjust = "tukey"), conf.int = TRUE)
write_csv(tidy_em_enrich_pop, "models/07_overall_bias/emmeans_pop_within_tissue.csv")
write_csv(tidy_pairs_enrich_pop, "models/07_overall_bias/contrasts_pop_within_tissue.csv")


## e. Plots -----------------------------------------------------------------------------

fig_enrich <- as.data.frame(em_enrich) %>%
  ggplot(aes(x = Population, y = prob, colour = Tissue)) +
  geom_pointrange(aes(ymin = asymp.LCL, ymax = asymp.UCL), position = position_dodge(width = 0.4), size = 0.6) +
  geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey40") +
  labs(x = NULL, y = "Predicted probability of A-biased") +
  theme_bw(base_size = 12)
ggsave("models/07_overall_bias/predicted_probability.png", fig_enrich, width = 6, height = 4, dpi = 300)
fig_enrich

pdf("models/07_overall_bias/comparison_arrows.pdf", width = 8, height = 6)
plot(em_enrich, comparisons = TRUE) + theme_bw()
dev.off()


# 8. Does direction (A- vs B-biased) influence HEB magnitude? -------------------------

## a. Models --------------------------------------------------------------------------

# GLMM - Gamma, direction added additively to the Section 5 additive model
m_glmm_dir <- glmmTMB(HEB_mag ~ Population + Tissue + direction + log2(baseMean) + (1 | OG),
                      data = heb, family = Gamma(link = "log"))
summary(m_glmm_dir)
check_collinearity(m_glmm_dir)   # direction VIF inflated 

# GLMM - Gamma, does direction interact with Population/Tissue?
m_glmm_dir_int <- glmmTMB(HEB_mag ~ Population * Tissue * direction + log2(baseMean) + (1 | OG),
                          data = heb, family = Gamma(link = "log"))
summary(m_glmm_dir_int)
check_collinearity(m_glmm_dir_int)   # VIF compounded by 3-way interaction structure 
Anova(m_glmm_dir_int)


## b. Diagnostics ------------------------------------------------------------------------

pdf("models/08_direction/diagnostics_m_glmm_dir.pdf", width = 10, height = 12)
check_model(m_glmm_dir)
dev.off()

pdf("models/08_direction/diagnostics_m_glmm_dir_int.pdf", width = 10, height = 12)
check_model(m_glmm_dir_int)
dev.off()


## c. Results tables -----------------------------------------------------------------

anova_glmm_dir <- as.data.frame(car::Anova(m_glmm_dir)) %>%
  rownames_to_column("Term") %>% rename(`F value` = Chisq, `Pr(>F)` = `Pr(>Chisq)`) %>%
  mutate(Model = "GLMM Gamma (+direction, additive)")
anova_glmm_dir_int <- as.data.frame(car::Anova(m_glmm_dir_int)) %>%
  rownames_to_column("Term") %>% rename(`F value` = Chisq, `Pr(>F)` = `Pr(>Chisq)`) %>%
  mutate(Model = "GLMM Gamma (+direction, full interaction)")

anova_table_s8 <- bind_rows(anova_glmm_dir, anova_glmm_dir_int) %>% select(Model, Term, everything())
write_csv(anova_table_s8, "models/08_direction/anova_results.csv")
anova_table_s8

# does direction improve on the Section 5 model at all?
anova(m_glmm_dir, m_glmm2)          # direction added vs Section 5 additive model
anova(m_glmm_dir_int, m_glmm_dir)   # does direction interact with Population/Tissue?

model_comparison_s8 <- tibble(
  Model = c("m_glmm2 (Section 5, no direction)", "m_glmm_dir (+direction, additive)",
            "m_glmm_dir_int (+direction, full interaction)"),
  AIC = c(AIC(m_glmm2), AIC(m_glmm_dir), AIC(m_glmm_dir_int)),
  BIC = c(BIC(m_glmm2), BIC(m_glmm_dir), BIC(m_glmm_dir_int))
)
write_csv(model_comparison_s8, "models/08_direction/AIC_BIC_comparison.csv")
model_comparison_s8

sjPlot::tab_model(
  m_glmm2, m_glmm, m_glmm_dir, m_glmm_dir_int,
  show.re.var = TRUE, show.icc = TRUE,
  dv.labels = c("Gamma (additive, no direction)", "Gamma (interaction, no direction)",
                "Gamma (additive, +direction)", "Gamma (interaction, +direction)"),
  file = "models/08_direction/model_summary_table.doc"
)

## d. emmeans - m_glmm_dir (additive) --------------------------

em_direction <- emmeans(m_glmm_dir, ~ direction, type = "response")
em_direction
pairs(em_direction)

em_population <- emmeans(m_glmm_dir, ~ Population, type = "response")
em_population
pairs(em_population, adjust = "tukey")

em_tissue <- emmeans(m_glmm_dir, ~ Tissue, type = "response")
em_tissue
pairs(em_tissue)

write_csv(as.data.frame(em_direction), "models/08_direction/emmeans_direction.csv")
write_csv(as.data.frame(pairs(em_direction)), "models/08_direction/contrasts_direction.csv")
write_csv(as.data.frame(em_population), "models/08_direction/emmeans_population.csv")
write_csv(as.data.frame(pairs(em_population, adjust = "tukey")), "models/08_direction/contrasts_population.csv")
write_csv(as.data.frame(em_tissue), "models/08_direction/emmeans_tissue.csv")
write_csv(as.data.frame(pairs(em_tissue)), "models/08_direction/contrasts_tissue.csv")


## d2. emmeans / pairwise comparisons -- m_glmm_dir_int (full interaction) -------------
# Tukey correction was applied within each of the groups (with *)

# direction | Population * Tissue
em_direction_int <- emmeans(m_glmm_dir_int, specs = pairwise ~ direction | Population * Tissue,
                            type = "response", infer = TRUE)
em_direction_int$contrasts

# Population | Tissue * direction (all pairwise, Tukey-adjusted)
em_pop_int <- emmeans(m_glmm_dir_int, specs = pairwise ~ Population | Tissue * direction,
                      type = "response", infer = TRUE)
em_pop_int$contrasts

# Tissue | Population * direction
em_tissue_int <- emmeans(m_glmm_dir_int, specs = pairwise ~ Tissue | Population * direction,
                         type = "response", infer = TRUE)
em_tissue_int$contrasts

# direction * Population | Tissue
em_popdir_by_tissue <- emmeans(m_glmm_dir_int, specs = pairwise ~ Population * direction | Tissue,
                               type = "response", infer = TRUE)
em_popdir_by_tissue$contrasts

# Population * Tissue | direction
em_poptissue_by_dir <- emmeans(m_glmm_dir_int, specs = pairwise ~ Population * Tissue | direction,
                               type = "response", infer = TRUE)
em_poptissue_by_dir$contrasts


write_csv(as.data.frame(em_popdir_by_tissue$contrasts), "models/08_direction/contrasts_popdir_by_tissue.csv")
write_csv(as.data.frame(em_direction_int$contrasts), "models/08_direction/contrasts_direction_by_pop_tissue_int.csv")
write_csv(as.data.frame(em_pop_int$contrasts), "models/08_direction/contrasts_pop_by_tissue_direction_int.csv")
write_csv(as.data.frame(em_tissue_int$contrasts), "models/08_direction/contrasts_tissue_by_pop_direction_int.csv")



## Params without interaction terms below
em_population_marginal <- emmeans(m_glmm_dir_int, ~ Population, type = "response")
em_population_marginal
pairs(em_population_marginal, adjust = "tukey")

em_tissue_marginal <- emmeans(m_glmm_dir_int, ~ Tissue, type = "response")
em_tissue_marginal
pairs(em_tissue_marginal)

em_direction_marginal <- emmeans(m_glmm_dir_int, ~ direction, type = "response")
em_direction_marginal
pairs(em_direction_marginal)

write_csv(as.data.frame(pairs(em_population_marginal, adjust = "tukey")), "models/08_direction/contrasts_population_marginal_int.csv")
write_csv(as.data.frame(pairs(em_tissue_marginal)), "models/08_direction/contrasts_tissue_marginal_int.csv")
write_csv(as.data.frame(pairs(em_direction_marginal)), "models/08_direction/contrasts_direction_marginal_int.csv")


## e. Plots - m_glmm_dir ---------------------------------------------------

fig_coef_s8 <- sjPlot::plot_model(m_glmm_dir, show.values = TRUE, value.offset = 0.3, title = "") +
  theme_bw(base_size = 12) + labs(y = "Estimate (log scale)")
fig_coef_s8
ggsave("models/08_direction/m_glmm_dir_coefficients.png", fig_coef_s8, width = 6, height = 4, dpi = 300)

em_pop_by_direction <- emmeans(m_glmm_dir_int, ~ Population * direction, type = "response")
em_df_s8 <- as.data.frame(em_pop_by_direction)

fig_means_s8 <- ggplot(heb, aes(x = Population, y = HEB_mag, colour = direction)) +
  geom_jitter(alpha = 0.15, position = position_jitterdodge(dodge.width = 0.6, jitter.width = 0.15), size = 0.8) +
  geom_pointrange(data = em_df_s8, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL, group = direction),
                  colour = "black",
                  position = position_dodge(width = 0.6), size = 0.6) +
  labs(x = NULL, y = "HEB magnitude (|log2FoldChange|)") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_means_s8
ggsave("models/08_direction/m_glmm_dir_estimated_means_by_direction.png", fig_means_s8, width = 7, height = 4, dpi = 300)

em_population <- emmeans(m_glmm_dir, ~ Population, type = "response")
em_pop_df_s8 <- as.data.frame(em_population)
fig_pop_s8 <- ggplot(heb, aes(x = Population, y = HEB_mag)) +
  geom_jitter(alpha = 0.15, width = 0.15, size = 0.8, colour = "grey50") +
  geom_pointrange(data = em_pop_df_s8, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL),
                  colour = "black", size = 0.6) +
  labs(x = NULL, y = "HEB magnitude (|log2FoldChange|)") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_pop_s8
ggsave("models/08_direction/m_glmm_dir_estimated_means_population.png", fig_pop_s8, width = 6, height = 4, dpi = 300)


## e2. Plots - m_glmm_dir_int -----------------------------------

fig_coef_s8_int <- sjPlot::plot_model(m_glmm_dir_int, show.values = TRUE, value.offset = 0.3, title = "") +
  theme_bw(base_size = 12) + labs(y = "Estimate (log scale)")
fig_coef_s8_int
ggsave("models/08_direction/m_glmm_dir_int_coefficients_int.png", fig_coef_s8_int, width = 10, height = 5, dpi = 300)


# Plot 1: direction | Population x Tissue 

em_df_direction <- as.data.frame(em_direction_int$emmeans)

fig_direction_int <- ggplot(heb, aes(x = Population, y = HEB_mag, colour = direction)) +
  geom_jitter(alpha = 0.15, position = position_jitterdodge(dodge.width = 0.6, jitter.width = 0.15), size = 0.8) +
  geom_pointrange(data = em_df_direction, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL, group = direction),
                  colour = "black", position = position_dodge(width = 0.6), size = 0.6) +
  facet_wrap(~ Tissue) +
  labs(x = NULL, y = "HEB magnitude (|log2FoldChange|)") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_direction_int
ggsave("models/08_direction/estimated_means_direction_by_pop_tissue_int.png", fig_direction_int, width = 8, height = 4, dpi = 300)


# Plot 2: Population | Tissue x direction 

em_df_pop <- as.data.frame(em_pop_int$emmeans)

fig_pop_int <- ggplot(heb, aes(x = Population, y = HEB_mag, colour = Tissue)) +
  geom_jitter(alpha = 0.15, position = position_jitterdodge(dodge.width = 0.6, jitter.width = 0.15), size = 0.8) +
  geom_pointrange(data = em_df_pop, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL, group = Tissue),
                  colour = "black", position = position_dodge(width = 0.6), size = 0.6) +
  facet_wrap(~ direction) +
  labs(x = NULL, y = "HEB magnitude (|log2FoldChange|)") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_pop_int
ggsave("models/08_direction/estimated_means_pop_by_tissue_direction_int.png", fig_pop_int, width = 8, height = 4, dpi = 300)


# Plot 3: Tissue | Population x direction 

em_df_tissue <- as.data.frame(em_tissue_int$emmeans)

fig_tissue_int <- ggplot(heb, aes(x = Tissue, y = HEB_mag, colour = Population)) +
  geom_jitter(alpha = 0.15, position = position_jitterdodge(dodge.width = 0.6, jitter.width = 0.15), size = 0.8) +
  geom_pointrange(data = em_df_tissue, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL, group = Population),
                  colour = "black", position = position_dodge(width = 0.6), size = 0.6) +
  facet_wrap(~ direction) +
  labs(x = NULL, y = "HEB magnitude (|log2FoldChange|)") +
  theme_bw(base_size = 12)
fig_tissue_int
ggsave("models/08_direction/estimated_means_tissue_by_pop_direction_int.png", fig_tissue_int, width = 8, height = 4, dpi = 300)


## e3. Interaction plot: Population x direction, faceted by Tissue -------------------------

em_int_plot <- emmeans(m_glmm_dir_int, ~ Population * direction * Tissue, type = "response")
em_int_df <- as.data.frame(em_int_plot)

fig_interaction <- ggplot(em_int_df, aes(x = Population, y = response, colour = direction, group = direction)) +
  geom_line(position = position_dodge(width = 0.2)) +
  geom_point(position = position_dodge(width = 0.2), size = 2) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.15,
                position = position_dodge(width = 0.2)) +
  facet_wrap(~ Tissue) +
  scale_colour_manual(values = c("A_biased" = "steelblue", "B_biased" = "firebrick")) +
  labs(x = NULL, y = "HEB magnitude (fold, back-transformed)", colour = "Direction") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_interaction
ggsave("models/08_direction/interaction_plot.png", fig_interaction, width = 8, height = 4, dpi = 300)


# 9. HEB_mag_A and HEB_mag_B as separate response variables ---------------------------

heb_A <- heb %>% filter(direction == "A_biased") %>% mutate(HEB_mag_A = HEB_mag)
heb_B <- heb %>% filter(direction == "B_biased") %>% mutate(HEB_mag_B = HEB_mag)

dim(heb_A) 
dim(heb_B)

# total genes (unique OGs) in each category
heb_A %>% dplyr::summarise(n_rows = n(), n_unique_OG = n_distinct(OG))
heb_B %>% dplyr::summarise(n_rows = n(), n_unique_OG = n_distinct(OG))

# breakdown by population/tissue too
heb_A %>% dplyr::count(Population, Tissue)
heb_B %>% dplyr::count(Population, Tissue)


## a. Models --------------------------------------------------------------------------

m_glmm_A9 <- glmmTMB(HEB_mag_A ~ Population * Tissue + log2(baseMean) + (1 | OG),
                     data = heb_A, family = Gamma(link = "log"))
summary(m_glmm_A9)

m_glmm_B9 <- glmmTMB(HEB_mag_B ~ Population * Tissue + log2(baseMean) + (1 | OG),
                     data = heb_B, family = Gamma(link = "log"))
summary(m_glmm_B9)


## b. Diagnostics ------------------------------------------------------------------------

pdf("models/09_split_response/diagnostics_m_glmm_A9.pdf", width = 10, height = 15)
check_model(m_glmm_A9)
dev.off()

pdf("models/09_split_response/diagnostics_m_glmm_B9.pdf", width = 10, height = 15)
check_model(m_glmm_B9)
dev.off()


## c. Results tables -----------------------------------------------------------------

anova_A9 <- as.data.frame(car::Anova(m_glmm_A9)) %>%
  rownames_to_column("Term") %>% rename(`F value` = Chisq, `Pr(>F)` = `Pr(>Chisq)`) %>%
  mutate(Model = "GLMM Gamma (A-biased, HEB_mag_A)")
anova_B9 <- as.data.frame(car::Anova(m_glmm_B9)) %>%
  rownames_to_column("Term") %>% rename(`F value` = Chisq, `Pr(>F)` = `Pr(>Chisq)`) %>%
  mutate(Model = "GLMM Gamma (B-biased, HEB_mag_B)")

anova_table_s9 <- bind_rows(anova_A9, anova_B9) %>% select(Model, Term, everything())
write_csv(anova_table_s9, "models/09_split_response/anova_results.csv")
anova_table_s9

# Is the Population:Tissue interaction needed in either?
m_glmm_A9_add <- glmmTMB(HEB_mag_A ~ Population + Tissue + log2(baseMean) + (1 | OG),
                         data = heb_A, family = Gamma(link = "log"))
m_glmm_B9_add <- glmmTMB(HEB_mag_B ~ Population + Tissue + log2(baseMean) + (1 | OG),
                         data = heb_B, family = Gamma(link = "log"))
anova(m_glmm_A9, m_glmm_A9_add)
anova(m_glmm_B9, m_glmm_B9_add)

model_comparison_s9 <- tibble(
  Model = c("m_glmm_A9 (interaction)", "m_glmm_A9_add (additive)",
            "m_glmm_B9 (interaction)", "m_glmm_B9_add (additive)"),
  AIC = c(AIC(m_glmm_A9), AIC(m_glmm_A9_add), AIC(m_glmm_B9), AIC(m_glmm_B9_add)),
  BIC = c(BIC(m_glmm_A9), BIC(m_glmm_A9_add), BIC(m_glmm_B9), BIC(m_glmm_B9_add))
)
write_csv(model_comparison_s9, "models/09_split_response/AIC_BIC_comparison.csv")
model_comparison_s9

sjPlot::tab_model(
  m_glmm_A9_add, m_glmm_B9_add,
  show.re.var = TRUE, show.icc = TRUE,
  dv.labels = c("HEB_mag_A (additive)", "HEB_mag_B (additive)"),
  file = "models/09_split_response/model_summary_table.html"
)

# side-by-side coefficient comparison
coef_compare_s9 <- bind_rows(
  as.data.frame(summary(m_glmm_A9_add)$coefficients$cond) %>% rownames_to_column("term") %>% mutate(response = "HEB_mag_A"),
  as.data.frame(summary(m_glmm_B9_add)$coefficients$cond) %>% rownames_to_column("term") %>% mutate(response = "HEB_mag_B")
) %>% select(response, term, Estimate, `Std. Error`)
coef_compare_s9


## d. emmeans  ------------

# --- Population (within each Tissue) ---

em_pop_A9 <- emmeans(m_glmm_A9, specs = pairwise ~ Population | Tissue, type = "response", infer = TRUE)
em_pop_A9$emmeans
em_pop_A9$contrasts

em_pop_B9 <- emmeans(m_glmm_B9, specs = pairwise ~ Population | Tissue, type = "response", infer = TRUE)
em_pop_B9$emmeans
em_pop_B9$contrasts

# --- Tissue (within each Population) ---

em_tissue_A9 <- emmeans(m_glmm_A9, specs = pairwise ~ Tissue | Population, type = "response", infer = TRUE)
em_tissue_A9$emmeans
em_tissue_A9$contrasts

em_tissue_B9 <- emmeans(m_glmm_B9, specs = pairwise ~ Tissue | Population, type = "response", infer = TRUE)
em_tissue_B9$emmeans
em_tissue_B9$contrasts

# --- Full Population x Tissue grid (all pairwise, unconditional) ---

em_poptissue_A9 <- emmeans(m_glmm_A9, specs = pairwise ~ Population * Tissue, type = "response", infer = TRUE)
em_poptissue_A9$emmeans
em_poptissue_A9$contrasts

em_poptissue_B9 <- emmeans(m_glmm_B9, specs = pairwise ~ Population * Tissue, type = "response", infer = TRUE)
em_poptissue_B9$emmeans
em_poptissue_B9$contrasts

# --- Save everything ---

write_csv(as.data.frame(em_pop_A9$contrasts), "models/09_split_response/contrasts_population_within_tissue_A.csv")
write_csv(as.data.frame(em_pop_B9$contrasts), "models/09_split_response/contrasts_population_within_tissue_B.csv")
write_csv(as.data.frame(em_tissue_A9$contrasts), "models/09_split_response/contrasts_tissue_within_population_A.csv")
write_csv(as.data.frame(em_tissue_B9$contrasts), "models/09_split_response/contrasts_tissue_within_population_B.csv")
write_csv(as.data.frame(em_poptissue_A9$contrasts), "models/09_split_response/contrasts_population_x_tissue_A.csv")
write_csv(as.data.frame(em_poptissue_B9$contrasts), "models/09_split_response/contrasts_population_x_tissue_B.csv")


## e. Plots -----------------------------------------------------------------------------

# --- Coefficient / forest plots ---

fig_coef_A9 <- sjPlot::plot_model(m_glmm_A9, show.values = TRUE, value.offset = 0.3, title = "") +
  theme_bw(base_size = 12) + labs(y = "Estimate (log scale)")
fig_coef_A9
ggsave("models/09_split_response/coefficients_A.png", fig_coef_A9, width = 6, height = 4, dpi = 300)

fig_coef_B9 <- sjPlot::plot_model(m_glmm_B9, show.values = TRUE, value.offset = 0.3, title = "") +
  theme_bw(base_size = 12) + labs(y = "Estimate (log scale)")
fig_coef_B9
ggsave("models/09_split_response/coefficients_B.png", fig_coef_B9, width = 6, height = 4, dpi = 300)

# --- Plot A: A-biased ---
em_df_A9 <- as.data.frame(em_poptissue_A9$emmeans) %>% mutate(gene_set = "A_biased")

fig_means_A9 <- heb_A %>%
  ggplot(aes(x = Population, y = HEB_mag_A)) +
  geom_jitter(alpha = 0.15, width = 0.15, size = 0.8, colour = "grey50") +
  geom_pointrange(data = em_df_A9, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL),
                  colour = "black", size = 0.6) +
  facet_wrap(~ Tissue) +
  labs(x = NULL, y = "HEB magnitude (A-biased)") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_means_A9
ggsave("models/09_split_response/estimated_means_population_x_tissue_A.png", fig_means_A9, width = 7, height = 4, dpi = 300)

# --- Plot B: B-biased ---
em_df_B9 <- as.data.frame(em_poptissue_B9$emmeans) %>% mutate(gene_set = "B_biased")

fig_means_B9 <- heb_B %>%
  ggplot(aes(x = Population, y = HEB_mag_B)) +
  geom_jitter(alpha = 0.15, width = 0.15, size = 0.8, colour = "grey50") +
  geom_pointrange(data = em_df_B9, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL),
                  colour = "black", size = 0.6) +
  facet_wrap(~ Tissue) +
  labs(x = NULL, y = "HEB magnitude (B-biased)") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_means_B9
ggsave("models/09_split_response/estimated_means_population_x_tissue_B.png", fig_means_B9, width = 7, height = 4, dpi = 300)


## Interaction plot -- A9 only (A-biased) -----------------------------------------------

fig_interaction_A9 <- as.data.frame(em_poptissue_A9$emmeans) %>%
  ggplot(aes(x = Population, y = response, colour = Tissue, group = Tissue)) +
  geom_line(position = position_dodge(width = 0.2)) +
  geom_point(position = position_dodge(width = 0.2), size = 2) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.15,
                position = position_dodge(width = 0.2)) +
  labs(x = NULL, y = "HEB magnitude (A-biased, fold)") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_interaction_A9
ggsave("models/09_split_response/interaction_plot_A9.png", fig_interaction_A9, width = 6, height = 4, dpi = 300)


## Interaction plot - B9 only (B-biased) -----------------------------------------------

fig_interaction_B9 <- as.data.frame(em_poptissue_B9$emmeans) %>%
  ggplot(aes(x = Population, y = response, colour = Tissue, group = Tissue)) +
  geom_line(position = position_dodge(width = 0.2)) +
  geom_point(position = position_dodge(width = 0.2), size = 2) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.15,
                position = position_dodge(width = 0.2)) +
  labs(x = NULL, y = "HEB magnitude (B-biased, fold)") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_interaction_B9
ggsave("models/09_split_response/interaction_plot_B9.png", fig_interaction_B9, width = 6, height = 4, dpi = 300)



# 25.8.2026 --------------------------------------------------------------------

m_glmm_dir_2 <- glmmTMB(HEB_mag ~ (Population + Tissue + direction)^2 + log2(baseMean) + (1 | OG),
                        data = heb, family = Gamma(link = "log"))

summary(m_glmm_dir_2)
Anova(m_glmm_dir_2)


m_glmm_dir_3 <- glmmTMB(HEB_mag ~ Population + Tissue + direction + Population:Tissue + Population:direction + log2(baseMean) + (1 | OG),
                        data = heb, family = Gamma(link = "log"))

Anova(m_glmm_dir_3)


m_glmm_dir_4 <- glmmTMB(HEB_mag ~ Population + Tissue + direction + Population:Tissue + log2(baseMean) + (1 | OG),
                        data = heb, family = Gamma(link = "log"))

Anova(m_glmm_dir_4)


m_glmm_dir_5 <- glmmTMB(HEB_mag ~ Population + Tissue + Population:Tissue + log2(baseMean) + (1 | OG),
                        data = heb, family = Gamma(link = "log"))
Anova(m_glmm_dir_5)
check_model(m_glmm_dir_5)
AIC(m_glmm_dir_5)
res <- simulateResiduals(fittedModel = m_glmm_dir_5)
plotResiduals(res, form = heb$Population)
plotResiduals(res, form = heb$Tissue)


# m_glmm_dir_6 ------------------------------------------------------------

m_glmm_dir_6 <- glmmTMB(HEB_mag ~ Population + Tissue + Population:Tissue + log2(baseMean) + (1 | OG),
                        data = heb, family = Gamma(link = "log"), dispformula = ~Population*Tissue)
summary(m_glmm_dir_6)
Anova(m_glmm_dir_6)
check_model(m_glmm_dir_6)
AIC(m_glmm_dir_6)
res <- simulateResiduals(fittedModel = m_glmm_dir_6)
#plot(res)
plotResiduals(res, form = heb$Population)
plotResiduals(res, form = heb$Tissue)

aic_table <- AIC(m_glmm_dir_2, m_glmm_dir_3, m_glmm_dir_4, m_glmm_dir_5, m_glmm_dir_6) %>%
  rownames_to_column("Model") %>%
  arrange(AIC) %>%
  mutate(delta_AIC = AIC - min(AIC))

aic_table


# emmeans / pairwise comparisons -- m_glmm_dir_6 (Population x Tissue, full data, dispformula) --

dir.create("models/09_m_glmm_dir_6", recursive = TRUE, showWarnings = FALSE)

## a. Marginal emmeans (no interaction) ---------------------------------------

em_population_6 <- emmeans(m_glmm_dir_6, ~ Population, type = "response")
em_population_6
pairs(em_population_6, adjust = "tukey")

em_tissue_6 <- emmeans(m_glmm_dir_6, ~ Tissue, type = "response")
em_tissue_6
pairs(em_tissue_6)

write_csv(as.data.frame(em_population_6), "models/09_m_glmm_dir_6/emmeans_population.csv")
write_csv(as.data.frame(pairs(em_population_6, adjust = "tukey")), "models/09_m_glmm_dir_6/contrasts_population.csv")
write_csv(as.data.frame(em_tissue_6), "models/09_m_glmm_dir_6/emmeans_tissue.csv")
write_csv(as.data.frame(pairs(em_tissue_6)), "models/09_m_glmm_dir_6/contrasts_tissue.csv")

## b. Interaction emmeans -------------------------------------------------

# Population | Tissue
em_pop_by_tissue_6 <- emmeans(m_glmm_dir_6, specs = pairwise ~ Population | Tissue,
                              type = "response", infer = TRUE)
em_pop_by_tissue_6$contrasts

# Tissue | Population
em_tissue_by_pop_6 <- emmeans(m_glmm_dir_6, specs = pairwise ~ Tissue | Population,
                              type = "response", infer = TRUE)
em_tissue_by_pop_6$contrasts

write_csv(as.data.frame(em_pop_by_tissue_6$contrasts), "models/09_m_glmm_dir_6/contrasts_pop_by_tissue.csv")
write_csv(as.data.frame(em_tissue_by_pop_6$contrasts), "models/09_m_glmm_dir_6/contrasts_tissue_by_pop.csv")

## c. Plots ----------------------------------------------------------------

# Coefficient plot
fig_coef_6 <- sjPlot::plot_model(m_glmm_dir_6, show.values = TRUE, value.offset = 0.3, title = "") +
  theme_bw(base_size = 12) + labs(y = "Estimate (log scale)")
fig_coef_6
ggsave("models/09_m_glmm_dir_6/m_glmm_dir_6_coefficients.png", fig_coef_6, width = 8, height = 4, dpi = 300)

# Estimated means: Population, marginal
em_pop_df_6 <- as.data.frame(em_population_6)

fig_pop_6 <- ggplot(heb, aes(x = Population, y = HEB_mag)) +
  geom_jitter(alpha = 0.15, width = 0.15, size = 0.8, colour = "grey50") +
  geom_pointrange(data = em_pop_df_6, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL),
                  colour = "black", size = 0.6) +
  labs(x = NULL, y = "HEB magnitude (|log2FoldChange|)") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_pop_6
ggsave("models/09_m_glmm_dir_6/estimated_means_population.png", fig_pop_6, width = 6, height = 4, dpi = 300)

# Estimated means: Population x Tissue interaction
em_int_plot_6 <- emmeans(m_glmm_dir_6, ~ Population * Tissue, type = "response")
em_int_df_6 <- as.data.frame(em_int_plot_6)

fig_poptissue_6 <- ggplot(heb, aes(x = Population, y = HEB_mag, colour = Tissue)) +
  geom_jitter(alpha = 0.15, position = position_jitterdodge(dodge.width = 0.6, jitter.width = 0.15), size = 0.8) +
  geom_pointrange(data = em_int_df_6, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL, group = Tissue),
                  colour = "black", position = position_dodge(width = 0.6), size = 0.6) +
  labs(x = NULL, y = "HEB magnitude (|log2FoldChange|)") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_poptissue_6
ggsave("models/09_m_glmm_dir_6/estimated_means_pop_by_tissue.png", fig_poptissue_6, width = 8, height = 4, dpi = 300)

# Interaction line plot: Population x Tissue

fig_interaction_6 <- ggplot(em_int_df_6, aes(x = Population, y = response, colour = Tissue, group = Tissue)) +
  geom_line(position = position_dodge(width = 0.2)) +
  geom_point(position = position_dodge(width = 0.2), size = 2) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.15,
                position = position_dodge(width = 0.2)) +
  labs(x = NULL, y = "HEB magnitude (fold, back-transformed)", colour = "Tissue") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_interaction_6
ggsave("models/09_m_glmm_dir_6/interaction_plot.png", fig_interaction_6, width = 7, height = 4, dpi = 300)


# Filter to strongly-biased genes, refit model -------------------------------

heb_hebmag_high <- heb %>% filter(HEB_mag > 1)
dim(heb_hebmag_high)
heb_hebmag_high %>% dplyr::count(Population, Tissue)

m_glmm_dir_7 <- glmmTMB(HEB_mag ~ Population + Tissue + Population:Tissue + log2(baseMean) + (1 | OG),
                        data = heb_hebmag_high, family = Gamma(link = "log"),
                        dispformula = ~Population*Tissue)

summary(m_glmm_dir_7)
Anova(m_glmm_dir_7)
check_model(m_glmm_dir_7)
AIC(m_glmm_dir_7)

res7 <- simulateResiduals(fittedModel = m_glmm_dir_7)
plotResiduals(res7, form = heb_hebmag_high$Population)
plotResiduals(res7, form = heb_hebmag_high$Tissue)

# emmeans / pairwise comparisons -- m_glmm_dir_7 (Population x Tissue, HEB_mag>1.5 subset)

dir.create("models/10_m_glmm_dir_7", recursive = TRUE, showWarnings = FALSE)

## a. Marginal emmeans (no interaction) ---------------------------------------

em_population_7 <- emmeans(m_glmm_dir_7, ~ Population, type = "response")
em_population_7
pairs(em_population_7, adjust = "tukey")

em_tissue_7 <- emmeans(m_glmm_dir_7, ~ Tissue, type = "response")
em_tissue_7
pairs(em_tissue_7)

write_csv(as.data.frame(em_population_7), "models/10_m_glmm_dir_7/emmeans_population.csv")
write_csv(as.data.frame(pairs(em_population_7, adjust = "tukey")), "models/10_m_glmm_dir_7/contrasts_population.csv")
write_csv(as.data.frame(em_tissue_7), "models/10_m_glmm_dir_7/emmeans_tissue.csv")
write_csv(as.data.frame(pairs(em_tissue_7)), "models/10_m_glmm_dir_7/contrasts_tissue.csv")

## b. Interaction emmeans -------------------------------------------------

# Population | Tissue
em_pop_by_tissue_7 <- emmeans(m_glmm_dir_7, specs = pairwise ~ Population | Tissue,
                              type = "response", infer = TRUE)
em_pop_by_tissue_7$contrasts

# Tissue | Population
em_tissue_by_pop_7 <- emmeans(m_glmm_dir_7, specs = pairwise ~ Tissue | Population,
                              type = "response", infer = TRUE)
em_tissue_by_pop_7$contrasts

write_csv(as.data.frame(em_pop_by_tissue_7$contrasts), "models/10_m_glmm_dir_7/contrasts_pop_by_tissue.csv")
write_csv(as.data.frame(em_tissue_by_pop_7$contrasts), "models/10_m_glmm_dir_7/contrasts_tissue_by_pop.csv")

## c. Plots ----------------------------------------------------------------

# Coefficient plot
fig_coef_7 <- sjPlot::plot_model(m_glmm_dir_7, show.values = TRUE, value.offset = 0.3, title = "") +
  theme_bw(base_size = 12) + labs(y = "Estimate (log scale)")
fig_coef_7
ggsave("models/10_m_glmm_dir_7/m_glmm_dir_7_coefficients.png", fig_coef_7, width = 8, height = 4, dpi = 300)

# Estimated means: Population, marginal
em_pop_df_7 <- as.data.frame(em_population_7)

fig_pop_7 <- ggplot(heb_hebmag_high, aes(x = Population, y = HEB_mag)) +
  geom_jitter(alpha = 0.15, width = 0.15, size = 0.8, colour = "grey50") +
  geom_pointrange(data = em_pop_df_7, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL),
                  colour = "black", size = 0.6) +
  labs(x = NULL, y = "HEB magnitude (|log2FoldChange|), HEB_mag > 1.5") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_pop_7
ggsave("models/10_m_glmm_dir_7/estimated_means_population.png", fig_pop_7, width = 6, height = 4, dpi = 300)

# Estimated means: Population x Tissue interaction
em_int_plot_7 <- emmeans(m_glmm_dir_7, ~ Population * Tissue, type = "response")
em_int_df_7 <- as.data.frame(em_int_plot_7)

fig_poptissue_7 <- ggplot(heb_hebmag_high, aes(x = Population, y = HEB_mag, colour = Tissue)) +
  geom_jitter(alpha = 0.15, position = position_jitterdodge(dodge.width = 0.6, jitter.width = 0.15), size = 0.8) +
  geom_pointrange(data = em_int_df_7, aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL, group = Tissue),
                  colour = "black", position = position_dodge(width = 0.6), size = 0.6) +
  labs(x = NULL, y = "HEB magnitude (|log2FoldChange|), HEB_mag > 1.5") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_poptissue_7
ggsave("models/10_m_glmm_dir_7/estimated_means_pop_by_tissue.png", fig_poptissue_7, width = 8, height = 4, dpi = 300)

# Interaction line plot: Population x Tissue
fig_interaction_7 <- ggplot(em_int_df_7, aes(x = Population, y = response, colour = Tissue, group = Tissue)) +
  geom_line(position = position_dodge(width = 0.2)) +
  geom_point(position = position_dodge(width = 0.2), size = 2) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.15,
                position = position_dodge(width = 0.2)) +
  labs(x = NULL, y = "HEB magnitude (fold, back-transformed)", colour = "Tissue") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_interaction_7
ggsave("models/10_m_glmm_dir_7/interaction_plot.png", fig_interaction_7, width = 7, height = 4, dpi = 300)











