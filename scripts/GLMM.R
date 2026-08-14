# 1. Setup ----------------------------------------------------------------------

setwd("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG")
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

deseq2_dir <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/commonOrtho_paj0.5_min10counts"

populations <- tribble(
  ~Lineage, ~deseq2_prefix,
  "AXG",    "axg",
  "AXP",    "axp_WB",
  "AXI",    "axi_WB",
  "AXI",    "axi_PG"
)

tissues <- c("legs", "ovary")


# 2. Load DESeq2 results ----------------------------------------------------------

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
dim(heb_raw)
table(heb_raw$Population, heb_raw$Tissue)





# 3. Filter to HEB genes ----------------------------------------------------------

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

dim(heb) # 4303 x 12
head(heb)

heb %>% dplyr::count(Population, Tissue, dominance)
heb %>% dplyr::count(OG) %>% dplyr::count(n)   # ortholog coverage across the 8 groups


# 4. Explore data -------------------------------------------------------------------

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


# 5. Baseline linear model --------------------------------------------------------

# Ignores that genes are repeated-measures across Population x Tissue groups
# included only to show why the mixed-effects structure below is necessary
m_lm <- lm(HEB_mag ~ Population * Tissue + log2(baseMean), data = heb)
summary(m_lm)
check_model(m_lm, check = c("linearity", "homogeneity", "qq", "outliers"))


# 6. Linear mixed model (Gaussian) -------------------------------------------------

m_lmer <- lmer(HEB_mag ~ Population * Tissue + log2(baseMean) + (1 | OG), data = heb)
summary(m_lmer)
anova(m_lmer, type = 2)
check_model(m_lmer, check = c("linearity", "homogeneity", "qq", "outliers"))
icc(m_lmer) #50% variance accounted by OGs


# 7. GLMM with Gamma distribution --------------------------------------------------

m_glmm <- glmmTMB(HEB_mag ~ Population * Tissue + log2(baseMean) + (1 | OG),
                  data = heb, family = Gamma(link = "log"))
summary(m_glmm)

# Overall test for each predictor
car::Anova(m_glmm)
check_model(m_glmm, check = c("linearity", "homogeneity", "qq", "outliers"))

# DHARMa residual diagnostics which are more reliable than check_model() for GLMMs
# Generate simulates residuals from the fitted GLMM
res_glmm <- simulateResiduals(fittedModel = m_glmm)
# Residuals are approximately uniform and patternless
#plot(res_glmm)
#testOutliers(res_glmm, type = "bootstrap")
#plotResiduals(res_glmm, form = heb$Population)
#plotResiduals(res_glmm, form = heb$Tissue)


# 8. LMM & GLMM on baseMean-filtered subset -------------------------------------------

# axi_WB has fewer significant genes than the other populations (441 vs
# 957-1831) -- filtering to a higher baseMean floor checks whether population
# differences are robust once very-low-count genes are excluded from all
# groups equally, rather than relying on log10(baseMean) alone to adjust for it.
# Threshold below is a starting point -- adjust and re-run to check sensitivity.
baseMean_threshold <- 10

heb_filt <- heb %>% filter(baseMean >= baseMean_threshold)
dim(heb_filt)
heb_filt %>% dplyr::count(Population)   # confirmed this doesn't gut axi_WB's sample size

m_lmer_filt <- lmer(HEB_mag ~ Population * Tissue + log10(baseMean) + (1 | OG), data = heb_filt)
summary(m_lmer_filt)
anova(m_lmer_filt, type = 2)

m_glmm_filt <- glmmTMB(HEB_mag ~ Population * Tissue + log10(baseMean) + (1 | OG),
                       data = heb_filt, family = Gamma(link = "log"))
summary(m_glmm_filt)
car::Anova(m_glmm_filt)


# 9. Pairwise comparisons (emmeans) -----------------------------------------------

# emmeans for m_lmer 

em_tissue_within_pop_lmer <- emmeans(m_lmer, specs = pairwise ~ Tissue | Population, infer = TRUE)
em_tissue_within_pop_lmer$emmeans
em_tissue_within_pop_lmer$contrasts

em_pop_within_tissue_lmer <- emmeans(m_lmer, specs = pairwise ~ Population | Tissue, infer = TRUE)
em_pop_within_tissue_lmer$emmeans
em_pop_within_tissue_lmer$contrasts


# emmeans for m_glmm
# type = "response" back-transforms from the log link to the original HEB_mag
# scale (fold-differences)

em_tissue_within_pop_glmm <- emmeans(m_glmm, specs = pairwise ~ Tissue | Population,
                                     type = "response", infer = TRUE)
em_tissue_within_pop_glmm$emmeans
em_tissue_within_pop_glmm$contrasts

em_pop_within_tissue_glmm <- emmeans(m_glmm, specs = pairwise ~ Population | Tissue,
                                     type = "response", infer = TRUE)
em_pop_within_tissue_glmm$emmeans
em_pop_within_tissue_glmm$contrasts


# Save both sets 

write.csv(as.data.frame(em_tissue_within_pop_lmer$emmeans), "heb_emmeans_tissue_within_pop_lmer.csv", row.names = FALSE)
write.csv(as.data.frame(em_tissue_within_pop_lmer$contrasts), "heb_contrasts_tissue_within_pop_lmer.csv", row.names = FALSE)
write.csv(as.data.frame(em_pop_within_tissue_lmer$emmeans), "heb_emmeans_pop_within_tissue_lmer.csv", row.names = FALSE)
write.csv(as.data.frame(em_pop_within_tissue_lmer$contrasts), "heb_contrasts_pop_within_tissue_lmer.csv", row.names = FALSE)

write.csv(as.data.frame(em_tissue_within_pop_glmm$emmeans), "heb_emmeans_tissue_within_pop_glmm.csv", row.names = FALSE)
write.csv(as.data.frame(em_tissue_within_pop_glmm$contrasts), "heb_contrasts_tissue_within_pop_glmm.csv", row.names = FALSE)
write.csv(as.data.frame(em_pop_within_tissue_glmm$emmeans), "heb_emmeans_pop_within_tissue_glmm.csv", row.names = FALSE)
write.csv(as.data.frame(em_pop_within_tissue_glmm$contrasts), "heb_contrasts_pop_within_tissue_glmm.csv", row.names = FALSE)


# 10. Tables and figures for reporting -----------------------------------------

## a. Table 1: model summary (coefficients + variance components) --------------
sjPlot::tab_model(
  m_lmer, m_glmm,
  show.re.var = TRUE, show.icc = TRUE,
  dv.labels = c("HEB magnitude (Gaussian)", "HEB magnitude (Gamma)"),
  file = "HEB_magnitude_model_summary.doc"
)


## b. Table 2: ANOVA / test statistics table -------------------------------------

anova_lmer <- as.data.frame(anova(m_lmer, type = 2)) %>%
  rownames_to_column("Term") %>%
  mutate(Model = "Gaussian LMM")

anova_glmm <- as.data.frame(car::Anova(m_glmm)) %>%
  rownames_to_column("Term") %>%
  rename(`F value` = Chisq, `Pr(>F)` = `Pr(>Chisq)`) %>%
  mutate(Model = "Gamma GLMM")

anova_table <- bind_rows(anova_lmer, anova_glmm) %>%
  select(Model, Term, everything())

write_csv(anova_table, "HEB_magnitude_anova_results.csv")
anova_table


## c. Pairwise comparisons -------------------------------------------------------

  select(Tissue, contrast, ratio, SE, df, null, z.ratio, p.value)

write_csv(pairwise_table_glmm, "HEB_magnitude_glmm_pairwise_comparisons.csv")
pairwise_table_glmm

pairwise_table_glmm2 <- as.data.frame(em_tissue_within_pop_glmm$contrasts) %>%
  select(Population, contrast, ratio, SE, df, null, z.ratio, p.value)

write_csv(pairwise_table_glmm2, "HEB_magnitude_glmm_pairwise_comparisons2.csv")
pairwise_table_glmm2


## d. Coefficient / forest plot --------------------------------------------------

fig <- sjPlot::plot_model(m_glmm, show.values = TRUE, value.offset = 0.3,
                           title = "") +
  theme_bw(base_size = 12) +
  labs(y = "Estimate (log scale)")

ggsave("HEB_magnitude_coefficients.png", fig, width = 6, height = 4, dpi = 300)
fig


## e. Estimated marginal means with raw data -------------------------------------

em_df <- as.data.frame(em_pop_within_tissue_glmm$emmeans)

fig2 <- ggplot(heb, aes(x = Population, y = HEB_mag)) +
  geom_jitter(width = 0.15, alpha = 0.15, size = 0.8, colour = "grey50") +
  geom_pointrange(data = em_df,
                  aes(y = response, ymin = asymp.LCL, ymax = asymp.UCL),
                  colour = "firebrick", size = 0.6) +
  facet_wrap(~ Tissue) +
  labs(x = NULL, y = "HEB magnitude (|log2FoldChange|)") +
  theme_bw(base_size = 12) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

ggsave("HEB_magnitude_estimated_means.png", fig2, width = 7, height = 4, dpi = 300)
fig2


## f. Full diagnostic plot for GLMM ----------------------------------------------

pdf("HEB_magnitude_GLMM_diagnostics.pdf", width = 10, height = 15)
check_model(m_glmm)
dev.off()


# 11. Add direction as a fixed effect ------------------------------------------
# direction = A_biased / B_biased (which subgenome is more highly expressed)

# LM
m_lm_dir <- lm(HEB_mag ~ Population * Tissue + direction + log10(baseMean), data = heb)
summary(m_lm_dir)

# LMM
m_lmer_dir <- lmer(HEB_mag ~ Population * Tissue + direction + log10(baseMean) + (1 | OG), data = heb)
summary(m_lmer_dir)
anova(m_lmer_dir, type = 2)
check_model(m_lmer_dir, check = c("linearity", "homogeneity", "qq", "outliers"))

# GLMM gamma
m_glmm_dir <- glmmTMB(HEB_mag ~ Population * Tissue + direction + log10(baseMean) + (1 | OG),
                      data = heb, family = Gamma(link = "log"))
summary(m_glmm_dir)
car::Anova(m_glmm_dir)


## a. Does adding direction actually improve the model? -------------------------

# LRT: m_lmer vs m_lmer_dir (same data, same family -- valid comparison)
anova(m_lmer_dir, m_lmer)

# AIC/BIC side by side
tibble(
  Model = c("m_lmer (no direction)", "m_lmer_dir (+direction)"),
  AIC = c(AIC(m_lmer), AIC(m_lmer_dir)),
  BIC = c(BIC(m_lmer), BIC(m_lmer_dir))
)

# Gamma models aren't AIC-comparable to Gaussian ones -- compare m_glmm vs
# m_glmm_dir directly (same family, same data)
tibble(
  Model = c("m_glmm (no direction)", "m_glmm_dir (+direction)"),
  AIC = c(AIC(m_glmm), AIC(m_glmm_dir)),
  BIC = c(BIC(m_glmm), BIC(m_glmm_dir))
)


## b. Does direction interact with Population or Tissue? ------------------------

# Optional follow-up: does the direction effect itself vary by population/tissue?
# (e.g. is A-biased vs B-biased magnitude difference bigger in some populations)
m_glmm_dir_int <- glmmTMB(HEB_mag ~ Population * Tissue * direction + log10(baseMean) + (1 | OG),
                          data = heb, family = Gamma(link = "log"))
car::Anova(m_glmm_dir_int)

# compare to the additive-direction model
anova(m_glmm_dir_int, m_glmm_dir)


## c. Pairwise comparisons including direction -----------------------------------

em_direction <- emmeans(m_glmm_dir, ~ direction, type = "response")
em_direction
pairs(em_direction)

em_pop_by_direction <- emmeans(m_glmm_dir, specs = pairwise ~ Population | direction,
                               type = "response", infer = TRUE)
em_pop_by_direction$emmeans
em_pop_by_direction$contrasts

write.csv(as.data.frame(em_pop_by_direction$emmeans), "heb_emmeans_pop_by_direction.csv", row.names = FALSE)
write.csv(as.data.frame(em_pop_by_direction$contrasts), "heb_contrasts_pop_by_direction.csv", row.names = FALSE)

# Split by direction
heb_A <- heb %>% filter(direction == "A_biased")
heb_B <- heb %>% filter(direction == "B_biased")

dim(heb_A); dim(heb_B) 
heb_B %>% dplyr::count(Population, Tissue)
heb_A %>% dplyr::count(Population, Tissue)

m_glmm_A <- glmmTMB(HEB_mag ~ Population + Tissue + log10(baseMean) + (1 | OG),
                    data = heb_A, family = Gamma(link = "log"))
car::Anova(m_glmm_A)

m_glmm_B <- glmmTMB(HEB_mag ~ Population + Tissue + log10(baseMean) + (1 | OG),
                    data = heb_B, family = Gamma(link = "log"))
car::Anova(m_glmm_B)



# Is A-biased status enriched in ovary, and is that consistent across populations? ----

heb <- heb %>%
  mutate(A_biased = ifelse(direction == "A_biased", 1, 0))

# Main-effects model: overall tissue enrichment, net of population/baseMean
m_enrich <- glmmTMB(A_biased ~ Tissue + Population + log10(baseMean) + (1 | OG),
                    data = heb, family = binomial)
car::Anova(m_enrich)

# Interaction model: does the tissue enrichment DIFFER by population?
# (this is the "across all populations" part of your question)
m_enrich_int <- glmmTMB(A_biased ~ Tissue * Population + log10(baseMean) + (1 | OG),
                      data = heb, family = binomial)
car::Anova(m_enrich_int)

# Is the interaction actually needed?
anova(m_enrich_int, m_enrich)

# emmeans: predicted probability of A-biased, per Tissue within each Population --
em_enrich <- emmeans(m_enrich_int, ~ Tissue | Population, type = "response")
em_enrich

# pairwise legs vs ovary, tested separately within each population
pairs(em_enrich, adjust = "tukey")

# tidy table for reporting
tidy_em_enrich <- broom::tidy(em_enrich, conf.int = TRUE)
tidy_pairs_enrich <- broom::tidy(pairs(em_enrich, adjust = "tukey"), conf.int = TRUE)
tidy_em_enrich
tidy_pairs_enrich


# Plot: predicted probability of A-biased, per population, split by tissue ------

fig_enrich <- as.data.frame(em_enrich) %>%
  ggplot(aes(x = Population, y = prob, colour = Tissue)) +
  geom_pointrange(aes(ymin = asymp.LCL, ymax = asymp.UCL),
                  position = position_dodge(width = 0.4), size = 0.6) +
  geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey40") +
  labs(x = NULL, y = "Predicted probability of A-biased") +
  theme_bw(base_size = 12)

fig_enrich


# emmeans comparison-arrows plot, faceted by population -------------------------

plot(em_enrich, comparisons = TRUE) + theme_bw()



# Filter to strong-bias genes only (HEB_mag > 1.5) -------------------------------

heb_strong <- heb %>% filter(HEB_mag > 1.5)

dim(heb_strong)
heb_strong %>% dplyr::count(Population, Tissue, direction)   # check cell sizes before trusting this

# quick sanity check on the premise: does this actually equalize things,
# or does axi_WB still look different in composition?
heb %>%
  dplyr::mutate(strong = HEB_mag > 1.5) %>%
  dplyr::count(Population, strong) %>%
  dplyr::group_by(Population) %>%
  dplyr::mutate(prop_strong = n / sum(n))


# Re-fit the binomial enrichment models on the strong-bias subset ----------------

heb_strong <- heb_strong %>%
  mutate(A_biased = ifelse(direction == "A_biased", 1, 0))

m_enrich_strong <- glmmTMB(A_biased ~ Tissue + Population + log10(baseMean) + (1 | OG),
                           data = heb_strong, family = binomial)
car::Anova(m_enrich_strong)

m_enrich_int_strong <- glmmTMB(A_biased ~ Tissue * Population + log10(baseMean) + (1 | OG),
                               data = heb_strong, family = binomial)
car::Anova(m_enrich_int_strong)

anova(m_enrich_int_strong, m_enrich_strong)


# emmeans + plot, same as before but on the strong-bias subset -------------------

em_enrich_strong <- emmeans(m_enrich_int_strong, ~ Tissue | Population, type = "response")
em_enrich_strong
pairs(em_enrich_strong, adjust = "tukey")

fig_enrich_strong <- as.data.frame(em_enrich_strong) %>%
  ggplot(aes(x = Population, y = prob, colour = Tissue)) +
  geom_pointrange(aes(ymin = asymp.LCL, ymax = asymp.UCL),
                  position = position_dodge(width = 0.4), size = 0.6) +
  geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey40") +
  labs(x = NULL, y = "Predicted probability of A-biased (HEB_mag > 1.5 only)") +
  theme_bw(base_size = 12)

fig_enrich_strong













