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

# DESeq2 results directory 
deseq2_dir <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/commonOrtho_paj0.5_min10counts"

# Populations for HEB analysis
populations <- tribble(
  ~Lineage, ~deseq2_prefix,
  "AXG",    "axg",
  "AXP",    "axp_WB",
  "AXI",    "axi_WB",
  "AXI",    "axi_PG"
)

# Tissues for HEB analysis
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
  ) %>% filter(significant == TRUE) %>% 
  # Population and tissue need to be factors for predictmeans
  mutate(
    Population = as.factor(Population),
    Tissue = as.factor(Tissue)
  )

dim(heb) #4303   11
head(heb)

heb %>% dplyr::count(Population, Tissue, dominance)

# ortholog coverage
heb %>% dplyr::count(OG) %>% dplyr::count(n)


# 4. Explore data ------------------------------------------------------------

# Distribution of HEB (response variable)
ggplot(heb, aes(x = HEB_mag)) + geom_histogram(bins = 100) + facet_wrap(~ direction)

ggplot(heb, aes(x = HEB_mag, fill = direction)) +
  geom_histogram(bins = 50, alpha = 0.7, position = "identity") +
  labs(x = "HEB magnitude (|log2(A/B|)", y = "Number of genes") +
  theme_bw(base_size = 14)


# Skew of HEB magnitude (right-skewed because few genes will be highly expressed)
heb %>%
  summarise(mean = mean(HEB_mag), median = median(HEB_mag), 
            sd = sd(HEB_mag), skew = e1071::skewness(HEB_mag))

# Group sizes
heb %>% dplyr::count(Population, Tissue, direction)
heb %>% dplyr::count(Lineage, Population)

# HEB variance between populations and tissues as box plot
ggplot(heb, aes(x = Population, y = HEB_mag, fill = direction)) +
  geom_boxplot() +
  facet_wrap(~ Tissue)

# HEB variance between populations and tissues as jitter points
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

# HEB_mag versus log10(baseMean) aka 


# 5. Modelling HEB magnitude without HEB direction ----------------------------------------------

# Fixed effects: Pop, tissue
# Random effects: OG (random intercept)
m0_lme4 <- lme4::lmer(HEB_mag ~ Population + Tissue + (1|OG), data = heb)
m0_lmerTest <- lmerTest::lmer(HEB_mag ~ Population + Tissue + (1|OG), data = heb) 

coefficients(m0_lme4) # shows different intercepts for each OG which is the predicted HEB_mag for reference group (axg leg)
## population and tissue coefficients are then added to this baseline

icc(m0_lme4) # proportion of between-group (aka between OG) variance = 62% ; residual variance (within OG) = 48%
summary(m0_lme4)
summary(m0_lmerTest) # same estimates, now with Satterthwaite df + p-values
check_model(m0_lmerTest, check = c("linearity", "homogeneity", "qq", "outliers"))


# Fixed effects: Pop, tissue, pop x tissue interactions
# Random effects: OG (random intercept)
m1_lme4 <- lme4::lmer(HEB_mag ~ Population * Tissue + (1|OG), data = heb)
m1_lmerTest <- lmerTest::lmer(HEB_mag ~ Population * Tissue + (1|OG), data = heb)

icc(m1_lme4)
summary(m1_lme4)
summary(m1_lmerTest)
check_model(m1_lmerTest, check = c("linearity", "homogeneity", "qq", "outliers"))

glm <- lme4::glmer(HEB_mag ~ Population * Tissue + (1|OG), data = heb, family = Gamma(link = "log"))

library(glmmTMB)
library(car)
library(DHARMa)

glm <- glmmTMB(HEB_mag ~ Population * Tissue + (1|OG), data = heb, family = Gamma(link = "log"))
summary(glm)
Anova(glm)
check_model(glm, check = c("linearity", "homogeneity", "qq", "outliers"))
res <- simulateResiduals(fittedModel = glm)
plot(res)
testOutliers(res, type = "bootstrap")
plotResiduals(res, form = heb$Population)
plotResiduals(res, form = heb$Tissue)

em_tissues.within.pop <- emmeans(glm, specs=pairwise~Tissue|Population, type="response", infer=T)
em_tissues.within.pop$emmeans
tissue_ratios <- em_tissues.within.pop$contrasts
write.csv(as.data.frame(em_tissues.within.pop$emmeans), "path/name.csv", )
write.csv(as.data.frame(em_tissues.within.pop$contrasts), "path/name.csv", )

em_pop.within.tissue <- emmeans(glm, specs=pairwise~Population|Tissue, type="response", infer=T)
em_pop.within.tissue$emmeans
em_pop.within.tissue$contrasts

tissue_ratios <- contrast(em_tissues.within.pop, method = "pairwise")
print(tissue_ratios)
ratio_comparisons <- contrast(tissue_ratios, method="pairwise", by="Population")
print(ratio_comparisons)

# Fixed effects: Pop, tissue
# Random effects: OG (random intercept)
# Confounder: log10(baseMean) which is the avg normalized read count for the gene
## used log10 scale because baseMean is right skewed and log10 makes it more gaussian-like
## low read counts will have noisier log2FC estimates, so including it models "some of the HEB_mag is noise/artefact from variation in counts, not biologically driven"
## we need this because axi_WB has fewer orthologs than the other populations
m0_bm_lme4 <- lme4::lmer(HEB_mag ~ Population + Tissue + log10(baseMean) + (1|OG), data = heb)
m0_bm_lmerTest <- lmerTest::lmer(HEB_mag ~ Population + Tissue + log10(baseMean) + (1|OG), data = heb)

icc(m0_bm_lme4)
summary(m0_bm_lme4)
summary(m0_bm_lmerTest)
check_model(m0_bm_lmerTest, check = c("linearity", "homogeneity", "qq", "outliers"))


# Fixed effects: Pop, tissue, pop x tissue interactions
# Random effects: OG (random intercept)
# Confounder: log10(baseMean) which is log transformation of the avg normalized read count for the gene
m1_bm_lme4 <- lme4::lmer(HEB_mag ~ Population * Tissue + log10(baseMean) + (1 | OG), data = heb)
m1_bm_lmerTest <- lmerTest::lmer(HEB_mag ~ Population * Tissue + log10(baseMean) + (1 | OG), data = heb)

icc(m1_bm_lme4) # proportion of variance between OG drops to 50% here
summary(m1_bm_lme4)
summary(m1_bm_lmerTest)
check_model(m1_bm_lmerTest, check = c("linearity", "homogeneity", "qq", "outliers"))


## a. Comparing models ----------------------------------------------------------

### With LRT (anova) ------------------------------------

# Adding Population*Tissue interactions as fixed effect
anova(m1_lme4, m0_lme4) 
## adding param doesn't improve model fit


# Adding log10(baseMean) confounder as fixed effect
anova(m0_bm_lme4, m0_lme4)
anova(m1_bm_lme4, m1_lme4) 
## adding pop x tissue interaction parameter does improve model fit


### With SS type (anova) -----------------------------------

# anova divides the variation among the fixed effects
## SS type 1: order in which SS for fixed effects does not matter for balanced model design
## SS type 2: order of fixed effects matters for unbalanced design (here, axi_WB has fewer OG so the design is unbalanced)

anova(m1_bm_lmerTest, type = 2)
anova(m0_bm_lmerTest, type = 2)


### With AIC/BIC -------------------------------------------

# AIC/BIC are only comparable between models on the same response scale (here, HEB_mag)
# Lower AIC/BIC = better trade-off of fit vs. complexity.
model_comparison <- tibble(
  Model = c("m0 (Pop+Tissue)", "m1 (Pop*Tissue)",
            "m0_bm (Pop+Tissue+baseMean)", "m1_bm (Pop*Tissue+baseMean)"),
  AIC   = c(AIC(m0_lme4), AIC(m1_lme4), AIC(m0_bm_lme4), AIC(m1_bm_lme4)),
  BIC   = c(BIC(m0_lme4), BIC(m1_lme4), BIC(m0_bm_lme4), BIC(m1_bm_lme4))
)

model_comparison
## lower AIC/BIC for the baseMean-adjusted models confirms the LRT result above
## Pop x tissue interation doesn't add much to variance


## b. Variance components ----------------------------------------------------------

# OG variance = between-gene variance 
# Residual variance = within-gene variance

VarCorr(m0_bm_lme4) ## 50% of variance leftover from Pop/Tissue/baseMean is due to between-OG variance
icc(m0_bm_lme4)


## c. ANOVA table ------------------------------------------------------------------
anova(m0_bm_lmerTest, type = 2)

### d. emmeans ---------------------------------------------------------------------
# computes each group's model-adjusted mean HEB_mag and runs pairwise contrasts between levels

# Population has 4 levels -> 6 pairwise comparisons -> Tukey adjustment controls family-wise error rate without Bonferroni's over-conservatism
em_pop <- emmeans(m0_bm_lme4, ~ Population)
em_pop                       # estimated marginal means + CIs, one per population
pairs(em_pop, adjust = "tukey")   # all pairwise comparisons, Tukey-adjusted p-values

# Tissue: 2 levels -> only 1 comparison -> no adjustment needed
em_tissue <- emmeans(m0_bm_lme4, ~ Tissue)
em_tissue
pairs(em_tissue)

# Tidy versions for reporting in text/tables (via broom)
tidy_em_pop    <- broom::tidy(em_pop, conf.int = TRUE)
tidy_pairs_pop <- broom::tidy(pairs(em_pop, adjust = "tukey"), conf.int = TRUE)
tidy_em_pop
tidy_pairs_pop

# Plot estimated marginal means with 95% CIs
plot(em_pop, comparisons = TRUE) + theme_bw()
plot(em_tissue, comparisons = TRUE) + theme_bw()


## e. Reporting plots and stats ------------------------------------------------

# --- Full diagnostic panel for the final model  ---
pdf("check_model_m0_bm.pdf", width = 10, height = 20)
print(check_model(m0_bm_lme4))
dev.off()

# --- Coefficient / forest plot (main text figure candidate) ---
sjPlot::plot_model(m0_bm_lmerTest, show.values = TRUE, value.offset = 0.3) +
  theme_bw()

levels(heb$Population)[1]
levels(heb$Tissue)[1]

# --- Model summary table (includes ICC) ---
sjPlot::tab_model(m0_bm_lmerTest,
                  show.re.var = TRUE,
                  show.icc = TRUE,
                  dv.labels = "HEB magnitude (|log2FoldChange|)")

# --- Observed vs fitted values, faceted by direction, coloured by Tissue ---
ggplot(augment(m0_bm_lme4), aes(x = Population, y = HEB_mag, colour = Tissue)) +
  #facet_wrap(~ direction) +
  geom_jitter(alpha = 0.15, position = position_jitterdodge(dodge.width = 0.6, jitter.width = 0.15)) +
  stat_summary(aes(y = .fitted), fun = mean, geom = "point", size = 3,
               position = position_dodge(width = 0.6)) +
  theme_bw()

# --- Random effect (OG) caterpillar plot -- supplementary figure showing
#     the spread of gene-specific intercepts underlying the ICC result ---
sjPlot::plot_model(m0_bm_lme4, type = "re", sort.est = "(Intercept)",
                   facet.grid = FALSE, show.values = FALSE) +
  theme_bw() +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())



### TO DO GLMM???? - ask Jessica @stats

# 6. Gamma GLMM (accounts for right-skew / mean-variance coupling in HEB_mag) ----

# Gaussian lmer models (Section 5) showed persistent linearity/homogeneity/QQ
# violations even after adding log10(baseMean) -- the issue is the response
# distribution shape itself (right-skewed, variance grows with the mean), not
# just the baseMean confound. A Gamma GLMM with a log link models that
# mean-variance relationship directly instead of assuming constant variance.

## a. Fit the model ---------------------------------------------------------------

# Assumes that the response follows a Gamma distribution, not Gaussian distribution
# link = "log" works on the log of the predicted mean internally
m0_bm_gamma <- glmer(HEB_mag ~ Population + Tissue + direction + log10(baseMean) + (1 | OG),
                     family = Gamma(link = "log"), data = heb,
                     control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))

summary(m0_bm_gamma)

# Check any convergence warning is a false alarm (relative gradient near zero)
relgrad <- with(m0_bm_gamma@optinfo$derivs, solve(Hessian, gradient))
max(abs(relgrad))   # << 0.001 confirms the fit is fine despite any warning


## b. Model diagnostics ------------------------------------------------------------

check_model(m0_bm_gamma, check = c("qq", "homogeneity", "pp_check"))
check_model(m0_bm_gamma)   # full panel for supplementary figure

# Recurring high-leverage genes -- worth inspecting individually
# (see earlier discussion: mix of one strong true-biology candidate and
# several low-baseMean/high-lfcSE genes consistent with expected noise)
heb %>% dplyr::slice(c(2739, 3593, 1951, 3592, 4062, 584, 3896)) %>%
  dplyr::select(OG, Population, Tissue, direction, HEB_mag, baseMean, lfcSE)


## c. Variance components ----------------------------------------------------------

VarCorr(m0_bm_gamma)
icc(m0_bm_gamma)   # OG's share of variance not explained by fixed effects


## d. ANOVA table -------------------------------------------------------------------

# lmerTest's Satterthwaite anova() doesn't apply to GLMMs. car::Anova(type=2)
# gives Wald chi-square tests, still Type II (order-independent) for the
# unbalanced design.
library(car)
Anova(m0_bm_gamma, type = 2)


## e. Estimated marginal means + pairwise comparisons (emmeans) --------------------

# type = "response" back-transforms from the log link to the original HEB_mag
# scale (fold-differences) -- contrasts are still computed correctly on the
# log scale internally, just displayed back-transformed.

em_pop <- emmeans(m0_bm_gamma, ~ Population, type = "response")
em_pop
pairs(em_pop, adjust = "tukey")

em_tissue <- emmeans(m0_bm_gamma, ~ Tissue, type = "response")
em_tissue
pairs(em_tissue)

em_direction <- emmeans(m0_bm_gamma, ~ direction, type = "response")
em_direction
pairs(em_direction)

tidy_em_pop    <- broom::tidy(em_pop, conf.int = TRUE)
tidy_pairs_pop <- broom::tidy(pairs(em_pop, adjust = "tukey"), conf.int = TRUE)
tidy_em_pop
tidy_pairs_pop


## f. Reporting plots ----------------------------------------------------------------

# Estimated marginal means with comparison arrows (main text figure candidate)
plot(em_pop, comparisons = TRUE) + theme_bw()
plot(em_tissue, comparisons = TRUE) + theme_bw()
plot(em_direction, comparisons = TRUE) + theme_bw()

# Coefficient / forest plot -- exponentiated by default for a log-link glmer,
# giving multiplicative effects directly
sjPlot::plot_model(m0_bm_gamma, show.values = TRUE, value.offset = 0.3) +
  theme_bw()

# Manuscript-ready model summary table (includes ICC, exponentiated estimates)
sjPlot::tab_model(m0_bm_gamma,
                  show.re.var = TRUE,
                  show.icc = TRUE,
                  dv.labels = "HEB magnitude (|log2FoldChange|)")

# Observed vs fitted, faceted by direction, coloured by Tissue
ggplot(broom.mixed::augment(m0_bm_gamma), aes(x = Population, y = HEB_mag, colour = Tissue)) +
  facet_wrap(~ direction) +
  geom_jitter(alpha = 0.15, position = position_jitterdodge(dodge.width = 0.6, jitter.width = 0.15)) +
  stat_summary(aes(y = .fitted), fun = mean, geom = "point", size = 3,
               position = position_dodge(width = 0.6)) +
  theme_bw()

# Random effect (OG) caterpillar plot -- spread of gene-specific baselines
sjPlot::plot_model(m0_bm_gamma, type = "re", sort.est = "(Intercept)",
                   facet.grid = FALSE, show.values = FALSE) +
  theme_bw() +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())


# Alternative models discussed --------------------------------------------------------------

# Baseline: current model
m0_bm <- lmer(HEB_mag ~ Population + Tissue + log10(baseMean) + (1 | OG), data = heb)


# 1. Gamma GLMM -- matches HEB_mag's right-skewed, positive-only shape
m0_bm_gamma <- glmer(HEB_mag ~ Population + Tissue + log10(baseMean) + (1 | OG),
                     family = Gamma(link = "log"), data = heb,
                     control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))
check_model(m0_bm_gamma, check = c("linearity", "homogeneity", "qq", "pp_check"))


# 2. Add direction as a fixed effect
m0_bm_dir <- lmer(HEB_mag ~ Population + Tissue + direction + log10(baseMean) + (1 | OG), data = heb)
anova(m0_bm_dir, m0_bm)   # does direction improve fit?


# 3. sqrt(HEB_mag) transform -- milder alternative to Gamma, try before landing on Gamma
m0_bm_sqrt <- lmer(sqrt(HEB_mag) ~ Population + Tissue + log10(baseMean) + (1 | OG), data = heb)
check_model(m0_bm_sqrt, check = c("linearity", "homogeneity", "qq", "pp_check"))


# 4. Random slope for direction by OG -- lets each gene's direction effect vary
# (likely underpowered: most OGs appear in only 1-4 of 8 groups)
m0_bm_slope <- lmer(HEB_mag ~ Population + Tissue + direction + log10(baseMean) + (1 + direction | OG),
                    data = heb)
summary(m0_bm_slope)   # check for singular/boundary fit
check_model(m0_bm_slope, check = c("linearity", "homogeneity", "qq", "pp_check"))


# 5. Precision-weighted model on UNFILTERED, SIGNED log2FoldChange
# Different question: net direction + strength, not magnitude.
# Avoids winner's-curse selection bias at the source (no padj filter).
dat <- heb_raw %>%
  filter(is.finite(log2FoldChange), is.finite(lfcSE), lfcSE > 0) %>%
  mutate(OG = factor(OG), Population = factor(Population), Tissue = factor(Tissue),
         weight = 1 / lfcSE^2)
dat$OG_population <- interaction(dat$OG, dat$Population, drop = TRUE)
dat$OG_tissue <- interaction(dat$OG, dat$Tissue, drop = TRUE)

m_signed_weighted <- lmer(log2FoldChange ~ Population * Tissue +
                            (1 | OG) + (1 | OG_population) + (1 | OG_tissue),
                          data = dat, weights = weight)
summary(m_signed_weighted)
check_model(m_signed_weighted, check = c("linearity", "homogeneity", "qq", "pp_check"))


# 6. metafor::rma.mv version of #6 -- most statistically rigorous (lfcSE^2 as
# KNOWN variance, not relative weights) but ran out of memory on this dataset;
# kept here for reference / smaller subsets only.
# library(metafor)
# fit <- rma.mv(yi = log2FoldChange, V = lfcSE^2, mods = ~ Population * Tissue,
#               random = list(~1|OG, ~1|OG_population, ~1|OG_tissue),
#               data = dat, method = "REML", sparse = TRUE)


# Compare AIC across the directly comparable models (same response, same data)
tibble(
  Model = c("m0_bm (baseline)", "m1_bm (+interaction)", "m0_bm_dir (+direction)"),
  AIC = c(AIC(m0_bm), AIC(m1_bm), AIC(m0_bm_dir)),
  BIC = c(BIC(m0_bm), BIC(m1_bm), BIC(m0_bm_dir))
)








