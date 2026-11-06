# Is A-biased HEB more common than B-biased HEB? ------------------------------
# Binomial GLMM on significant HEB genes (padj < 0.05)


# 1. Load packages -------------------------------------------------------

setwd("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/2_commonOrtho_paj0.5_min10counts/models")

library(tidyverse)
library(glmmTMB)   # fits the model
library(emmeans)   # turns model estimates into proportions
library(DHARMa)    # checks the model fits well
library(car)       # Anova()
library(writexl)   # saves Excel files

dir.create("model_direction", showWarnings = FALSE)


# 2. Load DESeq2 results ------------------------------------------------------------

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

# Labels used in tables and plots
nice <- c(axi_PG = "AXI-PG", axg = "AXG", axp_WB = "AXP", axi_WB = "AXI-WB",
          legs = "Legs", ovary = "Ovary")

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

# keep only significant (padj<0.05) genes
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
  mutate(Population = factor(Population, levels = POP_ORDER),
         Tissue     = as.factor(Tissue))

dim(heb) # 4386 x 12
unique(heb$direction)

# ortholog coverage across the 8 groups
heb %>% dplyr::count(OG) %>% dplyr::count(n)   
# majority are unique to a population x tissue


# 4. Make a 0/1 column for direction -------------------------------------

# 1 = A-biased, 0 = B-biased
# the filter removes any Nondominant genes so they are not counted as B-biased
heb_dir <- heb %>%
  filter(direction %in% c("A_biased", "B_biased")) %>%
  mutate(dir_A = ifelse(direction == "A_biased", 1, 0),
         OG    = factor(OG))

dim(heb_dir) # should still be 4386
head(heb_dir)


# 5. Check the counts match your table -----------------------------------

## Counts per population and tissue
heb_dir %>% dplyr::count(Population, Tissue, direction)

## Overall counts
heb_dir %>% summarise(A_biased = sum(dir_A),
                      B_biased = sum(dir_A == 0),
                      proportion_A = mean(dir_A))


# m_overall ---------------------------------------------------------------
## one overall probability of A bias for all populations and tissues

m_overall <- glmmTMB(dir_A ~ 1 + (1 | OG),
                     family = binomial, data = heb_dir)

summary(m_overall)
#   Estimate > 0  means more A-biased than B-biased genes
#   Pr(>|z|) is the P value for "proportion = 50%" = 0.0868
#   OG variance = 16, so orthologs are usually biased the same way across groups

## Check model
res_overall <- simulateResiduals(m_overall)
plot(res_overall)
testOutliers(res_overall, type = "bootstrap")
# KS test sig only because of large sample size
# dispersion ns
# bootstrap found zero outliers (P = 1)

## emmeans
# prob = estimated proportion of HEB genes that are A-biased, with 95% CI
# z and P test whether the proportion differs from 0.5
em_overall <- emmeans(m_overall, ~ 1, type = "response")
overall <- as.data.frame(summary(em_overall, infer = TRUE))
overall
# prob = 0.55


# m_groups ----------------------------------------------------------------
## the proportion can differ between populations and tissues

m_groups <- glmmTMB(dir_A ~ Population + Tissue + (1 | OG),
                    family = binomial, data = heb_dir)

summary(m_groups)
car::Anova(m_groups)   # chi-square for Population and for Tissue

## LRT: does adding Population and Tissue improve the model?
lrt_groups <- anova(m_overall, m_groups)
lrt_groups # chi2(4) = 5.42, P = 0.25

## Check model
res_groups <- simulateResiduals(m_groups)
plot(res_groups)
testOutliers(res_groups, type = "bootstrap")
# KS test sig only because of large sample size
# dispersion ns
# box plots look ok
# bootstrap found zero outliers (P = 1)

## emmeans
em_groups <- emmeans(m_groups, ~ Population + Tissue, type = "response")
by_group <- as.data.frame(summary(em_groups, infer = TRUE, adjust = "BH"))
by_group


# m_interaction -----------------------------------------------------------
## the population difference can depend on tissue

m_interaction <- glmmTMB(dir_A ~ Population * Tissue + (1 | OG),
                         family = binomial, data = heb_dir)

summary(m_interaction)
car::Anova(m_interaction, type = 3)

## LRT: does the Population x Tissue interaction improve the model?
lrt_interaction <- anova(m_groups, m_interaction)
lrt_interaction # chi2(3) = 3.93, P = 0.27

## Check model
res_interaction <- simulateResiduals(m_interaction)
plot(res_interaction)
testOutliers(res_interaction, type = "bootstrap")

## emmeans
em_interaction <- emmeans(m_interaction, ~ Population * Tissue, type = "response")
summary(em_interaction, infer = TRUE, adjust = "BH")


# Model comparison --------------------------------------------------------
## interaction and main effects both ns, so m_overall is the final model

AIC(m_overall, m_groups, m_interaction)
# m_overall has the lowest AIC (4678.3)


# Plot --------------------------------------------------------------------
## proportion A-biased per population and tissue (m_groups), with overall estimate

fig_dir <- ggplot(by_group, aes(x = Population, y = prob, colour = Tissue)) +
  annotate("rect", xmin = -Inf, xmax = Inf,
           ymin = overall$asymp.LCL, ymax = overall$asymp.UCL,
           fill = "grey80", alpha = 0.5) +                      # overall 95% CI
  geom_hline(yintercept = overall$prob, colour = "grey30") +   # overall estimate
  geom_hline(yintercept = 0.5, linetype = "dashed") +          # 50% = no bias
  geom_pointrange(aes(ymin = asymp.LCL, ymax = asymp.UCL),
                  position = position_dodge(width = 0.4)) +
  scale_x_discrete(labels = nice) +
  scale_colour_discrete(labels = nice) +
  labs(x = NULL, y = "Proportion of HEB genes that are A-biased") +
  theme_bw(base_size = 12)
fig_dir
ggsave("model_direction/proportion_A_biased.pdf", fig_dir, width = 6, height = 4)


# Excel tables ------------------------------------------------------------
## formatted as in scientific publications

## Helper to format P values
fmt_p <- function(p) ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))

## Helper to format a 95% CI
fmt_ci <- function(lo, hi) paste0(sprintf("%.2f", lo), "–", sprintf("%.2f", hi))

## Table 1. Model selection
aic_vals <- AIC(m_overall, m_groups, m_interaction)

model_selection <- tibble(
  Model            = c("Intercept only", "Population + Tissue", "Population × Tissue"),
  `Fixed effects`  = c("None", "Population, Tissue", "Population, Tissue, Population × Tissue"),
  df               = aic_vals$df,
  AIC              = round(aic_vals$AIC, 1),
  `ΔAIC`           = round(aic_vals$AIC - min(aic_vals$AIC), 1),
  `Compared with`  = c("-", "Intercept only", "Population + Tissue"),
  `χ²`             = c("-", sprintf("%.2f", lrt_groups$Chisq[2]),
                       sprintf("%.2f", lrt_interaction$Chisq[2])),
  `LRT df`         = c("-", lrt_groups$`Chi Df`[2], lrt_interaction$`Chi Df`[2]),
  P                = c("-", fmt_p(lrt_groups$`Pr(>Chisq)`[2]),
                       fmt_p(lrt_interaction$`Pr(>Chisq)`[2]))
)
model_selection

## Table 2. Overall proportion of A-biased genes (final model)
n_A <- sum(heb_dir$dir_A)
n_B <- sum(heb_dir$dir_A == 0)
n_all <- nrow(heb_dir)

overall_table <- tibble(
  `HEB genes`                    = n_all,
  `Orthogroups`                  = n_distinct(heb_dir$OG),
  `A-biased, n (%)`              = sprintf("%d (%.1f)", n_A, 100 * n_A / n_all),
  `B-biased, n (%)`              = sprintf("%d (%.1f)", n_B, 100 * n_B / n_all),
  `Estimated proportion A-biased` = round(overall$prob, 2),
  `95% CI`                       = fmt_ci(overall$asymp.LCL, overall$asymp.UCL),
  z                              = round(overall$z.ratio, 2),
  P                              = fmt_p(overall$p.value),
  `Orthogroup variance`          = round(as.numeric(VarCorr(m_overall)$cond$OG), 2)
)
overall_table

## Table 3. Proportion of A-biased genes per population and tissue
group_counts <- heb_dir %>%
  dplyr::count(Population, Tissue, direction) %>%
  pivot_wider(names_from = direction, values_from = n)

group_table <- by_group %>%
  left_join(group_counts, by = c("Population", "Tissue")) %>%
  transmute(
    Population                    = recode(as.character(Population), !!!nice),
    Tissue                        = recode(as.character(Tissue), !!!nice),
    `A-biased, n`                 = A_biased,
    `B-biased, n`                 = B_biased,
    `Estimated proportion A-biased` = round(prob, 2),
    `95% CI`                      = fmt_ci(asymp.LCL, asymp.UCL),
    z                             = round(z.ratio, 2),
    `P (BH)`                      = fmt_p(p.value)
  )
group_table

## Save all tables
write_xlsx(list(
  `Model selection`      = model_selection,
  `Overall proportion`   = overall_table,
  `By population tissue` = group_table
), "model_direction/direction_glmm_results.xlsx")












