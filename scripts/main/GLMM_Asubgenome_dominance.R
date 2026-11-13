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

head(heb)
colnames(heb)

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

# m_interaction -----------------------------------------------------------
## the population difference can depend on tissue
## this is the final model (Population and Tissue are the effects of interest)

m_interaction <- glmmTMB(dir_A ~ Population * Tissue + (1 | OG),
                         family = binomial, data = heb_dir)

summary(m_interaction)
anova_interaction <- car::Anova(m_interaction, type = 2)
anova_interaction

## Check model
res_interaction <- simulateResiduals(m_interaction)
plot(res_interaction)
testOutliers(res_interaction, type = "bootstrap")


## emmeans
# prob = estimated proportion of HEB genes that are A-biased, with 95% CI
# z and P test whether the proportion differs from 0.5
# per population and tissue: P values corrected with BH
em_interaction <- emmeans(m_interaction, ~ Population * Tissue, type = "response")
by_group <- as.data.frame(summary(em_interaction, infer = TRUE)) %>%
  mutate(p.BH = p.adjust(p.value, method = "BH"))
by_group


#
em_compare_Pops <- emmeans(m_interaction, specs=pairwise~Population|Tissue, type="response") 
em_pop.df <- as.data.frame(summary(em_compare_Pops$contrasts))
em_pop.df

em_compare_Tissue <- emmeans(m_interaction, specs=pairwise~Tissue|Population, type="response") 
em_tissue.df <- as.data.frame(summary(em_compare_Pops$contrasts))
em_tissue.df


# Plot --------------------------------------------------------------------
## proportion A-biased per population and tissue (m_interaction), with overall estimate

fig_dir <- ggplot(by_group, aes(x = Population, y = prob, colour = Tissue)) +
  annotate("rect", xmin = -Inf, xmax = Inf,
           ymin = overall$asymp.LCL, ymax = overall$asymp.UCL,
           fill = "grey90", alpha = 0.5) +                      # overall 95% CI
  geom_hline(yintercept = overall$prob, colour = "grey40") +   # overall estimate
  geom_hline(yintercept = 0.5, linetype = "dashed") +          # 50% = no bias
  geom_pointrange(aes(ymin = asymp.LCL, ymax = asymp.UCL),
                  position = position_dodge(width = 0.4)) +
  scale_x_discrete(labels = nice) +
  scale_colour_discrete(labels = nice) +
  labs(x = NULL, y = "Proportion A-biased") +
  theme_bw(base_size = 12)
fig_dir
ggsave("model_direction/proportion_A_biased.pdf", fig_dir, width = 6, height = 4)


# Excel tables ------------------------------------------------------------

## Helper to format P values (exact; scientific notation if P < 0.001)
fmt_p <- function(p) ifelse(p < 0.001, formatC(p, format = "e", digits = 2), sprintf("%.3f", p))

## Helper to format a 95% CI
fmt_ci <- function(lo, hi) paste0(sprintf("%.2f", lo), "–", sprintf("%.2f", hi))

## Table 1. Fixed effects (type III Wald chi-square tests, m_interaction)
fixed_table <- anova_interaction %>%
  as.data.frame() %>%
  rownames_to_column("Term") %>%
  filter(Term != "(Intercept)") %>%
  transmute(
    Term = dplyr::recode(Term, "Population:Tissue" = "Population × Tissue"),
    `χ²` = sprintf("%.2f", Chisq),
    df   = Df,
    P    = fmt_p(`Pr(>Chisq)`)
  )
fixed_table

## Table 2. Overall proportion of A-biased genes (m_interaction)
n_A   <- sum(heb_dir$dir_A)
n_B   <- sum(heb_dir$dir_A == 0)
n_all <- nrow(heb_dir)
og_var <- as.numeric(VarCorr(m_interaction)$cond$OG)

overall_table <- tibble(
  `HEB genes`                     = n_all,
  `Orthogroups`                   = n_distinct(heb_dir$OG),
  `A-biased, n (%)`               = sprintf("%d (%.1f)", n_A, 100 * n_A / n_all),
  `B-biased, n (%)`               = sprintf("%d (%.1f)", n_B, 100 * n_B / n_all),
  `Estimated proportion A-biased` = round(overall$prob, 2),
  `95% CI`                        = fmt_ci(overall$asymp.LCL, overall$asymp.UCL),
  z                               = round(overall$z.ratio, 2),
  P                               = fmt_p(overall$p.value),
  `Orthogroup variance (SD)`      = sprintf("%.2f (%.2f)", og_var, sqrt(og_var))
)
overall_table

## Table 3. Proportion of A-biased genes per population and tissue (m_interaction)
group_counts <- heb_dir %>%
  dplyr::count(Population, Tissue, direction) %>%
  pivot_wider(names_from = direction, values_from = n)

group_table <- by_group %>%
  left_join(group_counts, by = c("Population", "Tissue")) %>%
  arrange(Population, Tissue) %>%
  transmute(
    Population                      = dplyr::recode(as.character(Population), !!!nice),
    Tissue                          = dplyr::recode(as.character(Tissue), !!!nice),
    `A-biased, n`                   = A_biased,
    `B-biased, n`                   = B_biased,
    `Estimated proportion A-biased` = round(prob, 2),
    `95% CI`                        = fmt_ci(asymp.LCL, asymp.UCL),
    z                               = round(z.ratio, 2),
    `P (BH)`                        = fmt_p(p.BH)
  )
group_table

## Save all tables
write_xlsx(list(
  `Fixed effects`        = fixed_table,
  `Overall proportion`   = overall_table,
  `By population tissue` = group_table
), "model_direction/direction_glmm_results.xlsx")


# Numbers for the results text --------------------------------------------
## copy these into the results paragraph

## Overall proportion
cat(sprintf("Overall: proportion = %.2f, 95%% CI %s, z = %.2f, P = %s\n",
            overall$prob, fmt_ci(overall$asymp.LCL, overall$asymp.UCL),
            overall$z.ratio, fmt_p(overall$p.value)))

## Fixed effects
fixed_table %>%
  mutate(text = sprintf("%s: χ²(%d) = %s, P = %s", Term, df, `χ²`, P)) %>%
  pull(text) %>%
  cat(sep = "\n")

## Orthogroup variance
cat(sprintf("Orthogroup variance = %.1f (SD = %.1f)\n", og_var, sqrt(og_var)))

## Groups that differ from 0.5 after BH correction
group_table[by_group %>% arrange(Population, Tissue) %>% pull(p.BH) < 0.05, ]








