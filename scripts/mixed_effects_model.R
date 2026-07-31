# Setup ----------------------------------------------------------------------

library(tidyverse)
library(lme4)
library(lmerTest)
library(sjPlot)
library(emmeans)

deseq2_dir <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/commonOrtho_paj0.5_min10counts"

populations <- tribble(
  ~Lineage, ~deseq2_prefix,
  "AXG",    "axg",
  "AXP",    "axp_WB",
  "AXI",    "axi_WB",
  "AXI",    "axi_PG"
)

tissues <- c("legs", "ovary")

# Load DESeq2 results ----------------------------------------------------------

load_deseq2_results <- function(lineage, prefix, tissue) {
  path <- file.path(deseq2_dir, glue::glue("{prefix}_vcf_{tissue}_res_df.csv"))
  
  if (!file.exists(path)) {
    message(glue::glue("  WARNING: {path} not found, skipping"))
    return(NULL)
  }
  
  read_csv(path, show_col_types = FALSE) %>%
    rename(OG = 1) %>%
    select(OG, log2FoldChange, padj, dominance, baseMean) %>%
    mutate(Lineage = lineage, Population = prefix, Tissue = tissue)
}

heb_raw <- populations %>%
  expand_grid(tissue = tissues) %>%
  pmap_dfr(function(Lineage, deseq2_prefix, tissue)
    load_deseq2_results(Lineage, deseq2_prefix, tissue))

head(heb_raw)
dim(heb_raw)

# Derive HEB magnitude and dominance direction --------------------------------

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
  )

dim(heb)
head(heb)

heb %>% dplyr::count(Population, Tissue, dominance)

# ortholog coverage
heb %>% dplyr::count(OG) %>% dplyr::count(n)

# Exploratory plot: HEB magnitude distribution --------------------------------

ggplot(heb, aes(HEB_mag, fill = significant)) +
  geom_histogram(bins = 60, alpha = 0.6, position = "identity")

# Model 1: raw HEB_mag, all genes (exploratory / diagnostic) ------------------

m <- lmer(HEB_mag ~ Population * Tissue + (1 | OG), data = heb)

plot(m)                     # residuals vs fitted — check for fan/funnel shape
qqnorm(resid(m)); qqline(resid(m))
summary(m)

# Filter to significant (biased) genes only -----------------------------------

heb_biased <- heb %>% filter(significant == TRUE)

# Model 2: raw HEB_mag, significant genes only --------------------

m2 <- lmer(HEB_mag ~ Population * Tissue + (1 | OG), data = heb_biased)

summary(m2)
plot(m2)
qqnorm(resid(m2)); qqline(resid(m2))

# inspect worst-fit observations
heb_biased <- heb_biased %>%
  mutate(resid_m2 = resid(m2))

heb_biased %>%
  arrange(desc(abs(resid_m2))) %>%
  select(OG, Population, Tissue, HEB_mag, resid_m2) %>%
  head(15)

# Model 3: log2 version (matches log2FoldChange scale used elsewhere) --------

heb_biased <- heb_biased %>%
  mutate(log2_HEB_mag = log2(HEB_mag + 1))  

m3_log2 <- lmer(log2_HEB_mag ~ Population * Tissue + (1 | OG), data = heb_biased)

summary(m3_log2)
qqnorm(resid(m3_log2)); qqline(resid(m3_log2))

# Model 4: add dominance direction as a third factor --------------------------

m4 <- lmer(log2(HEB_mag + 1) ~ Population * Tissue * direction + (1 | OG),
           data = heb_biased)

summary(m4)
plot(m4)
qqnorm(resid(m4)); qqline(resid(m4))


# Marginal means via emmeans --------------------------------------------------

# estimated marginal means for every Population x Tissue cell (log2 scale)
emm_pt <- emmeans(m3_log2, ~ Population * Tissue)
emm_pt

# back-transform manually (type="response" won't handle the +1 offset correctly)
emm_pt_df <- as.data.frame(emm_pt) %>%
  mutate(
    HEB_mag_est   = 2^emmean - 1,
    HEB_mag_lower = 2^lower.CL - 1,
    HEB_mag_upper = 2^upper.CL - 1
  )
emm_pt_df

# pairwise comparisons
pairs(emmeans(m3_log2, ~ Population | Tissue))   # populations compared within each tissue
pairs(emmeans(m3_log2, ~ Tissue | Population))   # tissues compared within each population

# Marginal means for the direction model (m4) ---------------------------------

emm_m4 <- emmeans(m4, ~ direction | Population * Tissue)
emm_m4









