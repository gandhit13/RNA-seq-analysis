library(readr)
library(dplyr)
library(stringr)
library(writexl)


# Eagle VCF ---------------------------------------------------------------


mapping_stats <- read_tsv("/nesi/nobackup/ga02470/rnaseq_map/eagle_vcf/mapping_stats_all.tsv")

mapping_stats <- read_tsv("/nesi/nobackup/ga02470/rnaseq_map/eagle_vcf/mapping_stats_all.tsv",
                          show_col_types = FALSE) %>%
  mutate(
    # extract haplotype
    haplotype  = str_extract(sample, "\\.(A1|A3|A|B1|B)\\.ref$") %>%
      str_remove("^\\.") %>%
      str_remove("\\.ref$"),
    # extract clean sample name e.g. AXG-AB-L-1
    sample     = str_extract(sample, "AX[A-Z]-[A-Z]+-[A-Z]-[0-9]+"),
    # extract population e.g. AB, MK, WB, PG, TA, BG
    population = str_extract(sample, "(?<=AX[A-Z]-)([A-Z]+)(?=-)"),
    # extract tissue
    tissue     = case_when(
      str_detect(sample, "-L-") ~ "Leg",
      str_detect(sample, "-O-") ~ "Ovary",
      TRUE ~ "unknown"
    ),
    # extract replicate number
    replicate  = str_extract(sample, "[0-9]+$")
  ) %>%
  select(lineage, sample, population, tissue, replicate,
         haplotype, total_mapped, primary_mapped, secondary)


print(mapping_stats)

write_xlsx(mapping_stats,
           "/nesi/nobackup/ga02470/rnaseq_map/eagle_vcf/mapping_stats_eagle_VCF.xlsx")

















