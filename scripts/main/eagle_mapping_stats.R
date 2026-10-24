# EAGLE-RC VCF read classes ----

eagle_cls <- read_tsv("/nesi/nobackup/ga02470/rnaseq_map/eagle_vcf/eagle_vcf_read_classes.tsv",
                      show_col_types = FALSE) %>%
  filter(!str_detect(sample, "^AXP-MK")) %>%
  mutate(hap_group = if_else(str_detect(haplotype, "^A"), "A", "B")) %>%
  select(lineage, sample, input_pairs, hap_group, ref, unk) %>%
  pivot_wider(names_from = hap_group, values_from = c(ref, unk)) %>%
  mutate(
    tissue           = if_else(str_detect(sample, "-L-"), "Legs", "Ovary"),
    unclassified     = unk_A,                                 # A-side unk only
    classified_total = ref_A + ref_B + unclassified,          # reads EAGLE-RC evaluated
    pct_A            = 100 * ref_A        / input_pairs,      # % of input
    pct_B            = 100 * ref_B        / input_pairs,
    pct_unclassified = 100 * unclassified / input_pairs,
    pct_classified   = 100 * classified_total / input_pairs
  )

## Median (range) per lineage and tissue ----

med_range_M   <- function(x) sprintf("%.2f (%.2f–%.2f)", median(x) / 1e6, min(x) / 1e6, max(x) / 1e6)
med_range_pct <- function(x) sprintf("%.1f (%.1f–%.1f)", median(x), min(x), max(x))

eagle_cls_summary <- eagle_cls %>%
  group_by(lineage, tissue) %>%
  summarise(
    n_samples          = n(),
    input_M            = med_range_M(input_pairs),
    classified_M       = med_range_M(classified_total),
    assigned_A_M       = med_range_M(ref_A),
    assigned_B_M       = med_range_M(ref_B),
    unclassified_M     = med_range_M(unclassified),
    pct_classified     = med_range_pct(pct_classified),
    pct_A              = med_range_pct(pct_A),
    pct_B              = med_range_pct(pct_B),
    pct_unclassified   = med_range_pct(pct_unclassified),
    .groups = "drop"
  ) %>%
  rename(
    "Population"                   = lineage,
    "Tissue"                       = tissue,
    "Replicates (n)"               = n_samples,
    "Input read pairs (M)"         = input_M,
    "Classified read pairs (M)"    = classified_M,
    "Read pairs assigned to A (M)" = assigned_A_M,
    "Read pairs assigned to B (M)" = assigned_B_M,
    "Unclassified read pairs (M)"  = unclassified_M,
    "Classified (% of input)"      = pct_classified,
    "Assigned to A (% of input)"   = pct_A,
    "Assigned to B (% of input)"   = pct_B,
    "Unclassified (% of input)"    = pct_unclassified
  )

eagle_cls_summary

## Save ----
write_csv(eagle_cls,         "/nesi/nobackup/ga02470/rnaseq_map/eagle_vcf/eagle_vcf_read_classes_per_sample.csv")
write_csv(eagle_cls_summary, "/nesi/nobackup/ga02470/rnaseq_map/eagle_vcf/eagle_vcf_read_classes_summary.csv")
