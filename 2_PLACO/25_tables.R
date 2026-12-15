# Supplementary Table 2
rm(list = ls())
library(dplyr)

placo_sum <- read.csv(
  "./placo/res/PLACO_pair_level_summary.csv",
  stringsAsFactors = FALSE
)

out_dir <- "./pre_table"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
clock_label <- c(
  "hannum" = "Hannum age acceleration",
  "grimage" = "GrimAge acceleration",
  "phenoage" = "PhenoAge acceleration",
  "proteome" = "Proteomic aging clock",
  "digestive" = "Digestive MetBAG",
  "endocrine" = "Endocrine MetBAG",
  "hepatic" = "Hepatic MetBAG",
  "immune" = "Immune MetBAG",
  "metabolic" = "Metabolic MetBAG"
)

pair_group_label <- c(
  "DNAm–Proteome" = "DNA methylation-proteomic clocks",
  "DNAm–Metabolome" = "DNA methylation-metabolomic clocks",
  "Metabolome–Proteome" = "Proteomic-metabolomic clocks"
)

format_p <- function(x) {
  ifelse(
    is.na(x),
    NA_character_,
    formatC(x, format = "e", digits = 2)
  )
}

stable2 <- placo_sum %>%
  dplyr::mutate(
    clock1_label = dplyr::recode(clock1, !!!clock_label, .default = clock1),
    clock2_label = dplyr::recode(clock2, !!!clock_label, .default = clock2),
    pair_group_label = dplyr::recode(pair_group, !!!pair_group_label, .default = pair_group)
  ) %>%
  dplyr::transmute(
    `Clock 1` = clock1_label,
    `Clock 2` = clock2_label,
    `Omics comparison` = pair_group_label,
    `Number of significant PLACO+ variants` = as.integer(n_sig_snps),
    `Number of PLACO+ loci after 500-kb merging` = as.integer(n_loci_500kb),
    `Minimum PLACO+ P value` = format_p(min_p_placo),
    `Lead SNP` = lead_snp
  ) %>%
  dplyr::mutate(
    comparison_order = dplyr::case_when(
      `Omics comparison` == "DNA methylation-proteomic clocks" ~ 1,
      `Omics comparison` == "DNA methylation-metabolomic clocks" ~ 2,
      `Omics comparison` == "Proteomic-metabolomic clocks" ~ 3,
      TRUE ~ 99
    )
  ) %>%
  dplyr::arrange(
    comparison_order,
    `Clock 1`,
    `Clock 2`
  ) %>%
  dplyr::select(-comparison_order)

write.csv(
  stable2,
  file = file.path(out_dir, "stable2.csv"),
  row.names = FALSE,
  quote = TRUE
)
