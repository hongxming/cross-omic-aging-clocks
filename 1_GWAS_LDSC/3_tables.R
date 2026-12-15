# Supplementary Table 1
rm(list = ls())
library(dplyr)

rg_res <- read.csv(
  "./rg_clocks_all.csv",
  stringsAsFactors = FALSE
)

out_dir <- "./pre_table"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

clock_label <- c(
  "hannum" = "Hannum age acceleration",
  "grimage" = "GrimAge age acceleration",
  "phenoage" = "PhenoAge age acceleration",
  "proteome" = "Proteomic aging clock",
  "digestive" = "Digestive MetBAG",
  "endocrine" = "Endocrine MetBAG",
  "hepatic" = "Hepatic MetBAG",
  "immune" = "Immune MetBAG",
  "metabolic" = "Metabolic MetBAG"
)

format_num <- function(x, digits = 3) {
  ifelse(
    is.na(x),
    NA_character_,
    sprintf(paste0("%.", digits, "f"), x)
  )
}

format_p <- function(x) {
  ifelse(
    is.na(x),
    NA_character_,
    ifelse(
      x < 0.001,
      "<0.001",
      sprintf("%.3f", x)
    )
  )
}

stable1 <- rg_res %>%
  dplyr::mutate(
    trait1_label = dplyr::recode(trait1, !!!clock_label, .default = trait1),
    trait2_label = dplyr::recode(trait2, !!!clock_label, .default = trait2)
  ) %>%
  dplyr::transmute(
    `Clock 1` = trait1_label,
    `Clock 2` = trait2_label,
    `Heritability of clock 1` = format_num(h2_LDSC, 3),
    `Heritability of clock 2` = format_num(h2_out, 3),
    `Genetic correlation` = format_num(rg, 3),
    `Standard error of rg` = format_num(rg_se, 3),
    `P value` = format_p(rg_p)
  )

write.csv(
  stable1,
  file = file.path(out_dir, "stable1.csv"),
  row.names = FALSE,
  quote = TRUE
)
