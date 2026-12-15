rm(list = ls())
# Supplementary Tables 13–16
library(dplyr)

in_dir <- "./twas/res_summary"
out_dir <- "./pre_table"

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

clock_label <- c(
  hannum = "Hannum age acceleration",
  grimage = "GrimAge acceleration",
  phenoage = "PhenoAge acceleration",
  proteome = "Proteomic aging clock",
  digestive = "Digestive MetBAG",
  endocrine = "Endocrine MetBAG",
  hepatic = "Hepatic MetBAG",
  immune = "Immune MetBAG",
  metabolic = "Metabolic MetBAG"
)

category_label <- c(
  epigenetic = "DNA methylation clock",
  proteomic = "Proteomic clock",
  metabolomic = "Metabolomic clock"
)

format_num <- function(x) {
  x <- as.numeric(x)
  ifelse(is.na(x), NA, sprintf("%.3f", x))
}

format_p <- function(x) {
  x <- as.numeric(x)
  ifelse(
    is.na(x), NA,
    ifelse(x < 0.001, formatC(x, format = "e", digits = 2), sprintf("%.3f", x))
  )
}

format_yesno <- function(x) {
  ifelse(x %in% c(1, TRUE, "1", "TRUE", "True", "yes", "Yes"), "Yes", "No")
}

format_tissue <- function(x) {
  gsub("_", " ", x)
}

format_detail <- function(x) {
  sapply(x, function(z) {
    if (is.na(z) || z == "") return(NA_character_)

    items <- unlist(strsplit(z, "\\s*;\\s*|\\s*,\\s*"))
    items <- items[items != ""]

    items_new <- sapply(items, function(item) {
      parts <- strsplit(item, "@", fixed = TRUE)[[1]]

      if (length(parts) == 2) {
        clock <- parts[1]
        tissue <- format_tissue(parts[2])

        clock_new <- clock_label[clock]
        if (is.na(clock_new)) clock_new <- clock

        paste0(clock_new, " (", tissue, ")")
      } else {
        clock_new <- clock_label[item]
        if (is.na(clock_new)) clock_new <- item
        clock_new
      }
    })

    paste(items_new, collapse = "; ")
  })
}

all_sig <- read.csv(
  file.path(in_dir, "overlap_all_sig_long.csv"),
  stringsAsFactors = FALSE
)

stable13 <- all_sig %>%
  dplyr::mutate(
    category = dplyr::recode(category, !!!category_label, .default = category),
    pheno = dplyr::recode(pheno, !!!clock_label, .default = pheno),
    tissue = format_tissue(tissue)
  ) %>%
  dplyr::arrange(category, pheno, gene, tissue) %>%
  dplyr::transmute(
    `Omics category` = category,
    Clock = pheno,
    Gene = gene,
    Chromosome = chr,
    Tissue = tissue,
    `TWAS Z score` = format_num(twas_z),
    `TWAS P value` = format_p(twas_p),
    `TWAS FDR` = format_p(twas_fdr)
  )

write.csv(
  stable13,
  file = file.path(out_dir, "stable13.csv"),
  row.names = FALSE,
  quote = TRUE
)

gene_level <- read.csv(
  file.path(in_dir, "overlap_gene_level.csv"),
  stringsAsFactors = FALSE
)

stable14 <- gene_level %>%
  dplyr::arrange(dplyr::desc(n_category), gene) %>%
  dplyr::transmute(
    Gene = gene,
    Chromosome = chr,
    `Associated with DNA methylation clocks` = format_yesno(epigenetic_any),
    `Associated with proteomic clock` = format_yesno(proteomic),
    `Associated with metabolomic clocks` = format_yesno(metabolomic_any),
    `Number of omics categories` = n_category,
    `DNA methylation clock-tissue signals` = format_detail(epi_detail),
    `Proteomic clock-tissue signals` = format_detail(prot_detail),
    `Metabolomic clock-tissue signals` = format_detail(metab_detail)
  )

write.csv(
  stable14,
  file = file.path(out_dir, "stable14.csv"),
  row.names = FALSE,
  quote = TRUE
)

gene_cross <- read.csv(
  file.path(in_dir, "overlap_gene_level_crossomics.csv"),
  stringsAsFactors = FALSE
)

stable15 <- gene_cross %>%
  dplyr::arrange(dplyr::desc(n_category), gene) %>%
  dplyr::transmute(
    Gene = gene,
    Chromosome = chr,
    `Associated with DNA methylation clocks` = format_yesno(epigenetic_any),
    `Associated with proteomic clock` = format_yesno(proteomic),
    `Associated with metabolomic clocks` = format_yesno(metabolomic_any),
    `Number of omics categories` = n_category,
    `DNA methylation clock-tissue signals` = format_detail(epi_detail),
    `Proteomic clock-tissue signals` = format_detail(prot_detail),
    `Metabolomic clock-tissue signals` = format_detail(metab_detail)
  )

write.csv(
  stable15,
  file = file.path(out_dir, "stable15.csv"),
  row.names = FALSE,
  quote = TRUE
)

gene_tissue_cross <- read.csv(
  file.path(in_dir, "overlap_gene_tissue_level_crossomics.csv"),
  stringsAsFactors = FALSE
)

stable16 <- gene_tissue_cross %>%
  dplyr::mutate(
    tissue = format_tissue(tissue)
  ) %>%
  dplyr::arrange(dplyr::desc(n_category), gene, tissue) %>%
  dplyr::transmute(
    Gene = gene,
    Chromosome = chr,
    Tissue = tissue,
    `Associated with DNA methylation clocks` = format_yesno(epigenetic_any),
    `Associated with proteomic clock` = format_yesno(proteomic),
    `Associated with metabolomic clocks` = format_yesno(metabolomic_any),
    `Number of omics categories` = n_category,
    `Associated clocks` = format_detail(clocks)
  )

write.csv(
  stable16,
  file = file.path(out_dir, "stable16.csv"),
  row.names = FALSE,
  quote = TRUE
)
