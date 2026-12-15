rm(list = ls())
suppressPackageStartupMessages(library(data.table))

RESULT_DIR <- "./eqtl/res/susie"
OUT_DIR <- "pre_table"
PP4_CUTOFF <- 0.8

clock_info <- data.frame(
  trait = c("hannum", "grimage", "phenoage", "proteome", "digestive",
            "endocrine", "hepatic", "immune", "metabolic"),
  category = c(rep("DNA methylation clock", 3), "Proteomic clock", rep("Metabolomic clock", 5)),
  clock = c("Hannum age acceleration", "GrimAge acceleration", "PhenoAge acceleration",
            "Proteomic aging clock", "Digestive MetBAG", "Endocrine MetBAG",
            "Hepatic MetBAG", "Immune MetBAG", "Metabolic MetBAG"),
  stringsAsFactors = FALSE
)

read_selected_coloc <- function(result_dir = RESULT_DIR, cutoff = PP4_CUTOFF) {
  files <- file.path(result_dir, paste0("coloc_eqtl_", clock_info$trait, "_susie.csv"))
  need <- c("gene", "nsnps", paste0("PP.H", 0:4), paste0("ABF.PP.H", 0:4),
            "top_snp", "top_snp_pph4", "method", "status", "n_cs_eqtl", "n_cs_gwas")
  d <- rbindlist(lapply(seq_along(files), function(i) {
    x <- fread(files[i], showProgress = FALSE)
    x <- x[, ..need]
    x[, `:=`(trait = clock_info$trait[i], Category = clock_info$category[i], Clock = clock_info$clock[i])]
    x
  }), use.names = TRUE)

  # Use ABF when SuSiE fails or returns no credible set.
  fallback_rows <- which(d$status %in% c("no_credible_set", "susie_failed"))
  if (length(fallback_rows)) {
    for (k in 0:4) set(d, i = fallback_rows, j = paste0("PP.H", k),
                       value = d[[paste0("ABF.PP.H", k)]][fallback_rows])
    d[fallback_rows, `:=`(method = paste0("coloc.abf_fallback_", status),
                         top_snp = NA_character_, top_snp_pph4 = NA_real_)]
  }

  d <- d[status %in% c("ok", "no_credible_set", "susie_failed") &
           is.finite(PP.H4) & PP.H4 > cutoff]
  d[, top_snp := trimws(as.character(top_snp))]
  d[is.na(top_snp) | top_snp %in% c("", "NA"), top_snp := NA_character_]
  d[!is.finite(top_snp_pph4), top_snp_pph4 := NA_real_]
  d
}

build_eqtl_coloc_tables <- function(result_dir = RESULT_DIR, cutoff = PP4_CUTOFF) {
  d <- read_selected_coloc(result_dir, cutoff)
  setorderv(d, c("Category", "Clock", "PP.H4", "gene"), c(1L, 1L, -1L, 1L))

  table_all <- data.frame(
    Category = d$Category,
    Clock = d$Clock,
    Gene = d$gene,
    "Number of SNPs in colocalization region" = as.integer(d$nsnps),
    "Posterior probability for H0" = d$PP.H0,
    "Posterior probability for H1" = d$PP.H1,
    "Posterior probability for H2" = d$PP.H2,
    "Posterior probability for H3" = d$PP.H3,
    "Posterior probability for H4" = d$PP.H4,
    "Top SNP" = d$top_snp,
    "Posterior probability for top SNP" = d$top_snp_pph4,

    "Colocalization method" = sub("_.*$", "", d$method),
    check.names = FALSE, stringsAsFactors = FALSE
  )
  list(
    Table10 = table_all[table_all$Category == "DNA methylation clock", , drop = FALSE],
    Table11 = table_all[table_all$Category == "Proteomic clock", , drop = FALSE],
    Table12 = table_all[table_all$Category == "Metabolomic clock", , drop = FALSE]
  )
}

write_eqtl_coloc_table <- function(table, table_number, out_dir = OUT_DIR) {
  titles <- c(
    `10` = "Supplementary Table 10. Colocalization-supported cis-eQTL Mendelian randomization signals for DNA methylation clocks",
    `11` = "Supplementary Table 11. Colocalization-supported cis-eQTL Mendelian randomization signals for the proteomic aging clock",
    `12` = "Supplementary Table 12. Colocalization-supported cis-eQTL Mendelian randomization signals for metabolomic clocks"
  )
  title <- titles[as.character(table_number)]
  wb <- openxlsx::createWorkbook()
  sheet <- paste("Table", table_number)
  openxlsx::addWorksheet(wb, sheet)
  openxlsx::writeData(wb, sheet, unname(title), startRow = 1, colNames = FALSE)
  openxlsx::writeData(wb, sheet, table, startRow = 2, keepNA = TRUE, na.string = "NA")
  if (nrow(table)) {
    rows <- seq_len(nrow(table)) + 2L
    openxlsx::addStyle(wb, sheet, openxlsx::createStyle(numFmt = "0"),
                       rows = rows, cols = 4, gridExpand = TRUE)
    openxlsx::addStyle(wb, sheet, openxlsx::createStyle(numFmt = "0.000"),
                       rows = rows, cols = c(5:9, 11), gridExpand = TRUE)

    for (col in c(5:9, 11)) {
      small <- which(is.finite(table[[col]]) & table[[col]] > 0 & table[[col]] < 0.001)
      if (length(small)) openxlsx::addStyle(wb, sheet,
        openxlsx::createStyle(numFmt = "0.00E+00"), rows = small + 2L, cols = col, gridExpand = TRUE)
    }
  }
  openxlsx::setColWidths(wb, sheet, cols = 1:12,
    widths = c(25, 27, 24, 39, rep(28, 5), 19, 32, 38))
  note <- paste0("PP.H4 >", PP4_CUTOFF,
    ". ABF fallback: no credible set in at least one trait or SuSiE fitting failed. ABF assumes at most one causal variant per trait per region. SuSiE probabilities refer to the highest-PP.H4 signal pair. Top-SNP information is shown when saved; its posterior is conditional on H4.")
  openxlsx::writeData(wb, sheet, note, startRow = nrow(table) + 4L, colNames = FALSE)
  path <- file.path(out_dir, paste0("Supplementary_Table_", table_number, "_eqtl_coloc.xlsx"))
  openxlsx::saveWorkbook(wb, path, overwrite = TRUE)
  invisible(path)
}

main <- function() {
  tables <- build_eqtl_coloc_tables()
  dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
  for (i in seq_along(tables)) write_eqtl_coloc_table(tables[[i]], i + 9L)
  invisible(tables)
}

main()
