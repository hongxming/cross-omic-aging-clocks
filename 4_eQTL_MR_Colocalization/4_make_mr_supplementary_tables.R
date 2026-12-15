rm(list = ls())
suppressPackageStartupMessages(library(dplyr))

IN_DIR <- "mr_revised"
OUT_DIR <- "./pre_table"
FDR_CUTOFF <- 0.05

clock_info <- data.frame(
  trait = c("hannum", "grimage", "phenoage", "proteome", "digestive",
            "endocrine", "hepatic", "immune", "metabolic"),
  category = c(rep("DNA methylation clock", 3), "Proteomic clock", rep("Metabolomic clock", 5)),
  clock = c("Hannum age acceleration", "GrimAge acceleration", "PhenoAge acceleration",
            "Proteomic aging clock", "Digestive MetBAG", "Endocrine MetBAG",
            "Hepatic MetBAG", "Immune MetBAG", "Metabolic MetBAG"),
  stringsAsFactors = FALSE
)
clock_info$file <- paste0("mr_", clock_info$trait, "_revised_primary.csv")

read_one_mr <- function(file, category, clock, in_dir = IN_DIR) {
  path <- file.path(in_dir, file)
  dat <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  numeric_cols <- c("nsnp", "b", "se", "pval", "b_lci95", "b_uci95", "Q", "Q_pval",
                    "egger_intercept", "egger_intercept_pval", "FDR")
  dat[numeric_cols] <- lapply(dat[numeric_cols], as.numeric)
  dat <- dat %>% dplyr::filter(status == "ok", is.finite(pval))

  # Use the per-clock FDR calculated before candidate selection.
  dat <- dat %>%
    dplyr::filter(FDR < FDR_CUTOFF) %>%
    dplyr::mutate(Category = category, Clock = clock)
  dat
}

build_mr_tables <- function(in_dir = IN_DIR) {
  mr_all <- dplyr::bind_rows(lapply(seq_len(nrow(clock_info)), function(i) {
    info <- clock_info[i, ]
    read_one_mr(info$file, info$category, info$clock, in_dir)
  }))

  table_all <- mr_all %>%
    dplyr::arrange(Category, Clock, FDR, pval, gene) %>%
    dplyr::transmute(
      Category = Category,
      Clock = Clock,
      Gene = gene,
      `MR method` = method,
      `Number of instruments` = as.integer(nsnp),
      Beta = b,
      `Standard error` = se,
      `Lower 95% CI` = b_lci95,
      `Upper 95% CI` = b_uci95,
      `P value` = pval,
      FDR = FDR,
      `Cochran's Q` = Q,
      `Cochran's Q P value` = Q_pval,
      `MR-Egger intercept` = egger_intercept,
      `MR-Egger intercept P value` = egger_intercept_pval
    ) %>% as.data.frame(check.names = FALSE)
  list(
    Table7 = table_all[table_all$Category == "DNA methylation clock", , drop = FALSE],
    Table8 = table_all[table_all$Category == "Proteomic clock", , drop = FALSE],
    Table9 = table_all[table_all$Category == "Metabolomic clock", , drop = FALSE]
  )
}

write_mr_table <- function(table, table_number, out_dir = OUT_DIR) {
  titles <- c(
    `7` = "Supplementary Table 7. Significant cis-eQTL-based Mendelian randomization results for DNA methylation clocks",
    `8` = "Supplementary Table 8. Significant cis-eQTL-based Mendelian randomization results for the proteomic aging clock",
    `9` = "Supplementary Table 9. Significant cis-eQTL-based Mendelian randomization results for metabolomic clocks"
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
                       rows = rows, cols = 5, gridExpand = TRUE)
    openxlsx::addStyle(wb, sheet, openxlsx::createStyle(numFmt = "0.000"),
                       rows = rows, cols = c(6:15), gridExpand = TRUE)

    for (col in c(10L, 11L, 13L, 15L)) {
      small <- which(is.finite(table[[col]]) & table[[col]] < 0.001)
      if (length(small)) {
        openxlsx::addStyle(wb, sheet, openxlsx::createStyle(numFmt = "0.00E+00"),
                           rows = small + 2L, cols = col, gridExpand = TRUE)
      }
    }
  }
  openxlsx::setColWidths(wb, sheet, cols = 1:15,
    widths = c(25, 27, 23, 29, 23, rep(17, 4), 17, 17, 17, 23, 23, 30))
  path <- file.path(out_dir, paste0("Supplementary_Table_", table_number, "_MR.xlsx"))
  openxlsx::saveWorkbook(wb, path, overwrite = TRUE)
  invisible(path)
}

main <- function() {
  tables <- build_mr_tables()
  dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
  for (i in seq_along(tables)) write_mr_table(tables[[i]], i + 6L)
  invisible(tables)
}

main()
