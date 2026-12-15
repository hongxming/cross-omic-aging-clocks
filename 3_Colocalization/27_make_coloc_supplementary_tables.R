rm(list = ls())
# Tables 3–6. Each locus table includes the LD-adjusted totals by clock pair.
suppressPackageStartupMessages(library(data.table))

RESULT_DIR <- "./placo/res/susie"
OLD_ANNOTATION <- "./coloc/res/COLOC_PP4gt0.75_annotated_loci.csv"
R2_TAG_FILE <- file.path(RESULT_DIR, "r2", "placo_coloc_r2_tag_details.csv")
R2_PAIR_FILE <- file.path(RESULT_DIR, "r2", "placo_coloc_r2_by_pair.csv")
R2_LOCUS_FILE <- file.path(RESULT_DIR, "r2", "placo_coloc_r2_by_locus.csv")
R2_HELPER_FILE <- "3_Colocalization/26_calc_placo_coloc_r2.R"
R2_DATA_DIR <- "data"
OUT_DIR <- "pre_table"
PP4_CUTOFF <- 0.8

DNAM_CLOCKS <- c("hannum", "grimage", "phenoage")
METAB_CLOCKS <- c("digestive", "endocrine", "hepatic", "immune", "metabolic")
CLOCK_LABELS <- c(
  hannum = "Hannum age acceleration", grimage = "GrimAge acceleration",
  phenoage = "PhenoAge acceleration", proteome = "Proteomic aging clock",
  digestive = "Digestive MetBAG", endocrine = "Endocrine MetBAG",
  hepatic = "Hepatic MetBAG", immune = "Immune MetBAG", metabolic = "Metabolic MetBAG"
)

read_selected_results <- function(result_dir = RESULT_DIR, cutoff = PP4_CUTOFF) {
  tags <- c(as.vector(outer(DNAM_CLOCKS, c("proteome", METAB_CLOCKS), paste, sep = "_")),
            paste("proteome", METAB_CLOCKS, sep = "_"))
  files <- file.path(result_dir, paste0("coloc_summary_", tags, "_susie.tsv"))
  need <- c("locus_id", "chr", "region_start", "region_end", "lead_SNP", "lead_pos",
            "lead_p_placo", paste0("PP_H", 0:4), paste0("ABF_PP_H", 0:4), "status", "method",
            "n_cs_trait1", "n_cs_trait2")
  all_results <- rbindlist(lapply(seq_along(files), function(i) {
    d <- fread(files[i], sep = "\t", showProgress = FALSE)
    d <- d[, ..need]
    pair <- strsplit(tags[i], "_", fixed = TRUE)[[1]]
    d[, `:=`(clock1 = pair[1], clock2 = pair[2], pair = tags[i])]
    d
  }), use.names = TRUE)

  # Use ABF only for regions without a credible set.
  fallback_rows <- which(all_results$status == "no_credible_set")
  if (length(fallback_rows)) {
    for (k in 0:4) {
      set(all_results, i = fallback_rows, j = paste0("PP_H", k),
          value = all_results[[paste0("ABF_PP_H", k)]][fallback_rows])
    }
    all_results[fallback_rows, method := "coloc.abf_fallback_no_credible_set"]
  }

  d <- all_results[status %in% c("ok", "no_credible_set") &
                   is.finite(PP_H4) & PP_H4 > cutoff]
  d[, chr := sub("^chr", "", as.character(chr))]
  d
}

annotate_lead_genes <- function(d, annotation_file = OLD_ANNOTATION) {
  d <- copy(d)
  d[, gene := NA_character_]
  if (!nrow(d)) return(d)

  d[, key := paste(lead_SNP, chr, lead_pos, sep = ":")]
  if (file.exists(annotation_file)) {
    old <- fread(annotation_file, showProgress = FALSE)
    if ("lead_position_source" %in% names(old)) {
      old <- old[lead_position_source == "PLACO_lead_SNP"]
    }
    old[, `:=`(chr_key = sub("^chr", "", as.character(lead_chr)),
               pos_key = as.numeric(lead_pos_final), gene = trimws(as.character(nearest_gene)))]
    old <- unique(old[!is.na(gene) & gene != "", .(lead_SNP, chr_key, pos_key, gene)])
    old[, key := paste(lead_SNP, chr_key, pos_key, sep = ":")]
    d[, gene := old$gene[match(key, old$key)]]
  }

  # Annotate uncached lead SNPs against GRCh37 protein-coding genes.
  if (anyNA(d$gene)) {
    edb <- getExportedValue("EnsDb.Hsapiens.v75", "EnsDb.Hsapiens.v75")
    genes <- ensembldb::genes(edb, filter = AnnotationFilter::GeneBiotypeFilter("protein_coding"))
    genes <- GenomeInfoDb::keepStandardChromosomes(genes, pruning.mode = "coarse")
    GenomeInfoDb::seqlevelsStyle(genes) <- "NCBI"
    missing <- unique(d[is.na(gene), .(key, chr, lead_pos)])
    leads <- GenomicRanges::GRanges(seqnames = missing$chr,
              ranges = IRanges::IRanges(start = missing$lead_pos, width = 1L))
    index <- GenomicRanges::nearest(leads, genes, ignore.strand = TRUE)
    missing[, gene := as.character(S4Vectors::mcols(genes)$gene_name[index])]
    d[is.na(gene), gene := missing$gene[match(key, missing$key)]]
  }
  d[, key := NULL]
  d
}

add_lead_snp_r2 <- function(d, tag_file = R2_TAG_FILE,
                            helper_file = R2_HELPER_FILE, data_dir = R2_DATA_DIR) {
  d <- copy(d)
  d[, `:=`(lead_r2_clock1_percent = NA_real_, lead_r2_clock2_percent = NA_real_)]
  if (!nrow(d)) return(d)
  requested <- unique(rbindlist(list(
    d[, .(clock = clock1, SNP = lead_SNP, locus_chr = chr, locus_pos = lead_pos)],
    d[, .(clock = clock2, SNP = lead_SNP, locus_chr = chr, locus_pos = lead_pos)]
  )))
  needed <- c("clock", "SNP", "chr", "pos", "beta", "se", "N", "gwas_status")
  tags <- if (file.exists(tag_file)) fread(tag_file, showProgress = FALSE) else NULL
  if (!is.null(tags)) {
    tags <- unique(tags[, ..needed])
  } else {
    tags <- data.table(clock = character(), SNP = character(), chr = character(),
                       pos = numeric(), beta = numeric(), se = numeric(),
                       N = numeric(), gwas_status = character())
  }
  tags[, chr := sub("^chr", "", as.character(chr))]
  usable <- tags[gwas_status == "ok" & is.finite(beta) & is.finite(se) & se > 0 &
                   is.finite(N) & N > 2 & is.finite(pos)]

  missing_tags <- requested[!usable, on = .(clock, SNP)]
  if (nrow(missing_tags)) {
    helper <- new.env(parent = globalenv())
    source(helper_file, local = helper)
    specs <- helper$clock_sources(data_dir)
    extra <- rbindlist(lapply(unique(missing_tags$clock), function(trait) {
      x <- helper$read_clock_tags(specs[[trait]], missing_tags[clock == trait, SNP])
      x[, clock := trait]
      x[, ..needed]
    }), use.names = TRUE)
    extra[, chr := sub("^chr", "", as.character(chr))]
    usable <- rbindlist(list(usable, extra), use.names = TRUE)
  }
  matched <- merge(requested, usable, by = c("clock", "SNP"), all.x = TRUE, sort = FALSE)
  invalid <- matched[is.na(gwas_status) | gwas_status != "ok" |
    !is.finite(beta) | !is.finite(se) | se <= 0 | !is.finite(N) | N <= 2 |
    is.na(chr) | chr != locus_chr | !is.finite(pos) | pos != locus_pos]
  if (nrow(invalid)) stop("Lead SNP and GWAS records do not match")

  matched[, lead_r2_percent := fifelse(beta == 0, 0,
    100 / (1 + (N - 2) * (se / beta)^2))]
  key <- function(clock, snp) paste(clock, snp, sep = ":")
  r2_key <- key(matched$clock, matched$SNP)
  d[, `:=`(
    lead_r2_clock1_percent = matched$lead_r2_percent[match(key(clock1, lead_SNP), r2_key)],
    lead_r2_clock2_percent = matched$lead_r2_percent[match(key(clock2, lead_SNP), r2_key)]
  )]
  matched[, r := sign(beta) * sqrt(lead_r2_percent / 100)]
  attr(d, "r2_tag_data") <- copy(matched)
  d
}

combine_pair_r2 <- function(d, pair_file = R2_PAIR_FILE,
                            locus_file = R2_LOCUS_FILE, cutoff = PP4_CUTOFF) {
  tags <- attr(d, "r2_tag_data")
  cache_pair <- if (file.exists(pair_file)) fread(pair_file, showProgress = FALSE) else NULL
  cache_locus <- if (file.exists(locus_file)) fread(locus_file, showProgress = FALSE) else NULL
  cache_ok <- !is.null(cache_pair) && !is.null(cache_locus) &&
    all(c("pair", "clock", "PP4_threshold", "n_coloc_positive_loci", "n_unique_lead_tags",
          "LD_adjusted_tag_R2", "LD_adjusted_tag_R2_percent", "status") %in% names(cache_pair)) &&
    all(c("pair", "clock", "PP4_threshold", "lead_SNP", "chr_locus", "lead_pos", "r", "R2") %in% names(cache_locus))
  pairs <- unique(d[, .(pair, clock1, clock2)])
  rows <- lapply(seq_len(nrow(pairs)), function(i) {
    pair_now <- pairs$pair[i]
    current <- d[pair == pair_now]
    values <- vapply(c(pairs$clock1[i], pairs$clock2[i]), function(trait_now) {
      tt <- unique(tags[clock == trait_now & SNP %in% current$lead_SNP], by = "SNP")
      # Only lead SNPs on different chromosomes can be summed directly.
      if (uniqueN(tt$chr) == nrow(tt)) {
        value <- sum(tt$lead_r2_percent)
      } else {
        reusable <- FALSE
        if (cache_ok) {
          cp <- cache_pair[pair == pair_now & clock == trait_now &
                           abs(PP4_threshold - cutoff) < 1e-12]
          raw_base <- cache_locus[pair == pair_now & clock == trait_now &
                                  abs(PP4_threshold - cutoff) < 1e-12]
          base <- unique(raw_base[, .(SNP = lead_SNP,
            chr = sub("^chr", "", as.character(chr_locus)), pos = lead_pos, r, R2)])
          if (nrow(cp) == 1L && nrow(base) > 0L && !anyDuplicated(base$SNP) &&
              cp$status %in% c("ok_LD_adjusted", "ok_single_lead_tag") &&
              is.finite(cp$LD_adjusted_tag_R2) && cp$LD_adjusted_tag_R2 >= 0 &&
              cp$LD_adjusted_tag_R2 <= 1 && is.finite(cp$LD_adjusted_tag_R2_percent) &&
              abs(100 * cp$LD_adjusted_tag_R2 - cp$LD_adjusted_tag_R2_percent) < 1e-8 &&
              isTRUE(cp$n_coloc_positive_loci == nrow(raw_base)) &&
              isTRUE(cp$n_unique_lead_tags == nrow(base)) && all(base$SNP %in% tt$SNP)) {
            now_base <- tt[match(base$SNP, SNP)]
            added <- tt[!SNP %in% base$SNP]
            reusable <- all(is.finite(base$r)) && all(is.finite(base$R2)) &&
              all(base$chr == now_base$chr) && all(base$pos == now_base$pos) &&
              all(abs(base$r - now_base$r) < 1e-12) &&
              all(abs(base$R2 - now_base$lead_r2_percent / 100) < 1e-12) &&
              !any(added$chr %in% base$chr) && uniqueN(added$chr) == nrow(added)
            if (isTRUE(reusable)) {
              value <- 100 * cp$LD_adjusted_tag_R2 + sum(added$lead_r2_percent)
            }
          }
        }
        if (!isTRUE(reusable)) stop("LD mismatch for ", pair_now, "/", trait_now)
      }
      value
    }, numeric(1))
    data.table(pair = pair_now, clock1 = pairs$clock1[i], clock2 = pairs$clock2[i],
      n_loci = nrow(current), n_lead_snps = uniqueN(current$lead_SNP),
      combined_r2_clock1_percent = unname(values[1]),
      combined_r2_clock2_percent = unname(values[2]))
  })
  rbindlist(rows)
}

make_pair_r2_summary <- function(combined, table_number) {
  x <- if (table_number == 3L) copy(combined[clock1 == "proteome" & clock2 %in% METAB_CLOCKS]) else
    copy(combined[clock1 %in% DNAM_CLOCKS & clock2 %in% METAB_CLOCKS])
  x[, `:=`(order1 = match(clock1, c(DNAM_CLOCKS, "proteome")), order2 = match(clock2, METAB_CLOCKS))]
  setorder(x, order1, order2)
  data.frame(
    "Clock 1" = unname(CLOCK_LABELS[x$clock1]),
    "Clock 2" = unname(CLOCK_LABELS[x$clock2]),
    "Colocalized loci" = as.integer(x$n_loci),
    "Unique lead SNPs" = as.integer(x$n_lead_snps),
    "Combined R²\nClock 1 (%)" = x$combined_r2_clock1_percent,
    "Combined R²\nClock 2 (%)" = x$combined_r2_clock2_percent,
    check.names = FALSE, stringsAsFactors = FALSE
  )
}

make_supplementary_table <- function(d, table_number) {
  if (table_number == 3L) {
    x <- copy(d[clock1 == "proteome" & clock2 %in% METAB_CLOCKS])
    comparison <- "Proteomic-metabolomic clocks"
  } else {
    x <- copy(d[clock1 %in% DNAM_CLOCKS & clock2 %in% METAB_CLOCKS])
    comparison <- "DNA methylation-metabolomic clocks"
  }
  x[, `:=`(order1 = match(clock1, c(DNAM_CLOCKS, "proteome")),
           order2 = match(clock2, METAB_CLOCKS), chr_order = as.integer(chr))]
  setorder(x, order1, order2, chr_order, region_start)
  data.frame(
    "Clock 1" = unname(CLOCK_LABELS[x$clock1]),
    "Clock 2" = unname(CLOCK_LABELS[x$clock2]),
    "Omics comparison" = rep(comparison, nrow(x)),
    "Gene" = x$gene,
    "Chromosome" = as.integer(x$chr),
    "Region start" = x$region_start,
    "Region end" = x$region_end,
    "Lead SNP" = x$lead_SNP,
    "Lead PLACO+ P value" = x$lead_p_placo,
    "Posterior probability for H0" = x$PP_H0,
    "Posterior probability for H1" = x$PP_H1,
    "Posterior probability for H2" = x$PP_H2,
    "Posterior probability for H3" = x$PP_H3,
    "Posterior probability for H4" = x$PP_H4,
    "95% CS count (Clock 1)" = as.integer(x$n_cs_trait1),
    "95% CS count (Clock 2)" = as.integer(x$n_cs_trait2),

    "Colocalization method" = sub("_.*$", "", x$method),
    "Lead SNP R² (Clock 1, %)" = x$lead_r2_clock1_percent,
    "Lead SNP R² (Clock 2, %)" = x$lead_r2_clock2_percent,
    check.names = FALSE, stringsAsFactors = FALSE
  )
}

write_supplementary_xlsx <- function(table, table_number, out_dir = OUT_DIR,
                                     pair_summary = NULL) {
  title <- if (table_number == 3L)
    "Supplementary Table 3. Colocalized PLACO+ loci shared between the proteomic aging clock and metabolomic clocks" else
    "Supplementary Table 4. Colocalized PLACO+ loci shared between DNA methylation clocks and metabolomic clocks"
  wb <- openxlsx::createWorkbook()
  sheet <- paste("Table", table_number)
  openxlsx::addWorksheet(wb, sheet)
  openxlsx::writeData(wb, sheet, title, startRow = 1, colNames = FALSE)
  openxlsx::writeData(wb, sheet, table, startRow = 2)
  if (nrow(table)) {
    rows <- seq_len(nrow(table)) + 2L
    openxlsx::addStyle(wb, sheet, openxlsx::createStyle(numFmt = "0"),
                       rows = rows, cols = c(5:7, 15:16), gridExpand = TRUE)
    openxlsx::addStyle(wb, sheet, openxlsx::createStyle(numFmt = "0.00E+00"),
                       rows = rows, cols = 9, gridExpand = TRUE)
    openxlsx::addStyle(wb, sheet, openxlsx::createStyle(numFmt = "0.000"),
                       rows = rows, cols = 10:14, gridExpand = TRUE)
    openxlsx::addStyle(wb, sheet, openxlsx::createStyle(numFmt = "0.0000"),
                       rows = rows, cols = 18:19, gridExpand = TRUE)
    for (col in 18:19) {
      small <- which(is.finite(table[[col]]) & table[[col]] > 0 & table[[col]] < 1e-4)
      if (length(small)) openxlsx::addStyle(wb, sheet,
        openxlsx::createStyle(numFmt = "0.00E+00"),
        rows = small + 2L, cols = col, gridExpand = TRUE)
    }
  }

  openxlsx::setColWidths(wb, sheet, cols = 1:19,
    widths = c(27, 21, 37, 16, 13, 16, 16, 17, 22, rep(28, 5), 28, 28, 24, 29, 29))
  note_row <- nrow(table) + 4L
  if (!is.null(pair_summary)) {
    summary_row <- nrow(table) + 4L
    openxlsx::writeData(wb, sheet,
      "LD-adjusted combined lead-SNP R² by clock pair",
      startRow = summary_row, colNames = FALSE)
    openxlsx::writeData(wb, sheet, pair_summary, startRow = summary_row + 1L)
    openxlsx::addStyle(wb, sheet, openxlsx::createStyle(wrapText = TRUE),
      rows = summary_row + 1L, cols = 1:6, gridExpand = TRUE)
    openxlsx::setRowHeights(wb, sheet, rows = summary_row + 1L, heights = 30)
    if (nrow(pair_summary)) {
      summary_rows <- seq_len(nrow(pair_summary)) + summary_row + 1L
      openxlsx::addStyle(wb, sheet, openxlsx::createStyle(numFmt = "0"),
        rows = summary_rows, cols = 3:4, gridExpand = TRUE)
      openxlsx::addStyle(wb, sheet, openxlsx::createStyle(numFmt = "0.0000"),
        rows = summary_rows, cols = 5:6, gridExpand = TRUE)
      for (col in 5:6) {
        small <- which(is.finite(pair_summary[[col]]) & pair_summary[[col]] > 0 &
                         pair_summary[[col]] < 1e-4)
        if (length(small)) openxlsx::addStyle(wb, sheet,
          openxlsx::createStyle(numFmt = "0.00E+00"),
          rows = small + summary_row + 1L, cols = col, gridExpand = TRUE)
      }
    }
    note_row <- summary_row + nrow(pair_summary) + 3L
  }
  note <- paste0("PP.H4 >", PP4_CUTOFF,
    ". CS, credible set. ABF fallback was used when SuSiE found no CS in at least one clock. For coloc.susie, posterior probabilities refer to the signal pair with the highest PP.H4; for coloc.abf, they refer to the regional test. Lead-SNP R² (%) denotes the approximate phenotype variance tagged by the PLACO lead SNP, calculated separately for each clock as 100 × z²/(z² + N - 2), where z = beta/SE. Proteomic GWAS N = 44,351; other clocks use original per-SNP N. The pair summary combines unique lead SNPs from all supported loci, including ABF fallback loci, using 100 × r' R_LD^(-1) r with interchromosomal LD set to zero; r is aligned to the LD reference alleles.")
  openxlsx::writeData(wb, sheet, note, startRow = note_row, colNames = FALSE)
  path <- file.path(out_dir, paste0("Supplementary_Table_", table_number, "_coloc_susie.xlsx"))
  openxlsx::saveWorkbook(wb, path, overwrite = TRUE)
  invisible(path)
}

main <- function() {
  selected <- add_lead_snp_r2(annotate_lead_genes(read_selected_results()))
  combined <- combine_pair_r2(selected)
  table3 <- make_supplementary_table(selected, 3L)
  table4 <- make_supplementary_table(selected, 4L)
  summary3 <- make_pair_r2_summary(combined, 3L)
  summary4 <- make_pair_r2_summary(combined, 4L)
  dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
  write_supplementary_xlsx(table3, 3L, pair_summary = summary3)
  write_supplementary_xlsx(table4, 4L, pair_summary = summary4)
  invisible(list(Table3 = table3, Table4 = table4, Summary3 = summary3, Summary4 = summary4))
}

main()
