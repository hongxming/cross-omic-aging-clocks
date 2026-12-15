rm(list = ls())
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ieugwasr)
  library(plinkbinr)
  library(parallel)
})

EQTL_FILE   <- "data/eqtlgen_sig5e8.txt"
OUT_CSV     <- "data/eqtlgen_formr.csv"
DONE_LOG    <- "data/eqtlgen_formr_done.txt"
BFILE       <- "data/1kg.v3/EUR"
N_EQTL      <- 31684L
CLUMP_R2    <- 0.001
CLUMP_KB    <- 10000
CLUMP_P     <- 1
F_THRESHOLD <- 10
NCORES      <- 6
CHUNK       <- 200

COLS <- c("SNP", "beta.exposure", "se.exposure", "pval.exposure",
          "effect_allele.exposure", "other_allele.exposure", "eaf.exposure",
          "exposure", "id.exposure", "samplesize.exposure", "R2", "F")

eqtl <- fread(EQTL_FILE,
              select = c("SNP", "b", "SE", "p", "A1", "A2", "Freq", "SYM"))
eqtl[, `:=`(p = as.numeric(p), b = as.numeric(b),
            SE = as.numeric(SE), Freq = as.numeric(Freq))]
setkey(eqtl, SYM)
genes <- sort(unique(eqtl$SYM))

done_genes     <- if (file.exists(DONE_LOG)) readLines(DONE_LOG) else character(0)
header_written <- file.exists(OUT_CSV) && file.info(OUT_CSV)$size > 0
todo <- setdiff(genes, done_genes)

# Clump cis-eQTLs per gene and retain instruments with F > 10.
process_gene <- function(g) {
  ex <- unique(eqtl[.(g)], by = "SNP")
  if (nrow(ex) == 0) return(NULL)
  ex <- as.data.frame(ex)

  ex <- ex %>%
    dplyr::rename(
      beta.exposure          = b,
      se.exposure            = SE,
      pval.exposure          = p,
      effect_allele.exposure = A1,
      other_allele.exposure  = A2,
      eaf.exposure           = Freq
    ) %>%
    dplyr::select(SNP, beta.exposure, se.exposure, pval.exposure,
                  effect_allele.exposure, other_allele.exposure, eaf.exposure)
  ex$exposure            <- g
  ex$id.exposure         <- g
  ex$samplesize.exposure <- N_EQTL

  cl <- NULL
  invisible(capture.output(suppressWarnings(suppressMessages(
    cl <- ieugwasr::ld_clump(
      dplyr::tibble(rsid = ex$SNP, pval = ex$pval.exposure),
      clump_r2 = CLUMP_R2, clump_p = CLUMP_P, clump_kb = CLUMP_KB,
      plink_bin = plinkbinr::get_plink_exe(),
      bfile = BFILE, pop = "EUR"
    )
  ))))
  if (is.null(cl) || nrow(cl) == 0) return(NULL)
  ex <- ex[ex$SNP %in% cl$rsid, ]
  if (nrow(ex) == 0) return(NULL)

  b   <- as.numeric(ex$beta.exposure)
  se  <- as.numeric(ex$se.exposure)
  eaf <- as.numeric(ex$eaf.exposure)
  n   <- ex$samplesize.exposure
  num <- 2 * b^2 * eaf * (1 - eaf)
  ex$R2 <- num / (num + 2 * se^2 * n * eaf * (1 - eaf))
  ex$F  <- ex$R2 * (n - 2) / (1 - ex$R2)

  ex <- ex[which(ex$F > F_THRESHOLD), ]
  if (nrow(ex) == 0) return(NULL)
  setcolorder(setDT(ex), COLS)
  ex[]
}

chunks   <- split(todo, ceiling(seq_along(todo) / CHUNK))
con_done <- file(DONE_LOG, open = "a")

for (ci in seq_along(chunks)) {
  ch <- chunks[[ci]]
  res_list <- mclapply(ch, function(g)
    tryCatch(process_gene(g), error = function(e) NULL),
    mc.cores = NCORES)

  ok <- res_list[!vapply(res_list, is.null, logical(1))]
  if (length(ok) > 0) {
    fwrite(rbindlist(ok, fill = TRUE), OUT_CSV, append = header_written)
    header_written <- TRUE
  }
  writeLines(ch, con_done); flush(con_done)
}
close(con_done)
