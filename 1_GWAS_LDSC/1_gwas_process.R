# Run from the codes directory. Raw GWAS files are in data/.
library(data.table)

IN_DIR   <- "data"
OUT_DIR  <- "data"
STD_COLS <- c("SNP", "CHR", "BP", "EA", "OA", "EAF",
              "BETA", "SE", "P", "N_CASE", "N_CTRL", "N")
NUM_COLS <- c("BP", "EAF", "BETA", "SE", "P", "N_CASE", "N_CTRL", "N")
NA_STRINGS <- c("", " ", ".", "NA", "N/A", "n/a", "na",
                "NaN", "nan", "NULL", "null", "#NA", "#N/A", "-")

N_EPI      <- 32851L
N_PROTEOME <- 44435L
N_METAB    <- 207793L

force_numeric <- function(dt, cols = NUM_COLS) {
  for (col in intersect(cols, names(dt))) {
    if (!is.numeric(dt[[col]])) {
      dt[, (col) := suppressWarnings(as.numeric(get(col)))]
    }
  }
  invisible(dt)
}

normalize_rsid <- function(x) {
  x <- trimws(as.character(x))
  x[x %in% NA_STRINGS] <- NA_character_
  core   <- sub("^(?i:(rs)+)", "", x, perl = TRUE)
  is_num <- !is.na(core) & grepl("^[0-9]+$", core)
  x[is_num] <- paste0("rs", core[is_num])
  x
}

clean_chr <- function(x) {
  sub("^chr", "", as.character(x), ignore.case = TRUE)
}

write_gwas <- function(dt, filename) {
  force_numeric(dt)
  setcolorder(dt, STD_COLS)
  fwrite(dt, file.path(OUT_DIR, filename),
         sep = "\t", compress = "gzip", na = "NA")
}

read_age_gwas <- function(path, n_total) {
  dt <- fread(
    path,
    select = c("variant_id", "chromosome", "base_pair_location",
               "A1", "A2", "Freq1", "Effect", "SE", "p_value"),
    na.strings = NA_STRINGS
  )
  setnames(dt,
    old = c("variant_id", "chromosome", "base_pair_location",
            "A1", "A2", "Freq1", "Effect", "p_value"),
    new = c("SNP",        "CHR",        "BP",
            "EA", "OA", "EAF",   "BETA",   "P")
  )
  dt[, SNP := normalize_rsid(SNP)]
  dt[, `:=`(
    CHR    = clean_chr(CHR),
    EA     = toupper(EA),
    OA     = toupper(OA),
    N_CASE = NA_integer_,
    N_CTRL = NA_integer_,
    N      = n_total
  )]
  force_numeric(dt)
  dt[]
}

read_proteome_bolt <- function(path, n_total) {
  dt <- fread(
    path,
    select = c("SNP", "CHR", "BP",
               "ALLELE1", "ALLELE0", "A1FREQ",
               "BETA", "SE", "P_BOLT_LMM"),
    na.strings = NA_STRINGS
  )
  setnames(dt,
    old = c("ALLELE1", "ALLELE0", "A1FREQ", "P_BOLT_LMM"),
    new = c("EA",      "OA",      "EAF",    "P")
  )
  dt[, SNP := normalize_rsid(SNP)]
  dt[, `:=`(
    CHR    = clean_chr(CHR),
    EA     = toupper(EA),
    OA     = toupper(OA),
    N_CASE = NA_integer_,
    N_CTRL = NA_integer_,
    N      = n_total
  )]
  force_numeric(dt)
  dt[]
}

# MetBAG summary statistics do not include allele frequencies.
read_fastgwa_noaf <- function(path, n_total) {
  dt <- fread(
    path,
    select = c("SNP", "CHR", "POS", "A1", "A2", "BETA", "SE", "P"),
    na.strings = NA_STRINGS
  )
  setnames(dt, old = "POS", new = "BP")
  setnames(dt, old = c("A1", "A2"), new = c("EA", "OA"))
  dt[, SNP := normalize_rsid(SNP)]
  dt[, `:=`(
    CHR    = clean_chr(CHR),
    EA     = toupper(EA),
    OA     = toupper(OA),
    EAF    = NA_real_,
    N_CASE = NA_integer_,
    N_CTRL = NA_integer_,
    N      = n_total
  )]
  force_numeric(dt)
  dt[]
}

tmp <- read_age_gwas(file.path(IN_DIR, "GCST90014289_buildGRCh37.tsv.gz"), N_EPI)
write_gwas(tmp, "hannum.tsv.gz");   rm(tmp); gc(verbose = FALSE)

tmp <- read_age_gwas(file.path(IN_DIR, "GCST90014288_buildGRCh37.tsv.gz"), N_EPI)
write_gwas(tmp, "grimage.tsv.gz");  rm(tmp); gc(verbose = FALSE)

tmp <- read_age_gwas(file.path(IN_DIR, "GCST90014292_buildGRCh37.tsv.gz"), N_EPI)
write_gwas(tmp, "phenoage.tsv.gz"); rm(tmp); gc(verbose = FALSE)

tmp <- read_proteome_bolt(
  file.path(IN_DIR, "Morseburg2025_Proteo_age_accel_summary_statistics.gz"),
  n_total = N_PROTEOME
)
write_gwas(tmp, "proteome.tsv.gz"); rm(tmp); gc(verbose = FALSE)

metab_map <- list(
  Digestive = "digestive_metab.tsv.gz",
  Endocrine = "endocrine_metab.tsv.gz",
  Hepatic   = "hepatic_metab.tsv.gz",
  Immune    = "immune_metab.tsv.gz",
  Metabolic = "metabolic_metab.tsv.gz"
)
for (prefix in names(metab_map)) {
  tmp <- read_fastgwa_noaf(
    file.path(IN_DIR, "5-MetBAG_EUR_NC", sprintf("%s_fastGWA_EUR_noAF1.txt", prefix)),
    n_total = N_METAB
  )
  write_gwas(tmp, metab_map[[prefix]]); rm(tmp); gc(verbose = FALSE)
}
