rm(list = ls())

suppressPackageStartupMessages({
  library(GenomicSEM)
  library(data.table)
  library(dplyr)
  library(stringr)
  library(R.utils)
})

FORCE_REMUNGE <- FALSE

IN_DIR       <- "data"
OUT_DIR      <- "."
SUMSTATS_DIR <- "data/clocks_sumstats_eur"
HM3_PATH     <- "data/eur_w_ld_chr/w_hm3.snplist"
LD_PATH      <- "data/eur_w_ld_chr/"

N_EPI      <- 32851L
N_PROTEOME <- 44435L
N_METAB    <- 207793L

dir.create(SUMSTATS_DIR, showWarnings = FALSE, recursive = TRUE)

ss_stem <- function(name) file.path(SUMSTATS_DIR, name)
ss_gz   <- function(name) file.path(SUMSTATS_DIR, paste0(name, ".sumstats.gz"))

munge_data <- function(file, hm3, N, trait.name) {
  ref <- fread(hm3, header = TRUE, data.table = FALSE)

  if ("MAF" %in% colnames(file)) {
    file$MAF <- ifelse(file$MAF <= 0.5, file$MAF, (1 - file$MAF))
  }

  file$A1 <- factor(toupper(file$A1), c("A", "C", "G", "T"))
  file$A2 <- factor(toupper(file$A2), c("A", "C", "G", "T"))

  file <- merge(ref, file, by = "SNP", all.x = FALSE, all.y = FALSE)
  file <- subset(file, !(is.na(file$P)))
  file <- subset(file, !(is.na(file$effect)))

  file$effect <- ifelse(rep(round(median(file$effect, na.rm = TRUE)) == 1, nrow(file)),
                        log(file$effect), file$effect)

  file$effect <- ifelse(file$A1.x != (file$A1.y) & file$A1.x == (file$A2.y),
                        file$effect * -1, file$effect)

  file <- subset(file, !(file$A1.x != (file$A1.y) & file$A1.x != (file$A2.y)))
  file <- subset(file, !(file$A2.x != (file$A2.y) & file$A2.x != (file$A1.y)))

  file$Z <- sign(file$effect) * sqrt(qchisq(file$P, 1, lower = FALSE))

  if ("N" %in% colnames(file)) {
    output <- cbind.data.frame(file$SNP, file$N, file$Z, file$A1.x, file$A2.x)
  } else {
    output <- cbind.data.frame(file$SNP, N, file$Z, file$A1.x, file$A2.x)
  }

  output$N <- N
  colnames(output) <- c("SNP", "N", "Z", "A1", "A2")

  trait.name <- str_replace_all(trait.name, fixed(" "), "")
  fwrite(x = output, file = paste0(trait.name, ".sumstats"),
         sep = "\t", quote = FALSE, row.names = FALSE)
  R.utils::gzip(paste0(trait.name, ".sumstats"), overwrite = TRUE)

  invisible(NULL)
}

prep_trait <- function(path) {
  dt <- fread(path)
  setnames(dt,
           old = c("EA", "OA", "BETA"),
           new = c("A1", "A2", "effect"))
  dt[, effect := suppressWarnings(as.numeric(effect))]
  dt[, P      := suppressWarnings(as.numeric(P))]
  if ("N" %in% colnames(dt))      dt[, N      := NULL]
  if ("N_CASE" %in% colnames(dt)) dt[, N_CASE := NULL]
  if ("N_CTRL" %in% colnames(dt)) dt[, N_CTRL := NULL]
  dt <- dt[!is.na(SNP)]
  dt
}

munge_one <- function(path, N, trait.name) {
  out <- ss_gz(trait.name)
  if (!FORCE_REMUNGE && file.exists(out)) {
    return(invisible(NULL))
  }
  dt <- prep_trait(path)
  munge_data(dt, hm3 = HM3_PATH, N = N, trait.name = ss_stem(trait.name))
  rm(dt); gc(verbose = FALSE)
}

# Estimate heritability and genetic correlation for each clock pair.
compute_rg <- function(trait1, trait2) {
  traits      <- c(ss_gz(trait1), ss_gz(trait2))
  trait.names <- c(trait1, trait2)

  LDSCoutput <- GenomicSEM::ldsc(
    traits          = traits,
    sample.prev     = c(NA, NA),
    population.prev = c(NA, NA),
    ld              = LD_PATH,
    wld             = LD_PATH,
    trait.names     = trait.names,
    stand           = FALSE
  )

  h2_exp    <- as.numeric(LDSCoutput$S[1, 1])
  h2_exp_SE <- sqrt(LDSCoutput$V[1, 1])
  int_exp   <- as.numeric(LDSCoutput$I[1, 1])
  int_out   <- as.numeric(LDSCoutput$I[2, 2])
  h2_out    <- as.numeric(LDSCoutput$S[2, 2])
  h2_out_SE <- sqrt(LDSCoutput$V[3, 3])
  rgcov     <- as.numeric(LDSCoutput$S[1, 2])
  rgcov_SE  <- sqrt(LDSCoutput$V[2, 2])

  rg <- NA_real_; rg_SE <- NA_real_; rg_P <- NA_real_
  if (is.finite(h2_exp) && is.finite(h2_out) && h2_exp > 0 && h2_out > 0) {
    # Delta-method standard error from the LDSC sampling covariance.
    rg  <- rgcov / sqrt(h2_exp * h2_out)
    s11 <- h2_exp; s12 <- rgcov; s22 <- h2_out
    g <- c(
      -0.5 * s12 / (s11^(3/2) * sqrt(s22)),
       1.0       /  sqrt(s11 * s22),
      -0.5 * s12 / (s22^(3/2) * sqrt(s11))
    )
    var_rg <- as.numeric(t(g) %*% LDSCoutput$V %*% g)
    if (is.finite(var_rg) && var_rg >= 0) {
      rg_SE <- sqrt(var_rg)
      rg_P  <- 2 * pnorm(q = abs(rg / rg_SE), lower.tail = FALSE)
    }
  }

  data.frame(
    trait1     = trait1,
    trait2     = trait2,
    h2_LDSC    = h2_exp,
    h2_LDSC_se = h2_exp_SE,
    int_exp    = int_exp,
    int_out    = int_out,
    h2_out     = h2_out,
    h2_out_se  = h2_out_SE,
    rgcov      = rgcov,
    rgcov_se   = rgcov_SE,
    rg         = rg,
    rg_se      = rg_SE,
    rg_p       = rg_P,
    stringsAsFactors = FALSE
  )
}

epi_traits <- list(
  list(name = "hannum",   path = file.path(IN_DIR, "hannum.tsv.gz"),   N = N_EPI),
  list(name = "grimage",  path = file.path(IN_DIR, "grimage.tsv.gz"),  N = N_EPI),
  list(name = "phenoage", path = file.path(IN_DIR, "phenoage.tsv.gz"), N = N_EPI)
)

proteome_traits <- list(
  list(name = "proteome", path = file.path(IN_DIR, "proteome.tsv.gz"), N = N_PROTEOME)
)

metab_traits <- list(
  list(name = "digestive", path = file.path(IN_DIR, "digestive_metab.tsv.gz"), N = N_METAB),
  list(name = "endocrine", path = file.path(IN_DIR, "endocrine_metab.tsv.gz"), N = N_METAB),
  list(name = "hepatic",   path = file.path(IN_DIR, "hepatic_metab.tsv.gz"),   N = N_METAB),
  list(name = "immune",    path = file.path(IN_DIR, "immune_metab.tsv.gz"),    N = N_METAB),
  list(name = "metabolic", path = file.path(IN_DIR, "metabolic_metab.tsv.gz"), N = N_METAB)
)

all_traits <- c(epi_traits, proteome_traits, metab_traits)
for (tr in all_traits) munge_one(tr$path, N = tr$N, trait.name = tr$name)

pairs <- combn(
  vapply(all_traits, function(tr) tr$name, character(1)),
  2, simplify = FALSE
)

results <- do.call(rbind, lapply(pairs, function(pr) {
  tryCatch(
    compute_rg(pr[[1]], pr[[2]]),
    error = function(e) {
      message("ERROR (", pr[[1]], " vs ", pr[[2]], "): ", e$message)
      data.frame(
        trait1 = pr[[1]], trait2 = pr[[2]],
        h2_LDSC = NA, h2_LDSC_se = NA,
        int_exp = NA, int_out = NA,
        h2_out  = NA, h2_out_se = NA,
        rgcov   = NA, rgcov_se  = NA,
        rg      = NA, rg_se     = NA, rg_p = NA,
        stringsAsFactors = FALSE
      )
    }
  )
}))

out_csv <- file.path(OUT_DIR, "rg_clocks_all.csv")
fwrite(results, out_csv)
