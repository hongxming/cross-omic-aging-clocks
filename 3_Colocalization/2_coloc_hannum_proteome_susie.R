rm(list = ls())
suppressPackageStartupMessages({
  library(data.table)
  library(coloc)
  library(susieR)
  library(TwoSampleMR)
})

GWAS1_PATH <- "data/hannum.tsv.gz"
GWAS2_PATH <- "data/proteome.tsv.gz"
PLACO_PATH <- "placo/res/PLACO_hannum_proteome_allSNPs.txt.gz"
N1         <- 32851L
N2         <- 44435L
TAG        <- "hannum_proteome"
OUT_DIR    <- "placo/res/susie"

source("3_Colocalization/1_coloc_susie_helpers.R")
BFILE <- "data/1kg.v3/EUR"
MIN_SNP <- 50L
SUSIE_L <- 10L
SUSIE_MAX_L <- 20L
SUSIE_MAXIT <- 500L
CS_COVERAGE <- 0.95
CS_MIN_ABS_COR <- 0.5
MAX_REGION_SNPS <- 15000L
PLINK_THREADS <- 1L
PLINK_MEMORY_MB <- 2000L
P1 <- 1e-4; P2 <- 1e-4; P12 <- 5e-6
setDTthreads(2L)
set.seed(1)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
LOG_DIR <- file.path(OUT_DIR, 'plink_logs', TAG)
dir.create(LOG_DIR, recursive = TRUE, showWarnings = FALSE)
WORK_DIR <- file.path(OUT_DIR, '_ld_work', TAG)
PLINK <- get_plink()
reference <- read_reference_bim(BFILE)

read_clock <- function(path) {
  d <- fread(path, select = c('SNP', 'CHR', 'BP', 'EA', 'OA', 'EAF', 'BETA', 'SE', 'P'))
  setnames(d, c('CHR', 'BP', 'EA', 'OA', 'EAF', 'BETA', 'SE', 'P'),
             c('chr', 'pos', 'ea', 'oa', 'eaf', 'beta', 'se', 'p'))
  d[, `:=`(SNP = as.character(SNP), chr = sub('^chr', '', as.character(chr)), pos = as.numeric(pos),
           ea = toupper(ea), oa = toupper(oa), eaf = as.numeric(eaf), beta = as.numeric(beta),
           se = as.numeric(se), p = as.numeric(p))]
  d <- unique(d[!is.na(SNP) & SNP != ''])
  dup <- d[, .N, by = SNP][N > 1L, SNP]
  d <- d[!SNP %in% dup & chr %in% as.character(1:22) & is.finite(pos) &
           is.finite(beta) & is.finite(se) & se > 0 & is.finite(p) & p >= 0 & p <= 1]
  setkey(d, chr, pos)
  d
}
gwas1 <- read_clock(GWAS1_PATH)
gwas2 <- read_clock(GWAS2_PATH)

placo_sig <- read_placo_significant(PLACO_PATH, 5e-8)
setorder(placo_sig, chr, pos)

# Define 500 kb loci and extend each interval by 250 kb on both sides.
window_bp <- 500*1000
placo_sig[, locus_id := NA_integer_]
current_locus <- 0L
for (ch in unique(placo_sig$chr)) {
  idx <- which(placo_sig$chr == ch)
  last_lead_pos <- -Inf
  for (i in idx) {
    if (placo_sig$pos[i]-last_lead_pos > window_bp) {
      current_locus <- current_locus+1L
      last_lead_pos <- placo_sig$pos[i]
    }
    placo_sig$locus_id[i] <- current_locus
  }
}
loci_info <- placo_sig[, .(chr = unique(chr), min_pos = min(pos), max_pos = max(pos),
    lead_SNP = SNP[which.min(p_placo_plus)], lead_pos = pos[which.min(p_placo_plus)],
    lead_p_placo = min(p_placo_plus)), by = locus_id]
flank <- 250*1000
loci_info[, `:=`(region_start = pmax(0L, min_pos-flank), region_end = max_pos+flank, chr = as.character(chr))]

coloc_summary <- copy(loci_info)
coloc_summary[, `:=`(nsnps = NA_integer_, PP_H0 = NA_real_, PP_H1 = NA_real_, PP_H2 = NA_real_,
    PP_H3 = NA_real_, PP_H4 = NA_real_, method = NA_character_, posterior_scope = NA_character_,
    n_cs_trait1 = NA_integer_, n_cs_trait2 = NA_integer_, hit1 = NA_character_, hit2 = NA_character_,
    ABF_PP_H0 = NA_real_, ABF_PP_H1 = NA_real_, ABF_PP_H2 = NA_real_, ABF_PP_H3 = NA_real_, ABF_PP_H4 = NA_real_,
    n_before_reference = NA_integer_, reference_retention = NA_real_,
    trait1_maf_source = NA_character_, trait2_maf_source = NA_character_, status = 'pending', error = '', warnings = '')]
pair_results <- list()
save_results <- function() {
  fwrite(coloc_summary, file.path(OUT_DIR, sprintf('coloc_summary_%s_susie.tsv', TAG)), sep = '\t')
  for (cut in c(0.75, 0.8)) {
    fwrite(coloc_summary[status == 'ok' & is.finite(PP_H4) & PP_H4 > cut],
        file.path(OUT_DIR, sprintf('pleio_loci_coloc_PP4gt%s_%s_susie.tsv', cut, TAG)), sep = '\t')
    fwrite(coloc_summary[is.finite(ABF_PP_H4) & ABF_PP_H4 > cut],
        file.path(OUT_DIR, sprintf('pleio_loci_coloc_ABF_PP4gt%s_%s_susie.tsv', cut, TAG)), sep = '\t')
  }
  if (length(pair_results)) {
    pr <- rbindlist(pair_results, fill = TRUE)
    fwrite(pr, file.path(OUT_DIR, sprintf('coloc_signal_pairs_%s_susie.tsv', TAG)), sep = '\t')
    for (cut in c(0.75, 0.8)) fwrite(pr[is.finite(PP.H4.abf) & PP.H4.abf > cut],
       file.path(OUT_DIR, sprintf('coloc_signal_pairs_PP4gt%s_%s_susie.tsv', cut, TAG)), sep = '\t')
  }
}

# Use all harmonized variants in the region for colocalization.
for (i in seq_len(nrow(loci_info))) {
  locus_row <- loci_info[i]
  tryCatch({
    ch <- locus_row$chr; start <- locus_row$region_start; end <- locus_row$region_end
    a <- gwas1[chr == ch & pos >= start & pos <= end]
    b <- gwas2[chr == ch & pos >= start & pos <= end]
    coordinates <- merge(a[, .(SNP, chr1 = chr, pos1 = pos)], b[, .(SNP, chr2 = chr, pos2 = pos)], by = 'SNP')
    ids <- coordinates[chr1 == chr2 & pos1 == pos2, SNP]
    a <- a[SNP %in% ids]; b <- b[SNP %in% ids]
    if (length(ids) < MIN_SNP) stop('Too few coordinate-matched shared SNPs')
    exp_dat <- data.frame(SNP = a$SNP, beta.exposure = a$beta, se.exposure = a$se, pval.exposure = a$p,
        effect_allele.exposure = a$ea, other_allele.exposure = a$oa, eaf.exposure = a$eaf,
        exposure = 'trait1', id.exposure = 'trait1', samplesize.exposure = N1)
    out_dat <- data.frame(SNP = b$SNP, beta.outcome = b$beta, se.outcome = b$se, pval.outcome = b$p,
        effect_allele.outcome = b$ea, other_allele.outcome = b$oa, eaf.outcome = b$eaf,
        chr = b$chr, pos = b$pos, outcome = 'trait2', id.outcome = 'trait2', samplesize.outcome = N2)

    dh <- as.data.table(suppressMessages(harmonise_data(exp_dat, out_dat, action = 3)))
    dh <- dh[mr_keep == TRUE & effect_allele.exposure %in% c('A', 'C', 'G', 'T') &
             other_allele.exposure %in% c('A', 'C', 'G', 'T') & is.finite(beta.exposure) &
             is.finite(beta.outcome) & is.finite(se.exposure) & se.exposure > 0 &
             is.finite(se.outcome) & se.outcome > 0]
    if (nrow(dh) < MIN_SNP) stop('Too few SNPs after harmonization')
    rg <- prepare_region_ld(dh, reference, BFILE, PLINK, MIN_SNP, MAX_REGION_SNPS,
                            WORK_DIR, LOG_DIR, i, PLINK_THREADS, PLINK_MEMORY_MB)
    d <- rg$data
    coloc_summary[i, `:=`(nsnps = nrow(d), n_before_reference = rg$n_before_reference,
                         reference_retention = rg$reference_retention)]
    maf1 <- pmin(d$eaf.exposure, 1-d$eaf.exposure)
    maf2 <- pmin(d$eaf.outcome, 1-d$eaf.outcome)
    fill1 <- !is.finite(maf1) | maf1 <= 0 | maf1 > .5
    fill2 <- !is.finite(maf2) | maf2 <= 0 | maf2 > .5
    maf1[fill1] <- d$reference_maf[fill1]; maf2[fill2] <- d$reference_maf[fill2]
    origin <- function(x) if (all(x)) 'EUR_reference' else if (any(x)) 'GWAS_and_EUR_reference' else 'GWAS'
    coloc_summary[i, `:=`(trait1_maf_source = origin(fill1), trait2_maf_source = origin(fill2))]
    d1 <- list(snp = d$SNP, position = as.numeric(d$pos), beta = d$beta.exposure, varbeta = d$se.exposure^2,
               MAF = maf1, N = N1, type = 'quant', LD = rg$LD)
    d2 <- list(snp = d$SNP, position = as.numeric(d$pos), beta = d$beta.outcome, varbeta = d$se.outcome^2,
               MAF = maf2, N = N2, type = 'quant', LD = rg$LD)
    cr <- choose_colocalization(d1, d2, P1, P2, P12, SUSIE_L, SUSIE_MAX_L, SUSIE_MAXIT, CS_COVERAGE, CS_MIN_ABS_COR)
    for (k in 0:4) set(coloc_summary, i = i, j = paste0('ABF_PP_H', k), value = posterior_values(cr$abf$summary)[k+1L])
    coloc_summary[i, `:=`(method = cr$method, posterior_scope = cr$scope, n_cs_trait1 = cr$n_cs_eqtl,
        n_cs_trait2 = cr$n_cs_gwas, hit1 = cr$hit1, hit2 = cr$hit2, status = cr$status, error = cr$error, warnings = cr$warnings)]
    if (!is.null(cr$selected)) for (k in 0:4) set(coloc_summary, i = i, j = paste0('PP_H', k), value = cr$selected[k+1L])
    if (!is.null(cr$pairs)) {
      pp <- copy(cr$pairs); pp[, locus_id := locus_row$locus_id]
      pair_results[[length(pair_results)+1L]] <- pp
    }
  }, error = function(e) {
    coloc_summary[i, `:=`(status = 'region_failed', error = conditionMessage(e))]
  })
  save_results()
  if (i %% 10L == 0L) gc(verbose = FALSE)
}
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, sprintf('sessionInfo_%s_susie.txt', TAG)))
