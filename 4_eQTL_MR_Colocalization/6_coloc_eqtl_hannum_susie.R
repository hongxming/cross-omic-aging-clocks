rm(list = ls())
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(TwoSampleMR)
  library(coloc)
  library(susieR)
})

OUTCOME_PATH <- "data/hannum.tsv.gz"
N_OUTCOME    <- 32851L
TAG          <- "hannum"

source("4_eQTL_MR_Colocalization/5_coloc_susie_helpers.R")

MR_RES    <- file.path('mr_revised', sprintf('eqtl_mr_%s_revised_candidates.csv', TAG))
EQTL_FULL <- "data/eqtlgen-symbol-all.txt"
BFILE     <- "data/1kg.v3/EUR"
OUT_DIR   <- "eqtl/res/susie"
MIN_SNP   <- 50L
N_EQTL    <- 31684L

SUSIE_L        <- 10L
SUSIE_MAX_L    <- 20L
SUSIE_MAXIT    <- 500L
CS_COVERAGE    <- 0.95
CS_MIN_ABS_COR <- 0.5
MAX_REGION_SNPS <- 15000L
PLINK_THREADS  <- 1L
PLINK_MEMORY_MB <- 2000L
P1 <- 1e-4; P2 <- 1e-4; P12 <- 1e-5
setDTthreads(2L)
set.seed(20261110)
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
LOG_DIR <- file.path(OUT_DIR, 'plink_logs', TAG)
dir.create(LOG_DIR, showWarnings = FALSE, recursive = TRUE)
WORK_DIR <- file.path(OUT_DIR, '_ld_work', TAG)
PLINK <- get_plink()
reference <- read_reference_bim(BFILE)

# Select genes using the FDR from the complete MR analysis.
mr <- fread(MR_RES)
mr <- mr[is.finite(pval)]
if ('FDR' %in% names(mr)) mr[, padj := FDR] else {
  if (nrow(mr) < 5000L) stop('Full MR results required to calculate FDR')
  mr[, padj := p.adjust(pval, method = 'BH')]
}
genes <- sort(unique(mr[is.finite(padj) & padj < 0.05 & !is.na(gene) & gene != '', gene]))

# Use all cis-eQTL variants for each selected gene.
eqtl <- read_eqtl_candidates(EQTL_FULL, genes)
eqtl <- eqtl[is.finite(b) & is.finite(SE) & SE > 0 & is.finite(Freq) & Freq > 0 & Freq < 1 &
             is.finite(p) & p >= 0 & p <= 1]
setkey(eqtl, SYM)

oc <- fread(OUTCOME_PATH, select = c('SNP', 'CHR', 'BP', 'EA', 'OA', 'EAF', 'BETA', 'SE', 'P'))
setnames(oc, c('CHR', 'BP', 'EA', 'OA', 'EAF', 'BETA', 'SE', 'P'),
            c('chr', 'pos', 'ea_o', 'oa_o', 'eaf_o', 'b_o', 'se_o', 'p_o'))
oc[, `:=`(chr = sub('^chr', '', as.character(chr)), pos = as.numeric(pos),
         ea_o = toupper(ea_o), oa_o = toupper(oa_o), eaf_o = as.numeric(eaf_o),
         b_o = as.numeric(b_o), se_o = as.numeric(se_o), p_o = as.numeric(p_o))]
oc <- unique(oc[!is.na(SNP) & SNP != ''])
dup <- oc[, .N, by = SNP][N > 1L, SNP]
oc <- oc[!SNP %in% dup & chr %in% as.character(1:22) & is.finite(pos) &
           is.finite(b_o) & is.finite(se_o) & se_o > 0 & is.finite(p_o) & p_o >= 0 & p_o <= 1]
setkey(oc, SNP)

res <- data.table(gene = genes, nsnps = NA_integer_, PP.H0 = NA_real_, PP.H1 = NA_real_, PP.H2 = NA_real_,
    PP.H3 = NA_real_, PP.H4 = NA_real_, top_snp = NA_character_, top_snp_pph4 = NA_real_,
    method = NA_character_, posterior_scope = NA_character_, n_cs_eqtl = NA_integer_, n_cs_gwas = NA_integer_,
    hit1 = NA_character_, hit2 = NA_character_, ABF.PP.H0 = NA_real_, ABF.PP.H1 = NA_real_, ABF.PP.H2 = NA_real_,
    ABF.PP.H3 = NA_real_, ABF.PP.H4 = NA_real_, n_before_reference = NA_integer_, reference_retention = NA_real_,
    outcome_maf_source = NA_character_, status = 'pending', error = '', warnings = '')
pair_results <- list()
save_results <- function() {
  stem <- file.path(OUT_DIR, sprintf('coloc_eqtl_%s_susie', TAG))
  fwrite(res, paste0(stem, '.csv'))
  for (cut in c(0.75, 0.8)) {
    fwrite(res[status == 'ok' & is.finite(PP.H4) & PP.H4 > cut], paste0(stem, '_PP4gt', cut, '.csv'))
    fwrite(res[is.finite(ABF.PP.H4) & ABF.PP.H4 > cut], paste0(stem, '_ABF_PP4gt', cut, '.csv'))
  }
  if (length(pair_results)) {
    pr <- rbindlist(pair_results, fill = TRUE)
    fwrite(pr, paste0(stem, '_signal_pairs.csv'))
    for (cut in c(0.75, 0.8)) fwrite(pr[is.finite(PP.H4.abf) & PP.H4.abf > cut],
                                  paste0(stem, '_signal_pairs_PP4gt', cut, '.csv'))
  }
}

for (i in seq_along(genes)) {
  g <- genes[i]
  tryCatch({
    ex <- copy(eqtl[.(g)])
    ex <- unique(ex)
    dup_ex <- ex[, .N, by = SNP][N > 1L, SNP]
    ex <- ex[!SNP %in% dup_ex]
    if (!nrow(ex)) stop('No unambiguous eQTL rows')
    exp_dat <- data.frame(SNP = ex$SNP, beta.exposure = ex$b, se.exposure = ex$SE, pval.exposure = ex$p,
        effect_allele.exposure = ex$A1, other_allele.exposure = ex$A2, eaf.exposure = ex$Freq,
        exposure = g, id.exposure = g, samplesize.exposure = N_EQTL)
    os <- oc[SNP %in% ex$SNP]
    if (nrow(os) < MIN_SNP) stop('Too few overlapping outcome SNPs')
    out_dat <- data.frame(SNP = os$SNP, beta.outcome = os$b_o, se.outcome = os$se_o, pval.outcome = os$p_o,
        effect_allele.outcome = os$ea_o, other_allele.outcome = os$oa_o, eaf.outcome = os$eaf_o,
        chr = os$chr, pos = os$pos, outcome = TAG, id.outcome = TAG)

    dh <- as.data.table(suppressMessages(harmonise_data(exp_dat, out_dat, action = 3)))
    dh <- dh[mr_keep == TRUE & effect_allele.exposure %in% c('A', 'C', 'G', 'T') &
             other_allele.exposure %in% c('A', 'C', 'G', 'T') & is.finite(beta.exposure) &
             is.finite(beta.outcome) & is.finite(se.exposure) & se.exposure > 0 &
             is.finite(se.outcome) & se.outcome > 0]
    if (nrow(dh) < MIN_SNP) stop('Too few SNPs after harmonization')
    rg <- prepare_region_ld(dh, reference, BFILE, PLINK, MIN_SNP, MAX_REGION_SNPS,
                            WORK_DIR, LOG_DIR, i, PLINK_THREADS, PLINK_MEMORY_MB)
    d <- rg$data
    res[i, `:=`(nsnps = nrow(d), n_before_reference = rg$n_before_reference,
                reference_retention = rg$reference_retention)]
    maf_exp <- pmin(d$eaf.exposure, 1-d$eaf.exposure)
    maf_out <- pmin(d$eaf.outcome, 1-d$eaf.outcome)
    fill <- !is.finite(maf_out) | maf_out <= 0 | maf_out > .5
    maf_out[fill] <- d$reference_maf[fill]
    res[i, outcome_maf_source := if (all(fill)) 'EUR_reference' else if (any(fill)) 'GWAS_and_EUR_reference' else 'GWAS']
    d1 <- list(snp = d$SNP, position = as.numeric(d$pos), beta = d$beta.exposure, varbeta = d$se.exposure^2,
               MAF = maf_exp, N = N_EQTL, type = 'quant', LD = rg$LD)
    d2 <- list(snp = d$SNP, position = as.numeric(d$pos), beta = d$beta.outcome, varbeta = d$se.outcome^2,
               MAF = maf_out, N = N_OUTCOME, type = 'quant', LD = rg$LD)
    cr <- choose_colocalization(d1, d2, P1, P2, P12, SUSIE_L, SUSIE_MAX_L, SUSIE_MAXIT, CS_COVERAGE, CS_MIN_ABS_COR)
    for (k in 0:4) set(res, i = i, j = paste0('ABF.PP.H', k), value = posterior_values(cr$abf$summary)[k+1L])
    res[i, `:=`(method = cr$method, posterior_scope = cr$scope, n_cs_eqtl = cr$n_cs_eqtl, n_cs_gwas = cr$n_cs_gwas,
                hit1 = cr$hit1, hit2 = cr$hit2, status = cr$status, error = cr$error, warnings = cr$warnings)]
    if (!is.null(cr$selected)) for (k in 0:4) set(res, i = i, j = paste0('PP.H', k), value = cr$selected[k+1L])
    if (identical(cr$method, 'coloc.abf_single_detected')) {
      rr <- cr$abf$results; j <- which.max(rr$SNP.PP.H4)
      res[i, `:=`(top_snp = as.character(rr$snp[j]), top_snp_pph4 = as.numeric(rr$SNP.PP.H4[j]))]
    }
    if (!is.null(cr$pairs)) {
      pp <- copy(cr$pairs); pp[, gene := g]; pair_results[[length(pair_results)+1L]] <- pp
    }
  }, error = function(e) {
    res[i, `:=`(status = 'region_failed', error = conditionMessage(e))]
  })
  save_results()
  if (i %% 10L == 0L) gc(verbose = FALSE)
}
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, sprintf('sessionInfo_%s_susie.txt', TAG)))
