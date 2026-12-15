# Rscript 4_eQTL_MR_Colocalization/3_run_mr_local.R data eqtl_gwas_cache mr_revised
suppressPackageStartupMessages({library(data.table); library(TwoSampleMR)})
args <- commandArgs(trailingOnly = TRUE)
source_dir <- normalizePath(args[1], mustWork = TRUE)
cache_dir <- normalizePath(args[2], mustWork = TRUE)
out_dir <- args[3]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
traits <- if (length(args) > 3L) args[4:length(args)] else c('hannum', 'grimage', 'phenoage', 'proteome', 'digestive', 'endocrine', 'hepatic', 'immune', 'metabolic')
setDTthreads(2L)
set.seed(20261110)

inst <- fread(file.path(source_dir, 'eqtlgen_formr.csv'), na.strings = c('NA', '', 'NaN'))
inst[, gene := as.character(exposure)]
inst[, instrument_row := .I]
numeric_cols <- c('beta.exposure', 'se.exposure', 'eaf.exposure', 'pval.exposure', 'F')
for (v in numeric_cols) set(inst, j = v, value = as.numeric(inst[[v]]))
inst[, effect_allele.exposure := toupper(effect_allele.exposure)]
inst[, other_allele.exposure := toupper(other_allele.exposure)]
if (anyDuplicated(inst[, .(gene, SNP)])) stop('Duplicate gene-SNP instruments')
if (any(!is.finite(inst$beta.exposure) | inst$beta.exposure == 0 |
       !is.finite(inst$se.exposure) | inst$se.exposure <= 0 |
       !is.finite(inst$pval.exposure) | inst$pval.exposure < 0 | inst$pval.exposure >= 5e-8 |
       !is.finite(inst$F) | inst$F <= 10)) stop('Invalid exposure instrument')
all_genes <- sort(unique(inst$gene))

# Pool instruments for alignment, then restore gene IDs for MR.
align_batch <- function(ex, oc, action) {
  x <- copy(ex)
  x[, c('id.exposure', 'exposure') := list('alignment_batch', 'alignment_batch')]
  h <- as.data.table(suppressMessages(harmonise_data(as.data.frame(x), as.data.frame(oc), action = action)))
  h[, c('id.exposure', 'exposure') := list(gene, gene)]
  h
}

check_alignment <- function(batch, ex, oc, action, trait, label) {
  counts <- ex[, .N, by = gene]
  pal <- ex[(effect_allele.exposure == 'A' & other_allele.exposure == 'T') |
            (effect_allele.exposure == 'T' & other_allele.exposure == 'A') |
            (effect_allele.exposure == 'C' & other_allele.exposure == 'G') |
            (effect_allele.exposure == 'G' & other_allele.exposure == 'C'), unique(gene)]
  chosen <- unique(c(head(counts[order(-N)]$gene, 12), head(pal, 12), head(sort(counts$gene), 12)))
  vars <- c('instrument_row', 'mr_keep', 'beta.exposure', 'beta.outcome', 'eaf.exposure', 'eaf.outcome')
  for (g in chosen) {
    x <- as.data.frame(ex[gene == g])
    x$id.exposure <- g; x$exposure <- g
    ref <- as.data.table(suppressMessages(harmonise_data(x, as.data.frame(oc[SNP %in% x$SNP]), action = action)))
    actual <- copy(batch[gene == g])
    setorder(ref, instrument_row); setorder(actual, instrument_row)
    if (!isTRUE(all.equal(as.data.frame(ref[, ..vars]), as.data.frame(actual[, ..vars]), check.attributes = FALSE, tolerance = 1e-12)))
      stop(paste('Batch/per-gene harmonization mismatch:', trait, label, g))
  }
  data.table(trait = trait, branch = label, n_genes_checked = length(chosen), passed = TRUE)
}

estimate <- function(d, include_egger = FALSE) {
  n <- nrow(d)
  tryCatch({
    if (n == 1L) {
      r <- mr_wald_ratio(d$beta.exposure, d$beta.outcome, d$se.exposure, d$se.outcome, default_parameters())
      method <- 'Wald ratio'
    } else {
      r <- mr_ivw(d$beta.exposure, d$beta.outcome, d$se.exposure, d$se.outcome, default_parameters())
      method <- 'Inverse variance weighted'
    }
    ans <- data.table(method = method, nsnp = n, b = r$b, se = r$se, pval = r$pval,
                     b_lci95 = r$b-1.96*r$se, b_uci95 = r$b+1.96*r$se,
                     Q = if (is.null(r$Q)) NA_real_ else r$Q,
                     Q_pval = if (is.null(r$Q_pval)) NA_real_ else r$Q_pval,
                     egger_intercept = NA_real_, egger_intercept_pval = NA_real_,
                     egger_b = NA_real_, egger_se = NA_real_, egger_pval = NA_real_,
                     egger_status = if (n < 3L) 'insufficient_instruments' else 'not_requested',
                     status = if (is.finite(r$pval)) 'ok' else 'nonfinite_estimate', error = '')
    if (include_egger && n >= 3L) {
      e <- tryCatch(mr_egger_regression(d$beta.exposure, d$beta.outcome, d$se.exposure, d$se.outcome, default_parameters()), error = function(e)e)
      if (inherits(e, 'error')) ans[, egger_status := conditionMessage(e)] else {
        ans[, c('egger_b', 'egger_se', 'egger_pval', 'egger_intercept', 'egger_intercept_pval') := list(e$b, e$se, e$pval, e$b_i, e$pval_i)]
        ans[, egger_status := if (is.finite(e$pval)) 'ok' else 'nonfinite_estimate']
      }
    }
    ans
  }, error = function(e) data.table(method = if (n == 1L) 'Wald ratio' else 'Inverse variance weighted',
      nsnp = n, b = NA_real_, se = NA_real_, pval = NA_real_, b_lci95 = NA_real_, b_uci95 = NA_real_, Q = NA_real_, Q_pval = NA_real_,
      egger_intercept = NA_real_, egger_intercept_pval = NA_real_, egger_b = NA_real_, egger_se = NA_real_, egger_pval = NA_real_,
      egger_status = 'not_run', status = 'error', error = conditionMessage(e)))
}

finish <- function(h, branch, trait, include_egger = FALSE) {
  d <- h[mr_keep == TRUE & is.finite(beta.exposure) & beta.exposure != 0 &
           is.finite(beta.outcome) & is.finite(se.exposure) & se.exposure > 0 &
           is.finite(se.outcome) & se.outcome > 0]
  r <- d[, estimate(.SD, include_egger), by = gene]
  r <- merge(data.table(gene = all_genes), r, by = 'gene', all.x = TRUE)
  r[is.na(status), c('status', 'error', 'nsnp') := list('no_eligible_instruments', 'No instruments remain after alignment/QC/filtering', 0L)]
  # Adjust across all tested genes within each clock.
  r[, FDR := NA_real_]
  r[status == 'ok' & is.finite(pval), FDR := p.adjust(pval, method = 'BH')]
  r[, c('trait', 'branch') := list(trait, branch)]
  fwrite(r, file.path(out_dir, paste0('mr_', trait, '_', branch, '.csv')))
  r
}

summaries <- list(); checks <- list()
for (trait in traits) {
  raw <- fread(file.path(cache_dir, paste0(trait, '_instruments.tsv')), na.strings = c('NA', '', 'NaN'))
  raw <- unique(raw)

  dup <- raw[, .N, by = SNP][N > 1L, SNP]
  if (length(dup)) fwrite(raw[SNP %in% dup], file.path(out_dir, paste0(trait, 'conflicting_duplicates.csv')))
  for (v in c('EAF', 'BETA', 'SE', 'P')) set(raw, j = v, value = as.numeric(raw[[v]]))
  invalid <- raw[!is.finite(BETA) | !is.finite(SE) | SE <= 0 | !is.finite(P) | P < 0 | P > 1]
  raw <- raw[is.finite(BETA) & is.finite(SE) & SE > 0 & is.finite(P) & P >= 0 & P <= 1]
  raw[!is.finite(EAF) | EAF <= 0 | EAF >= 1, EAF := NA_real_]
  raw <- raw[!SNP %in% dup]
  oc <- raw[, .(SNP, beta.outcome = BETA, se.outcome = SE, pval.outcome = P,
                effect_allele.outcome = toupper(EA), other_allele.outcome = toupper(OA), eaf.outcome = EAF)]
  oc[, c('id.outcome', 'outcome') := list(trait, trait)]
  ex <- inst[SNP %in% oc$SNP]
  if (!nrow(ex)) stop(paste('No matching instruments:', trait))
  missing_eaf <- !any(is.finite(oc$eaf.outcome))
  # Exclude palindromic SNPs when outcome frequencies are missing.
  action <- if (missing_eaf) 3L else 2L
  new_h <- align_batch(ex, oc, action)
  checks[[length(checks)+1L]] <- check_alignment(new_h, ex, oc, action, trait, 'revised_alignment')
  fwrite(new_h, file.path(out_dir, paste0('harmonized_', trait, '.csv.gz')))
  mr_result <- finish(new_h, 'revised_primary', trait, include_egger = TRUE)

  fwrite(mr_result[status == 'ok' & is.finite(FDR) & FDR < 0.05, .(gene, pval, FDR, trait)],
         file.path(out_dir, sprintf('eqtl_mr_%s_revised_candidates.csv', trait)))

  qc <- merge(data.table(gene = all_genes), inst[, .(n_original = .N), by = gene], by = 'gene', all.x = TRUE)
  qc <- merge(qc, ex[, .(n_in_outcome = .N), by = gene], by = 'gene', all.x = TRUE)
  qc <- merge(qc, mr_result[, .(gene, n_final = nsnp, status, error)], by = 'gene', all.x = TRUE)
  fwrite(qc, file.path(out_dir, paste0('qc_', trait, '.csv')))
  sm <- mr_result[, .(trait = trait[1], branch = branch[1], tested_genes = sum(status == 'ok'),
                      significant_genes = sum(FDR < .05, na.rm = TRUE), instrument_records = sum(nsnp, na.rm = TRUE),
                      raw_conflicting_duplicate_snps = length(dup), invalid_outcome_rows = nrow(invalid),
                      outcome_has_real_eaf = !missing_eaf)]
  summaries[[length(summaries) + 1L]] <- sm
  fwrite(rbindlist(summaries), file.path(out_dir, 'summary.csv'))
  fwrite(rbindlist(checks), file.path(out_dir, 'harmonization_validation.csv'))
}
writeLines(capture.output(sessionInfo()), file.path(out_dir, 'sessionInfo.txt'))
