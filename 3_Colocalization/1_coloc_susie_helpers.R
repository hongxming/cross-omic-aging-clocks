get_plink <- function() {
  p <- unname(Sys.which('plink'))
  if (!nzchar(p) && requireNamespace('plinkbinr', quietly = TRUE)) p <- plinkbinr::get_plink_exe()
  p
}

read_placo_significant <- function(path, cutoff = 5e-8) {
  con <- if (grepl('[.]gz$', path)) gzfile(path, 'rt') else file(path, 'rt')
  header <- readLines(con, n = 1L, warn = FALSE); close(con)
  cols <- strsplit(header, '\t', fixed = TRUE)[[1]]
  need <- c('SNP', 'chr', 'pos', 'p_placo_plus')
  awk <- unname(Sys.which('awk'))
  col <- match('p_placo_plus', cols)

  program <- sprintf('NR==1 || ($%d ~ /^[0-9.]+([eE][-+]?[0-9]+)?$/ && ($%d+0)<%.17g)', col, col, cutoff)
  filter <- paste(shQuote(awk), '-F', shQuote('\t'), shQuote(program))
  cmd <- if (grepl('[.]gz$', path)) paste('gzip -dc', shQuote(path), '|', filter) else paste(filter, shQuote(path))
  d <- data.table::fread(cmd = cmd, select = need, showProgress = FALSE)
  d[, `:=`(chr = sub('^chr', '', as.character(chr)), pos = as.numeric(pos), p_placo_plus = as.numeric(p_placo_plus))]
  d[chr %in% as.character(1:22) & is.finite(pos) & is.finite(p_placo_plus) & p_placo_plus >= 0 & p_placo_plus < cutoff]
}

read_reference_bim <- function(prefix) {
  b <- data.table::fread(paste0(prefix, '.bim'), header = FALSE,
      col.names = c('ref_chr', 'SNP', 'cm', 'ref_pos', 'ref_a1', 'ref_a2'), showProgress = FALSE)
  b[, `:=`(ref_chr = sub('^chr', '', as.character(ref_chr)), ref_a1 = toupper(ref_a1), ref_a2 = toupper(ref_a2))]
  repeated <- b[, .N, by = SNP][N > 1L, SNP]
  b <- b[!SNP %in% repeated & ref_chr %in% as.character(1:22)]
  data.table::setkey(b, SNP)
  b
}

run_plink_checked <- function(plink, args, prefix) {
  msg <- suppressWarnings(system2(plink, shQuote(args), stdout = TRUE, stderr = TRUE))
  rc <- attr(msg, 'status')
  if (!is.null(rc) && rc != 0L) stop('PLINK failed: ', paste(tail(msg, 5), collapse = ' | '),
                                '; see log prefix ', prefix)
  invisible(msg)
}

# Orient both effects to the allele counted in the LD reference.
prepare_region_ld <- function(dat, reference, bfile, plink, min_snp, max_snp,
                              work_dir, log_dir, gene_index, threads, memory_mb) {
  d <- data.table::as.data.table(dat)
  n_before_reference <- nrow(d)
  z <- merge(d, reference, by = 'SNP', all = FALSE, sort = FALSE)
  z <- z[as.character(chr) == ref_chr & as.numeric(pos) == ref_pos]
  if (nrow(z) < min_snp) stop('Fewer than ', min_snp, ' coordinate-matched SNPs in the LD reference')
  if (data.table::uniqueN(z$ref_chr) != 1L) stop('The gene region spans multiple chromosomes')
  comp <- function(a) chartr('ACGT', 'TGCA', a)
  a <- z$effect_allele.exposure; b <- z$other_allele.exposure
  same <- a == z$ref_a1 & b == z$ref_a2
  swap <- a == z$ref_a2 & b == z$ref_a1
  samec <- comp(a) == z$ref_a1 & comp(b) == z$ref_a2
  swapc <- comp(a) == z$ref_a2 & comp(b) == z$ref_a1
  compatible <- same | swap | samec | swapc
  z <- z[compatible]
  flip <- (swap | swapc)[compatible]
  z[flip, `:=`(beta.exposure = -beta.exposure, beta.outcome = -beta.outcome,
              eaf.exposure = 1-eaf.exposure, eaf.outcome = 1-eaf.outcome)]
  if (nrow(z) < min_snp) stop('Too few allele-matched reference SNPs')
  if (nrow(z) > max_snp) stop('Region exceeds MAX_REGION_SNPS')
  dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
  td <- tempfile(sprintf('gene_%05d_', gene_index), tmpdir = work_dir)
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)
  extract <- file.path(td, 'snps.txt')
  data.table::fwrite(z[, .(SNP)], extract, col.names = FALSE, quote = FALSE)
  region <- file.path(td, 'region')
  keep_logs <- function() {
    for (f in list.files(td, pattern = '[.]log$', full.names = TRUE))
      file.copy(f, file.path(log_dir, paste0(sprintf('%05d_', gene_index), basename(f))), overwrite = TRUE)
  }
  on.exit(keep_logs(), add = TRUE, after = FALSE)
  run_plink_checked(plink, c('--bfile', bfile, '--extract', extract, '--chr', z$ref_chr[1],
      '--snps-only', 'just-acgt', '--mac', '1', '--keep-allele-order', '--make-bed',
      '--threads', as.character(threads), '--memory', as.character(memory_mb), '--out', region), region)
  rb <- data.table::fread(paste0(region, '.bim'), header = FALSE,
      col.names = c('rchr', 'SNP', 'cm', 'rpos', 'a1', 'a2'), showProgress = FALSE)
  if (nrow(rb) < min_snp) stop('Too few polymorphic SNPs after reference extraction')
  z <- z[match(rb$SNP, z$SNP)]
  if (anyNA(z$SNP) || any(z$ref_a1 != rb$a1 | z$ref_a2 != rb$a2)) stop('Reference allele order changed unexpectedly')
  ld_prefix <- file.path(td, 'ld')
  run_plink_checked(plink, c('--bfile', region, '--keep-allele-order', '--r', 'square', '--freq',
      '--threads', as.character(threads), '--memory', as.character(memory_mb), '--out', ld_prefix), ld_prefix)
  R <- as.matrix(data.table::fread(paste0(ld_prefix, '.ld'), header = FALSE, showProgress = FALSE))
  storage.mode(R) <- 'double'
  if (!identical(dim(R), c(nrow(z), nrow(z))) || any(!is.finite(R))) stop('Invalid LD matrix dimensions or nonfinite values')
  if (max(abs(R-t(R))) > 1e-5 || max(abs(diag(R)-1)) > 1e-4) stop('LD matrix is not a symmetric correlation matrix')
  dimnames(R) <- list(z$SNP, z$SNP)
  frq <- data.table::fread(paste0(ld_prefix, '.frq'), showProgress = FALSE)
  ref_freq <- frq$MAF[match(z$SNP, frq$SNP)]
  ref_maf <- pmin(ref_freq, 1-ref_freq)
  if (any(!is.finite(ref_maf) | ref_maf <= 0 | ref_maf > .5)) stop('Invalid reference minor allele frequencies')
  z[, reference_maf := ref_maf]
  list(data = z, LD = R, n_before_reference = n_before_reference,
       reference_retention = nrow(z)/n_before_reference)
}

fit_susie_signals <- function(d, L, max_L, maxit, coverage, min_abs_corr) {
  run <- function(l, iterations) coloc::runsusie(d, L = l, maxit = iterations,
       repeat_until_convergence = FALSE, coverage = coverage, min_abs_corr = min_abs_corr,
       estimate_residual_variance = FALSE)
  s <- tryCatch(run(L, maxit), error = function(e) {
    if (grepl('did not converge', conditionMessage(e), fixed = TRUE)) run(L, maxit*2L) else stop(e)
  })
  count <- function(x) if (is.null(x$sets$cs)) 0L else length(x$sets$cs)
  if (count(s) >= L && L < max_L) s <- run(max_L, maxit*2L)
  if (!isTRUE(s$converged)) stop('SuSiE did not converge')
  if (count(s) >= max_L) stop('SuSiE signal limit reached')
  list(fit = s, n_cs = count(s))
}

posterior_values <- function(s) {
  vapply(0:4, function(k) {
    opts <- c(paste0('PP.H', k, '.abf'), paste0('PP.H', k))
    key <- opts[opts %in% names(s)][1]
    if (is.na(key)) NA_real_ else as.numeric(s[[key]])
  }, numeric(1))
}

# Use signal-pair colocalization for multiple credible sets.
choose_colocalization <- function(d1, d2, p1, p2, p12, L, max_L, maxit, coverage, min_abs_corr) {
  abf <- coloc::coloc.abf(d1, d2, p1 = p1, p2 = p2, p12 = p12)
  result <- list(abf = abf, selected = NULL, method = NA_character_, scope = NA_character_,
                 n_cs_eqtl = NA_integer_, n_cs_gwas = NA_integer_, pairs = NULL,
                 hit1 = NA_character_, hit2 = NA_character_, status = 'pending', error = '', warnings = '')
  warnings_seen <- character()
  ans <- tryCatch(withCallingHandlers({
    sx <- fit_susie_signals(d1, L, max_L, maxit, coverage, min_abs_corr)
    sy <- fit_susie_signals(d2, L, max_L, maxit, coverage, min_abs_corr)
    result$n_cs_eqtl <- sx$n_cs; result$n_cs_gwas <- sy$n_cs
    if (sx$n_cs == 0L || sy$n_cs == 0L) {
      result$status <- 'no_credible_set'; result$error <- 'At least one trait has zero credible sets; signal count/shared status unresolved'
    } else if (sx$n_cs == 1L && sy$n_cs == 1L) {
      result$selected <- posterior_values(abf$summary)
      result$method <- 'coloc.abf_single_detected'; result$scope <- 'regional_ABF'
      result$status <- 'ok'
    } else {
      sc <- coloc::coloc.susie(sx$fit, sy$fit, p1 = p1, p2 = p2, p12 = p12)
      if (is.null(sc$summary) || !nrow(sc$summary)) stop('SuSiE colocalization returned no signal pairs')
      pairs <- data.table::as.data.table(sc$summary)
      if (!'PP.H4.abf' %in% names(pairs) || !any(is.finite(pairs$PP.H4.abf))) stop('No finite signal-pair PP.H4')
      j <- which.max(pairs$PP.H4.abf)
      result$pairs <- pairs
      result$selected <- posterior_values(as.list(pairs[j]))
      result$method <- 'coloc.susie_multi_detected'; result$scope <- 'best_signal_pair'
      result$hit1 <- as.character(pairs$hit1[j]); result$hit2 <- as.character(pairs$hit2[j])
      result$status <- 'ok'
    }
    result
  }, warning = function(w) {warnings_seen <<- c(warnings_seen, conditionMessage(w)); invokeRestart('muffleWarning')}),
  error = function(e) {result$status <- 'susie_failed'; result$error <- conditionMessage(e); result})
  ans$warnings <- paste(unique(warnings_seen), collapse = ' | ')
  ans
}
