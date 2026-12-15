suppressPackageStartupMessages(library(data.table))

r2_config <- function() {
  list(
    data_dir = 'data',
    coloc_dir = 'placo/res/susie',
    bfile = 'data/1kg.v3/EUR',
    out_dir = 'placo/res/susie/r2'
  )
}

normalize_rsid <- function(x) {
  x <- trimws(as.character(x))
  core <- sub('^(rs)+', '', x, ignore.case = TRUE)
  ok <- !is.na(core) & grepl('^[0-9]+$', core)
  x[ok] <- paste0('rs', core[ok]); x
}
signed_r_bsen <- function(beta, se, n) {
  ans <- rep(NA_real_, length(beta))
  ok <- is.finite(beta) & is.finite(se) & se > 0 & is.finite(n) & n > 2

  b <- beta[ok]; s <- se[ok]; nn <- n[ok]
  ans[ok] <- ifelse(b == 0, 0, sign(b)/sqrt(1+(nn-2)*(s/b)^2))
  ans
}
# Joint R² uses the signed LD matrix of unique lead SNPs.
joint_tag_r2 <- function(r, R, chr = NULL) {
  if (!length(r) || any(!is.finite(r))) stop('Missing signed SNP-phenotype correlations')
  if (!identical(dim(R), c(length(r), length(r))) || any(!is.finite(R))) stop('Invalid tag-SNP LD matrix')
  if (max(abs(R-t(R))) > 1e-5 || max(abs(diag(R)-1)) > 1e-4) stop('Invalid tag-SNP LD correlation matrix')
  if (!is.null(chr)) R[outer(as.character(chr), as.character(chr), '!=')] <- 0
  R <- (R+t(R))/2
  ev <- eigen(R, symmetric = TRUE, only.values = TRUE)$values
  if (min(ev) <= 1e-6) stop('Ill-conditioned lead SNP LD matrix')
  value <- as.numeric(crossprod(r, solve(R, r)))
  if (!is.finite(value) || value < -1e-10 || value > 1+1e-8)
    stop('Invalid joint R2')
  list(R2 = max(0, min(1, value)), min_eigenvalue = min(ev), condition_number = max(ev)/min(ev))
}

clock_sources <- function(data_dir) {
  traits <- c('hannum', 'grimage', 'phenoage', 'proteome', 'digestive', 'endocrine', 'hepatic', 'immune', 'metabolic')
  files <- c('GCST90014289_buildGRCh37.tsv.gz', 'GCST90014288_buildGRCh37.tsv.gz',
             'GCST90014292_buildGRCh37.tsv.gz', 'Morseburg2025_Proteo_age_accel_summary_statistics.gz',
             paste0(c('Digestive', 'Endocrine', 'Hepatic', 'Immune', 'Metabolic'), '_fastGWA_EUR_noAF1.txt'))
  out <- vector('list', length(traits)); names(out) <- traits
  for (i in seq_along(traits)) {
    paths <- c(file.path(data_dir, files[i]), file.path(data_dir, '5-MetBAG_EUR_NC', files[i]))
    paths <- unique(c(paths, paste0(paths, '.gz')))
    available <- paths[file.exists(paths)]

    out[[i]] <- list(path = if (length(available)) available[1] else NA_character_,
                    expected = paths, schema = if (i <= 3) 'epigenetic' else if (i == 4) 'proteome' else 'metabolomic')
  }
  out
}

read_clock_tags <- function(spec, snps) {
  path <- spec$path
  con <- if (grepl('[.]gz$', path)) gzfile(path, 'rt') else file(path, 'rt')
  header <- readLines(con, n = 1, warn = FALSE); close(con)
  cols <- strsplit(sub('^\ufeff', '', header), '\t', fixed = TRUE)[[1]]
  mapping <- switch(spec$schema,
    epigenetic = c(SNP = 'variant_id', chr = 'chromosome', pos = 'base_pair_location', ea = 'A1', oa = 'A2', beta = 'Effect', se = 'SE', p = 'p_value', N = 'N'),
    proteome = c(SNP = 'SNP', chr = 'CHR', pos = 'BP', ea = 'ALLELE1', oa = 'ALLELE0', beta = 'BETA', se = 'SE', p = 'P_BOLT_LMM'),
    metabolomic = c(SNP = 'SNP', chr = 'CHR', pos = 'POS', ea = 'A1', oa = 'A2', beta = 'BETA', se = 'SE', p = 'P', N = 'N'))
  awk <- unname(Sys.which('awk'))
  gf <- tempfile('r2_tags_'); on.exit(unlink(gf), add = TRUE); writeLines(snps, gf)
  program <- sprintf('NR==FNR {sub(/\r$/, ""); keep[$1]=1; next} {sub(/\r$/, ""); id=tolower($%d); sub(/^(rs)+/, "rs", id)} FNR==1 || (id in keep)', match(mapping[['SNP']], cols))
  filter <- paste(shQuote(awk), '-F', shQuote('\t'), shQuote(program), shQuote(gf))
  cmd <- if (grepl('[.]gz$', path)) paste('gzip -dc', shQuote(path), '|', filter, '-') else paste(filter, shQuote(path))
  d <- fread(cmd = cmd, select = unname(mapping), showProgress = FALSE)
  setnames(d, unname(mapping), names(mapping))
  if (spec$schema == 'proteome') {
    # Effective GWAS sample size for the proteomic clock.
    d[, `:=`(N = 44351, N_source = 'published_GWAS_effective_N_44351')]
  } else d[, N_source := 'original_GWAS_per_SNP_N']
  d[, `:=`(SNP = normalize_rsid(SNP), chr = sub('^chr', '', as.character(chr)),
           ea = toupper(ea), oa = toupper(oa))]
  for (col in c('pos', 'beta', 'se', 'p', 'N')) set(d, j = col, value = suppressWarnings(as.numeric(d[[col]])))
  d <- unique(d)
  duplicate_ids <- d[, .N, by = SNP][N > 1L, SNP]

  d <- d[!SNP %in% duplicate_ids]
  d <- merge(data.table(SNP = snps), d, by = 'SNP', all.x = TRUE, sort = FALSE)
  d[, r := signed_r_bsen(beta, se, N)]
  d[, R2 := r^2]
  d[, gwas_status := fifelse(SNP %in% duplicate_ids, 'conflicting_duplicate_GWAS_SNP',
                 fifelse(!is.finite(beta) | !is.finite(se) | se <= 0, 'missing_or_invalid_GWAS_effect',
                 fifelse(!is.finite(N) | N <= 2, 'missing_or_invalid_original_N', 'ok')))]
  d[, gwas_file := normalizePath(path, mustWork = TRUE)]
  d
}

read_coloc_loci <- function(folder) {
  pairs <- c(paste(c('hannum', 'grimage', 'phenoage'), 'proteome', sep = '_'),
    as.vector(outer(c('hannum', 'grimage', 'phenoage'), c('digestive', 'endocrine', 'hepatic', 'immune', 'metabolic'), paste, sep = '_')),
    paste('proteome', c('digestive', 'endocrine', 'hepatic', 'immune', 'metabolic'), sep = '_'))
  paths <- file.path(folder, paste0('coloc_summary_', pairs, '_susie.tsv'))
  all <- rbindlist(lapply(seq_along(paths), function(i) {
    d <- fread(paths[i], showProgress = FALSE)
    if (anyDuplicated(d$locus_id)) stop('Duplicate locus_id in ', paths[i])
    clocks <- strsplit(pairs[i], '_', fixed = TRUE)[[1]]
    d[, `:=`(pair = pairs[i], trait1 = clocks[1], trait2 = clocks[2], chr = as.character(chr),
            lead_SNP = normalize_rsid(lead_SNP), coloc_file = normalizePath(paths[i], mustWork = TRUE))]
    d
  }), fill = TRUE)
  if (any(all$status == 'pending')) stop('Incomplete colocalization results')
  list(data = all, pairs = pairs)
}

get_tag_ld <- function(snps, bfile, plink, work_dir) {
  dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile('plink_r2_', tmpdir = work_dir); dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  f <- file.path(tmp, 'tags.txt'); writeLines(snps, f)
  prefix <- file.path(tmp, 'tags'); ldprefix <- file.path(tmp, 'ld')
  run <- function(args, logname) {
    messages <- suppressWarnings(system2(plink, shQuote(args), stdout = TRUE, stderr = TRUE))
    code <- attr(messages, 'status')
    if (file.exists(paste0(logname, '.log')))
      file.copy(paste0(logname, '.log'), file.path(work_dir, paste0(basename(logname), '.log')), overwrite = TRUE)
    if (!is.null(code) && code != 0) stop('PLINK failed: ', paste(tail(messages, 6), collapse = ' | '))
  }
  run(c('--bfile', bfile, '--extract', f, '--snps-only', 'just-acgt', '--mac', '1', '--keep-allele-order',
        '--make-bed', '--threads', '4', '--memory', '2000', '--out', prefix), prefix)
  bim <- fread(paste0(prefix, '.bim'), header = FALSE, col.names = c('ref_chr', 'SNP', 'cm', 'ref_pos', 'ref_a1', 'ref_a2'))
  if (!nrow(bim) || anyDuplicated(bim$SNP)) stop('No unique polymorphic tag SNPs in the reference')
  bim[, `:=`(ref_chr = as.character(ref_chr), ref_a1 = toupper(ref_a1), ref_a2 = toupper(ref_a2))]
  run(c('--bfile', prefix, '--keep-allele-order', '--r', 'square', '--threads', '4', '--memory', '2000', '--out', ldprefix), ldprefix)
  R <- as.matrix(fread(paste0(ldprefix, '.ld'), header = FALSE)); storage.mode(R) <- 'double'
  if (!identical(dim(R), c(nrow(bim), nrow(bim))) || any(!is.finite(R))) stop('Invalid LD matrix')
  dimnames(R) <- list(bim$SNP, bim$SNP)
  list(bim = bim, R = R)
}

align_tags <- function(gwas, bim) {
  d <- merge(gwas, bim, by = 'SNP', all.x = TRUE, sort = FALSE)
  comp <- function(x) chartr('ACGT', 'TGCA', x)
  same <- d$ea == d$ref_a1 & d$oa == d$ref_a2
  swap <- d$ea == d$ref_a2 & d$oa == d$ref_a1
  samec <- comp(d$ea) == d$ref_a1 & comp(d$oa) == d$ref_a2
  swapc <- comp(d$ea) == d$ref_a2 & comp(d$oa) == d$ref_a1
  compatible <- (same | swap | samec | swapc); compatible[is.na(compatible)] <- FALSE
  palindrome <- paste0(d$ea, d$oa) %in% c('AT', 'TA', 'CG', 'GC')
  d[, ld_status := 'ok']
  d[!compatible, ld_status := 'reference_allele_mismatch']
  d[palindrome, ld_status := 'palindromic_tag_not_used_in_multi_SNP_R2']
  d[is.na(ref_chr), ld_status := 'tag_missing_from_LD_reference']
  d[!is.na(ref_chr) & (chr != ref_chr | pos != ref_pos), ld_status := 'GWAS_reference_coordinate_mismatch']
  flip <- swap | swapc; flip[is.na(flip)] <- FALSE
  d[, r_ref := r*ifelse(flip, -1, 1)]
  d
}

run_placo_r2 <- function(config, thresholds = c(0.8, 0.75)) {
  setDTthreads(2L)
  coloc <- read_coloc_loci(config$coloc_dir); all_loci <- coloc$data
  positive <- all_loci[status == 'ok' & is.finite(PP_H4) & PP_H4 > min(thresholds)]
  sources <- clock_sources(config$data_dir)
  required_traits <- sort(unique(c(positive$trait1, positive$trait2)))
  plink <- unname(Sys.which('plink'))
  if (!nzchar(plink) && requireNamespace('plinkbinr', quietly = TRUE)) plink <- plinkbinr::get_plink_exe()
  dir.create(config$out_dir, recursive = TRUE, showWarnings = FALSE)
  ld <- get_tag_ld(unique(positive$lead_SNP), config$bfile, plink, file.path(config$out_dir, 'plink_logs'))
  tag_data <- rbindlist(lapply(required_traits, function(trait) {
    snps <- unique(positive[trait1 == trait | trait2 == trait, lead_SNP])
    d <- read_clock_tags(sources[[trait]], snps)
    d <- align_tags(d, ld$bim); d[, clock := trait]; d
  }), fill = TRUE)
  fwrite(tag_data, file.path(config$out_dir, 'placo_coloc_r2_tag_details.csv'))
  per_locus <- list(); summaries <- list(); counter <- 0L; scounter <- 0L
  for (cut in thresholds) {
    supported <- positive[PP_H4 > cut]
    for (pair_tag in coloc$pairs) {
      current <- supported[pair == pair_tag]
      scope <- all_loci[pair == pair_tag]
      for (trait in unique(c(scope$trait1, scope$trait2))) {
        d <- merge(current[, .(pair, locus_id, chr, lead_SNP, lead_pos, lead_p_placo, region_start, region_end, PP_H4, method, coloc_file)],
                   tag_data[clock == trait], by.x = 'lead_SNP', by.y = 'SNP', all.x = TRUE, suffixes = c('_locus', '_gwas'))
        if (nrow(d)) {
          d[, `:=`(clock = trait, PP4_threshold = cut, R2_percent = 100*R2, R2_scope = 'PLACO_lead_SNP_tag')]
          d[is.na(gwas_status), gwas_status := 'tag_not_extracted']
          mismatch <- !is.na(d$chr_gwas) & (d$chr_gwas != d$chr_locus | d$pos != d$lead_pos)
          d[mismatch, `:=`(gwas_status = 'GWAS_locus_coordinate_mismatch', r = NA_real_, r_ref = NA_real_, R2 = NA_real_, R2_percent = NA_real_)]
          counter <- counter+1L; per_locus[[counter]] <- d
        }
        unique_tags <- unique(d, by = 'lead_SNP')
        k <- nrow(unique_tags)
        row <- data.table(pair = pair_tag, clock = trait, PP4_threshold = cut, n_candidate_loci = nrow(scope),
          n_coloc_evaluable = sum(scope$status == 'ok'), n_no_credible_set = sum(scope$status == 'no_credible_set'),
          n_coloc_fit_failed = sum(scope$status == 'susie_failed'), n_coloc_positive_loci = nrow(current), n_unique_lead_tags = k,
          n_tags_with_valid_GWAS = if (k) sum(unique_tags$gwas_status == 'ok') else 0L,
          n_tags_with_valid_LD = if (k) sum(unique_tags$ld_status == 'ok', na.rm = TRUE) else 0L,
          LD_adjusted_tag_R2 = NA_real_, LD_adjusted_tag_R2_percent = NA_real_,
          min_LD_eigenvalue = NA_real_, LD_condition_number = NA_real_, status = 'no_supported_colocalized_loci', reason = '')
        if (k) {
          tryCatch({
            if (any(unique_tags$gwas_status != 'ok')) stop('Incomplete GWAS/N coverage; see tag details')
            if (k == 1L) {
              value <- unique_tags$R2[1]
              row[, `:=`(LD_adjusted_tag_R2 = value, LD_adjusted_tag_R2_percent = 100*value,
                        min_LD_eigenvalue = 1, LD_condition_number = 1, status = 'ok_single_lead_tag')]
            } else {
              if (any(unique_tags$ld_status != 'ok' | is.na(unique_tags$ld_status))) stop('Incomplete/ambiguous LD alignment; see tag details')
              R <- ld$R[unique_tags$lead_SNP, unique_tags$lead_SNP, drop = FALSE]
              fit <- joint_tag_r2(unique_tags$r_ref, R, unique_tags$chr_gwas)
              row[, `:=`(LD_adjusted_tag_R2 = fit$R2, LD_adjusted_tag_R2_percent = 100*fit$R2,
                        min_LD_eigenvalue = fit$min_eigenvalue, LD_condition_number = fit$condition_number, status = 'ok_LD_adjusted')]
            }
          }, error = function(e) row[, `:=`(status = 'not_estimable', reason = conditionMessage(e))])
        }
        scounter <- scounter+1L; summaries[[scounter]] <- row
      }
    }
  }
  locus_table <- rbindlist(per_locus, fill = TRUE)
  summary_table <- rbindlist(summaries, fill = TRUE)
  fwrite(locus_table, file.path(config$out_dir, 'placo_coloc_r2_by_locus.csv'))
  fwrite(summary_table, file.path(config$out_dir, 'placo_coloc_r2_by_pair.csv'))
  writeLines(c(
    'R2 scope: approximate phenotype variance tagged by PLACO lead SNPs at supported colocalized loci.',
    'These are representative-tag estimates, NOT total regional SNP heritability or variance explained by all shared causal signals.',
    'Primary PP.H4 threshold: >0.8; comparison threshold: >0.75. Only status=ok colocalization calls are included.',
    'For each SNP: r=sign(beta)*sqrt((beta/SE)^2 / ((beta/SE)^2+N-2)); R2=r^2.',
    'Use original per-SNP N for methylation/metabolomic clocks. Proteomic effective GWAS N=44351 (published Methods).',
    'Pair total: r_ref^T R_LD^(-1) r_ref for unique lead tags, after allele/coordinate matching. Interchromosomal LD is set to zero.',
    'No arbitrary inverse regularization or summing of correlated single-SNP R2. Unresolved inputs yield NA and a reason.',
    'For a single tag, LD orientation is irrelevant to R2; a valid GWAS/N estimate is sufficient.',
    'All values are on the phenotype-variance scale. Percent columns equal 100*R2, not a percentage of SNP heritability.',
    'Estimates use discovery summary statistics and may reflect winner\'s curse, varying N, covariate adjustment and mixed-model approximations.',
    paste('coloc_dir:', normalizePath(config$coloc_dir)), paste('data_dir:', normalizePath(config$data_dir)),
    paste('LD reference:', config$bfile),
    'Sources: https://mrcieu.github.io/TwoSampleMR/reference/get_r_from_bsen.html ; https://doi.org/10.1038/ng.2213 ; https://doi.org/10.1038/s41514-025-00205-4'
  ), file.path(config$out_dir, 'placo_coloc_r2_methods.txt'))
  writeLines(capture.output(sessionInfo()), file.path(config$out_dir, 'sessionInfo_placo_coloc_r2.txt'))
  print(summary_table[PP4_threshold == 0.8 & n_coloc_positive_loci > 0,
    .(pair, clock, n_coloc_positive_loci, n_unique_lead_tags, LD_adjusted_tag_R2_percent, status)])
  invisible(list(by_locus = locus_table, by_pair = summary_table, tags = tag_data))
}

if (sys.nframe() == 0L) {
  run_placo_r2(r2_config())
}
