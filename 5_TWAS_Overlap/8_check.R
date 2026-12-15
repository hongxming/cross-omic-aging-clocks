rm(list = ls())
suppressPackageStartupMessages(library(data.table))

RES_DIR    <- "./twas/res_summary"
SIG_COL    <- "TWAS.FDR"
SIG_CUTOFF <- 0.05

phenos <- c("hannum", "grimage", "phenoage", "proteome",
            "digestive", "endocrine", "hepatic", "immune", "metabolic")
cat_map <- c(
  hannum = "epigenetic", grimage = "epigenetic", phenoage = "epigenetic",
  proteome = "proteomic",
  digestive = "metabolomic", endocrine = "metabolomic", hepatic = "metabolomic",
  immune = "metabolomic", metabolic = "metabolomic"
)

files <- list.files(RES_DIR, pattern = "^TWAS_.*\\.csv$", full.names = TRUE)
files <- files[!grepl("summary_overview", files)]

parse_one <- function(f) {
  core <- sub("\\.csv$", "", sub("^TWAS_", "", basename(f)))
  ph <- phenos[vapply(phenos, function(p) startsWith(core, paste0(p, "_")), logical(1))]
  if (length(ph) != 1) return(NULL)
  tis <- sub(paste0("^", ph, "_"), "", core)
  d <- fread(f)
  if (!"TWAS.P" %in% names(d)) return(NULL)
  if (!(SIG_COL %in% names(d)))
    d[, (SIG_COL) := p.adjust(as.numeric(TWAS.P), "BH")]
  d <- d[!is.na(get(SIG_COL)) & as.numeric(get(SIG_COL)) < SIG_CUTOFF]
  if (nrow(d) == 0) return(NULL)
  ensg  <- sub("\\..*$", "", d$ID)
  gname <- as.character(d$GENE_NAME)
  miss  <- is.na(gname) | gname == ""
  gname[miss] <- ensg[miss]
  data.table(
    gene = gname, ensg = ensg, chr = d$CHR,
    pheno = ph, tissue = tis, category = cat_map[[ph]],
    twas_z = as.numeric(d$TWAS.Z), twas_p = as.numeric(d$TWAS.P),
    twas_fdr = as.numeric(d[[SIG_COL]])
  )
}

long <- rbindlist(lapply(files, parse_one), fill = TRUE)
fwrite(long[order(category, gene, tissue)],
       file.path(RES_DIR, "overlap_all_sig_long.csv"))

# Count each Ensembl gene once across tissues.
genes_dt <- long[, .(gene = gene[1], chr = chr[1]), by = ensg]

cat_presence <- function(cn) {
  sub <- long[category == cn]
  if (nrow(sub) == 0) return(data.table(ensg = character(0), detail = character(0)))
  sub[, .(detail = paste(sort(unique(paste0(pheno, "@", tissue))), collapse = ";")),
      by = ensg]
}
epi <- cat_presence("epigenetic"); prot <- cat_presence("proteomic"); metab <- cat_presence("metabolomic")

gl <- copy(genes_dt)
gl[, `:=`(
  epigenetic_any  = as.integer(ensg %in% epi$ensg),
  proteomic       = as.integer(ensg %in% prot$ensg),
  metabolomic_any = as.integer(ensg %in% metab$ensg)
)]
gl[, n_category := epigenetic_any + proteomic + metabolomic_any]
gl <- merge(gl, epi[,  .(ensg, epi_detail   = detail)], by = "ensg", all.x = TRUE)
gl <- merge(gl, prot[, .(ensg, prot_detail  = detail)], by = "ensg", all.x = TRUE)
gl <- merge(gl, metab[, .(ensg, metab_detail = detail)], by = "ensg", all.x = TRUE)
setcolorder(gl, c("ensg", "gene", "chr", "epigenetic_any", "proteomic",
                  "metabolomic_any", "n_category", "epi_detail", "prot_detail", "metab_detail"))
setorder(gl, -n_category, gene)

fwrite(gl,                     file.path(RES_DIR, "overlap_gene_level.csv"))
fwrite(gl[n_category >= 2],    file.path(RES_DIR, "overlap_gene_level_crossomics.csv"))

# For tissue-specific overlap, both gene and tissue must match.
gt <- long[, .(
  epigenetic_any  = as.integer(any(category == "epigenetic")),
  proteomic       = as.integer(any(category == "proteomic")),
  metabolomic_any = as.integer(any(category == "metabolomic")),
  clocks          = paste(sort(unique(pheno)), collapse = ";")
), by = .(ensg, gene, chr, tissue)]
gt[, n_category := epigenetic_any + proteomic + metabolomic_any]
setcolorder(gt, c("ensg", "gene", "chr", "tissue", "epigenetic_any", "proteomic",
                  "metabolomic_any", "n_category", "clocks"))
setorder(gt, -n_category, gene, tissue)

fwrite(gt,                  file.path(RES_DIR, "overlap_gene_tissue_level.csv"))
fwrite(gt[n_category >= 2], file.path(RES_DIR, "overlap_gene_tissue_level_crossomics.csv"))

overlap <- function(d) {
  with(d, c(total = nrow(d), shared = sum(n_category >= 2), all_three = sum(n_category == 3),
            DNAm_protein = sum(epigenetic_any == 1 & proteomic == 1),
            DNAm_metabolite = sum(epigenetic_any == 1 & metabolomic_any == 1),
            protein_metabolite = sum(proteomic == 1 & metabolomic_any == 1)))
}
print(rbind(gene = overlap(gl), gene_tissue = overlap(gt)))
print(uniqueN(gt[n_category >= 2, ensg]))
print(all(gt[n_category >= 2, ensg] %in% gl[n_category >= 2, ensg]))
