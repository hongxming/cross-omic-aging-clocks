rm(list = ls())
suppressPackageStartupMessages({ library(data.table) })

twas_dir  <- "twas"
res_dir   <- file.path(twas_dir, "res")
out_dir   <- file.path(twas_dir, "res_summary")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

gtf_local <- file.path(twas_dir, "gencode.v26.annotation.gtf.gz")
gtf_url   <- "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_26/gencode.v26.annotation.gtf.gz"

tissues <- c(
  "Adipose_Subcutaneous",
  "Adipose_Visceral_Omentum",
  "Colon_Transverse",
  "Small_Intestine_Terminal_Ileum",
  "Brain_Hypothalamus",
  "Pituitary",
  "Adrenal_Gland",
  "Thyroid",
  "Pancreas",
  "Kidney_Cortex",
  "Liver",
  "Muscle_Skeletal",
  "Whole_Blood",
  "Artery_Aorta",
  "Artery_Coronary",
  "Heart_Atrial_Appendage",
  "Brain_Cortex",
  "Lung",
  "Spleen"
)
phenos <- c("hannum", "grimage", "phenoage", "proteome",
            "digestive", "endocrine", "hepatic", "immune", "metabolic")

if (!file.exists(gtf_local)) {
  download.file(gtf_url, gtf_local, mode = "wb")
}

gtf <- fread(
  cmd = sprintf("gzip -dc %s | awk -F'\\t' '$3==\"gene\"'", gtf_local),
  sep = "\t", header = FALSE, showProgress = FALSE
)
attrs        <- gtf$V9
gene_id_full <- sub('.*gene_id "([^"]+)".*',   '\\1', attrs)
gene_name    <- sub('.*gene_name "([^"]+)".*', '\\1', attrs)
ensg_nover   <- sub("\\..*$", "", gene_id_full)
mapping <- unique(data.table(ensg = ensg_nover, name = gene_name), by = "ensg")
lookup  <- setNames(mapping$name, mapping$ensg)

process_one <- function(pheno, tissue) {
  in_dir <- file.path(res_dir, pheno, tissue)
  if (!dir.exists(in_dir)) return(NULL)

  parts <- list(); n_chr_ok <- 0L
  for (chr in 1:22) {
    f <- file.path(in_dir, sprintf("chr%d.dat", chr))
    if (!file.exists(f) || file.info(f)$size == 0) next
    d <- tryCatch(fread(f, sep = "\t", showProgress = FALSE),
                  error = function(e) NULL)
    if (is.null(d) || nrow(d) == 0) next
    parts[[length(parts) + 1L]] <- d
    n_chr_ok <- n_chr_ok + 1L
  }
  if (length(parts) == 0) return(NULL)
  all <- rbindlist(parts, fill = TRUE)
  if (!"TWAS.P" %in% colnames(all)) return(NULL)

  n_raw  <- nrow(all)
  all    <- all[!is.na(TWAS.P)]
  n_kept <- nrow(all)
  if (n_kept == 0) return(NULL)

  # Adjust across genes within each clock and tissue.
  all[, TWAS.FDR := p.adjust(TWAS.P, method = "BH")]
  ensg_v <- sub("\\..*$", "", all$ID)
  all[, GENE_NAME := lookup[ensg_v]]
  all[GENE_NAME == "", GENE_NAME := NA]

  cols   <- colnames(all)
  id_pos <- which(cols == "ID")
  before <- cols[1:id_pos]
  after  <- setdiff(cols[(id_pos + 1L):length(cols)], "GENE_NAME")
  setcolorder(all, c(before, "GENE_NAME", after))
  setorder(all, TWAS.P)

  out_file <- file.path(out_dir, sprintf("TWAS_%s_%s.csv", pheno, tissue))
  fwrite(all, out_file)

  list(
    pheno = pheno, tissue = tissue, chrs = n_chr_ok,
    n_raw = n_raw, n_kept = n_kept, n_dropped = n_raw - n_kept,
    n_named = sum(!is.na(all$GENE_NAME)),
    name_rate = round(100 * sum(!is.na(all$GENE_NAME)) / n_kept, 2),
    n_fdr_05 = sum(all$TWAS.FDR < 0.05, na.rm = TRUE),
    out_file = out_file
  )
}

summary_list <- list()
for (pheno in phenos) {
  for (tissue in tissues) {
    info <- process_one(pheno, tissue)
    if (!is.null(info)) summary_list[[length(summary_list) + 1L]] <- info
  }
}

sm <- rbindlist(lapply(summary_list, as.data.table), fill = TRUE)
if (nrow(sm) > 0) {
  setcolorder(sm, c("pheno", "tissue", "chrs", "n_raw", "n_kept", "n_dropped",
                    "n_named", "name_rate", "n_fdr_05", "out_file"))
  fwrite(sm, file.path(out_dir, "TWAS_summary_overview.csv"))
}
