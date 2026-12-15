rm(list = ls())
suppressPackageStartupMessages({ library(data.table) })

out_dir <- "twas/sumstats"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

in_dir <- "data"

gwas_files <- list(
  hannum    = file.path(in_dir, "hannum.tsv.gz"),
  grimage   = file.path(in_dir, "grimage.tsv.gz"),
  phenoage  = file.path(in_dir, "phenoage.tsv.gz"),
  proteome  = file.path(in_dir, "proteome.tsv.gz"),
  digestive = file.path(in_dir, "digestive_metab.tsv.gz"),
  endocrine = file.path(in_dir, "endocrine_metab.tsv.gz"),
  hepatic   = file.path(in_dir, "hepatic_metab.tsv.gz"),
  immune    = file.path(in_dir, "immune_metab.tsv.gz"),
  metabolic = file.path(in_dir, "metabolic_metab.tsv.gz")
)

# FUSION uses the signed Z score for allele A1.
munge_one <- function(infile, outfile) {
  if (!file.exists(infile)) return(invisible(NULL))
  g <- fread(infile, showProgress = FALSE)
  out <- g[, .(
    SNP = as.character(SNP),
    A1  = toupper(as.character(EA)),
    A2  = toupper(as.character(OA)),
    Z   = as.numeric(BETA) / as.numeric(SE)
  )]
  out <- out[grepl("^rs", SNP)]
  out <- out[A1 %in% c("A", "C", "G", "T") & A2 %in% c("A", "C", "G", "T")]
  out <- out[is.finite(Z)]
  out <- unique(out, by = "SNP")
  fwrite(out, outfile, sep = " ", quote = FALSE, na = "NA")
}

for (nm in names(gwas_files)) {
  munge_one(gwas_files[[nm]], file.path(out_dir, paste0(nm, ".sumstats")))
}
