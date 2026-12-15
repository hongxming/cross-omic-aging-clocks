# Compare gene sets across omics before and after colocalization.
library(openxlsx)
genes <- function(number, suffix) {
  path <- file.path("pre_table", sprintf("Supplementary_Table_%d_%s.xlsx", number, suffix))
  x <- read.xlsx(path, startRow = 2)
  unique(x$Gene[!is.na(x$Gene) & x$Gene != ""])
}
emrgene_clock <- genes(7, "MR")
emrgene_prote <- genes(8, "MR")
emrgene_meta <- genes(9, "MR")
print(lengths(list(DNA_methylation = emrgene_clock, proteomic = emrgene_prote, metabolomic = emrgene_meta)))
sum(emrgene_clock %in% emrgene_prote)
sum(emrgene_clock %in% emrgene_meta)
sum(emrgene_prote %in% emrgene_meta)
emrgene_clock[which(emrgene_clock %in% emrgene_meta)]
emrgene_prote[which(emrgene_prote %in% emrgene_meta)]

coloc_gene_clock <- genes(10, "eqtl_coloc")
coloc_gene_prote <- genes(11, "eqtl_coloc")
coloc_gene_meta <- genes(12, "eqtl_coloc")
print(lengths(list(DNA_methylation = coloc_gene_clock, proteomic = coloc_gene_prote, metabolomic = coloc_gene_meta)))
sum(coloc_gene_clock %in% coloc_gene_prote)
sum(coloc_gene_clock %in% coloc_gene_meta)
sum(coloc_gene_prote %in% coloc_gene_meta)
coloc_gene_clock[which(coloc_gene_clock %in% coloc_gene_meta)]
coloc_gene_prote[which(coloc_gene_prote %in% coloc_gene_meta)]
