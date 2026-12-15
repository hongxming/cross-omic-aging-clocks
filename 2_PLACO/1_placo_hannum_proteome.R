# Save stdout for each pair as data/placo_<pair>.log for Table 17.
rm(list = ls())

GWAS1_PATH <- "data/hannum.tsv.gz"
GWAS2_PATH <- "data/proteome.tsv.gz"
TAG        <- "hannum_proteome"
OUT_DIR    <- "placo/res"

library(data.table)
library(stringr)
library(dplyr)

load('data/placo.Rdata')
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

gwas1 <- fread(GWAS1_PATH)
gwas2 <- fread(GWAS2_PATH)

gwas1 <- subset(gwas1, select = c(SNP, EA, OA, EAF, BETA, SE, P, N))
setnames(gwas1, old = c("EA",  "OA",  "EAF",  "BETA",  "SE",  "P",  "N"),
                new = c("ea1", "oa1", "eaf1", "beta1", "se1", "p1", "n1"))
gwas1$p1 <- as.numeric(gwas1$p1)

setnames(gwas2, old = c("EA",  "OA",  "EAF",  "BETA",  "SE",  "P",  "N",  "CHR", "BP"),
                new = c("ea2", "oa2", "eaf2", "beta2", "se2", "p2", "n2", "chr", "pos"))
gwas2$p2 <- as.numeric(gwas2$p2)

gwas1 <- gwas1[!is.na(SNP) & SNP != ""]
gwas2 <- gwas2[!is.na(SNP) & SNP != ""]
gwas1 <- unique(gwas1, by = "SNP")
gwas2 <- unique(gwas2, by = "SNP")

merged <- merge(gwas1, gwas2, by = "SNP", suffixes = c(".t1", ".t2"))

merged <- merged %>%
  dplyr::mutate(
    SNP = str_extract(SNP, "rs\\d+"),
    ea1 = toupper(ea1), oa1 = toupper(oa1),
    ea2 = toupper(ea2), oa2 = toupper(oa2)
  )

keep_allele <- c("A", "C", "G", "T")
merged <- merged[ea1 %in% keep_allele & oa1 %in% keep_allele &
                 ea2 %in% keep_allele & oa2 %in% keep_allele]

# Exclude palindromic SNPs and align the second clock to the first.
comp_base <- function(a){
  a <- toupper(a)
  d <- c(A = "T", T = "A", C = "G", G = "C")
  unname(d[a])
}
is_AT_CG <- function(a1, a2){
  (a1 == "A" & a2 == "T") | (a1 == "T" & a2 == "A") |
    (a1 == "C" & a2 == "G") | (a1 == "G" & a2 == "C")
}
merged <- merged[!is_AT_CG(ea1, oa1) & !is_AT_CG(ea2, oa2)]

idx_same <- merged$ea1 == merged$ea2 & merged$oa1 == merged$oa2
idx_rev  <- merged$ea1 == merged$oa2 & merged$oa1 == merged$ea2
merged[idx_rev, `:=`(beta2 = -beta2, eaf2 = 1 - eaf2)]
processed <- idx_same | idx_rev

left <- which(!processed)
if (length(left) > 0){
  ea2c <- comp_base(merged$ea2[left])
  oa2c <- comp_base(merged$oa2[left])
  idx_same2 <- merged$ea1[left] == ea2c & merged$oa1[left] == oa2c
  idx_rev2  <- merged$ea1[left] == oa2c & merged$oa1[left] == ea2c
  merged[left[idx_rev2], `:=`(beta2 = -beta2, eaf2 = 1 - eaf2)]
  processed[left[idx_same2 | idx_rev2]] <- TRUE
}
merged <- merged[processed == TRUE]

merged[, Z1 := beta1 / se1]
merged[, Z2 := beta2 / se2]
merged[is.na(p1), p1 := pchisq(Z1^2, df = 1, lower.tail = FALSE)]
merged[is.na(p2), p2 := pchisq(Z2^2, df = 1, lower.tail = FALSE)]
merged <- merged[!is.na(Z1) & !is.na(Z2)]

Z.matrix <- as.matrix(merged[, .(Z1, Z2)])
P.matrix <- as.matrix(merged[, .(p1, p2)])
colnames(Z.matrix) <- c("Z_trait1", "Z_trait2")
colnames(P.matrix) <- c("P_trait1", "P_trait2")

# Estimate the null variance and correlation before testing pleiotropy.
VarZ <- var.placo(Z.matrix, P.matrix, p.threshold = 1e-4)
CorZ <- cor.pearson(Z.matrix, P.matrix, p.threshold = 1e-4, returnMatrix = FALSE)

placo_res <- t(
  sapply(1:nrow(Z.matrix), function(i) {
    tmp <- placo.plus(Z = Z.matrix[i, ], VarZ = VarZ, CorZ = CorZ)
    c(T_placo_plus = tmp$T.placo.plus, p_placo_plus = tmp$p.placo.plus)
  })
)
placo_res <- as.data.table(placo_res)

result_placo <- cbind(
  merged[, .(SNP, chr, pos,
             ea = ea1, oa = oa1,
             eaf1, beta1, se1, p1, n1, Z1,
             eaf2, beta2, se2, p2, n2, Z2)],
  placo_res
)
result_placo <- result_placo[order(p_placo_plus)]
sig_placo    <- result_placo[p_placo_plus < 5e-8]

fwrite(result_placo, file.path(OUT_DIR, sprintf("PLACO_%s_allSNPs.txt.gz", TAG)), sep = "\t")
fwrite(sig_placo,    file.path(OUT_DIR, sprintf("PLACO_%s_sig5e-8.txt.gz", TAG)), sep = "\t")

cat(TAG, "| rows =", nrow(result_placo), "| sig =", nrow(sig_placo), "\n")
