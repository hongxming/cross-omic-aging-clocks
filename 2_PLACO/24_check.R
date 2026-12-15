library(data.table)
library(dplyr)
library(stringr)
library(purrr)
library(tibble)

res_dir <- "./placo/res"

files <- list.files(
  res_dir,
  pattern = "^PLACO_.*_sig5e-8\\.txt\\.gz$",
  full.names = TRUE
)

dnAm_clocks <- c("hannum", "grimage", "phenoage")
metab_clocks <- c("digestive", "endocrine", "hepatic", "immune", "metabolic")

get_clock_group <- function(x) {
  case_when(
    x %in% dnAm_clocks ~ "DNAm",
    x == "proteome" ~ "Proteome",
    x %in% metab_clocks ~ "Metabolome",
    TRUE ~ "Unknown"
  )
}

# Merge adjacent significant variants within 500 kb on each chromosome.
merge_loci_500kb <- function(df) {
  if (nrow(df) == 0) {
    return(data.frame())
  }

  df %>%
    mutate(
      chr = as.character(chr),
      pos = as.numeric(pos)
    ) %>%
    filter(!is.na(chr), !is.na(pos)) %>%
    arrange(chr, pos) %>%
    group_by(chr) %>%
    mutate(
      gap = pos - lag(pos),
      new_locus = ifelse(is.na(gap) | gap > 500000, 1, 0),
      locus_index = cumsum(new_locus)
    ) %>%
    ungroup() %>%
    mutate(locus_id = paste(chr, locus_index, sep = ":")) %>%
    group_by(locus_id) %>%
    summarise(
      chr = first(chr),
      start = min(pos),
      end = max(pos),
      lead_snp = SNP[which.min(p_placo_plus)],
      lead_p_placo = min(p_placo_plus, na.rm = TRUE),
      n_snps_locus = n(),
      .groups = "drop"
    )
}

read_one_placo <- function(f) {
  x <- fread(f)

  fname <- basename(f) %>%
    str_remove("^PLACO_") %>%
    str_remove("_sig5e-8\\.txt\\.gz$")

  parts <- str_split(fname, "_", simplify = TRUE)
  clock1 <- parts[1]
  clock2 <- parts[2]

  loci <- merge_loci_500kb(x)

  data.frame(
    file = basename(f),
    clock1 = clock1,
    clock2 = clock2,
    group1 = get_clock_group(clock1),
    group2 = get_clock_group(clock2),
    pair = paste(clock1, clock2, sep = "–"),
    pair_group = paste(sort(c(get_clock_group(clock1), get_clock_group(clock2))), collapse = "–"),
    n_sig_snps = nrow(x),
    n_loci_500kb = nrow(loci),
    min_p_placo = min(x$p_placo_plus, na.rm = TRUE),
    lead_snp = loci$lead_snp[which.min(loci$lead_p_placo)],
    stringsAsFactors = FALSE
  )
}

placo_summary <- map_dfr(files, read_one_placo)

placo_summary2 <- placo_summary %>%
  arrange(pair_group, desc(n_loci_500kb)) %>%
  as_tibble()

pair_group_summary <- placo_summary %>%
  group_by(pair_group) %>%
  summarise(
    n_pairs = n(),
    total_sig_snps = sum(n_sig_snps, na.rm = TRUE),
    min_sig_snps = min(n_sig_snps, na.rm = TRUE),
    max_sig_snps = max(n_sig_snps, na.rm = TRUE),
    mean_sig_snps = mean(n_sig_snps, na.rm = TRUE),
    median_sig_snps = median(n_sig_snps, na.rm = TRUE),
    total_loci = sum(n_loci_500kb, na.rm = TRUE),
    min_loci = min(n_loci_500kb, na.rm = TRUE),
    max_loci = max(n_loci_500kb, na.rm = TRUE),
    mean_loci = mean(n_loci_500kb, na.rm = TRUE),
    median_loci = median(n_loci_500kb, na.rm = TRUE),
    pair_min_loci = pair[which.min(n_loci_500kb)],
    pair_max_loci = pair[which.max(n_loci_500kb)],
    .groups = "drop"
  ) %>%
  as_tibble()

overall_summary <- placo_summary %>%
  summarise(
    n_pairs = n(),
    total_sig_snps = sum(n_sig_snps, na.rm = TRUE),
    min_sig_snps = min(n_sig_snps, na.rm = TRUE),
    max_sig_snps = max(n_sig_snps, na.rm = TRUE),
    mean_sig_snps = mean(n_sig_snps, na.rm = TRUE),
    median_sig_snps = median(n_sig_snps, na.rm = TRUE),
    total_loci = sum(n_loci_500kb, na.rm = TRUE),
    min_loci = min(n_loci_500kb, na.rm = TRUE),
    max_loci = max(n_loci_500kb, na.rm = TRUE),
    mean_loci = mean(n_loci_500kb, na.rm = TRUE),
    median_loci = median(n_loci_500kb, na.rm = TRUE),
    pair_min_loci = pair[which.min(n_loci_500kb)],
    pair_max_loci = pair[which.max(n_loci_500kb)]
  ) %>%
  as_tibble()

fwrite(placo_summary, file.path(res_dir, "PLACO_pair_level_summary.csv"))
fwrite(pair_group_summary, file.path(res_dir, "PLACO_pair_group_summary.csv"))
fwrite(overall_summary, file.path(res_dir, "PLACO_overall_summary.csv"))
