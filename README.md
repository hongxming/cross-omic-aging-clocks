# Cross-omic aging clocks

Analysis code for the study Cross-omic genetic architecture of epigenetic, proteomic, and metabolomic aging clocks.

The repository contains 83 scripts for the statistical analyses and results tables.

## Analysis workflow

| Directory | Analysis |
| --- | --- |
| [1_GWAS_LDSC](1_GWAS_LDSC/) | Prepare GWAS summary statistics and estimate genetic correlations using LD score regression. |
| [2_PLACO](2_PLACO/) | Test for pleiotropy across 23 pairs of aging clocks using PLACO+ and summarize the results. |
| [3_Colocalization](3_Colocalization/) | Perform SuSiE-based colocalization, calculate R², and prepare supplementary tables. |
| [4_eQTL_MR_Colocalization](4_eQTL_MR_Colocalization/) | Process cis-eQTL data, run Mendelian randomization and colocalization analyses, and compile results. |
| [5_TWAS_Overlap](5_TWAS_Overlap/) | Run transcriptome-wide association analyses with FUSION and assess cross-omic overlap. |
| [6_Variant_QC](6_Variant_QC/) | Count variants retained after quality control and generate the summary table. |

## Running the analyses

Use the directory containing the six folders as the working directory. Before running a script, update local paths to the input files, reference panels, software, and output directories. See the paper for data sources and analysis methods.

Most analyses use R, with Bash and Python for batch processing and data preparation. Check each script for package dependencies. The final variant-count table also requires Node.js and `@oai/artifact-tool`.

Numbering restarts in each folder. Some scripts are shared functions or batch launchers. For example, to run all 23 pairwise colocalization analyses after preparing the inputs, use:

```bash
bash 3_Colocalization/25_run_all_coloc_susie.sh
```

This launcher runs scripts 2–24 and writes logs to `logs/`. Once the analyses finish, run scripts 26 and 27 to summarize the results and prepare the supplementary tables.
