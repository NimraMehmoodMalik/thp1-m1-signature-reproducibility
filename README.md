# Conservation of the primary human macrophage M1 response in THP-1 cells: analysis code

Secondary analysis of public transcriptome data (GEO, ArrayExpress). The scripts compare the core M1 signature
(LPS + IFN-gamma versus unstimulated control) of primary human monocyte-derived macrophages (5 datasets) with
PMA-differentiated THP-1 cells (6 datasets). Readout genes: CXCL8, IL6, TNF, IL1B.

## Requirements
R >= 4.3 with Bioconductor: limma, edgeR, org.Hs.eg.db, AnnotationDbi, tximport, biomaRt; CRAN: msigdbr, dplyr.
The reported results were obtained with R 4.6.1 and Bioconductor 3.23 (see `sessionInfo.txt`; msigdbr 26.1.1).

## Folder layout (run all scripts from this folder)
| Path | Content |
|---|---|
| `de/de_all.rds`, `de_pc01/de_all.rds` | Per-dataset limma results (logFC, SE, P, FDR; key `<GSE>|M1-ctrl`) of all datasets; `de_pc01` holds the log2(TPM/FPKM + 0.1) versions used for the main analysis |
| `de/chen2019_LPS_IFNg_vs_M0.csv` | M-LPS+IFN-gamma versus M0 table of Chen et al., Front Immunol 2019;10:2887 (external benchmark) |
| `new_data/` | Raw files of the datasets added by scripts 15 and 22 (download from GEO, see below) |
| `results_tables/` | Result tables of the reported analysis and of the sensitivity variants |
| `supplementary/` | Supplementary Tables S1-S3 (xlsx) |
| `figures/` | Manuscript and supplementary figures (PNG) |

## Run order
| Script | Purpose |
|---|---|
| `15_add_THP1_datasets.R` | Per-dataset analysis of GSE273627 (24, 48, 72 h), GSE140235 and GSE201354; appends them to `de/de_all.rds` |
| `22_add_primary_GSE154345.R` | Per-dataset analysis of the primary-macrophage dataset GSE154345; appends it to `de/de_all.rds` |
| `23_pipeline_5primary_6thp1.R` | Main analysis: meta-analyses, core signature, classes, readout genes, direct contrast and equivalence tests |
| `20b_sensitivity_variants_p5.R` | Sensitivity variants (datasets, pseudo-count, fixed-effect model, core without GSE57614) |
| `24_remaining_analyses_p5.R` | Core without GSE57614, benchmark, dataset ranking, cross-fitting, Hallmark and GO:BP analyses, export of all per-dataset results |
| `20c_sensitivity_two_sample_datasets.R` | Two further sensitivity analyses: without GSE201354, and without the three datasets with two samples per arm; writes `de/20c_summary.csv` |
| `21b_pathway_level_p5ext6.R` | Pathway-level comparison with dataset as the unit of replication, using all genes available in each system (sensitivity analysis; the main pathway analysis is script 28) |
| `25_equivalence_exceeds_margin.R` | Counts of equivalent and exceeds-margin genes (unadjusted and Benjamini-Hochberg) from the main equivalence table |
| `20d_time_matched_thp1_and_t_based_equivalence.R` | Sensitivity analysis with the four time-matched THP-1 datasets (without E-MTAB-5917 and GSE201354); main and variant summary with t-based and normal equivalence tests; writes `de/20d_summary.csv` |
| `26_t_based_equivalence_all_variants.R` | Equivalence tests with a t distribution (Welch-Satterthwaite degrees of freedom) and with the normal approximation for the main analysis and all sensitivity variants; margins, doubled THP-1 standard error, Table 2 and readout genes; writes `de/26_variants_t_vs_normal.csv` and `de/26_main_details.txt`; the variants "Without GSE201354" and "Only the four time-matched THP-1 datasets" read intermediate tables in `de/` (`s5_noGSE201354_*`, `s4_timeMatched_*`) that scripts 20c and 20d regenerate and that are not stored in this repository, so run those scripts first |
| `27_robustness_checks.R` | Robustness checks from the shipped tables in `results_tables/`: exact two-sided exceeds-margin P (108 instead of 113 genes; none after BH), a core defined with the Hartung-Knapp FDR (477 genes), the conserved share by number of THP-1 datasets in which a gene was measured, and the primary FDR of the putative THP-1-specific genes. Runs from the repository folder with no other input. |
| `28_pathway_common_genes.R` | Hallmark gene-set comparison restricted to the 7,666 genes measured in all 11 datasets (dataset as unit of replication; Welch TOST on the set means at ±1 log2, BH across the 50 sets). Writes `results_tables/28_pathway_common_genes.csv`. Runs from the repository folder with no other input (package msigdbr). |

`de/de_all.rds` supplied here already contains all datasets, so the main analysis can be started at script 23;
scripts 15 and 22 document how the added datasets were processed. The per-dataset tables of the first eight
datasets (GSE61298, GSE57614, GSE162698, GSE157182, GSE159112, GSE234829, E-MTAB-5917, GSE181851) are supplied as data.

## Raw data (needed only for scripts 15 and 22)
Place the following files in `new_data/`: `GSE273627_raw_counts_matrix.txt.gz`, `GSE140235_RAW.tar`,
`GSE201354_RAW.tar`, `GSE154345_RAW.tar` (GEO supplementary files of the same accessions).

## Values to compare after a run (main analysis, prefix `p5ext6_pc01re_`)
Core signature 1,428 genes (811 up, 617 down), 1,347 testable in THP-1: conserved 643, weaker 132, not reproduced 562, opposite 10.
Gene-level equivalence (margin +-1 log2) with a t distribution (reported in the manuscript): equivalent 156, exceeds margin 113, inconclusive 1,078; 0 and 0 after Benjamini-Hochberg correction.
With the normal approximation (sensitivity analysis): equivalent 211, exceeds margin 152, inconclusive 984; 24 and 21 after correction.
Counts are produced by `26_t_based_equivalence_all_variants.R` (all variants) and `25_equivalence_exceeds_margin.R` (normal approximation, main analysis).
The column `eq_class` written by script 23 (value "different") is a separate test against zero difference and is not the exceeds-margin count.

## Licence
MIT (see `LICENSE`). Input data keep the licences of their original repositories.
