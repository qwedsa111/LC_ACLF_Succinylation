# LC_ACLF_Succinylation

**Integrative bulk, single-cell, and spatial multi-omics analysis identifies a lysine succinylation-associated transcriptional signature and remodeled fibrotic niche across liver cirrhosis and acute-on-chronic liver failure**

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
<!-- Uncomment and update after publishing the first GitHub Release archived on Zenodo -->
<!-- [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.XXXXXXX.svg)](https://doi.org/10.5281/zenodo.XXXXXXX) -->

## Overview

This repository provides the complete, reproducible R analysis pipeline accompanying the manuscript submitted to *BMC Genomics* by Tiantian Chen, Xin Sui, and Huimin Yi (The Third Affiliated Hospital of Sun Yat-sen University).

The pipeline integrates six public human liver cohorts across bulk microarrays, single-cell RNA sequencing (scRNA-seq), and dual-modality 10x Genomics Visium CytAssist spatial transcriptomics and 31-plex spatial proteomics to characterize lysine succinylome-mapped transcriptional remodeling across human liver cirrhosis (LC) and acute-on-chronic liver failure (ACLF).

## Public Data Sources

Raw datasets are not redistributed in this repository. All primary datasets are publicly accessible via NCBI GEO and CPLM 4.0:

| Cohort / Resource | Accession / Source | Modality / Platform | Analyzed Subset | Local Path Expected |
| :--- | :--- | :--- | :--- | :--- |
| Discovery 1 | **GSE25097** | Affymetrix GPL10687 | 40 Cirrhosis, 6 Healthy (non-tumor) | `00_raw_data/GEO_Bulk/` |
| Discovery 2 | **GSE14323** | Affymetrix GPL571 | 41 HCV-Cirrhosis, 19 Healthy | `00_raw_data/GEO_Bulk/` |
| External Validation 1 | **GSE89377** | Illumina GPL6947 | 12 Cirrhosis (`CS-*`), 13 Normal (`N-*`) | `00_raw_data/GEO_Bulk/` |
| 5-Stage Progression | **GSE139602** | Affymetrix GPL13667 | 6 Healthy, 5 eCLD, 8 CC, 12 DC, 8 ACLF (*n* = 39) | `00_raw_data/GEO_Bulk/` |
| Single-Cell Atlas | **GSE136103** | 10x Genomics scRNA-seq | 5 Healthy, 5 Cirrhotic livers (60,721 NPCs; CD45⁻/CD45⁺) | `00_raw_data/scRNA/GSE136103_RAW.tar` |
| Spatial Multi-Omics | **GSE278662** | 10x Visium CytAssist (RNA + 31 Proteins) | 2 Controls (`N123`, `N126`), 2 severe AH (`Sah73`, `Sah80`; 14,006 spots) | `00_raw_data/Spatial/GSE278662/<Sample>/` |
| Succinylation Catalog | **CPLM 4.0** | *Homo sapiens* lysine succinylation | 1,791 unique HGNC substrate gene symbols | `00_raw_data/GeneCards/succinylation_genes.csv` |

> **Note for GSE25097:** Place both `GSE25097_series_matrix.txt.gz` and `GPL10687_family.soft.gz` in `00_raw_data/GEO_Bulk/`.

## Repository Structure

```text
LC_ACLF_Succinylation/
├── 01_scripts/
│   ├── 01_StrategyA_Fig1.R                  # Bulk QC, batch-blocked limma, regulators, Fig. 1A-C
│   ├── 02_enrichment_and_ML.R               # GO, LASSO/RF/SVM-RFE, Ridge ROC, Nested CV, Dunn's BH, Figs. 2-3
│   ├── 03_scRNA_GSE136103_and_hdWGCNA.R     # 60,721 NPCs, FACS stratification, UCell Up/Down, MP hdWGCNA, Figs. 4-5
│   ├── 04A_MP_Subtypes_and_Coexpression.R   # Fine MP subtyping (Fig. 6A-C) & 8-pair co-expression (Fig. 6G)
│   ├── 04B_CellChat_v2_Fig6_and_FigS1.R     # Bidirectional CellChat v2, composite Fig. 6 & Fig. S1
│   └── 05_Spatial_GSE278662_Validation.R    # Visium RNA + 31 proteins, non-overlapping sensitivity, Figs. 7-8 & Fig. S2
├── install_dependencies.R                   # One-time CRAN / Bioconductor / GitHub package installer
├── CITATION.cff                             # Machine-readable citation metadata (CFF 1.2.0)
├── LICENSE                                  # MIT License
├── .gitignore                               # Excludes large raw data, .rds checkpoints, and local workspace files
└── README.md                                # Documentation and reproduction guide
```

## Software Requirements & Reproducibility

* **R version:** R 4.5.2 (tested on Windows 11 x86_64; all paths use cross-platform relative syntax).
* **Random seed:** Fixed globally at `set.seed(2026)` across all stochastic steps (cross-validation splits, Random Forest `ntree = 1000`, UMAP/Harmony, anchor transfer).
* **Memory recommendation:** ≥ 16 GB RAM (≥ 32 GB recommended for single-cell Harmony/hdWGCNA and spatial Visium processing; low-memory chunking via `UCell::ScoreSignatures_UCell()` is implemented for `Succ_Down_UCell` and non-overlapping sensitivity scoring).

Install required CRAN, Bioconductor, and GitHub packages (`hdWGCNA`, `CellChat` v2):

```r
source("install_dependencies.R")
```

## Step-by-Step Execution

Run all scripts sequentially from the repository root directory:

```bash
Rscript 01_scripts/01_StrategyA_Fig1.R
Rscript 01_scripts/02_enrichment_and_ML.R
Rscript 01_scripts/03_scRNA_GSE136103_and_hdWGCNA.R
Rscript 01_scripts/04A_MP_Subtypes_and_Coexpression.R
Rscript 01_scripts/04B_CellChat_v2_Fig6_and_FigS1.R
Rscript 01_scripts/05_Spatial_GSE278662_Validation.R
```

Each script writes its exact package environment record to `02_results/logs/sessionInfo_<step>.txt`.

## Script-to-Manuscript Mapping

| Script | Primary Manuscript Outputs |
| :--- | :--- |
| `01_StrategyA_Fig1.R` | Fig. 1A–C; Strategy A 235 Succ-DEGs; bulk *SIRT5* / *OGDH* / *OXCT1* / *SUCLG1* statistics |
| `02_enrichment_and_ML.R` | Fig. 2A–E; Fig. 3A–C; nested 10-fold CV benchmark; GSE139602 5-stage medians & Dunn's BH post-hoc table |
| `03_scRNA_GSE136103_and_hdWGCNA.R` | Fig. 4A–D; Fig. 5A–D; Table 2 (FACS-stratified abundances); Table 3 (MP hdWGCNA); `Succ_Down_UCell` & NPC regulator audit |
| `04A_MP_Subtypes_and_Coexpression.R` | Fig. 6A–C; Fig. 6G (8 non-conflicting myeloid-to-niche fibrotic pairs) |
| `04B_CellChat_v2_Fig6_and_FigS1.R` | Fig. 6D–F; composite `Figure_6.png`; Additional file 1 (`Additional_file_1_Figure_S1.png`, RankNet S1A + reverse Niche-to-MP S1B including `APP–SORL1`) |
| `05_Spatial_GSE278662_Validation.R` | Fig. 7A–B; Fig. 8A–B; Table 4 (per-slice medians & strict non-overlapping sensitivity correlations); Additional file 2 (`Additional_file_2_Figure_S2.png`) |

## License

This project is released under the [MIT License](LICENSE).

## Citation

If you use this code or pipeline, please cite the accompanying manuscript and the archived Zenodo software release (see `CITATION.cff`).
