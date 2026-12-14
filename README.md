# LC_ACLF_Succinylation

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25144798.svg)](https://doi.org/10.5281/zenodo.25144798)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

Reproducible R analysis pipeline accompanying the manuscript submitted to ***BMC Genomics***:

> **Integrative bulk, single-cell, and spatial multi-omics reveals mitochondrial succinylome-mapped transcriptional downregulation and stromal-endothelial activation across liver cirrhosis and acute-on-chronic liver failure**  
> Tiantian Chen, Xin Sui\*, and Huimin Yi\*  
> The Third Affiliated Hospital of Sun Yat-sen University, Guangzhou, China

---

## Study Overview

This repository integrates six public human liver GEO cohorts and human lysine succinylation substrate annotations from **CPLM 4.0** across bulk microarray, single-cell RNA-seq, and dual-modality 10x Visium CytAssist spatial transcriptomic/31-plex proteomic layers, paired with matched negative-control permutation benchmarking and leakage-free cross-cohort validation:

| Cohort Role | GEO Accession | Platform / Modality | Analyzed Subset | Primary Usage |
| :--- | :--- | :--- | :--- | :--- |
| Discovery 1 | `GSE25097` | GPL10687 (Rosetta/Merck Affymetrix) | 40 Cirrhosis, 6 Healthy (`n = 46`) | Batch-blocked `limma`, ML screening, zero-ComBat Ridge |
| Discovery 2 | `GSE14323` | GPL571 (Affymetrix HG-U133A 2.0) | 41 HCV-Cirrhosis, 19 Healthy (`n = 60`) | Batch-blocked `limma`, ML screening, zero-ComBat Ridge |
| External Validation 1 | `GSE89377` | GPL6947 (Illumina HumanHT-12) | 12 Cirrhosis, 13 Normal (`n = 25`) | Zero-ComBat cross-platform Ridge & rank-score ROC |
| 5-Stage Progression | `GSE139602` | GPL13667 (Affymetrix HG-U219) | 6 Healthy, 5 eCLD, 8 CC, 12 DC, 8 ACLF (`n = 39`) | External ROC & 5-stage escalation (`DYNC1I2`, `PTCD3`, `STAT1`) |
| Single-Cell Atlas | `GSE136103` | 10x Genomics scRNA-seq (20 libraries) | 5 Healthy, 5 Cirrhotic livers (60,721 NPCs) | Compartment-normalized abundance, UCell, 500x permutation, donor-level tests, MP hdWGCNA, CellChat v2 |
| Spatial Multi-Omics | `GSE278662` | 10x Visium CytAssist (RNA + 31 Proteins) | 2 Controls, 2 severe AH (14,006 spots) | Exploratory spatial RNA/protein mapping, 1,000x permutation & anchor deconvolution |

---

## Repository Structure

```text
LC_ACLF_Succinylation/
├── 01_scripts/
│   ├── 01_StrategyA_Fig1.R                     # Bulk GEO preprocessing, batch-blocked limma (n=106), regulators, Fig. 1
│   ├── 02_enrichment_and_ML.R                  # LASSO/RF/SVM-RFE consensus, 5-stage GSE139602 & Dunn's BH, Fig. 2B-E & 3B-C
│   ├── 03_scRNA_GSE136103_and_hdWGCNA.R        # 60,721-cell Seurat v5 + Harmony atlas, UCell & MP hdWGCNA, Fig. 4 & 5
│   ├── 04A_MP_Subtypes_and_Coexpression.R      # Fine MP subclustering (11,004 cells) & secondary L-R scores, Fig. 6A-C & 6G
│   ├── 04B_CellChat_v2_Fig6_and_FigS1.R        # Bidirectional CellChat v2 (Healthy vs Cirrhosis), Fig. 6D-F & Fig. S1
│   ├── 05_Spatial_GSE278662_Validation.R       # Visium CytAssist RNA + 31-plex proteomics & deconvolution, Figs. 7-8 & Fig. S2
│   ├── 06_Specificity_and_NegControl_Audit.R   # Bulk Fisher/cameraPR, 500x scRNA & 1,000x spatial permutations, donor audit
│   ├── 07_Bulk_ML_and_ZeroComBat_Audit.R       # Zero-ComBat cross-cohort Ridge ROC & single-sample rank-score benchmark
│   ├── 08_Update_Fig3A_Fig4A_and_FigS3_v2.R    # Self-contained generator for final Fig. 3A, Fig. 4A right & Fig. S3
│   └── 09_Update_Fig2A_GO_Universe10699.R      # Self-contained background-matched GO (10,699 & 1,328 universes) & Fig. 2A
├── .gitignore
├── CITATION.cff
├── install_dependencies.R
├── LICENSE
└── README.md
```

---

## Expected Raw Input Layout (`00_raw_data/`, excluded via `.gitignore`)

```text
00_raw_data/
├── GEO_Bulk/
│   ├── GSE25097_series_matrix.txt.gz
│   ├── GPL10687_family.soft.gz
│   ├── GSE14323_series_matrix.txt.gz
│   ├── GSE89377_series_matrix.txt.gz
│   └── GSE139602_series_matrix.txt.gz
├── GeneCards/
│   └── succinylation_genes.csv                 # CPLM 4.0 human lysine succinylation substrate catalog (1,791 HGNC genes)
├── scRNA/
│   └── GSE136103_RAW.tar
└── Spatial/
    └── GSE278662/
        ├── N123/   (raw_feature_bc_matrix.h5.gz + spatial/)
        ├── N126/   (raw_feature_bc_matrix.h5.gz + spatial/)
        ├── Sah73/  (raw_feature_bc_matrix.h5.gz + spatial/)
        └── Sah80/  (raw_feature_bc_matrix.h5.gz + spatial/)
```

*(Note: `00_raw_data/GeneCards/succinylation_genes.csv` retains the original folder name from project setup, while its contents are strictly the 1,791 curated human lysine succinylation substrate gene symbols exported from CPLM 4.0.)*

---

## Quick Start & End-to-End Reproduction

1. **Software Environment**: Tested on **R v4.5.2** (Windows / Linux / macOS).
2. **Install All Dependencies**:
   ```r
   source("install_dependencies.R")
   ```
3. **Run Pipeline Sequentially from the Repository Root**:
   ```r
   source("01_scripts/01_StrategyA_Fig1.R")
   source("01_scripts/02_enrichment_and_ML.R")
   source("01_scripts/03_scRNA_GSE136103_and_hdWGCNA.R")
   source("01_scripts/04A_MP_Subtypes_and_Coexpression.R")
   source("01_scripts/04B_CellChat_v2_Fig6_and_FigS1.R")
   source("01_scripts/05_Spatial_GSE278662_Validation.R")
   source("01_scripts/06_Specificity_and_NegControl_Audit.R")
   source("01_scripts/07_Bulk_ML_and_ZeroComBat_Audit.R")
   source("01_scripts/08_Update_Fig3A_Fig4A_and_FigS3_v2.R")
   source("01_scripts/09_Update_Fig2A_GO_Universe10699.R")
   ```
   - `08_Update_Fig3A_Fig4A_and_FigS3_v2.R` supersedes the legacy ComBat-derived Fig. 3A and FACS-fraction Fig. 4A right panels from Steps 02–03 and generates `Additional_file_3_Figure_S3` (automatically building and caching `FigS3_Permutation_Cache.rds` on a fresh clone).
   - `09_Update_Fig2A_GO_Universe10699.R` supersedes the default-background GO plot from Step 02 by explicitly enforcing the 10,699-gene expressed discovery universe (167 significant terms) alongside the stringent 1,328-substrate sensitivity universe (6 terms).

---

## Key Verified Metrics (v7 Final)

- **Bulk Directional Specificity**: 235 Succ-DEGs (120 up, 115 down) across 10,699 shared genes; significant CPLM 4.0 enrichment restricted to downregulated DEGs (`OR = 1.535`, `P = 1.17e-4`) and mitochondrial substrates (`GO:0005739`, `cameraPR P = 5.56e-4`).
- **Background-Matched GO Enrichment**: 167 significant terms against the 10,699-gene universe (led by `mitochondrial matrix`, `adj. P = 3.39e-9`, `FE = 4.20`); 6 ECM/ER-lumen terms persist under the stringent 1,328-substrate universe.
- **Zero-ComBat Cross-Cohort Ridge ROC (`DYNC1I2`, `PTCD3`, `STAT1`)**:
  - Trained on GSE14323 alone: Reciprocal GSE25097 `AUC = 1.000`, GSE89377 `0.891`, GSE139602 LC `0.808`, LC+ACLF `0.857`.
  - Trained on GSE25097 alone: Reciprocal GSE14323 `AUC = 1.000`, GSE89377 `0.846`, GSE139602 LC `0.783`, LC+ACLF `0.839`.
- **Single-Cell Specificity**: 500x matched permutation `empirical P = 0.0020` for triad-over-lymphoid and Endothelial activation (preserved after ECM removal); donor-level Endothelial exact Wilcoxon `P = 0.0079` before and after depth residualization.
- **Exploratory Spatial Mapping**: Strong spot-level correlation with VIM (`rho = 0.731`) and ACTA2 (`rho = 0.637`) CytAssist proteins persisting after ECM removal (`0.683`, `0.567`) and spot-depth residualization (`0.528`, `0.544`).

---

## Citation & License

This codebase is released under the **MIT License** (see `LICENSE`). Machine-readable citation metadata is provided in `CITATION.cff`, and the permanent release is archived on Zenodo: **https://doi.org/10.5281/zenodo.25144798**.
