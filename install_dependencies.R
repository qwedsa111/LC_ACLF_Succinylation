# ==============================================================================
# install_dependencies.R
# Reproducible R environment setup for LC_ACLF_Succinylation (tested on R 4.5.2)
# Run once prior to executing 01_scripts/01_StrategyA_Fig1.R through 05_*.R
# ==============================================================================

# 1. CRAN packages
cran_pkgs <- c(
  "dplyr", "tidyr", "ggplot2", "ggrepel", "pheatmap", "gtable", "patchwork",
  "Matrix", "viridis", "png", "R.utils", "hdf5r", "glmnet", "randomForest",
  "e1071", "pROC", "Seurat", "harmony", "WGCNA", "remotes", "BiocManager"
)
missing_cran <- setdiff(cran_pkgs, rownames(installed.packages()))
if (length(missing_cran) > 0) install.packages(missing_cran)

# 2. Bioconductor packages
bioc_pkgs <- c(
  "GEOquery", "limma", "sva", "AnnotationDbi", "org.Hs.eg.db",
  "hgu133a2.db", "illuminaHumanv3.db", "hgu219.db",
  "clusterProfiler", "UCell", "ComplexHeatmap"
)
missing_bioc <- setdiff(bioc_pkgs, rownames(installed.packages()))
if (length(missing_bioc) > 0) BiocManager::install(missing_bioc, ask = FALSE, update = FALSE)

# 3. GitHub packages (hdWGCNA & CellChat v2)
if (!requireNamespace("hdWGCNA", quietly = TRUE)) {
  remotes::install_github("smorabit/hdWGCNA", upgrade = "never")
}
if (!requireNamespace("CellChat", quietly = TRUE)) {
  remotes::install_github("jinworks/CellChat", upgrade = "never")
}

message("All R package dependencies are installed. Session summary:")
print(sessionInfo())
