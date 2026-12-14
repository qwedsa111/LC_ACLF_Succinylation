# ==============================================================================
# install_dependencies.R
# Installs all CRAN, Bioconductor, and GitHub R packages required across
# scripts 01 through 09 (tested on R 4.5.2).
# ==============================================================================

options(repos = c(CRAN = "https://cloud.r-project.org"))

cran_pkgs <- c(
  "BiocManager",
  "remotes",
  "dplyr",
  "tidyr",
  "stringr",
  "Matrix",
  "ggplot2",
  "ggrepel",
  "gtable",
  "patchwork",
  "scales",
  "pheatmap",
  "viridis",
  "png",
  "R.utils",
  "hdf5r",
  "glmnet",
  "randomForest",
  "e1071",
  "pROC",
  "Seurat",
  "harmony",
  "WGCNA"
)

bioc_pkgs <- c(
  "Biobase",
  "GEOquery",
  "limma",
  "sva",
  "AnnotationDbi",
  "org.Hs.eg.db",
  "hgu133a2.db",
  "illuminaHumanv3.db",
  "hgu219.db",
  "clusterProfiler",
  "UCell",
  "BiocParallel",
  "ComplexHeatmap"
)

install_if_missing_cran <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0) {
    message("Installing CRAN packages: ", paste(missing, collapse = ", "))
    install.packages(missing, dependencies = TRUE)
  }
}

install_if_missing_bioc <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0) {
    message("Installing Bioconductor packages: ", paste(missing, collapse = ", "))
    BiocManager::install(missing, update = FALSE, ask = FALSE)
  }
}

install_if_missing_cran(cran_pkgs)
install_if_missing_bioc(bioc_pkgs)

# GitHub packages: hdWGCNA & CellChat v2
if (!requireNamespace("hdWGCNA", quietly = TRUE)) {
  remotes::install_github("smorabit/hdWGCNA", ref = "dev", upgrade = "never")
}
if (!requireNamespace("CellChat", quietly = TRUE)) {
  remotes::install_github("jinworks/CellChat", upgrade = "never")
}

message("All required packages checked/installed. Session info:")
print(sessionInfo())
