# ==============================================================================
# 01_scripts/04A_MP_Subtypes_and_Coexpression.R
# Step 4A: Fine Mononuclear Phagocyte (MP) Subclustering (Fig. 6A-C) and
#          Secondary Myeloid-to-Niche Ligand-Receptor Co-expression Summary
#          across 8 Non-Conflicting Fibrotic Pairs (Fig. 6G)
# ==============================================================================

rm(list = ls())
gc()
graphics.off()

suppressPackageStartupMessages({
  library(Seurat)
  library(harmony)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(Matrix)
})

set.seed(2026)
dir.create("02_results/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("02_results/tables",  recursive = TRUE, showWarnings = FALSE)
dir.create("02_results/logs",    recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 1. Load Annotated NPC Atlas & Subcluster 11,004 MP Cells
# ------------------------------------------------------------------------------
message(">>> [1/3] Loading GSE136103_annotated.rds and subclustering MP cells...")
seu    <- readRDS("02_results/tables/GSE136103_annotated.rds")
seu_mp <- subset(seu, subset = cell_type == "MP_Macrophages")

seu_mp <- FindVariableFeatures(seu_mp, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
seu_mp <- ScaleData(seu_mp, features = VariableFeatures(seu_mp), verbose = FALSE)
seu_mp <- RunPCA(seu_mp, features = VariableFeatures(seu_mp), npcs = 25, verbose = FALSE)
seu_mp <- RunHarmony(seu_mp, group.by.vars = "orig.ident", reduction.use = "pca",
                     dims.use = 1:20, reduction.save = "harmony_mp", verbose = FALSE)
seu_mp <- RunUMAP(seu_mp, reduction = "harmony_mp", dims = 1:20, verbose = FALSE)
seu_mp <- FindNeighbors(seu_mp, reduction = "harmony_mp", dims = 1:20, verbose = FALSE)
seu_mp <- FindClusters(seu_mp, resolution = 0.4, verbose = FALSE)

mp_markers <- list(
  SAMac_TREM2_CD9 = c("TREM2", "CD9", "SPP1", "GPNMB", "FABP5", "LGALS3", "APOE"),
  KC_MARCO_CD163  = c("MARCO", "CD163", "TIMD4", "CD5L", "VSIG4", "C1QA", "C1QB"),
  TMo_FCN1_S100A  = c("FCN1", "S100A8", "S100A9", "S100A12", "VCAN", "LYZ", "MNDA"),
  cDC_HLA_CD1C    = c("CD1C", "FCER1A", "CLEC10A", "HLA-DQA1", "HLA-DPB1", "CLEC9A")
)

mp_mat  <- LayerData(seu_mp, assay = "RNA", layer = "data")
cl_vec  <- as.character(seu_mp$seurat_clusters)
cl_lvls <- sort(unique(as.integer(cl_vec)))

mp_score <- sapply(names(mp_markers), function(st) {
  gs       <- intersect(mp_markers[[st]], rownames(mp_mat))
  sub_m    <- mp_mat[gs, , drop = FALSE]
  cl_means <- sapply(cl_lvls, function(cl) Matrix::rowMeans(sub_m[, cl_vec == as.character(cl), drop = FALSE]))
  if (is.vector(cl_means)) cl_means <- matrix(cl_means, nrow = 1)
  row_z <- t(scale(t(cl_means)))
  row_z[is.na(row_z)] <- 0
  colMeans(row_z)
})
rownames(mp_score) <- as.character(cl_lvls)
mp_map <- setNames(colnames(mp_score)[max.col(mp_score, ties.method = "first")], rownames(mp_score))

seu_mp$mp_subtype <- factor(
  unname(mp_map[as.character(seu_mp$seurat_clusters)]),
  levels = c("SAMac_TREM2_CD9", "KC_MARCO_CD163", "TMo_FCN1_S100A", "cDC_HLA_CD1C")
)
print(table(seu_mp$mp_subtype, seu_mp$Condition))

# ------------------------------------------------------------------------------
# 2. Generate Publication-Ready Fig. 6A, 6B, 6C (Unified MP Terminology)
# ------------------------------------------------------------------------------
message(">>> [2/3] Generating Fig. 6A, 6B, and 6C...")
mp_cols <- c(
  SAMac_TREM2_CD9 = "#E64B35",
  KC_MARCO_CD163  = "#4DBBD5",
  TMo_FCN1_S100A  = "#00A087",
  cDC_HLA_CD1C    = "#3C5488"
)

umap_df <- cbind(as.data.frame(Embeddings(seu_mp, "umap")), mp_subtype = seu_mp$mp_subtype)
cent_df <- aggregate(cbind(umap_1, umap_2) ~ mp_subtype, data = umap_df, FUN = median)

p_mp1 <- DimPlot(seu_mp, reduction = "umap", group.by = "mp_subtype", cols = mp_cols,
                 label = FALSE, raster = FALSE, pt.size = 0.3) +
  ggrepel::geom_label_repel(
    data = cent_df,
    aes(x = umap_1, y = umap_2, label = mp_subtype, color = mp_subtype),
    fill = scales::alpha("white", 0.88),
    fontface = "bold", size = 3.2, box.padding = 0.45,
    point.padding = 0.2, segment.color = "grey35", show.legend = FALSE
  ) +
  scale_color_manual(values = mp_cols) +
  NoLegend() +
  ggtitle("MP Subtypes (GSE136103)") +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 12))

p_mp2 <- DimPlot(seu_mp, reduction = "umap", group.by = "Condition",
                 cols = c(Healthy = "#4DBBD5", Cirrhosis = "#E64B35"),
                 shuffle = TRUE, seed = 2026, raster = FALSE, pt.size = 0.3) +
  ggtitle("Healthy vs Cirrhosis") +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 12))

mp_prop <- seu_mp@meta.data %>%
  dplyr::count(Condition, mp_subtype) %>%
  dplyr::group_by(Condition) %>%
  dplyr::mutate(Prop = n / sum(n)) %>%
  dplyr::ungroup()

p_mp3 <- ggplot(mp_prop, aes(Condition, Prop, fill = mp_subtype)) +
  geom_col(width = 0.62, color = "white", linewidth = 0.3) +
  scale_fill_manual(values = mp_cols) +
  scale_y_continuous(labels = scales::percent_format()) +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 12)) +
  labs(title = "MP Subtype Remodeling", x = NULL, y = "Proportion", fill = "MP Subtype")

p_6a <- (p_mp1 | p_mp2 | p_mp3) + plot_layout(widths = c(1.1, 1.15, 0.9))
ggsave("02_results/figures/Fig6A_MP_Subtypes_UMAP.png",
       p_6a, width = 15.2, height = 5.0, dpi = 300, bg = "white")

mp_dot_genes <- intersect(
  c("TREM2", "CD9", "SPP1", "GPNMB", "MARCO", "CD163", "C1QA",
    "FCN1", "S100A8", "S100A6", "CD1C", "FCER1A",
    "CD74", "LGALS3", "STAT1", "DYNC1I2", "PTCD3"),
  rownames(seu_mp)
)
p_6b <- DotPlot(seu_mp, features = mp_dot_genes, group.by = "mp_subtype") +
  RotatedAxis() +
  scale_color_gradient2(low = "#2166AC", mid = "grey95", high = "#B2182B") +
  labs(title = "Canonical Markers & Core Succinylation Genes in MP Subtypes", x = NULL, y = NULL) +
  theme(
    plot.title      = element_text(face = "bold", hjust = 0.5, size = 12),
    axis.text.x     = element_text(size = 9.5, face = "italic"),
    axis.text.y     = element_text(size = 9.5),
    plot.background = element_rect(fill = "white", color = NA)
  )
ggsave("02_results/figures/Fig6B_MP_Subtype_Markers.png",
       p_6b, width = 10.8, height = 4.6, dpi = 300, bg = "white")

kw_mp <- kruskal.test(Succ_Up_UCell ~ mp_subtype, data = seu_mp@meta.data)$p.value
p_6c <- ggplot(seu_mp@meta.data, aes(x = mp_subtype, y = Succ_Up_UCell, fill = mp_subtype)) +
  geom_violin(trim = TRUE, alpha = 0.78) +
  geom_boxplot(width = 0.16, fill = "white", outlier.shape = NA) +
  scale_fill_manual(values = mp_cols) +
  theme_bw(base_size = 11) +
  theme(
    legend.position = "none",
    axis.text.x     = element_text(angle = 20, hjust = 1, face = "bold", size = 9.5),
    plot.title      = element_text(face = "bold", hjust = 0.5, size = 11.5),
    plot.subtitle   = element_text(hjust = 0.5, size = 10, margin = margin(t = 2, b = 6))
  ) +
  labs(
    title    = "Succinylation-Associated Program across MP Subtypes",
    subtitle = sprintf("Kruskal-Wallis P = %.2e", kw_mp),
    x        = NULL,
    y        = "Succ_Up_UCell Score"
  )
ggsave("02_results/figures/Fig6C_MP_Subtype_SuccScore.png",
       p_6c, width = 6.8, height = 5.0, dpi = 300, bg = "white")

saveRDS(seu_mp, "02_results/tables/GSE136103_MP_subtypes.rds")

# Map fine MP annotations back onto full NPC atlas for CellChat v2 & spatial deconvolution
seu$cell_type_fine <- as.character(seu$cell_type)
seu$cell_type_fine[colnames(seu_mp)] <- as.character(seu_mp$mp_subtype)
saveRDS(seu, "02_results/tables/GSE136103_annotated_fine.rds")

# ------------------------------------------------------------------------------
# 3. Secondary Myeloid-to-Niche Co-expression Summary (8 Fibrotic Pairs; Fig. 6G)
# ------------------------------------------------------------------------------
message(">>> [3/3] Computing secondary MP-to-niche co-expression scores (Fig. 6G)...")
cir_obj <- subset(seu, subset = Condition == "Cirrhosis")
mat_c   <- LayerData(cir_obj, assay = "RNA", layer = "data")
grp_c   <- cir_obj$cell_type_fine

# Strictly 8 myeloid-to-niche fibrotic pairs (MIF->CD74/CD44 excluded as reverse CellChat v2 axes)
lr_pairs <- list(
  c("LGALS3", "ITGB1"),
  c("LGALS3", "LGALS3BP"),
  c("SPP1",   "ITGB1"),
  c("SPP1",   "CD44"),
  c("TGFB1",  "TGFBR2"),
  c("TGFB1",  "TGFBR1"),
  c("PDGFB",  "PDGFRB"),
  c("CCL2",   "CCR2")
)

srcs <- intersect(c("KC_MARCO_CD163", "SAMac_TREM2_CD9", "TMo_FCN1_S100A"), unique(grp_c))
tgts <- intersect(c("Mesenchymal_HSC", "Endothelial"), unique(grp_c))

mean_by_grp <- function(gene, g_vec) {
  sapply(g_vec, function(g) {
    idx <- which(grp_c == g)
    if (length(idx) == 0 || !(gene %in% rownames(mat_c))) return(0)
    mean(expm1(mat_c[gene, idx]))
  })
}

lr_rows <- list()
for (pr in lr_pairs) {
  lig   <- pr[1]; rec <- pr[2]
  l_vec <- mean_by_grp(lig, srcs)
  r_vec <- mean_by_grp(rec, tgts)
  for (s in srcs) {
    for (t in tgts) {
      score <- sqrt(max(l_vec[s], 0) * max(r_vec[t], 0))
      lr_rows[[length(lr_rows) + 1L]] <- data.frame(
        Pair      = paste0(lig, " -> ", rec),
        Source    = s,
        Target    = t,
        CommScore = score,
        stringsAsFactors = FALSE
      )
    }
  }
}
lr_df <- dplyr::bind_rows(lr_rows) %>%
  dplyr::mutate(
    Source = factor(Source, levels = c("KC_MARCO_CD163", "SAMac_TREM2_CD9", "TMo_FCN1_S100A")),
    Pair   = factor(Pair, levels = c(
      "CCL2 -> CCR2", "PDGFB -> PDGFRB", "TGFB1 -> TGFBR1", "TGFB1 -> TGFBR2",
      "SPP1 -> CD44", "SPP1 -> ITGB1", "LGALS3 -> LGALS3BP", "LGALS3 -> ITGB1"
    ))
  )
write.csv(lr_df, "02_results/tables/Cirrhosis_MP_to_Niche_LR_score.csv", row.names = FALSE)

p_6g <- ggplot(lr_df, aes(x = Source, y = Pair, size = CommScore, color = CommScore)) +
  geom_point() +
  facet_wrap(~ Target, ncol = 2) +
  scale_color_viridis_c(option = "magma") +
  scale_size_continuous(range = c(2.5, 8.5)) +
  theme_bw(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 25, hjust = 1, face = "bold", size = 9.5),
    axis.text.y = element_text(size = 9.5, face = "bold"),
    strip.text  = element_text(face = "bold", size = 10.5),
    plot.title  = element_text(face = "bold", hjust = 0.5, size = 12)
  ) +
  labs(
    title = "MP-to-Niche Ligand-Receptor Co-expression (Cirrhosis)",
    x     = "Source MP Subtype",
    y     = "Ligand -> Receptor",
    size  = "Score",
    color = "Score"
  )
ggsave("02_results/figures/Fig6G_MP_to_Niche_LR_Coexpression.png",
       p_6g, width = 9.8, height = 5.4, dpi = 300, bg = "white")

saveRDS(list(p_6a = p_6a, p_6b = p_6b, p_6c = p_6c, p_6g = p_6g),
        "02_results/tables/Step4A_Fig6_Panels_ABCG.rds")

rm(seu, seu_mp, cir_obj, mat_c, mp_mat, umap_df); gc(verbose = FALSE)
writeLines(capture.output(sessionInfo()), "02_results/logs/sessionInfo_04A.txt")
message("\n>>> Step 04A completed successfully (Fig. 6A-C, Fig. 6G & fine atlas saved).")
