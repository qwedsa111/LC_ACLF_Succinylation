# ==============================================================================
# 01_scripts/04B_CellChat_v2_Fig6_and_FigS1.R
# Step 4B: Bidirectional CellChat v2 Signaling Modeling (Healthy vs Cirrhosis),
#          Fig. 6D-F, Complete 300 dpi Composite Figure_6.png, and
#          Additional_file_1_Figure_S1.png (RankNet S1A + Reverse Niche-to-MP S1B)
# ==============================================================================

rm(list = ls())
gc()
graphics.off()

suppressPackageStartupMessages({
  library(Seurat)
  library(CellChat)
  library(ComplexHeatmap)
  library(png)
  library(grid)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

set.seed(2026)
dir.create("02_results/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("02_results/tables",  recursive = TRUE, showWarnings = FALSE)
dir.create("02_results/logs",    recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 1. Build & Compare CellChat v2 Networks (Healthy vs Cirrhosis)
# ------------------------------------------------------------------------------
message(">>> [1/4] Loading GSE136103_annotated_fine.rds ...")
seu <- readRDS("02_results/tables/GSE136103_annotated_fine.rds")
seu$cell_type_fine <- factor(seu$cell_type_fine)

CellChatDB.use <- subsetDB(CellChatDB.human)

run_cellchat_one <- function(seu_obj, cond_label) {
  message(">>> Computing CellChat v2 network: ", cond_label)
  sub_obj <- subset(seu_obj, subset = Condition == cond_label)
  data_in <- LayerData(sub_obj, assay = "RNA", layer = "data")
  meta_in <- sub_obj@meta.data[, c("cell_type_fine", "orig.ident"), drop = FALSE]
  meta_in$labels <- droplevels(factor(meta_in$cell_type_fine))

  cc <- createCellChat(object = data_in, meta = meta_in, group.by = "labels")
  cc@DB <- CellChatDB.use
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc, do.fast = FALSE)
  cc <- identifyOverExpressedInteractions(cc)
  # population.size = FALSE avoids bias from separate CD45-/CD45+ FACS fractions
  cc <- computeCommunProb(cc, type = "triMean", population.size = FALSE)
  cc <- filterCommunication(cc, min.cells = 10)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)
  cc <- netAnalysis_computeCentrality(cc, slot.name = "netP")
  cc
}

message(">>> [2/4] Running CellChat v2 for Healthy and Cirrhosis ...")
cc_H <- run_cellchat_one(seu, "Healthy")
cc_C <- run_cellchat_one(seu, "Cirrhosis")
rm(seu); gc(verbose = FALSE)

if (!setequal(levels(cc_H@idents), levels(cc_C@idents))) {
  common_groups <- union(levels(cc_H@idents), levels(cc_C@idents))
  cc_H <- liftCellChat(cc_H, group.new = common_groups)
  cc_C <- liftCellChat(cc_C, group.new = common_groups)
}

cc_merged <- mergeCellChat(list(Healthy = cc_H, Cirrhosis = cc_C), add.names = c("Healthy", "Cirrhosis"))
saveRDS(list(Healthy = cc_H, Cirrhosis = cc_C, Merged = cc_merged),
        "02_results/tables/Step4_CellChat_Healthy_vs_Cirrhosis.rds")

# ------------------------------------------------------------------------------
# 2. Export Forward & Reverse Communication Tables and Plot Fig. 6D-F
# ------------------------------------------------------------------------------
message(">>> [3/4] Generating Fig. 6D-F and Fig. S1A-B ...")
src_mp    <- intersect(c("SAMac_TREM2_CD9", "TMo_FCN1_S100A", "KC_MARCO_CD163"), levels(cc_C@idents))
tgt_niche <- intersect(c("Mesenchymal_HSC", "Endothelial"), levels(cc_C@idents))

df_lr_C  <- subsetCommunication(cc_C, sources.use = src_mp,    targets.use = tgt_niche)
df_lr_H  <- subsetCommunication(cc_H, sources.use = src_mp,    targets.use = tgt_niche)
df_rev_C <- subsetCommunication(cc_C, sources.use = tgt_niche, targets.use = src_mp)
write.csv(df_lr_C,  "02_results/tables/CellChat_Cirrhosis_MP_to_Niche_LR.csv", row.names = FALSE)
write.csv(df_lr_H,  "02_results/tables/CellChat_Healthy_MP_to_Niche_LR.csv",   row.names = FALSE)
write.csv(df_rev_C, "02_results/tables/CellChat_Cirrhosis_Niche_to_MP_LR.csv", row.names = FALSE)

p_ci1 <- compareInteractions(cc_merged, show.legend = FALSE, group = c(1, 2),
                             color.use = c("#4DBBD5", "#E64B35"), size.text = 11) +
  ggtitle("Total Interactions") +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 12))
p_ci2 <- compareInteractions(cc_merged, show.legend = FALSE, group = c(1, 2),
                             measure = "weight", color.use = c("#4DBBD5", "#E64B35"), size.text = 11) +
  ggtitle("Interaction Strength") +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 12))
p_6d <- p_ci1 | p_ci2
ggsave("02_results/figures/Fig6D_CellChat_Total_Interactions.png",
       p_6d, width = 7.4, height = 4.4, dpi = 300, bg = "white")

hm_file <- "02_results/figures/Fig6E_CellChat_Diff_Heatmap.png"
png(hm_file, width = 2800, height = 1650, res = 300)
ht1 <- netVisual_heatmap(cc_merged, measure = "count",  color.heatmap = c("#2166AC", "#B2182B"),
                         font.size = 9, font.size.title = 11)
ht2 <- netVisual_heatmap(cc_merged, measure = "weight", color.heatmap = c("#2166AC", "#B2182B"),
                         font.size = 9, font.size.title = 11)
ComplexHeatmap::draw(ht1 + ht2, ht_gap = grid::unit(0.7, "cm"))
dev.off()

# Fig. 6F: Cirrhosis-Increased Forward Signaling (MP -> HSC / Endothelial; 11 pairs)
focus_pathways <- intersect(
  c("CypA", "GALECTIN", "CD99", "CCL", "CXCL", "TWEAK", "PDGF", "PECAM1", "SELL"),
  unique(df_lr_C$pathway_name)
)
p_6f <- netVisual_bubble(
  cc_merged,
  sources.use     = src_mp,
  targets.use     = tgt_niche,
  signaling       = focus_pathways,
  comparison      = c(1, 2),
  max.dataset     = 2,
  title.name      = "Increased MP-to-Niche Signaling (Cirrhosis vs Healthy)",
  angle.x         = 45,
  font.size       = 10.5,
  font.size.title = 12,
  remove.isolate  = TRUE
) + theme(
  plot.title      = element_text(face = "bold", hjust = 0.5, size = 12),
  axis.text.x     = element_text(size = 8.5),
  axis.text.y     = element_text(size = 9.5),
  plot.background = element_rect(fill = "white", color = NA)
)
ggsave("02_results/figures/Fig6F_CellChat_MP_to_Niche_Bubble.png",
       p_6f, width = 10.8, height = 6.8, dpi = 300, bg = "white")

# Fig. S1A: Global RankNet Pathway Information Flow
p_rn1 <- rankNet(cc_merged, mode = "comparison", stacked = TRUE,  do.stat = TRUE,
                 color.use = c("#4DBBD5", "#E64B35"))
p_rn2 <- rankNet(cc_merged, mode = "comparison", stacked = FALSE, do.stat = TRUE,
                 color.use = c("#4DBBD5", "#E64B35"))
s1a_file <- "02_results/figures/FigS1A_CellChat_RankNet_Pathways.png"
ggsave(s1a_file, p_rn1 | p_rn2, width = 12.2, height = 8.2, dpi = 300, bg = "white")

# Fig. S1B: Cirrhosis-Increased Reverse Signaling (HSC / Endothelial -> MP; includes APP-SORL1)
rev_pathways <- intersect(
  c("MIF", "APP", "COLLAGEN", "FN1", "LAMININ", "ANNEXIN", "GALECTIN", "MK", "CD99"),
  unique(df_rev_C$pathway_name)
)
p_s1b <- netVisual_bubble(
  cc_merged,
  sources.use     = tgt_niche,
  targets.use     = src_mp,
  signaling       = rev_pathways,
  comparison      = c(1, 2),
  max.dataset     = 2,
  title.name      = "Increased Fibrotic Niche-to-MP Signaling (Cirrhosis vs Healthy)",
  angle.x         = 45,
  font.size       = 10,
  font.size.title = 12,
  remove.isolate  = TRUE
) + theme(
  plot.title      = element_text(face = "bold", hjust = 0.5, size = 12),
  plot.background = element_rect(fill = "white", color = NA)
)
s1b_file <- "02_results/figures/FigS1B_CellChat_Niche_to_MP_Bubble.png"
ggsave(s1b_file, p_s1b, width = 12.2, height = 8.6, dpi = 300, bg = "white")

# ------------------------------------------------------------------------------
# 3. Assemble Complete 300 dpi Figure_6.png & Additional_file_1_Figure_S1.png
# ------------------------------------------------------------------------------
message(">>> [4/4] Assembling composite Figure_6.png and Additional_file_1_Figure_S1.png ...")
if (file.exists("02_results/tables/Step4A_Fig6_Panels_ABCG.rds")) {
  p4a     <- readRDS("02_results/tables/Step4A_Fig6_Panels_ABCG.rds")
  hm_img  <- png::readPNG(hm_file)
  p_6e_gg <- patchwork::wrap_elements(full = grid::rasterGrob(hm_img, interpolate = TRUE))

  row1 <- wrap_elements(full = p4a$p_6a)
  row2 <- wrap_plots(p4a$p_6b, p4a$p_6c, ncol = 2, widths = c(1.55, 1.0))
  row3 <- wrap_plots(wrap_elements(full = p_6d), p_6e_gg, ncol = 2, widths = c(0.68, 1.52))
  row4 <- wrap_plots(wrap_elements(full = p_6f), wrap_elements(full = p4a$p_6g), ncol = 2, widths = c(1.18, 1.0))

  fig6_full <- wrap_plots(row1, row2, row3, row4, ncol = 1, heights = c(1.0, 0.95, 1.02, 1.15)) +
    plot_annotation(tag_levels = "A") &
    theme(plot.tag = element_text(size = 16, face = "bold"))

  ggsave("02_results/figures/Figure_6.png",
         fig6_full, width = 18.5, height = 23.0, dpi = 300, bg = "white")
}

img_a <- png::readPNG(s1a_file, native = TRUE)
img_b <- png::readPNG(s1b_file, native = TRUE)
ra    <- dim(img_a)[1] / dim(img_a)[2]
rb    <- dim(img_b)[1] / dim(img_b)[2]
p_s1_full <- wrap_plots(
  wrap_elements(full = grid::rasterGrob(img_a, interpolate = TRUE)),
  wrap_elements(full = grid::rasterGrob(img_b, interpolate = TRUE)),
  ncol = 1, heights = c(ra, rb)
) + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 16, face = "bold"))

ggsave("02_results/figures/Additional_file_1_Figure_S1.png",
       p_s1_full, width = 12.2, height = min(12.2 * (ra + rb), 18.0), dpi = 300, bg = "white")

rm(cc_H, cc_C, cc_merged); gc(verbose = FALSE)
writeLines(capture.output(sessionInfo()), "02_results/logs/sessionInfo_04B.txt")
message("\n>>> Step 04B completed successfully (Figure_6.png & Additional_file_1_Figure_S1.png saved).")
