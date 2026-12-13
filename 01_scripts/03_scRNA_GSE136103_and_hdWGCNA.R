# ==============================================================================
# 01_scripts/03_scRNA_GSE136103_and_hdWGCNA.R
# Step 3: Human Hepatic Non-Parenchymal Cell scRNA-seq Atlas (GSE136103; 60,721
#         NPCs in Seurat v5 + Harmony), FACS-Stratified Abundance Audit,
#         Succ_Up_UCell & Succ_Down_UCell Scoring, Canonical Regulator Audit,
#         and Mononuclear Phagocyte (MP) hdWGCNA (beta = 5; Fig. 4 & Fig. 5)
# ==============================================================================

rm(list = ls())
gc()
graphics.off()

suppressPackageStartupMessages({
  library(Seurat)
  library(harmony)
  library(UCell)
  library(WGCNA)
  library(hdWGCNA)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(Matrix)
})

allowWGCNAThreads(nThreads = min(4, max(1, parallel::detectCores() - 1)))
set.seed(2026)

dir.create("02_results/tables/TOM", recursive = TRUE, showWarnings = FALSE)
dir.create("02_results/figures",    recursive = TRUE, showWarnings = FALSE)
dir.create("02_results/logs",       recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 1. Unpack & Load Human Liver NPC Libraries from GSE136103_RAW.tar
# ------------------------------------------------------------------------------
tar_path   <- "00_raw_data/scRNA/GSE136103_RAW.tar"
unpack_dir <- "00_raw_data/scRNA/GSE136103_unpacked"

if (!dir.exists(unpack_dir) || length(list.files(unpack_dir)) == 0) {
  if (!file.exists(tar_path)) stop("Missing raw scRNA archive: ", tar_path)
  message(">>> [1/6] Extracting GSE136103_RAW.tar ...")
  dir.create(unpack_dir, recursive = TRUE, showWarnings = FALSE)
  untar(tar_path, exdir = unpack_dir)
}

all_files <- list.files(unpack_dir, full.names = TRUE)
mtx_files <- all_files[grepl("matrix\\.mtx", basename(all_files), ignore.case = TRUE)]
keep_idx  <- grepl("healthy|cirrhotic", basename(mtx_files), ignore.case = TRUE) &
  !grepl("mouse|blood|pbmc", basename(mtx_files), ignore.case = TRUE)
mtx_files <- sort(mtx_files[keep_idx])
if (length(mtx_files) == 0) stop("No human liver Healthy/Cirrhotic matrix.mtx files matched.")
message(">>> Detected human liver NPC libraries: ", length(mtx_files))

seu_list <- vector("list", length(mtx_files))
for (i in seq_along(mtx_files)) {
  mf     <- mtx_files[i]
  prefix <- sub("_?matrix\\.mtx(\\.gz)?$", "", basename(mf), ignore.case = TRUE)
  bf     <- all_files[startsWith(basename(all_files), prefix) & grepl("barcodes\\.tsv", basename(all_files), ignore.case = TRUE)][1]
  ff     <- all_files[startsWith(basename(all_files), prefix) & grepl("(genes|features)\\.tsv", basename(all_files), ignore.case = TRUE)][1]
  if (is.na(bf) || is.na(ff)) next

  f_preview <- read.delim(ff, header = FALSE, nrows = 3, stringsAsFactors = FALSE)
  f_col     <- if (ncol(f_preview) >= 2) 2 else 1

  cnt <- ReadMtx(mtx = mf, cells = bf, features = ff, feature.column = f_col)
  obj <- CreateSeuratObject(counts = cnt, project = prefix, min.cells = 3, min.features = 200)
  obj$orig.ident <- prefix
  obj$Condition  <- ifelse(grepl("cirrhotic", prefix, ignore.case = TRUE), "Cirrhosis", "Healthy")
  obj$Patient    <- sub("^GSM[0-9]+_([^_]+)_.*$", "\\1", prefix)
  obj$Fraction   <- ifelse(grepl("cd45\\+", prefix, ignore.case = TRUE), "CD45_Pos",
                           ifelse(grepl("cd45-", prefix, ignore.case = TRUE), "CD45_Neg", "Unsorted"))
  seu_list[[i]] <- obj
}
seu_list <- Filter(Negate(is.null), seu_list)

# ------------------------------------------------------------------------------
# 2. Merge, QC Filtering, Harmony Integration & Clustering (Seurat v5)
# ------------------------------------------------------------------------------
message("\n>>> [2/6] Merging libraries, applying QC (200<=nFeature<=6000, MT<25%), and Harmony integration...")
seu <- merge(seu_list[[1]], y = seu_list[-1], add.cell.ids = sapply(seu_list, function(x) x$orig.ident[1]))
rm(seu_list); gc()
seu <- JoinLayers(seu)

seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")
seu <- subset(seu, subset = nFeature_RNA >= 200 & nFeature_RNA <= 6000 & percent.mt < 25)
cat("Quality-controlled NPCs:", ncol(seu), "\n")
print(table(seu$Condition, seu$Fraction))

seu <- NormalizeData(seu, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
seu <- ScaleData(seu, features = VariableFeatures(seu), verbose = FALSE)
seu <- RunPCA(seu, features = VariableFeatures(seu), npcs = 30, verbose = FALSE)
seu <- RunHarmony(seu, group.by.vars = "orig.ident", reduction.use = "pca",
                  dims.use = 1:25, reduction.save = "harmony", verbose = FALSE)
seu <- RunUMAP(seu, reduction = "harmony", dims = 1:25, verbose = FALSE)
seu <- FindNeighbors(seu, reduction = "harmony", dims = 1:25, verbose = FALSE)
seu <- FindClusters(seu, resolution = 0.5, verbose = FALSE)

# ------------------------------------------------------------------------------
# 3. Canonical Lineage Annotation (Ramachandran et al., Nature 2019)
# ------------------------------------------------------------------------------
message("\n>>> [3/6] Annotating eight canonical hepatic NPC lineages...")
marker_list <- list(
  T_NK_cells               = c("CD3D", "CD3E", "NKG7", "GNLY", "KLRD1", "CCL5"),
  B_Plasma                 = c("MS4A1", "CD79A", "MZB1", "IGHG1", "JCHAIN"),
  MP_Macrophages           = c("CD68", "C1QA", "C1QB", "LYZ", "CD14", "FCGR3A", "TREM2", "CD9", "CD163", "MARCO"),
  Endothelial              = c("PECAM1", "CDH5", "VWF", "KDR", "PLVAP", "ACKR1", "CLEC4G"),
  Mesenchymal_HSC          = c("COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "PDGFRB", "PDGFRA", "ACTA2"),
  Epithelial_Cholangiocyte = c("EPCAM", "KRT19", "KRT7", "SOX9", "ALB", "APOA1"),
  Mast_cells               = c("TPSAB1", "TPSB2", "CPA3", "KIT"),
  pDC                      = c("LILRA4", "IL3RA", "CLEC4C", "GZMB")
)

data_mat  <- LayerData(seu, assay = "RNA", layer = "data")
cl_vec    <- as.character(seu$seurat_clusters)
cl_levels <- sort(unique(as.integer(cl_vec)))

score_mat <- sapply(names(marker_list), function(ct) {
  gs <- intersect(marker_list[[ct]], rownames(data_mat))
  if (length(gs) == 0) return(rep(0, length(cl_levels)))
  sub_m    <- data_mat[gs, , drop = FALSE]
  cl_means <- sapply(cl_levels, function(cl) Matrix::rowMeans(sub_m[, cl_vec == as.character(cl), drop = FALSE]))
  if (is.vector(cl_means)) cl_means <- matrix(cl_means, nrow = 1)
  row_z <- t(scale(t(cl_means)))
  row_z[is.na(row_z)] <- 0
  colMeans(row_z)
})
rownames(score_mat) <- as.character(cl_levels)
cl_to_ct <- setNames(colnames(score_mat)[max.col(score_mat, ties.method = "first")], rownames(score_mat))

seu$cell_type <- factor(unname(cl_to_ct[as.character(seu$seurat_clusters)]))
seu$Condition <- factor(seu$Condition, levels = c("Healthy", "Cirrhosis"))
Idents(seu)   <- "cell_type"

# Export strictly FACS-fraction-stratified lineage proportions (Table 2)
prop_strat_tbl <- seu@meta.data %>%
  dplyr::filter(Fraction %in% c("CD45_Pos", "CD45_Neg")) %>%
  dplyr::count(Fraction, Condition, cell_type) %>%
  dplyr::group_by(Fraction, Condition) %>%
  dplyr::mutate(Prop = n / sum(n), Pct = round(100 * Prop, 2)) %>%
  dplyr::ungroup()
write.csv(prop_strat_tbl, "02_results/tables/scRNA_FACS_Stratified_Proportions.csv", row.names = FALSE)

# ------------------------------------------------------------------------------
# 4. UCell Scoring (Succ_Up & Succ_Down), Regulator Audit & Final Fig. 4A-D
# ------------------------------------------------------------------------------
message("\n>>> [4/6] Computing Succ_Up_UCell, Succ_Down_UCell, and canonical regulator statistics...")
succ_deg        <- read.csv("02_results/tables/succinylation_DEGs_StrategyA.csv", stringsAsFactors = FALSE)
succ_up_genes   <- intersect(succ_deg$Gene[succ_deg$logFC > 0], rownames(seu))
succ_down_genes <- intersect(succ_deg$Gene[succ_deg$logFC < 0], rownames(seu))
succ_all_genes  <- intersect(succ_deg$Gene, rownames(seu))
samac_genes     <- intersect(c("TREM2", "CD9", "SPP1", "GPNMB", "LGALS3", "FABP5"), rownames(seu))

sig_list <- list(
  Succ_Up_UCell   = succ_up_genes,
  Succ_All_UCell  = succ_all_genes,
  SAMac_UCell     = samac_genes
)
seu <- AddModuleScore_UCell(seu, features = sig_list, assay = "RNA", name = "")

# Low-memory chunked Succ_Down_UCell (115 downregulated Succ-DEGs)
down_scores <- ScoreSignatures_UCell(
  matrix     = data_mat,
  features   = list(Succ_Down = succ_down_genes),
  chunk.size = 500,
  ncores     = 1,
  force.gc   = TRUE
)
seu$Succ_Down_UCell <- as.numeric(down_scores[, "Succ_Down_UCell"])
rm(down_scores); gc(verbose = FALSE)

succ_stat <- seu@meta.data %>%
  dplyr::group_by(cell_type) %>%
  dplyr::summarise(
    N_Healthy   = sum(Condition == "Healthy"),
    N_Cirrhosis = sum(Condition == "Cirrhosis"),
    Mean_H      = mean(Succ_Up_UCell[Condition == "Healthy"], na.rm = TRUE),
    Mean_C      = mean(Succ_Up_UCell[Condition == "Cirrhosis"], na.rm = TRUE),
    Delta       = Mean_C - Mean_H,
    Wilcox_P    = tryCatch(wilcox.test(Succ_Up_UCell ~ Condition)$p.value, error = function(e) NA_real_),
    .groups     = "drop"
  ) %>% dplyr::arrange(dplyr::desc(Mean_C))
write.csv(succ_stat, "02_results/tables/scRNA_Succ_UCell_by_CellType.csv", row.names = FALSE)

down_stat <- seu@meta.data %>%
  dplyr::group_by(cell_type) %>%
  dplyr::summarise(
    Mean_Healthy   = round(mean(Succ_Down_UCell[Condition == "Healthy"], na.rm = TRUE), 4),
    Mean_Cirrhosis = round(mean(Succ_Down_UCell[Condition == "Cirrhosis"], na.rm = TRUE), 4),
    Delta          = round(Mean_Cirrhosis - Mean_Healthy, 4),
    Wilcox_P       = signif(wilcox.test(Succ_Down_UCell ~ Condition)$p.value, 3),
    .groups        = "drop"
  )
write.csv(down_stat, "02_results/tables/scRNA_Succ_Down_UCell_by_CellType.csv", row.names = FALSE)

# Single-cell canonical succinylation regulators & PTCD3 audit (V3)
is_cirr <- seu$Condition == "Cirrhosis"
reg_sc  <- intersect(c("SIRT5", "OXCT1", "OGDH", "SUCLG1", "SUCLA2", "SUCLG2", "KAT2A", "PTCD3"), rownames(data_mat))
reg_sc_df <- do.call(rbind, lapply(reg_sc, function(g) {
  v <- as.numeric(data_mat[g, ])
  data.frame(
    Gene         = g,
    Pct_Healthy  = round(100 * mean(v[!is_cirr] > 0), 2),
    Pct_Cirr     = round(100 * mean(v[is_cirr] > 0), 2),
    Mean_Healthy = round(mean(v[!is_cirr]), 4),
    Mean_Cirr    = round(mean(v[is_cirr]), 4),
    Wilcox_P     = signif(wilcox.test(v[is_cirr], v[!is_cirr])$p.value, 3)
  )
}))
write.csv(reg_sc_df, "02_results/tables/scRNA_Canonical_Regulators_Stats.csv", row.names = FALSE)
rm(data_mat); gc(verbose = FALSE)

# Fig. 4A: UMAP + Condition (shuffled) + FACS-Stratified Composition
p_u1 <- DimPlot(seu, reduction = "umap", group.by = "cell_type",
                label = TRUE, repel = TRUE, label.size = 3.3, raster = FALSE, pt.size = 0.2) +
  NoLegend() +
  ggtitle("Human Liver NPC Atlas (GSE136103)") +
  theme(plot.title = element_text(face = "bold", hjust = 0.5))

p_u2 <- DimPlot(seu, reduction = "umap", group.by = "Condition",
                cols = c(Healthy = "#4DBBD5", Cirrhosis = "#E64B35"),
                shuffle = TRUE, seed = 2026, raster = FALSE, pt.size = 0.2) +
  ggtitle("Healthy vs Cirrhosis") +
  theme(plot.title = element_text(face = "bold", hjust = 0.5))

p_prop <- ggplot(prop_strat_tbl, aes(Condition, Prop, fill = cell_type)) +
  geom_col(width = 0.68, color = "white", linewidth = 0.25) +
  facet_wrap(~ Fraction, ncol = 2) +
  scale_y_continuous(labels = scales::percent_format()) +
  theme_bw(base_size = 11) +
  theme(
    strip.text  = element_text(face = "bold"),
    axis.text.x = element_text(angle = 25, hjust = 1),
    plot.title  = element_text(face = "bold", hjust = 0.5)
  ) +
  labs(title = "Composition by FACS Fraction", x = NULL, y = "Proportion", fill = "Cell Type")

ggsave("02_results/figures/Fig4A_scRNA_UMAP_Composition.png",
       (p_u1 | p_u2 | p_prop) + plot_layout(widths = c(1.1, 1.15, 1.15)),
       width = 16.5, height = 5.4, dpi = 300, bg = "white")

# Fig. 4B: Canonical Lineage Marker DotPlot
dot_markers <- intersect(
  c("CD3D", "NKG7", "MS4A1", "MZB1", "CD68", "C1QA", "TREM2", "CD9",
    "PECAM1", "PLVAP", "ACKR1", "COL1A1", "DCN", "PDGFRA", "EPCAM", "KRT19", "TPSAB1", "LILRA4"),
  rownames(seu)
)
p_dot_ct <- DotPlot(seu, features = dot_markers, group.by = "cell_type") +
  RotatedAxis() +
  scale_color_gradient2(low = "#2166AC", mid = "grey95", high = "#B2182B") +
  labs(title = "Canonical Lineage Markers across Annotated Cell Types (GSE136103)", x = NULL, y = NULL) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5),
        plot.background = element_rect(fill = "white", color = NA))
ggsave("02_results/figures/Fig4B_scRNA_Marker_DotPlot.png", p_dot_ct, width = 10.5, height = 5.4, dpi = 300, bg = "white")

# Fig. 4C: Condition-Stratified Core & Consensus Gene DotPlot (white background)
ct_order  <- levels(seu$cell_type)
lvls_comb <- as.vector(rbind(paste0(ct_order, "_Healthy"), paste0(ct_order, "_Cirrhosis")))
seu$ct_cond <- factor(paste0(seu$cell_type, "_", seu$Condition), levels = lvls_comb)
panel_genes <- intersect(
  c("DYNC1I2", "PTCD3", "STAT1", "CD74", "LGALS3", "DCN", "LUM", "MTHFD2", "ANXA4", "GIMAP4", "TREM2", "CD9"),
  rownames(seu)
)
p_4c <- DotPlot(seu, features = panel_genes, group.by = "ct_cond") +
  RotatedAxis() +
  scale_color_gradient2(low = "#2166AC", mid = "grey95", high = "#B2182B") +
  labs(title = "Cellular Localization of Core Succinylation Hub & Consensus Genes", x = NULL, y = NULL) +
  theme(
    plot.title       = element_text(face = "bold", hjust = 0.5, color = "black"),
    axis.text        = element_text(color = "black"),
    plot.background  = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA)
  )
ggsave("02_results/figures/Fig4C_CoreGenes_CellType_DotPlot.png", p_4c, width = 11.8, height = 7.4, dpi = 300, bg = "white")

# Fig. 4D: Succ_Up_UCell UMAP Projection & Lineage-Wise Boxplot
p_ucell_umap <- FeaturePlot(seu, features = "Succ_Up_UCell", reduction = "umap",
                            order = TRUE, raster = FALSE, pt.size = 0.25) +
  scale_color_viridis_c(option = "inferno") +
  ggtitle("Succinylation-Associated Program (UCell)") +
  theme(plot.title = element_text(face = "bold", hjust = 0.5))

p_ucell_box <- ggplot(seu@meta.data, aes(x = reorder(cell_type, Succ_Up_UCell, median),
                                         y = Succ_Up_UCell, fill = Condition)) +
  geom_boxplot(outlier.shape = NA, width = 0.65, position = position_dodge(0.75)) +
  scale_fill_manual(values = c(Healthy = "#4DBBD5", Cirrhosis = "#E64B35")) +
  coord_flip() +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5)) +
  labs(title = "Succ_Up_UCell Score across Lineages (Healthy vs Cirrhosis)",
       x = NULL, y = "Succ_Up_UCell Score")

ggsave("02_results/figures/Fig4D_Succ_UCell_Localization.png",
       p_ucell_umap | p_ucell_box, width = 13.5, height = 5.6, dpi = 300, bg = "white")

saveRDS(seu, "02_results/tables/GSE136103_annotated.rds")

# ------------------------------------------------------------------------------
# 5. Mononuclear Phagocyte (MP) hdWGCNA Co-expression Network (Fig. 5A-D)
# ------------------------------------------------------------------------------
target_ct <- "MP_Macrophages"
message("\n>>> [5/6] Running hdWGCNA on 11,004 mononuclear phagocytes (MP)...")
seu_mp <- subset(seu, subset = cell_type == target_ct)
rm(seu); gc()

seu_mp$cell_type        <- factor(as.character(seu_mp$cell_type))
seu_mp$Cirrhosis_Status <- ifelse(seu_mp$Condition == "Cirrhosis", 1, 0)

mp_data <- LayerData(seu_mp, assay = "RNA", layer = "data")
for (g in c("STAT1", "PTCD3", "DYNC1I2")) {
  if (g %in% rownames(mp_data)) seu_mp[[paste0(g, "_Expr")]] <- as.numeric(mp_data[g, ])
}

seu_mp <- SetupForWGCNA(seu_mp, gene_select = "fraction", fraction = 0.05, wgcna_name = "Succ_MP")
seu_mp <- MetacellsByGroups(
  seurat_obj  = seu_mp,
  group.by    = c("cell_type", "orig.ident"),
  reduction   = "harmony",
  k           = 25,
  max_shared  = 10,
  min_cells   = 50,
  ident.group = "cell_type"
)
seu_mp <- NormalizeMetacells(seu_mp)
seu_mp <- SetDatExpr(seu_mp, group_name = target_ct, group.by = "cell_type", assay = "RNA", layer = "data")
seu_mp <- TestSoftPowers(seu_mp, networkType = "signed")
ggsave("02_results/figures/Fig5A_hdWGCNA_SoftPower.png",
       wrap_plots(PlotSoftPowers(seu_mp), ncol = 2), width = 9.5, height = 7.5, dpi = 300, bg = "white")

seu_mp <- ConstructNetwork(
  seu_mp,
  soft_power          = NULL,
  tom_outdir          = "02_results/tables/TOM",
  tom_name            = "MP_Succ",
  overwrite_tom       = TRUE,
  store_tom_in_seurat = TRUE
)
graphics.off()
png("02_results/figures/Fig5B_hdWGCNA_Dendrogram.png", width = 2800, height = 1400, res = 300)
PlotDendrogram(seu_mp, main = "hdWGCNA Co-expression Dendrogram (MP)")
dev.off()

seu_mp <- ScaleData(seu_mp, features = GetWGCNAGenes(seu_mp), verbose = FALSE)
seu_mp <- ModuleEigengenes(seu_mp)
seu_mp <- ModuleConnectivity(seu_mp, group.by = "cell_type", group_name = target_ct)
seu_mp <- ResetModuleNames(seu_mp, new_name = "MP-M")

# Module-Trait Correlation (Fig. 5C) & Top-10 Hubs in Key Modules MP-M3, MP-M5, MP-M7 (Fig. 5D)
message(">>> [6/6] Computing module-trait correlations and Succ-DEG hub overlaps...")
traits_use <- intersect(
  c("Cirrhosis_Status", "Succ_Up_UCell", "SAMac_UCell", "STAT1_Expr", "PTCD3_Expr", "DYNC1I2_Expr"),
  colnames(seu_mp@meta.data)
)
seu_mp  <- ModuleTraitCorrelation(seu_mp, traits = traits_use, group.by = "cell_type")
mt_cor  <- GetModuleTraitCorrelation(seu_mp)
cor_mat <- as.matrix(mt_cor$cor$all_cells)
fdr_mat <- as.matrix(mt_cor$fdr$all_cells)

cor_long <- as.data.frame(cor_mat) %>%
  dplyr::mutate(Trait = rownames(cor_mat)) %>%
  tidyr::pivot_longer(-Trait, names_to = "Module", values_to = "Cor") %>%
  dplyr::left_join(
    as.data.frame(fdr_mat) %>%
      dplyr::mutate(Trait = rownames(fdr_mat)) %>%
      tidyr::pivot_longer(-Trait, names_to = "Module", values_to = "FDR"),
    by = c("Trait", "Module")
  ) %>%
  dplyr::mutate(
    Stars = dplyr::case_when(FDR < 0.001 ~ "***", FDR < 0.01 ~ "**", FDR < 0.05 ~ "*", TRUE ~ ""),
    Label = sprintf("%.2f\n%s", Cor, Stars)
  )

p_mt <- ggplot(cor_long, aes(x = Module, y = Trait, fill = Cor)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = Label), size = 3.3, lineheight = 0.9) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-1, 1)) +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1, face = "bold"),
        axis.text.y = element_text(face = "bold"),
        plot.title  = element_text(face = "bold", hjust = 0.5)) +
  labs(title = "hdWGCNA Module-Trait Correlation in Mononuclear Phagocytes (MP)",
       x = "Co-expression Module", y = NULL, fill = "Pearson r")
ggsave("02_results/figures/Fig5C_hdWGCNA_ModuleTrait_Heatmap.png", p_mt, width = 9.5, height = 5.2, dpi = 300, bg = "white")

modules_df <- GetModules(seu_mp) %>% dplyr::filter(module != "grey")
hub_df     <- GetHubGenes(seu_mp, n_hubs = 25)
ml_tab     <- read.csv("02_results/tables/ML_feature_selection_summary.csv", stringsAsFactors = FALSE)

overlap_df <- modules_df %>%
  dplyr::filter(gene_name %in% succ_deg$Gene) %>%
  dplyr::left_join(succ_deg[, c("Gene", "logFC", "adj.P.Val")], by = c("gene_name" = "Gene")) %>%
  dplyr::left_join(ml_tab[, c("Gene", "VoteCount")], by = c("gene_name" = "Gene")) %>%
  dplyr::left_join(
    hub_df %>% dplyr::mutate(Is_Top25_Hub = TRUE) %>% dplyr::select(gene_name, module, kME, Is_Top25_Hub),
    by = c("gene_name", "module")
  ) %>%
  dplyr::mutate(Is_Top25_Hub = ifelse(is.na(Is_Top25_Hub), FALSE, Is_Top25_Hub)) %>%
  dplyr::arrange(module, dplyr::desc(kME))

write.csv(modules_df, "02_results/tables/hdWGCNA_MP_all_modules.csv", row.names = FALSE)
write.csv(hub_df,     "02_results/tables/hdWGCNA_MP_top25_hub_genes.csv", row.names = FALSE)
write.csv(overlap_df, "02_results/tables/hdWGCNA_MP_SuccDEG_overlap.csv", row.names = FALSE)
saveRDS(seu_mp,       "02_results/tables/GSE136103_MP_hdWGCNA.rds")

focus_mods <- intersect(c("MP-M3", "MP-M5", "MP-M7"), unique(hub_df$module))
hub_plot_df <- hub_df %>%
  dplyr::filter(module %in% focus_mods) %>%
  dplyr::group_by(module) %>%
  dplyr::slice_head(n = 10) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(
    module     = factor(module, levels = focus_mods),
    Is_SuccDEG = ifelse(gene_name %in% succ_deg$Gene, "Succ-DEG", "Other")
  )

p_hub_kme <- ggplot(hub_plot_df, aes(x = reorder(gene_name, kME), y = kME, fill = Is_SuccDEG)) +
  geom_col(width = 0.72) +
  coord_flip() +
  facet_wrap(~ module, scales = "free_y", ncol = length(focus_mods)) +
  scale_fill_manual(values = c("Succ-DEG" = "#E64B35", "Other" = "#4DBBD5")) +
  theme_bw(base_size = 11) +
  theme(strip.text = element_text(face = "bold"),
        plot.title = element_text(face = "bold", hjust = 0.5)) +
  labs(title = "Top 10 Hub Genes (kME) in Key Succinylation-Associated MP Modules",
       x = NULL, y = "Module Membership (kME)", fill = "Bulk Overlap")
ggsave("02_results/figures/Fig5D_hdWGCNA_TopHub_kME.png", p_hub_kme, width = 11.8, height = 4.8, dpi = 300, bg = "white")

rm(seu_mp, mp_data); gc(verbose = FALSE)
writeLines(capture.output(sessionInfo()), "02_results/logs/sessionInfo_03.txt")
message("\n>>> Step 03 completed successfully (Fig. 4-5, FACS stratification, Succ_Down_UCell & hdWGCNA saved).")
