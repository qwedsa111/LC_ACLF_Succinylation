# ==============================================================================
# 01_scripts/05_Spatial_GSE278662_Validation.R
# Step 5: Orthogonal 10x Visium CytAssist Spatial Transcriptomics & 31-Plex
#         Spatial Proteomics Validation (GSE278662; 14,006 spots across 4 slices),
#         Per-Slice Donor Summary, Strict Non-Overlapping Sensitivity Analysis,
#         Anchor-Transfer Deconvolution, and Figs. 7, 8 & Additional file 2 (Fig. S2)
# ==============================================================================

Sys.setenv(HDF5_USE_FILE_LOCKING = "FALSE")
rm(list = ls())
gc()
graphics.off()

suppressPackageStartupMessages({
  library(png)
  library(R.utils)
  library(hdf5r)
  library(Seurat)
  library(UCell)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(Matrix)
  library(viridis)
})

set.seed(2026)
dir.create("02_results/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("02_results/tables",  recursive = TRUE, showWarnings = FALSE)
dir.create("02_results/logs",    recursive = TRUE, showWarnings = FALSE)

# Cross-platform case-safe path detection (Windows / Linux / macOS)
root_dir <- if (dir.exists("00_raw_data/Spatial/GSE278662")) {
  "00_raw_data/Spatial/GSE278662"
} else if (dir.exists("00_raw_data/spatial/GSE278662")) {
  "00_raw_data/spatial/GSE278662"
} else {
  stop("Missing GSE278662 raw directory under 00_raw_data/Spatial/GSE278662")
}

samples  <- c("N123", "N126", "Sah73", "Sah80")
cond_map <- c(N123 = "Control", N126 = "Control", Sah73 = "AH", Sah80 = "AH")

# ------------------------------------------------------------------------------
# 1. Local Dual-Modality Visium CytAssist Reader (Gene Expression + 31 Proteins)
# ------------------------------------------------------------------------------
message(">>> [1/7] Reading GSE278662 dual-modality Visium CytAssist slices...")

stream_gunzip <- function(gz_file, out_file) {
  con_in  <- gzfile(gz_file, open = "rb")
  on.exit(close(con_in), add = TRUE)
  con_out <- file(out_file, open = "wb")
  on.exit(close(con_out), add = TRUE)
  repeat {
    buf <- readBin(con_in, what = "raw", n = 1048576L)
    if (length(buf) == 0L) break
    writeBin(buf, con_out)
  }
  invisible(TRUE)
}

extract_h5_for_sample <- function(s_dir, s) {
  dl_gz  <- file.path(s_dir, paste0("GSE278662_", s, "_raw_feature_bc_matrix.h5.gz"))
  std_gz <- file.path(s_dir, "raw_feature_bc_matrix.h5.gz")
  std_h5 <- file.path(s_dir, "raw_feature_bc_matrix.h5")

  if (file.exists(dl_gz) && !is.na(file.info(dl_gz)$size) && file.info(dl_gz)$size > 1e6) {
    tmp_out <- file.path(tempdir(), paste0(s, "_new_extract.h5"))
    if (file.exists(tmp_out)) file.remove(tmp_out)
    ok <- tryCatch({
      R.utils::gunzip(dl_gz, destname = tmp_out, remove = FALSE, overwrite = TRUE)
      file.exists(tmp_out) && !is.na(file.info(tmp_out)$size) && file.info(tmp_out)$size > 1e6
    }, error = function(e) FALSE)
    if (!ok) {
      ok <- tryCatch({
        stream_gunzip(dl_gz, tmp_out)
        file.exists(tmp_out) && !is.na(file.info(tmp_out)$size) && file.info(tmp_out)$size > 1e6
      }, error = function(e) FALSE)
    }
    if (ok) {
      if (file.exists(std_h5)) file.remove(std_h5)
      file.copy(tmp_out, std_h5, overwrite = TRUE)
    }
  } else if ((!file.exists(std_h5) || is.na(file.info(std_h5)$size) || file.info(std_h5)$size < 1e6) &&
             file.exists(std_gz) && !is.na(file.info(std_gz)$size) && file.info(std_gz)$size > 1e6) {
    tryCatch(stream_gunzip(std_gz, std_h5), error = function(e) NULL)
  }
  std_h5
}

guarantee_lowres_png <- function(sp_dir, s) {
  low_fp  <- file.path(sp_dir, "tissue_lowres_image.png")
  low_gz  <- file.path(sp_dir, "tissue_lowres_image.png.gz")
  high_fp <- file.path(sp_dir, "tissue_hires_image.png")
  high_gz <- file.path(sp_dir, "tissue_hires_image.png.gz")

  is_valid_png <- function(fp) {
    if (!file.exists(fp) || is.na(file.info(fp)$size) || file.info(fp)$size < 100) return(FALSE)
    img_obj <- tryCatch(png::readPNG(fp), error = function(e) NULL)
    !is.null(img_obj) && length(dim(img_obj)) >= 2
  }
  if (!is_valid_png(low_fp) && file.exists(low_gz)) tryCatch(stream_gunzip(low_gz, low_fp), error = function(e) NULL)
  if (!is_valid_png(low_fp)) {
    if (!is_valid_png(high_fp) && file.exists(high_gz)) tryCatch(stream_gunzip(high_gz, high_fp), error = function(e) NULL)
    if (is_valid_png(high_fp)) {
      hi_img <- png::readPNG(high_fp)
      nr <- nrow(hi_img); nc <- ncol(hi_img)
      idx_r  <- seq(1L, nr, by = max(1L, as.integer(round(nr / 600))))
      idx_c  <- seq(1L, nc, by = max(1L, as.integer(round(nc / 600))))
      lo_img <- if (length(dim(hi_img)) == 3L) hi_img[idx_r, idx_c, , drop = FALSE] else hi_img[idx_r, idx_c, drop = FALSE]
      png::writePNG(lo_img, low_fp)
    }
  }
  if (!is_valid_png(low_fp)) png::writePNG(array(0.96, dim = c(600L, 600L, 3L)), low_fp)
}

read_visium_local <- function(s) {
  s_dir  <- file.path(root_dir, s)
  sp_dir <- file.path(s_dir, "spatial")
  std_h5 <- extract_h5_for_sample(s_dir, s)
  pos_fp <- file.path(sp_dir, "tissue_positions.csv")

  if (!file.exists(std_h5) || is.na(file.info(std_h5)$size) || file.info(std_h5)$size < 1e6) {
    stop("Missing or incomplete HDF5 matrix for sample ", s, ": ", std_h5)
  }
  guarantee_lowres_png(sp_dir, s)

  tmp_h5 <- file.path(tempdir(), paste0("GSE278662_", s, "_raw_feature_bc_matrix.h5"))
  file.copy(std_h5, tmp_h5, overwrite = TRUE)

  raw_h5 <- Read10X_h5(tmp_h5)
  if (is.list(raw_h5)) {
    rna_mat  <- raw_h5[["Gene Expression"]]
    prot_key <- setdiff(names(raw_h5), "Gene Expression")[1]
    prot_mat <- raw_h5[[prot_key]]
  } else {
    rna_mat  <- raw_h5
    prot_mat <- NULL
  }

  pos_df <- read.csv(pos_fp, stringsAsFactors = FALSE)
  if (!("in_tissue" %in% colnames(pos_df))) {
    pos_df <- read.csv(pos_fp, header = FALSE, stringsAsFactors = FALSE)
    colnames(pos_df)[1:6] <- c("barcode", "in_tissue", "array_row", "array_col",
                               "pxl_row_in_fullres", "pxl_col_in_fullres")
  }
  in_bc   <- pos_df$barcode[pos_df$in_tissue == 1]
  keep_bc <- intersect(in_bc, colnames(rna_mat))
  rna_sub <- rna_mat[, keep_bc, drop = FALSE]

  # Retain tissue-covered spots with >= 100 RNA UMIs and >= 100 detected genes
  valid_spots <- colnames(rna_sub)[Matrix::colSums(rna_sub) >= 100 & Matrix::colSums(rna_sub > 0) >= 100]
  rna_sub     <- rna_sub[, valid_spots, drop = FALSE]

  obj <- CreateSeuratObject(counts = rna_sub, assay = "Spatial", project = s)
  obj$Sample    <- s
  obj$Condition <- cond_map[[s]]

  # Exclude four murine/rat IgG isotype controls, retaining 31 human spatial proteins
  if (!is.null(prot_mat)) {
    keep_prots <- rownames(prot_mat)[!grepl("^(mouse|rat)_IgG", rownames(prot_mat), ignore.case = TRUE)]
    obj[["Protein"]] <- CreateAssayObject(counts = prot_mat[keep_prots, valid_spots, drop = FALSE])
  }

  img <- Read10X_Image(image.dir = sp_dir, image.name = "tissue_lowres_image.png",
                       assay = "Spatial", slice = s, filter.matrix = TRUE)
  DefaultAssay(img) <- "Spatial"
  obj[[s]] <- img[Cells(obj)]

  message(sprintf("  [%s | %s] QC spots: %d | RNA genes: %d | Human proteins: %d",
                  s, cond_map[[s]], ncol(obj), nrow(obj[["Spatial"]]),
                  if ("Protein" %in% Assays(obj)) nrow(obj[["Protein"]]) else 0))
  obj
}

obj_list <- lapply(samples, read_visium_local)
names(obj_list) <- samples
sp <- merge(obj_list[[1]], y = obj_list[-1], add.cell.ids = samples, project = "GSE278662")
rm(obj_list); gc(verbose = FALSE)

sp <- JoinLayers(sp, assay = "Spatial")
sp$Sample    <- factor(sp$Sample, levels = samples)
sp$Condition <- factor(sp$Condition, levels = c("Control", "AH"))

DefaultAssay(sp) <- "Spatial"
sp <- NormalizeData(sp, assay = "Spatial", normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
if ("Protein" %in% Assays(sp)) {
  tryCatch(sp <- JoinLayers(sp, assay = "Protein"), error = function(e) NULL)
  sp <- NormalizeData(sp, assay = "Protein", normalization.method = "CLR", margin = 2, verbose = FALSE)
}

# ------------------------------------------------------------------------------
# 2. Compute Four Spatial RNA UCell Signatures (Succ_Up, Fibrosis_Niche, SAMac_Sig, Endo_Scar)
# ------------------------------------------------------------------------------
message("\n>>> [2/7] Computing four spatial RNA UCell signatures...")
succ_deg      <- read.csv("02_results/tables/succinylation_DEGs_StrategyA.csv", stringsAsFactors = FALSE)
succ_up_genes <- intersect(succ_deg$Gene[succ_deg$logFC > 0], rownames(sp[["Spatial"]]))

fib_genes   <- intersect(c("COL1A1", "COL1A2", "COL3A1", "ACTA2", "TIMP1", "DCN", "LUM", "FN1", "VIM", "LOXL2"), rownames(sp))
samac_genes <- intersect(c("TREM2", "CD9", "SPP1", "GPNMB", "LGALS3", "FABP5", "CD74", "APOE"), rownames(sp))
endo_genes  <- intersect(c("PECAM1", "PLVAP", "ACKR1", "CD34", "VWF", "COL4A1", "COL4A2"), rownames(sp))

sp_sigs <- list(
  Succ_Up        = succ_up_genes,
  Fibrosis_Niche = fib_genes,
  SAMac_Sig      = samac_genes,
  Endo_Scar      = endo_genes
)
sp <- AddModuleScore_UCell(sp, features = sp_sigs, assay = "Spatial", slot = "data", name = "_UCell")

# ------------------------------------------------------------------------------
# 3. Seurat Anchor-Transfer Deconvolution from GSE136103 Fine Atlas
# ------------------------------------------------------------------------------
message("\n>>> [3/7] Projecting GSE136103 fine lineages onto GSE278662 spatial spots...")
ref_sc <- readRDS("02_results/tables/GSE136103_annotated_fine.rds")
ref_sc$cell_type_fine <- as.character(ref_sc$cell_type_fine)
Idents(ref_sc) <- "cell_type_fine"
sub_cells <- unlist(lapply(unique(ref_sc$cell_type_fine), function(ct) {
  cs <- WhichCells(ref_sc, idents = ct)
  if (length(cs) > 800) sample(cs, 800) else cs
}))
ref_sub <- subset(ref_sc, cells = sub_cells)
rm(ref_sc); gc(verbose = FALSE)

DefaultAssay(ref_sub) <- "RNA"
tryCatch(ref_sub <- JoinLayers(ref_sub, assay = "RNA"), error = function(e) NULL)
ref_sub <- NormalizeData(ref_sub, verbose = FALSE)
ref_sub <- FindVariableFeatures(ref_sub, nfeatures = 3000, verbose = FALSE)
ref_sub <- ScaleData(ref_sub, verbose = FALSE)
ref_sub <- RunPCA(ref_sub, npcs = 30, verbose = FALSE)

DefaultAssay(sp) <- "Spatial"
sp <- FindVariableFeatures(sp, nfeatures = 3000, verbose = FALSE)
anchors  <- FindTransferAnchors(reference = ref_sub, query = sp, normalization.method = "LogNormalize",
                                reference.assay = "RNA", query.assay = "Spatial", dims = 1:30, verbose = FALSE)
pred_mat <- TransferData(anchorset = anchors, refdata = ref_sub$cell_type_fine, dims = 1:30, verbose = FALSE)

score_cols <- setdiff(grep("^prediction\\.score\\.", colnames(pred_mat), value = TRUE), "prediction.score.max")
for (sc in score_cols) {
  clean_nm <- paste0("pred_", gsub("\\.", "_", gsub("^prediction\\.score\\.", "", sc)))
  sp@meta.data[[clean_nm]] <- pred_mat[colnames(sp), sc]
}
sp$pred_dominant_ct <- pred_mat[colnames(sp), "predicted.id"]
rm(ref_sub, anchors, pred_mat); gc(verbose = FALSE)

# ------------------------------------------------------------------------------
# 4. Per-Slice Donor Statistics & Strict Non-Overlapping Sensitivity Analysis (V3)
# ------------------------------------------------------------------------------
message("\n>>> [4/7] Running per-slice statistics and strict non-overlapping sensitivity analysis...")
stat_feats <- c("Succ_Up_UCell", "Fibrosis_Niche_UCell", "SAMac_Sig_UCell", "Endo_Scar_UCell")

per_slice_df <- sp@meta.data %>%
  dplyr::group_by(Sample, Condition) %>%
  dplyr::summarise(
    N_Spots = dplyr::n(),
    dplyr::across(all_of(stat_feats), list(mean = ~round(mean(.x), 4), median = ~round(median(.x), 4))),
    .groups = "drop"
  )
write.csv(per_slice_df, "02_results/tables/Spatial_PerSlice_Summary.csv", row.names = FALSE)

per_slice_cor <- do.call(rbind, lapply(c("Sah73", "Sah80"), function(s) {
  sub_md <- sp@meta.data[sp$Sample == s, ]
  do.call(rbind, lapply(stat_feats[-1], function(sig) {
    ct <- suppressWarnings(cor.test(sub_md$Succ_Up_UCell, sub_md[[sig]], method = "spearman", exact = FALSE))
    data.frame(Sample = s, Signature = sig, Spearman_rho = round(unname(ct$estimate), 3),
               P_value = ct$p.value, stringsAsFactors = FALSE)
  }))
}))
write.csv(per_slice_cor, "02_results/tables/Spatial_PerSlice_Spearman.csv", row.names = FALSE)

# Strict non-overlapping sensitivity analysis on AH spots (low-memory sparse chunking)
ah_cells  <- colnames(sp)[sp$Condition == "AH"]
hub_genes <- intersect(c("COL1A1", "CD74", "LGALS3", "APP", "DYNC1I2", "CD99",
                         "MIF", "BSG", "STAT1", "PPIA", "TREM2", "PTCD3"), rownames(sp))
sp_mat_ah <- LayerData(sp, assay = "Spatial", layer = "data")[, ah_cells, drop = FALSE]
ah_md     <- sp@meta.data[ah_cells, c("Sample", "Condition", stat_feats)]

noov_list <- list(
  SuccUp_noFib   = setdiff(succ_up_genes, fib_genes),
  SuccUp_noSAMac = setdiff(succ_up_genes, samac_genes),
  SuccUp_noEndo  = setdiff(succ_up_genes, endo_genes),
  SuccUp_noHubs  = setdiff(succ_up_genes, hub_genes)
)
scores_noov <- ScoreSignatures_UCell(
  matrix     = sp_mat_ah,
  features   = noov_list,
  chunk.size = 100,
  ncores     = 1,
  force.gc   = TRUE
)

pairs_noov <- list(
  c("SuccUp_noFib_UCell",   "Fibrosis_Niche_UCell"),
  c("SuccUp_noSAMac_UCell", "SAMac_Sig_UCell"),
  c("SuccUp_noEndo_UCell",  "Endo_Scar_UCell")
)
noov_sig_df <- do.call(rbind, lapply(pairs_noov, function(p) {
  v1  <- as.numeric(scores_noov[, p[1]])
  v2  <- as.numeric(ah_md[[p[2]]])
  i73 <- which(ah_md$Sample == "Sah73")
  i80 <- which(ah_md$Sample == "Sah80")
  c_all <- suppressWarnings(cor.test(v1, v2, method = "spearman", exact = FALSE))
  c_73  <- suppressWarnings(cor.test(v1[i73], v2[i73], method = "spearman", exact = FALSE))
  c_80  <- suppressWarnings(cor.test(v1[i80], v2[i80], method = "spearman", exact = FALSE))
  data.frame(
    NonOverlap_Score = p[1], Target_Signature = p[2],
    AH_Pooled_rho = round(unname(c_all$estimate), 3), AH_Pooled_P = c_all$p.value,
    Sah73_rho = round(unname(c_73$estimate), 3), Sah80_rho = round(unname(c_80$estimate), 3),
    stringsAsFactors = FALSE
  )
}))
write.csv(noov_sig_df, "02_results/tables/Spatial_NonOverlapping_Sensitivity.csv", row.names = FALSE)

v_nohub <- as.numeric(scores_noov[, "SuccUp_noHubs_UCell"])
noov_hub_df <- do.call(rbind, lapply(hub_genes, function(g) {
  ct <- suppressWarnings(cor.test(v_nohub, as.numeric(sp_mat_ah[g, ]), method = "spearman", exact = FALSE))
  data.frame(Gene = g, rho_non_overlap = round(unname(ct$estimate), 3), P_value = ct$p.value, stringsAsFactors = FALSE)
}))
write.csv(noov_hub_df, "02_results/tables/Spatial_NonOverlapping_12HubGenes.csv", row.names = FALSE)
rm(sp_mat_ah, scores_noov); gc(verbose = FALSE)

# ------------------------------------------------------------------------------
# 5. Spatial Row Helper & Fig. 7A-B + Additional file 2 (Fig. S2)
# ------------------------------------------------------------------------------
plot_4slice_row <- function(obj, feat, title_prefix, palette_opt = "inferno", q_max = 0.99, pt_scale = 1.8) {
  DefaultAssay(obj) <- "Spatial"
  vals   <- if (feat %in% colnames(obj@meta.data)) obj@meta.data[[feat]] else FetchData(obj, vars = feat, layer = "data")[, 1]
  lim_lo <- as.numeric(quantile(vals, 0.01, na.rm = TRUE))
  lim_hi <- as.numeric(quantile(vals, q_max, na.rm = TRUE))
  if (is.na(lim_hi) || lim_hi <= lim_lo) lim_hi <- max(vals, na.rm = TRUE) + 1e-4

  plist <- lapply(samples, function(s) {
    SpatialFeaturePlot(obj, features = feat, images = s, pt.size.factor = pt_scale,
                       image.alpha = 0.65, alpha = c(0.85, 1), crop = TRUE) +
      scale_fill_viridis_c(option = palette_opt, limits = c(lim_lo, lim_hi), oob = scales::squish) +
      ggtitle(sprintf("%s (%s)", s, cond_map[[s]])) +
      theme(
        plot.title      = element_text(face = "bold", size = 10.5, hjust = 0.5),
        legend.position = if (s == "Sah80") "right" else "none",
        legend.title    = element_text(size = 8.5, face = "bold"),
        plot.background = element_rect(fill = "white", color = NA)
      ) +
      labs(fill = title_prefix)
  })
  wrap_plots(plist, ncol = 4)
}

message(">>> [5/7] Generating Fig. 7A, Fig. 7B, and Additional file 2 (Fig. S2)...")
r1 <- plot_4slice_row(sp, "Succ_Up_UCell",        "Succ_Up",  palette_opt = "inferno")
r2 <- plot_4slice_row(sp, "Fibrosis_Niche_UCell", "Fibrosis", palette_opt = "magma")
r3 <- plot_4slice_row(sp, "SAMac_Sig_UCell",      "SAMac",    palette_opt = "plasma")
p_7a <- (r1 / r2 / r3) +
  plot_annotation(
    title = "Spatial Co-localization of Succinylation-Associated Program, Fibrotic Niche & SAMac (GSE278662)",
    theme = theme(plot.title = element_text(face = "bold", size = 13.5, hjust = 0.5))
  )
ggsave("02_results/figures/Fig7A_Spatial_Succ_Fibrosis_Maps.png",
       p_7a, width = 15.2, height = 11.2, dpi = 300, bg = "white")

meta_long <- sp@meta.data %>%
  dplyr::select(Sample, Condition, all_of(stat_feats)) %>%
  tidyr::pivot_longer(cols = all_of(stat_feats), names_to = "Signature", values_to = "Score") %>%
  dplyr::mutate(Signature = factor(Signature, levels = stat_feats,
                                   labels = c("Succinylation\n(Succ_Up)", "Fibrotic Niche", "SAMac Signature", "Scar Endothelial")))

sp_group_stat <- meta_long %>%
  dplyr::group_by(Signature) %>%
  dplyr::summarise(
    Mean_Control   = mean(Score[Condition == "Control"], na.rm = TRUE),
    Median_Control = median(Score[Condition == "Control"], na.rm = TRUE),
    Mean_AH        = mean(Score[Condition == "AH"], na.rm = TRUE),
    Median_AH      = median(Score[Condition == "AH"], na.rm = TRUE),
    Wilcox_P       = wilcox.test(Score ~ Condition)$p.value,
    .groups        = "drop"
  )
write.csv(sp_group_stat, "02_results/tables/Spatial_GSE278662_Control_vs_AH_Stats.csv", row.names = FALSE)

p_7b_left <- ggplot(meta_long, aes(x = Sample, y = Score, fill = Condition)) +
  geom_violin(trim = TRUE, alpha = 0.78, linewidth = 0.35) +
  geom_boxplot(width = 0.18, fill = "white", outlier.shape = NA, linewidth = 0.35) +
  facet_wrap(~ Signature, scales = "free_y", ncol = 2) +
  scale_fill_manual(values = c(Control = "#4DBBD5", AH = "#E64B35")) +
  theme_bw(base_size = 11) +
  theme(strip.text = element_text(face = "bold"),
        axis.text.x = element_text(face = "bold"),
        plot.title = element_text(face = "bold", hjust = 0.5)) +
  labs(title = "Per-Sample Spatial Signature Quantification", x = NULL, y = "UCell Score")

ah_rna <- as.matrix(LayerData(sp, assay = "Spatial", layer = "data")[hub_genes, ah_cells, drop = FALSE])
pred_cols_use <- intersect(c("pred_Mesenchymal_HSC", "pred_SAMac_TREM2_CD9", "pred_Endothelial",
                             "pred_KC_MARCO_CD163", "pred_TMo_FCN1_S100A"), colnames(sp@meta.data))
cor_df_in <- cbind(sp@meta.data[ah_cells, c(stat_feats, pred_cols_use), drop = FALSE], t(ah_rna))
succ_vec  <- cor_df_in$Succ_Up_UCell

cor_res <- lapply(setdiff(colnames(cor_df_in), "Succ_Up_UCell"), function(v) {
  vec_v <- cor_df_in[[v]]
  if (sd(vec_v, na.rm = TRUE) == 0) return(NULL)
  ct <- suppressWarnings(cor.test(succ_vec, vec_v, method = "spearman", exact = FALSE))
  data.frame(Feature = v, Spearman_rho = unname(ct$estimate), P_value = ct$p.value, stringsAsFactors = FALSE)
}) %>% dplyr::bind_rows() %>%
  dplyr::filter(!is.na(Spearman_rho)) %>%
  dplyr::mutate(
    Category = dplyr::case_when(
      grepl("_UCell$", Feature) ~ "Niche Signature",
      grepl("^pred_", Feature)  ~ "Deconvolved Cell Type",
      TRUE                      ~ "Core Gene / L-R Axis"
    ),
    Label = gsub("^pred_|_UCell$", "", Feature)
  ) %>% dplyr::arrange(Spearman_rho)
write.csv(cor_res, "02_results/tables/Spatial_AH_Succ_Spearman_Colocalization.csv", row.names = FALSE)

p_7b_right <- ggplot(cor_res, aes(x = Spearman_rho, y = reorder(Label, Spearman_rho), fill = Category)) +
  geom_col(width = 0.72) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey30") +
  scale_fill_manual(values = c("Niche Signature" = "#E64B35",
                               "Deconvolved Cell Type" = "#3C5488",
                               "Core Gene / L-R Axis" = "#00A087")) +
  theme_bw(base_size = 10.5) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5), legend.position = "bottom") +
  labs(title = "Spatial Colocalization with Succ_Up in AH Liver",
       x = "Spot-Level Spearman Correlation (rho)", y = NULL, fill = NULL)

ggsave("02_results/figures/Fig7B_Spatial_Control_vs_AH_and_Colocalization.png",
       (p_7b_left | p_7b_right) + plot_layout(widths = c(1.15, 1.0)),
       width = 14.8, height = 6.6, dpi = 300, bg = "white")

triad_cols <- intersect(c("pred_Mesenchymal_HSC", "pred_SAMac_TREM2_CD9", "pred_Endothelial"), colnames(sp@meta.data))
if (length(triad_cols) >= 1) {
  triad_rows <- lapply(triad_cols, function(tc) plot_4slice_row(sp, tc, gsub("^pred_", "", tc), palette_opt = "viridis"))
  p_s2 <- wrap_plots(triad_rows, ncol = 1) +
    plot_annotation(
      title = "Spatial Projection of GSE136103 Fibrotic Triad (Anchor Transfer Deconvolution)",
      theme = theme(plot.title = element_text(face = "bold", size = 13.5, hjust = 0.5))
    )
  ggsave("02_results/figures/Additional_file_2_Figure_S2.png",
         p_s2, width = 15.2, height = 3.8 * length(triad_cols), dpi = 300, bg = "white")
}

# ------------------------------------------------------------------------------
# 6. Fig. 8A (31-Plex Spatial Proteomics) & Fig. 8B (Core/Hub Spatial RNA Maps)
# ------------------------------------------------------------------------------
message(">>> [6/7] Generating Fig. 8A (31 spatial proteins) and Fig. 8B (core/hub RNA maps)...")
if ("Protein" %in% Assays(sp)) {
  prot_all    <- as.matrix(tryCatch(LayerData(sp, assay = "Protein", layer = "data"),
                                    error = function(e) GetAssayData(sp, assay = "Protein", slot = "data")))
  prot_mat_ah <- prot_all[, ah_cells, drop = FALSE]
  prot_names  <- rownames(prot_mat_ah)

  prot_cor <- lapply(prot_names, function(pr) {
    v_pr <- prot_mat_ah[pr, ]
    if (sd(v_pr, na.rm = TRUE) == 0) return(NULL)
    ct <- suppressWarnings(cor.test(succ_vec, v_pr, method = "spearman", exact = FALSE))
    data.frame(Protein = pr, Spearman_rho = unname(ct$estimate), P_value = ct$p.value, stringsAsFactors = FALSE)
  }) %>% dplyr::bind_rows() %>%
    dplyr::filter(!is.na(Spearman_rho)) %>%
    dplyr::mutate(Direction = ifelse(Spearman_rho >= 0, "Positive", "Negative")) %>%
    dplyr::arrange(Spearman_rho)
  write.csv(prot_cor, "02_results/tables/Spatial_AH_Succ_vs_31Proteins_Spearman.csv", row.names = FALSE)

  p_prot_bar <- ggplot(prot_cor, aes(x = Spearman_rho, y = reorder(Protein, Spearman_rho), fill = Direction)) +
    geom_col(width = 0.72) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey30") +
    scale_fill_manual(values = c(Positive = "#E64B35", Negative = "#4DBBD5")) +
    theme_bw(base_size = 10) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5), legend.position = "none") +
    labs(title = "Succinylation Score vs. 31 Measured Spatial Proteins (AH)",
         x = "Spot-Level Spearman rho", y = "Measured CytAssist Protein")

  match_prot <- function(pattern) {
    hits <- grep(pattern, prot_names, ignore.case = TRUE, value = TRUE)
    if (length(hits) > 0) hits[1] else NA_character_
  }
  prot_desc <- prot_cor %>% dplyr::arrange(dplyr::desc(Spearman_rho))
  key_prots <- na.omit(unique(c(match_prot("ACTA2|SMA"), match_prot("HLA-DR|HLA\\.DR"),
                                match_prot("CD68|CD163"), match_prot("PECAM1|CD31"))))
  if (length(key_prots) < 4) key_prots <- unique(c(key_prots, head(prot_desc$Protein, 4)))
  key_prots <- head(key_prots, 4)

  DefaultAssay(sp) <- "Spatial"
  prot_maps <- lapply(key_prots, function(kp) {
    col_key <- paste0("ProtPlot_", make.names(kp))
    sp@meta.data[[col_key]] <<- prot_all[kp, colnames(sp)]
    vals_kp <- sp@meta.data[[col_key]]
    lo_kp   <- as.numeric(quantile(vals_kp, 0.02, na.rm = TRUE))
    hi_kp   <- as.numeric(quantile(vals_kp, 0.98, na.rm = TRUE))
    if (is.na(hi_kp) || hi_kp <= lo_kp) hi_kp <- max(vals_kp, na.rm = TRUE) + 1e-4
    SpatialFeaturePlot(sp, features = col_key, images = "Sah73",
                       pt.size.factor = 1.9, image.alpha = 0.65, crop = TRUE) +
      scale_fill_viridis_c(option = "rocket", limits = c(lo_kp, hi_kp), oob = scales::squish) +
      ggtitle(paste0("Protein: ", kp, " (Sah73)")) +
      labs(fill = "CLR") +
      theme(plot.title = element_text(face = "bold", size = 10, hjust = 0.5),
            plot.background = element_rect(fill = "white", color = NA))
  })
  p_8a <- (p_prot_bar | wrap_plots(prot_maps, ncol = 2)) + plot_layout(widths = c(0.95, 1.25)) +
    plot_annotation(
      title = "Orthogonal Spatial Proteomic Validation of Succinylation-Enriched Niches (GSE278662)",
      theme = theme(plot.title = element_text(face = "bold", size = 13.5, hjust = 0.5))
    )
  ggsave("02_results/figures/Fig8A_Spatial_Protein_Validation.png",
         p_8a, width = 15.0, height = 7.8, dpi = 300, bg = "white")
}

DefaultAssay(sp) <- "Spatial"
genes_8b <- intersect(c("STAT1", "DYNC1I2", "PTCD3", "CD74", "LGALS3", "MIF", "APP", "PPIA"), rownames(sp))
maps_8b <- lapply(genes_8b, function(g) {
  vals_g <- FetchData(sp, vars = g, layer = "data")[, 1]
  hi_g   <- as.numeric(quantile(vals_g, 0.99, na.rm = TRUE))
  if (is.na(hi_g) || hi_g <= 0) hi_g <- max(vals_g, na.rm = TRUE) + 1e-4
  SpatialFeaturePlot(sp, features = g, images = "Sah73",
                     pt.size.factor = 1.85, image.alpha = 0.65, crop = TRUE) +
    scale_fill_viridis_c(option = "inferno", limits = c(0, hi_g), oob = scales::squish) +
    ggtitle(g) +
    theme(plot.title = element_text(face = "bold", size = 11, hjust = 0.5),
          plot.background = element_rect(fill = "white", color = NA))
})
p_8b <- wrap_plots(maps_8b, ncol = 4) +
  plot_annotation(
    title = "Spatial Distribution of Core Succinylation Signature Genes & L-R Hubs (Sah73 AH Liver)",
    theme = theme(plot.title = element_text(face = "bold", size = 13.5, hjust = 0.5))
  )
ggsave("02_results/figures/Fig8B_Spatial_CoreGenes_and_LR_Axes.png",
       p_8b, width = 14.8, height = 7.4, dpi = 300, bg = "white")

message(">>> [7/7] Saving processed spatial Seurat object & sessionInfo ...")
saveRDS(sp, "02_results/tables/Step5_Spatial_GSE278662_processed.rds")
writeLines(capture.output(sessionInfo()), "02_results/logs/sessionInfo_05.txt")
message("\n>>> Step 05 completed successfully (Figs. 7-8, Fig. S2, per-slice & non-overlapping stats saved).")
