# ==============================================================================
# 01_scripts/08_Update_Fig3A_Fig4A_and_FigS3_v2.R
# Publication-grade updates for Fig. 3A (zero-ComBat cross-cohort Ridge ROC),
# Fig. 4A right (transcriptomic compartment-normalized lineage proportions),
# and Additional file 3: Figure S3 (multi-scale negative-control specificity
# benchmarking and donor-level auditing).
#
# Self-contained reproducibility:
#   - Uses cached 02_results/tables/FigS3_Permutation_Cache.rds (~5 s runtime)
#     when already present.
#   - Automatically computes and caches the 500x scRNA and 1,000x spatial
#     expression/log2FC-matched permutation matrices on a fresh clone.
# ==============================================================================
suppressPackageStartupMessages({
  library(limma)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(glmnet)
  library(pROC)
  library(Seurat)
  library(UCell)
  library(BiocParallel)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

set.seed(2026)

fig_dir <- "02_results/figures"
tab_dir <- "02_results/tables"
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(tab_dir, showWarnings = FALSE, recursive = TRUE)

save_bmc_fig <- function(plot_obj, base_name, width_mm = 170, height_mm = 100) {
  png_path <- file.path(fig_dir, paste0(base_name, ".png"))
  pdf_path <- file.path(fig_dir, paste0(base_name, ".pdf"))
  ggsave(png_path, plot = plot_obj, width = width_mm, height = height_mm,
         units = "mm", dpi = 300, bg = "white")
  tryCatch({
    ggsave(pdf_path, plot = plot_obj, width = width_mm, height = height_mm,
           units = "mm", device = cairo_pdf, bg = "white")
  }, error = function(e) {
    ggsave(pdf_path, plot = plot_obj, width = width_mm, height = height_mm,
           units = "mm", device = "pdf", bg = "white")
  })
  cat(sprintf("Saved: %s (.png & .pdf, %d x %d mm, 300 dpi)\n",
              base_name, width_mm, height_mm))
}

theme_bmc <- function(base_size = 8.5) {
  theme_classic(base_size = base_size, base_family = "sans") +
    theme(
      plot.title        = element_text(face = "bold", size = base_size + 0.6, colour = "#1B365D", hjust = 0),
      plot.subtitle     = element_text(size = base_size - 0.5, colour = "#4A5568", hjust = 0),
      axis.title        = element_text(face = "bold", size = base_size, colour = "#1F2328"),
      axis.text         = element_text(size = base_size - 0.6, colour = "#1F2328"),
      axis.line         = element_line(linewidth = 0.45, colour = "#1F2328"),
      axis.ticks        = element_line(linewidth = 0.40, colour = "#1F2328"),
      strip.background  = element_rect(fill = "#EEF2F7", colour = "#CBD5E0", linewidth = 0.35),
      strip.text        = element_text(face = "bold", size = base_size - 0.4, colour = "#1B365D"),
      legend.title      = element_text(face = "bold", size = base_size - 0.5),
      legend.text       = element_text(size = base_size - 0.8),
      legend.background = element_rect(fill = alpha("white", 0.90), colour = NA),
      panel.grid.major  = element_line(colour = "#EDF2F7", linewidth = 0.28),
      plot.margin       = margin(4, 6, 4, 4, unit = "pt")
    )
}

safe_get_layer <- function(obj, assay, layer = "counts") {
  a <- obj[[assay]]
  tryCatch({
    if (inherits(a, "Assay5") && length(Layers(a)) > 1) {
      obj[[assay]] <- JoinLayers(a)
    }
  }, error = function(e) NULL)
  tryCatch(
    LayerData(obj, assay = assay, layer = layer),
    error = function(e) GetAssayData(obj, assay = assay, layer = layer)
  )
}

make_matched_null_sets <- function(target_genes, pool_df, n_perm = 1000,
                                   n_expr_bins = 10, n_fc_bins = 5, seed = 2026) {
  set.seed(seed)
  pool_df <- pool_df %>%
    filter(!is.na(mean_expr), !is.na(logFC)) %>%
    mutate(
      expr_bin = ntile(mean_expr, n_expr_bins),
      fc_bin   = ntile(logFC, n_fc_bins),
      stratum  = paste(expr_bin, fc_bin, sep = "_")
    )
  target_in     <- intersect(target_genes, pool_df$Gene)
  target_strata <- table(pool_df$stratum[pool_df$Gene %in% target_in])
  neg_pool      <- pool_df %>% filter(!(Gene %in% target_in))

  null_list <- vector("list", n_perm)
  for (b in seq_len(n_perm)) {
    sampled <- character(0)
    for (st in names(target_strata)) {
      k    <- as.integer(target_strata[[st]])
      cand <- setdiff(neg_pool$Gene[neg_pool$stratum == st], sampled)
      if (length(cand) < k) {
        eb   <- as.integer(strsplit(st, "_")[[1]][1])
        cand <- setdiff(neg_pool$Gene[neg_pool$expr_bin == eb], sampled)
      }
      if (length(cand) < k) {
        cand <- setdiff(neg_pool$Gene, sampled)
      }
      sampled <- c(sampled, sample(cand, size = k, replace = FALSE))
    }
    null_list[[b]] <- sampled
  }
  names(null_list) <- paste0("Null_", seq_len(n_perm))
  null_list
}

score_ucell_batched <- function(sig_list, ranks, batch_size = 200) {
  n          <- length(sig_list)
  idx_starts <- seq(1, n, by = batch_size)
  res_list   <- vector("list", length(idx_starts))
  for (i in seq_along(idx_starts)) {
    s <- idx_starts[i]
    e <- min(s + batch_size - 1, n)
    cat(sprintf("  [UCell batch %d/%d] signatures %d..%d\n", i, length(idx_starts), s, e))
    res_list[[i]] <- ScoreSignatures_UCell(
      features      = sig_list[s:e],
      precalc.ranks = ranks,
      name          = "_UCell",
      BPPARAM       = BiocParallel::SerialParam()
    )
    gc(FALSE)
  }
  do.call(cbind, res_list)
}

# ==============================================================================
# 1. FIGURE 3A: ZERO-COMBAT CROSS-COHORT RIDGE ROC (LEGEND CLEANLY BELOW PANEL)
# ==============================================================================
cat("\n=== [1/3] Updating Fig. 3A (Zero-ComBat Cross-Cohort ROC) ===\n")

disc_obj <- readRDS(file.path(tab_dir, "Discovery_StrategyA_n106.rds"))
val1     <- readRDS(file.path(tab_dir, "Val1_GSE89377_clean.rds"))
val2     <- readRDS(file.path(tab_dir, "Val2_GSE139602_5stage_clean.rds"))

core3    <- c("DYNC1I2", "PTCD3", "STAT1")
expr_raw <- as.matrix(disc_obj$expr_raw)
y_disc   <- as.integer(grepl("Cirr", as.character(disc_obj$group), ignore.case = TRUE))
bat_disc <- as.character(disc_obj$batch)

y89      <- as.integer(grepl("Cirr", as.character(val1$group), ignore.case = TRUE))
st139    <- as.character(val2$stage)
idx_lc   <- grepl("Healthy|Control|^CC$|^DC$|Compensated|Decompensated", st139, ignore.case = TRUE) &
            !grepl("eCLD|ACLF", st139, ignore.case = TRUE)
idx_all  <- !grepl("eCLD", st139, ignore.case = TRUE)
y139_lc  <- as.integer(!grepl("Healthy|Control", st139[idx_lc], ignore.case = TRUE))
y139_all <- as.integer(!grepl("Healthy|Control", st139[idx_all], ignore.case = TRUE))

scale_rows <- function(mat_g) t(scale(t(mat_g)))

build_roc_df <- function(y_bin, score, label_prefix) {
  r    <- roc(y_bin, as.numeric(score), levels = c(0, 1), direction = "<", quiet = TRUE)
  ci_v <- as.numeric(ci.auc(r))
  lbl  <- sprintf("%s: AUC = %.3f (95%% CI %.3f-%.3f)", label_prefix, ci_v[2], ci_v[1], ci_v[3])
  df   <- data.frame(
    FPR   = 1 - r$specificities,
    TPR   = r$sensitivities,
    Curve = lbl,
    stringsAsFactors = FALSE
  )
  df[order(df$FPR, df$TPR), ]
}

make_cross_cohort_panel <- function(train_b, panel_title) {
  set.seed(2026)
  test_b <- setdiff(c("GSE14323", "GSE25097"), train_b)[1]
  X_tr   <- t(scale_rows(expr_raw[core3, bat_disc == train_b, drop = FALSE]))
  y_tr   <- y_disc[bat_disc == train_b]
  fit_cv <- cv.glmnet(X_tr, y_tr, family = "binomial", alpha = 0, nfolds = 5)

  X_te   <- t(scale_rows(expr_raw[core3, bat_disc == test_b, drop = FALSE]))
  X_89   <- t(scale_rows(as.matrix(val1$expr)[core3, , drop = FALSE]))
  X_139  <- t(scale_rows(as.matrix(val2$expr)[core3, , drop = FALSE]))

  p_te   <- as.numeric(predict(fit_cv, newx = X_te,  s = "lambda.min", type = "link"))
  p_89   <- as.numeric(predict(fit_cv, newx = X_89,  s = "lambda.min", type = "link"))
  p_139  <- as.numeric(predict(fit_cv, newx = X_139, s = "lambda.min", type = "link"))

  roc_df <- bind_rows(
    build_roc_df(y_disc[bat_disc == test_b], p_te,           paste0(test_b, " (Reciprocal)")),
    build_roc_df(y89,                        p_89,           "GSE89377 (Illumina LC)"),
    build_roc_df(y139_all,                   p_139[idx_all], "GSE139602 (LC+ACLF)"),
    build_roc_df(y139_lc,                    p_139[idx_lc],  "GSE139602 (LC only)")
  )
  roc_df$Curve <- factor(roc_df$Curve, levels = unique(roc_df$Curve))
  pal <- c("#1B365D", "#D62728", "#E67E22", "#2B8CBE")

  ggplot(roc_df, aes(x = FPR, y = TPR, colour = Curve)) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed",
                colour = "#A0AEC0", linewidth = 0.45) +
    geom_path(linewidth = 0.90, alpha = 0.95) +
    scale_colour_manual(values = pal) +
    scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), expand = c(0.015, 0.015)) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), expand = c(0.015, 0.015)) +
    coord_equal() +
    guides(colour = guide_legend(ncol = 1, byrow = TRUE)) +
    labs(
      title  = panel_title,
      x      = "1 - Specificity (False Positive Rate)",
      y      = "Sensitivity (True Positive Rate)",
      colour = NULL
    ) +
    theme_bmc(base_size = 8.2) +
    theme(
      plot.title        = element_text(face = "bold", size = 8.6, colour = "#1B365D", hjust = 0.5),
      legend.position   = "bottom",
      legend.box.margin = margin(2, 0, 0, 0, unit = "pt"),
      legend.key.width  = unit(11, "pt"),
      legend.key.height = unit(9, "pt"),
      legend.text       = element_text(size = 6.7),
      legend.background = element_rect(fill = "#F8FAFC", colour = "#CBD5E0", linewidth = 0.3),
      legend.margin     = margin(4, 6, 4, 6, unit = "pt"),
      plot.margin       = margin(4, 10, 4, 6, unit = "pt")
    )
}

p_roc_14 <- make_cross_cohort_panel("GSE14323", "Trained on GSE14323 (n = 60)")
p_roc_25 <- make_cross_cohort_panel("GSE25097", "Trained on GSE25097 (n = 46)")

fig3a_title <- expression(bold("Zero-ComBat cross-cohort Ridge ROC validation (" *
                               italic("DYNC1I2") * ", " * italic("PTCD3") * ", " * italic("STAT1") * ")"))

p_fig3A <- (p_roc_14 | p_roc_25) +
  plot_annotation(
    title = fig3a_title,
    theme = theme(plot.title = element_text(size = 9.8, colour = "#1B365D", hjust = 0.5,
                                            margin = margin(b = 4)))
  )

save_bmc_fig(p_fig3A, "Fig3A_ZeroComBat_CrossCohort_ROC", width_mm = 170, height_mm = 112)

# ==============================================================================
# 2. FIGURE 4A (RIGHT): COMPARTMENT-NORMALIZED LINEAGE PROPORTIONS
# ==============================================================================
cat("\n=== [2/3] Generating Fig. 4A Right Panel ===\n")

sc    <- readRDS(file.path(tab_dir, "GSE136103_annotated_fine.rds"))
md_sc <- sc@meta.data

find_col <- function(df, pat) {
  for (cn in colnames(df)) if (any(grepl(pat, as.character(df[[cn]]), ignore.case = TRUE))) return(cn)
  NA_character_
}
col_lin  <- find_col(md_sc, "Mesenchymal_HSC")
col_cond <- find_col(md_sc, "^Cirrhotic$|^Cirrhosis$")
col_don  <- find_col(md_sc, "Healthy1|Cirrhotic1|healthy_1|cirrhotic_1")

non_imm <- c("Mesenchymal_HSC", "Endothelial", "Epithelial_Cholangiocyte")
md_sc$Compartment <- factor(
  ifelse(md_sc[[col_lin]] %in% non_imm, "Non-Immune Stromal", "Immune Leukocyte"),
  levels = c("Non-Immune Stromal", "Immune Leukocyte")
)
md_sc$Cond_Clean <- factor(
  ifelse(grepl("Cirr", md_sc[[col_cond]], ignore.case = TRUE), "Cirrhosis", "Healthy"),
  levels = c("Healthy", "Cirrhosis")
)

prop_df <- md_sc %>%
  group_by(Compartment, Cond_Clean, Lineage = .data[[col_lin]]) %>%
  summarise(N = n(), .groups = "drop") %>%
  group_by(Compartment, Cond_Clean) %>%
  mutate(Pct = 100 * N / sum(N)) %>%
  ungroup()

lin_order <- c("Endothelial", "Epithelial_Cholangiocyte", "Mesenchymal_HSC",
               "T_NK_cells", "MP_Macrophages", "B_Plasma", "pDC", "Mast_cells")
prop_df$Lineage <- factor(prop_df$Lineage, levels = lin_order)

lin_pal <- c(
  "Endothelial"              = "#2B8CBE",
  "Epithelial_Cholangiocyte" = "#74A9CF",
  "Mesenchymal_HSC"          = "#D95F02",
  "T_NK_cells"               = "#4C78A8",
  "MP_Macrophages"           = "#E45756",
  "B_Plasma"                 = "#72B7B2",
  "pDC"                      = "#B279A2",
  "Mast_cells"               = "#F2CF5B"
)

p_fig4A_right <- ggplot(prop_df, aes(x = Cond_Clean, y = Pct, fill = Lineage)) +
  geom_col(width = 0.65, colour = "white", linewidth = 0.35) +
  geom_text(
    aes(label = ifelse(Pct >= 6.5, sprintf("%.1f%%", Pct), "")),
    position = position_stack(vjust = 0.5),
    size = 2.4, colour = "white", fontface = "bold"
  ) +
  facet_wrap(~ Compartment, scales = "free_x") +
  scale_fill_manual(values = lin_pal) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 102), breaks = seq(0, 100, 25)) +
  labs(
    title = "Compartment-normalized lineage proportions",
    x     = NULL,
    y     = "Proportion within compartment (%)",
    fill  = "NPC Lineage"
  ) +
  theme_bmc(base_size = 8.2) +
  theme(
    panel.grid.major.x = element_blank(),
    legend.position    = "right",
    legend.key.size    = unit(8, "pt")
  )

save_bmc_fig(p_fig4A_right, "Fig4A_right_Compartment_Proportions", width_mm = 115, height_mm = 85)

# ==============================================================================
# 3. ADDITIONAL FILE 3: FIGURE S3 (AUTO-COMPUTES CACHE IF NOT PRESENT)
# ==============================================================================
cat("\n=== [3/3] Generating Additional file 3: Figure S3 ===\n")

deg_all <- read.csv(file.path(tab_dir, "limma_StrategyA_all_genes.csv"), check.names = FALSE)
deg_all$is_Succ <- tolower(as.character(deg_all$is_Succ)) %in% c("true", "t", "1", "yes")

succ_all      <- deg_all$Gene[deg_all$is_Succ]
up_all        <- deg_all$Gene[deg_all$adj.P.Val < 0.05 & deg_all$logFC >  0.585]
dn_all        <- deg_all$Gene[deg_all$adj.P.Val < 0.05 & deg_all$logFC < -0.585]
succ_up       <- intersect(up_all, succ_all)
ecm_pattern   <- "^(COL[0-9]|DCN$|LUM$|VIM$|FN1$|TIMP[1-3]$|LOXL|ACTA2$|TAGLN$|POSTN$|BGN$|ASPN$|FBLN|MMP[0-9]|THBS[1-4]|EPCAM$|KRT[0-9]|SPP1$|ITGB|ITGA|LAM[ABC])"
succ_up_noecm <- succ_up[!grepl(ecm_pattern, succ_up)]

hk_genes <- c("ACTB", "B2M", "EEF1A1", "GAPDH", "GUSB", "HMBS", "HPRT1",
              "NONO", "PGK1", "RPL13A", "RPLP0", "RPS18", "SDHA", "TBP",
              "TPT1", "UBC", "YWHAZ", "CHMP2A", "EMC7", "GPI", "PSMB2",
              "PSMB4", "RAB7A", "REEP5", "SNRPD3", "VCP", "VPS29")

run_fisher_ci <- function(flag, label) {
  tab <- table(DEG = factor(flag, c(TRUE, FALSE)),
               PTM = factor(deg_all$is_Succ, c(TRUE, FALSE)))
  ft <- fisher.test(tab)
  data.frame(
    Group = label,
    OR    = unname(ft$estimate),
    CI_lo = ft$conf.int[1],
    CI_hi = ft$conf.int[2],
    P     = ft$p.value,
    Label = sprintf("OR=%.2f\nP=%s", unname(ft$estimate),
                    ifelse(ft$p.value < 0.001, formatC(ft$p.value, format = "e", digits = 2),
                           sprintf("%.3f", ft$p.value))),
    stringsAsFactors = FALSE
  )
}

fisher_df <- bind_rows(
  run_fisher_ci(deg_all$Gene %in% dn_all,            "Down DEGs\n(n=660)"),
  run_fisher_ci(deg_all$Gene %in% c(up_all, dn_all), "All DEGs\n(n=1,698)"),
  run_fisher_ci(deg_all$Gene %in% up_all,            "Up DEGs\n(n=1,038)")
)
fisher_df$Group <- factor(fisher_df$Group, levels = c("Up DEGs\n(n=1,038)", "All DEGs\n(n=1,698)", "Down DEGs\n(n=660)"))
fisher_df$Sig   <- ifelse(fisher_df$P < 0.05, "Significant (P < 0.05)", "NS")

p_S3_A1 <- ggplot(fisher_df, aes(x = OR, y = Group, colour = Sig)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "#718096", linewidth = 0.45) +
  geom_segment(aes(x = CI_lo, xend = CI_hi, y = Group, yend = Group), linewidth = 0.75) +
  geom_point(size = 2.6) +
  geom_text(aes(x = CI_hi + 0.05, label = Label), hjust = 0, size = 2.2,
            lineheight = 0.9, show.legend = FALSE) +
  scale_colour_manual(values = c("Significant (P < 0.05)" = "#C53030", "NS" = "#718096")) +
  scale_x_continuous(limits = c(0.65, 2.38), breaks = seq(0.8, 2.0, 0.4)) +
  labs(title = "A1. Bulk directional Fisher enrichment", x = "Odds Ratio (95% CI)", y = NULL) +
  theme_bmc(base_size = 7.8) +
  theme(legend.position = "none")

mito_genes <- unique(AnnotationDbi::select(
  org.Hs.eg.db, keys = "GO:0005739", keytype = "GOALL", columns = "SYMBOL"
)$SYMBOL)
t_stat <- setNames(deg_all$t, deg_all$Gene)
sets_cam <- list(
  "Mitochondrial\nSucc (n=350)"  = intersect(succ_all, mito_genes),
  "All CPLM\nSucc (n=1,328)"     = succ_all,
  "Non-Mito\nSucc (n=978)"       = setdiff(succ_all, mito_genes),
  "Housekeeping\nControl (n=21)" = intersect(hk_genes, deg_all$Gene)
)
cam_df <- as.data.frame(cameraPR(statistic = t_stat, index = ids2indices(sets_cam, names(t_stat)),
                                 inter.gene.cor = 0.01))
cam_df$Set        <- rownames(cam_df)
cam_df$SignedLogP <- ifelse(cam_df$Direction == "Down", -(-log10(cam_df$PValue)), -log10(cam_df$PValue))
cam_df$Set        <- factor(cam_df$Set, levels = rev(names(sets_cam)))
cam_df$Fill       <- ifelse(cam_df$PValue < 0.05 & cam_df$Direction == "Down", "Down (P < 0.05)", "NS")

p_S3_A2 <- ggplot(cam_df, aes(x = SignedLogP, y = Set, fill = Fill)) +
  geom_vline(xintercept = 0, colour = "#1F2328", linewidth = 0.45) +
  geom_vline(xintercept = c(-log10(0.05), log10(0.05)), linetype = "dashed",
             colour = "#A0AEC0", linewidth = 0.4) +
  geom_col(width = 0.58) +
  geom_label(
    aes(x = ifelse(SignedLogP < 0, SignedLogP - 0.12, SignedLogP + 0.12),
        hjust = ifelse(SignedLogP < 0, 1, 0),
        label = sprintf("P=%s", ifelse(PValue < 0.001, formatC(PValue, format = "e", digits = 2), sprintf("%.3f", PValue)))),
    size = 2.2, colour = "#1F2328", fill = alpha("white", 0.88),
    linewidth = 0, label.padding = unit(1.2, "pt"), show.legend = FALSE
  ) +
  scale_fill_manual(values = c("Down (P < 0.05)" = "#2B6CB0", "NS" = "#CBD5E0")) +
  scale_x_continuous(limits = c(-4.8, 2.2), breaks = seq(-4, 2, 1)) +
  labs(title = "A2. Bulk competitive cameraPR", x = "Signed -log10(P) (Down < 0 < Up)", y = NULL) +
  theme_bmc(base_size = 7.8) +
  theme(legend.position = "none")

# Load cached permutation matrices or compute automatically on fresh clone
cache_file <- file.path(tab_dir, "FigS3_Permutation_Cache.rds")
if (file.exists(cache_file)) {
  cat("Loading cached permutation distributions from:", cache_file, "\n")
  perm_cache <- readRDS(cache_file)
} else {
  cat("Permutation cache not found; computing 500x scRNA and 1,000x spatial null distributions...\n")

  # (1) scRNA 500x matched permutation
  sc_assay  <- intersect(c("RNA", "SCT"), Assays(sc))[1]
  sc_counts <- safe_get_layer(sc, assay = sc_assay, layer = "counts")
  sc_data   <- safe_get_layer(sc, assay = sc_assay, layer = "data")
  sc_means  <- Matrix::rowMeans(sc_data)
  up_pool_sc <- deg_all %>%
    filter(Gene %in% up_all, Gene %in% rownames(sc_counts)) %>%
    mutate(mean_expr = sc_means[Gene])

  null_sets_sc <- make_matched_null_sets(succ_up, up_pool_sc, n_perm = 500, seed = 2026)
  ranks_sc <- StoreRankings_UCell(sc_counts, maxRank = 1500, BPPARAM = BiocParallel::SerialParam())
  rm(sc_counts, sc_data); gc(FALSE)

  sig_sc_all <- c(
    list(
      Succ_Up       = intersect(succ_up, rownames(ranks_sc)),
      Succ_Up_NoECM = intersect(succ_up_noecm, rownames(ranks_sc)),
      Housekeeping  = intersect(hk_genes, rownames(ranks_sc))
    ),
    null_sets_sc
  )
  u_sc <- score_ucell_batched(sig_sc_all, ranks = ranks_sc, batch_size = 100)

  lin_vec  <- as.character(md_sc[[col_lin]])
  is_cirr  <- grepl("Cirr", as.character(md_sc[[col_cond]]), ignore.case = TRUE)
  is_hlth  <- !is_cirr
  is_triad <- lin_vec %in% c("Mesenchymal_HSC", "Endothelial", "MP_Macrophages", "MP")
  is_lymph <- lin_vec %in% c("T_NK_cells", "B_Plasma")
  is_mp    <- lin_vec %in% c("MP_Macrophages", "MP")

  sc_mat <- rbind(
    "Triad - Lymphoid (Cirrhosis)"    = colMeans(u_sc[is_cirr & is_triad, , drop = FALSE]) -
                                        colMeans(u_sc[is_cirr & is_lymph, , drop = FALSE]),
    "Delta Endothelial (Cirr - Hlth)" = colMeans(u_sc[is_cirr & lin_vec == "Endothelial", , drop = FALSE]) -
                                        colMeans(u_sc[is_hlth & lin_vec == "Endothelial", , drop = FALSE]),
    "Delta Mesenchymal_HSC (Cirr - Hlth)" = colMeans(u_sc[is_cirr & lin_vec == "Mesenchymal_HSC", , drop = FALSE]) -
                                            colMeans(u_sc[is_hlth & lin_vec == "Mesenchymal_HSC", , drop = FALSE]),
    "Delta MP_Macrophages (Cirr - Hlth)"  = colMeans(u_sc[is_cirr & is_mp, , drop = FALSE]) -
                                            colMeans(u_sc[is_hlth & is_mp, , drop = FALSE])
  )
  rm(ranks_sc, u_sc); gc(FALSE)

  # (2) Spatial 1,000x matched permutation
  sp <- readRDS(file.path(tab_dir, "Step5_Spatial_GSE278662_processed.rds"))
  rna_assay  <- intersect(c("Spatial", "RNA", "SCT"), Assays(sp))[1]
  prot_assay <- NA_character_
  for (aa in setdiff(Assays(sp), rna_assay)) {
    if (any(grepl("VIM|ACTA2|PECAM1", rownames(sp[[aa]]), ignore.case = TRUE))) {
      prot_assay <- aa; break
    }
  }
  md_sp <- sp@meta.data
  is_ah <- rep(FALSE, ncol(sp))
  for (cn in colnames(md_sp)) {
    vals <- as.character(md_sp[[cn]])
    if (any(grepl("Sah73|Sah80|^AH$|severe.?AH", vals, ignore.case = TRUE))) {
      is_ah <- grepl("Sah73|Sah80|^AH$|severe.?AH", vals, ignore.case = TRUE); break
    }
  }
  sp_ah        <- sp[, is_ah]
  sp_counts_ah <- safe_get_layer(sp_ah, assay = rna_assay, layer = "counts")
  sp_data_ah   <- safe_get_layer(sp_ah, assay = rna_assay, layer = "data")
  sp_means     <- Matrix::rowMeans(sp_data_ah)
  up_pool_sp   <- deg_all %>%
    filter(Gene %in% up_all, Gene %in% rownames(sp_counts_ah)) %>%
    mutate(mean_expr = sp_means[Gene])

  null_sets_sp <- make_matched_null_sets(succ_up, up_pool_sp, n_perm = 1000, seed = 2026)
  ranks_sp <- StoreRankings_UCell(sp_counts_ah, maxRank = 1500, BPPARAM = BiocParallel::SerialParam())
  sig_sp_all <- c(
    list(
      Succ_Up       = intersect(succ_up, rownames(sp_counts_ah)),
      Succ_Up_NoECM = intersect(succ_up_noecm, rownames(sp_counts_ah)),
      Housekeeping  = intersect(hk_genes, rownames(sp_counts_ah))
    ),
    null_sets_sp
  )
  u_sp <- score_ucell_batched(sig_sp_all, ranks = ranks_sp, batch_size = 200)

  prot_mat   <- safe_get_layer(sp_ah, assay = prot_assay, layer = "data")
  vim_name   <- grep("^VIM", rownames(prot_mat), ignore.case = TRUE, value = TRUE)[1]
  acta2_name <- grep("^ACTA2|SMA", rownames(prot_mat), ignore.case = TRUE, value = TRUE)[1]
  nfeat_sp   <- Matrix::colSums(sp_counts_ah > 0)
  resid_succ <- resid(lm(u_sp[, "Succ_Up_UCell"] ~ nfeat_sp))

  build_sp_row <- function(t_vec) {
    null_cols <- paste0("Null_", 1:1000, "_UCell")
    c(
      Succ_Up      = cor(u_sp[, "Succ_Up_UCell"], t_vec, method = "spearman"),
      Succ_NoECM   = cor(u_sp[, "Succ_Up_NoECM_UCell"], t_vec, method = "spearman"),
      Depth_Resid  = cor(resid_succ, t_vec, method = "spearman"),
      Housekeeping = cor(u_sp[, "Housekeeping_UCell"], t_vec, method = "spearman"),
      setNames(apply(u_sp[, null_cols], 2, function(x) cor(x, t_vec, method = "spearman")),
               paste0("Null_", 1:1000))
    )
  }
  sp_mat <- rbind(
    "Spatial VIM Protein"   = build_sp_row(as.numeric(prot_mat[vim_name, ])),
    "Spatial ACTA2 Protein" = build_sp_row(as.numeric(prot_mat[acta2_name, ]))
  )
  rm(sp, sp_ah, sp_counts_ah, sp_data_ah, ranks_sp, u_sp, prot_mat); gc(FALSE)

  perm_cache <- list(sc_mat = sc_mat, sp_mat = sp_mat)
  saveRDS(perm_cache, cache_file)
  cat("Saved permutation cache to:", cache_file, "\n")
}

# --- Panel B1: scRNA 500x Permutation Histograms ---
sc_mat       <- perm_cache$sc_mat
null_cols_sc <- grep("^Null_", colnames(sc_mat), value = TRUE)

sc_null_long <- bind_rows(lapply(rownames(sc_mat), function(m) {
  data.frame(Metric = m, Null_Val = as.numeric(sc_mat[m, null_cols_sc]), stringsAsFactors = FALSE)
}))
sc_obs_df <- bind_rows(lapply(rownames(sc_mat), function(m) {
  obs  <- sc_mat[m, "Succ_Up_UCell"]
  noec <- sc_mat[m, "Succ_Up_NoECM_UCell"]
  hk   <- sc_mat[m, "Housekeeping_UCell"]
  nv   <- as.numeric(sc_mat[m, null_cols_sc])
  ep   <- (1 + sum(nv >= obs)) / (1 + length(nv))
  data.frame(
    Metric = m, Obs = obs, NoECM = noec, HK = hk, EmpP = ep,
    Label  = sprintf("Emp P = %.4f\nObs = %.3f | NoECM = %.3f", ep, obs, noec),
    stringsAsFactors = FALSE
  )
}))
sc_null_long$Metric <- factor(sc_null_long$Metric, levels = rownames(sc_mat))
sc_obs_df$Metric    <- factor(sc_obs_df$Metric,    levels = rownames(sc_mat))

p_S3_B1 <- ggplot(sc_null_long, aes(x = Null_Val)) +
  geom_histogram(bins = 28, fill = "#CBD5E0", colour = "white", linewidth = 0.2) +
  geom_vline(data = sc_obs_df, aes(xintercept = Obs,   colour = "Succ_Up (120)"),
             linewidth = 0.80, linetype = "solid",  key_glyph = "path") +
  geom_vline(data = sc_obs_df, aes(xintercept = NoECM, colour = "Succ_NoECM (106)"),
             linewidth = 0.70, linetype = "dashed", key_glyph = "path") +
  geom_vline(data = sc_obs_df, aes(xintercept = HK,    colour = "Housekeeping"),
             linewidth = 0.65, linetype = "dotted", key_glyph = "path") +
  geom_label(
    data = sc_obs_df, aes(x = -Inf, y = Inf, label = Label),
    hjust = -0.03, vjust = 1.12, size = 1.98, colour = "#1B365D", fontface = "bold",
    fill = alpha("white", 0.93), linewidth = 0.2, label.padding = unit(2.2, "pt"),
    lineheight = 0.95
  ) +
  facet_wrap(~ Metric, scales = "free", ncol = 2,
             labeller = label_wrap_gen(width = 24)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.34))) +
  scale_colour_manual(values = c("Succ_Up (120)" = "#C53030",
                                 "Succ_NoECM (106)" = "#0D9488",
                                 "Housekeeping" = "#4A5568")) +
  labs(title = "B1. scRNA 500x matched permutation vs. 918 non-succinylated Up-DEGs",
       x = "UCell score difference", y = "Permutations", colour = NULL) +
  theme_bmc(base_size = 7.4) +
  theme(
    strip.text        = element_text(face = "bold", size = 6.6, colour = "#1B365D"),
    strip.clip        = "off",
    legend.position   = "bottom",
    legend.key.width  = unit(14, "pt"),
    legend.key.height = unit(8, "pt"),
    legend.margin     = margin(-2, 0, 0, 0)
  )

# --- Panel B2: Donor-Level Exact Wilcoxon ---
md_sc$True_Donor <- tolower(sub("^GSM[0-9]+_", "", sub("[_-]?[Cc][Dd]45.*$", "", as.character(md_sc[[col_don]]))))
donors_neg <- c("healthy1", "healthy2", "healthy3", "healthy4", "cirrhotic1", "cirrhotic2", "cirrhotic3")

donor_endo <- md_sc %>%
  filter(.data[[col_lin]] == "Endothelial") %>%
  group_by(True_Donor, Cond_Clean) %>%
  summarise(Score = mean(Succ_Up_UCell, na.rm = TRUE), .groups = "drop") %>%
  mutate(Panel = "Endothelial\n(All 10 donors, P = 0.0079)")

donor_hsc <- md_sc %>%
  filter(.data[[col_lin]] == "Mesenchymal_HSC", True_Donor %in% donors_neg) %>%
  group_by(True_Donor, Cond_Clean) %>%
  summarise(Score = mean(Succ_Up_UCell, na.rm = TRUE), .groups = "drop") %>%
  mutate(Panel = "Mesenchymal_HSC\n(7 CD45- donors, P = 0.0571)")

donor_plot_df <- bind_rows(donor_endo, donor_hsc)

p_S3_B2 <- ggplot(donor_plot_df, aes(x = Cond_Clean, y = Score, fill = Cond_Clean)) +
  geom_boxplot(width = 0.5, outlier.shape = NA, alpha = 0.65, linewidth = 0.45) +
  geom_jitter(width = 0.12, size = 2.0, shape = 21, colour = "#1F2328", stroke = 0.4) +
  facet_wrap(~ Panel, scales = "free_y", ncol = 1) +
  scale_fill_manual(values = c("Healthy" = "#63B3ED", "Cirrhosis" = "#E53E3E")) +
  labs(title = "B2. Donor-level audit", x = NULL, y = "Donor mean Succ_Up_UCell") +
  theme_bmc(base_size = 7.4) +
  theme(
    legend.position = "none",
    plot.margin     = margin(4, 4, 4, 12, unit = "pt")
  )

# --- Panel C: Spatial 1,000x Permutation ---
sp_mat       <- perm_cache$sp_mat
null_cols_sp <- grep("^Null_", colnames(sp_mat), value = TRUE)

sp_null_long <- bind_rows(lapply(rownames(sp_mat), function(m) {
  data.frame(Target = m, Null_Rho = as.numeric(sp_mat[m, null_cols_sp]), stringsAsFactors = FALSE)
}))
sp_obs_df <- bind_rows(lapply(rownames(sp_mat), function(m) {
  obs  <- sp_mat[m, "Succ_Up"]
  noec <- sp_mat[m, "Succ_NoECM"]
  resv <- sp_mat[m, "Depth_Resid"]
  hk   <- sp_mat[m, "Housekeeping"]
  nv   <- as.numeric(sp_mat[m, null_cols_sp])
  ep   <- (1 + sum(nv >= obs)) / (1 + length(nv))
  data.frame(
    Target = m, Obs = obs, NoECM = noec, Resid = resv, HK = hk, EmpP = ep,
    Label  = sprintf("Emp P = %.3f (vs. Non-Succ Up-DEGs)\nObs = %.3f | NoECM = %.3f\nDepth-Resid = %.3f | HK = %.3f",
                     ep, obs, noec, resv, hk),
    stringsAsFactors = FALSE
  )
}))
sp_null_long$Target <- factor(sp_null_long$Target, levels = rownames(sp_mat))
sp_obs_df$Target    <- factor(sp_obs_df$Target,    levels = rownames(sp_mat))

p_S3_C <- ggplot(sp_null_long, aes(x = Null_Rho)) +
  geom_histogram(bins = 32, fill = "#CBD5E0", colour = "white", linewidth = 0.2) +
  geom_vline(data = sp_obs_df, aes(xintercept = Obs,   colour = "Succ_Up (120)"),
             linewidth = 0.80, linetype = "solid",   key_glyph = "path") +
  geom_vline(data = sp_obs_df, aes(xintercept = NoECM, colour = "Succ_NoECM (106)"),
             linewidth = 0.70, linetype = "dashed",  key_glyph = "path") +
  geom_vline(data = sp_obs_df, aes(xintercept = Resid, colour = "Depth-Residualized"),
             linewidth = 0.70, linetype = "dotdash", key_glyph = "path") +
  geom_vline(data = sp_obs_df, aes(xintercept = HK,    colour = "Housekeeping"),
             linewidth = 0.70, linetype = "dotted",  key_glyph = "path") +
  geom_label(
    data = sp_obs_df, aes(x = 0.06, y = Inf, label = Label),
    hjust = 0, vjust = 1.12, size = 1.98, colour = "#1B365D", fontface = "bold",
    fill = alpha("white", 0.94), linewidth = 0.2, label.padding = unit(2.4, "pt"),
    lineheight = 0.96
  ) +
  facet_wrap(~ Target, scales = "free_y", ncol = 2) +
  scale_x_continuous(breaks = seq(0.1, 0.8, 0.1)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.36))) +
  coord_cartesian(xlim = c(0.05, 0.82)) +
  scale_colour_manual(values = c("Succ_Up (120)" = "#C53030",
                                 "Succ_NoECM (106)" = "#0D9488",
                                 "Depth-Residualized" = "#D69E2E",
                                 "Housekeeping" = "#4A5568")) +
  labs(title = "C. Spatial 1,000x matched permutation & depth-residualization audit in AH spots (n = 7,295)",
       x = "Spearman correlation (rho) with CytAssist spatial protein", y = "Permutations", colour = NULL) +
  theme_bmc(base_size = 7.4) +
  theme(
    legend.position   = "bottom",
    legend.key.width  = unit(14, "pt"),
    legend.key.height = unit(8, "pt"),
    legend.margin     = margin(-2, 0, 0, 0)
  )

row_A <- (p_S3_A1 | p_S3_A2) + plot_layout(widths = c(1.0, 1.05))
row_B <- (p_S3_B1 | p_S3_B2) + plot_layout(widths = c(2.10, 1.05))

p_figS3 <- row_A / row_B / p_S3_C +
  plot_layout(heights = c(0.82, 1.50, 1.02))

save_bmc_fig(p_figS3, "Additional_file_3_Figure_S3", width_mm = 170, height_mm = 212)

cat("\nALL POLISHED PUBLICATION FIGURES GENERATED CLEANLY!\n")
