# ==============================================================================
# 06_Specificity_and_NegControl_Audit.R
# Multi-scale negative-control specificity benchmarking & scRNA donor/FACS audit
# (BMC Genomics submission pipeline - v6 Clean)
#
# Analyses performed:
#   Part 1: Bulk directional Fisher exact tests (All / Up / Down DEGs) and
#           limma::cameraPR competitive tests (All, ECM-filtered, Mitochondrial
#           GO:0005739, Non-Mitochondrial CPLM 4.0 substrates, and Housekeeping).
#   Part 2: Spatial (GSE278662, 7,295 AH spots) 1,000x expression- & log2FC-matched
#           permutation benchmarking against 918 non-succinylated bulk Up-DEGs,
#           ECM-removed Succ_Up, housekeeping control, and depth residualization.
#   Part 3: scRNA-seq (GSE136103, 60,721 NPCs across 20 liver libraries / 10 donors)
#           raw FACS carryover audit, transcriptomic compartment normalization
#           (updated Table 2), true donor-level exact Wilcoxon tests (n=5v5 &
#           7 CD45- donors n=4v3; raw + depth-residualized), and 500x matched
#           permutation benchmarking vs. 918 non-succinylated bulk Up-DEGs.
#
# Reproducibility: Windows-safe BiocParallel::SerialParam(); Seurat v5 JoinLayers/
# LayerData; fixed random seed set.seed(2026).
# ==============================================================================
while (sink.number() > 0) sink()

suppressPackageStartupMessages({
  library(limma)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(Seurat)
  library(UCell)
  library(BiocParallel)
  library(Matrix)
  library(dplyr)
})

set.seed(2026)
out_dir <- "02_results/tables"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
out_txt <- file.path(out_dir, "Audit_06_Specificity_Summary.txt")

# ------------------------------------------------------------------------------
# Helper functions
# ------------------------------------------------------------------------------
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
    cat(sprintf("  [UCell batch %d/%d] signatures %d..%d\n",
                i, length(idx_starts), s, e))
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

sink(out_txt, split = TRUE)

tryCatch({

  # ============================================================================
  # PART 1: BULK SPECIFICITY (DIRECTIONAL FISHER + MITO/NON-MITO cameraPR)
  # ============================================================================
  cat("==================== PART 1: BULK SPECIFICITY ====================\n")
  deg_all <- read.csv(file.path(out_dir, "limma_StrategyA_all_genes.csv"),
                      check.names = FALSE)
  deg_all$is_Succ <- tolower(as.character(deg_all$is_Succ)) %in% c("true", "t", "1", "yes")

  succ_all    <- deg_all$Gene[deg_all$is_Succ]
  up_all      <- deg_all$Gene[deg_all$adj.P.Val < 0.05 & deg_all$logFC >  0.585]
  dn_all      <- deg_all$Gene[deg_all$adj.P.Val < 0.05 & deg_all$logFC < -0.585]
  succ_up     <- intersect(up_all, succ_all)
  succ_dn     <- intersect(dn_all, succ_all)
  non_succ_up <- setdiff(up_all, succ_all)

  ecm_pattern    <- "^(COL[0-9]|DCN$|LUM$|VIM$|FN1$|TIMP[1-3]$|LOXL|ACTA2$|TAGLN$|POSTN$|BGN$|ASPN$|FBLN|MMP[0-9]|THBS[1-4]|EPCAM$|KRT[0-9]|SPP1$|ITGB|ITGA|LAM[ABC])"
  succ_up_noecm  <- succ_up[!grepl(ecm_pattern, succ_up)]
  succ_all_noecm <- succ_all[!grepl(ecm_pattern, succ_all)]

  hk_genes <- c("ACTB", "B2M", "EEF1A1", "GAPDH", "GUSB", "HMBS", "HPRT1",
                "NONO", "PGK1", "RPL13A", "RPLP0", "RPS18", "SDHA", "TBP",
                "TPT1", "UBC", "YWHAZ", "CHMP2A", "EMC7", "GPI", "PSMB2",
                "PSMB4", "RAB7A", "REEP5", "SNRPD3", "VCP", "VPS29")

  cat(sprintf("Bulk DEG counts: Up=%d (Succ_Up=%d, NoECM=%d, NonSucc_Up=%d) | Down=%d (Succ_Dn=%d)\n",
              length(up_all), length(succ_up), length(succ_up_noecm),
              length(non_succ_up), length(dn_all), length(succ_dn)))

  # 1A. Directional Fisher exact tests
  run_ft <- function(flag, label) {
    tab <- table(DEG = factor(flag, c(TRUE, FALSE)),
                 PTM = factor(deg_all$is_Succ, c(TRUE, FALSE)))
    ft  <- fisher.test(tab)
    data.frame(
      Test      = label,
      Overlap   = tab[1, 1],
      Total_DEG = sum(flag),
      Rate_pct  = round(100 * tab[1, 1] / sum(flag), 2),
      OR        = round(unname(ft$estimate), 3),
      CI_lo     = round(ft$conf.int[1], 3),
      CI_hi     = round(ft$conf.int[2], 3),
      P_value   = signif(ft$p.value, 4),
      row.names = NULL
    )
  }
  fisher_tbl <- rbind(
    run_ft(deg_all$Gene %in% c(up_all, dn_all), "All_DEGs"),
    run_ft(deg_all$Gene %in% up_all,            "Up_DEGs"),
    run_ft(deg_all$Gene %in% dn_all,            "Down_DEGs")
  )
  cat("\n--- 1A. Directional Fisher Exact Tests ---\n")
  print(fisher_tbl)
  write.csv(fisher_tbl, file.path(out_dir, "Audit_Bulk_Directional_Fisher.csv"),
            row.names = FALSE)

  # 1B. limma::cameraPR competitive enrichment (Mitochondrial GO:0005739 split)
  mito_genes <- unique(AnnotationDbi::select(
    org.Hs.eg.db, keys = "GO:0005739", keytype = "GOALL", columns = "SYMBOL"
  )$SYMBOL)
  succ_mito    <- intersect(succ_all, mito_genes)
  succ_nonmito <- setdiff(succ_all, mito_genes)

  t_stat <- setNames(deg_all$t, deg_all$Gene)
  cam_sets <- list(
    CPLM_Succ_All     = succ_all,
    CPLM_Succ_NoECM   = succ_all_noecm,
    CPLM_Succ_Mito    = succ_mito,
    CPLM_Succ_NonMito = succ_nonmito,
    Housekeeping_Ctrl = intersect(hk_genes, deg_all$Gene)
  )
  cam_idx <- ids2indices(cam_sets, identifiers = names(t_stat))

  cam_dir <- cameraPR(statistic = t_stat, index = cam_idx, inter.gene.cor = 0.01)
  cat("\n--- 1B. Bulk Directional cameraPR (inter.gene.cor = 0.01) ---\n")
  print(cam_dir)

  cam_nondir <- cameraPR(statistic = abs(t_stat), index = cam_idx,
                         use.ranks = TRUE, inter.gene.cor = 0.01)
  cam_nondir$PValue_Upper <- ifelse(cam_nondir$Direction == "Up",
                                    cam_nondir$PValue / 2,
                                    1 - cam_nondir$PValue / 2)
  cat("\n--- 1C. Bulk Undirectional Rank cameraPR (abs(t), upper-tail P) ---\n")
  print(cam_nondir)

  cam_export <- cbind(
    GeneSet = rownames(cam_dir),
    cam_dir,
    Undir_Upper_P = cam_nondir[rownames(cam_dir), "PValue_Upper"]
  )
  write.csv(cam_export, file.path(out_dir, "Audit_Bulk_cameraPR.csv"),
            row.names = FALSE)

  # ============================================================================
  # PART 2: SPATIAL NEGATIVE CONTROL (GSE278662, 7,295 AH SPOTS, 1,000 PERMS)
  # ============================================================================
  cat("\n==================== PART 2: SPATIAL NEGATIVE CONTROL ====================\n")
  sp <- readRDS(file.path(out_dir, "Step5_Spatial_GSE278662_processed.rds"))

  rna_assay <- intersect(c("Spatial", "RNA", "SCT"), Assays(sp))[1]
  if (is.na(rna_assay)) rna_assay <- DefaultAssay(sp)
  prot_assay <- NA_character_
  for (aa in setdiff(Assays(sp), rna_assay)) {
    if (any(grepl("VIM|ACTA2|PECAM1", rownames(sp[[aa]]), ignore.case = TRUE))) {
      prot_assay <- aa
      break
    }
  }
  cat(sprintf("Spatial assays -> RNA: %s | Protein: %s\n", rna_assay, prot_assay))

  md_sp <- sp@meta.data
  is_ah <- rep(FALSE, ncol(sp))
  for (cn in colnames(md_sp)) {
    vals <- as.character(md_sp[[cn]])
    if (any(grepl("Sah73|Sah80|^AH$|severe.?AH", vals, ignore.case = TRUE))) {
      is_ah <- grepl("Sah73|Sah80|^AH$|severe.?AH", vals, ignore.case = TRUE)
      cat(sprintf("Detected AH spots via '%s': n = %d / %d\n", cn, sum(is_ah), ncol(sp)))
      break
    }
  }
  if (sum(is_ah) == 0) {
    is_ah <- grepl("Sah73|Sah80|AH", colnames(sp), ignore.case = TRUE)
  }

  sp_ah        <- sp[, is_ah]
  sp_counts_ah <- safe_get_layer(sp_ah, assay = rna_assay, layer = "counts")
  sp_data_ah   <- safe_get_layer(sp_ah, assay = rna_assay, layer = "data")

  sp_means   <- Matrix::rowMeans(sp_data_ah)
  up_pool_sp <- deg_all %>%
    filter(Gene %in% up_all, Gene %in% rownames(sp_counts_ah)) %>%
    mutate(mean_expr = sp_means[Gene])

  null_sets_sp <- make_matched_null_sets(
    target_genes = succ_up,
    pool_df      = up_pool_sp,
    n_perm       = 1000,
    seed         = 2026
  )

  cat("Pre-calculating spatial UCell rankings (AH spots)...\n")
  ranks_sp <- StoreRankings_UCell(sp_counts_ah, maxRank = 1500,
                                  BPPARAM = BiocParallel::SerialParam())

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

  eval_spatial_target <- function(target_vec, target_label) {
    obs_succ   <- cor(u_sp[, "Succ_Up_UCell"], target_vec, method = "spearman")
    obs_noecm  <- cor(u_sp[, "Succ_Up_NoECM_UCell"], target_vec, method = "spearman")
    obs_hk     <- cor(u_sp[, "Housekeeping_UCell"], target_vec, method = "spearman")
    null_cols  <- paste0("Null_", 1:1000, "_UCell")
    null_rhos  <- apply(u_sp[, null_cols], 2, function(x) cor(x, target_vec, method = "spearman"))
    resid_succ <- resid(lm(u_sp[, "Succ_Up_UCell"] ~ nfeat_sp))
    resid_rho  <- cor(resid_succ, target_vec, method = "spearman")

    data.frame(
      Target           = target_label,
      Succ_Up_rho      = round(obs_succ, 4),
      Succ_NoECM_rho   = round(obs_noecm, 4),
      Housekeeping_rho = round(obs_hk, 4),
      Null_Median_rho  = round(median(null_rhos), 4),
      Null_Q95_rho     = round(quantile(null_rhos, 0.95), 4),
      Emp_P_vs_NonSucc = signif((1 + sum(null_rhos >= obs_succ)) / (1 + length(null_rhos)), 4),
      Depth_Resid_rho  = round(resid_rho, 4),
      row.names        = NULL
    )
  }

  sp_res_list <- list()
  if (!is.na(vim_name))   sp_res_list[["VIM"]]   <- eval_spatial_target(as.numeric(prot_mat[vim_name, ]), paste0("Protein_", vim_name))
  if (!is.na(acta2_name)) sp_res_list[["ACTA2"]] <- eval_spatial_target(as.numeric(prot_mat[acta2_name, ]), paste0("Protein_", acta2_name))
  if ("Fibrosis_Niche_UCell" %in% colnames(sp_ah@meta.data)) {
    sp_res_list[["FibNiche"]] <- eval_spatial_target(sp_ah@meta.data$Fibrosis_Niche_UCell, "RNA_Fibrosis_Niche_UCell")
  }
  sp_audit_df <- do.call(rbind, sp_res_list)
  cat("\n--- 2A. Spatial 1,000x Matched Permutation Audit (vs. 918 Non-Succ Up-DEGs) ---\n")
  print(sp_audit_df)
  write.csv(sp_audit_df, file.path(out_dir, "Audit_Spatial_1000Perm_NegControl.csv"),
            row.names = FALSE)

  rm(sp, sp_ah, sp_counts_ah, sp_data_ah, ranks_sp, u_sp, prot_mat)
  gc(FALSE)

  # ============================================================================
  # PART 3: scRNA AUDIT (FACS CARRYOVER, TABLE 2 FIX, DONOR TESTS, 500 PERMS)
  # ============================================================================
  cat("\n==================== PART 3: scRNA AUDIT & NEGATIVE CONTROL ====================\n")
  sc    <- readRDS(file.path(out_dir, "GSE136103_annotated_fine.rds"))
  md_sc <- sc@meta.data

  find_col <- function(df, pat) {
    for (cn in colnames(df)) {
      if (any(grepl(pat, as.character(df[[cn]]), ignore.case = TRUE))) return(cn)
    }
    NA_character_
  }
  col_lin  <- find_col(md_sc, "Mesenchymal_HSC")
  col_cond <- find_col(md_sc, "^Cirrhotic$|^Cirrhosis$")
  col_facs <- find_col(md_sc, "CD45")
  col_don  <- find_col(md_sc, "Healthy1|Cirrhotic1|healthy_1|cirrhotic_1")
  cat(sprintf("scRNA cells: %d | cols -> lineage:%s | condition:%s | facs:%s | donor:%s\n",
              ncol(sc), col_lin, col_cond, col_facs, col_don))

  # 3A. Raw 20-library FACS carryover cross-table
  if (!is.na(col_lin) && !is.na(col_facs) && !is.na(col_cond)) {
    cat("\n--- 3A. Raw Library x Lineage x Condition Cross-table ---\n")
    print(ftable(table(Lineage = md_sc[[col_lin]],
                       Library = md_sc[[col_facs]],
                       Condition = md_sc[[col_cond]])))
  }

  # 3B. Updated Table 2: Transcriptomic Compartment-Normalized Proportions
  non_imm <- c("Mesenchymal_HSC", "Endothelial", "Epithelial_Cholangiocyte")
  md_sc$Compartment <- ifelse(md_sc[[col_lin]] %in% non_imm,
                              "Non-Immune Stromal", "Immune Leukocyte")
  tab2_clean <- md_sc %>%
    group_by(Compartment, Cond = .data[[col_cond]], Lin = .data[[col_lin]]) %>%
    summarise(N = n(), .groups = "drop") %>%
    group_by(Compartment, Cond) %>%
    mutate(Pct_Within_Compartment = round(100 * N / sum(N), 2)) %>%
    ungroup()
  cat("\n--- 3B. Updated Table 2: Compartment-Normalized Lineage Proportions ---\n")
  print(as.data.frame(tab2_clean))
  write.csv(tab2_clean, file.path(out_dir, "Audit_scRNA_Table2_Compartment_Proportions.csv"),
            row.names = FALSE)

  # 3C. True Donor-Level Exact Wilcoxon Tests (n = 5 vs 5 & 7 CD45- donors n = 4 vs 3)
  md_sc$Succ_Up_Resid <- resid(lm(Succ_Up_UCell ~ nFeature_RNA + percent.mt, data = md_sc))
  md_sc$True_Donor    <- tolower(sub("^GSM[0-9]+_", "",
                                     sub("[_-]?[Cc][Dd]45.*$", "", as.character(md_sc[[col_don]]))))

  cat("\n--- 3C. True 10-Donor Cell Counts ---\n")
  print(table(md_sc$True_Donor, md_sc[[col_cond]]))

  true_donor_tests <- md_sc %>%
    group_by(True_Donor, Cond = .data[[col_cond]], Lin = .data[[col_lin]]) %>%
    summarise(
      mean_raw   = mean(Succ_Up_UCell, na.rm = TRUE),
      mean_resid = mean(Succ_Up_Resid, na.rm = TRUE),
      .groups    = "drop"
    ) %>%
    group_by(Lin) %>%
    summarise(
      n_donors    = n_distinct(True_Donor),
      raw_wilcoxP = tryCatch(wilcox.test(mean_raw ~ Cond)$p.value, error = function(e) NA_real_),
      res_wilcoxP = tryCatch(wilcox.test(mean_resid ~ Cond)$p.value, error = function(e) NA_real_),
      .groups     = "drop"
    )
  cat("\n--- 3D. True Donor-Level Exact Wilcoxon Tests (All 10 Donors, n = 5 vs 5) ---\n")
  print(as.data.frame(true_donor_tests))
  write.csv(true_donor_tests, file.path(out_dir, "Audit_scRNA_DonorLevel_Tests.csv"),
            row.names = FALSE)

  donors_with_neg <- c("healthy1", "healthy2", "healthy3", "healthy4",
                       "cirrhotic1", "cirrhotic2", "cirrhotic3")
  stroma_7donor <- md_sc %>%
    filter(True_Donor %in% donors_with_neg,
           .data[[col_lin]] %in% non_imm) %>%
    group_by(True_Donor, Cond = .data[[col_cond]], Lin = .data[[col_lin]]) %>%
    summarise(mean_raw = mean(Succ_Up_UCell), mean_res = mean(Succ_Up_Resid),
              .groups = "drop") %>%
    group_by(Lin) %>%
    summarise(
      raw_P    = wilcox.test(mean_raw ~ Cond)$p.value,
      res_P    = wilcox.test(mean_res ~ Cond)$p.value,
      hlth_med = round(median(mean_raw[grepl("Health", Cond, ignore.case = TRUE)]), 4),
      cirr_med = round(median(mean_raw[grepl("Cirr",   Cond, ignore.case = TRUE)]), 4),
      .groups  = "drop"
    )
  cat("\n--- 3E. Stromal Sensitivity Test Across 7 Donors with CD45- Libraries (n = 4 vs 3) ---\n")
  print(as.data.frame(stroma_7donor))
  write.csv(stroma_7donor, file.path(out_dir, "Audit_scRNA_7Donors_CD45neg_Tests.csv"),
            row.names = FALSE)

  # 3F. scRNA 500x Matched Permutation Audit vs. 918 Non-Succinylated Up-DEGs
  sc_assay  <- intersect(c("RNA", "SCT"), Assays(sc))[1]
  sc_counts <- safe_get_layer(sc, assay = sc_assay, layer = "counts")
  sc_data   <- safe_get_layer(sc, assay = sc_assay, layer = "data")

  sc_means   <- Matrix::rowMeans(sc_data)
  up_pool_sc <- deg_all %>%
    filter(Gene %in% up_all, Gene %in% rownames(sc_counts)) %>%
    mutate(mean_expr = sc_means[Gene])

  n_perm_sc    <- 500
  null_sets_sc <- make_matched_null_sets(
    target_genes = succ_up,
    pool_df      = up_pool_sc,
    n_perm       = n_perm_sc,
    seed         = 2026
  )

  cat("\nPre-calculating scRNA UCell rankings (60,721 cells)...\n")
  ranks_sc <- StoreRankings_UCell(sc_counts, maxRank = 1500,
                                  BPPARAM = BiocParallel::SerialParam())
  rm(sc_counts, sc_data)
  gc(FALSE)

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

  sc_metrics <- rbind(
    Cirr_Triad_minus_Lymph = colMeans(u_sc[is_cirr & is_triad, , drop = FALSE]) -
                             colMeans(u_sc[is_cirr & is_lymph, , drop = FALSE]),
    Delta_Mesenchymal_HSC  = colMeans(u_sc[is_cirr & lin_vec == "Mesenchymal_HSC", , drop = FALSE]) -
                             colMeans(u_sc[is_hlth & lin_vec == "Mesenchymal_HSC", , drop = FALSE]),
    Delta_Endothelial      = colMeans(u_sc[is_cirr & lin_vec == "Endothelial", , drop = FALSE]) -
                             colMeans(u_sc[is_hlth & lin_vec == "Endothelial", , drop = FALSE]),
    Delta_MP_All           = colMeans(u_sc[is_cirr & is_mp, , drop = FALSE]) -
                             colMeans(u_sc[is_hlth & is_mp, , drop = FALSE])
  )

  null_cols_sc <- paste0("Null_", 1:n_perm_sc, "_UCell")
  sc_audit_df  <- do.call(rbind, lapply(rownames(sc_metrics), function(m) {
    obs  <- sc_metrics[m, "Succ_Up_UCell"]
    noec <- sc_metrics[m, "Succ_Up_NoECM_UCell"]
    hk   <- sc_metrics[m, "Housekeeping_UCell"]
    null <- sc_metrics[m, null_cols_sc]
    data.frame(
      Metric           = m,
      Succ_Up          = round(obs, 4),
      Succ_NoECM       = round(noec, 4),
      Housekeeping     = round(hk, 4),
      Null_Median      = round(median(null), 4),
      Null_Q95         = round(quantile(null, 0.95), 4),
      Emp_P_vs_NonSucc = signif((1 + sum(null >= obs)) / (1 + length(null)), 4),
      row.names        = NULL
    )
  }))

  cat("\n--- 3F. scRNA 500x Matched Permutation Audit (vs. 918 Non-Succ Up-DEGs) ---\n")
  print(sc_audit_df)
  write.csv(sc_audit_df, file.path(out_dir, "Audit_scRNA_500Perm_NegControl.csv"),
            row.names = FALSE)

  cat("\n--- Session Info ---\n")
  print(sessionInfo())

}, finally = {
  while (sink.number() > 0) sink()
})

cat("\nScript 06 completed successfully. Summary saved to:", normalizePath(out_txt), "\n")
