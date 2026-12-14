# ==============================================================================
# 07_Bulk_ML_and_ZeroComBat_Audit.R
# Bulk platform scale verification, zero-ComBat cross-cohort Ridge validation,
# and calibration-free single-sample percentile-rank benchmarking
# (BMC Genomics submission pipeline - v6 Clean)
#
# Analyses performed:
#   Part 1: Inspect Discovery_StrategyA_n106.rds expression scales and (if raw
#           GEO ExpressionSets are present) verify GSE14323 GPL571 vs. GPL96
#           and GSE25097 GPL10687 log2 scales explaining unadjusted PC1 = 98.1%.
#   Part 2: Zero-ComBat cross-cohort Ridge validation (glmnet, alpha = 0,
#           5-fold CV lambda.min) trained exclusively on unadjusted GSE14323
#           (n = 60) or GSE25097 (n = 46), evaluated on the reciprocal discovery
#           cohort, Illumina GSE89377 (n = 25), and Affymetrix GSE139602 (n = 39).
#   Part 3: Calibration-free within-sample percentile-rank rule
#           0.5 * [rank(DYNC1I2) + rank(STAT1)] - rank(PTCD3) independent of
#           test-cohort Z-score standardization.
# ==============================================================================
while (sink.number() > 0) sink()

suppressPackageStartupMessages({
  library(glmnet)
  library(pROC)
  library(dplyr)
})

set.seed(2026)
out_dir <- "02_results/tables"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
out_txt <- file.path(out_dir, "Audit_07_Bulk_ML_Summary.txt")

sink(out_txt, split = TRUE)

tryCatch({

  # ============================================================================
  # PART 1: PLATFORM & SCALE AUDIT (EXPLAINING UNADJUSTED PC1 = 98.1%)
  # ============================================================================
  cat("==================== PART 1: BULK SCALE & PLATFORM AUDIT ====================\n")
  disc_obj <- readRDS(file.path(out_dir, "Discovery_StrategyA_n106.rds"))
  val1     <- readRDS(file.path(out_dir, "Val1_GSE89377_clean.rds"))
  val2     <- readRDS(file.path(out_dir, "Val2_GSE139602_5stage_clean.rds"))

  core3    <- c("DYNC1I2", "PTCD3", "STAT1")
  expr_raw <- as.matrix(disc_obj$expr_raw)
  grp_disc <- as.character(disc_obj$group)
  bat_disc <- as.character(disc_obj$batch)
  y_disc   <- as.integer(grepl("Cirr", grp_disc, ignore.case = TRUE))

  cat(sprintf("Discovery raw matrix: %d genes x %d samples\n", nrow(expr_raw), ncol(expr_raw)))
  for (b in unique(bat_disc)) {
    sub_m <- expr_raw[, bat_disc == b, drop = FALSE]
    cat(sprintf("  Batch %-8s (n=%2d, cirrhosis=%2d, control=%2d): range=[%.3f, %.3f], median=%.3f\n",
                b, ncol(sub_m), sum(y_disc[bat_disc == b] == 1),
                sum(y_disc[bat_disc == b] == 0),
                min(sub_m, na.rm = TRUE), max(sub_m, na.rm = TRUE),
                median(sub_m, na.rm = TRUE)))
  }

  # Optional raw GEO ExpressionSet check (runs automatically if 00_raw_data exists)
  inspect_eset_rec <- function(x, label) {
    if (inherits(x, "ExpressionSet")) {
      ex   <- Biobase::exprs(x)
      pd   <- Biobase::pData(x)
      plat <- if ("platform_id" %in% colnames(pd)) paste(unique(pd$platform_id), collapse = ",") else "NA"
      cat(sprintf("  %s | platform=%s | dim=%dx%d | min=%.3f | med=%.3f | q99=%.3f | max=%.3f\n",
                  label, plat, nrow(ex), ncol(ex),
                  min(ex, na.rm = TRUE), median(ex, na.rm = TRUE),
                  quantile(ex, 0.99, na.rm = TRUE), max(ex, na.rm = TRUE)))
    } else if (is.list(x) && !is.data.frame(x)) {
      for (k in seq_along(x)) {
        nm <- if (!is.null(names(x)) && nzchar(names(x)[k])) names(x)[k] else as.character(k)
        inspect_eset_rec(x[[k]], paste0(label, "$", nm))
      }
    }
  }

  raw_files <- c("00_raw_data/GEO_Bulk/GSE14323.rds", "00_raw_data/GEO_Bulk/GSE25097.rds")
  if (any(file.exists(raw_files)) && requireNamespace("Biobase", quietly = TRUE)) {
    cat("\n--- Raw GEO ExpressionSet Platform & Scale Check ---\n")
    for (rf in raw_files) {
      if (file.exists(rf)) {
        cat("File:", rf, "\n")
        inspect_eset_rec(readRDS(rf), basename(rf))
      }
    }
  } else {
    cat("\n[Note] Raw GEO .rds files not present in 00_raw_data/GEO_Bulk/; skipping raw ExpressionSet inspection.\n")
  }

  # ============================================================================
  # PART 2 & 3: ZERO-COMBAT CROSS-COHORT RIDGE & SINGLE-SAMPLE RANK BENCHMARK
  # ============================================================================
  cat("\n==================== PART 2: ZERO-COMBAT CROSS-COHORT RIDGE ====================\n")

  eval_auc_row <- function(model_name, cohort_name, y_bin, score) {
    r    <- roc(y_bin, as.numeric(score), levels = c(0, 1), direction = "<", quiet = TRUE)
    ci_v <- as.numeric(ci.auc(r))
    data.frame(
      Model    = model_name,
      Cohort   = cohort_name,
      N_Total  = length(y_bin),
      N_Case   = sum(y_bin == 1),
      AUC      = round(ci_v[2], 4),
      CI_Lower = round(ci_v[1], 4),
      CI_Upper = round(ci_v[3], 4),
      stringsAsFactors = FALSE
    )
  }

  scale_rows <- function(mat_g) t(scale(t(mat_g)))

  single_sample_rank_score <- function(mat) {
    pct_rank <- apply(mat, 2, function(col) rank(col, ties.method = "average") / length(col))
    rownames(pct_rank) <- rownames(mat)
    0.5 * (pct_rank["DYNC1I2", ] + pct_rank["STAT1", ]) - pct_rank["PTCD3", ]
  }

  y89      <- as.integer(grepl("Cirr", as.character(val1$group), ignore.case = TRUE))
  st139    <- as.character(val2$stage)
  idx_lc   <- grepl("Healthy|Control|^CC$|^DC$|Compensated|Decompensated", st139, ignore.case = TRUE) &
              !grepl("eCLD|ACLF", st139, ignore.case = TRUE)
  idx_all  <- !grepl("eCLD", st139, ignore.case = TRUE)
  idx_aclf <- grepl("^CC$|^DC$|Compensated|Decompensated|ACLF", st139, ignore.case = TRUE) &
              !grepl("eCLD|Healthy|Control", st139, ignore.case = TRUE)
  idx_dc   <- grepl("^DC$|Decompensated|ACLF", st139, ignore.case = TRUE) &
              !grepl("eCLD|Healthy|Control|^CC$|Compensated", st139, ignore.case = TRUE)

  y139_lc   <- as.integer(!grepl("Healthy|Control", st139[idx_lc],   ignore.case = TRUE))
  y139_all  <- as.integer(!grepl("Healthy|Control", st139[idx_all],  ignore.case = TRUE))
  y139_aclf <- as.integer( grepl("ACLF",            st139[idx_aclf], ignore.case = TRUE))
  y139_dc   <- as.integer( grepl("ACLF",            st139[idx_dc],   ignore.case = TRUE))

  res_rows <- list()

  # A. Strict Zero-ComBat Single-Cohort Trained Ridge Models
  for (train_b in c("GSE14323", "GSE25097")) {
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

    m_lbl <- paste0("ZeroComBat_Ridge_Train_", train_b)
    res_rows[[length(res_rows) + 1]] <- eval_auc_row(m_lbl, paste0(test_b, " (Reciprocal)"), y_disc[bat_disc == test_b], p_te)
    res_rows[[length(res_rows) + 1]] <- eval_auc_row(m_lbl, "GSE89377 (LC vs Normal)",       y89,       p_89)
    res_rows[[length(res_rows) + 1]] <- eval_auc_row(m_lbl, "GSE139602 (LC vs Healthy)",     y139_lc,   p_139[idx_lc])
    res_rows[[length(res_rows) + 1]] <- eval_auc_row(m_lbl, "GSE139602 (LC+ACLF vs Healthy)", y139_all, p_139[idx_all])
    res_rows[[length(res_rows) + 1]] <- eval_auc_row(m_lbl, "GSE139602 (ACLF vs CC+DC)",     y139_aclf, p_139[idx_aclf])
    res_rows[[length(res_rows) + 1]] <- eval_auc_row(m_lbl, "GSE139602 (ACLF vs DC)",        y139_dc,   p_139[idx_dc])
  }

  # B. Calibration-Free Within-Sample Percentile-Rank Score (No Training, No Test Z-score)
  s_disc_rank <- single_sample_rank_score(expr_raw)
  s89_rank    <- single_sample_rank_score(as.matrix(val1$expr))
  s139_rank   <- single_sample_rank_score(as.matrix(val2$expr))

  r_lbl <- "SingleSample_RankScore_NoScaling"
  res_rows[[length(res_rows) + 1]] <- eval_auc_row(r_lbl, "GSE14323 (Discovery)",          y_disc[bat_disc == "GSE14323"], s_disc_rank[bat_disc == "GSE14323"])
  res_rows[[length(res_rows) + 1]] <- eval_auc_row(r_lbl, "GSE25097 (Discovery)",          y_disc[bat_disc == "GSE25097"], s_disc_rank[bat_disc == "GSE25097"])
  res_rows[[length(res_rows) + 1]] <- eval_auc_row(r_lbl, "GSE89377 (LC vs Normal)",       y89,       s89_rank)
  res_rows[[length(res_rows) + 1]] <- eval_auc_row(r_lbl, "GSE139602 (LC vs Healthy)",     y139_lc,   s139_rank[idx_lc])
  res_rows[[length(res_rows) + 1]] <- eval_auc_row(r_lbl, "GSE139602 (LC+ACLF vs Healthy)", y139_all, s139_rank[idx_all])
  res_rows[[length(res_rows) + 1]] <- eval_auc_row(r_lbl, "GSE139602 (ACLF vs CC+DC)",     y139_aclf, s139_rank[idx_aclf])

  ml_audit_df <- do.call(rbind, res_rows)
  print(ml_audit_df)
  write.csv(ml_audit_df, file.path(out_dir, "Audit_07_ZeroComBat_ML_Results.csv"),
            row.names = FALSE)

  cat("\n--- Session Info ---\n")
  print(sessionInfo())

}, finally = {
  while (sink.number() > 0) sink()
})

cat("\nScript 07 completed successfully. Summary saved to:", normalizePath(out_txt), "\n")
