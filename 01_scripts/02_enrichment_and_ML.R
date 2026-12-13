# ==============================================================================
# 01_scripts/02_enrichment_and_ML.R
# Step 2: GO Enrichment (Fig. 2A), Multi-Algorithm ML Consensus Feature Selection
#         (LASSO + Random Forest + 10-Fold CV Linear SVM-RFE; Fig. 2B-E),
#         Frozen Ridge Cross-Platform Validation + Nested 10-Fold CV (Fig. 3A),
#         and GSE139602 5-Stage Progression with Dunn's BH Post-Hoc Test (Fig. 3B-C)
# ==============================================================================

rm(list = ls())
gc()
graphics.off()

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(limma)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(glmnet)
  library(randomForest)
  library(e1071)
  library(pROC)
  library(patchwork)
})

set.seed(2026)
dir.create("02_results/tables",  recursive = TRUE, showWarnings = FALSE)
dir.create("02_results/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("02_results/logs",    recursive = TRUE, showWarnings = FALSE)

# Exact two-sided tie-corrected Dunn's post-hoc test with BH FDR adjustment
run_dunn_bh <- function(x, g) {
  ok <- !is.na(x) & !is.na(g)
  x <- x[ok]
  g <- droplevels(as.factor(g[ok]))
  N <- length(x)
  r <- rank(x, ties.method = "average")
  ties <- table(r)
  tie_corr <- sum(ties^3 - ties) / (12 * (N - 1))
  V <- N * (N + 1) / 12 - tie_corr
  lvls <- levels(g)
  out_list <- list()
  idx <- 1L
  for (i in seq_len(length(lvls) - 1L)) {
    for (j in (i + 1L):length(lvls)) {
      gi <- lvls[i]; gj <- lvls[j]
      ri <- r[g == gi]; rj <- r[g == gj]
      z  <- (mean(ri) - mean(rj)) / sqrt(V * (1 / length(ri) + 1 / length(rj)))
      p  <- 2 * pnorm(-abs(z))
      out_list[[idx]] <- data.frame(
        Comparison = paste(gi, "-", gj),
        Z          = round(z, 4),
        P.unadj    = p,
        stringsAsFactors = FALSE
      )
      idx <- idx + 1L
    }
  }
  res <- do.call(rbind, out_list)
  res$P.adj <- p.adjust(res$P.unadj, method = "BH")
  res
}

scale_rows <- function(mat) {
  z <- t(scale(t(mat)))
  z[is.na(z)] <- 0
  z
}

# ------------------------------------------------------------------------------
# 1. Load Strategy A Discovery & Independent External Cohorts
# ------------------------------------------------------------------------------
disc     <- readRDS("02_results/tables/Discovery_StrategyA_n106.rds")
val1     <- readRDS("02_results/tables/Val1_GSE89377_clean.rds")
val2     <- readRDS("02_results/tables/Val2_GSE139602_5stage_clean.rds")
deg_all  <- read.csv("02_results/tables/limma_StrategyA_all_genes.csv", stringsAsFactors = FALSE)
succ_deg <- read.csv("02_results/tables/succinylation_DEGs_StrategyA.csv", stringsAsFactors = FALSE)

# ------------------------------------------------------------------------------
# 2. Gene Ontology Enrichment of 235 Succ-DEGs (Fig. 2A)
# ------------------------------------------------------------------------------
message("\n>>> [1/5] Running GO enrichment analysis on 235 Succ-DEGs...")
id_map <- bitr(succ_deg$Gene, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)

ego <- enrichGO(
  gene          = id_map$ENTREZID,
  OrgDb         = org.Hs.eg.db,
  ont           = "ALL",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2,
  readable      = TRUE
)
write.csv(as.data.frame(ego), "02_results/tables/GO_enrichment_SuccDEGs.csv", row.names = FALSE)

ego_df <- as.data.frame(ego) %>%
  group_by(ONTOLOGY) %>%
  slice_min(p.adjust, n = 6, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(
    GeneRatioNum = sapply(strsplit(GeneRatio, "/"), function(x) as.numeric(x[1]) / as.numeric(x[2])),
    Description  = factor(Description, levels = rev(unique(Description)))
  )

p_go <- ggplot(ego_df, aes(x = GeneRatioNum, y = Description, size = Count, color = -log10(p.adjust))) +
  geom_point() +
  facet_grid(ONTOLOGY ~ ., scales = "free_y", space = "free_y") +
  scale_color_gradient(low = "#4DBBD5", high = "#E64B35") +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5)) +
  labs(title = "GO Enrichment of Succinylation DEGs", x = "Gene Ratio", y = NULL)
ggsave("02_results/figures/Fig2A_GO_Enrichment.png", p_go, width = 8.8, height = 6.8, dpi = 300, bg = "white")

# ------------------------------------------------------------------------------
# 3. Three-Algorithm ML Consensus Feature Selection (Fig. 2B-E)
# ------------------------------------------------------------------------------
cand_genes <- Reduce(intersect, list(succ_deg$Gene, rownames(val1$expr), rownames(val2$expr)))
message("\n>>> [2/5] Candidate Succ-DEGs shared across discovery and external cohorts: ", length(cand_genes))

X_disc     <- t(scale_rows(disc$expr_combat[cand_genes, , drop = FALSE]))
y_disc_bin <- ifelse(disc$group == "Cirrhosis", 1, 0)
y_disc_fac <- disc$group

# Stratified 10-fold cross-validation partition
set.seed(2026)
foldid <- integer(length(y_disc_bin))
foldid[y_disc_bin == 0] <- sample(rep(1:10, length.out = sum(y_disc_bin == 0)))
foldid[y_disc_bin == 1] <- sample(rep(1:10, length.out = sum(y_disc_bin == 1)))

# (A) LASSO Logistic Regression (10-fold CV binomial deviance)
set.seed(2026)
cv_lasso <- cv.glmnet(X_disc, y_disc_bin, family = "binomial", alpha = 1,
                      foldid = foldid, type.measure = "deviance")
coef_min <- as.matrix(coef(cv_lasso, s = "lambda.min"))
coef_1se <- as.matrix(coef(cv_lasso, s = "lambda.1se"))
genes_lasso_min <- setdiff(rownames(coef_min)[coef_min[, 1] != 0], "(Intercept)")
genes_lasso_1se <- setdiff(rownames(coef_1se)[coef_1se[, 1] != 0], "(Intercept)")
genes_lasso     <- genes_lasso_min

png("02_results/figures/Fig2B_LASSO_CV.png", width = 2800, height = 1350, res = 300)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 4.5, 1.5))
plot(cv_lasso$glmnet.fit, xvar = "lambda", label = FALSE)
abline(v = log(cv_lasso$lambda.min), lty = 2, col = "#E64B35", lwd = 1.5)
title("LASSO Coefficient Profiles", line = 2.6)
plot(cv_lasso)
title("10-Fold CV Binomial Deviance", line = 2.6)
dev.off()

# (B) Random Forest (ntree = 1,000, default classification mtry = floor(sqrt(p)))
set.seed(2026)
rf_fit   <- randomForest(x = X_disc, y = y_disc_fac, ntree = 1000, importance = TRUE)
rf_imp   <- data.frame(
  Gene             = rownames(importance(rf_fit)),
  MeanDecreaseGini = importance(rf_fit)[, "MeanDecreaseGini"],
  stringsAsFactors = FALSE
) %>% arrange(desc(MeanDecreaseGini))
genes_rf <- head(rf_imp$Gene, 20)

p_rf <- ggplot(head(rf_imp, 20), aes(x = reorder(Gene, MeanDecreaseGini), y = MeanDecreaseGini)) +
  geom_col(fill = "#00A087", width = 0.72) +
  coord_flip() +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5)) +
  labs(title = "Random Forest Top 20 Succinylation Genes", x = NULL, y = "Mean Decrease Gini")
ggsave("02_results/figures/Fig2C_RF_Importance.png", p_rf, width = 6.8, height = 5.6, dpi = 300, bg = "white")

# (C) 10-Fold CV Linear SVM-RFE
message(">>> Running 10-Fold CV Linear SVM-RFE...")
rank_svm_rfe <- function(X_tr, y_tr) {
  rem    <- colnames(X_tr)
  ranked <- character(length(rem))
  pos    <- length(rem)
  while (length(rem) > 1) {
    fit      <- svm(x = X_tr[, rem, drop = FALSE], y = y_tr, kernel = "linear", scale = FALSE)
    w        <- drop(t(fit$coefs) %*% fit$SV)
    ord_w    <- order(w^2)
    n_drop   <- if (length(rem) > 30) max(1, floor(length(rem) * 0.15)) else 1
    drop_idx <- ord_w[1:n_drop]
    ranked[(pos - n_drop + 1):pos] <- rem[drop_idx]
    pos <- pos - n_drop
    rem <- rem[-drop_idx]
  }
  ranked[1] <- rem[1]
  ranked
}

k_grid     <- sort(unique(c(2:25, seq(30, min(60, ncol(X_disc)), by = 5))))
err_mat    <- matrix(NA, nrow = 10, ncol = length(k_grid))
rank_folds <- vector("list", 10)

for (f in 1:10) {
  tr <- foldid != f; te <- foldid == f
  rk <- rank_svm_rfe(X_disc[tr, , drop = FALSE], y_disc_fac[tr])
  rank_folds[[f]] <- rk
  for (j in seq_along(k_grid)) {
    feats <- rk[1:k_grid[j]]
    m_svm <- svm(x = X_disc[tr, feats, drop = FALSE], y = y_disc_fac[tr], kernel = "linear", scale = FALSE)
    pred  <- predict(m_svm, X_disc[te, feats, drop = FALSE])
    err_mat[f, j] <- mean(pred != y_disc_fac[te])
  }
}

cv_svm_df <- data.frame(
  NumFeatures = k_grid,
  Error       = colMeans(err_mat),
  SE          = apply(err_mat, 2, sd) / sqrt(10)
)
best_k         <- cv_svm_df$NumFeatures[which.min(cv_svm_df$Error)]
avg_rank       <- rowMeans(sapply(rank_folds, function(rk) match(colnames(X_disc), rk)))
svm_ranked_all <- colnames(X_disc)[order(avg_rank)]
genes_svm      <- svm_ranked_all[1:max(best_k, 10)]

p_svm <- ggplot(cv_svm_df, aes(NumFeatures, Error)) +
  geom_line(color = "#3C5488", linewidth = 0.9) +
  geom_point(color = "#3C5488", size = 2.2) +
  geom_vline(xintercept = best_k, linetype = "dashed", color = "#E64B35") +
  annotate("text", x = best_k + 2, y = max(cv_svm_df$Error) * 0.92,
           label = paste0("Min Error at k = ", best_k, "\n(CV Err = ", round(min(cv_svm_df$Error), 3), ")"),
           hjust = 0, color = "#E64B35", size = 3.5) +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5)) +
  labs(title = "10-Fold CV Linear SVM-RFE Feature Selection",
       x = "Number of Features", y = "10-Fold CV Error Rate")
ggsave("02_results/figures/Fig2D_SVM_RFE.png", p_svm, width = 6.8, height = 5.0, dpi = 300, bg = "white")

# (D) Consensus Intersection (3/3 unanimous core + 2/3 extended)
hub_3way  <- Reduce(intersect, list(genes_lasso, genes_rf, genes_svm))
all_ml    <- c(genes_lasso, genes_rf, genes_svm)
hub_2of3  <- names(table(all_ml))[table(all_ml) >= 2]
hub_genes <- if (length(hub_3way) >= 3) hub_3way else hub_2of3

ml_summary <- data.frame(
  Gene     = sort(unique(all_ml)),
  LASSO    = sort(unique(all_ml)) %in% genes_lasso,
  RF_Top20 = sort(unique(all_ml)) %in% genes_rf,
  SVM_RFE  = sort(unique(all_ml)) %in% genes_svm
) %>% mutate(VoteCount = LASSO + RF_Top20 + SVM_RFE) %>% arrange(desc(VoteCount), Gene)
write.csv(ml_summary, "02_results/tables/ML_feature_selection_summary.csv", row.names = FALSE)

cat("\n================ Consensus Feature Selection ================\n")
cat("Unanimous 3/3 Core Genes:", paste(hub_3way, collapse = ", "), "\n")
cat("2/3 Extended Consensus Genes:", paste(setdiff(hub_2of3, hub_3way), collapse = ", "), "\n")

# ------------------------------------------------------------------------------
# 4. Frozen Ridge Diagnostic Model + Nested 10-Fold CV Benchmark (Fig. 3A)
# ------------------------------------------------------------------------------
message("\n>>> [3/5] Fitting frozen 3-gene Ridge model and running external ROC validation...")
set.seed(2026)
ridge_fit <- cv.glmnet(X_disc[, hub_genes, drop = FALSE], y_disc_bin,
                       family = "binomial", alpha = 0, foldid = foldid)

# Discovery 10-fold OOF (optimistic internal estimate after full-discovery screening)
oof_pred <- numeric(length(y_disc_bin))
for (f in 1:10) {
  tr <- foldid != f; te <- foldid == f
  m_f <- glmnet(X_disc[tr, hub_genes, drop = FALSE], y_disc_bin[tr],
                family = "binomial", alpha = 0, lambda = ridge_fit$lambda.min)
  oof_pred[te] <- as.numeric(predict(m_f, newx = X_disc[te, hub_genes, drop = FALSE], type = "response"))
}

# Nested 10-fold CV benchmark (repeating within-fold limma + scaling + LASSO + Ridge)
message(">>> [4/5] Running nested 10-fold CV benchmark on ComBat discovery matrix...")
expr_cb        <- as.matrix(disc$expr_combat)
succ_rg_mapped <- intersect(deg_all$Gene[deg_all$is_Succ == TRUE], rownames(expr_cb))
set.seed(2026)
f_nested <- integer(length(y_disc_bin))
f_nested[y_disc_bin == 1] <- sample(rep(1:10, length.out = sum(y_disc_bin == 1)))
f_nested[y_disc_bin == 0] <- sample(rep(1:10, length.out = sum(y_disc_bin == 0)))
pred_nested <- numeric(length(y_disc_bin))

for (k in 1:10) {
  tr <- which(f_nested != k); te <- which(f_nested == k)
  g_tr  <- factor(ifelse(y_disc_bin[tr] == 1, "Cirrhosis", "Healthy"), levels = c("Healthy", "Cirrhosis"))
  tt_tr <- topTable(eBayes(lmFit(expr_cb[, tr], model.matrix(~ g_tr))), coef = 2, number = Inf)
  cand  <- intersect(rownames(tt_tr)[tt_tr$adj.P.Val < 0.05 & abs(tt_tr$logFC) > 0.585], succ_rg_mapped)
  if (length(cand) < 5) cand <- succ_rg_mapped

  X_tr <- t(expr_cb[cand, tr, drop = FALSE])
  X_te <- t(expr_cb[cand, te, drop = FALSE])
  mu   <- colMeans(X_tr)
  sdv  <- apply(X_tr, 2, sd); sdv[sdv == 0] <- 1
  X_tr_s <- scale(X_tr, center = mu, scale = sdv)
  X_te_s <- scale(X_te, center = mu, scale = sdv)

  cv_l <- cv.glmnet(X_tr_s, y_disc_bin[tr], family = "binomial", alpha = 1, nfolds = 5)
  cf   <- as.matrix(coef(cv_l, s = "lambda.min"))
  sel  <- setdiff(rownames(cf)[cf[, 1] != 0], "(Intercept)")
  if (length(sel) < 2) sel <- head(rownames(tt_tr[cand, ])[order(tt_tr[cand, "adj.P.Val"])], 3)

  cv_r <- cv.glmnet(X_tr_s[, sel, drop = FALSE], y_disc_bin[tr], family = "binomial", alpha = 0, nfolds = 5)
  pred_nested[te] <- as.numeric(predict(cv_r, newx = X_te_s[, sel, drop = FALSE], s = "lambda.min", type = "response"))
}
roc_nested <- roc(y_disc_bin, pred_nested, quiet = TRUE)
ci_nested  <- as.numeric(ci.auc(roc_nested, method = "delong"))
write.csv(
  data.frame(Metric = "Nested_10fold_CV_Discovery",
             AUC = round(ci_nested[2], 4), CI_Low = round(ci_nested[1], 4), CI_High = round(ci_nested[3], 4)),
  "02_results/tables/Nested_10fold_CV_Summary.csv",
  row.names = FALSE
)

# External Cohort 1: GSE89377 (Illumina, within-cohort Z-score standardization)
X_val1    <- t(scale_rows(val1$expr[hub_genes, , drop = FALSE]))
pred_val1 <- as.numeric(predict(ridge_fit, newx = X_val1, s = "lambda.min", type = "response"))

# External Cohort 2: GSE139602 (Affymetrix, within-cohort Z-score standardization)
X_val2_all     <- t(scale_rows(val2$expr[hub_genes, , drop = FALSE]))
score_val2_all <- as.numeric(predict(ridge_fit, newx = X_val2_all, s = "lambda.min", type = "link"))
prob_val2_all  <- as.numeric(predict(ridge_fit, newx = X_val2_all, s = "lambda.min", type = "response"))

idx_v2_lc  <- val2$stage %in% c("Healthy", "Compensated_Cirrhosis", "Decompensated_Cirrhosis")
y_v2_lc    <- factor(ifelse(val2$stage[idx_v2_lc] == "Healthy", "Control", "Cirrhosis"), levels = c("Control", "Cirrhosis"))
idx_v2_all <- val2$stage %in% c("Healthy", "Compensated_Cirrhosis", "Decompensated_Cirrhosis", "ACLF")
y_v2_all   <- factor(ifelse(val2$stage[idx_v2_all] == "Healthy", "Control", "LC_ACLF"), levels = c("Control", "LC_ACLF"))

roc_disc     <- roc(y_disc_fac, oof_pred, levels = c("Control", "Cirrhosis"), direction = "<", quiet = TRUE)
roc_val1     <- roc(val1$group, pred_val1, levels = c("Control", "Cirrhosis"), direction = "<", quiet = TRUE)
roc_val2_lc  <- roc(y_v2_lc, prob_val2_all[idx_v2_lc], levels = c("Control", "Cirrhosis"), direction = "<", quiet = TRUE)
roc_val2_all <- roc(y_v2_all, prob_val2_all[idx_v2_all], levels = c("Control", "LC_ACLF"), direction = "<", quiet = TRUE)

fmt_auc <- function(r, nm) {
  ci <- as.numeric(ci.auc(r))
  sprintf("%s: AUC = %.3f (95%% CI: %.3f–%.3f)", nm, ci[2], ci[1], ci[3])
}
cat("\n================ ROC-AUC Validation Summary ================\n")
cat(fmt_auc(roc_disc, "Discovery OOF (n=106, optimistic)"), "\n")
cat(sprintf("Nested 10-fold CV (n=106): AUC = %.4f (95%% CI: %.4f–%.4f)\n", ci_nested[2], ci_nested[1], ci_nested[3]))
cat(fmt_auc(roc_val1, "External Val1 GSE89377 Illumina (n=25)"), "\n")
cat(fmt_auc(roc_val2_lc, "External Val2 GSE139602 LC (n=26)"), "\n")
cat(fmt_auc(roc_val2_all, "External Val2 GSE139602 LC+ACLF (n=34)"), "\n")

roc_to_df_clean <- function(r, label) {
  data.frame(FPR = 1 - r$specificities, TPR = r$sensitivities, Cohort = label) %>%
    arrange(FPR, TPR)
}
roc_df <- bind_rows(
  roc_to_df_clean(roc_disc,     fmt_auc(roc_disc,     "Discovery OOF (n=106)")),
  roc_to_df_clean(roc_val1,     fmt_auc(roc_val1,     "Val1: GSE89377 (n=25)")),
  roc_to_df_clean(roc_val2_lc,  fmt_auc(roc_val2_lc,  "Val2: GSE139602 LC (n=26)")),
  roc_to_df_clean(roc_val2_all, fmt_auc(roc_val2_all, "Val2: GSE139602 LC+ACLF (n=34)"))
)
roc_df$Cohort <- factor(roc_df$Cohort, levels = unique(roc_df$Cohort))

p_roc <- ggplot(roc_df, aes(FPR, TPR, color = Cohort, group = Cohort)) +
  geom_path(linewidth = 1.15) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey60") +
  scale_color_manual(values = c("#E64B35", "#3C5488", "#00A087", "#F39B7F")) +
  coord_equal() +
  theme_bw(base_size = 12) +
  theme(
    legend.position   = c(0.63, 0.20),
    legend.background = element_rect(fill = scales::alpha("white", 0.88), color = "grey80"),
    plot.title        = element_text(face = "bold", hjust = 0.5)
  ) +
  labs(title = "Diagnostic Performance of Succinylation Signature across Cohorts",
       x = "1 - Specificity (False Positive Rate)", y = "Sensitivity (True Positive Rate)", color = NULL)
ggsave("02_results/figures/Fig3A_ROC_MultiCohort.png", p_roc, width = 7.6, height = 6.4, dpi = 300, bg = "white")

# ------------------------------------------------------------------------------
# 5. GSE139602 Five-Stage Progression & Dunn's BH Post-Hoc Comparisons (Fig. 3B-C)
# ------------------------------------------------------------------------------
message("\n>>> [5/5] Evaluating 5-stage escalation in GSE139602 (Healthy -> ACLF)...")
prog_df <- data.frame(
  Stage     = val2$stage,
  StageNum  = as.numeric(val2$stage),
  SuccScore = score_val2_all
)
kw_p     <- kruskal.test(SuccScore ~ Stage, data = prog_df)$p.value
sp_res   <- cor.test(prog_df$StageNum, prog_df$SuccScore, method = "spearman", exact = FALSE)
dunn_res <- run_dunn_bh(prog_df$SuccScore, prog_df$Stage)

stage_summary <- prog_df %>%
  group_by(Stage) %>%
  summarise(n = n(), Median = round(median(SuccScore), 3),
            IQR = round(IQR(SuccScore), 3), Mean = round(mean(SuccScore), 3), .groups = "drop")
write.csv(stage_summary, "02_results/tables/GSE139602_5Stage_Medians.csv", row.names = FALSE)
write.csv(dunn_res,      "02_results/tables/GSE139602_5Stage_Dunn_BH.csv", row.names = FALSE)

cat("\nPer-stage summary (GSE139602):\n")
print(as.data.frame(stage_summary), row.names = FALSE)
cat("\nDunn's BH-adjusted pairwise post-hoc test:\n")
print(dunn_res, row.names = FALSE)

p_prog <- ggplot(prog_df, aes(Stage, SuccScore, fill = Stage)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.78, width = 0.58) +
  geom_jitter(width = 0.14, size = 2.2, alpha = 0.85) +
  stat_summary(fun = median, geom = "line", aes(group = 1), color = "#B2182B", linewidth = 0.9, linetype = "dashed") +
  scale_fill_manual(values = c("#4DBBD5", "#91D1C2", "#F39B7F", "#E64B35", "#842029")) +
  scale_x_discrete(labels = c("Healthy\n(n=6)", "eCLD\n(n=5)", "Compensated\nLC (n=8)",
                              "Decompensated\nLC (n=12)", "ACLF\n(n=8)")) +
  theme_bw(base_size = 12) +
  theme(legend.position = "none", plot.title = element_text(face = "bold", hjust = 0.5)) +
  labs(title = "Dynamic Escalation of Succinylation Signature from Healthy to ACLF (GSE139602)",
       subtitle = sprintf("Kruskal-Wallis P = %.2e | Spearman trend rho = %.3f (P = %.2e)",
                          kw_p, sp_res$estimate, sp_res$p.value),
       x = NULL, y = "Succinylation Signature Score (Logit)")
ggsave("02_results/figures/Fig3B_GSE139602_5Stage_Score.png", p_prog, width = 8.4, height = 5.6, dpi = 300, bg = "white")

hub_long <- as.data.frame(t(val2$expr[hub_genes, , drop = FALSE])) %>%
  mutate(Stage = val2$stage) %>%
  pivot_longer(cols = all_of(hub_genes), names_to = "Gene", values_to = "Expr")

p_hub_stage <- ggplot(hub_long, aes(Stage, Expr, fill = Stage)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.78, width = 0.6) +
  geom_jitter(width = 0.15, size = 1.4, alpha = 0.75) +
  facet_wrap(~ Gene, scales = "free_y", ncol = min(4, length(hub_genes))) +
  scale_fill_manual(values = c("#4DBBD5", "#91D1C2", "#F39B7F", "#E64B35", "#842029")) +
  scale_x_discrete(labels = c("H", "eCLD", "CC", "DC", "ACLF")) +
  theme_bw(base_size = 10) +
  theme(legend.position = "none", strip.text = element_text(face = "bold")) +
  labs(title = "Core Succinylation Signature Genes across Disease Progression (GSE139602)",
       x = NULL, y = "Normalized Expression (log2)")
ggsave("02_results/figures/Fig3C_GSE139602_HubGenes_5Stage.png",
       p_hub_stage, width = 10.5, height = max(4.2, ceiling(length(hub_genes) / 4) * 3.2), dpi = 300, bg = "white")

saveRDS(
  list(hub_genes = hub_genes, hub_3way = hub_3way, hub_2of3 = hub_2of3,
       ridge_fit = ridge_fit, ml_summary = ml_summary, dunn_res = dunn_res),
  "02_results/tables/Step2_ML_HubGenes_Model.rds"
)

writeLines(capture.output(sessionInfo()), "02_results/logs/sessionInfo_02.txt")
message("\n>>> Step 02 completed successfully (Fig. 2-3, Nested CV, and Dunn's BH saved).")
