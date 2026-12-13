# ==============================================================================
# 01_scripts/01_StrategyA_Fig1.R
# Multi-Omics Analysis of Lysine Succinylation in LC and ACLF
# Step 1: Bulk GEO Cohort Preprocessing, Batch-Blocked limma (Strategy A, n=106),
#         Canonical Succinylation Regulator Audit, and Fig. 1A-C
# ==============================================================================
# Discovery Cohort (Strategy A, n = 106):
#   - GSE25097 (GPL10687; non-tumor subset: 40 Cirrhosis, 6 Healthy)
#   - GSE14323 (GPL571;   41 HCV-Cirrhosis, 19 Healthy)
# Independent External Validation Cohorts:
#   - GSE89377 (Illumina GPL6947; non-tumor subset: 12 Cirrhosis, 13 Normal)
#   - GSE139602 (Affymetrix GPL13667; 5-stage progression: 6 Healthy, 5 eCLD,
#                8 CC, 12 DC, 8 ACLF; n = 39)
# Succinylation Catalog:
#   - CPLM 4.0 human lysine succinylation substrates (1,791 unique HGNC genes)
# ==============================================================================

rm(list = ls())
gc()
graphics.off()

suppressPackageStartupMessages({
  library(GEOquery)
  library(dplyr)
  library(limma)
  library(sva)
  library(AnnotationDbi)
  library(hgu133a2.db)
  library(illuminaHumanv3.db)
  library(hgu219.db)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
  library(gtable)
  library(grid)
})

set.seed(2026)

dir.create("02_results/tables",  recursive = TRUE, showWarnings = FALSE)
dir.create("02_results/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("02_results/logs",    recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 1. Helper Functions
# ------------------------------------------------------------------------------
load_geo_eset <- function(gse_id, raw_dir = "00_raw_data/GEO_Bulk") {
  rds_file <- file.path(raw_dir, paste0(gse_id, ".rds"))
  gz_file  <- file.path(raw_dir, paste0(gse_id, "_series_matrix.txt.gz"))
  if (file.exists(rds_file)) {
    obj <- readRDS(rds_file)
    return(if (is.list(obj)) obj[[1]] else obj)
  }
  if (file.exists(gz_file)) {
    eset <- getGEO(filename = gz_file, getGPL = FALSE)
    saveRDS(list(eset), rds_file)
    return(eset)
  }
  stop("Missing raw GEO cohort file for ", gse_id, " in ", raw_dir)
}

auto_log2_norm <- function(mat, cohort_name = "") {
  mat <- as.matrix(mat)
  storage.mode(mat) <- "numeric"
  qx <- as.numeric(quantile(mat, c(0, 0.25, 0.5, 0.75, 0.99, 1.0), na.rm = TRUE))
  if ((qx[5] > 100) || (qx[6] - qx[1] > 50 && qx[2] > 0)) {
    mat[mat <= 0] <- NA
    mat <- log2(mat)
    message(cohort_name, ": linear scale detected -> log2 transformed")
  } else {
    message(cohort_name, ": already on log2 scale")
  }
  normalizeBetweenArrays(mat, method = "quantile")
}

probes_to_symbol <- function(expr_mat, probe2sym_vec) {
  syms <- trimws(unname(as.character(probe2sym_vec[rownames(expr_mat)])))
  keep <- !is.na(syms) & syms != "" & syms != "---" & !grepl("///|;", syms)
  expr_mat <- expr_mat[keep, , drop = FALSE]
  syms <- syms[keep]
  ok_row <- rowSums(is.na(expr_mat)) == 0
  expr_mat <- expr_mat[ok_row, , drop = FALSE]
  syms <- syms[ok_row]
  agg_mat <- rowsum(expr_mat, group = syms, reorder = FALSE)
  agg_mat / as.numeric(table(syms)[rownames(agg_mat)])
}

# ------------------------------------------------------------------------------
# 2. Load CPLM 4.0 Human Lysine Succinylation Substrate Gene Catalog (1,791)
# ------------------------------------------------------------------------------
suc_path <- "00_raw_data/GeneCards/succinylation_genes.csv"
if (!file.exists(suc_path)) {
  stop("Missing CPLM 4.0 succinylation gene catalog: ", suc_path)
}
suc_df <- read.csv(suc_path, stringsAsFactors = FALSE)
sym_col_suc <- intersect(c("Gene.Symbol", "Gene", "Symbol"), colnames(suc_df))[1]
suc_genes <- unique(trimws(suc_df[[sym_col_suc]]))
suc_genes <- suc_genes[suc_genes != "" & !is.na(suc_genes)]
message(">>> Loaded CPLM 4.0 human succinylation substrate genes: ", length(suc_genes))

# ------------------------------------------------------------------------------
# 3. Clean Discovery Cohorts (GSE25097 & GSE14323)
# ------------------------------------------------------------------------------
message("\n>>> Processing GSE25097 (GPL10687, non-tumor subset)...")
eset25 <- load_geo_eset("GSE25097")
pd25   <- pData(eset25)
keep25 <- pd25$source_name_ch1 %in% c("healthy", "cirrhotic")
ex25   <- auto_log2_norm(exprs(eset25)[, keep25, drop = FALSE], "GSE25097")
grp25  <- ifelse(pd25$source_name_ch1[keep25] == "healthy", "Control", "Cirrhosis")

gpl_file <- list.files("00_raw_data/GEO_Bulk", pattern = "GPL10687.*soft", full.names = TRUE)[1]
if (is.na(gpl_file) || !file.exists(gpl_file)) {
  stop("Missing GPL10687 SOFT annotation file in 00_raw_data/GEO_Bulk/")
}
gpl_obj <- getGEO(filename = gpl_file)
gpl_tbl <- if (inherits(gpl_obj, "GPL")) Table(gpl_obj) else Table(GPLList(gpl_obj)[[1]])
sym_col <- grep("symbol", colnames(gpl_tbl), ignore.case = TRUE, value = TRUE)[1]
map25   <- setNames(as.character(gpl_tbl[[sym_col]]), as.character(gpl_tbl$ID))
sym25   <- probes_to_symbol(ex25, map25)
message(sprintf("GSE25097 cleaned: %d genes | Control=%d, Cirrhosis=%d",
                nrow(sym25), sum(grp25 == "Control"), sum(grp25 == "Cirrhosis")))

message("\n>>> Processing GSE14323 (GPL571)...")
eset14 <- load_geo_eset("GSE14323")
pd14   <- pData(eset14)
keep14 <- pd14$source_name_ch1 %in% c("Normal liver tissue", "liver tissue with cirrhosis")
ex14   <- auto_log2_norm(exprs(eset14)[, keep14, drop = FALSE], "GSE14323")
grp14  <- ifelse(pd14$source_name_ch1[keep14] == "Normal liver tissue", "Control", "Cirrhosis")
map14  <- mapIds(hgu133a2.db, keys = rownames(ex14), column = "SYMBOL",
                 keytype = "PROBEID", multiVals = "first")
sym14  <- probes_to_symbol(ex14, map14)
message(sprintf("GSE14323 cleaned: %d genes | Control=%d, Cirrhosis=%d",
                nrow(sym14), sum(grp14 == "Control"), sum(grp14 == "Cirrhosis")))

# ------------------------------------------------------------------------------
# 4. Clean Independent External Cohorts (GSE89377 & GSE139602)
# ------------------------------------------------------------------------------
message("\n>>> Processing External Validation 1: GSE89377 (Illumina GPL6947, non-tumor subset)...")
eset89 <- load_geo_eset("GSE89377")
pd89   <- pData(eset89)
keep89 <- grepl("^N-|^CS-", pd89$title)
ex89   <- auto_log2_norm(exprs(eset89)[, keep89, drop = FALSE], "GSE89377")
grp89  <- factor(ifelse(grepl("^N-", pd89$title[keep89]), "Control", "Cirrhosis"),
                 levels = c("Control", "Cirrhosis"))
map89  <- mapIds(illuminaHumanv3.db, keys = rownames(ex89), column = "SYMBOL",
                 keytype = "PROBEID", multiVals = "first")
sym89  <- probes_to_symbol(ex89, map89)
saveRDS(list(expr = sym89, group = grp89, pheno = pd89[keep89, ]),
        "02_results/tables/Val1_GSE89377_clean.rds")
message(sprintf("GSE89377 cleaned: %d genes | Control=%d, Cirrhosis=%d",
                nrow(sym89), sum(grp89 == "Control"), sum(grp89 == "Cirrhosis")))

message("\n>>> Processing External Progression Cohort: GSE139602 (GPL13667, 5 stages)...")
eset139 <- load_geo_eset("GSE139602")
pd139   <- pData(eset139)
ex139   <- auto_log2_norm(exprs(eset139), "GSE139602")
map139  <- mapIds(hgu219.db, keys = rownames(ex139), column = "SYMBOL",
                  keytype = "PROBEID", multiVals = "first")
sym139  <- probes_to_symbol(ex139, map139)
stage139 <- factor(case_when(
  grepl("Healthy", pd139$characteristics_ch1, ignore.case = TRUE)               ~ "Healthy",
  grepl("eCLD", pd139$characteristics_ch1, ignore.case = TRUE)                  ~ "eCLD",
  grepl("Compensated", pd139$characteristics_ch1, ignore.case = TRUE)           ~ "Compensated_Cirrhosis",
  grepl("Decomp", pd139$characteristics_ch1, ignore.case = TRUE)                ~ "Decompensated_Cirrhosis",
  grepl("Acute-on-chronic|ACLF", pd139$characteristics_ch1, ignore.case = TRUE) ~ "ACLF",
  TRUE                                                                          ~ NA_character_
), levels = c("Healthy", "eCLD", "Compensated_Cirrhosis", "Decompensated_Cirrhosis", "ACLF"))
saveRDS(list(expr = sym139, stage = stage139, pheno = pd139),
        "02_results/tables/Val2_GSE139602_5stage_clean.rds")
print(table(stage139, useNA = "ifany"))

# ------------------------------------------------------------------------------
# 5. Merge Strategy A Discovery Cohort (n = 106) & Harmonize for PCA/Heatmap/ML
# ------------------------------------------------------------------------------
common_disc <- intersect(rownames(sym25), rownames(sym14))
disc_raw    <- cbind(sym25[common_disc, , drop = FALSE], sym14[common_disc, , drop = FALSE])
batch_disc  <- factor(c(rep("GSE25097", ncol(sym25)), rep("GSE14323", ncol(sym14))))
group_disc  <- factor(c(grp25, grp14), levels = c("Control", "Cirrhosis"))

# Filter near-zero-variance transcripts (per-batch variance > 1e-8 in both cohorts)
keep_var <- sapply(levels(batch_disc), function(b) {
  apply(disc_raw[, batch_disc == b, drop = FALSE], 1, var, na.rm = TRUE) > 1e-8
})
disc_raw <- disc_raw[rowSums(keep_var) == length(levels(batch_disc)), , drop = FALSE]

# ComBat harmonized matrix (strictly for PCA, heatmap visualization, and ML input)
disc_combat <- ComBat(
  dat         = disc_raw,
  batch       = batch_disc,
  mod         = model.matrix(~ group_disc),
  par.prior   = TRUE,
  prior.plots = FALSE
)

# ------------------------------------------------------------------------------
# 6. Single-Step Batch-Blocked limma (~ 0 + group + batch) on Unadjusted Matrix
# ------------------------------------------------------------------------------
design_blk <- model.matrix(~ 0 + group_disc + batch_disc)
colnames(design_blk)[1:2] <- c("Control", "Cirrhosis")
fit_blk <- eBayes(contrasts.fit(
  lmFit(disc_raw, design_blk),
  makeContrasts(Cirrhosis - Control, levels = design_blk)
))
deg_all         <- topTable(fit_blk, number = Inf, adjust.method = "BH")
deg_all$Gene    <- rownames(deg_all)
deg_all$is_Succ <- deg_all$Gene %in% suc_genes

succ_deg <- deg_all %>%
  filter(is_Succ, adj.P.Val < 0.05, abs(logFC) > 0.585) %>%
  arrange(adj.P.Val)

# Audit canonical succinylation regulators & succinyl-CoA metabolic enzymes (V3)
canonical_regs <- c("SIRT5", "OXCT1", "OGDH", "SUCLG1", "SUCLA2", "SUCLG2", "KAT2A",
                    "DYNC1I2", "PTCD3", "STAT1")
reg_tbl <- deg_all %>%
  filter(Gene %in% canonical_regs) %>%
  dplyr::select(Gene, logFC, AveExpr, t, P.Value, adj.P.Val, is_Succ) %>%
  arrange(adj.P.Val)

saveRDS(
  list(expr_raw = disc_raw, expr_combat = disc_combat,
       group = group_disc, batch = batch_disc),
  "02_results/tables/Discovery_StrategyA_n106.rds"
)
write.csv(deg_all,  "02_results/tables/limma_StrategyA_all_genes.csv", row.names = FALSE)
write.csv(succ_deg, "02_results/tables/succinylation_DEGs_StrategyA.csv", row.names = FALSE)
write.csv(reg_tbl,  "02_results/tables/Bulk_Canonical_Regulators_limma.csv", row.names = FALSE)

cat("\n================ Strategy A Discovery Summary ================\n")
cat(sprintf("Samples: n = %d (Control = %d, Cirrhosis = %d) | Shared genes: %d\n",
            ncol(disc_raw), sum(group_disc == "Control"), sum(group_disc == "Cirrhosis"), nrow(disc_raw)))
cat(sprintf("All DEGs (adj.P < 0.05, |log2FC| > 0.585): %d (Up = %d, Down = %d)\n",
            sum(deg_all$adj.P.Val < 0.05 & abs(deg_all$logFC) > 0.585),
            sum(deg_all$adj.P.Val < 0.05 & deg_all$logFC > 0.585),
            sum(deg_all$adj.P.Val < 0.05 & deg_all$logFC < -0.585)))
cat(sprintf("Mapped CPLM 4.0 Succ-RGs: %d | Succ-DEGs: %d (Up = %d, Down = %d)\n",
            sum(deg_all$is_Succ), nrow(succ_deg), sum(succ_deg$logFC > 0), sum(succ_deg$logFC < 0)))
cat("\nCanonical succinylation regulators & core signature genes:\n")
print(reg_tbl, row.names = FALSE)

# ------------------------------------------------------------------------------
# 7. Generate Publication-Grade Fig. 1A, 1B, 1C (300 dpi)
# ------------------------------------------------------------------------------
make_pca_df <- function(mat, label) {
  p   <- prcomp(t(mat), scale. = TRUE)
  pct <- round(summary(p)$importance[2, 1:2] * 100, 1)
  data.frame(
    PC1   = p$x[, 1],
    PC2   = p$x[, 2],
    Batch = batch_disc,
    Group = group_disc,
    Stage = paste0(label, " (PC1 ", pct[1], "%, PC2 ", pct[2], "%)")
  )
}
pca_df <- rbind(make_pca_df(disc_raw, "Before ComBat"),
                make_pca_df(disc_combat, "After ComBat"))
pca_df$Stage <- factor(pca_df$Stage, levels = unique(pca_df$Stage))

p_pca <- ggplot(pca_df, aes(PC1, PC2, color = Batch, shape = Group)) +
  geom_point(size = 2.8, alpha = 0.85) +
  facet_wrap(~ Stage, scales = "free") +
  scale_color_manual(values = c(GSE14323 = "#E64B35", GSE25097 = "#4DBBD5")) +
  theme_bw(base_size = 12) +
  theme(
    strip.background = element_rect(fill = "grey95"),
    strip.text       = element_text(face = "bold"),
    plot.title       = element_text(face = "bold", hjust = 0.5)
  ) +
  labs(title = "Batch Effect Removal in Affymetrix Discovery Cohort (n = 106)")
ggsave("02_results/figures/Fig1A_PCA_StrategyA.png", p_pca, width = 10.2, height = 4.6, dpi = 300, bg = "white")

succ_plot <- deg_all %>%
  filter(is_Succ) %>%
  mutate(Sig = case_when(
    adj.P.Val < 0.05 & logFC >  0.585 ~ "Up",
    adj.P.Val < 0.05 & logFC < -0.585 ~ "Down",
    TRUE                              ~ "NS"
  ))
top_p   <- succ_plot %>% filter(Sig != "NS") %>% group_by(Sig) %>% slice_min(adj.P.Val, n = 8)
top_fc  <- succ_plot %>% filter(Sig != "NS") %>% group_by(Sig) %>% slice_max(abs(logFC), n = 4)
top_lab <- bind_rows(top_p, top_fc) %>% distinct(Gene, .keep_all = TRUE)

p_vol <- ggplot(succ_plot, aes(logFC, -log10(adj.P.Val), color = Sig)) +
  geom_point(alpha = 0.75, size = 2) +
  scale_color_manual(values = c(Up = "#D62728", Down = "#1F77B4", NS = "grey78")) +
  geom_text_repel(data = top_lab, aes(label = Gene), size = 3.2,
                  box.padding = 0.45, point.padding = 0.25, force = 2.5,
                  max.overlaps = 40, show.legend = FALSE) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
  geom_vline(xintercept = c(-0.585, 0.585), linetype = "dashed", color = "grey40") +
  theme_bw(base_size = 13) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5)) +
  labs(title = "Succinylation DEGs in Discovery Cohort (n = 106)",
       x = "log2 Fold Change (Cirrhosis vs Control)", y = "-log10(adj.P.Val)")
ggsave("02_results/figures/Fig1B_Volcano_StrategyA.png", p_vol, width = 8.0, height = 6.2, dpi = 300, bg = "white")

top_up   <- succ_deg %>% filter(logFC > 0) %>% slice_min(adj.P.Val, n = 15) %>% pull(Gene)
top_down <- succ_deg %>% filter(logFC < 0) %>% slice_min(adj.P.Val, n = 15) %>% pull(Gene)
ord      <- order(group_disc, batch_disc)
hm_mat   <- disc_combat[c(top_up, top_down), ord, drop = FALSE]
ann_col  <- data.frame(Group = group_disc[ord], Cohort = batch_disc[ord], row.names = colnames(hm_mat))
ann_colors <- list(
  Group  = c(Control = "#4DBBD5", Cirrhosis = "#E64B35"),
  Cohort = c(GSE25097 = "#3C5488", GSE14323 = "#00A087")
)

p_hm <- pheatmap(
  hm_mat, scale = "row", cluster_cols = FALSE, show_colnames = FALSE,
  annotation_col = ann_col, annotation_colors = ann_colors,
  breaks = seq(-2.5, 2.5, length.out = 101),
  color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
  fontsize = 10, fontsize_row = 9,
  main = "Top 30 Succinylation DEGs (15 Up & 15 Down, n = 106)",
  silent = TRUE
)
gt_hm <- gtable_add_cols(p_hm$gtable, widths = unit(1.4, "cm"))
ggsave("02_results/figures/Fig1C_Heatmap_StrategyA.png",
       plot = gt_hm, width = 9.5, height = 6.8, dpi = 300, bg = "white")

writeLines(capture.output(sessionInfo()), "02_results/logs/sessionInfo_01.txt")
message("\n>>> Step 01 completed successfully (Fig. 1A-C and Strategy A tables saved).")
