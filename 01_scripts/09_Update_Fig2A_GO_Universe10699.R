# ==============================================================================
# 01_scripts/09_Update_Fig2A_GO_Universe10699.R
# Background-matched GO over-representation analysis of the 235 Succ-DEGs
# (primary universe = 10,699 shared expressed discovery genes; stringent
# sensitivity universe = 1,328 mapped CPLM 4.0 Succ-RGs) and regeneration of
# Fig. 2A matching Manuscript v7_Final (167 significant terms: 81 BP, 37 CC, 49 MF).
# ==============================================================================
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(dplyr)
  library(ggplot2)
  library(stringr)
})

tab_dir <- "02_results/tables"
fig_dir <- "02_results/figures"
dir.create(tab_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

go_10699_fp <- file.path(tab_dir, "Audit_GO_Universe10699.csv")
go_1328_fp  <- file.path(tab_dir, "Audit_GO_Universe1328.csv")

# Auto-compute background-matched GO tables from Step 01 output if not yet present
if (!file.exists(go_10699_fp) || !file.exists(go_1328_fp)) {
  cat("Computing background-matched GO enrichment (universe = 10,699 and 1,328)...\n")
  deg_all <- read.csv(file.path(tab_dir, "limma_StrategyA_all_genes.csv"), check.names = FALSE)
  deg_all$is_Succ <- tolower(as.character(deg_all$is_Succ)) %in% c("true", "t", "1", "yes")

  succ_deg <- deg_all$Gene[deg_all$is_Succ & deg_all$adj.P.Val < 0.05 & abs(deg_all$logFC) > 0.585]
  univ_10699 <- unique(deg_all$Gene)
  univ_1328  <- unique(deg_all$Gene[deg_all$is_Succ])

  ego_10699 <- enrichGO(
    gene          = succ_deg,
    universe      = univ_10699,
    OrgDb         = org.Hs.eg.db,
    keyType       = "SYMBOL",
    ont           = "ALL",
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.2
  )
  ego_1328 <- enrichGO(
    gene          = succ_deg,
    universe      = univ_1328,
    OrgDb         = org.Hs.eg.db,
    keyType       = "SYMBOL",
    ont           = "ALL",
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.2
  )

  write.csv(as.data.frame(ego_10699), go_10699_fp, row.names = FALSE)
  write.csv(as.data.frame(ego_1328),  go_1328_fp,  row.names = FALSE)
  cat(sprintf("Saved GO tables: universe=10,699 (%d terms) | universe=1,328 (%d terms)\n",
              nrow(as.data.frame(ego_10699)), nrow(as.data.frame(ego_1328))))
}

go_df <- read.csv(go_10699_fp, check.names = FALSE)

# Top 6 terms per ontology by Benjamini-Hochberg adjusted P value
top_go <- go_df %>%
  group_by(ONTOLOGY) %>%
  arrange(p.adjust, desc(FoldEnrichment)) %>%
  slice_head(n = 6) %>%
  ungroup() %>%
  mutate(
    ONTOLOGY   = factor(ONTOLOGY, levels = c("BP", "CC", "MF"),
                        labels = c("Biological Process (81 terms)",
                                   "Cellular Component (37 terms)",
                                   "Molecular Function (49 terms)")),
    Desc_Short = str_wrap(Description, width = 44),
    NegLog10P  = -log10(p.adjust)
  ) %>%
  arrange(ONTOLOGY, FoldEnrichment) %>%
  mutate(Desc_Short = factor(Desc_Short, levels = unique(Desc_Short)))

p_fig2A <- ggplot(top_go, aes(x = FoldEnrichment, y = Desc_Short,
                              size = Count, colour = NegLog10P)) +
  geom_segment(aes(x = 0, xend = FoldEnrichment, y = Desc_Short, yend = Desc_Short),
               colour = "#CBD5E0", linewidth = 0.55) +
  geom_point(alpha = 0.92) +
  facet_grid(ONTOLOGY ~ ., scales = "free_y", space = "free_y") +
  scale_colour_gradient(low = "#3182CE", high = "#C53030", name = expression(-log[10](adj.~italic(P)))) +
  scale_size_continuous(range = c(2.4, 5.5), name = "Gene count") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(
    title    = "Background-matched GO enrichment of 235 Succ-DEGs",
    subtitle = "Universe = 10,699 shared expressed discovery genes (167 significant terms, BH adj. P < 0.05)",
    x        = "Fold enrichment",
    y        = NULL
  ) +
  theme_classic(base_size = 8.4, base_family = "sans") +
  theme(
    plot.title         = element_text(face = "bold", size = 9.5, colour = "#1B365D"),
    plot.subtitle      = element_text(size = 7.6, colour = "#4A5568"),
    axis.title         = element_text(face = "bold", size = 8.4),
    axis.text.y        = element_text(size = 7.2, colour = "#1F2328", lineheight = 0.9),
    axis.line          = element_line(linewidth = 0.45, colour = "#1F2328"),
    strip.background   = element_rect(fill = "#EEF2F7", colour = "#CBD5E0", linewidth = 0.35),
    strip.text         = element_text(face = "bold", size = 7.8, colour = "#1B365D"),
    panel.grid.major.x = element_line(colour = "#EDF2F7", linewidth = 0.3)
  )

ggsave(file.path(fig_dir, "Fig2A_GO_Universe10699.png"), p_fig2A,
       width = 170, height = 148, units = "mm", dpi = 300, bg = "white")
tryCatch({
  ggsave(file.path(fig_dir, "Fig2A_GO_Universe10699.pdf"), p_fig2A,
         width = 170, height = 148, units = "mm", device = cairo_pdf, bg = "white")
}, error = function(e) {
  ggsave(file.path(fig_dir, "Fig2A_GO_Universe10699.pdf"), p_fig2A,
         width = 170, height = 148, units = "mm", device = "pdf", bg = "white")
})
cat("Saved Fig2A_GO_Universe10699 (.png & .pdf, 170 x 148 mm, 300 dpi)\n")
