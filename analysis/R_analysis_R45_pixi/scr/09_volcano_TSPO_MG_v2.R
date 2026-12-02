# AIM ---------------------------------------------------------------------
# alternative versions of the volcano plot of 08_volcano_TSPO_MG.R (single cell DE in MG only, cytokine and Fe vs BASELINE in the same figure, with TSPO highlighted).
# three plots:
# 1. same of 08, but labelling the top 15 up and top 15 down genes per treatment
# 2. same of 1, but with the low adjusted pvalues clipped, so the points are detached from the canvas
# 3. no clipping, only a curated panel of inflammatory and iron-responsive genes is labelled (if significant)
# no new test is run, the table of 05_DE_fullObject.R is used.

# LIBRARIES ---------------------------------------------------------------
library(tidyverse)
library(ggrepel)

# PARAMETERS ------------------------------------------------------------------
gene_highlight <- "TSPO"
ct <- "MG"
list_treat <- c("cytokine", "Fe")

# thresholds used to call a gene as DEG, same of 05_DE_fullObject.R
padj_thr <- 0.05
lfc_thr <- 1

# floor of the adjusted pvalue for the clipped plot: padj lower than this (including 0) is set to this value
padj_floor <- 1e-309
# extra space above the clipped points, as fraction of the y range
y_expand <- 0.1

folder_plot <- "../../out/image/09_volcano_TSPO_MG_v2/"
dir.create(folder_plot, showWarnings = FALSE, recursive = TRUE)

# read in the data --------------------------------------------------------
df_sc <- read_tsv("../../out/table/05_DE_sc/05_DE_sc_treatvsBASELINE_expertAnno.l1.tsv", show_col_types = FALSE) %>%
  filter(cell_id == ct, ident.1 %in% list_treat) %>%
  mutate(ident.1 = factor(ident.1, levels = list_treat))

# wrangling ---------------------------------------------------------------
test_significant <- df_sc %>%
  filter(abs(avg_log2FC) > lfc_thr & p_val_adj < padj_thr)

# label only the top 15 up and top 15 down genes per treatment to keep the plot readable. TSPO is labelled separately
test_label <- test_significant %>%
  filter(gene != gene_highlight) %>%
  mutate(direction = if_else(avg_log2FC > 0, "up", "down")) %>%
  group_by(ident.1, direction) %>%
  arrange(p_val_adj, desc(abs(avg_log2FC))) %>%
  dplyr::slice(1:15) %>%
  ungroup()

df_highlight <- df_sc %>%
  filter(gene == gene_highlight)

df_highlight %>%
  print(width = Inf)

# plot top 15 up and down -------------------------------------------------
p_volcano <- df_sc %>%
  ggplot(aes(x = avg_log2FC, y = -log(p_val_adj))) +
  geom_point(alpha = 0.05) +
  geom_point(data = test_significant, col = "red", alpha = 0.5) +
  geom_vline(xintercept = c(-lfc_thr, lfc_thr), col = "gray", linetype = "dashed") +
  geom_hline(yintercept = (-log(padj_thr)), col = "gray", linetype = "dashed") +
  geom_text_repel(data = test_label, aes(label = gene), size = 2, segment.alpha = 0.4, max.overlaps = Inf, force = 20, max.iter = 100000) +
  geom_point(data = df_highlight, shape = 21, fill = "dodgerblue", col = "black", size = 3) +
  geom_text_repel(data = df_highlight, aes(label = gene), fontface = "bold", size = 3.5, col = "dodgerblue4",
                  min.segment.length = 0, box.padding = 2, seed = 21, bg.color = "white", bg.r = 0.15) +
  facet_wrap(~ident.1, scales = "free") +
  theme_bw() +
  theme(strip.background = element_blank()) +
  labs(title = paste0(ct, " vs BASELINE (single cell) - ", gene_highlight),
       caption = paste0("red: padj < ", padj_thr, " and |log2FC| > ", lfc_thr, ". blue: ", gene_highlight))
p_volcano

ggsave(paste0(folder_plot, "09_volcano_sc_", ct, "_", gene_highlight, "_", paste(list_treat, collapse = "_"), "_vs_BASELINE.pdf"),
       plot = p_volcano, width = 12, height = 6)

# plot clipped ------------------------------------------------------------
# the padj is clipped to padj_floor (only for the position of the points, the DEG call is on the original padj)
# and the y axis has some headroom, so the most significant points are detached from the canvas
df_sc_clip <- df_sc %>%
  mutate(p_val_adj = pmax(p_val_adj, padj_floor))
test_significant_clip <- test_significant %>%
  mutate(p_val_adj = pmax(p_val_adj, padj_floor))
df_highlight_clip <- df_highlight %>%
  mutate(p_val_adj = pmax(p_val_adj, padj_floor))
test_label_clip <- test_label %>%
  mutate(p_val_adj = pmax(p_val_adj, padj_floor))

p_volcano_clip <- df_sc_clip %>%
  ggplot(aes(x = avg_log2FC, y = -log(p_val_adj))) +
  geom_point(alpha = 0.05) +
  geom_point(data = test_significant_clip, col = "red", alpha = 0.5) +
  geom_vline(xintercept = c(-lfc_thr, lfc_thr), col = "gray", linetype = "dashed") +
  geom_hline(yintercept = (-log(padj_thr)), col = "gray", linetype = "dashed") +
  geom_text_repel(data = test_label_clip, aes(label = gene), size = 2.5, segment.alpha = 0.4, max.overlaps = Inf) +
  geom_point(data = df_highlight_clip, shape = 21, fill = "dodgerblue", col = "black", size = 3) +
  geom_text_repel(data = df_highlight_clip, aes(label = gene), fontface = "bold", size = 3.5, col = "dodgerblue4",
                  min.segment.length = 0, box.padding = 2, seed = 21, bg.color = "white", bg.r = 0.15) +
  facet_wrap(~ident.1, scales = "free") +
  scale_y_continuous(expand = expansion(mult = c(0.02, y_expand))) +
  theme_bw() +
  theme(strip.background = element_blank()) +
  labs(title = paste0(ct, " vs BASELINE (single cell) - ", gene_highlight),
       y = paste0("-log(p_val_adj), clipped at ", padj_floor),
       caption = paste0("red: padj < ", padj_thr, " and |log2FC| > ", lfc_thr, ". blue: ", gene_highlight,
                        ". padj < ", padj_floor, " set to ", padj_floor))
p_volcano_clip

ggsave(paste0(folder_plot, "09_volcano_sc_", ct, "_", gene_highlight, "_", paste(list_treat, collapse = "_"), "_vs_BASELINE_clipped.pdf"),
       plot = p_volcano_clip, width = 12, height = 6)

# plot gene panel ---------------------------------------------------------
# no clipping of the pvalues, only a curated panel of genes is labelled (and TSPO).
# same panel and same color in both comparisons.
# inflammatory: cytokines (IL1B, TNF, CXCL8, IL1RN), chemokines (CCL2, CCL3, CCL20, CXCL9, CXCL10), PTGS2, NLRP3 (inflammasome), NFKB1 (NF-kB), IDO1,
#   complement (C3, C1QB), S100 alarmins (S100A8, S100A9, S100A12), TIMP1
# iron-responsive: storage (FTH1), heme catabolism (HMOX1), iron import/export (SLC11A1, SLC11A2, TFRC, SLC40A1), hepcidin (HAMP), CD163, heme synthesis (ALAS1, FECH)
genes_panel <- c("IL1B", "TNF", "CXCL8", "IL1RN", "CCL2", "CCL3", "CCL20", "CXCL9", "CXCL10", "PTGS2", "NLRP3", "NFKB1", "IDO1",
                 "C3", "C1QB", "S100A8", "S100A9", "S100A12", "TIMP1",
                 "FTH1", "HMOX1", "SLC11A1", "SLC11A2", "TFRC", "SLC40A1", "HAMP", "CD163", "ALAS1", "FECH")

# label a panel gene only in the comparisons where it is significant (same thresholds used to call a DEG)
df_panel <- df_sc %>%
  filter(gene %in% genes_panel, abs(avg_log2FC) > lfc_thr & p_val_adj < padj_thr)

# check the panel genes labelled in each comparison
df_panel %>%
  dplyr::select(ident.1, gene, avg_log2FC, p_val_adj) %>%
  arrange(ident.1, desc(avg_log2FC)) %>%
  print(n = Inf)

p_volcano_panel <- df_sc %>%
  ggplot(aes(x = avg_log2FC, y = -log(p_val_adj))) +
  geom_point(alpha = 0.05) +
  geom_point(data = test_significant, col = "red", alpha = 0.5) +
  geom_vline(xintercept = c(-lfc_thr, lfc_thr), col = "gray", linetype = "dashed") +
  geom_hline(yintercept = (-log(padj_thr)), col = "gray", linetype = "dashed") +
  geom_point(data = df_panel, shape = 21, fill = "orange", col = "black", size = 2.5) +
  geom_text_repel(data = df_panel, aes(label = gene), size = 3, col = "black", segment.alpha = 0.5,
                  min.segment.length = 0, box.padding = 0.6, max.overlaps = Inf, force = 10, max.iter = 100000, seed = 21,
                  bg.color = "white", bg.r = 0.15) +
  geom_point(data = df_highlight, shape = 21, fill = "dodgerblue", col = "black", size = 3) +
  geom_text_repel(data = df_highlight, aes(label = gene), fontface = "bold", size = 3.5, col = "dodgerblue4",
                  min.segment.length = 0, box.padding = 2, seed = 21, bg.color = "white", bg.r = 0.15) +
  facet_wrap(~ident.1, scales = "free") +
  theme_bw() +
  theme(strip.background = element_blank()) +
  labs(title = paste0(ct, " vs BASELINE (single cell) - gene panel and ", gene_highlight),
       caption = paste0("red: padj < ", padj_thr, " and |log2FC| > ", lfc_thr, ". orange: gene panel (inflammatory and iron-responsive). blue: ", gene_highlight))
p_volcano_panel

ggsave(paste0(folder_plot, "09_volcano_sc_", ct, "_", gene_highlight, "_", paste(list_treat, collapse = "_"), "_vs_BASELINE_genePanel.pdf"),
       plot = p_volcano_panel, width = 12, height = 7)
