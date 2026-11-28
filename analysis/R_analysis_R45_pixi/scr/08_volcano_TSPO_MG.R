# AIM ---------------------------------------------------------------------
# volcano plot of the single cell DE in MG only, cytokine and Fe vs BASELINE in the same figure, with TSPO highlighted.
# same style of the volcano of 05_DE_fullObject.R, which saves one pdf per treatment with all the cell types.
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

folder_plot <- "../../out/image/08_volcano_TSPO_MG/"

# read in the data --------------------------------------------------------
df_sc <- read_tsv("../../out/table/05_DE_sc/05_DE_sc_treatvsBASELINE_expertAnno.l1.tsv", show_col_types = FALSE) %>%
  filter(cell_id == ct, ident.1 %in% list_treat) %>%
  mutate(ident.1 = factor(ident.1, levels = list_treat))

# wrangling ---------------------------------------------------------------
test_significant <- df_sc %>%
  filter(abs(avg_log2FC) > lfc_thr & p_val_adj < padj_thr)

# label only the top genes per treatment to keep the plot readable. TSPO is labelled separately
test_label <- test_significant %>%
  filter(gene != gene_highlight) %>%
  group_by(ident.1) %>%
  arrange(p_val_adj) %>%
  dplyr::slice(1:10) %>%
  ungroup()

df_highlight <- df_sc %>%
  filter(gene == gene_highlight)

df_highlight %>%
  print(width = Inf)

# plot --------------------------------------------------------------------
p_volcano <- df_sc %>%
  ggplot(aes(x = avg_log2FC, y = -log(p_val_adj))) +
  geom_point(alpha = 0.05) +
  geom_point(data = test_significant, col = "red", alpha = 0.5) +
  geom_vline(xintercept = c(-lfc_thr, lfc_thr), col = "gray", linetype = "dashed") +
  geom_hline(yintercept = (-log(padj_thr)), col = "gray", linetype = "dashed") +
  geom_text_repel(data = test_label, aes(label = gene), size = 2.5, segment.alpha = 0.4) +
  geom_point(data = df_highlight, shape = 21, fill = "dodgerblue", col = "black", size = 3) +
  geom_text_repel(data = df_highlight, aes(label = gene), fontface = "bold", size = 3.5, col = "dodgerblue4",
                   min.segment.length = 0, box.padding = 2, seed = 21,bg.color = "white",bg.r = 0.15) +
  facet_wrap(~ident.1,scales = "free") +
  theme_bw() +
  theme(strip.background = element_blank()) +
  labs(title = paste0(ct, " vs BASELINE (single cell) - ", gene_highlight),
       caption = paste0("red: padj < ", padj_thr, " and |log2FC| > ", lfc_thr, ". blue: ", gene_highlight))
p_volcano

ggsave(paste0(folder_plot, "08_volcano_sc_", ct, "_", gene_highlight, "_", paste(list_treat, collapse = "_"), "_vs_BASELINE.pdf"),
       plot = p_volcano, width = 12, height = 6)
