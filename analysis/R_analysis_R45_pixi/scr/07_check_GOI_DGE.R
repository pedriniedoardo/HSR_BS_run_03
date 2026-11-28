# AIM ---------------------------------------------------------------------
# look for the stats for a set of genes based on the DGE analysis


# libraries ---------------------------------------------------------------
library(tidyverse)


# output folder -----------------------------------------------------------
folder_plot <- "../../out/image/07_check_GOI_DGE/"

# read in the data --------------------------------------------------------
# the main focus is the expression in MG
DGE_sc <- read_tsv("../../out/table/05_DE_sc/05_DE_sc_treatvsBASELINE_expertAnno.l1.tsv")
# shrunken (ashr) lfc, as used for the DEG calls in 06_DE_pbulk_fullObject.R
# NOTICE: the pseudobulk has only cytokine, Fe and myelin (no CSF treatments)
DGE_pbulk <- read_tsv("../../out/table/06_DE_pbulk/06_DE_pbulk_filterExp_treatvsBASELINE_MG_shr.tsv")

GOI <- c("C1QL1","C1QBP","C1QTNF3","C1QTNF4","C1QL4","C1QTNF7","C1QTNF6","C1QTNF1","C1QB","C1QA","C1QC","C3")

# wrangling ---------------------------------------------------------------
# identify the stat for each gene
# sc
DGE_sc %>%
  filter(cell_id == "MG") %>%
  filter(gene %in% GOI) %>%
  print(n = Inf)

# pbulk 
DGE_pbulk %>%
  filter(symbol %in% GOI) %>%
  print(n = Inf)

# GOI without stats in a comparison are not tested (single cell: min.pct filter, pseudobulk: filterByExpr), this does not mean unchanged
list(single_cell = DGE_sc %>%
       filter(cell_id == "MG") %>%
       dplyr::select(condition = ident.1, gene),
     pseudobulk = DGE_pbulk %>%
       dplyr::select(condition = conditionVsBASELINE, gene = symbol)) %>%
  map(function(df){
    df %>%
      split(f = .$condition) %>%
      map(~ setdiff(GOI, .x$gene))
  }) %>%
  print()

# make a simple plot of the stats
p_volcano_sc <- DGE_sc %>%
  filter(cell_id == "MG") %>%
  filter(gene %in% GOI) %>%
  mutate(test = case_when(abs(avg_log2FC)>1 & p_val_adj < 0.05 ~ 1,
                          T ~ 0)) %>%
  mutate(test = factor(test, levels = c(0,1)),
         neglog10_padj = -log10(p_val_adj)) %>%
  ggplot(aes(x=avg_log2FC,y=neglog10_padj,col = test)) +
  geom_point() +
  ggrepel::geom_text_repel(aes(label = gene), max.overlaps = Inf, show.legend = FALSE) +
  facet_wrap(~ident.1) +
  geom_vline(xintercept = 0, linetype = "dashed",col="gray") +
  theme_bw() +
  scale_color_manual(values = c("0" = "gray25","1" = "red")) +
  theme(strip.background = element_blank()) +
  labs(y = "-log10(adjusted p-value)", caption = "points on the upper border: adjusted p-value = 0 (-log10 = Inf)")
p_volcano_sc
ggsave(paste0(folder_plot, "07_volcano_GOI_sc_MG.pdf"), plot = p_volcano_sc, width = 12, height = 8)

p_volcano_pbulk <- DGE_pbulk %>%
  filter(symbol %in% GOI) %>%
  mutate(test = case_when(abs(log2FoldChange)>1 & padj < 0.05 ~ 1,
                          T ~ 0)) %>%
  mutate(test = factor(test, levels = c(0,1)),
         neglog10_padj = -log10(padj)) %>%
  ggplot(aes(x=log2FoldChange,y=neglog10_padj,col = test)) +
  geom_point() +
  ggrepel::geom_text_repel(aes(label = symbol), max.overlaps = Inf, show.legend = FALSE) +
  facet_wrap(~conditionVsBASELINE) +
  geom_vline(xintercept = 0, linetype = "dashed",col="gray") +
  theme_bw() +
  scale_color_manual(values = c("0" = "gray25","1" = "red")) +
  theme(strip.background = element_blank()) +
  labs(y = "-log10(adjusted p-value)")
p_volcano_pbulk
ggsave(paste0(folder_plot, "07_volcano_GOI_pbulk_MG.pdf"), plot = p_volcano_pbulk, width = 12, height = 6)

# MA plot of the pseudobulk, all the tested genes in the background and the GOI highlighted
# NOTICE: baseMean is computed on all the samples of the model, so for each gene it is the same in all the facets
df_MA_GOI <- DGE_pbulk %>%
  filter(symbol %in% GOI) %>%
  mutate(test = case_when(abs(log2FoldChange)>1 & padj < 0.05 ~ 1,
                          T ~ 0)) %>%
  mutate(test = factor(test, levels = c(0,1)))

p_MA_pbulk <- DGE_pbulk %>%
  ggplot(aes(x=baseMean,y=log2FoldChange)) +
  geom_point(col = "gray80", alpha = 0.2, size = 0.7) +
  geom_hline(yintercept = 0, col="gray40") +
  geom_hline(yintercept = c(-1,1), linetype = "dashed",col="gray40") +
  geom_point(data = df_MA_GOI, aes(col = test)) +
  ggrepel::geom_text_repel(data = df_MA_GOI, aes(label = symbol, col = test), max.overlaps = Inf, show.legend = FALSE) +
  scale_x_log10() +
  facet_wrap(~conditionVsBASELINE) +
  theme_bw() +
  scale_color_manual(values = c("0" = "gray25","1" = "red"), drop = FALSE) +
  theme(strip.background = element_blank()) +
  labs(x = "baseMean (log10 scale)", y = "log2FoldChange (shrunk)", caption = "red: padj < 0.05 and |log2FC| > 1")
p_MA_pbulk
ggsave(paste0(folder_plot, "07_MA_GOI_pbulk_MG.pdf"), plot = p_MA_pbulk, width = 12, height = 6)
