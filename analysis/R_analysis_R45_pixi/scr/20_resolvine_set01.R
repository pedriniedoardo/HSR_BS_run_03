# AIM ---------------------------------------------------------------------
# expression of the resolvin receptor set 01 (GOI) on sobj_processed_donor.rds
# adapted from analysis/R_analysis/scr/20_resolvine_set01.R for the R45 pixi project
# 1. module score, UMAP (ggplot, Seurat, Nebulosa) of the GOI
# 2. average expression per treatment x cell type x donor (AverageExpression) and boxplots
# 3. GOI in the single cell DE (treatment vs BASELINE) of 05_DE_fullObject.R, run it first

# libraries ---------------------------------------------------------------
library(Seurat)
library(tidyverse)
library(scales)
library(cowplot)
library(patchwork)
library(Nebulosa)
library(scCustomize)

# output folders ----------------------------------------------------------
folder_table <- "../../out/table/20_resolvine_set01/"
folder_plot <- "../../out/image/20_resolvine_set01/"

# read in the dataset -----------------------------------------------------
data.combined <- readRDS("../../out/object/sobj_processed_donor.rds")
DimPlot(data.combined,label = T,raster = T,group.by = "seurat_clusters")
DimPlot(data.combined,label = T,raster = T,group.by = "expertAnno.l1")
DimPlot(data.combined,label = F,raster = T,split.by = "treat_full",group.by = "expertAnno.l1")
DimPlot(data.combined,label = T,raster = T,group.by = "harmonized_donor2")

# str_subset(rownames(data.combined),pattern = "HIF")
# define the gene of interest GOI
# GOI <- c("Irf7","Ddx58")
GOI <- c("FPR2", "CMKLR1","GPR32","GPR18","GPR37","LGR6","LTB4R","RORA","GPR101","PTGER4")
# set_02 <- c("ABCC1", "AKR1C3", "ALOX12", "ALOX15", "ALOX5", "CBR1", "CYP1A2", "CYP2C8", "CYP2C9", "CYP2D6", "CYP2E1", "CYP3A4", "CYP4F2", "CYP4F3", "DPEP1", "DPEP2", "DPEP3", "EPHX1", "EPHX2", "EPHX3", "GGT1", "GGT2", "GGT5", "GPX2", "GPX4", "GSTM4", "HPGDS", "LTA4H", "LTC4S", "PTGDS", "PTGES", "PTGES2", "PTGIS", "PTGS1", "PTGS2", "TBXAS1", "TXN")

table(data.combined@meta.data$expertAnno.l1)

# generate the table for the plots ----------------------------------------
# treat the set as a module and score it
data.combined <- AddModuleScore(data.combined,
                                features = list(GOI),
                                name="signature_score")

# get the metadata from the other object
meta <- data.combined@meta.data %>%
  rownames_to_column(var = "barcodes")

# extrac the expression value
df_exp <- FetchData(data.combined, vars = GOI,layer = "data") |> 
  rownames_to_column("barcodes") |> 
  pivot_longer(names_to = "gene",values_to = "exp",-barcodes) |> 
  # try to min/max normalize the count varaible per gene in order to rescale the difference in terms of expression
  group_by(gene) %>%
  # threshold of positiveness is based on the distriubtion of the expression of the signal in tihs case
  mutate(exp_min_max = ((exp - min(exp))/(max(exp)-min(exp))),
         exp_cat = case_when(exp > 0~"pos",
                             T~"neg")) %>%
  ungroup() %>%
  mutate(exp_fix = exp + rnorm(nrow(.))/100000)

# get the coordinates
UMAP1_df <- data.combined@reductions$umap@cell.embeddings %>%
  data.frame() %>%
  rownames_to_column(var = "barcodes")

# generate the dataset for mapping the data in the umamp
dim(UMAP1_df)
dim(df_exp)
dim(meta)

# generate a full table with the gene expression values
df_tot <- purrr::reduce(list(meta,UMAP1_df,df_exp),left_join, by="barcodes")
df_tot_avg <- df_tot %>% group_by(expertAnno.l1) %>% dplyr::select(UMAP_1, UMAP_2) %>% summarize_all(mean)

# generate a smaller table for the plotting of the signature score
df_tot2 <- left_join(UMAP1_df,meta,by = "barcodes")
df_tot2_avg <- df_tot2 %>% group_by(expertAnno.l1) %>% dplyr::select(UMAP_1, UMAP_2) %>% summarize_all(mean)

dim(df_tot)
dim(df_tot2)

head(data.combined@meta.data)
table(data.combined$ID)

# plot the average expression per sample. Use the variable cell type per donor as grouping
# data.combined$group <- paste0(data.combined$orig.ident,".",data.combined$cell_type2)
data.combined$group <- paste0(data.combined$treat_full,"-",data.combined$expertAnno.l1,"-",data.combined$harmonized_donor2)
# data.combined$group2 <- paste0(data.combined$orig.ident,".",data.combined$treat,".",data.combined$cell_type2)
Idents(data.combined) <- "group"
DefaultAssay(data.combined) <- "RNA"

average_GOI <- AverageExpression(data.combined,features = GOI,group.by = c("group"))

# expression distribution -------------------------------------------------
# crop the 0 expressing cells
df_exp %>%
  ggplot(aes(x=exp))+geom_histogram()+facet_grid(~gene)+theme_bw()+scale_x_log10()+geom_vline(xintercept = 1,col="red",linetype="dotted")

# keep the 0 expressing cells
df_exp %>%
  ggplot(aes(x=exp))+geom_histogram()+facet_wrap(~gene)+theme_bw()+
  # scale_x_log10()+
  geom_vline(xintercept = 2.5,col="red",linetype="dotted")

# library(scales)
# show_col(c("#4662D7FF","#FABA39FF","#7A0403FF"))

# plotting expression -----------------------------------------------------
# plot the signature score on the UMAP
df_tot2 %>%
  arrange(signature_score1) %>%
  # mutate(gene = "Ptx3") %>%
  ggplot() + geom_point(aes(x = UMAP_1, y = UMAP_2,col = signature_score1),alpha = 0.5,size = 0.2) +
  ggrepel::geom_text_repel(data = df_tot2_avg,aes(x = UMAP_1, y = UMAP_2,label = expertAnno.l1)) +
  # facet_grid(~treat) + 
  theme_cowplot() + 
  theme(strip.background = element_blank()) +
  # scale_color_gradientn(colours = c("blue","gray","red"))
  scale_color_gradientn(colours = viridis::turbo(10))

# plot the density using Nebulosa
plot_density(data.combined,reduction = "umap",features = "signature_score1")+ggplot2::scale_color_viridis_c(option = "turbo")

# by counts
df_tot %>%
  # filter(NMDA_time%in%c("NMDA_00","NMDA_03","NMDA_06","NMDA_12","NMDA_24")) %>%
  mutate(exp_cat = factor(exp_cat,levels = c("neg","pos"))) %>%
  arrange(exp_cat) %>%
  ggplot(aes(x = UMAP_1, y = UMAP_2,col = exp)) + geom_point(alpha = 0.5,size = 0.2) +
  facet_wrap(gene~treat_full) +
  theme_cowplot() +
  scale_color_gradient(low = "gray",high = "blue") +
  # theme(strip.background = element_blank(),
  #       panel.border = element_rect(colour = "black", fill = NA))
  theme(strip.background = element_blank())
# ggsave(paste0(folder_plot, "06_UMAPggplot_annotationConfident_GLP1R_count.pdf"),width = 13,height = 12)

# by counts category
df_tot %>%
  # filter(NMDA_time%in%c("NMDA_00","NMDA_03","NMDA_06","NMDA_12","NMDA_24")) %>%
  mutate(exp_cat = factor(exp_cat,levels = c("neg","pos"))) %>%
  arrange(exp_cat) %>%
  ggplot(aes(x = UMAP_1, y = UMAP_2,col = exp_cat)) + geom_point(alpha = 0.5,size = 0.2) +
  facet_wrap(~gene) +
  theme_cowplot() +
  scale_color_manual(values = c("gray","blue")) +
  # theme(strip.background = element_blank(),
  #       panel.border = element_rect(colour = "black", fill = NA))
  theme(strip.background = element_blank())

# do the same using Seurat
FeaturePlot(data.combined,features = GOI,split.by = "treat_full",raster = T,order = T)
# ggsave(paste0(folder_plot, "06_UMAPSeurat_annotationConfident_GLP1R_count.pdf"),width = 25,height = 3)

# do the same using Seurat
FeaturePlot(data.combined,features = GOI,raster = T,order = T)
ggsave(paste0(folder_plot, "20_UMAPSeurat_annotationConfident_set01_count.pdf"),width = 12,height = 10)

# try plotting gene expression with Nebulosa
GOI_subset <- str_subset(string = GOI,pattern = "GPR32",negate = T)
p01 <- plot_density(data.combined,features = GOI_subset,reduction = "umap")
ggsave(plot = p01,filename = paste0(folder_plot, "20_UMAPSeuratNebulosa_annotationConfident_set01_count.pdf"),width = 17,height = 15)

# same density plot with the scCustomize wrapper of Nebulosa (custom palette, same layout as the other scCustomize plots)
p01_sc <- Plot_Density_Custom(seurat_object = data.combined,features = GOI_subset) &
  # turbo is not accepted by viridis_palette (only viridis, magma, cividis, inferno, plasma), add it as a layer on all the panels
  ggplot2::scale_color_viridis_c(option = "turbo")
ggsave(plot = p01_sc,filename = paste0(folder_plot, "20_UMAPSeuratNebulosaScCustomize_annotationConfident_set01_count.pdf"),width = 17,height = 15)

p02_sc <- Plot_Density_Custom(seurat_object = data.combined,features = GOI_subset) &
  # turbo is not accepted by viridis_palette (only viridis, magma, cividis, inferno, plasma), add it as a layer on all the panels
  ggplot2::scale_color_viridis_c(option = "magma",direction = -1)
ggsave(plot = p02_sc,filename = paste0(folder_plot, "20_UMAPSeuratNebulosaScCustomize_annotationConfident_set01_count2.pdf"),width = 17,height = 15)

# Valerio asked to add ALOX12 to the plot
# the issue is that the gene is not expressed at all from the dataset, thereofore we need to produce an ad-hoc dataset
# 1. Copy the first plot to use as a template
fake_panel <- p01[[1]]

# 2. Force the data being mapped to color to be 0
# In ggplot objects generated by Nebulosa, the density value is in the 'feature' column
fake_panel$data[[names(fake_panel$data)[grep("^feature", names(fake_panel$data))]]] <- 0

# 3. Update the title and the color scale to look "empty"
fake_panel <- fake_panel + 
  ggtitle("ALOX12") + 
  scale_color_viridis_c(limits = c(0, 0.2),) # Match your other plots' scale

p012 <- p01 + fake_panel + plot_layout(ncol = 3)
ggsave(plot = p012,filename = paste0(folder_plot, "20_UMAPSeuratNebulosa_annotationConfident_set01_count_custom.pdf"),width = 17,height = 20)

# try to depict the average expression
df_avg <- average_GOI$RNA %>%
  data.frame() %>%
  rownames_to_column("gene") %>%
  # mutate(gene = GOI) |> 
  pivot_longer(names_to = "group",values_to = "avg_exp",-gene) %>%
  filter(!str_detect(group,pattern="doublet|unassigned")) |> 
  mutate(treat_full = str_extract(group,pattern = c("BASELINE|CSF.ctrl.24h|CSF.MS.24h|CSF.MS.48h|cytokine|Fe|myelin|TBHP"))) |> 
  mutate(donor = str_extract(group,pattern = c("don\\w+"))) |> 
  mutate(expertAnno.l1 = str_remove_all(group,pattern = c("BASELINE.|CSF.ctrl.24h.|CSF.MS.24h.|CSF.MS.48h.|cytokine.|Fe.|myelin.|TBHP.|.don\\w+"))) |> 
  # add a more general treat annotation
  mutate(treat = case_when(treat_full%in%c("CSF.MS.24h","CSF.MS.48h")~"CSF.MS",
                           treat_full%in%c("CSF.ctrl.24h")~"CSF.ctrl",
                           T~treat_full))

# save the table
df_avg %>%
  write_tsv(paste0(folder_table, "20_df_avg_cellTypeTreat_resolvineSet01_BS03.tsv"))

# plot the average expresison by cell annotation
df_avg |>
  # ggplot(aes(x=NMDA_time,y=count)) + 
  ggplot(aes(x=expertAnno.l1,y=avg_exp))+
  geom_boxplot(outlier.shape = NA)+
  geom_point(position = position_jitter(width = 0.1),alpha = 0.6)+
  # geom_col()+
  # facet_wrap(~cell_type2,scales = "free")+
  theme_bw()+
  theme(axis.text.x = element_text(hjust = 1,angle = 90))+
  theme(strip.background = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA))+
  facet_wrap(~gene,scales = "free")
ggsave(paste0(folder_plot, "20_avgExp_annotationConfident_set01.pdf"),width = 12,height = 10)

# Valerio asked to use the color of the cell id in the UMAP
# show_col(hue_pal()(7))

df_avg |>
  # ggplot(aes(x=NMDA_time,y=count)) + 
  ggplot(aes(x=expertAnno.l1,y=avg_exp))+
  geom_boxplot(outlier.shape = NA)+
  geom_point(aes(fill = expertAnno.l1),position = position_jitter(width = 0.1),alpha = 0.6,shape = 21)+
  # geom_col()+
  # facet_wrap(~cell_type2,scales = "free")+
  theme_bw()+
  theme(axis.text.x = element_text(hjust = 1,angle = 90))+
  theme(strip.background = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA))+
  facet_wrap(~gene,scales = "free")
ggsave(paste0(folder_plot, "20_avgExp_annotationConfident_set01_custom.pdf"),width = 12,height = 10)

# plot splitting by treat full
df_avg |>
  # ggplot(aes(x=NMDA_time,y=count)) + 
  ggplot(aes(x=treat_full,y=avg_exp))+
  geom_boxplot(outlier.shape = NA)+
  geom_point(position = position_jitter(width = 0.1),alpha = 0.6)+
  # geom_col()+
  # facet_wrap(~cell_type2,scales = "free")+
  theme_bw()+theme(axis.text.x = element_text(hjust = 1,angle = 90))+
  theme(strip.background = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA))+
  facet_grid(gene~expertAnno.l1,scales = "free")
# scale_fill_viridis_c(option = "plasma",name="log10 number \nof cells")
# ggsave(paste0(folder_plot, "06_dotplot_annotationConfident_GLP1R_expressionAvg_treatFull.pdf"),width = 9,height = 9)
ggsave(paste0(folder_plot, "20_avgExpSplit_annotationConfident_set01.pdf"),width = 12,height = 10)

# Valerio asked to show onlyt he BASELINE and CSF groups
df_avg |>
  filter(treat %in% c("BASELINE","CSF.ctrl","CSF.MS")) %>%
  # ggplot(aes(x=NMDA_time,y=count)) + 
  ggplot(aes(x=treat_full,y=avg_exp))+
  geom_boxplot(outlier.shape = NA)+
  geom_point(position = position_jitter(width = 0.1),alpha = 0.6)+
  # geom_col()+
  # facet_wrap(~cell_type2,scales = "free")+
  theme_bw()+theme(axis.text.x = element_text(hjust = 1,angle = 90))+
  theme(strip.background = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA))+
  facet_grid(gene~expertAnno.l1,scales = "free")
# scale_fill_viridis_c(option = "plasma",name="log10 number \nof cells")
# ggsave(paste0(folder_plot, "06_dotplot_annotationConfident_GLP1R_expressionAvg_treatFull.pdf"),width = 9,height = 9)
ggsave(paste0(folder_plot, "20_avgExpSplit_annotationConfident_set01_02.pdf"),width = 12,height = 10)

# Valerio asked to add the colors
df_avg |>
  filter(treat %in% c("BASELINE","CSF.ctrl","CSF.MS")) %>%
  # ggplot(aes(x=NMDA_time,y=count)) + 
  ggplot(aes(x=treat_full,y=avg_exp))+
  geom_boxplot(outlier.shape = NA)+
  geom_point(aes(fill = treat_full),position = position_jitter(width = 0.1,height = 0),alpha = 0.6,shape = 21)+
  # geom_col()+
  # facet_wrap(~cell_type2,scales = "free")+
  theme_bw()+theme(axis.text.x = element_text(hjust = 1,angle = 90))+
  theme(strip.background = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA))+
  facet_grid(gene~expertAnno.l1,scales = "free") +
  scale_fill_manual(values = c("white","blue","orange","red"))
# scale_fill_viridis_c(option = "plasma",name="log10 number \nof cells")
# ggsave(paste0(folder_plot, "06_dotplot_annotationConfident_GLP1R_expressionAvg_treatFull.pdf"),width = 9,height = 9)
ggsave(paste0(folder_plot, "20_avgExpSplit_annotationConfident_set01_02_custom.pdf"),width = 12,height = 10)

# try to keep the same scale
# calculate the median per annotation
df_avg_summary <- df_avg %>%
  group_by(expertAnno.l1) %>%
  summarise(med = median(avg_exp)) %>%
  ungroup() %>%
  mutate(expertAnno.l1 = fct_reorder(expertAnno.l1,dplyr::desc(med)))

# df_avg %>%
#   mutate(expertAnno.l1 = factor(expertAnno.l1,levels = levels(df_avg_summary$expertAnno.l1))) %>%
#   # ggplot(aes(x=NMDA_time,y=count)) + 
#   ggplot(aes(x=treat,y=avg_exp))+
#   geom_boxplot(outlier.shape = NA)+
#   geom_point(position = position_jitter(width = 0.1),alpha = 0.6)+
#   geom_hline(data = df_avg_summary,aes(yintercept = med),col="red",linetype="dashed") +
#   # geom_col()+
#   # facet_wrap(~cell_type2,scales = "free")+
#   theme_bw()+theme(axis.text.x = element_text(hjust = 1,angle = 90))+
#   theme(strip.background = element_blank(),
#         panel.border = element_rect(colour = "black", fill = NA))+
#   facet_wrap(~expertAnno.l1,nrow=1)
# scale_fill_viridis_c(option = "plasma",name="log10 number \nof cells")
# ggsave(paste0(folder_plot, "06_dotplot_annotationConfident_GLP1R_expressionAvg_treat_scale.pdf"),width = 14,height = 3)

# group the expression by donor id
df_avg %>%
  mutate(expertAnno.l1 = factor(expertAnno.l1,levels = levels(df_avg_summary$expertAnno.l1))) %>%
  # ggplot(aes(x=NMDA_time,y=count)) + 
  ggplot(aes(x=expertAnno.l1,y=avg_exp))+
  geom_boxplot(outlier.shape = NA)+
  geom_point(position = position_jitter(width = 0.1),alpha = 0.6)+
  # geom_hline(data = df_avg_summary,aes(yintercept = med),col="red",linetype="dashed") +
  # geom_col()+
  # facet_wrap(~cell_type2,scales = "free")+
  theme_bw()+theme(axis.text.x = element_text(hjust = 1,angle = 90))+
  theme(strip.background = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA))+
  facet_grid(gene~donor,scales = "free")
# scale_fill_viridis_c(option = "plasma",name="log10 number \nof cells")
# ggsave(paste0(folder_plot, "06_dotplot_annotationConfident_GLP1R_expressionAvg_donor_scale.pdf"),width = 9,height = 3)

# add also the doubtles as donor
# df_avg2 <- average_GOI$RNA %>%
#   data.frame() %>%
#   rownames_to_column("gene") %>%
#   # mutate(gene = GOI) |> 
#   pivot_longer(names_to = "group",values_to = "avg_exp",-gene) %>%
#   filter(!str_detect(group,pattern="unassigned")) |> 
#   mutate(treat_full = str_extract(group,pattern = c("BASELINE|CSF.ctrl.24h|CSF.MS.24h|CSF.MS.48h|cytokine|Fe|myelin|TBHP"))) |> 
#   mutate(donor = str_extract(group,pattern = c("don\\w+|doublet"))) |> 
#   mutate(expertAnno.l1 = str_remove_all(group,pattern = c("BASELINE.|CSF.ctrl.24h.|CSF.MS.24h.|CSF.MS.48h.|cytokine.|Fe.|myelin.|TBHP.|.don\\w+|.doublet"))) |> 
#   # add a more general treat annotation
#   mutate(treat = case_when(treat_full%in%c("CSF.MS.24h","CSF.MS.48h")~"CSF.MS",
#                            treat_full%in%c("CSF.ctrl.24h")~"CSF.ctrl",
#                            T~treat_full))
# 
# # save the table
# df_avg2 %>%
#   write_tsv("../../out/table/06_df_avg_cellTypeTreat_C1Q_C3_BS03.tsv")
#
# # plot splitting by treat full
# df_avg2 |>
#   mutate(donor_id = case_when(donor =="doublet"~"doublet",
#                               T~"donor")) |> 
#   # ggplot(aes(x=NMDA_time,y=count)) + 
#   ggplot(aes(x=treat_full,y=avg_exp))+
#   geom_boxplot(outlier.shape = NA)+
#   geom_point(aes(color=donor_id),position = position_jitter(width = 0.1),alpha = 0.6)+
#   # geom_col()+
#   # facet_wrap(~cell_type2,scales = "free")+
#   theme_bw()+theme(axis.text.x = element_text(hjust = 1,angle = 45))+
#   theme(strip.background = element_blank(),
#         panel.border = element_rect(colour = "black", fill = NA))+scale_color_manual(values = c("black","red"))+
#   # theme_bw()+theme(axis.text.x = element_text(hjust = 1,angle = 90))+
#   # theme(strip.background = element_blank(),
#   #       panel.border = element_rect(colour = "black", fill = NA))+
#   facet_grid(gene~expertAnno.l1,scales = "free")
# # scale_fill_viridis_c(option = "plasma",name="log10 number \nof cells")
# # ggsave(paste0(folder_plot, "06_dotplot_annotationConfident_GLP1R_expressionAvg_treatFull2.pdf"),width = 9,height = 9)

# -------------------------------------------------------------------------
# GOI in the single cell DE, each treatment vs BASELINE per cell type (05_DE_fullObject.R)
df_test02_subset <- read_tsv("../../out/table/05_DE_sc/05_DE_sc_treatvsBASELINE_expertAnno.l1.tsv") |>
  mutate(test = paste0(ident.1, "_vs_", ident.2))

# check the stats for the GOI
df_sig <- df_test02_subset %>%
  filter(gene %in% GOI) %>%
  mutate(col = case_when(p_val_adj < 0.05 & abs(avg_log2FC) > 0.5 ~ "sig", T ~ "non-sig"))

df_sig %>%
  ggplot(aes(x = avg_log2FC, y = -log(p_val_adj))) +
  geom_point(aes(col = col)) +
  ggrepel::geom_text_repel(aes(label = gene), col = "black") +
  facet_grid(cell_id ~ test) +
  theme_bw() +
  theme(strip.background = element_blank()) +
  geom_vline(xintercept = c(0), col = "gray", linetype = "dashed") +
  geom_hline(yintercept = -log(0.05), col = "gray", linetype = "dashed")
ggsave(paste0(folder_plot, "20_DE_sc_GOI_treat_vs_BASELINE.pdf"), width = 17, height = 15)

df_sig %>%
  write_tsv(paste0(folder_table, "20_DE_sc_GOI_resolvineSet01_treat_vs_BASELINE.tsv"))

# -------------------------------------------------------------------------
# are the GOI markers of an annotated cell type? (cell type vs rest, tables of 21_markers_expertAnno.R, run it first)
# single cell (FindAllMarkers, positive markers)
df_mk_sc <- read_tsv("../../out/table/21_markers/21_markers_sc_expertAnno.l1.tsv") |>
  filter(gene %in% GOI) |>
  transmute(gene, cell_id, method = "single_cell", log2FC = avg_log2FC, padj = p_val_adj, pct.1, pct.2)

# the thresholds used to call a marker
mk_padj <- 0.05
mk_lfc <- 0.5

df_mk <- df_mk_sc |>
  mutate(marker = !is.na(padj) & padj < mk_padj & log2FC > mk_lfc)

# GOI x cell type that are markers
df_mk |>
  filter(marker) |>
  arrange(gene, desc(log2FC)) |>
  print(n = Inf)

df_mk |>
  write_tsv(paste0(folder_table, "20_GOI_resolvineSet01_markers_cellType_sc.tsv"))

# the genes absent from the tables (not tested, e.g. not expressed) are not drawn
df_mk |>
  mutate(cell_id = factor(cell_id), 
         padj_plot = -log10(pmax(padj, 1e-300))) |>
  ggplot(aes(x = cell_id, y = gene, size = padj_plot, fill = log2FC, shape = marker)) +
  geom_point(color = "black") +
  scale_shape_manual(values = c("TRUE" = 21, "FALSE" = 1)) +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red") +
  theme_bw() +
  theme(axis.text.x = element_text(hjust = 1, angle = 90), strip.background = element_blank())
ggsave(paste0(folder_plot, "20_GOI_resolvineSet01_markers_cellType_sc.pdf"), width = 12, height = 5)
