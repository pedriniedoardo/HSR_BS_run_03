# AIM ---------------------------------------------------------------------
# marker genes of each annotated cell type (expertAnno.l1) of sobj_processed_donor.rds, one cell type vs all the others
# single cell: Seurat FindAllMarkers (wilcoxon, accelerated by presto), positive markers only, all the genes passing min.pct are kept (filter on the table later)
# the table is used by 20_resolvine_set01.R to check if the genes of interest are markers of a cell type.

# LIBRARIES ---------------------------------------------------------------
library(tidyverse)
library(Seurat)
library(presto)

# PARAMETERS ------------------------------------------------------------------
var_celltype <- "expertAnno.l1"

folder_table <- "../../out/table/21_markers/"

# read in the final object ------------------------------------------------
scobj <- readRDS("../../out/object/sobj_processed_donor.rds")
DefaultAssay(scobj) <- "RNA"
Idents(scobj) <- var_celltype

# SINGLE CELL MARKERS ---------------------------------------------------------
df_sc <- FindAllMarkers(scobj, assay = "RNA",
                        only.pos = T,
                        min.pct = 0,
                        logfc.threshold = 0,
                        return.thresh = 1) %>%
  dplyr::rename(cell_id = cluster)

df_sc %>%
  write_tsv(paste0(folder_table, "21_markers_sc_", var_celltype, ".tsv"))
