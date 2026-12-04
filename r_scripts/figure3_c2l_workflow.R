# One brain+spinal cord UMAP (18_full_integration.R's combined Harmony
# embedding) colored by cell_type4 (cell_type3, refined for microglia by
# 20_subcluster_phenotyping.R's subcluster labels) and split by tissue
# via split.by, so motor cortex and spinal cord render as separate
# panels that share one color scale -- each panel maps to that tissue's
# own Visium data, but a single combined embedding/color palette keeps
# cell-type colors consistent across both. Neurons are already subtyped
# at the cell_type3 level, so cell_type4 carries that through unchanged.
# Interactive, not a SLURM job -- meant to be run and tweaked by hand.

library(ggplot2)
library(tidyverse)
library(patchwork)
library(Seurat)
library(scCustomize)
library(BPCells)

setwd("/projects/b1169/boles/als_cns_scrnaseq")

plots_dir0 <- "figures/"

source("r_scripts/plot_theme.R")

plots_dir <- paste0(plots_dir0, "figure3/")
dir.create(plots_dir,
           recursive = T,
           showWarnings = F)

# Assemble brain + spinal cord object --------------------------------------

in_dir <- "data/18_full_integration/brain_sc/"

mat <- open_matrix_dir(paste0(in_dir, "bpcells_data"))
meta <- readRDS(paste0(in_dir, "metadata.rds"))
harmony <- readRDS(paste0(in_dir, "harmony.rds"))
umap <- readRDS(paste0(in_dir, "harmony_umap.rds"))

obj <- CreateSeuratObject(counts = mat, meta.data = meta, assay = "RNA")
obj[["harmony"]] <- harmony
obj[["umap"]] <- umap

obj$tissue <- factor(obj$tissue,
                     levels = c("Motor cortex", "Cervical spinal cord"))

# Bring in cell_type4 -- cell_type3 for every cell except microglia, whose
# subcluster labels from 20_subcluster_phenotyping.R are the intended
# Cell2Location reference resolution for that cell type.

# cell_type4 <- readRDS("data/19_subclustering3/microglia/full_metadata.rds") %>%
#   select(cell_type4)
# 
# obj <- AddMetaData(obj, cell_type4)

# UMAP split by tissue, one shared color palette ----------------------------

# Unified cell-type palette for MCX + SC (spatial C2L + snRNA UMAP)
celltype_cols <- c(
  # Excitatory neurons
  `Cortical L2-3 EN` = "#BDD9EF",
  `Cortical L4 EN` = "#7DAFDB",
  `Cortical L5 IT EN` = "#3D80C2",
  `Cortical L5 ET EN` = "#2A5A9C",
  `Cortical L5-6 NP EN` = "#6A63AE",
  `Cortical L6 IT EN` = "#2E8AA6",
  `Cortical L6 CT EN` = "#6BB8C8",
  `Cortical L6b EN` = "#1F4D5E",
  `Spinal EN` = "#4C8FCB",
  `Spinal MN` = "#2B337A",
  `Spinal SN` = "#5FA3A8",
  # Inhibitory neurons
  `Cortical PVALB IN` = "#1F6B5C",
  `Cortical SST IN` = "#4F9A5E",
  `Cortical VIP IN` = "#9BBF4C",
  `Cortical LAMP5 IN` = "#CFE3A8",
  `Cortical CXCL14 IN` = "#A69B2E",
  `Cortical NPY IN` = "#4E6B2A",
  `Cortical RELN IN` = "#9FD0BE",
  `Cortical COL15A1 IN` = "#5FA79A",
  `Spinal IN` = "#5E9E6C",
  # Glia
  `Astrocyte` = "#E8D27A",
  `Ependymal` = "#9C7A1E",
  `Oligodendrocyte` = "#C8C8C8",
  `OPC` = "#8F8A84",
  `Schwann cell` = "#5E5A57",
  # Vascular / stromal
  `Endothelial cell` = "#8A6688",
  `Pericyte` = "#A98CB4",
  `Smooth muscle cell` = "#5C3F5E",
  `Meninges` = "#B48A5E",
  # Myeloid
  `Microglia` = "#E07A2E",
  `Macrophage` = "#8E3B2E",
  `Monocyte` = "#F6B88A",
  `Proliferating myeloid cell` = "#C8503A",
  # Lymphoid
  `T-cell` = "#D95F99",
  `B-cell` = "#9E3D6E",
  `NK cell` = "#F08DBA"
)

obj@meta.data <- obj@meta.data %>% 
  mutate(label = case_when(cell_type3 %in% c("EN", "MN", "IN", "SN") ~ paste0("Spinal ", cell_type3),
                           str_detect(cell_type3, "IN|EN") & tissue == "Motor cortex" ~ paste0("Cortical ", cell_type3),
                           TRUE ~ cell_type3) %>% 
           factor(levels = names(celltype_cols)))

# scale_color_manual(values = celltype_cols)  # or scale_fill_manual

umap_split <- DimPlot_scCustom(obj,
                 group.by = "label",
                 split.by = "tissue",
                 num_columns = 1,
                 reduction = "umap",
                 pt.size = 4,
                 raster.dpi = c(1200, 1200),
                 colors_use = celltype_cols) +
  # scale_color_manual(values = celltype_cols) +
  guides(color = guide_legend(ncol = 2,
                              override.aes = list(size = 2))) &
  umap_labs &
  theme_als_project() &
  umap_theme &
  theme(legend.text = element_text(margin = margin(r = 0.01, unit = "cm")),
        legend.box.spacing = unit(0.1, "cm"),
        legend.title = element_blank())
save_figure(umap_split,
            filename = paste0(plots_dir, "c2l_reference_umap_split.pdf"),
            height = 8, width = 6)
