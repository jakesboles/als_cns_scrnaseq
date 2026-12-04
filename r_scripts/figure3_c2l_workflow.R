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

cell_type4 <- readRDS("data/20_subcluster_phenotyping/microglia/full_metadata.rds") %>%
  select(cell_type4)

obj <- AddMetaData(obj, cell_type4)

# UMAP split by tissue, one shared color palette ----------------------------

umap_split <- DimPlot_scCustom(obj,
                 group.by = "cell_type4",
                 split.by = "tissue",
                 num_columns = 2,
                 reduction = "umap",
                 pt.size = 4,
                 raster.dpi = c(1200, 1200),
                 colors_use = "polychrome") +
  guides(color = guide_legend(ncol = 2,
                              override.aes = list(size = 2))) +
  umap_labs +
  theme_als_project() +
  umap_theme +
  theme(legend.text = element_text(margin = margin(r = 0.01, unit = "cm")),
        legend.box.spacing = unit(0.1, "cm"))
save_figure(umap_split,
            filename = paste0(plots_dir, "c2l_reference_umap_split.pdf"),
            height = 5, width = 12)
