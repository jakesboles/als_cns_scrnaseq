# Two separate, tissue-specific UMAPs (motor cortex, cervical spinal
# cord) colored by cell_type4 (cell_type3, refined for microglia by
# 20_subcluster_phenotyping.R's subcluster labels) -- each tissue's
# Cell2Location reference maps to that tissue's own Visium data, so the
# two are kept as separate UMAPs (17_obj_reassembly.R's own per-tissue
# Harmony/UMAP) rather than one combined cross-tissue embedding. Neurons
# are already subtyped at the cell_type3 level, so cell_type4 carries
# that through unchanged. Interactive, not a SLURM job -- meant to be
# run and tweaked by hand.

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

# cell_type4 -- cell_type3 for every cell except microglia, whose
# subcluster labels from 20_subcluster_phenotyping.R are the intended
# Cell2Location reference resolution for that cell type. Covers both
# tissues (built from the combined brain_sc object), so it's read once
# and matched into each tissue's own object by barcode below.

cell_type4 <- readRDS("data/20_subcluster_phenotyping/microglia/full_metadata.rds") %>%
  select(cell_type4)

# Motor cortex --------------------------------------------------------------

in_dir <- "data/17_obj_reassembly/brain/"

mat <- open_matrix_dir(paste0(in_dir, "bpcells_data"))
meta <- readRDS(paste0(in_dir, "metadata.rds"))
harmony <- readRDS(paste0(in_dir, "harmony.rds"))
umap <- readRDS(paste0(in_dir, "harmony_umap.rds"))

obj_brain <- CreateSeuratObject(counts = mat, meta.data = meta, assay = "RNA")
obj_brain[["harmony"]] <- harmony
obj_brain[["umap"]] <- umap
obj_brain <- AddMetaData(obj_brain, cell_type4)

umap_brain <- DimPlot_scCustom(obj_brain,
                 group.by = "cell_type4",
                 reduction = "umap",
                 pt.size = 4,
                 raster.dpi = c(1200, 1200),
                 colors_use = "polychrome") +
  ggtitle("Motor cortex") +
  guides(color = guide_legend(ncol = 2,
                              override.aes = list(size = 2))) +
  umap_labs +
  theme_als_project() +
  umap_theme +
  theme(legend.text = element_text(margin = margin(r = 0.01, unit = "cm")),
        legend.box.spacing = unit(0.1, "cm"))
save_figure(umap_brain,
            filename = paste0(plots_dir, "c2l_reference_umap_brain.pdf"),
            height = 5, width = 8)

# Cervical spinal cord -------------------------------------------------------

in_dir <- "data/17_obj_reassembly/sc/"

mat <- open_matrix_dir(paste0(in_dir, "bpcells_data"))
meta <- readRDS(paste0(in_dir, "metadata.rds"))
harmony <- readRDS(paste0(in_dir, "harmony.rds"))
umap <- readRDS(paste0(in_dir, "harmony_umap.rds"))

obj_sc <- CreateSeuratObject(counts = mat, meta.data = meta, assay = "RNA")
obj_sc[["harmony"]] <- harmony
obj_sc[["umap"]] <- umap
obj_sc <- AddMetaData(obj_sc, cell_type4)

umap_sc <- DimPlot_scCustom(obj_sc,
                 group.by = "cell_type4",
                 reduction = "umap",
                 pt.size = 4,
                 raster.dpi = c(1200, 1200),
                 colors_use = "polychrome") +
  ggtitle("Cervical spinal cord") +
  guides(color = guide_legend(ncol = 2,
                              override.aes = list(size = 2))) +
  umap_labs +
  theme_als_project() +
  umap_theme +
  theme(legend.text = element_text(margin = margin(r = 0.01, unit = "cm")),
        legend.box.spacing = unit(0.1, "cm"))
save_figure(umap_sc,
            filename = paste0(plots_dir, "c2l_reference_umap_sc.pdf"),
            height = 5, width = 8)
