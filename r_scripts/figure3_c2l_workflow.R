# Brain + spinal cord UMAP colored by cell_type4 (cell_type3, refined for
# microglia by 20_subcluster_phenotyping.R's subcluster labels) -- the
# intended cell-type resolution for the eventual Cell2Location reference
# against Visium data in the same tissues. Neurons are already subtyped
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

# Assemble brain + spinal cord object --------------------------------------
# Brain + spinal cord only, no muscle -- this is headed toward the
# Cell2Location reference against Visium data in those same tissues.

in_dir <- "data/18_full_integration/brain_sc/"

mat <- open_matrix_dir(paste0(in_dir, "bpcells_data"))

meta <- readRDS(paste0(in_dir, "metadata.rds"))
harmony <- readRDS(paste0(in_dir, "harmony.rds"))
umap <- readRDS(paste0(in_dir, "harmony_umap.rds"))

obj <- CreateSeuratObject(counts = mat, meta.data = meta, assay = "RNA")
obj[["harmony"]] <- harmony
obj[["umap"]] <- umap

# Bring in cell_type4 -- cell_type3 for every cell except microglia, whose
# subcluster labels from 20_subcluster_phenotyping.R are the intended
# Cell2Location reference resolution for that cell type. Neurons are
# already subtyped at the cell_type3 level (L2-3 EN, SST IN, MN, SN,
# etc.), so cell_type4 carries that through unchanged for everything but
# microglia.

cell_type4 <- readRDS("data/20_subcluster_phenotyping/microglia/full_metadata.rds") %>%
  select(cell_type4)

obj <- AddMetaData(obj, cell_type4)

# UMAP colored by cell_type4 ------------------------------------------------

plots_dir <- paste0(plots_dir0, "figure3/")
dir.create(plots_dir,
           recursive = T,
           showWarnings = F)

umap_celltype4 <- DimPlot_scCustom(obj,
                 group.by = "cell_type4",
                 reduction = "umap",
                 pt.size = 4,
                 raster.dpi = c(1200, 1200),
                 colors_use = "polychrome") +
  guides(color = guide_legend(ncol = 2,
                              override.aes = list(size = 2))) +
  umap_labs +
  theme_als_project() +
  umap_theme +
  theme(plot.title = element_blank(),
        legend.text = element_text(margin = margin(r = 0.01, unit = "cm")),
        legend.box.spacing = unit(0.1, "cm"))
save_figure(umap_celltype4,
            filename = paste0(plots_dir, "c2l_reference_umap.pdf"),
            height = 5, width = 8)
