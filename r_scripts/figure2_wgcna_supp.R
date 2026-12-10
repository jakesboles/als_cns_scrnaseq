# Supplementary WGCNA figure for the microglial consensus module
# analysis (wgcna_consensus_cns.R/wgcna_consensus_analysis.R output):
# the dendrogram, soft-power, and eigengene-correlogram diagnostics are
# redrawn directly from the saved hdWGCNA experiment object (reattached
# to a dummy Seurat object -- no raw counts or real cells needed, so no
# recomputation of TOM/power testing/eigengenes), avoiding
# cowplot::draw_image()/magick entirely. The LMM significance heatmap
# reads wgcna_consensus_analysis.R's saved lmer_joint_tests.csv directly
# (that script now saves the tidy joint_tests() table itself, Satterthwaite
# df via lmerTest, module name already attached) to justify the focus on
# the turquoise and blue modules used elsewhere in figure2. Interactive,
# not a SLURM job.

library(ggplot2)
library(tidyverse)
library(patchwork)
library(hdWGCNA)
library(Seurat)

setwd("/projects/b1169/boles/als_cns_scrnaseq")

source("r_scripts/plot_theme.R")

in_dir <- "results/wgcna_consensus/Microglia/"
data_dir <- "data/wgcna_consensus/Microglia/"
plots_dir <- "figures/supp3/"
dir.create(plots_dir, recursive = T, showWarnings = F)

wgcna_name <- "Microglia"

# Matches figure2_wgcna_viz.R's modules of interest/colors -------------

mois <- c("blue", "turquoise")
moi_colors <- c("#B5175E", "#007A87")

# Dendrogram + soft power -- redrawn from the saved hdWGCNA experiment ------
# wgcna_consensus_cns.R only ever saved @misc[[wgcna_name]] (see that
# script's header), not a full Seurat object, so it's reattached here
# to a dummy object just large enough to hold it (real cells/counts
# aren't needed -- PlotDendrogram()/PlotSoftPowers() only read from the
# experiment list itself). No TOM/soft-power recomputation either way.

wgcna_experiment <- readRDS(paste0(data_dir, "wgcna_experiment.rds"))

dummy_mat <- matrix(0,
                    nrow = length(wgcna_experiment$wgcna_genes),
                    ncol = 3,
                    dimnames = list(wgcna_experiment$wgcna_genes,
                                    paste0("cell", 1:3)))

obj <- CreateSeuratObject(counts = dummy_mat)
obj@misc[[wgcna_name]] <- wgcna_experiment
obj <- SetActiveWGCNA(obj, wgcna_name)

pdf(file = paste0(plots_dir, "wgcna_denodrogram.pdf"),
    height = 4, width = 4, bg = "white")
PlotDendrogram(obj, main = "Microglia dendrogram")
dev.off()

plot_list <- PlotSoftPowers(obj)
tissue_groups <- c("Motor cortex", "Cervical spinal cord")

p_list <- lapply(seq_along(tissue_groups), function(i){
  plot_list[[i]][[1]] +
    ggtitle(paste0("Tissue: ", tissue_groups[i])) +
    theme(plot.title = element_text(hjust = 0.5))
})

pdf(file = paste0(plots_dir, "wgcna_soft_powers.pdf"),
    height = 4, width = 8, bg = "white")
wrap_plots(p_list, ncol = 2)
dev.off()

pdf(file = paste0(plots_dir, "wgcna_eigengene_correlations.pdf"),
    height = 4, width = 4, bg = "white")
ModuleCorrelogram(obj)
dev.off()

# LMM significance heatmap ---------------------------------------------
# wgcna_consensus_analysis.R now saves this as a tidy table directly
# (lmer_joint_tests.csv, module name already attached, Satterthwaite df
# via lmerTest) -- no need to reconstruct module order or re-run
# joint_tests() on saved fits here anymore.

plot_df <- read.csv(paste0(in_dir, "lmer_joint_tests.csv")) %>%
  mutate(p.value = p.adjust(p.value)) %>%
  mutate(sig = case_when(p.value < 0.001 ~ "***",
                         p.value < 0.01 ~ "**",
                         p.value < 0.05 ~ "*",
                         .default = "ns"),
         term = factor(term,
                       levels = c("group", "tissue", "group:tissue"),
                       labels = c("Group", "Tissue", "Group x Tissue")))

# Order modules by strongest signal, most significant at top -- this is
# the part meant to visually justify focusing on blue/turquoise.
module_order <- plot_df %>%
  group_by(module) %>%
  summarise(min_p = min(p.value)) %>%
  arrange(min_p) %>%
  pull(module)

label_colors <- setNames(rep("black", length(module_order)), module_order)
label_colors[mois] <- moi_colors

plot_df %>%
  mutate(module = factor(module, levels = module_order)) %>%
  ggplot(aes(y = term, x = module)) +
  geom_tile(aes(fill = -log10(p.value)), color = "black") +
  geom_text(aes(label = sig)) +
  scale_fill_gradient(low = "white", high = "firebrick") +
  scale_y_discrete(limits = rev) +
  labs(x = NULL, y = NULL, fill = "-log10(padj)") +
  theme_minimal() +
  theme_als_project() +
  rotate_x_text(90) +
  theme(axis.ticks = element_blank(),
        axis.text.x = element_text(color = label_colors[module_order]))
