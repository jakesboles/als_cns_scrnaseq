# Supplementary WGCNA figure for the microglial consensus module
# analysis (wgcna_consensus_cns.R/wgcna_consensus_analysis.R output):
# the dendrogram and soft-power diagnostics are redrawn directly from
# the saved hdWGCNA experiment object via PlotDendrogram()/
# PlotSoftPowers() (reattached to a dummy Seurat object -- no raw
# counts or real cells needed, so still no recomputation of TOM/power
# testing), avoiding cowplot::draw_image()/magick entirely. A heatmap
# of each module's omnibus LMM significance for group/tissue/
# group:tissue is rebuilt by re-running joint_tests() on the
# already-fitted lmer() models saved in lmer_stats.rds -- a cheap
# post-hoc summary, not a model refit -- to justify the focus on the
# turquoise and blue modules used elsewhere in figure2. Interactive,
# not a SLURM job.

library(ggplot2)
library(tidyverse)
library(patchwork)
library(hdWGCNA)
library(Seurat)
library(lme4)
library(emmeans)

setwd("/projects/b1169/boles/als_cns_scrnaseq")

source("r_scripts/plot_theme.R")

in_dir <- "results/wgcna_consensus/Microglia/"
data_dir <- "data/wgcna_consensus/Microglia/"
plots_dir <- "figures/figure2/"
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

dendro_panel <- wrap_elements(
  grid::grid.grabExpr(PlotDendrogram(obj, main = "Microglia dendrogram"))
)

softpower_panel <- wrap_plots(PlotSoftPowers(obj), ncol = 2)

# LMM significance heatmap ---------------------------------------------
# wgcna_consensus_analysis.R saved the fitted lmer() models
# (lmer_stats.rds) but never saved module identity alongside them --
# cols[i]/color[i] there were derived from module_scores_ucell.csv's
# own column order and never persisted. Re-deriving that same order
# here from the same CSV (identical logic, same source file) recovers
# which list element is which module without refitting anything.

scores <- read.csv(paste0(in_dir, "module_scores_ucell.csv"))
cols <- colnames(scores)[str_detect(colnames(scores), "UCell_kNN")]
modules_ordered <- str_remove_all(cols, "_UCell_kNN")

fit <- readRDS(paste0(in_dir, "lmer_stats.rds"))

if (length(fit) != length(modules_ordered)){
  stop("length(fit) (", length(fit), ") from lmer_stats.rds does not match ",
       "the number of UCell module score columns in module_scores_ucell.csv ",
       "(", length(modules_ordered), ") -- this script assumes the two line ",
       "up positionally (the order wgcna_consensus_analysis.R built them in ",
       "originally). Check whether module_scores_ucell.csv has changed since ",
       "lmer_stats.rds was last saved.")
}

sig_list <- map2(fit, modules_ordered, function(f, m){
  joint_tests(f) %>%
    as.data.frame() %>%
    rename(model.term = `model term`) %>%
    mutate(module = m)
})
sig_df <- list_rbind(sig_list)

sig_df <- sig_df %>%
  mutate(sig = case_when(p.value < 0.001 ~ "***",
                         p.value < 0.01 ~ "**",
                         p.value < 0.05 ~ "*",
                         .default = "ns"),
         model.term = factor(model.term,
                             levels = c("group", "tissue", "group:tissue"),
                             labels = c("Group", "Tissue", "Group x Tissue")))

# Order modules by strongest signal, most significant at top -- this is
# the part meant to visually justify focusing on blue/turquoise.
module_order <- sig_df %>%
  group_by(module) %>%
  summarise(min_p = min(p.value)) %>%
  arrange(min_p) %>%
  pull(module)

label_colors <- setNames(rep("black", length(module_order)), module_order)
label_colors[mois] <- moi_colors

sig_heatmap <- sig_df %>%
  mutate(module = factor(module, levels = module_order)) %>%
  ggplot(aes(x = model.term, y = module)) +
  geom_tile(aes(fill = -log10(p.value)), color = "black") +
  geom_text(aes(label = sig)) +
  scale_fill_gradient(low = "white", high = "firebrick") +
  scale_y_discrete(limits = rev) +
  labs(x = NULL, y = NULL, fill = "-log10(p)") +
  theme_minimal() +
  theme_als_project() +
  theme(axis.text.y = element_text(color = rev(label_colors[module_order])),
        axis.ticks = element_blank())

# Assemble -----------------------------------------------------------------

(dendro_panel + softpower_panel) / sig_heatmap
save_figure(last_plot(),
            filename = paste0(plots_dir, "wgcna_supp_microglia.pdf"),
            height = 8, width = 8)
