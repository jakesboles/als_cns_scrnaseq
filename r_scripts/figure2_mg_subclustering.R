suppressMessages({
  library(Seurat)
  library(tidyverse)
  library(scCustomize)
  library(BPCells)
  library(dittoSeq)
})

setwd("/projects/b1169/boles/als_cns_scrnaseq")

source("r_scripts/plot_theme.R")

# UMAP with clusters ------------------------------------------------------

plots_dir <- "figures/figure2/"
dir.create(plots_dir)

meta <- readRDS("data/20_subcluster_phenotyping/microglia/microglia_metadata.rds")
umap <- readRDS("data/19_subclustering3/microglia/harmony_umap.rds")

mat <- open_matrix_dir("data/19_subclustering3/microglia/bpcells_data")

obj <- CreateSeuratObject(counts = mat,
                          meta.data = meta)
obj[["RNA"]]$data <- mat
obj[["umap"]] <- umap

obj@meta.data <- obj@meta.data %>% 
  mutate(labels = case_when(cell_type4 == "Microglia4" ~ "LGALS1+ MG",
                                cell_type4 == "Microglia3" ~ "TNFRSF14+ MG",
                                cell_type4 == "Microglia2" ~ "HSPA1A+ MG",
                                cell_type4 == "Microglia1" ~ "CST3+ MG",
                                cell_type4 == "Microglia5" ~ "NR4A2+ MG"),
         group = factor(group,
                        levels = c("Control", "sALS", "C9orf72"),
                        labels = c("Control", "sALS", "C9orf72-ALS")))

mg_subtype_cols <- c(
  `LGALS1+ MG` = "#007A87",  # teal (WGCNA module)
  `TNFRSF14+ MG` = "#B5175E",  # raspberry/maroon (WGCNA module)
  `HSPA1A+ MG` = "springgreen3",  # sage
  `CST3+ MG` = "#C2A0FF",  # ochre
  `NR4A2+ MG` = "#E8702A"   # sky blue
)

p <- DimPlot_scCustom(obj,
                 group.by = "labels",
                 raster = T,
                 raster.dpi = c(1600, 1600),
                 pt.size = 4) + 
  scale_color_manual(values = mg_subtype_cols) +
  guides(color = guide_legend(ncol = 1,
                              override.aes = list(size = 2))) + 
  umap_labs + 
  theme_als_project(title_size = 7) + 
  umap_theme + 
  theme(legend.text = element_text(margin = margin(r = 0.01, unit = "cm")),
        legend.box.spacing = unit(0.1, "cm"))
save_figure(p,
            filename = paste0(plots_dir, "mg_subcluster_umap.pdf"),
            height = 2, width = 2.5)


# br_bcs <- obj@meta.data %>% 
#   filter(tissue == "Motor cortex") %>% 
#   rownames()
# 
# sc_bcs <- obj@meta.data %>% 
#   filter(tissue == "Cervical spinal cord") %>% 
#   rownames()
# 
# max_y <- obj@meta.data %>% 
#   group_by(group, tissue) %>% 
#   summarize(n = n()) %>% 
#   ungroup() %>% 
#   slice_max(order_by = n,
#             n = 1) %>% 
#   pull(n)
# 
# bar_plot <- function(cells, title){
#   p <- dittoBarPlot(obj,
#                     group.by = "group",
#                     var = "labels",
#                     cells.use = cells,
#                     color.panel = mg_subtype_cols,
#                     scale = "count",
#                     x.reorder = c(2, 3, 1),
#                     max = max_y) + 
#     scale_y_continuous(expand = c(0, 0)) +
#     labs(y = "# of cells") +
#     ggtitle(title) +
#     theme_linedraw() + 
#     theme_als_project(title_size = 7) + 
#     theme(axis.title.x = element_blank(),
#           legend.text = element_text(margin = margin(r = 0.01, unit = "cm")),
#           legend.box.spacing = unit(0.1, "cm"),
#           legend.position = "none",
#           plot.title = element_text(margin = margin(b = 1)))
#   
#   return(p)
#   
# }
# 
# 
# 
# p_br <- bar_plot(br_bcs, "MCX")
# p_sc <- bar_plot(sc_bcs, "SC")
# 
# p_br + p_sc + 
#   plot_layout(nrow = 1,
#               guides = "collect") & 
#   plot_annotation(title = "MG subtypes per group x tissue") &
#   theme_als_project(title_size = 7) & 
#   theme(axis.title.x = element_blank())
# save_figure(last_plot(),
#             filename = paste0(plots_dir, "mg_subcluster_barchart.pdf"),
#             height = 1, width = 2.75)
# 

obj@meta.data %>% 
  group_by(group, tissue, labels) %>% 
  summarize(n = n()) %>% 
  mutate(tissue = factor(tissue,
                         levels = c("Motor cortex", "Cervical spinal cord"),
                         labels = c("MCX", "SC")),
         group = factor(group,
                        levels = c("Control", "sALS", "C9orf72-ALS"))) %>% 
  ggplot(aes(x = n,
             y = group)) + 
  geom_col(aes(fill = labels)) + 
  scale_fill_manual(values = mg_subtype_cols) +
  facet_wrap(. ~ tissue,
             ncol = 1) + 
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_discrete(limits = rev) +
  ggtitle("MG subtypes by tissue x group") +
  labs(x = "# of cells") + 
  theme_linedraw() + 
  theme_als_project(title_size = 7) + 
  theme(legend.title = element_blank(),
        axis.title.y = element_blank(),
        panel.spacing = unit(0.1, "lines"),
        plot.margin = margin(0, 0, 0, 0),
        strip.text = element_text(margin = margin(t = 1, b = 1, r = 2, l = 2)),
        legend.position = "none",
        plot.title = element_text(margin = margin(b = 1)))
save_figure(last_plot(),
            filename = paste0(plots_dir, "mg_subcluster_barchart.pdf"),
            height = 1.25, width = 2)

# Dot plot of markers -----------------------------------------------------

plots_dir <- "figures/supp3/"
dir.create(plots_dir)

markers <- read.csv("results/20_subcluster_phenotyping/microglia/cluster_markers.csv")

markers <- markers %>% 
  mutate(labels = case_when(cluster == "4" ~ "LGALS1+ MG",
                            cluster == "3" ~ "TNFRSF14+ MG",
                            cluster == "2" ~ "HSPA1A+ MG",
                            cluster == "1" ~ "CST3+ MG",
                            cluster == "5" ~ "NR4A2+ MG"))

top_markers <- markers %>% 
  arrange(labels) %>%
  filter(pct.1 > 0.3) %>% 
  Extract_Top_Markers(10,
                      make_unique = F,
                      named_vector = F)


top_markers <- markers %>% 
  mutate(pct_diff = pct.1 - pct.2) %>%
  mutate(rank = pct_diff * avg_log2FC) %>% 
  filter(pct.1 > 0.3 & avg_log2FC > 0) %>% 
  slice_max(order_by = rank,
            by = labels,
            n = 6) %>% 
  pull(gene)


dittoDotPlot(obj,
             top_markers,
             group.by = "labels") + 
  # coord_flip() + 
  ggtitle("MG subtype markers") +
  scale_size(range = c(1, 4),
             name = "Percent\nexpression") +
  scale_color_gradient2(name = "Relative\nexpression") +
  scale_y_discrete(limits = rev) + 
  rotate_x_text(90) +
  theme_als_project(title_size = 7) + 
  theme(axis.title.y = element_blank(),
        legend.box.spacing = unit(0.1, "cm"),
        legend.spacing.y = unit(0.01, "cm"),
        legend.title = element_text(margin = margin(b = 0.05, unit = "cm")))
save_figure(last_plot(),
            filename = paste0(plots_dir, "mg_subtype_markers_dots.pdf"),
            height = 2, width = 3.8)


# WGCNA module expression in clusters -------------------------------------

scores <- read.csv("results/wgcna_consensus/Microglia/module_scores_ucell.csv",
                   row.names = 1)

obj <- AddMetaData(obj,
                   scores)

mois <- c("turquoise", "blue", "green")

VlnPlot_scCustom(obj,
                 pt.size = 0,
                 features = paste0(mois, "_UCell_kNN"),
                 group.by = "labels",
                 colors_use = mg_subtype_cols) &
  theme_als_project(title_size = 7) &
  labs(y = "Module score") &
  NoLegend() & 
  theme(axis.title.x = element_blank(),
        axis.ticks.x = element_blank())
save_figure(last_plot(),
            filename = paste0(plots_dir, "mg_subtype_wgcna_module_scores.pdf"),
            height = 1.8, width = 3.8)
