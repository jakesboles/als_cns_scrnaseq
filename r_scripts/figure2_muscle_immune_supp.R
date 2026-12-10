# Visualizes milo.R's differential neighborhood abundance results for a
# given 19_subclustering3.R target: a shared-scale UMAP panel colored by
# logFC for each (tissue, contrast) combination, and an upset plot of
# which combinations' differentially abundant neighborhoods overlap.
# Interactive script, not a SLURM job -- run by hand, changing
# target_name as needed.

suppressMessages({
  library(Seurat)
  library(scCustomize)
  library(tidyverse)
  library(miloR)
  library(scater)
  library(igraph)
  library(scales)
  library(ComplexUpset)
  library(ggrastr)
  library(patchwork)
  library(BPCells)
  library(dittoSeq)
  library(emmeans)
  library(multcomp)
  library(lme4)
  library(lmerTest)
})

setwd("/projects/b1169/boles/als_cns_scrnaseq")

source("r_scripts/plot_theme.R")

# Fit with lmerTest::lmer() below, not plain lme4::lmer() -- without it,
# emmeans::joint_tests() has no Satterthwaite df to draw on and falls
# back to asymptotic (Wald) inference (df2 = Inf for every term).
# emm_options(lmerTest.limit = Inf) is also needed regardless of model
# count/size here: emmeans::emm_basis.merMod() hard-caps Satterthwaite
# at this option (default 3000 observations) and silently falls back to
# df2 = Inf above it -- see wgcna_consensus_analysis.R's header and
# als_cns_visium's c2l_downstream_analysis.R, which diagnosed this
# directly against emmeans's own source.
emm_options(lmerTest.limit = Inf)

target_name <- "muscle_immune" # change this to switch targets

data_dir <- paste0("data/milo/", target_name, "/")

results_dir <- "figures/supp4/"
dir.create(results_dir,
           showWarnings = F,
           recursive = T)

# Load the Milo object and reattach a UMAP for plotting ---------------------
# milo.R's saved Milo object has no UMAP reduction -- see header note
# above.

message("Reading in Milo object and UMAP embedding")

milo <- readRDS(paste0(data_dir, "milo_obj.rds"))

umap <- readRDS(paste0("data/19_subclustering3/", target_name,
                       "/harmony_umap.rds"))
reducedDim(milo, "harmony_umap") <- Embeddings(umap)[colnames(milo), ]

# Neighborhood size doesn't depend on tissue/contrast -- computed once.

colData(milo)["size"] <- NA
colData(milo)[unlist(nhoodIndex(milo)), "size"] <-
  as.numeric(vertex_attr(nhoodGraph(milo))[["size"]])

tissues_present <- sort(unique(as.character(colData(milo)$tissue)))
contrasts <- c("sALS_vs_Control", "C9orf72_vs_Control")

# Assemble one plotting-input entry per (tissue, contrast) -----------------

plot_data <- list()

for (tissue_title in tissues_present){
  
  tissue_file <- str_replace_all(tissue_title, " ", "_")
  
  for (contrast in contrasts){
    
    results_csv <- paste0("results/milo/", target_name, "/", contrast, "_",
                          tissue_file, "_nhood_results.csv")
    
    if (!file.exists(results_csv)){
      message(paste0("Skipping ", target_name, " -- ", contrast, " (",
                     tissue_title, ") -- no results CSV found (likely ",
                     "skipped by milo.R's min_donors_per_group check)."))
      next
    }
    
    message(paste0("Assembling ", target_name, " -- ", contrast, " (",
                   tissue_title, ")"))
    
    signif_res <- read.csv(results_csv)
    
    # Handle untested neighborhoods and zero out non-significant logFC.
    signif_res$SpatialFDR[is.na(signif_res$SpatialFDR)] <- 1
    signif_res[signif_res$SpatialFDR >= 0.05, "logFC"] <- 0
    
    milo2 <- milo
    colData(milo2)["logFC"] <- NA
    colData(milo2)[unlist(nhoodIndex(milo2)[signif_res$Nhood]), "logFC"] <-
      signif_res[, "logFC"]
    
    nhoodGraph(milo2) <- set_vertex_attr(nhoodGraph(milo2), name = "logFC",
                                         value = signif_res[, "logFC"])
    
    nh_graph <- nhoodGraph(milo2)
    nh_graph <- permute(nh_graph,
                        order(abs(vertex_attr(nh_graph)[["logFC"]]),
                              decreasing = TRUE))
    
    layout <- reducedDim(milo2, "harmony_umap")[as.numeric(vertex_attr(nh_graph)$name), ] %>%
      as.data.frame() %>%
      rownames_to_column(var = "cell")
    
    coldata <- colData(milo2) %>%
      as.data.frame() %>%
      rownames_to_column(var = "cell")
    
    layout <- layout %>%
      left_join(coldata %>% dplyr::select(c(cell, logFC, size)), by = "cell")
    
    max_logfc <- max(signif_res$logFC)
    min_logfc <- min(signif_res$logFC)
    breaks <- c(min_logfc, min_logfc / 2, 0, max_logfc / 2, max_logfc)
    
    combo_name <- paste0(tissue_file, "_", contrast)
    
    plot_data[[combo_name]] <- list(
      tissue = tissue_title,
      contrast = contrast,
      layout = layout,
      min_logfc = min_logfc,
      max_logfc = max_logfc,
      breaks = breaks
    )
    
  }
}

# plot_data now has one entry per available (tissue, contrast)
# combination, e.g. plot_data$Motor_cortex_sALS_vs_Control -- each with
# $layout (harmonyumap_1/2, logFC, size), $min_logfc/$max_logfc/$breaks
# for scale_color_gradientn(), and $tissue/$contrast for titling/
# faceting.

min_logfc <- vector(mode = "numeric", length = 2)
max_logfc <- vector(mode = "numeric", length = 2)

for (i in seq_along(plot_data)){
  min_logfc[i] <- plot_data[[i]]$min_logfc
  max_logfc[i] <- plot_data[[i]]$max_logfc
}

min_logfc <- min(min_logfc)
max_logfc <- max(max_logfc)

breaks <- c(min_logfc, min_logfc/2, 0 , max_logfc/2, max_logfc)

cols <- c(
  "#7F0000",  # dark red
  "#FF3030",  # bright red
  "gray80",   # zero
  "#268BFF",  # bright blue
  "#08306B"   # dark blue
)

p_list <- list()

for (i in seq_along(plot_data)){
  p_list[[i]] <- plot_data[[i]]$layout %>% 
    arrange(abs(logFC)) %>%
    ggplot(aes(x = harmonyumap_1,
               y = harmonyumap_2)) + 
    ggrastr::rasterize(
      geom_point(aes(color = logFC),
                 size = 0.1),
      dpi = 1600) + 
    scale_color_gradientn(
      colours = cols,
      values = rescale(breaks, from = c(min_logfc, max_logfc)),
      limits = c(min_logfc, max_logfc),
      oob = squish) + 
    labs(y = "UMAP 2",
         x = "UMAP 1",
         color = "Neighborhood log2FC") +
    umap_labs + 
    theme_void() +
    theme_als_project() + 
    umap_theme
  
}

p <- wrap_plots(p_list[[1]], p_list[[2]],
           nrow = 1,
           guides = "collect") & 
  theme(legend.position = "bottom",
        legend.box = "horizontal",
        legend.box.spacing = unit(0.1, "cm"),
        legend.key.width = unit(0.5, "cm"),
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        theme(plot.margin = margin(0, 0, 0, 0, "pt")),
        legend.text = element_text(margin = margin(t = 0.02, unit = "cm")))
save_figure(p,
            filename = paste0(results_dir, "milo_umap.pdf"),
            height = 2, width = 4)

for (i in seq_along(plot_data)){
  message(names(plot_data)[i])
}

# UMAP and stacked bars of muscle immune ----------------------------------

target_data_dir <- paste0("data/19_subclustering3/", target_name, "/")

data_mat <- open_matrix_dir(paste0(target_data_dir, "bpcells_data"))
meta <- readRDS(paste0(target_data_dir, "metadata.rds"))
harmony <- readRDS(paste0(target_data_dir, "harmony.rds"))
umap <- readRDS(paste0(target_data_dir, "harmony_umap.rds"))

obj <- CreateSeuratObject(counts = data_mat, meta.data = meta, assay = "RNA")
obj[["RNA"]]$data <- data_mat
obj[["harmony"]] <- harmony
obj[["umap"]] <- umap

p <- DimPlot_scCustom(obj,
                 group.by = "cell_type3",
                 reduction = "umap",
                 raster = T,
                 raster.dpi = c(1200, 1200),
                 pt.size = 4) + 
  ggtitle("Muscle immune cells") +
  umap_labs + 
  theme_als_project(title_size = 7) + 
  umap_theme + 
  theme(legend.text = element_text(margin = margin(r = 0.01, unit = "cm")),
        legend.box.spacing = unit(0.1, "cm"))
save_figure(p,
            filename = paste0(results_dir, "muscle_immune_umap.pdf"),
            height = 2, width = 3)

x_order <- obj@meta.data %>% 
  distinct(orig.ident, .keep_all = T) %>% 
  arrange(orig.ident) %>% 
  mutate(order = 1:nrow(.)) %>%
  mutate(group = factor(group,
                        c("Control", "sALS", "C9orf72"))) %>% 
  arrange(group) %>% 
  pull(order) %>% 
  as.numeric()

dittoBarPlot(obj,
             group.by = "orig.ident",
             var = "cell_type3",
             x.reorder = x_order,
             color.panel = DiscretePalette_scCustomize(length(unique(obj$cell_type3)),
                                                       "polychrome")) + 
  ggtitle("Muscle immune cell proportions per sample") +
  labs(y = "Proportion of immune cells") +
  scale_y_continuous(expand = c(0, 0)) +
  theme_als_project(title_size = 7) + 
  theme(legend.text = element_text(margin = margin(r = 0.01, unit = "cm")),
        legend.box.spacing = unit(0.1, "cm"),
        axis.title.x = element_blank(),
        axis.ticks.x = element_blank())
save_figure(last_plot(),
            filename = paste0(results_dir, "muscle_immune_props_bars.pdf"),
            height = 2,
             width = 5.5)

# WGCNA results -----------------------------------------------------------

cells <- unique(obj$cell_type3)

lm <- list()
emm <- list()
cld <- list()
jt <- list()

for (i in seq_along(cells)){
  
  scores_path <- paste0("results/wgcna_single/muscle/", cells[i], "/module_scores_ucell.csv")
  
  scores <- tryCatch({
    read.csv(scores_path)
  }, error = function(e){
    message("Skipping ", cells[i], " -- could not read ", scores_path, ": ",
            conditionMessage(e))
    NULL
  })
  
  if (is.null(scores)){
    next
  }
  
  cols <- colnames(scores)[str_detect(colnames(scores), "_UCell_kNN")]
  
  lm[[i]] <- list()
  emm[[i]] <- list()
  cld[[i]] <- list()
  jt[[i]] <- list()
  
  for (j in cols){
    df <- scores %>%
      dplyr::rename("active_module" = j)
    
    lm[[i]][[j]] <- lmerTest::lmer(active_module ~ group + (1|orig.ident),
                               data = df)
    
    emm[[i]][[j]] <- emmeans(lm[[i]][[j]], pairwise ~ group)
    
    cld[[i]][[j]] <- multcomp::cld(emm[[i]][[j]],
                                   Letters = letters)
    
    jt[[i]][[j]] <- joint_tests(lm[[i]][[j]])
  }
  
  names(lm[[i]]) <- names(emm[[i]]) <- names(cld[[i]]) <- names(jt[[i]]) <- str_remove_all(cols, "_UCell_kNN")
}

names(lm) <- names(emm) <- names(cld) <- names(jt) <- cells

sig_df <- list()

for (i in seq_along(jt)){
  sig_df[[i]] <- matrix(nrow = length(jt[[i]]),
                        ncol = 3)
  
  for (j in seq_along(jt[[i]])){
    sig_df[[i]][[j, 1]] <- names(jt[[i]])[j]
    sig_df[[i]][[j, 2]] <- jt[[i]][[j]]$p.value
  }
  
  sig_df[[i]][, 3] <- names(jt)[i]
  
  sig_df[[i]] <- as.data.frame(sig_df[[i]])
  
  colnames(sig_df[[i]]) <- c("module", "pval", "cell")
  
}

names(sig_df) <- names(jt)

list_rbind(sig_df) %>% 
  filter(cell %in% c("Monocyte", "Macrophage", "Neutrophil")) %>%
  group_by(cell) %>% 
  mutate(padj = p.adjust(pval)) %>% 
  ungroup() %>%
  mutate(sig = if_else(pval < 0.05, "Y", "N")) %>% 
  filter(sig == "Y")
  group_by(cell, sig) %>% 
  summarize(n = n())

# Highlight monocyte magenta module - only pval < 0.05 --------------------

