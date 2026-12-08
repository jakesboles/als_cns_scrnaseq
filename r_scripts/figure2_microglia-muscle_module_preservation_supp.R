# Supplementary figure panels relating hdWGCNA co-expression programs
# across compartments: (1) a split-tile heatmap of NetRep module
# preservation (module_preservation.R output) for every directed pair of
# the 5 WGCNA networks, with each tile split into the source network's
# ALS-associated modules (upper-left triangle) and all of its other
# modules (lower-right triangle); (2) bipartite maps pairing consensus
# microglia modules with native muscle myeloid modules by gene overlap,
# with nodes filled by each module's own sALS/C9orf72 LMM effect and
# edges styled by NetRep preservation. Per-module lmer() fits on
# module_scores_ucell.csv (same model forms as wgcna_consensus_analysis.R
# and figure_supp_muscle_immune.R) are cached to plots_dir so they're
# only fit once: "ALS-associated" = joint_tests() omnibus group term
# (BH within network); node fills/asterisks = per-contrast emmeans vs.
# control; ALS-associated module names are bolded. Interactive, not a
# SLURM job.

suppressMessages({
  library(tidyverse)
  library(ggplot2)
  library(lme4)
  library(emmeans)
  library(scales)
})

setwd("/projects/b1169/boles/als_cns_scrnaseq")

source("r_scripts/plot_theme.R")

data_dir <- "results/module_preservation/"
plots_dir <- "figures/supp4/"
dir.create(plots_dir, recursive = T, showWarnings = F)

# Settings ----------------------------------------------------------------
# preservation_rule: "max" calls a module preserved only if all 7 NetRep
# statistics pass (Ritchie et al. 2016); "mean" reproduces
# module_preservation_viz.R's rowMeans() call. preservation_adjust: BH
# across modules within each (reference, test) pair, or "none" to
# reproduce module_preservation_viz.R exactly.

preservation_rule <- "max"
preservation_adjust <- "BH"
alpha <- 0.05

# Networks -- names match module_preservation.R's targets list ------------

networks <- list(
  Microglia_consensus = list(results_dir = "results/wgcna_consensus/Microglia/",
                             consensus = T,
                             label = "Microglia\n(consensus)"),
  Microglia_brain = list(results_dir = "results/wgcna_single/brain/Microglia/",
                         consensus = F,
                         label = "Microglia\n(motor cortex)"),
  Microglia_sc = list(results_dir = "results/wgcna_single/sc/Microglia/",
                      consensus = F,
                      label = "Microglia\n(spinal cord)"),
  Macrophage_muscle = list(results_dir = "results/wgcna_single/muscle/Macrophage/",
                           consensus = F,
                           label = "Macrophage\n(skeletal muscle)"),
  Monocyte_muscle = list(results_dir = "results/wgcna_single/muscle/Monocyte/",
                         consensus = F,
                         label = "Monocyte\n(skeletal muscle)")
)

net_order <- names(networks)
net_labels <- map_chr(networks, "label")

# Display names for modules already named elsewhere in the paper (matches
# figure2_wgcna_viz.R's mois/moi_names); everything else keeps its
# hdWGCNA color name.

module_labels <- list(
  Microglia_consensus = c(blue = "ALS module 1",
                          turquoise = "ALS module 2",
                          green = "ALS module 3")
)

label_module <- function(net, module){
  map2_chr(net, module, function(n, m){
    lookup <- module_labels[[n]]
    if (m %in% names(lookup)) paste0(lookup[[m]], " (", m, ")") else m
  })
}

# Per-module disease LMMs (cached) ----------------------------------------
# Consensus network: group * tissue + (1|id/orig.ident), as in
# wgcna_consensus_analysis.R, with group contrasts averaged over tissue.
# Single networks: group + (1|orig.ident), as in
# figure_supp_muscle_immune.R. lmer.df = "asymptotic" keeps emmeans from
# attempting Kenward-Roger df on cell-level data.

lmm_file <- paste0(data_dir, "wgcna_preservation_module_lmm.csv")
joint_file <- paste0(data_dir, "wgcna_preservation_module_joint_tests.csv")

if (file.exists(lmm_file) & file.exists(joint_file)){
  lmm_df <- read.csv(lmm_file)
  joint_df <- read.csv(joint_file)
} else {
  lmm_list <- list()
  joint_list <- list()
  
  for (net in net_order){
    message(net)
    
    scores <- read.csv(paste0(networks[[net]]$results_dir, "module_scores_ucell.csv")) %>%
      mutate(group = factor(group, levels = c("Control", "sALS", "C9orf72")),
             id = str_split_i(orig.ident, "_", i = 1))
    
    cols <- colnames(scores)[str_detect(colnames(scores), "_UCell_kNN$")]
    
    for (col in cols){
      df <- scores %>%
        dplyr::rename("active_module" = all_of(col))
      
      if (networks[[net]]$consensus){
        fit <- lme4::lmer(active_module ~ group * tissue + (1|id/orig.ident),
                          data = df)
      } else {
        fit <- lme4::lmer(active_module ~ group + (1|orig.ident),
                          data = df)
      }
      
      suppressMessages({
        emm <- emmeans(fit, ~ group, lmer.df = "asymptotic")
        jt <- joint_tests(fit, lmer.df = "asymptotic")
      })
      
      joint_list[[paste(net, col)]] <- jt %>%
        as.data.frame() %>%
        transmute(network = net,
                  module = str_remove(col, "_UCell_kNN$"),
                  term = `model term`,
                  F.ratio,
                  p.value)
      
      lmm_list[[paste(net, col)]] <- contrast(emm, method = "trt.vs.ctrl",
                                              ref = 1, adjust = "none") %>%
        as.data.frame() %>%
        transmute(network = net,
                  module = str_remove(col, "_UCell_kNN$"),
                  contrast = str_remove(contrast, " - Control"),
                  estimate,
                  SE,
                  t = estimate / SE,
                  p.value)
    }
  }
  
  lmm_df <- list_rbind(lmm_list) %>%
    group_by(network) %>%
    mutate(padj = p.adjust(p.value, method = "BH")) %>%
    ungroup()
  
  joint_df <- list_rbind(joint_list)
  
  write.csv(lmm_df, file = lmm_file, row.names = F)
  write.csv(joint_df, file = joint_file, row.names = F)
}

# ALS-associated = joint_tests() omnibus group term, BH across modules
# within each network. joint_terms sets which terms count: "group" alone,
# or add "group:tissue" to also call consensus modules whose disease
# effect differs by tissue (single networks have no tissue term).

joint_terms <- c("group")

als_status <- joint_df %>%
  filter(term %in% joint_terms) %>%
  group_by(network) %>%
  mutate(padj = p.adjust(p.value, method = "BH")) %>%
  group_by(network, module) %>%
  summarize(als = any(padj < alpha), .groups = "drop")

write.csv(als_status,
          file = paste0(data_dir, "wgcna_preservation_als_status.csv"),
          row.names = F)

# NetRep preservation calls -----------------------------------------------

pres_list <- list()

for (ref in net_order){
  for (test in setdiff(net_order, ref)){
    f <- paste0("results/module_preservation/", ref, "_into_", test, "/pvals.csv")
    
    if (!file.exists(f)){
      message("Missing: ", f)
      next
    }
    
    pres_list[[paste(ref, test)]] <- read.csv(f) %>%
      dplyr::rename("module" = X) %>%
      filter(!module %in% c("grey", "gold")) %>%
      pivot_longer(!module, names_to = "statistic", values_to = "p") %>%
      group_by(module) %>%
      summarise(p_summary = if (preservation_rule == "max") max(p, na.rm = T) else mean(p, na.rm = T),
                .groups = "drop") %>%
      mutate(padj = p.adjust(p_summary, method = preservation_adjust),
             preserved = padj < alpha,
             ref = ref,
             test = test)
  }
}

pres_df <- list_rbind(pres_list)

write.csv(pres_df,
          file = paste0(data_dir, "wgcna_preservation_calls.csv"),
          row.names = F)

# Basic heatmap showing preservation w/o LMM ------------------------------

pres_df %>% 
  group_by(preserved, ref, test) %>% 
  summarize(n = n()) %>% 
  pivot_wider(names_from = "preserved",
              values_from = n) %>% 
  mutate_at(vars(`TRUE`, `FALSE`),
            ~ if_else(is.na(.), 0, .)) %>% 
  mutate(total = `TRUE` + `FALSE`) %>%
  mutate(label = paste0(`TRUE`, "/", total),
         prop = `TRUE` / total) %>%
  mutate(test = factor(test,
                     levels = c("Microglia_consensus", "Microglia_brain", "Microglia_sc", "Macrophage_sc", "Macrophage_muscle", "Monocyte_muscle"),
                     labels = c("Microglia\n(consensus)", "Microglia\n(motor cortex)", "Microglia\n(spinal cord)", "Macrophage\n(spinal cord)", "Macrophage\n(skeletal muscle)", "Monocyte\n(skeletal muscle)")),
         ref = factor(ref,
                       levels = c("Microglia_consensus", "Microglia_brain", "Microglia_sc", "Macrophage_sc", "Macrophage_muscle", "Monocyte_muscle"),
                       labels = c("Microglia\n(consensus)", "Microglia\n(motor cortex)", "Microglia\n(spinal cord)", "Macrophage\n(spinal cord)", "Macrophage\n(skeletal muscle)", "Monocyte\n(skeletal muscle)"))) %>%
  # mutate(to = case_when(to == "Microglia_sc" ~ "Microglia\n(spinal cord)",
  #                       to == "Microglia_brain" ~ "Microglia\n(motor cortex)",
  #                       to == "Macrophage_muscle" ~ "Macrophage\n(skeletal muscle)",
  #                       to == "Macrophage_sc" ~ "Macrophage\n(spinal cord)",
  #                       to == "Monocyte_muscle" ~ "Monocyte\n(skeletal muscle)"),
  #        from = case_when(from == "Microglia_sc" ~ "Microglia\n(spinal cord)",
  #                         from == "Microglia_brain" ~ "Microglia\n(motor cortex)",
  #                         from == "Macrophage_muscle" ~ "Macrophage\n(skeletal muscle)",
  #                         from == "Macrophage_sc" ~ "Macrophage\n(spinal cord)",
  #                         from == "Monocyte_muscle" ~ "Monocyte\n(skeletal muscle)")) %>%
  ggplot(aes(x = test,
             y = ref)) + 
  geom_tile(aes(fill = prop)) + 
  geom_text(aes(label = label),
            size = 5 / .pt) + 
  scale_fill_gradient2(low = "#C26F00",
                       high = "#4E4290",
                       midpoint = 0.5,
                       mid = "#ECF0EC",
                       na.value = "black") + 
  scale_y_discrete(expand = c(0, 0),
                   limits = rev) + 
  scale_x_discrete(expand = c(0, 0)) +
  labs(x = "Projected to",
       y = "Modules from",
       fill = "Proportion of\nmodules preserved") +
  ggtitle("Microglia - muscle myeloid co-expression preservation") +
  theme_minimal() + 
  theme_als_project(title_size = 7) +
  rotate_x_text(90) +
  theme(axis.ticks = element_blank(),
        panel.grid = element_blank(),
        axis.text = element_text(color = "black"),
        panel.background = element_rect(fill="black"),
        panel.border = element_blank(),
        legend.box.spacing = unit(0.01, "cm"))
save_figure(last_plot(),
            filename = paste0(plots_dir, "wgcna_preservation_basic_heatmap.pdf"),
            height = 2.5, width = 3.25)

# Split-tile preservation heatmap ------------------------------------------
# NONE OF THE FOLLOWING IS USED IN MANUSCRIPT
n_net <- length(net_order)

split_df <- pres_df %>%
  left_join(als_status, by = c("ref" = "network", "module")) %>%
  mutate(class = if_else(coalesce(als, F), "ALS", "Other")) %>%
  group_by(ref, test, class) %>%
  summarise(n_pres = sum(preserved), n = n(), .groups = "drop") %>%
  complete(ref = net_order, test = net_order, class = c("ALS", "Other"),
           fill = list(n_pres = 0, n = 0)) %>%
  filter(ref != test) %>%
  mutate(prop = if_else(n > 0, n_pres / n, NA_real_),
         label = if_else(n > 0, paste0(n_pres, "/", n), "–"),
         xi = match(test, net_order),
         yi = n_net + 1 - match(ref, net_order))

write.csv(split_df %>% 
            dplyr::select(ref, test, class, n_pres, n, prop),
          file = paste0(data_dir, "wgcna_preservation_split_tiles.csv"),
          row.names = F)

# ALS modules = upper-left triangle, other modules = lower-right
tri_df <- split_df %>%
  mutate(tile = row_number()) %>%
  rowwise() %>%
  mutate(coords = list(
    if (class == "ALS"){
      tibble(x = xi + c(-0.5, 0.5, -0.5), y = yi + c(0.5, 0.5, -0.5))
    } else {
      tibble(x = xi + c(0.5, 0.5, -0.5), y = yi + c(0.5, -0.5, -0.5))
    }
  )) %>%
  ungroup() %>%
  unnest(coords)

label_df <- split_df %>%
  mutate(lx = if_else(class == "ALS", xi - 0.2, xi + 0.2),
         ly = if_else(class == "ALS", yi + 0.2, yi - 0.2))

p <- ggplot() +
  geom_polygon(data = tri_df,
               aes(x = x, y = y, group = tile, fill = prop),
               color = "white",
               linewidth = 0.2) +
  geom_text(data = label_df,
            aes(x = lx, y = ly, label = label),
            size = 5 / .pt) +
  scale_fill_gradient2(low = "#C26F00",
                       high = "#4E4290",
                       midpoint = 0.5,
                       mid = "#ECF0EC",
                       limits = c(0, 1),
                       na.value = "grey60") +
  scale_x_continuous(breaks = 1:n_net,
                     labels = net_labels,
                     expand = c(0, 0)) +
  scale_y_continuous(breaks = n_net:1,
                     labels = net_labels,
                     expand = c(0, 0)) +
  coord_equal() +
  labs(x = "Projected to",
       y = "Modules from",
       fill = "Proportion of\nmodules preserved",
       caption = "Upper-left: ALS-associated modules\nLower-right: other modules") +
  theme_minimal() +
  theme_als_project() +
  rotate_x_text(90) +
  theme(axis.ticks = element_blank(),
        panel.grid = element_blank(),
        axis.text.y = element_text(hjust = 0.5),
        axis.text.x = element_text(hjust = 0.5),
        panel.background = element_rect(fill = "black"),
        panel.border = element_blank(),
        plot.caption = element_text(size = 5, hjust = 0))
save_figure(p,
            filename = paste0(plots_dir, "wgcna_preservation_split_heatmap.pdf"),
            height = 3.25, width = 3.5)

# Bipartite module maps ----------------------------------------------------
# Edges: one-sided Fisher test of module gene overlap, universe = genes in
# both networks (grey included), BH across all module pairs in the map.
# Linetype: whether the left module is NetRep-preserved in the right
# network's cells.

read_modules <- function(net){
  read.csv(paste0(networks[[net]]$results_dir, "modules.csv")) %>%
    dplyr::select(gene_name, module)
}

sigmoid_path <- function(x0, y0, x1, y1, n = 50){
  s <- seq(0, 1, length.out = n)
  w <- 1 / (1 + exp(-12 * (s - 0.5)))
  w <- (w - min(w)) / (max(w) - min(w))
  tibble(x = x0 + s * (x1 - x0),
         y = y0 + w * (y1 - y0))
}

bipartite_pairs <- list(
  c("Microglia_consensus", "Monocyte_muscle"),
  c("Microglia_consensus", "Macrophage_muscle")
)

t_lim <- ceiling(max(abs(lmm_df$t)))

for (pair in bipartite_pairs){
  left <- pair[1]
  right <- pair[2]
  
  mods_l <- read_modules(left)
  mods_r <- read_modules(right)
  
  universe <- intersect(mods_l$gene_name, mods_r$gene_name)
  mods_l <- filter(mods_l, gene_name %in% universe)
  mods_r <- filter(mods_r, gene_name %in% universe)
  
  ml <- setdiff(unique(mods_l$module), "grey")
  mr <- setdiff(unique(mods_r$module), "grey")
  
  # Gene overlap ----------------------------------------------------------
  overlap_test <- function(module_l, module_r){
    a <- mods_l$gene_name[mods_l$module == module_l]
    b <- mods_r$gene_name[mods_r$module == module_r]
    tab <- matrix(c(length(intersect(a, b)),
                    length(setdiff(a, b)),
                    length(setdiff(b, a)),
                    length(universe) - length(union(a, b))),
                  nrow = 2)
    ft <- fisher.test(tab, alternative = "greater")
    tibble(n_shared = tab[1, 1],
           odds_ratio = unname(ft$estimate),
           p.value = ft$p.value)
  }
  
  overlap_df <- expand_grid(module_l = ml, module_r = mr) %>%
    mutate(res = map2(module_l, module_r, overlap_test)) %>%
    unnest(res) %>%
    mutate(padj = p.adjust(p.value, method = "BH"))
  
  write.csv(overlap_df,
            file = paste0(data_dir, "wgcna_overlap_", left, "_", right, ".csv"),
            row.names = F)
  
  pres_lr <- pres_df %>%
    filter(ref == left, test == right) %>%
    dplyr::select(module, preserved)
  
  edges <- overlap_df %>%
    filter(padj < alpha) %>%
    left_join(pres_lr, by = c("module_l" = "module")) %>%
    mutate(log2_or = pmin(log2(odds_ratio), 8),
           preservation = case_when(preserved ~ "Preserved",
                                    !preserved ~ "Not preserved",
                                    .default = "Not tested"),
           preservation = factor(preservation,
                                 levels = c("Preserved", "Not preserved", "Not tested")))
  
  # Node order: left by mean ALS t (up on top); right by the weighted mean
  # height of the left modules it overlaps, unconnected modules last ----
  mean_t <- lmm_df %>%
    group_by(network, module) %>%
    summarise(mean_t = mean(t), .groups = "drop")
  
  n_max <- max(length(ml), length(mr))
  
  nodes_l <- mean_t %>%
    filter(network == left, module %in% ml) %>%
    arrange(desc(mean_t)) %>%
    mutate(y = seq(n_max, 1, length.out = n()))
  
  nodes_r <- mean_t %>%
    filter(network == right, module %in% mr) %>%
    left_join(edges %>%
                left_join(nodes_l %>% dplyr::select(module, y),
                          by = c("module_l" = "module")) %>%
                group_by(module_r) %>%
                summarise(bary = weighted.mean(y, log2_or)),
              by = c("module" = "module_r")) %>%
    arrange(is.na(bary), desc(bary), desc(mean_t)) %>%
    mutate(y = seq(n_max, 1, length.out = n()))
  
  node_tiles <- bind_rows(
    nodes_l %>% dplyr::select(network, module, y) %>% mutate(xc = 0),
    nodes_r %>% dplyr::select(network, module, y) %>% mutate(xc = 2)
  ) %>%
    left_join(lmm_df %>% dplyr::select(network, module, contrast, t, padj),
              by = c("network", "module")) %>%
    mutate(x = xc + if_else(contrast == "sALS", -0.1, 0.1),
           sig = if_else(padj < alpha, "*", ""))
  
  node_labels <- bind_rows(
    nodes_l %>% mutate(x = -0.25, hjust = 1),
    nodes_r %>% mutate(x = 2.25, hjust = 0)
  ) %>%
    left_join(als_status, by = c("network", "module")) %>%
    mutate(label = label_module(network, module),
           fontface = if_else(coalesce(als, F), "bold", "plain"))
  
  edge_paths <- edges %>%
    left_join(nodes_l %>% dplyr::select(module, y_l = y),
              by = c("module_l" = "module")) %>%
    left_join(nodes_r %>% dplyr::select(module, y_r = y),
              by = c("module_r" = "module")) %>%
    mutate(edge = row_number()) %>%
    rowwise() %>%
    mutate(path = list(sigmoid_path(0.22, y_l, 1.78, y_r))) %>%
    ungroup() %>%
    unnest(path)
  
  headers <- tibble(
    x = c(0, 2, -0.1, 0.1, 1.9, 2.1),
    y = c(rep(n_max + 1.3, 2), rep(n_max + 0.65, 4)),
    label = c(str_replace(networks[[left]]$label, "\n", " "),
              str_replace(networks[[right]]$label, "\n", " "),
              "sALS", "C9", "sALS", "C9")
  )
  
  p <- ggplot() +
    geom_path(data = edge_paths,
              aes(x = x, y = y, group = edge,
                  linewidth = log2_or, linetype = preservation),
              color = "grey40",
              alpha = 0.8,
              lineend = "round") +
    geom_tile(data = node_tiles,
              aes(x = x, y = y, fill = t),
              width = 0.2,
              height = 0.7,
              color = "black",
              linewidth = 0.25) +
    geom_text(data = node_tiles,
              aes(x = x, y = y, label = sig),
              size = 6 / .pt,
              vjust = 0.75) +
    geom_text(data = node_labels,
              aes(x = x, y = y, label = label, hjust = hjust,
                  fontface = fontface),
              size = 5 / .pt) +
    geom_text(data = headers,
              aes(x = x, y = y, label = label),
              size = 5 / .pt) +
    scale_fill_gradient2(low = "#2C7BB6",
                         mid = "white",
                         high = "#D7191C",
                         midpoint = 0,
                         limits = c(-t_lim, t_lim),
                         oob = squish) +
    scale_linewidth(range = c(0.2, 1.5)) +
    scale_linetype_manual(values = c("Preserved" = "solid",
                                     "Not preserved" = "22",
                                     "Not tested" = "11"),
                          drop = F) +
    scale_x_continuous(expand = expansion(add = c(1.1, 1.1))) +
    scale_y_continuous(expand = expansion(add = c(0.6, 0.2))) +
    labs(fill = "ALS t\n(vs. control)",
         linewidth = "Gene overlap\nlog2(OR)",
         linetype = "NetRep") +
    theme_void() +
    theme_als_project() +
    theme(legend.box.spacing = unit(0.05, "cm"))
  save_figure(p,
              filename = paste0(plots_dir, "wgcna_bipartite_", left, "_", right, ".pdf"),
              height = 0.18 * n_max + 0.8, width = 4)
}
