library(tidyverse)
library(ggplot2)
library(patchwork)
library(ggrastr)

setwd("/projects/b1169/boles/als_cns_scrnaseq")

source("r_scripts/plot_theme.R")

plots_dir <- "figures/figure2/"
dir.create(plots_dir)

df <- read.csv("results/milo_wgcna/microglia/milo_wgcna_joint_data.csv")

p <- df %>% 
  pivot_longer(c(turquoise, blue),
               names_to = "module",
               values_to = "score") %>% 
  filter(sig == TRUE & logFC > 0 & 
           str_detect(comparison, "C9")) %>%
  mutate(tissue = str_split_i(comparison, "_", i = 1) %>% 
           factor(levels = c("brain", "sc"),
                  labels = c("MCX", "SC")),
         module = factor(module, 
                         levels = c("turquoise", "blue"),
                         labels = c("MG module 1", "MG module 2"))) %>%
  # mutate(group = case_when(str_detect(comparison, "C9") ~ "C9orf72-ALS",
  #                          str_detect(comparison, "sALS") ~ "sALS") %>% 
  #          factor(levels = c("sALS", "C9orf72-ALS"))) %>%
  na.omit() %>%
  dplyr::slice_sample(prop = 1) %>%
  ggplot(aes(y = score, x = logFC)) +
  # geom_density_2d(aes(color = comparison), contour_var = "ndensity") +
  geom_point(aes(color = tissue), alpha = 0.7, size = 0.1) +
  scale_color_manual(values = c("#0073C2", "#EFC000")) +
  labs(x = "Nhood log2FC",
       y = "Module expression") +
  facet_wrap(. ~ module, scales = "fixed",
             ncol = 1) +
  # scale_color_viridis_c() +
  ggtitle("Neighborhood change in C9orf72-ALS\nvs WGCNA module expression") +
  guides(color = guide_legend(direction = "vertical",
                             override.aes = list(size = 2))) +
  theme_linedraw() + 
  theme_als_project(title_size = 7) +
  theme(legend.position = "right",
        legend.title = element_blank(),
        legend.box.spacing = unit(0.01, "cm"),
        strip.text = element_text(margin = margin(t = 1, b = 1, r = 2, l = 2)),
        panel.spacing = unit(0.1, "lines"),
        plot.margin = margin(0, 0, 0, 0),
        plot.title = element_text(margin = margin(b = 1)))
save_figure(last_plot(),
            filename = paste0(plots_dir, "milo_logfc_vs_wgcna_scores.pdf"),
            height = 2.1, width = 2.25)
