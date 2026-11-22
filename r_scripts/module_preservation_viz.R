library(ggplot2)
library(tidyverse)

setwd("/projects/b1169/boles/als_cns_scrnaseq")


# Summary heatmap of preservation analyses --------------------------------

files <- list.files("results/module_preservation",
                    pattern = "pvals",
                    recursive = T,
                    full.names = T)

dats <- map(files,
            read.csv)

list <- list()

for (i in seq_along(dats)){
  
  comp <- str_split_i(files[i], "/", i = 3)
  
  modules <- dats[[i]]$X
  
  tmp <- dats[[i]][, -1] %>%
    rowMeans()
  
  n_modules <- length(modules)
  n_sig <- tmp[tmp < 0.05] %>% 
    length()
  
  list[[i]] <- data.frame(
    comp,
    n_modules,
    n_sig
  )
  
  names(list)[i] <- comp
}

df <- list_rbind(list) %>%
  separate(comp,
           into = c("from", "to"),
           sep = "_into_")

df %>%
  mutate(prop = n_sig/n_modules,
         label = paste0(n_sig, "/", n_modules)) %>%
  filter(to != from) %>%
  mutate(to = factor(to,
                     levels = c("Microglia_consensus", "Microglia_brain", "Microglia_sc", "Macrophage_sc", "Macrophage_muscle", "Monocyte_muscle"),
                     labels = c("Microglia\n(consensus)", "Microglia\n(motor cortex)", "Microglia\n(spinal cord)", "Macrophage\n(spinal cord)", "Macrophage\n(skeletal muscle)", "Monocyte\n(skeletal muscle)")),
         from = factor(from,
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
  ggplot(aes(x = to,
             y = from)) + 
  geom_tile(aes(fill = prop)) + 
  geom_text(aes(label = label)) + 
  scale_fill_gradient2(low = "#C3488C",
                       high = "#008A02",
                       midpoint = 0.5,
                       mid = "#ECF0EC",
                       na.value = "black") + 
  scale_y_discrete(expand = c(0, 0),
                   limits = rev) + 
  scale_x_discrete(expand = c(0, 0)) +
  labs(x = "Projected to",
       y = "Modules from",
       fill = "Proportion of modules\nwith average p < 0.05") +
  theme_minimal() + 
  theme(axis.ticks = element_blank(),
        panel.grid = element_blank(),
        axis.text = element_text(color = "black"),
        axis.text.y = element_text(hjust = 0.5),
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5),
        panel.background = element_rect(fill="black"),
        panel.border = element_blank())
