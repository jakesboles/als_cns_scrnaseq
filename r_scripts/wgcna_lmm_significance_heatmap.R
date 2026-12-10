# Downstream of wgcna_consensus_analysis.R: turns its already-saved
# lmer_joint_tests.csv (module x term omnibus tests from the
# active_col ~ group * tissue + (1|id/orig.ident) fit) into a
# significance heatmap (module x model term, fill = partial eta-squared,
# asterisks = BH-adjusted significance), the WGCNA analog of
# als_cns_visium's c2l_lmm_significance_heatmap.R -- ported from that
# repo's wgcna_lmm_significance_heatmap.R almost verbatim, parameterized
# by `cell` since this repo's consensus WGCNA runs one cell type per
# results/wgcna_consensus/<cell>/ subdirectory rather than one combined
# run. eta_sq_partial is only meaningful because wgcna_consensus_analysis.R
# fits with lmerTest::lmer() + emm_options(lmerTest.limit = Inf) (real
# Satterthwaite df2, not asymptotic df2 = Inf -- see that script's
# header). No SLURM job -- plotting-only, reads already-saved output.

suppressMessages({
  library(tidyverse)
  library(ggplot2)
})

setwd("/projects/b1169/boles/als_cns_scrnaseq")

cell <- "Microglia" # change to any cell type with a results/wgcna_consensus/<cell>/ folder

results_dir <- paste0("results/wgcna_consensus/", cell, "/")

# Matches c2l_lmm_significance_heatmap.R's/figure2_wgcna_supp.R's own
# established asterisk convention elsewhere in this project.
sig_label <- function(p_adj){
  case_when(p_adj < 0.001 ~ "***",
           p_adj < 0.01 ~ "**",
           p_adj < 0.05 ~ "*",
           .default = "")
}

annotate_joint_tests <- function(df, group_vars){
  df %>%
    mutate(eta_sq_partial = (df1 * F.ratio) / (df1 * F.ratio + df2),
           neg_log10_p = -pf(F.ratio, df1, df2, lower.tail = FALSE, log.p = TRUE) / log(10)) %>%
    group_by(across(all_of(group_vars))) %>%
    mutate(p_adj = p.adjust(p.value, method = "BH")) %>%
    ungroup() %>%
    mutate(sig = sig_label(p_adj))
}

# WGCNA module expression ~ group * tissue ----------------------------------

module_jt <- read.csv(paste0(results_dir, "lmer_joint_tests.csv")) %>%
  annotate_joint_tests(group_vars = "term")

# Modules ordered by their most significant term (smallest p_adj on top) --
# same ordering convention figure2_wgcna_supp.R uses for ranking modules
# by strength of signal.
module_order <- module_jt %>%
  group_by(module) %>%
  summarise(min_p = min(p_adj), .groups = "drop") %>%
  arrange(min_p) %>%
  pull(module)

term_order <- unique(module_jt$term)

p_module <- module_jt %>%
  mutate(module = factor(module, levels = module_order),
        term = factor(term, levels = term_order)) %>%
  ggplot(aes(x = term, y = module)) +
  geom_tile(aes(fill = eta_sq_partial), color = "black", linewidth = 0.2) +
  geom_text(aes(label = sig), size = 6 / .pt, vjust = 0.75) +
  scale_fill_gradient(low = "white", high = "firebrick", limits = c(0, NA)) +
  scale_y_discrete(limits = rev) +
  labs(x = NULL, y = NULL, fill = "Partial η²",
      title = paste0(cell, " module expression ~ group * tissue")) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
       panel.grid = element_blank(),
       plot.caption = element_text(size = 7))

ggsave(p_module,
      filename = paste0(results_dir, "lmer_significance_heatmap.png"),
      units = "in", dpi = 300,
      height = 0.25 * length(module_order) + 1.5,
      width = 0.6 * length(term_order) + 2.5)

message("Done")
