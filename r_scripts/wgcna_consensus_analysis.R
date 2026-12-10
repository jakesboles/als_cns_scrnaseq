# Linear mixed-model statistics (group x tissue, Satterthwaite df via
# lmerTest) and gene set overrepresentation analysis (ORA) on one cell
# type's consensus hdWGCNA module scores/modules (wgcna_consensus_cns.R
# output). Switched from plain lme4::lmer() to lmerTest::lmer() (plus
# emm_options(lmerTest.limit = Inf), see below) so joint_tests()'s
# omnibus p-values come from real Satterthwaite df instead of silently
# falling back to an asymptotic (df2 = Inf) approximation -- the same
# fix als_cns_visium's c2l_downstream_analysis.R already uses for the
# same per-observation-count issue. Runs as a SLURM job array (see
# jobs/wgcna_consensus_analysis.sh), one task per cell type in `cells`
# (matching wgcna_consensus_cns.R's own targets).

suppressMessages({
  library(tidyverse)
  library(lme4)
  library(lmerTest)
  library(emmeans)
  library(multcomp)
  library(msigdbr)
  library(clusterProfiler)
})

message2 <- function(text){
  v1 <- paste(rep("~", 15),
              collapse = "")
  message(paste0(v1, text, v1))
}

project_root <- "/projects/b1169/boles/als_cns_scrnaseq"
setwd(project_root)

# Fit with lmerTest::lmer() (below), not plain lme4::lmer() -- with
# thousands of cells per module, emmeans::joint_tests() had no
# Satterthwaite df to draw on from a plain lme4 fit, so it fell back to
# asymptotic (Wald) inference (df2 = Inf for every term). lmerTest::
# lmer() attaches a real Satterthwaite approximation that emmeans picks
# up automatically. Separately, emmeans::emm_basis.merMod() also
# hard-caps Satterthwaite at emm_options()$lmerTest.limit (default 3000
# observations) regardless of which lmer() built the fit, silently
# falling back to df2 = Inf above that -- raising it here is what
# actually makes the lmerTest switch take effect for a cell type with
# more than 3000 cells (plausible for a population like Microglia,
# pooled across brain + spinal cord). See als_cns_visium's
# c2l_downstream_analysis.R, which diagnosed this directly against
# emmeans's own source.
emm_options(lmerTest.limit = Inf)

# Figure out which cell type this task handles --------------------------

cells <- c("Microglia", "Oligodendrocyte", "Astrocyte")

task_id <- Sys.getenv("SLURM_ARRAY_TASK_ID")
if (task_id == ""){
  stop("SLURM_ARRAY_TASK_ID is not set -- this script is meant to run as a ",
       "SLURM job array (see jobs/wgcna_consensus_analysis.sh), one task ",
       "per cell type in `cells`, not as a standalone Rscript call.")
}
task_id <- as.integer(task_id)

if (task_id < 1 | task_id > length(cells)){
  stop(paste0("SLURM_ARRAY_TASK_ID (", task_id, ") is out of range for ",
              length(cells), " cell types -- check the --array range in ",
              "jobs/wgcna_consensus_analysis.sh."))
}

cell <- cells[task_id]

message2(paste0("Processing ", cell, ", task ", task_id, "/", length(cells)))

# Shares wgcna_consensus_cns.R's own results_dir, no folder of its own --
# matches als_cns_visium's downstream-analysis-script convention.
results_dir <- paste0("results/wgcna_consensus/", cell, "/")

# Mixed model of module expression by group, per tissue --------------------

message2("Reading in module UCell scores")

scores <- read.csv(paste0(results_dir, "module_scores_ucell.csv"))

scores <- scores %>%
  mutate(id = str_split_i(orig.ident, "_", i = 1),
         group = factor(group, levels = c("Control", "sALS", "C9orf72")),
         tissue = factor(tissue, levels = c("Motor cortex", "Cervical spinal cord")))

cols <- colnames(scores)[str_detect(colnames(scores), "UCell_kNN")]
color <- str_remove_all(cols, "_UCell_kNN")

fit <- vector("list", length(cols))
emm <- vector("list", length(cols))
stats <- vector("list", length(cols))
joint_tests_list <- vector("list", length(cols))
names(fit) <- names(emm) <- names(stats) <- names(joint_tests_list) <- color

for (i in seq_along(cols)){

  message2(color[i])

  df <- scores %>%
    dplyr::rename(active_col = all_of(cols[i]))

  # One module failing to converge (or erroring outright, e.g. a module
  # with near-constant scores in some tissue) shouldn't kill every other
  # module's fit.
  tryCatch({

    fit[[i]] <- lmerTest::lmer(active_col ~ group * tissue + (1|id/orig.ident),
                               data = df)

    suppressMessages({
      jt <- joint_tests(fit[[i]])
      print(jt)

      emm[[i]] <- emmeans(fit[[i]], pairwise ~ group | tissue)
    })

    joint_tests_list[[i]] <- as.data.frame(jt) %>%
      dplyr::rename(term = `model term`) %>%
      mutate(module = color[i])

    stats[[i]] <- multcomp::cld(emm[[i]], Letters = letters) %>%
      mutate(.group = str_remove_all(.group, " ")) %>%
      mutate(module = color[i])

  }, error = function(e){
    message2(paste0("Skipping ", color[i], " -- lmer/emmeans failed: ",
                    conditionMessage(e)))
  })

}

message2("Saving model objects and comparison/joint-test tables")

saveRDS(fit,
        file = paste0(results_dir, "lmer_fits.rds"))
saveRDS(emm,
        file = paste0(results_dir, "lmer_emm.rds"))

stats_df <- list_rbind(compact(stats))
write.csv(stats_df,
          file = paste0(results_dir, "lmer_group_comparisons.csv"),
          row.names = F)

joint_tests_df <- list_rbind(compact(joint_tests_list))
write.csv(joint_tests_df,
          file = paste0(results_dir, "lmer_joint_tests.csv"),
          row.names = F)

message2("Plotting module expression by group and tissue")

p <- stats_df %>%
  ggplot(aes(x = tissue,
             y = emmean)) +
  geom_crossbar(aes(ymin = asymp.LCL,
                    ymax = asymp.UCL,
                    fill = group),
                position = position_dodge(width = 1)) +
  geom_text(aes(label = .group,
                y = (asymp.UCL + emmean) / 2,
                group = group),
            position = position_dodge(width = 1)) +
  scale_fill_manual(values = c("dodgerblue1", "magenta1", "chartreuse1")) +
  facet_wrap(. ~ module,
             scales = "free_y") +
  theme_bw() +
  theme(axis.title.x = element_blank(),
        axis.text = element_text(color = "black"),
        legend.position = "none",
        plot.title = element_text(hjust = 0.5),
        strip.text = element_text(color = "white", face = "bold"),
        strip.background = element_rect(fill = "black"))
ggsave(p,
       filename = paste0(results_dir, "lmer_stats_overview.png"),
       units = "in", dpi = 600,
       height = length(cols) * .7,
       width = length(cols) * .7)

# Gene set overrepresentation analysis on module membership -----------------
# ORA (clusterProfiler::enricher() on each module's discrete gene list),
# not GSEA -- this project's deseq2_gsea.R is the genuinely rank-based
# GSEA script, so these outputs are named "_ora", not "_gsea" (matches
# als_cns_visium's wgcna_consensus_analysis.R naming for the same reason).

message2("Loading MSigDB gene sets")

m_t2g <- msigdbr(species = "Homo sapiens",
                 category = "C2")
m_t2g <- m_t2g %>%
  filter(gs_subcollection %in% c("CP:BIOCARTA", "CP:KEGG_LEGACY", "CP:REACTOME", "CP:WIKIPATHWAYS", "CP:PID")) %>%
  dplyr::select(c(gs_name, gene_symbol))

go_t2g <- msigdbr(species = "Homo sapiens",
                  category = "C5")
go_t2g <- go_t2g %>%
  dplyr::select(c(gs_name, gene_symbol))

t2g <- rbind(go_t2g, m_t2g)

message2("Reading in modules")

modules <- read.csv(paste0(results_dir, "modules.csv"))

background <- modules$gene_name %>% unique()

module_names <- unique(modules$module)
module_names <- module_names[module_names != "grey"]

for (j in seq_along(module_names)){

  message2(paste0(str_to_title(module_names[j]), " module"))

  genes <- modules %>%
    filter(module == module_names[j]) %>%
    pull(gene_name)

  # A module could plausibly fail enricher() outright (e.g. too few genes
  # after intersecting with the term database) -- logged and skipped
  # rather than killing every other module's enrichment test.
  tryCatch({

    em <- enricher(genes,
                   TERM2GENE = t2g,
                   universe = background)

    write.csv(as.data.frame(em@result),
              file = paste0(results_dir, module_names[j], "_ora.csv"))

    if (nrow(em@result) > 0 && min(em@result$p.adjust) < 0.05){
      p <- dotplot(em,
                   showCategory = 20,
                   x = "FoldEnrichment",
                   color = "p.adjust",
                   size = "GeneRatio")
      ggsave(p,
             filename = paste0(results_dir, module_names[j], "_ora.png"),
             units = "in", dpi = 600,
             height = 10, width = 8)
    }

  }, error = function(e){
    message2(paste0("Skipping ", module_names[j], " -- enricher() failed: ",
                    conditionMessage(e)))
  })
}

message2("Done")
