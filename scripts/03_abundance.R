#!/usr/bin/env Rscript
# Step 3: does the proportion of each cluster differ between WT and KO?
#
# Three mice per genotype, so each cluster is a 3-vs-3 comparison. The test
# has very little power; it can show that an effect is large, not that one is
# absent.
#
# In:  results/objects/02_annotated.rds
# Out: results/tables/03_cluster_proportions.csv, 03_abundance_tests.csv
#      results/figures/03_cluster_proportions.png

suppressPackageStartupMessages({
  library(ggplot2)
})

root <- getwd()
while (!file.exists(file.path(root, "config.yml"))) {
  if (dirname(root) == root) stop("run this from inside the project directory")
  root <- dirname(root)
}
source(file.path(root, "R", "utils.R"))
source(file.path(root, "R", "abundance.R"))

cfg <- load_config()
set.seed(cfg$seed)

obj <- readRDS(proj_path("results/objects/02_annotated.rds"))
md <- obj@meta.data

props <- cluster_proportions(md, cluster_col = "cluster",
                             sample_col = "Sample_Tag", genotype_col = "Genotype")
save_table(props, proj_path("results/tables/03_cluster_proportions.csv"))

# Each mouse's proportions must sum to 1.
sums <- tapply(props$proportion, props$sample, sum)
stopifnot(all(abs(sums - 1) < 1e-8))

tests <- test_abundance(props, group_1 = cfg$de$ident_1, group_2 = cfg$de$ident_2)
save_table(tests, proj_path("results/tables/03_abundance_tests.csv"))

msg("clusters with BH-adjusted p < 0.05: ", sum(tests$p_adj < 0.05, na.rm = TRUE),
    " of ", nrow(tests))
print(utils::head(tests, 10))

# One panel per cluster: three points per genotype, one per mouse.
props$genotype <- factor(props$genotype, levels = c(cfg$de$ident_2, cfg$de$ident_1))
p <- ggplot(props, aes(x = genotype, y = proportion, fill = genotype)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6) +
  geom_point(size = 1.6, position = position_jitter(width = 0.12, height = 0)) +
  facet_wrap(~cluster, scales = "free_y") +
  scale_fill_manual(values = c("#00AFBB", "#E7B800")) +
  labs(title = "Cluster proportions per mouse",
       subtitle = "One point per mouse (n = 3 per genotype)",
       x = NULL, y = "Proportion of cells in that mouse") +
  theme_minimal() +
  theme(legend.position = "none")
save_figure(p, proj_path("results/figures/03_cluster_proportions.png"), width = 11, height = 8)

# --- module scores, if present ----------------------------------------------
# Written by an optional AddModuleScore step; skipped when absent.
score_cols <- grep("^score_", names(md), value = TRUE)
if (length(score_cols) > 0) {
  msg("module scores found: ", paste(score_cols, collapse = ", "))
  neutrophils <- unlist(cfg$annotation$neutrophil_clusters)
  md_neu <- md[md$cluster %in% neutrophils, ]

  long <- module_scores_by_mouse(md_neu, score_cols, cluster_col = "cluster",
                                 sample_col = "Sample_Tag", genotype_col = "Genotype")
  save_table(long, proj_path("results/tables/03_module_scores_by_mouse.csv"))

  anova_rows <- lapply(unique(long$module), function(m) {
    res <- anova_module_by_cluster(long, m)
    save_table(res$tukey,
               proj_path(paste0("results/tables/03_tukey_", make.names(m), ".csv")))
    data.frame(module = m, n_observations = res$n_observations,
               f_value = res$f_value, p_value = res$p_value)
  })
  anova_tab <- do.call(rbind, anova_rows)
  anova_tab$p_adj <- stats::p.adjust(anova_tab$p_value, method = "BH")
  save_table(anova_tab, proj_path("results/tables/03_module_anova.csv"))
} else {
  msg("no module score columns; skipping the module ANOVA")
}
