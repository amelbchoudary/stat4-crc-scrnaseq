#!/usr/bin/env Rscript
# Step 4: KO vs WT differential expression within every cluster.
#
# Each cluster is tested twice -- once over cells, once over per-mouse
# pseudobulk profiles with DESeq2 -- and a gene is called changed only if it
# passes both. Direction is always KO vs WT, so positive log2FC = higher in KO.
#
# In:  results/objects/02_annotated.rds
# Out: results/tables/04_de_all_clusters.csv  (every gene, every cluster)
#      results/tables/04_de_significant.csv   (up/down only)
#      results/tables/04_de_summary.csv       (counts per cluster)
#      results/figures/04_de_counts.png

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
})

root <- getwd()
while (!file.exists(file.path(root, "config.yml"))) {
  if (dirname(root) == root) stop("run this from inside the project directory")
  root <- dirname(root)
}
source(file.path(root, "R", "utils.R"))
source(file.path(root, "R", "de.R"))

cfg <- load_config()
set.seed(cfg$seed)

obj <- readRDS(proj_path("results/objects/02_annotated.rds"))
DefaultAssay(obj) <- "RNA"

msg("building per-mouse pseudobulk profiles")
pseudo <- make_pseudobulk(obj, cluster_col = "cluster",
                          sample_col = "Sample_Tag", genotype_col = "Genotype")
msg("pseudobulk profiles: ", ncol(pseudo))

clusters <- sort(unique(obj$cluster))
msg("testing ", length(clusters), " clusters, ",
    cfg$de$ident_1, " vs ", cfg$de$ident_2)

de <- de_all_clusters(obj, pseudo, clusters, cfg)
save_table(de, proj_path("results/tables/04_de_all_clusters.csv"))

sig <- de[de$direction != "ns", ]
save_table(sig, proj_path("results/tables/04_de_significant.csv"))

summary_tab <- de_summary(de)
save_table(summary_tab, proj_path("results/tables/04_de_summary.csv"))
print(summary_tab)

# Counts per cluster, up and down side by side.
plot_df <- rbind(
  data.frame(cluster = summary_tab$cluster, direction = "up",
             n = summary_tab$n_up),
  data.frame(cluster = summary_tab$cluster, direction = "down",
             n = summary_tab$n_down)
)
plot_df$cluster <- factor(plot_df$cluster,
                          levels = summary_tab$cluster[order(summary_tab$n_up + summary_tab$n_down)])

p <- ggplot(plot_df, aes(x = n, y = cluster, fill = direction)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  scale_fill_manual(values = c(up = "#1f4e79", down = "#5aa9e6"),
                    labels = c(up = "higher in KO", down = "lower in KO")) +
  labs(title = "Genes changed between STAT4 KO and WT, by cluster",
       subtitle = sprintf("Significant in both the single-cell and pseudobulk tests (|log2FC| > %s, BH p < %s)",
                          cfg$de$logfc_threshold, cfg$de$padj_threshold),
       x = "Number of genes", y = NULL, fill = NULL) +
  theme_minimal() +
  theme(legend.position = "top")
save_figure(p, proj_path("results/figures/04_de_counts.png"), width = 9, height = 7)
