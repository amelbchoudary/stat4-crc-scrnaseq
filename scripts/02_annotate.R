#!/usr/bin/env Rscript
# Step 2: name the clusters.
#
# Two independent sources of evidence:
#   - conserved markers per cluster (what each cluster expresses)
#   - SingleR against the ImmGen reference (what a reference calls each cell)
# The final labels are the manual ones in config.yml; SingleR is kept as a
# check on them, not as the answer.
#
# In:  results/objects/01_clustered.rds
# Out: results/objects/02_annotated.rds
#      results/tables/02_conserved_markers.csv, 02_singler_vs_clusters.csv
#      results/figures/02_umap_annotated.png, 02_marker_dotplot.png

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
})

root <- getwd()
while (!file.exists(file.path(root, "config.yml"))) {
  if (dirname(root) == root) stop("run this from inside the project directory")
  root <- dirname(root)
}
source(file.path(root, "R", "utils.R"))

cfg <- load_config()
set.seed(cfg$seed)

obj <- readRDS(proj_path("results/objects/01_clustered.rds"))
msg("loaded ", ncol(obj), " cells in ", nlevels(obj$seurat_clusters), " clusters")

# --- conserved markers -------------------------------------------------------
# Markers that hold in both genotypes, so a cluster is not named after a
# difference between WT and KO.
DefaultAssay(obj) <- "RNA"
obj <- NormalizeData(obj, verbose = FALSE)

ids <- levels(obj$seurat_clusters)
markers <- lapply(ids, function(id) {
  m <- try(FindConservedMarkers(obj, ident.1 = id, grouping.var = "Genotype",
                                only.pos = TRUE, verbose = FALSE), silent = TRUE)
  if (inherits(m, "try-error") || nrow(m) == 0) {
    warning("no conserved markers for cluster ", id, call. = FALSE)
    return(NULL)
  }
  m$gene <- rownames(m)
  m$cluster_id <- id
  m
})
markers <- do.call(rbind, Filter(Negate(is.null), markers))

# Mean fold change across the two genotypes, used only for ranking.
fc_cols <- grep("_avg_log2FC$", names(markers), value = TRUE)
markers$avg_log2FC_mean <- rowMeans(markers[, fc_cols, drop = FALSE], na.rm = TRUE)
save_table(markers, proj_path("results/tables/02_conserved_markers.csv"))

top_markers <- markers %>%
  group_by(cluster_id) %>%
  slice_max(avg_log2FC_mean, n = 3, with_ties = FALSE) %>%
  ungroup()
save_table(as.data.frame(top_markers), proj_path("results/tables/02_top3_markers.csv"))

# --- SingleR cross-check -----------------------------------------------------
msg("SingleR against ImmGen")
singler_ok <- requireNamespace("SingleR", quietly = TRUE) &&
  requireNamespace("celldex", quietly = TRUE)
if (singler_ok) {
  ref <- celldex::ImmGenData()
  pred <- SingleR::SingleR(test = GetAssayData(obj, assay = "RNA", layer = "data"),
                           ref = ref, labels = ref$label.main)
  obj$singler_label <- pred$labels[match(colnames(obj), rownames(pred))]
  cross <- as.data.frame(table(singler = obj$singler_label,
                               cluster_id = obj$seurat_clusters))
  save_table(cross[cross$Freq > 0, ], proj_path("results/tables/02_singler_vs_clusters.csv"))
} else {
  warning("SingleR or celldex not installed; skipping the reference check", call. = FALSE)
}

# --- apply the manual labels -------------------------------------------------
# Looked up by cluster id, so the labels cannot be silently shifted by one if
# the cluster order ever changes (NOTES.md).
obj$cluster <- label_clusters(obj$seurat_clusters, cfg)
Idents(obj) <- "cluster"
obj$celltype_genotype <- celltype_genotype(obj$cluster, obj$Genotype)

msg("cells per label:")
print(table(obj$cluster))

p <- DimPlot(obj, reduction = "umap", label = TRUE, repel = TRUE, label.size = 3) +
  ggtitle("Annotated clusters") +
  theme(legend.position = "right")
save_figure(p, proj_path("results/figures/02_umap_annotated.png"), width = 9, height = 6)

marker_genes <- unique(top_markers$gene)
dp <- DotPlot(obj, features = marker_genes, assay = "RNA") +
  RotatedAxis() +
  ggtitle("Top conserved markers per cluster") +
  theme(axis.text.x = element_text(size = 7))
save_figure(dp, proj_path("results/figures/02_marker_dotplot.png"), width = 14, height = 6)

out <- proj_path("results/objects/02_annotated.rds")
saveRDS(obj, out)
msg("wrote ", out)
