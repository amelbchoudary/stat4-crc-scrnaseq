#!/usr/bin/env Rscript
# Step 1: load, filter, normalise, integrate, cluster.
#
# In:  data/raw/Scium-CD45-v1_Seurat.rds  (see README, "Data")
# Out: results/objects/01_clustered.rds
#      results/figures/01_qc_*.png, 01_umap_clusters.png

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
})
# Find the project root (the directory holding config.yml) from wherever this
# was run, then load the shared code.
root <- getwd()
while (!file.exists(file.path(root, "config.yml"))) {
  if (dirname(root) == root) stop("run this from inside the project directory")
  root <- dirname(root)
}
source(file.path(root, "R", "utils.R"))

cfg <- load_config()
set.seed(cfg$seed)

input <- proj_path(cfg$data$seurat_rds)
if (!file.exists(input)) {
  stop("input not found: ", input, "\n",
       "The raw object is not distributed with this repository; see README, 'Data'.")
}

msg("loading ", input)
obj <- readRDS(input)

# --- select the six mice -----------------------------------------------------
# Drop multiplets, undetermined droplets, and the tags not part of this
# experiment. Which tags belong to which genotype is config, not code.
keep_tags <- names(unlist(cfg$sample_tags))
msg("keeping sample tags: ", paste(keep_tags, collapse = ", "))

obj$Sample_Tag <- as.character(obj$Sample_Tag)
obj <- subset(obj, subset = Sample_Tag %in% keep_tags)
obj$Genotype <- label_genotypes(obj$Sample_Tag, cfg)

msg("cells after tag selection: ", ncol(obj))
print(table(obj$Genotype, obj$Sample_Tag))

# --- quality control ---------------------------------------------------------
mito <- grep(cfg$qc$mito_pattern, rownames(obj), value = TRUE)
msg("mitochondrial genes found: ", length(mito))
obj[["percent_mt"]] <- PercentageFeatureSet(obj, features = mito)

qc_before <- VlnPlot(obj, features = c("nFeature_RNA", "nCount_RNA", "percent_mt"),
                     ncol = 3, pt.size = 0)
save_figure(qc_before, proj_path("results/figures/01_qc_before.png"), width = 10, height = 4)

n_before <- ncol(obj)
obj <- subset(
  obj,
  subset = percent_mt <= cfg$qc$max_percent_mt &
    nFeature_RNA >= cfg$qc$min_features &
    nFeature_RNA <= cfg$qc$max_features
)
msg("cells: ", n_before, " -> ", ncol(obj), " after QC")

qc_after <- VlnPlot(obj, features = c("nFeature_RNA", "nCount_RNA", "percent_mt"),
                    ncol = 3, pt.size = 0)
save_figure(qc_after, proj_path("results/figures/01_qc_after.png"), width = 10, height = 4)

# --- normalise ---------------------------------------------------------------
# SCTransform runs on the FILTERED object. (The earlier version normalised the
# original unfiltered object, which discarded the QC step -- see NOTES.md.)
msg("SCTransform (regressing out percent_mt)")
obj <- SCTransform(obj, vars.to.regress = "percent_mt",
                   variable.features.n = cfg$clustering$n_variable_features,
                   verbose = FALSE)

# --- integrate and cluster ---------------------------------------------------
msg("PCA")
obj <- RunPCA(obj, npcs = cfg$clustering$n_pcs, verbose = FALSE)
save_figure(ElbowPlot(obj, ndims = cfg$clustering$n_pcs),
            proj_path("results/figures/01_elbow.png"), width = 6, height = 4)

msg("Harmony on '", cfg$clustering$batch_var, "'")
obj <- harmony::RunHarmony(obj, group.by.vars = cfg$clustering$batch_var,
                           assay.use = "SCT", verbose = FALSE)

dims <- seq_len(cfg$clustering$n_pcs)
obj <- RunUMAP(obj, reduction = "harmony", dims = dims, verbose = FALSE)
obj <- FindNeighbors(obj, reduction = "harmony", dims = dims, verbose = FALSE)
obj <- FindClusters(obj, resolution = cfg$clustering$resolution, verbose = FALSE)

msg("clusters found: ", nlevels(obj$seurat_clusters))
print(table(obj$seurat_clusters))

p <- (DimPlot(obj, reduction = "umap", label = TRUE) + ggtitle("Clusters") + NoLegend()) |
  (DimPlot(obj, reduction = "umap", group.by = "Genotype") + ggtitle("Genotype"))
save_figure(p, proj_path("results/figures/01_umap_clusters.png"), width = 12, height = 5)

out <- proj_path("results/objects/01_clustered.rds")
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
saveRDS(obj, out)
msg("wrote ", out)
write_session_info()
