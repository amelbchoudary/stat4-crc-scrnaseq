#!/usr/bin/env Rscript
# Step 5: GO biological process enrichment of the genes from step 4.
#
# Up and down genes of a cluster are compared side by side. The universe is
# every gene tested in that cluster, so enrichment is not driven by which
# genes were detectable at all.
#
# In:  results/tables/04_de_all_clusters.csv
# Out: results/tables/05_go_<cluster>.csv
#      results/figures/05_go_<cluster>.png

suppressPackageStartupMessages({
  library(ggplot2)
  library(clusterProfiler)
  library(enrichplot)
  library(org.Mm.eg.db)
})

root <- getwd()
while (!file.exists(file.path(root, "config.yml"))) {
  if (dirname(root) == root) stop("run this from inside the project directory")
  root <- dirname(root)
}
source(file.path(root, "R", "utils.R"))
source(file.path(root, "R", "go.R"))

cfg <- load_config()
set.seed(cfg$seed)

de <- utils::read.csv(proj_path("results/tables/04_de_all_clusters.csv"),
                      stringsAsFactors = FALSE)

# Default to the six neutrophil states; pass cluster names as arguments to
# override, e.g. Rscript scripts/05_go.R NK ILC1
args <- commandArgs(trailingOnly = TRUE)
clusters <- if (length(args) > 0) args else unlist(cfg$annotation$neutrophil_clusters)

unknown <- setdiff(clusters, unique(de$cluster))
if (length(unknown)) stop("not in the DE table: ", paste(unknown, collapse = ", "))

for (cl in clusters) {
  msg("GO: ", cl)
  res <- go_compare_up_down(de, cl, cfg)
  if (is.null(res)) next

  safe <- make.names(cl)
  save_table(as.data.frame(res), proj_path(paste0("results/tables/05_go_", safe, ".csv")))
  # Title comes from `cl`, so a figure cannot carry another cluster's name.
  save_figure(go_dotplot(res, cl),
              proj_path(paste0("results/figures/05_go_", safe, ".png")),
              width = 9, height = 7)
}
