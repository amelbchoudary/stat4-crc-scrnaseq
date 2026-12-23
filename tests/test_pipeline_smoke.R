# End-to-end smoke test on a small simulated dataset.
#
# This does NOT check any biology. It checks that the pipeline's Seurat-facing
# code runs: that pseudobulk profiles are built per mouse, that the DE
# identities line up, and that a planted difference comes out in the right
# direction.
#
# Skipped when Seurat or DESeq2 is not installed.
#   Rscript tests/test_pipeline_smoke.R

root <- getwd()
while (!file.exists(file.path(root, "config.yml"))) {
  if (dirname(root) == root) stop("run from inside the project directory")
  root <- dirname(root)
}
source(file.path(root, "R", "utils.R"))
source(file.path(root, "R", "de.R"))

ok <- function(label, expr) {
  if (!isTRUE(expr)) stop("FAILED: ", label, call. = FALSE)
  cat("  ok  ", label, "\n")
}

cat("test_pipeline_smoke.R\n")

have <- requireNamespace("Seurat", quietly = TRUE) &&
  requireNamespace("DESeq2", quietly = TRUE)
if (!have) {
  cat("  skipped: Seurat or DESeq2 not installed\n")
  quit(status = 0)
}

suppressPackageStartupMessages(library(Seurat))
set.seed(42)

# DESeq2 estimates dispersion by sharing information across genes, so a
# simulation with only a handful of genes cannot reach significance however
# large the planted difference is. 800 is enough for the estimate to behave;
# with 60, the planted genes come back at raw p ~ 0.17.
n_genes <- 800
n_cells_per_mouse <- 40
mice <- data.frame(
  Sample_Tag = c("S1", "S2", "S3", "S4", "S5", "S6"),
  Genotype = c("WT", "WT", "WT", "KO", "KO", "KO"),
  stringsAsFactors = FALSE
)

genes <- sprintf("Gene%02d", seq_len(n_genes))
cells <- list()
meta <- list()

for (i in seq_len(nrow(mice))) {
  tag <- mice$Sample_Tag[i]
  geno <- mice$Genotype[i]
  ids <- paste0(tag, "_cell", seq_len(n_cells_per_mouse))

  counts <- matrix(rpois(n_genes * n_cells_per_mouse, lambda = 20),
                   nrow = n_genes, dimnames = list(genes, ids))
  # Gene01 is strongly higher in KO, Gene02 strongly lower. Everything else
  # is noise.
  if (geno == "KO") {
    counts["Gene01", ] <- rpois(n_cells_per_mouse, lambda = 120)
    counts["Gene02", ] <- rpois(n_cells_per_mouse, lambda = 3)
  } else {
    counts["Gene01", ] <- rpois(n_cells_per_mouse, lambda = 4)
    counts["Gene02", ] <- rpois(n_cells_per_mouse, lambda = 110)
  }

  cells[[i]] <- counts
  # Two clusters, so the per-cluster loop is exercised.
  meta[[i]] <- data.frame(
    row.names = ids,
    Sample_Tag = tag,
    Genotype = geno,
    cluster = rep(c("Alpha_neu", "Beta_neu"), length.out = n_cells_per_mouse),
    stringsAsFactors = FALSE
  )
}

counts <- do.call(cbind, cells)
meta <- do.call(rbind, meta)
obj <- CreateSeuratObject(counts = counts, meta.data = meta)
obj <- NormalizeData(obj, verbose = FALSE)
obj$celltype_genotype <- celltype_genotype(obj$cluster, obj$Genotype)

ok("the simulated object has the expected size",
   ncol(obj) == 6 * n_cells_per_mouse && nrow(obj) == n_genes)

# --- pseudobulk -------------------------------------------------------------
pseudo <- make_pseudobulk(obj)

# Six mice x two clusters.
ok("one pseudobulk profile per mouse per cluster", ncol(pseudo) == 12)
ok("the pseudobulk identity survives Seurat's renaming",
   all(sort(unique(pseudo$celltype_genotype)) ==
         sort(c("Alpha_neu__KO", "Alpha_neu__WT", "Beta_neu__KO", "Beta_neu__WT"))))
ok("three mice per identity", all(table(pseudo$celltype_genotype) == 3))

# --- DE ---------------------------------------------------------------------
cfg <- load_config()
de <- de_all_clusters(obj, pseudo, c("Alpha_neu", "Beta_neu"), cfg)

ok("both clusters are tested", length(unique(de$cluster)) == 2)
ok("the result carries both tests",
   all(c("avg_log2FC_sc", "avg_log2FC_bulk",
         "p_val_adj_sc", "p_val_adj_bulk", "direction") %in% names(de)))

g1 <- de[de$gene == "Gene01" & de$cluster == "Alpha_neu", ]
g2 <- de[de$gene == "Gene02" & de$cluster == "Alpha_neu", ]

ok("the gene planted higher in KO is called 'up'", nrow(g1) == 1 && g1$direction == "up")
ok("the gene planted lower in KO is called 'down'", nrow(g2) == 1 && g2$direction == "down")
ok("the single-cell fold changes point the right way",
   g1$avg_log2FC_sc > 0 && g2$avg_log2FC_sc < 0)
ok("the pseudobulk fold changes point the right way",
   g1$avg_log2FC_bulk > 0 && g2$avg_log2FC_bulk < 0)

# Everything except the two planted genes is noise, and should stay uncalled.
called <- de[de$direction != "ns", ]
ok("the planted genes are called in both clusters", nrow(called) >= 4)
ok("only the planted genes are called",
   all(called$gene %in% c("Gene01", "Gene02")))
ok("noise genes are not called", mean(de$direction == "ns") > 0.98)

# --- summary ----------------------------------------------------------------
s <- de_summary(de)
ok("the summary covers both clusters", nrow(s) == 2)
ok("each cluster has at least one gene in each direction",
   all(s$n_up >= 1) && all(s$n_down >= 1))

# A cluster too small to test is skipped, not fatal.
tiny <- suppressWarnings(de_one_cluster(obj, pseudo, "Nonexistent_neu", cfg))
ok("an absent cluster returns NULL instead of failing", is.null(tiny))

cat("test_pipeline_smoke.R: all passed\n")
