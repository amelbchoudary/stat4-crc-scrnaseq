# Differential expression, KO vs WT, within each cluster.
#
# Two tests per cluster:
#   1. single-cell: Wilcoxon over cells (Seurat default)
#   2. pseudobulk:  DESeq2 over per-mouse summed counts
#
# A gene is reported as changed only if it passes both. The single-cell test
# treats cells as replicates and so is anti-conservative; the pseudobulk test
# respects the six mice but has little power. Requiring both is a compromise,
# and it is the reason the gene lists are short.
#
# Direction is fixed: ident.1 = KO, ident.2 = WT, so a positive log2 fold
# change always means higher in KO.

#' Classify merged single-cell + pseudobulk results into up / down / ns.
#'
#' Pure function over a data frame -- no Seurat object needed, so it is
#' directly testable. Two fixes over the earlier version (NOTES.md):
#'   - "down" requires log2FC < -threshold, not < +threshold
#'   - significance uses adjusted p-values, not raw ones
#'
#' NA in any input column means the gene is not called in either direction.
classify_de <- function(df, logfc_threshold = 0.25, padj_threshold = 0.05) {
  required <- c("avg_log2FC_sc", "p_val_adj_sc", "avg_log2FC_bulk", "p_val_adj_bulk")
  missing <- setdiff(required, names(df))
  if (length(missing)) stop("missing column(s): ", paste(missing, collapse = ", "))
  stopifnot(logfc_threshold >= 0, padj_threshold > 0, padj_threshold <= 1)

  # `%in% TRUE` turns NA into FALSE, so a gene missing from either test is
  # never called significant.
  significant <- (df$p_val_adj_sc < padj_threshold) %in% TRUE &
    (df$p_val_adj_bulk < padj_threshold) %in% TRUE

  up <- significant &
    (df$avg_log2FC_sc > logfc_threshold) %in% TRUE &
    (df$avg_log2FC_bulk > logfc_threshold) %in% TRUE

  down <- significant &
    (df$avg_log2FC_sc < -logfc_threshold) %in% TRUE &
    (df$avg_log2FC_bulk < -logfc_threshold) %in% TRUE

  df$direction <- ifelse(up, "up", ifelse(down, "down", "ns"))
  df
}

#' Build the per-mouse pseudobulk object used by the DESeq2 arm.
#'
#' Counts are summed within mouse x cluster, giving one profile per mouse per
#' cluster -- the biological replicates DESeq2 expects.
make_pseudobulk <- function(object, cluster_col = "cluster",
                            sample_col = "Sample_Tag",
                            genotype_col = "Genotype",
                            assay = "RNA") {
  original_clusters <- unique(as.character(object[[cluster_col, drop = TRUE]]))
  original_genotypes <- unique(as.character(object[[genotype_col, drop = TRUE]]))

  pseudo <- Seurat::AggregateExpression(
    object,
    assays = assay,
    return.seurat = TRUE,
    group.by = c(genotype_col, sample_col, cluster_col)
  )

  # Seurat rewrites punctuation in group labels -- "Ifit3_neu" comes back as
  # "Ifit3-neu", in the metadata values too -- so the labels are mapped back
  # to the originals before the DE identity is built. Without this the
  # identities asked for below simply do not exist, and the comparison either
  # errors or silently tests the wrong thing (NOTES.md).
  pseudo$cluster <- restore_labels(pseudo[[cluster_col, drop = TRUE]], original_clusters)
  pseudo$Genotype <- restore_labels(pseudo[[genotype_col, drop = TRUE]], original_genotypes)
  pseudo$celltype_genotype <- celltype_genotype(pseudo$cluster, pseudo$Genotype)
  pseudo
}

#' Single-cell + pseudobulk DE for one cluster.
#'
#' Returns NULL (with a warning) when the cluster is missing from either
#' object, or has too few cells or mice to test, so that one thin cluster
#' does not abort a whole run.
de_one_cluster <- function(object, pseudo, cluster, cfg,
                           min_cells = 3, min_mice_per_group = 2) {
  ident_1 <- celltype_genotype(cluster, cfg$de$ident_1)
  ident_2 <- celltype_genotype(cluster, cfg$de$ident_2)

  cell_ids <- object$celltype_genotype
  n1 <- sum(cell_ids == ident_1); n2 <- sum(cell_ids == ident_2)
  if (n1 < min_cells || n2 < min_cells) {
    warning("skipping '", cluster, "': ", n1, " vs ", n2,
            " cells (need >= ", min_cells, ")", call. = FALSE)
    return(NULL)
  }

  bulk_ids <- pseudo$celltype_genotype
  m1 <- sum(bulk_ids == ident_1); m2 <- sum(bulk_ids == ident_2)
  if (m1 < min_mice_per_group || m2 < min_mice_per_group) {
    warning("skipping '", cluster, "': ", m1, " vs ", m2,
            " mice in pseudobulk (need >= ", min_mice_per_group, ")", call. = FALSE)
    return(NULL)
  }

  msg("  ", cluster, ": ", n1, "/", n2, " cells, ", m1, "/", m2, " mice")

  # logfc.threshold = 0 and min.pct = 0 keep every gene in the table, so that
  # thresholds are applied once, here, from the config -- not twice with
  # different values.
  sc <- Seurat::FindMarkers(object, ident.1 = ident_1, ident.2 = ident_2,
                            group.by = "celltype_genotype",
                            logfc.threshold = 0, min.pct = 0, verbose = FALSE)
  bulk <- Seurat::FindMarkers(pseudo, ident.1 = ident_1, ident.2 = ident_2,
                              group.by = "celltype_genotype",
                              test.use = "DESeq2",
                              logfc.threshold = 0, min.pct = 0, verbose = FALSE)

  sc$gene <- rownames(sc); bulk$gene <- rownames(bulk)
  names(sc) <- sub("$", "_sc", names(sc)); names(sc)[names(sc) == "gene_sc"] <- "gene"
  names(bulk) <- sub("$", "_bulk", names(bulk)); names(bulk)[names(bulk) == "gene_bulk"] <- "gene"

  merged <- merge(sc, bulk, by = "gene")
  if (nrow(merged) == 0) {
    warning("no shared genes for '", cluster, "'", call. = FALSE)
    return(NULL)
  }

  merged <- classify_de(merged,
                        logfc_threshold = cfg$de$logfc_threshold,
                        padj_threshold = cfg$de$padj_threshold)
  merged$cluster <- cluster
  merged[order(merged$p_val_adj_bulk, merged$p_val_adj_sc), ]
}

#' Run `de_one_cluster` over several clusters and stack the results.
de_all_clusters <- function(object, pseudo, clusters, cfg, ...) {
  results <- lapply(clusters, function(cl) de_one_cluster(object, pseudo, cl, cfg, ...))
  names(results) <- clusters
  results <- Filter(Negate(is.null), results)
  if (length(results) == 0) {
    stop("no cluster produced a result -- check cluster names and cell counts")
  }
  do.call(rbind, results)
}

#' Count up / down genes per cluster.
de_summary <- function(de_df) {
  stopifnot(all(c("cluster", "direction") %in% names(de_df)))
  tab <- as.data.frame(table(cluster = de_df$cluster, direction = de_df$direction),
                       stringsAsFactors = FALSE)
  wide <- stats::reshape(tab, direction = "wide", idvar = "cluster",
                         timevar = "direction", v.names = "Freq")
  names(wide) <- sub("^Freq\\.", "n_", names(wide))
  for (col in c("n_up", "n_down", "n_ns")) {
    if (!col %in% names(wide)) wide[[col]] <- 0L
    wide[[col]][is.na(wide[[col]])] <- 0L
  }
  wide <- wide[order(-(wide$n_up + wide$n_down)), c("cluster", "n_up", "n_down", "n_ns")]
  rownames(wide) <- NULL
  wide
}
