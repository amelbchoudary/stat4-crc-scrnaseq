# GO over-representation of the up- and down-regulated genes of a cluster.
#
# Two choices that matter:
#   - The universe is every gene tested in that cluster, not every gene in the
#     annotation. Without it, enrichment partly reflects which genes were
#     detectable in the data at all.
#   - Plot titles come from the cluster name that was passed in, so a figure
#     cannot end up labelled with another cluster's name (NOTES.md).

#' Compare GO terms of the up and down gene sets of one cluster.
#'
#' @param de_df Output of `de_one_cluster` / `de_all_clusters`.
#' @param cluster Cluster to analyse; must be present in `de_df$cluster`.
#' @return A `compareClusterResult`, or NULL if neither direction has genes.
go_compare_up_down <- function(de_df, cluster, cfg, orgdb = NULL) {
  stopifnot(all(c("gene", "cluster", "direction") %in% names(de_df)))
  if (is.null(orgdb)) orgdb <- org.Mm.eg.db::org.Mm.eg.db

  sub <- de_df[de_df$cluster == cluster, ]
  if (nrow(sub) == 0) stop("no rows for cluster: ", cluster)

  gene_sets <- list(
    UP = unique(sub$gene[sub$direction == "up"]),
    DOWN = unique(sub$gene[sub$direction == "down"])
  )
  gene_sets <- gene_sets[lengths(gene_sets) > 0]
  if (length(gene_sets) == 0) {
    warning("no up or down genes for '", cluster, "'", call. = FALSE)
    return(NULL)
  }

  # Every gene tested in this cluster.
  universe <- unique(sub$gene)

  result <- clusterProfiler::compareCluster(
    geneClusters = gene_sets,
    fun = "enrichGO",
    OrgDb = orgdb,
    keyType = "SYMBOL",
    ont = cfg$go$ontology,
    pAdjustMethod = "BH",
    pvalueCutoff = cfg$go$padj_threshold,
    minGSSize = cfg$go$min_gs_size,
    maxGSSize = cfg$go$max_gs_size,
    universe = universe
  )

  if (is.null(result) || nrow(as.data.frame(result)) == 0) {
    warning("no enriched GO terms for '", cluster, "'", call. = FALSE)
    return(NULL)
  }
  result
}

#' Dot plot of a GO comparison, titled with the cluster it came from.
go_dotplot <- function(go_result, cluster, show_category = 7) {
  stopifnot(!is.null(go_result))
  enrichplot::dotplot(go_result, showCategory = show_category) +
    ggplot2::ggtitle(paste0("GO biological process: ", cluster)) +
    ggplot2::labs(x = "Differentially expressed genes (KO vs WT)") +
    ggplot2::theme(
      axis.text = ggplot2::element_text(size = 9),
      plot.title = ggplot2::element_text(size = 12)
    )
}
