# Differential abundance: does the proportion of each cluster differ between
# WT and KO mice?
#
# The unit of replication is the MOUSE, not the cell. Six mice, three per
# genotype, so each cluster gets a 3-vs-3 comparison.

#' Proportion of each cluster within each mouse.
#'
#' One row per mouse x cluster, including genuine zeros where a mouse has no
#' cells of a cluster. Proportions are within a mouse, so each mouse's
#' proportions sum to 1.
#'
#' Each mouse contributes a row to its own genotype only. (The earlier version
#' of this analysis built the table with a three-way `table()` over
#' cluster x mouse x genotype, which produces a zero cell for every mouse
#' under the genotype it does not belong to. Those zeros then entered the
#' t-tests as real observations -- see NOTES.md.)
#'
#' @param md Data frame of cell metadata, one row per cell.
#' @return Data frame: sample, genotype, cluster, n_cells, n_cells_sample,
#'   proportion.
cluster_proportions <- function(md,
                                cluster_col = "cluster",
                                sample_col = "Sample_Tag",
                                genotype_col = "Genotype") {
  stopifnot(is.data.frame(md), nrow(md) > 0)
  for (col in c(cluster_col, sample_col, genotype_col)) {
    if (!col %in% names(md)) stop("metadata has no column '", col, "'")
  }

  sample <- as.character(md[[sample_col]])
  cluster <- as.character(md[[cluster_col]])
  genotype <- as.character(md[[genotype_col]])

  # Each mouse must have exactly one genotype, or the design is misspecified.
  per_sample <- unique(data.frame(sample, genotype, stringsAsFactors = FALSE))
  dup <- per_sample$sample[duplicated(per_sample$sample)]
  if (length(dup)) {
    stop("sample(s) mapped to more than one genotype: ", paste(unique(dup), collapse = ", "))
  }

  samples <- sort(unique(sample))
  clusters <- sort(unique(cluster))

  # Every mouse x cluster combination, so absences are explicit zeros.
  grid <- expand.grid(sample = samples, cluster = clusters,
                      KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)

  counts <- as.data.frame(table(sample = sample, cluster = cluster),
                          stringsAsFactors = FALSE)
  names(counts)[names(counts) == "Freq"] <- "n_cells"

  out <- merge(grid, counts, by = c("sample", "cluster"), all.x = TRUE)
  out$n_cells[is.na(out$n_cells)] <- 0

  totals <- stats::aggregate(list(n_cells_sample = out$n_cells),
                             by = list(sample = out$sample), FUN = sum)
  out <- merge(out, totals, by = "sample")
  out <- merge(out, per_sample, by = "sample")

  out$proportion <- out$n_cells / out$n_cells_sample
  out <- out[order(out$cluster, out$genotype, out$sample), ]
  rownames(out) <- NULL
  out[, c("sample", "genotype", "cluster", "n_cells", "n_cells_sample", "proportion")]
}

#' Welch t-test per cluster on mouse-level proportions, with BH correction.
#'
#' Two-sided, unequal variances, and p-values adjusted across clusters. With
#' three mice per genotype this test has very little power: treat it as
#' descriptive, and read `mean_diff` alongside the p-value.
#'
#' @return Data frame, one row per cluster, ordered by adjusted p-value.
test_abundance <- function(prop_df, group_1 = "KO", group_2 = "WT") {
  stopifnot(is.data.frame(prop_df),
            all(c("cluster", "genotype", "proportion") %in% names(prop_df)))

  clusters <- sort(unique(prop_df$cluster))
  rows <- lapply(clusters, function(cl) {
    sub <- prop_df[prop_df$cluster == cl, ]
    x <- sub$proportion[sub$genotype == group_1]
    y <- sub$proportion[sub$genotype == group_2]

    # A t-test needs at least two values per side and some variation.
    testable <- length(x) >= 2 && length(y) >= 2 &&
      (stats::var(x) > 0 || stats::var(y) > 0)
    p <- if (testable) {
      stats::t.test(x, y, var.equal = FALSE)$p.value
    } else {
      NA_real_
    }

    data.frame(
      cluster = cl,
      n_1 = length(x), n_2 = length(y),
      mean_1 = mean(x), mean_2 = mean(y),
      mean_diff = mean(x) - mean(y),
      p_value = p,
      stringsAsFactors = FALSE
    )
  })

  out <- do.call(rbind, rows)
  names(out)[names(out) == "mean_1"] <- paste0("mean_", group_1)
  names(out)[names(out) == "mean_2"] <- paste0("mean_", group_2)
  names(out)[names(out) == "n_1"] <- paste0("n_", group_1)
  names(out)[names(out) == "n_2"] <- paste0("n_", group_2)
  out$p_adj <- stats::p.adjust(out$p_value, method = "BH")
  out <- out[order(out$p_adj, out$p_value), ]
  rownames(out) <- NULL
  out
}

#' Mean module score per mouse x cluster.
#'
#' Module scores are computed per cell, but cells within a mouse are not
#' independent. Averaging to one value per mouse x cluster before testing
#' keeps the replication at the level of the experiment. (Testing cells
#' directly gives p-values like 1e-300 that describe the number of cells
#' sequenced, not the strength of the effect -- see NOTES.md.)
module_scores_by_mouse <- function(md, score_cols,
                                   cluster_col = "cluster",
                                   sample_col = "Sample_Tag",
                                   genotype_col = "Genotype") {
  stopifnot(is.data.frame(md), length(score_cols) > 0)
  missing <- setdiff(score_cols, names(md))
  if (length(missing)) stop("no such module score column(s): ", paste(missing, collapse = ", "))

  keys <- list(sample = as.character(md[[sample_col]]),
               genotype = as.character(md[[genotype_col]]),
               cluster = as.character(md[[cluster_col]]))

  agg <- stats::aggregate(md[, score_cols, drop = FALSE], by = keys, FUN = mean)
  long <- stats::reshape(agg,
                         direction = "long",
                         varying = score_cols,
                         v.names = "score",
                         timevar = "module",
                         times = score_cols,
                         idvar = c("sample", "genotype", "cluster"))
  rownames(long) <- NULL
  long[order(long$module, long$cluster, long$sample), ]
}

#' One-way ANOVA of a module score across clusters, on mouse-level means.
#'
#' Returns the ANOVA table plus Tukey post-hoc comparisons for one module.
anova_module_by_cluster <- function(long_df, module_name) {
  sub <- long_df[long_df$module == module_name, ]
  if (nrow(sub) == 0) stop("no rows for module: ", module_name)
  sub$cluster <- factor(sub$cluster)
  if (nlevels(sub$cluster) < 2) stop("need at least two clusters for an ANOVA")

  fit <- stats::aov(score ~ cluster, data = sub)
  tab <- summary(fit)[[1]]
  tukey <- as.data.frame(stats::TukeyHSD(fit)$cluster)
  tukey$comparison <- rownames(tukey)
  rownames(tukey) <- NULL

  list(
    module = module_name,
    n_observations = nrow(sub),
    f_value = tab[["F value"]][1],
    p_value = tab[["Pr(>F)"]][1],
    aov = fit,
    tukey = tukey[, c("comparison", "diff", "lwr", "upr", "p adj")]
  )
}
