# Shared helpers: project paths, config, logging, and the metadata labels
# that several scripts need to build the same way.

#' Find the project root from any working directory.
#'
#' Walks up from `start` until it finds config.yml.
project_root <- function(start = getwd()) {
  d <- normalizePath(start, mustWork = TRUE)
  repeat {
    if (file.exists(file.path(d, "config.yml"))) return(d)
    parent <- dirname(d)
    if (identical(parent, d)) stop("config.yml not found above: ", start)
    d <- parent
  }
}

#' Path relative to the project root.
proj_path <- function(...) file.path(project_root(), ...)

#' Read config.yml.
load_config <- function(path = proj_path("config.yml")) {
  cfg <- yaml::read_yaml(path)
  stopifnot(is.list(cfg), !is.null(cfg$seed))
  cfg
}

#' Timestamped progress message to stderr.
msg <- function(...) {
  cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "", file = stderr())
}

#' Named character vector of cluster labels, keyed by cluster id.
#'
#' Keyed lookup, never positional: `labels[as.character(id)]`. An id with no
#' entry in the config returns NA rather than silently taking a neighbour's
#' label.
cluster_labels <- function(cfg) {
  labs <- unlist(cfg$annotation$labels)
  stats::setNames(as.character(labs), names(labs))
}

#' Map a vector of cluster ids to labels, erroring on any unknown id.
label_clusters <- function(ids, cfg) {
  labs <- cluster_labels(cfg)
  out <- unname(labs[as.character(ids)])
  missing <- unique(as.character(ids)[is.na(out)])
  if (length(missing)) {
    stop("No label in config.yml for cluster id(s): ", paste(missing, collapse = ", "))
  }
  out
}

#' Map sample tags to genotypes, erroring on any tag not in the config.
label_genotypes <- function(tags, cfg) {
  map <- unlist(cfg$sample_tags)
  out <- unname(map[as.character(tags)])
  missing <- unique(as.character(tags)[is.na(out)])
  if (length(missing)) {
    stop("No genotype in config.yml for sample tag(s): ", paste(missing, collapse = ", "))
  }
  out
}

# Separator for the combined "cluster + genotype" identity used by the DE
# step. Double underscore, because cluster labels themselves contain single
# underscores (Ifit3_neu) and would otherwise be ambiguous to split.
CELLTYPE_GENOTYPE_SEP <- "__"

#' Build the "cluster__genotype" label used as the DE identity.
celltype_genotype <- function(cluster, genotype) {
  paste(as.character(cluster), as.character(genotype), sep = CELLTYPE_GENOTYPE_SEP)
}

#' Restore labels that Seurat rewrote when it built group names.
#'
#' `AggregateExpression` replaces punctuation in group labels -- "Ifit3_neu"
#' comes back as "Ifit3-neu", in the metadata values as well as the column
#' names. Comparing those against the original labels silently matches
#' nothing, which is how the earlier analysis ended up asking for idents that
#' did not exist (NOTES.md).
#'
#' Matching ignores punctuation and case entirely, so it does not depend on
#' knowing which substitution Seurat applied. Ambiguity is an error rather
#' than a guess.
#'
#' @param mangled Labels as they come back from Seurat.
#' @param original The labels as they were before aggregation.
restore_labels <- function(mangled, original) {
  key <- function(x) tolower(gsub("[^A-Za-z0-9]", "", as.character(x)))

  original <- unique(as.character(original))
  keys <- key(original)
  if (anyDuplicated(keys)) {
    clash <- original[keys %in% keys[duplicated(keys)]]
    stop("labels are indistinguishable once punctuation is ignored: ",
         paste(clash, collapse = ", "))
  }

  lut <- stats::setNames(original, keys)
  out <- unname(lut[key(mangled)])
  if (any(is.na(out))) {
    stop("no original label matches: ",
         paste(unique(as.character(mangled)[is.na(out)]), collapse = ", "))
  }
  out
}

#' Save a ggplot at a consistent size, creating the directory if needed.
save_figure <- function(plot, filename, width = 8, height = 6, dpi = 300) {
  dir.create(dirname(filename), recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(filename, plot = plot, width = width, height = height, dpi = dpi)
  msg("wrote ", filename)
  invisible(filename)
}

#' Write a data frame to CSV, creating the directory if needed.
save_table <- function(df, filename) {
  dir.create(dirname(filename), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(df, filename, row.names = FALSE)
  msg("wrote ", filename, " (", nrow(df), " rows)")
  invisible(filename)
}

#' Record R and package versions next to the results.
write_session_info <- function(filename = proj_path("results", "session_info.txt")) {
  dir.create(dirname(filename), recursive = TRUE, showWarnings = FALSE)
  writeLines(utils::capture.output(utils::sessionInfo()), filename)
  msg("wrote ", filename)
  invisible(filename)
}
