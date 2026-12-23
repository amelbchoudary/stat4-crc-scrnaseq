# Tests for config loading and label mapping.
# Rscript tests/test_utils.R

root <- getwd()
while (!file.exists(file.path(root, "config.yml"))) {
  if (dirname(root) == root) stop("run from inside the project directory")
  root <- dirname(root)
}
source(file.path(root, "R", "utils.R"))

ok <- function(label, expr) {
  if (!isTRUE(expr)) stop("FAILED: ", label, call. = FALSE)
  cat("  ok  ", label, "\n")
}

cat("test_utils.R\n")

cfg <- load_config()

ok("config loads", is.list(cfg))
ok("seed is set", is.numeric(cfg$seed))
ok("seventeen cluster labels", length(cfg$annotation$labels) == 17)
ok("six sample tags", length(cfg$sample_tags) == 6)
ok("three mice per genotype",
   all(table(unlist(cfg$sample_tags)) == 3))
ok("the DE comparison is KO vs WT",
   cfg$de$ident_1 == "KO" && cfg$de$ident_2 == "WT")

# --- label_clusters ---------------------------------------------------------
# The slide-9 bug: labels were applied positionally, so the names ended up on
# the wrong clusters. Lookup is by id, so order cannot matter.
ok("ids map to their own labels",
   identical(label_clusters(c("0", "1", "2"), cfg),
             c("Ifit3_neu", "B cells", "Ngp_neu")))
ok("the mapping is independent of input order",
   identical(label_clusters(c("2", "0"), cfg), c("Ngp_neu", "Ifit3_neu")))
ok("a repeated id maps consistently",
   identical(label_clusters(c("3", "3"), cfg), c("NK", "NK")))
ok("numeric ids work like character ids",
   identical(label_clusters(c(0, 10), cfg), label_clusters(c("0", "10"), cfg)))
ok("cluster 10 is Cstb_neu, not the tenth label",
   label_clusters("10", cfg) == "Cstb_neu")
ok("an unknown id is an error",
   inherits(try(label_clusters("99", cfg), silent = TRUE), "try-error"))

# A factor's integer codes start at 1, so passing a factor straight through
# would shift every label by one. Converting to character avoids that.
f <- factor(c("0", "1", "2"))
ok("a factor of ids maps by its labels, not its codes",
   identical(label_clusters(as.character(f), cfg),
             c("Ifit3_neu", "B cells", "Ngp_neu")))

ok("the neutrophil list is six clusters",
   length(cfg$annotation$neutrophil_clusters) == 6)
ok("every neutrophil cluster has a label",
   all(unlist(cfg$annotation$neutrophil_clusters) %in% cluster_labels(cfg)))

# --- label_genotypes --------------------------------------------------------
ok("tags map to genotypes",
   identical(label_genotypes(c("SampleTag01_mm", "SampleTag04_mm"), cfg), c("WT", "KO")))
ok("an unknown tag is an error",
   inherits(try(label_genotypes("SampleTag09_mm", cfg), silent = TRUE), "try-error"))

# --- celltype_genotype ------------------------------------------------------
ok("the identity joins cluster and genotype",
   celltype_genotype("Ifit3_neu", "KO") == "Ifit3_neu__KO")
ok("the separator is not ambiguous with underscores in a label",
   length(strsplit("Ifit3_neu__KO", CELLTYPE_GENOTYPE_SEP, fixed = TRUE)[[1]]) == 2)
ok("it is vectorised",
   identical(celltype_genotype(c("A", "B"), c("KO", "WT")), c("A__KO", "B__WT")))

# --- restore_labels ---------------------------------------------------------
# Seurat rewrites "Ifit3_neu" to "Ifit3-neu" when it aggregates.
labels <- unname(cluster_labels(cfg))
ok("a rewritten label is mapped back",
   restore_labels("Ifit3-neu", labels) == "Ifit3_neu")
ok("an unchanged label is left alone",
   restore_labels("NK", labels) == "NK")
ok("every real cluster label survives a round trip",
   identical(restore_labels(gsub("[_+ ]", "-", labels), labels), labels))
ok("it is vectorised",
   identical(restore_labels(c("Cstb-neu", "mast-cell"), labels),
             c("Cstb_neu", "mast cell")))
ok("an unmatched label is an error",
   inherits(try(restore_labels("Nothing-like-this", labels), silent = TRUE), "try-error"))
ok("ambiguous originals are an error, not a guess",
   inherits(try(restore_labels("a-b", c("a_b", "a b")), silent = TRUE), "try-error"))

cat("test_utils.R: all passed\n")
