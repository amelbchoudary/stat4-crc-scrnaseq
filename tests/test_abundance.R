# Tests for cluster proportions and abundance testing.
# Plain stopifnot, no testthat needed: Rscript tests/test_abundance.R

root <- getwd()
while (!file.exists(file.path(root, "config.yml"))) {
  if (dirname(root) == root) stop("run from inside the project directory")
  root <- dirname(root)
}
source(file.path(root, "R", "utils.R"))
source(file.path(root, "R", "abundance.R"))

ok <- function(label, expr) {
  if (!isTRUE(expr)) stop("FAILED: ", label, call. = FALSE)
  cat("  ok  ", label, "\n")
}

cat("test_abundance.R\n")

# Six mice, three per genotype. Mouse W3 has no cells of cluster B.
md <- rbind(
  data.frame(Sample_Tag = "W1", Genotype = "WT", cluster = c(rep("A", 6), rep("B", 4))),
  data.frame(Sample_Tag = "W2", Genotype = "WT", cluster = c(rep("A", 7), rep("B", 3))),
  data.frame(Sample_Tag = "W3", Genotype = "WT", cluster = rep("A", 10)),
  data.frame(Sample_Tag = "K1", Genotype = "KO", cluster = c(rep("A", 2), rep("B", 8))),
  data.frame(Sample_Tag = "K2", Genotype = "KO", cluster = c(rep("A", 3), rep("B", 7))),
  data.frame(Sample_Tag = "K3", Genotype = "KO", cluster = c(rep("A", 1), rep("B", 9)))
)

props <- cluster_proportions(md)

ok("one row per mouse x cluster", nrow(props) == 6 * 2)
ok("each mouse's proportions sum to 1",
   all(abs(tapply(props$proportion, props$sample, sum) - 1) < 1e-12))

# The bug this guards against: building the table over
# cluster x mouse x genotype gives every mouse a zero row under the genotype
# it does not belong to, so each group looked like six observations, half of
# them false zeros.
ok("each mouse appears under one genotype only",
   all(tapply(props$genotype, props$sample, function(g) length(unique(g))) == 1))
ok("three mice per genotype per cluster",
   all(table(props$cluster, props$genotype) == 3))

ok("a real absence is a zero",
   props$proportion[props$sample == "W3" & props$cluster == "B"] == 0)
ok("a real absence is the only zero", sum(props$proportion == 0) == 1)
ok("counts are right",
   props$n_cells[props$sample == "W1" & props$cluster == "A"] == 6)

# A mouse that somehow carries two genotypes is a design error, not a warning.
bad <- md
bad$Genotype[bad$Sample_Tag == "W1"][1] <- "KO"
ok("a mouse with two genotypes is an error",
   inherits(try(cluster_proportions(bad), silent = TRUE), "try-error"))

ok("a missing column is an error",
   inherits(try(cluster_proportions(md, cluster_col = "nope"), silent = TRUE), "try-error"))

# --- test_abundance ---------------------------------------------------------
tests <- test_abundance(props)

ok("one row per cluster", nrow(tests) == 2)
ok("three mice per side", all(tests$n_KO == 3) && all(tests$n_WT == 3))
ok("p-values are adjusted", "p_adj" %in% names(tests))
ok("adjusted p is never below raw p", all(tests$p_adj >= tests$p_value - 1e-12))
ok("mean difference is KO minus WT",
   abs(tests$mean_diff[tests$cluster == "B"] -
         (mean(props$proportion[props$cluster == "B" & props$genotype == "KO"]) -
            mean(props$proportion[props$cluster == "B" & props$genotype == "WT"]))) < 1e-12)

# Cluster B is 30-40% in WT and 70-90% in KO, which should be detectable.
ok("a large difference is detected", tests$p_value[tests$cluster == "B"] < 0.05)

# No variation anywhere: the t-test is undefined, and must not crash the run.
flat <- props
flat$proportion <- 0.5
flat_tests <- test_abundance(flat)
ok("a degenerate cluster gives NA, not an error", all(is.na(flat_tests$p_value)))

# --- module scores ----------------------------------------------------------
set.seed(1)
md2 <- md
md2$score_T1 <- rnorm(nrow(md2))
long <- module_scores_by_mouse(md2, "score_T1")

# Five mice have both clusters and W3 has only cluster A: 5*2 + 1 = 11.
ok("one row per mouse x cluster present in the data", nrow(long) == 11)
ok("module scores are averaged per mouse",
   abs(long$score[long$sample == "W1" & long$cluster == "A"] -
         mean(md2$score_T1[md2$Sample_Tag == "W1" & md2$cluster == "A"])) < 1e-12)
ok("an unknown score column is an error",
   inherits(try(module_scores_by_mouse(md2, "score_nope"), silent = TRUE), "try-error"))

cat("test_abundance.R: all passed\n")
