# Tests for DE classification and summarising.
# Rscript tests/test_de.R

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

cat("test_de.R\n")

df <- data.frame(
  gene = c("Up", "Down", "Weak", "OnlySc", "OnlyBulk", "Disagree",
           "JustBelowUp", "RawOnly", "Missing"),
  avg_log2FC_sc   = c( 1.0, -1.0,  0.10,  1.0, 0.02, -1.0,  0.20,  1.0,  1.0),
  p_val_adj_sc    = c(1e-5,  1e-5, 1e-5, 1e-5, 0.40,  1e-5, 1e-5,  0.40, NA),
  avg_log2FC_bulk = c( 1.2, -1.2,  0.10, 0.02,  1.0,  1.0,  0.20,  1.2,  1.2),
  p_val_adj_bulk  = c(1e-4,  1e-4, 1e-4, 0.40, 1e-4,  1e-4, 1e-4,  0.30, 1e-4),
  p_val_sc        = c(1e-9,  1e-9, 1e-9, 1e-9, 1e-9,  1e-9, 1e-9,  1e-9, 1e-9),
  stringsAsFactors = FALSE
)

res <- classify_de(df, logfc_threshold = 0.25, padj_threshold = 0.05)
dir_of <- function(g) res$direction[res$gene == g]

ok("a gene up in both tests is 'up'", dir_of("Up") == "up")

# The original bug: the down filter used log2FC < +0.25, so any gene with a
# small positive fold change was also counted as downregulated.
ok("a gene down in both tests is 'down'", dir_of("Down") == "down")
ok("a weak positive fold change is not 'down'", dir_of("Weak") == "ns")
ok("a fold change just below the threshold is not called",
   dir_of("JustBelowUp") == "ns")

ok("significance in one test only is not enough", dir_of("OnlySc") == "ns")
ok("significance in the other test only is not enough", dir_of("OnlyBulk") == "ns")
ok("opposite directions are not called", dir_of("Disagree") == "ns")

# The original code filtered on raw p-values.
ok("raw significance without adjusted significance is not called",
   dir_of("RawOnly") == "ns")

ok("NA is treated as not significant", dir_of("Missing") == "ns")
ok("every gene is classified", all(res$direction %in% c("up", "down", "ns")))
ok("no row is dropped", nrow(res) == nrow(df))

# Thresholds come from the config, so changing them must change the calls.
loose <- classify_de(df, logfc_threshold = 0.05, padj_threshold = 0.05)
ok("a lower fold-change threshold admits more genes",
   sum(loose$direction != "ns") > sum(res$direction != "ns"))

strict <- classify_de(df, logfc_threshold = 0.25, padj_threshold = 1e-6)
ok("a stricter p threshold admits fewer genes",
   sum(strict$direction != "ns") < sum(res$direction != "ns"))

ok("a missing column is an error",
   inherits(try(classify_de(df[, c("gene", "avg_log2FC_sc")]), silent = TRUE), "try-error"))

# --- de_summary -------------------------------------------------------------
res$cluster <- c(rep("Ngp_neu", 5), rep("Cstb_neu", 4))
s <- de_summary(res)

ok("one row per cluster", nrow(s) == 2)
ok("counts add up to the rows of each cluster",
   all((s$n_up + s$n_down + s$n_ns) ==
         as.integer(table(res$cluster)[s$cluster])))
ok("up counts are right",
   s$n_up[s$cluster == "Ngp_neu"] == sum(res$direction == "up" & res$cluster == "Ngp_neu"))
ok("every direction column exists",
   all(c("n_up", "n_down", "n_ns") %in% names(s)))

# A cluster where nothing changes must still appear, with zeros.
none <- data.frame(cluster = c("Quiet", "Quiet"), direction = c("ns", "ns"),
                   stringsAsFactors = FALSE)
s2 <- de_summary(none)
ok("a cluster with no changed genes still appears",
   nrow(s2) == 1 && s2$n_up == 0 && s2$n_down == 0)

cat("test_de.R: all passed\n")
