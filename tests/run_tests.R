#!/usr/bin/env Rscript
# Run every test file. These need no data and no Seurat: they cover the
# functions that decide what counts as a changed gene, how proportions are
# built, and how clusters are named.
#
#   Rscript tests/run_tests.R

root <- getwd()
while (!file.exists(file.path(root, "config.yml"))) {
  if (dirname(root) == root) stop("run from inside the project directory")
  root <- dirname(root)
}

files <- sort(list.files(file.path(root, "tests"), pattern = "^test_.*\\.R$",
                         full.names = TRUE))
if (length(files) == 0) stop("no test files found")

failed <- character(0)
for (f in files) {
  result <- try(source(f, local = new.env(), echo = FALSE), silent = TRUE)
  if (inherits(result, "try-error")) {
    failed <- c(failed, basename(f))
    cat("\n", basename(f), " FAILED:\n", as.character(result), "\n", sep = "")
  }
}

cat("\n", length(files) - length(failed), "/", length(files), " test files passed\n", sep = "")
if (length(failed)) {
  cat("failed: ", paste(failed, collapse = ", "), "\n", sep = "")
  quit(status = 1)
}
