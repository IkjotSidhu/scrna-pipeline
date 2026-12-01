#!/usr/bin/env Rscript
# ---- Unified syntax and regression test runner ----
# Usage:
#   Rscript tests/run_tests.R                  # run all available suites
#   Rscript tests/run_tests.R --require-seurat # fail if Seurat is not installed (for CI)

args <- commandArgs(trailingOnly = TRUE)
require_seurat <- "--require-seurat" %in% args

# 1. Parse every R file in the repository to catch syntax errors immediately
r_files <- c(
  "run.R",
  list.files("R", pattern = "\\.R$", full.names = TRUE),
  list.files("scripts", pattern = "\\.R$", full.names = TRUE),
  list.files("tests", pattern = "\\.R$", full.names = TRUE)
)
r_files <- r_files[file.exists(r_files)]
for (f in r_files) parse(file = f)
cat("Syntax check passed for", length(r_files), "R files\n")

# 2. Verify Seurat availability when required
has_seurat <- requireNamespace("Seurat", quietly = TRUE)
if (!has_seurat && require_seurat) {
  stop("Seurat is required (--require-seurat) but not installed", call. = FALSE)
}
if (!has_seurat) {
  cat("Note: Seurat not installed; Seurat-dependent tests will be skipped.\n")
}

# 3. Run all testthat suites
testthat::test_dir("tests", reporter = "summary", stop_on_failure = TRUE)
cat("All requested test suites passed\n")
