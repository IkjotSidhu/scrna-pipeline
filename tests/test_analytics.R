source(file.path("..", "R", "config.R"))
source(file.path("..", "R", "import.R"))
source(file.path("..", "R", "process.R"))
source(file.path("..", "R", "report.R"))
source(file.path("..", "R", "downstream_analytics.R"))
source(file.path("..", "R", "engine.R"))

make_synthetic_seurat <- function() {
  testthat::skip_if_not_installed("Seurat")
  set.seed(42)
  n_genes <- 60L
  n_cells <- 120L
  gene_ids <- sprintf("ENSG%05d", seq_len(n_genes))
  symbols <- c("LGR5", "OLFM4", "ASCL2", "IL1B", "TNF", "CXCL8", "MT-CO1", "MT-ND1",
               paste0("GENE", seq_len(n_genes - 8L)))
  counts <- Matrix::Matrix(matrix(stats::rpois(n_genes * n_cells, lambda = 4), nrow = n_genes), sparse = TRUE)
  # Enrich cluster 0 in stem genes and cluster 1 in myeloid genes
  counts[1:3, 1:60] <- counts[1:3, 1:60] + 12
  counts[4:6, 61:120] <- counts[4:6, 61:120] + 12

  features <- data.frame(
    feature_id = gene_ids,
    symbol = symbols,
    feature_type = "Gene Expression",
    seurat_id = make.unique(gsub("[_|]", "-", gene_ids)),
    stringsAsFactors = FALSE
  )
  rownames(counts) <- features$seurat_id
  libs <- rep(c("cap-01", "cap-02", "cap-03", "cap-04"), each = 30L)
  bcs <- sprintf("CELL%04d-1", seq_len(n_cells))
  colnames(counts) <- paste(libs, bcs, sep = "_")

  obj <- Seurat::CreateSeuratObject(counts, project = "synthetic", min.cells = 0, min.features = 0)
  obj <- Seurat::NormalizeData(obj, verbose = FALSE)
  rownames(features) <- features$seurat_id
  obj[["RNA"]] <- SeuratObject::AddMetaData(obj[["RNA"]], features)

  obj$barcode_original <- bcs
  obj$library_id <- libs
  obj$sample_id <- rep(c("s1", "s2", "s3", "s4"), each = 30L)
  obj$donor_id <- rep(c("d1", "d1", "d2", "d2"), each = 30L)
  obj$condition <- rep(c("control", "treated", "control", "treated"), each = 30L)
  obj$batch_id <- rep(c("b1", "b1", "b2", "b2"), each = 30L)
  obj$tissue <- "skin"
  # Create a clear composition shift: cluster 0 expands in treated samples
  cl <- c(
    rep("0", 10), rep("1", 20), # s1 (control, d1)
    rep("0", 22), rep("1", 8),  # s2 (treated, d1)
    rep("0", 11), rep("1", 19), # s3 (control, d2)
    rep("0", 23), rep("1", 7)   # s4 (treated, d2)
  )
  obj$baseline_clusters <- factor(cl)
  obj$annotation_broad <- "unassigned"
  obj$annotation_fine <- "unassigned"
  obj@misc$pipeline <- list(active_clusters = "baseline_clusters", integration_method = "none")

  umap_mat <- cbind(UMAP_1 = stats::rnorm(n_cells), UMAP_2 = stats::rnorm(n_cells))
  rownames(umap_mat) <- colnames(obj)
  obj[["umap.baseline"]] <- SeuratObject::CreateDimReducObject(embeddings = umap_mat, key = "UMAP_", assay = "RNA")
  obj
}

testthat::test_that("config validates signatures, composition, loupe, and lsf sections", {
  root <- tempfile("scrna-cfg-adv-")
  dir.create(root)
  gmt <- file.path(root, "sets.gmt")
  writeLines("GMT_SET\tdesc\tLGR5\tOLFM4\tASCL2", gmt)
  cfg_path <- file.path(root, "project.yml")
  yaml::write_yaml(list(
    project = "test-adv",
    samples = "samples.csv",
    output = "results",
    signatures = list(enabled = TRUE, sets = list(Myeloid = c("IL1B", "TNF")), gmt_file = "sets.gmt"),
    composition = list(enabled = TRUE, transform = "asin", min_cells_per_sample = 20L,
                       condition_col = "condition", reference = "control", covariates = list("donor_id")),
    loupe = list(enabled = TRUE),
    lsf = list(account = "acc_test", queue = "premium", cores = 4L, mem_mb = 16000L, auto_scale_mem = TRUE)
  ), cfg_path)
  cfg <- read_config(cfg_path, require_seurat = FALSE)
  testthat::expect_true(has_signatures(cfg))
  sets <- collect_signature_sets(cfg)
  testthat::expect_setequal(names(sets), c("Myeloid", "GMT_SET"))
  testthat::expect_identical(cfg$composition$transform, "asin")
  testthat::expect_identical(cfg$composition$covariates, "donor_id")
  testthat::expect_identical(cfg$lsf$account, "acc_test")

  # Invalid transform is rejected
  bad_cfg <- file.path(root, "bad.yml")
  yaml::write_yaml(list(composition = list(transform = "invalid")), bad_cfg)
  testthat::expect_error(read_config(bad_cfg, require_seurat = FALSE), "composition.transform")
})

testthat::test_that("LSF memory auto-scaling reads tidy and legacy Cell Ranger metrics", {
  root <- tempfile("scrna-lsf-")
  dir.create(root)
  m1 <- file.path(root, "m1.csv")
  m2 <- file.path(root, "m2.csv")
  write.csv(data.frame(
    Category = "Cells", `Library Type` = "Gene Expression",
    `Grouped By` = "", `Group Name` = "",
    `Metric Name` = "Cells", `Metric Value` = "60,000", check.names = FALSE
  ), m1, row.names = FALSE)
  write.csv(data.frame(`Estimated Number of Cells` = "40,000", check.names = FALSE), m2, row.names = FALSE)
  cfg <- list(lsf = list(account = "acc", queue = "premium", cores = 4L, walltime = "04:00",
                         mem_mb = 16000L, auto_scale_mem = TRUE, scale_baseline_cells = 50000L,
                         max_mem_scale = 4, max_total_mem_mb = 512000L))
  samples <- data.frame(library_id = c("l1", "l2"), cellranger_metrics = c(m1, m2), stringsAsFactors = FALSE)
  plan <- plan_lsf_resources(cfg, samples, mode = "run")
  testthat::expect_equal(plan$estimated_cells, 100000)
  testthat::expect_equal(plan$scale, 2)
  testthat::expect_equal(plan$mem_mb, 32000L)
})

testthat::test_that("gene signature scoring resolves symbols to seurat_ids and skips missing sets", {
  obj <- make_synthetic_seurat()
  out_dir <- tempfile("scrna-sig-")
  cfg <- list(
    seed = 42L,
    signatures = list(
      enabled = TRUE,
      sets = list(Stem = c("LGR5", "OLFM4", "ASCL2"), MissingSet = c("NO_SUCH_GENE")),
      gmt_file = NULL, min_genes = 2L, ctrl = 10L
    )
  )
  res <- run_group_signatures(obj, cfg, out_dir)
  testthat::expect_true(file.exists(file.path(out_dir, "signature_status.csv")))
  testthat::expect_true(file.exists(file.path(out_dir, "signature_scores.csv.gz")))
  testthat::expect_true(file.exists(file.path(out_dir, "signature_by_cluster.csv")))
  testthat::expect_true(file.exists(file.path(out_dir, "signature_dotplot.png")))
  st <- res$status
  testthat::expect_identical(st$status[st$signature == "Stem"], "scored")
  testthat::expect_identical(st$status[st$signature == "MissingSet"], "skipped")
})

testthat::test_that("replicate-level differential composition detects shift with paired donor consistency", {
  obj <- make_synthetic_seurat()
  out_dir <- tempfile("scrna-comp-")
  cfg <- list(composition = list(
    enabled = TRUE, transform = "logit", min_cells_per_sample = 10L,
    condition_col = "condition", reference = "control", covariates = "donor_id"
  ))
  res <- run_group_composition(obj, cfg, out_dir)
  testthat::expect_true(file.exists(file.path(out_dir, "composition_status.csv")))
  testthat::expect_true(file.exists(file.path(out_dir, "composition_results.csv")))
  testthat::expect_true(file.exists(file.path(out_dir, "composition_proportions.csv")))
  testthat::expect_true(file.exists(file.path(out_dir, "composition_effect_plot.png")))
  r0 <- res$results[res$results$category == "0", ]
  testthat::expect_true(r0$effect > 0)
  testthat::expect_identical(r0$donor_consistency, "2/2")
})

testthat::test_that("Loupe Browser export restores lossless original barcodes and UMAP coordinates", {
  obj <- make_synthetic_seurat()
  out_dir <- tempfile("scrna-loupe-")
  manifest <- run_group_loupe(obj, out_dir)
  testthat::expect_equal(nrow(manifest), 4L)
  cat1 <- read.csv(file.path(out_dir, "cap-01_loupe_categories.csv"), check.names = FALSE)
  umap1 <- read.csv(file.path(out_dir, "cap-01_loupe_umap.csv"), check.names = FALSE)
  testthat::expect_equal(nrow(cat1), 30L)
  testthat::expect_false(any(grepl("^cap-01_", cat1$Barcode)))
  testthat::expect_true(all(c("Barcode", "UMAP-1", "UMAP-2") %in% names(umap1)))
})

testthat::test_that("fingerprinted annotation import validates SHA-256 and unlocks biological report", {
  obj <- make_synthetic_seurat()
  run_dir <- tempfile("scrna-ann-")
  gdir <- file.path(run_dir, "groups", "g1")
  dir.create(gdir, recursive = TRUE)
  saveRDS(obj, file.path(gdir, "seurat.rds"))
  review <- make_annotation_review(obj, "baseline_clusters")
  testthat::expect_true("clustering_fingerprint" %in% names(review))
  review$accepted_broad <- c("Epithelial", "Myeloid")
  review$accepted_fine <- c("Stem", "Macrophage")
  write.csv(review, file.path(gdir, "annotation_review.csv"), row.names = FALSE)

  cfg <- list(
    qc = list(min_counts = 500, min_features = 200, high_features_review = 10000, max_mt_percent = 25),
    composition = list(enabled = TRUE, transform = "logit", min_cells_per_sample = 10L,
                       condition_col = "condition", reference = "control", covariates = character()),
    loupe = list(enabled = TRUE)
  )
  summary_df <- data.frame(library_id = "cap-01", tissue = "skin", input_cells = 120L,
                           assessed = 120L, predicted_doublets = 0L, retained = 120L,
                           high_features_review = 0L, high_mt = 0L)
  qc_df <- data.frame(library_id = "cap-01", stage = "retained", n_counts = 1000, n_features = 300,
                      percent_mt = 2, dataset_role = "study", tissue = "skin")
  saveRDS(list(project = "ann-test", mode = "run", config = cfg, summary = summary_df, qc = qc_df,
               cellranger_metrics = data.frame(), embeddings = list()), file.path(run_dir, "report_data.rds"))
  jsonlite::write_json(list(status = "completed"), file.path(run_dir, "status.json"), auto_unbox = TRUE)

  # Tampered fingerprint must fail
  bad_rev <- review
  bad_rev$clustering_fingerprint <- "0000000000000000"
  write.csv(bad_rev, file.path(gdir, "annotation_review.csv"), row.names = FALSE)
  testthat::expect_error(apply_annotations(run_dir), "fingerprint mismatch")

  # Valid fingerprint succeeds and updates report-biologist.html & searchable report.html
  write.csv(review, file.path(gdir, "annotation_review.csv"), row.names = FALSE)
  apply_annotations(run_dir)
  updated <- readRDS(file.path(gdir, "seurat.rds"))
  testthat::expect_setequal(unique(updated$annotation_broad), c("Epithelial", "Myeloid"))
  bio_html <- paste(readLines(file.path(run_dir, "report-biologist.html")), collapse = " ")
  testthat::expect_match(bio_html, "Reviewed cell-type summary")
  testthat::expect_match(bio_html, "Epithelial")
  hub_html <- paste(readLines(file.path(run_dir, "report.html")), collapse = " ")
  testthat::expect_match(hub_html, "scrna-filter")
  testthat::expect_match(hub_html, "loupe_export_manifest.csv")
})
