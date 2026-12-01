source(file.path("..", "R", "config.R"))
source(file.path("..", "R", "import.R"))
source(file.path("..", "R", "process.R"))
source(file.path("..", "R", "report.R"))
source(file.path("..", "R", "downstream_analytics.R"))
source(file.path("..", "R", "advanced_analytics.R"))
source(file.path("..", "R", "engine.R"))

make_advanced_seurat <- function() {
  testthat::skip_if_not_installed("Seurat")
  set.seed(101)
  n_genes <- 40L
  n_cells <- 160L
  symbols <- c(
    "MCM5", "PCNA", "TYMS", "TOP2A", "MKI67", "CDK1",
    "FOS", "JUN", "HSPA1A", "DNAJB1", "EGR1",
    "IL1B", "TNF", "CXCL8", "ISG15", "IFIT1",
    paste0("GENE", seq_len(n_genes - 16L))
  )
  gene_ids <- sprintf("ENSG%05d", seq_len(n_genes))
  counts <- Matrix::Matrix(matrix(stats::rpois(n_genes * n_cells, lambda = 6), nrow = n_genes), sparse = TRUE)
  # Strong treated upregulation in genes 12:16 across treated samples (cells 41:80 and 121:160)
  treated_idx <- c(41:80, 121:160)
  counts[12:16, treated_idx] <- counts[12:16, treated_idx] + 40
  # Stress spike in cells 1:20
  counts[7:11, 1:20] <- counts[7:11, 1:20] + 35

  features <- data.frame(
    feature_id = gene_ids, symbol = symbols, feature_type = "Gene Expression",
    seurat_id = make.unique(gsub("[_|]", "-", gene_ids)), stringsAsFactors = FALSE
  )
  rownames(counts) <- features$seurat_id
  libs <- rep(c("cap-1", "cap-2", "cap-3", "cap-4"), each = 40L)
  bcs <- sprintf("BC%04d-1", seq_len(n_cells))
  colnames(counts) <- paste(libs, bcs, sep = "_")

  obj <- Seurat::CreateSeuratObject(counts, project = "adv", min.cells = 0, min.features = 0)
  obj[["RNA_observed"]] <- SeuratObject::CreateAssay5Object(counts = counts)
  obj <- Seurat::NormalizeData(obj, verbose = FALSE)
  obj <- Seurat::ScaleData(obj, verbose = FALSE)
  rownames(features) <- features$seurat_id
  obj[["RNA"]] <- SeuratObject::AddMetaData(obj[["RNA"]], features)

  obj$barcode_original <- bcs
  obj$library_id <- libs
  obj$sample_id <- rep(c("s1", "s2", "s3", "s4"), each = 40L)
  obj$donor_id <- rep(c("d1", "d1", "d2", "d2"), each = 40L)
  obj$condition <- rep(c("control", "treated", "control", "treated"), each = 40L)
  obj$batch_id <- rep(c("b1", "b1", "b2", "b2"), each = 40L)
  obj$species <- "human"
  obj$baseline_clusters <- factor(rep(c("0", "1"), times = n_cells / 2L))
  obj$annotation_broad <- "unassigned"
  obj$annotation_fine <- "unassigned"
  obj$corrected_n_counts <- Matrix::colSums(counts)
  obj$corrected_n_features <- Matrix::colSums(counts > 0)
  obj$corrected_percent_mt <- stats::runif(n_cells, 1, 8)
  obj$contamination <- stats::runif(n_cells, 0.01, 0.08)
  obj$doublet_score <- stats::runif(n_cells, 0, 0.15)
  obj$high_features_review <- FALSE
  obj@misc$pipeline <- list(active_clusters = "baseline_clusters", integration_method = "harmony")

  # Separated PCA by batch vs mixed Harmony embedding
  pca_mat <- cbind(
    PC_1 = ifelse(obj$batch_id == "b1", -5, 5) + stats::rnorm(n_cells, sd = 0.5),
    PC_2 = stats::rnorm(n_cells)
  )
  harm_mat <- cbind(PC_1 = stats::rnorm(n_cells), PC_2 = stats::rnorm(n_cells))
  rownames(pca_mat) <- rownames(harm_mat) <- colnames(obj)
  obj[["pca"]] <- SeuratObject::CreateDimReducObject(embeddings = pca_mat, key = "PC_", assay = "RNA")
  obj[["integrated.harmony"]] <- SeuratObject::CreateDimReducObject(embeddings = harm_mat, key = "HARMONY_", assay = "RNA")
  obj[["umap.baseline"]] <- SeuratObject::CreateDimReducObject(embeddings = pca_mat, key = "UMAP_", assay = "RNA")
  obj[["umap.harmony"]] <- SeuratObject::CreateDimReducObject(embeddings = harm_mat, key = "UMAPH_", assay = "RNA")
  obj
}

testthat::test_that("pseudobulk DE detects treated upregulation, enforces strict covariates, and runs pathways", {
  obj <- make_advanced_seurat()
  out_de <- tempfile("scrna-pb-")
  out_pw <- tempfile("scrna-pw-")
  gmt_path <- tempfile(fileext = ".gmt")
  writeLines(c(
    "Inflammatory_Response\tdesc\tIL1B\tTNF\tCXCL8\tISG15\tIFIT1",
    "Housekeeping_Panel\tdesc\tGENE1\tGENE2\tGENE3\tGENE4\tGENE5"
  ), gmt_path)

  cfg <- list(
    seed = 42L,
    pseudobulk_de = list(
      enabled = TRUE, assay = "RNA_observed", condition_col = "condition",
      reference = "control", covariates = "donor_id", covariate_policy = "strict",
      min_cells_per_sample = 10L, min_samples_per_group = 2L, min_count_sum = 5L
    ),
    pathways = list(enabled = TRUE, gmt_file = gmt_path, min_size = 3L, max_size = 500L)
  )
  pb <- run_group_pseudobulk_de(obj, cfg, out_de)
  testthat::expect_true(file.exists(file.path(out_de, "pseudobulk_de_status.csv")))
  testthat::expect_true(file.exists(file.path(out_de, "pseudobulk_de_results.csv")))
  testthat::expect_true(file.exists(file.path(out_de, "pseudobulk_pca.png")))
  testthat::expect_true(file.exists(file.path(out_de, "pseudobulk_volcano.png")))
  all_res <- pb$results[pb$results$subset == "all_cells", ]
  il1b <- all_res[all_res$symbol == "IL1B", ]
  testthat::expect_true(nrow(il1b) == 1L && il1b$log2FoldChange > 1)

  # Strict covariate policy skips confounded covariate
  obj$confounded <- obj$condition
  cfg_bad <- cfg; cfg_bad$pseudobulk_de$covariates <- "confounded"
  pb_bad <- run_group_pseudobulk_de(obj, cfg_bad, tempfile("scrna-pb-conf-"))
  testthat::expect_true(all(pb_bad$status$status == "skipped"))
  testthat::expect_true(any(grepl("Confounded", pb_bad$status$reason)))

  # Preranked pathways
  pw <- run_group_pathways(pb$results, cfg, out_pw)
  testthat::expect_true(file.exists(file.path(out_pw, "pathway_status.csv")))
  testthat::expect_true(file.exists(file.path(out_pw, "pathway_results.csv")))
  testthat::expect_true("Inflammatory_Response" %in% pw$results$pathway)
})

testthat::test_that("integration audit quantifies higher batch entropy after Harmony mixing", {
  obj <- make_advanced_seurat()
  out_dir <- tempfile("scrna-int-")
  cfg <- list(seed = 42L, integration = list(batch_variable = "batch_id"),
              integration_audit = list(enabled = TRUE, k_neighbors = 15L))
  audit <- run_integration_audit(obj, cfg, out_dir)
  testthat::expect_true(file.exists(file.path(out_dir, "integration_audit.csv")))
  testthat::expect_true(file.exists(file.path(out_dir, "integration_audit_umap.png")))
  pca_ent <- audit$batch_entropy_median[audit$reduction == "pca"]
  harm_ent <- audit$batch_entropy_median[audit$reduction == "integrated.harmony"]
  testthat::expect_true(harm_ent > pca_ent)
})

testthat::test_that("cell-state QC scores cell cycle and dissociation stress diagnostically", {
  obj <- make_advanced_seurat()
  out_dir <- tempfile("scrna-cs-")
  cfg <- list(seed = 42L, cell_state_qc = list(enabled = TRUE))
  res <- run_cell_state_qc(obj, cfg, out_dir)
  testthat::expect_true(file.exists(file.path(out_dir, "cell_state_qc_by_cluster.csv")))
  testthat::expect_true(all(c("cc_phase", "dissociation_stress_score", "dissociation_stress_flag") %in% names(res$object[[]])))
  testthat::expect_true(any(res$object$dissociation_stress_flag))
  # Verify mouse ortholog capitalization
  m_sets <- cell_state_gene_sets("mouse")
  testthat::expect_true("Mki67" %in% m_sets$G2M_Phase)
  testthat::expect_true("Fos" %in% m_sets$Dissociation_Stress)
})

testthat::test_that("secondary cluster QC and ambient/doublet diagnostics write summaries and plots", {
  obj <- make_advanced_seurat()
  out_qc <- tempfile("scrna-sqc-")
  sqc <- run_secondary_cluster_qc(obj, out_qc)
  testthat::expect_equal(nrow(sqc), 2L)
  testthat::expect_true(file.exists(file.path(out_qc, "cluster_qc_summary.csv")))
  testthat::expect_true(file.exists(file.path(out_qc, "cluster_qc_boxplots.png")))

  run_dir <- tempfile("scrna-amb-")
  dir.create(file.path(run_dir, "libraries", "cap-1"), recursive = TRUE)
  write.csv(data.frame(
    preliminary_pass = rep(TRUE, 100),
    ambient_method = "soupx",
    contamination = stats::runif(100, 0.02, 0.06),
    doublet_class = c(rep("doublet", 5), rep("singlet", 95))
  ), file.path(run_dir, "libraries", "cap-1", "cell_ledger.csv"), row.names = FALSE)
  amb <- run_ambient_doublet_diagnostics(run_dir)
  testthat::expect_equal(amb$observed_doublet_pct[1], 5)
  testthat::expect_true(file.exists(file.path(run_dir, "ambient_doublet_summary.csv")))
})

testthat::test_that("smoke-test subsampling and SeuratScope/Scanpy exports work cleanly", {
  obj <- make_advanced_seurat()
  out_exp <- tempfile("scrna-exp-")
  cfg <- list(export = list(seurat_slim = TRUE, scanpy_bundle = TRUE))
  run_group_exports(obj, cfg, out_exp)
  slim <- readRDS(file.path(out_exp, "seurat_slim.rds"))
  testthat::expect_false("scale.data" %in% SeuratObject::Layers(slim[["RNA"]]))
  testthat::expect_equal(length(slim@graphs), 0L)
  bdir <- file.path(out_exp, "scanpy_bundle")
  testthat::expect_true(all(file.exists(file.path(bdir, c(
    "matrix_rna.mtx.gz", "matrix_observed.mtx.gz", "features.tsv.gz", "obs.csv.gz", "load_anndata.py"
  )))))

  # Deterministic subsampling & _test output suffix
  dat <- list(
    counts = SeuratObject::LayerData(obj, assay = "RNA", layer = "counts"),
    qc = data.frame(barcode = colnames(obj), n_counts = 100, stringsAsFactors = FALSE),
    cell_metadata = data.frame(barcode = colnames(obj), capture_id = "c1", stringsAsFactors = FALSE)
  )
  sub <- subsample_imported_library(dat, fraction = 0.25, seed = 42L, min_cells = 30L)
  testthat::expect_equal(ncol(sub$counts), 40L)

  root <- tempfile("scrna-tf-")
  dir.create(root)
  yaml::write_yaml(list(project = "tf", samples = "samples.csv", output = "results", test_fraction = 0.1),
                   file.path(root, "project.yml"))
  cfg_tf <- read_config(file.path(root, "project.yml"), require_seurat = FALSE)
  testthat::expect_true(grepl("_test$", cfg_tf$output))
})
