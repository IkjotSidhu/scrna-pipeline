# FAQ

## Why are there two input modes?

The pipeline begins with Cell Ranger filtered matrices in every case. When matching raw droplets are also available, it uses SoupX; otherwise it uses DecontX. Ambient-RNA correction is mandatory in a full run.

## Are doublets removed?

Yes. scDblFinder is run per physical capture. Predicted doublets are excluded from the final Seurat object, while their score and call remain in the cell ledger.

## How are QC thresholds chosen?

The example settings are starting values, not universal biological rules. The pipeline shows retention percentages, distributions, and cell-level flags so each project can document a justified choice. High detected-gene count is a review flag; it is not a standalone doublet filter.

## When does Harmony run?

Harmony runs automatically when an `analysis_group` includes more than one sequencing run (`batch_id`). The unintegrated PCA and clustering remain in the Seurat object for audit.

## How are PCs and clustering resolution chosen?

Use the PCA variance plots to review the dimensions entering the active representation. Then inspect the clustree sweep from 0.1 through 2.0 and select the lowest resolution that preserves marker-supported populations. Do not choose a resolution from UMAP appearance alone.

## Why is differential composition tested at the sample level?

Testing cell counts directly with chi-squared or Fisher tests treats every cell as an independent biological replicate (pseudoreplication), inflating false positives whenever one donor varies. `scrna-pipeline` aggregates counts per biological `sample_id`, applies an empirical-logit (`logit`) or arcsin-sqrt (`asin`) transformation (`propeller`-style), fits a linear model across samples with optional covariates (such as `donor_id`), and reports paired donor direction consistency whenever donors span both conditions.

## How do fingerprinted annotations work?

Each `groups/<group>/annotation_review.csv` embeds a SHA-256 `clustering_fingerprint` computed from the sorted `(cell_id, cluster)` assignments of the saved `seurat.rds` object, along with per-cluster cell counts and top markers. After filling in `accepted_broad` and `accepted_fine`, run:

```bash
Rscript run.R annotate /path/to/results/run-<id>
```

The pipeline verifies that the fingerprint matches before writing labels into `seurat.rds`, re-running composition on the reviewed cell types, refreshing the Loupe Browser exports, and unlocking the reviewed cell-type summary in `report-biologist.html`.

## How do I score custom gene signatures?

Enable `signatures.enabled: true` in `config/project.yml` and provide either inline `sets:` or a versioned `gmt_file:`. Gene symbols, Ensembl `feature_id`s, and Seurat-sanitized IDs are resolved automatically against the `RNA` assay feature table. Outputs land in `groups/<group>/signatures/` (`signature_status.csv`, `signature_by_cluster.csv`, `signature_scores.csv.gz`, and `signature_dotplot.png`).

## How do I load results into 10x Loupe Browser?

When `loupe.enabled: true`, each analysis group writes `groups/<group>/loupe/<library_id>_loupe_categories.csv` and `<library_id>_loupe_umap.csv` with the merged `<library_id>_` prefix losslessly stripped back to original Cell Ranger barcodes. Open your `.cloupe` file in Loupe Browser, use **Import Categories** for the categories CSV, and **Import Projections** for the UMAP CSV.

## How does LSF memory auto-scaling work?

`run_pipeline.sh` reads every library's `cellranger_metrics` (`metrics_summary.csv`, both tidy and legacy one-row formats), sums the estimated cells across the run, and scales `lsf.mem_mb` relative to `lsf.scale_baseline_cells` (default 50,000 cells) up to `lsf.max_mem_scale` and `lsf.max_total_mem_mb`. Inspect the exact planned allocation before submitting with `bash run_pipeline.sh config/project.yml -c` or preview the exact `bsub` command with `-n`.

## Which report should I read first?

Start with `report.html` (the searchable report hub) to verify run status, LSF/warning diagnostics, and companion links. Open `report-bioinformatics.html` for cell retention and sequencing QC, use the sample- and sequencing-run visual reports to inspect distributions and outliers, and review `report-downstream-diagnostics.html` (PCA/clustree) before finalizing clustering settings. `report-biologist.html` unlocks its cell-type summary once reviewed annotations are applied via `Rscript run.R annotate`.

## What should be version controlled?

Commit code, configuration templates, manifests without sensitive paths, documentation, and `renv.lock`. Do not commit Cell Ranger matrices, raw droplets, result folders, RDS objects, or sample-identifying metadata.
