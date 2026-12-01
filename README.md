<div align="center">

# scRNA-seq Analysis Pipeline
### **`antigravitydev` Edition** · *From Raw 10x Droplets to Auditable Seurat v5 Objects, Replicate-Safe Composition & Loupe Exports*

[![Edition](https://img.shields.io/badge/branch-antigravitydev-6366f1?style=flat-square&logo=git&logoColor=white)](https://github.com/IkjotSidhu/scrna-pipeline/tree/antigravitydev)
[![Platform](https://img.shields.io/badge/10x_Genomics-Cell_Ranger-0ea5e9?style=flat-square)](https://www.10xgenomics.com/)
[![Engine](https://img.shields.io/badge/R_4.4-Seurat_v5_%C2%B7_SoupX_%C2%B7_scDblFinder_%C2%B7_Harmony-10b981?style=flat-square)](renv.lock)
[![CI](https://img.shields.io/badge/CI-GitHub_Actions_%C2%B7_ShellCheck_%C2%B7_testthat-f59e0b?style=flat-square)](.github/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-64748b?style=flat-square)](LICENSE)

![Antigravity Edition scRNA-seq Pipeline Workflow](assets/scrna-antigravity-banner.jpg)

*One YAML config · Mandatory ambient RNA cleanup (`SoupX`/`DecontX`) & doublet removal (`scDblFinder`) · Replicate-safe composition, gene signatures & Loupe Browser exports · Isolated `renv` on Minerva HPC (Naik Lab).*

[**Quick Start**](#quick-start) · [**What's New in `antigravitydev`**](#whats-new-in-antigravitydev) · [**Architecture**](#architecture--workflow) · [**Recipes**](#recipes--configuration) · [**Output Layout**](#output-layout) · [**FAQ**](FAQ.md)

</div>

---

## What's New in `antigravitydev`

This branch extends the core Naik Lab scRNA-seq pipeline with **four translational analytics & review stages**, **auto-scaled Minerva LSF scheduling**, a **searchable report hub**, and **CI-verified regression tests**:

| Addition | Why It Matters |
|---|---|
| **Replicate-Level Pseudobulk DE & Pathways** | Aggregates unmodified integer `RNA_observed` counts per `sample_id` × cluster (and reviewed cell types) for paired-donor `DESeq2` with strict confounded-covariate auditing, sample PCA, volcano plots, and preranked `fgseaMultilevel` pathway enrichment. |
| **Quantitative Integration Audit** | Computes pre- vs post-Harmony $k$-NN batch-mixing entropy and condition-preservation entropy with side-by-side UMAPs so over-correction is caught immediately. |
| **Cell-Cycle & Dissociation Stress QC** | Scores S/G2M cell-cycle phase (human + mouse orthologs) and enzymatic-dissociation stress genes as diagnostic metadata & per-cluster summaries—never blindly regressed or filtered. |
| **Ambient, Doublet & Secondary Cluster QC** | Summarizes SoupX/DecontX contamination quantiles, observed vs expected 10x doublet rates, and per-cluster UMI/gene/mito/contamination boxplots. |
| **Gene Signature Scoring (`signatures`)** | Score curated inline marker panels or `.gmt` gene sets (`Seurat::AddModuleScore`) with automatic symbol/Ensembl-ID resolution, cluster dotplots, and explicit per-signature status tables. |
| **Replicate-Level Composition (`composition`)** | Tests which clusters or reviewed cell types expand/contract across conditions using empirical-logit or arcsin-sqrt linear models at the **biological sample (`sample_id`)** level, with paired donor consistency checks. |
| **Fingerprinted Annotation Import (`annotate`)** | Embeds a SHA-256 `clustering_fingerprint`, cell counts, and top markers in `annotation_review.csv`. Running `Rscript run.R annotate <run-dir>` validates the fingerprint, updates `seurat.rds`, and unlocks `report-biologist.html`. |
| **10x Loupe, `SeuratScope` & Python Scanpy Exports** | Writes barcode-restored Loupe CSVs, a slimmed `seurat_slim.rds` (ready for `SeuratScope`), and a `scanpy_bundle/` with `load_anndata.py` carrying both `RNA` and `RNA_observed`. |
| **Fast Smoke-Test Mode (`-t 0.1`) & Auto-Scaled LSF** | Deterministic subsampling (`run_pipeline.sh config/project.yml -t 0.1` → `<output>_test/`) plus Cell Ranger `metrics_summary.csv` memory auto-scaling and `-c` preflight validation. |
| **Searchable Report Hub & CI** | Sticky-header `report.html` with client-side filter, LSF/warning diagnostics, ShellCheck, and Seurat-backed GitHub Actions CI. |

---

## Architecture & Workflow

```mermaid
flowchart LR
    CFG["project.yml + samples.csv"] --> VAL["Preflight Validate, -t Subsample & LSF Auto-Scale"]
    VAL --> IMP["10x Import (H5 / MTX) & Raw Alignment"]
    IMP --> AMB["Ambient Cleanup (SoupX / DecontX)"]
    AMB --> DBL["Doublet Removal (scDblFinder) & Cell Ledger"]
    DBL --> GRP["Group Merge, PCA & Auto-Harmony"]
    GRP --> CLU["Clustering, Markers, Cell-State & Secondary QC"]

    subgraph Downstream["Downstream Analytics, Audits & Exports"]
      direction TB
      AUD["Integration Audit (k-NN Batch / Condition Entropy)"]
      SIG["Gene Signature Scoring (.gmt / YAML)"]
      CMP["Replicate-Level Composition (logit / asin)"]
      PBD["Pseudobulk DESeq2 & Preranked fgsea"]
      EXP["10x Loupe, SeuratScope & Scanpy/AnnData"]
      DIA["Visual QC, PCA Elbow & 0.1–2.0 Clustree"]
    end

    CLU --> AUD & SIG & CMP & PBD & EXP & DIA
    AUD & SIG & CMP & PBD & EXP & DIA --> HUB["Searchable report.html Hub"]
```

---

## Quick Start

### 1. Clone and restore the isolated environment
```bash
git clone https://github.com/IkjotSidhu/scrna-pipeline.git
cd scrna-pipeline
```

- **Minerva HPC (Rocky 9):**
  ```bash
  bash scripts/minerva_restore.sh
  ```
  Loads `R/4.4.1`, clears inherited `R_LIBS*` paths, and restores locked packages into this clone's isolated `renv` library. Do not set `SCRNA_R_LIB`.
- **Standalone / Local:**
  ```bash
  R -e 'renv::restore()'
  ```

### 2. Configure your project & manifest
1. Copy and edit [`config/project.yml`](config/project.yml).
2. Copy and edit [`config/samples.csv`](config/samples.csv) — one row per Cell Ranger capture (`library_id`, `sample_id`, `donor_id`, `species`, `tissue`, `condition`, `batch_id`, `reference_id`, `analysis_group`, `filtered_matrix`).
   - Provide `raw_matrix` whenever available to enable **SoupX** (otherwise **DecontX** runs automatically).
   - Provide `cell_metadata` (`barcode,capture_id`) for multiplexed libraries.
   - Provide `cellranger_metrics` (`metrics_summary.csv`) to populate 10x library QC tables and enable **LSF memory auto-scaling**.

### 3. Preflight-check, inspect QC, and launch
```bash
# 1. Validate config, manifest, paths & auto-scaled LSF memory plan
bash run_pipeline.sh config/project.yml -c

# 2. Inspect inputs first (qc-only mode)
bash run_pipeline.sh config/project.yml -m qc          # submit via LSF
# or locally: Rscript run.R qc config/project.yml

# 3. Preview exact bsub command (dry-run) or submit the full run
bash run_pipeline.sh config/project.yml -n -m run
bash run_pipeline.sh config/project.yml -m run
```

---

## Check These First

| Artifact | What It Verifies |
|---|---|
| `results/run-<id>/report.html` | Searchable hub: run status, LSF/warning diagnostics, retention & analytics summaries |
| `results/run-<id>/report-bioinformatics.html` | Table-first cell retention, QC policy, doublet/mito flags, and Cell Ranger metrics |
| `results/run-<id>/report-qc-by-sample.html` | UMI-vs-gene complexity, histograms, and violins per biological sample |
| `results/run-<id>/report-downstream-diagnostics.html` | PC variance elbow plots and `clustree` sweep across resolutions `0.1–2.0` |
| `results/run-<id>/groups/<group>/annotation_review.csv` | SHA-256 fingerprinted cluster review sheet with cell counts & top markers |
| `results/run-<id>/groups/<group>/composition/composition_results.csv` | Sample-level differential abundance & paired donor consistency |
| `results/run-<id>/groups/<group>/loupe/*_loupe_categories.csv` | Drag-and-drop overlays ready for 10x Loupe Browser |

---

## Recipes & Configuration

### Everyday CLI workflows
```bash
# Fast preflight validation without running analysis
Rscript run.R validate config/project.yml
bash run_pipeline.sh config/project.yml -c

# Fast 10% smoke-test run -> <output>_test/
bash run_pipeline.sh config/project.yml -t 0.1 -n
bash run_pipeline.sh config/project.yml -t 0.1 -l

# Generate companion visual QC & PCA/clustree diagnostics
Rscript run.R qc-plots /path/to/results/run-<id>
Rscript run.R diagnostics /path/to/results/run-<id>

# Re-run all downstream analytics (pseudobulk DE, pathways, signatures, composition, audits, Loupe, exports)
Rscript run.R analytics /path/to/results/run-<id>
Rscript run.R report /path/to/results/run-<id>

# Apply reviewed annotations after editing annotation_review.csv
Rscript run.R annotate /path/to/results/run-<id>
```

### Pseudobulk DE & preranked pathways
```yaml
pseudobulk_de:
  enabled: true
  assay: RNA_observed           # unmodified integer counts for NB modeling
  condition_col: condition
  reference: control
  covariates: [donor_id]
  covariate_policy: strict      # skips confounded subsets rather than silently dropping covariates

pathways:
  enabled: true
  gmt_file: metadata/reactome_human.gmt
```

### Load Python / Scanpy `AnnData` handoff
```python
from groups.human_skin.exports.scanpy_bundle.load_anndata import load_anndata
adata = load_anndata("results/run-<id>/groups/human-skin/exports/scanpy_bundle")
# adata.X -> ambient-corrected RNA | adata.layers["observed_counts"] -> RNA_observed
```

### Score custom gene signatures
```yaml
signatures:
  enabled: true
  sets:
    Stem_Crypt: [LGR5, OLFM4, ASCL2, RGMB]
    Inflammatory_Myeloid: [IL1B, TNF, CXCL8, S100A8, S100A9]
  gmt_file: null                # or point to a versioned .gmt file
  min_genes: 2
  ctrl: 50
```

### Replicate-level differential composition
```yaml
composition:
  enabled: true
  transform: logit              # logit | asin
  min_cells_per_sample: 50
  condition_col: condition
  reference: control
  covariates: [donor_id]        # optional paired donor or batch adjustment
```

### Import clusters, annotations & UMAP into 10x Loupe Browser
1. Open your Cell Ranger `.cloupe` file in Loupe Browser.
2. **Categories:** *Import Categories* → select `groups/<group>/loupe/<library_id>_loupe_categories.csv`.
3. **UMAP:** *Import Projections* → select `groups/<group>/loupe/<library_id>_loupe_umap.csv`.

### Minerva LSF auto-scaling
```yaml
lsf:
  account: acc_naiklab
  queue: premium
  cores: 4
  walltime: "04:00"
  mem_mb: 16000
  auto_scale_mem: true
  scale_baseline_cells: 50000
  max_mem_scale: 4
```

---

## Output Layout

```text
results/run-<id>/
├── report.html                              # searchable single-page report hub
├── report-bioinformatics.html               # table-first QC, retention & Cell Ranger metrics
├── report-biologist.html                    # reviewed biological summary (unlocked via annotate)
├── report-qc-by-sample.html                 # visual QC by biological sample
├── report-qc-by-sequencing-run.html         # visual QC by sequencing run
├── report-downstream-diagnostics.html       # PCA elbow & 0.1–2.0 clustree sweep
├── ambient_doublet_summary.csv              # per-library contamination & observed vs expected doublets
├── groups/<analysis-group>/
│   ├── seurat.rds                           # RNA (ambient-corrected) + RNA_observed (raw singlets)
│   ├── markers.csv                          # Wilcoxon cluster markers with feature_id & symbol
│   ├── annotation_review.csv                # SHA-256 fingerprinted review sheet
│   ├── secondary_qc/                        # per-cluster QC summary & boxplots
│   ├── cell_state_qc/                       # diagnostic S/G2M cell-cycle & dissociation stress QC
│   ├── integration_audit/                   # pre- vs post-Harmony k-NN entropy & UMAP comparison
│   ├── signatures/                          # signature_status.csv, scores, by_cluster, dotplot
│   ├── composition/                         # sample-level composition_results.csv & effect plot
│   ├── pseudobulk_de/                       # replicate-level DESeq2 results, skip reasons, PCA & volcano
│   ├── pathways/                            # preranked fgseaMultilevel pathway results
│   ├── loupe/                               # <library_id>_loupe_categories.csv & _loupe_umap.csv
│   └── exports/                             # seurat_slim.rds (SeuratScope) & scanpy_bundle/
├── libraries/<library>/
│   ├── cell_ledger.csv                      # every called cell and its QC/doublet decision
│   ├── singlets.rds                         # per-library retained singlets
│   └── processing_status.json
└── resolved_config.json · samples.csv · provenance.json · sessionInfo.txt · warnings.log
```

---

## Requirements & Testing

- **Minerva HPC:** `R/4.4.1` via `scripts/minerva_restore.sh` and `scripts/minerva_r_env.sh`.
- **Standalone / Portable:** Restore exact package versions anywhere via `renv::restore()` using [`renv.lock`](renv.lock).
- **Regression Suite:** Run syntax checks and all unit/integration suites with:
  ```bash
  Rscript tests/run_tests.R
  ```
- **Further Reading:** See [**FAQ.md**](FAQ.md) for ambient RNA, doublets, replicate-safe composition, fingerprinted annotations, and Loupe exports. Benchmark sources are listed in [docs/BENCHMARK_DATASETS.md](docs/BENCHMARK_DATASETS.md).
