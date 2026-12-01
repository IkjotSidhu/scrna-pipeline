# ---- downstream_analytics.R ----
# Pure helpers and downstream analytical modules for scrna-pipeline:
#   - LSF memory auto-scaling from Cell Ranger metrics_summary.csv
#   - Gene signature scoring (inline YAML sets & .gmt files)
#   - Replicate-level differential composition (empirical-logit / arcsin-sqrt)
#   - SHA-256 fingerprinted annotation review & import
#   - 10x Loupe Browser category & UMAP exports
#   - Run & LSF log inspection for the searchable report hub

has_signatures <- function(cfg) {
  isTRUE(cfg$signatures$enabled) &&
    (length(cfg$signatures$sets) > 0L || !is.null(cfg$signatures$gmt_file))
}

# ---- LSF memory auto-scaling from Cell Ranger metrics_summary.csv ----
extract_cell_count_from_metrics <- function(metrics_df) {
  if (!is.data.frame(metrics_df) || !nrow(metrics_df) || !all(c("metric_name", "metric_value") %in% names(metrics_df))) {
    return(NA_real_)
  }
  targets <- c("estimated number of cells", "cells")
  nm <- tolower(trimws(metrics_df$metric_name))
  idx <- which(nm %in% targets)
  if (!length(idx)) return(NA_real_)
  if ("category" %in% names(metrics_df)) {
    cells_cat <- idx[tolower(metrics_df$category[idx]) == "cells"]
    if (length(cells_cat)) idx <- cells_cat
  }
  val <- suppressWarnings(as.numeric(gsub("[,%[:space:]]", "", metrics_df$metric_value[idx[1]])))
  if (is.finite(val) && val > 0) val else NA_real_
}

estimate_memory_scale <- function(cfg, samples) {
  if (!isTRUE(cfg$lsf$auto_scale_mem) || !is.data.frame(samples) || !nrow(samples)) {
    return(list(scale = 1, estimated_cells = NA_real_, libraries_with_metrics = 0L))
  }
  total <- 0
  found <- 0L
  if ("cellranger_metrics" %in% names(samples)) {
    for (i in seq_len(nrow(samples))) {
      mpath <- samples$cellranger_metrics[i]
      if (is.na(mpath) || !nzchar(mpath) || !file.exists(mpath)) next
      m <- tryCatch(read_cellranger_metrics(mpath), error = function(e) NULL)
      val <- extract_cell_count_from_metrics(m)
      if (is.finite(val) && val > 0) {
        total <- total + val
        found <- found + 1L
      }
    }
  }
  if (found == 0L) {
    return(list(scale = 1, estimated_cells = NA_real_, libraries_with_metrics = 0L))
  }
  if (!is.null(cfg$test_fraction) && is.finite(cfg$test_fraction) && cfg$test_fraction < 1) {
    total <- total * cfg$test_fraction
  }
  baseline <- cfg$lsf$scale_baseline_cells
  max_scale <- cfg$lsf$max_mem_scale
  scale <- min(max_scale, max(1, total / baseline))
  list(scale = scale, estimated_cells = total, libraries_with_metrics = found)
}

scale_step_memory <- function(mem_mb, cores, scale, max_total_mb = 512000L) {
  if (!is.finite(scale) || scale <= 1) return(as.integer(mem_mb))
  scaled <- ceiling((mem_mb * scale) / 1000) * 1000
  per_core_cap <- floor(max_total_mb / max(1L, as.integer(cores)))
  as.integer(max(mem_mb, min(scaled, per_core_cap)))
}

plan_lsf_resources <- function(cfg, samples, mode = "run") {
  est <- estimate_memory_scale(cfg, samples)
  base_mem <- if (mode == "qc") max(4000L, as.integer(round(cfg$lsf$mem_mb / 2))) else as.integer(cfg$lsf$mem_mb)
  cores <- if (mode == "qc") min(as.integer(cfg$lsf$cores), 2L) else as.integer(cfg$lsf$cores)
  mem_mb <- scale_step_memory(base_mem, cores, est$scale, cfg$lsf$max_total_mem_mb)
  list(
    account = cfg$lsf$account,
    queue = cfg$lsf$queue,
    cores = cores,
    walltime = cfg$lsf$walltime,
    base_mem_mb = base_mem,
    mem_mb = mem_mb,
    total_mem_mb = as.integer(mem_mb * cores),
    scale = est$scale,
    estimated_cells = est$estimated_cells,
    libraries_with_metrics = est$libraries_with_metrics
  )
}

# ---- Preflight validation & LSF resource summary ----
validate_project <- function(config_path, mode = "run") {
  cfg <- read_config(config_path, require_seurat = FALSE)
  samples <- read_manifest(cfg)
  plan <- plan_lsf_resources(cfg, samples, mode = mode)
  groups <- split(samples, samples$analysis_group)
  cat("Project:", cfg$project,
      if (!is.null(cfg$test_fraction) && cfg$test_fraction < 1) paste0(" [SMOKE TEST: ", round(100 * cfg$test_fraction, 1), "%]") else "",
      "\n")
  cat("Config:", cfg$config_path, "\n")
  cat("Output:", cfg$output, "\n")
  cat("Libraries:", nrow(samples), "| Samples:", length(unique(samples$sample_id)),
      "| Analysis groups:", length(groups), "\n")
  for (g in names(groups)) {
    sub <- groups[[g]]
    batches <- length(unique(sub[[cfg$integration$batch_variable]]))
    integ <- switch(cfg$integration$enabled,
      auto = if (batches > 1L) paste0(cfg$integration$method, " (auto: ", batches, " batches)") else "none (single batch)",
      always = paste0(cfg$integration$method, " (always)"),
      never = "none (disabled)")
    cat("  - Group ", g, ": ", nrow(sub), " libraries, species=", sub$species[1],
        ", ambient=", paste(unique(sub$ambient_method), collapse = "/"),
        ", integration=", integ, "\n", sep = "")
  }
  cat("LSF plan (", mode, "): queue=", plan$queue, " account=", plan$account,
      " cores=", plan$cores, " mem_per_core=", plan$mem_mb, "MB",
      " (total=", plan$total_mem_mb, "MB, scale=", sprintf("%.2fx", plan$scale),
      if (is.finite(plan$estimated_cells)) paste0(", est_cells=", format(round(plan$estimated_cells), big.mark = ",")) else ", est_cells=unavailable",
      ")\n", sep = "")
  invisible(list(config = cfg, samples = samples, lsf_plan = plan))
}

# ---- Gene signature collection & scoring ----
read_gmt <- function(path) {
  if (!file.exists(path)) abort("GMT file not found: ", path)
  lines <- readLines(path, warn = FALSE)
  lines <- lines[nzchar(trimws(lines))]
  sets <- list()
  for (ln in lines) {
    parts <- strsplit(ln, "\t", fixed = TRUE)[[1]]
    if (length(parts) < 3L) next
    nm <- trimws(parts[1])
    genes <- unique(trimws(parts[-c(1L, 2L)]))
    genes <- genes[nzchar(genes)]
    if (nzchar(nm) && length(genes)) sets[[nm]] <- genes
  }
  if (!length(sets)) abort("No valid gene sets parsed from GMT file: ", path)
  sets
}

collect_signature_sets <- function(cfg) {
  sets <- list()
  if (length(cfg$signatures$sets)) {
    for (nm in names(cfg$signatures$sets)) {
      genes <- unique(trimws(as.character(unlist(cfg$signatures$sets[[nm]]))))
      genes <- genes[nzchar(genes)]
      if (length(genes)) sets[[nm]] <- genes
    }
  }
  if (!is.null(cfg$signatures$gmt_file)) {
    gmt <- read_gmt(cfg$signatures$gmt_file)
    overlap <- intersect(names(sets), names(gmt))
    if (length(overlap)) abort("Duplicate signature names between signatures.sets and gmt_file: ", paste(overlap, collapse = ", "))
    sets <- c(sets, gmt)
  }
  sets
}

resolve_gene_ids <- function(genes, obj, assay = "RNA") {
  feat_names <- rownames(obj[[assay]])
  fmeta <- tryCatch(obj[[assay]][[]], error = function(e) data.frame())
  resolved <- character()
  matched_input <- character()
  for (g in genes) {
    if (g %in% feat_names) {
      resolved <- c(resolved, g)
      matched_input <- c(matched_input, g)
    } else if ("symbol" %in% names(fmeta) && g %in% fmeta$symbol) {
      hits <- rownames(fmeta)[fmeta$symbol == g]
      hits <- intersect(hits, feat_names)
      if (length(hits)) {
        resolved <- c(resolved, hits[1])
        matched_input <- c(matched_input, g)
      }
    } else if ("feature_id" %in% names(fmeta) && g %in% fmeta$feature_id) {
      hits <- rownames(fmeta)[fmeta$feature_id == g]
      hits <- intersect(hits, feat_names)
      if (length(hits)) {
        resolved <- c(resolved, hits[1])
        matched_input <- c(matched_input, g)
      }
    }
  }
  list(ids = unique(resolved), matched = unique(matched_input), missing = setdiff(genes, matched_input))
}

score_gene_signatures <- function(obj, sets, assay = "RNA", min_genes = 2L, ctrl = 50L, seed = 42L) {
  need("Seurat")
  genes_all <- rownames(obj[[assay]])
  status_rows <- list()
  eligible <- list()
  for (nm in names(sets)) {
    req <- unique(trimws(as.character(sets[[nm]])))
    req <- req[nzchar(req)]
    res <- resolve_gene_ids(req, obj, assay = assay)
    ok <- length(res$ids) >= min_genes
    status_rows[[nm]] <- data.frame(
      signature = nm,
      n_genes_input = length(req),
      n_genes_detected = length(res$ids),
      genes_detected = paste(res$matched, collapse = ";"),
      genes_missing = paste(res$missing, collapse = ";"),
      status = if (ok) "scored" else "skipped",
      reason = if (ok) "" else paste0("Fewer than ", min_genes, " signature genes detected"),
      stringsAsFactors = FALSE
    )
    if (ok) eligible[[nm]] <- res$ids
  }
  scores <- data.frame(cell_id = colnames(obj), stringsAsFactors = FALSE)
  if (length(eligible)) {
    n_feat <- length(genes_all)
    nbin <- min(24L, max(2L, floor(n_feat / 5L)))
    ctrl_use <- min(as.integer(ctrl), max(1L, floor(n_feat / 10L)))
    SeuratObject::DefaultAssay(obj) <- assay
    scored_mat <- tryCatch({
      tmp <- Seurat::AddModuleScore(obj, features = unname(eligible), name = ".scrna_sig_",
                                    nbin = nbin, ctrl = ctrl_use, seed = seed, assay = assay)
      cols <- paste0(".scrna_sig_", seq_along(eligible))
      as.matrix(tmp[[]][, cols, drop = FALSE])
    }, error = function(e) {
      dat <- SeuratObject::LayerData(obj, assay = assay, layer = "data")
      bg <- Matrix::colMeans(dat)
      vapply(eligible, function(gs) Matrix::colMeans(dat[gs, , drop = FALSE]) - bg, numeric(ncol(dat)))
    })
    if (is.null(dim(scored_mat))) scored_mat <- matrix(scored_mat, ncol = length(eligible))
    colnames(scored_mat) <- names(eligible)
    scores <- cbind(scores, as.data.frame(scored_mat, check.names = FALSE))
  }
  status_df <- if (length(status_rows)) do.call(rbind, status_rows) else data.frame(
    signature = character(), n_genes_input = integer(), n_genes_detected = integer(),
    genes_detected = character(), genes_missing = character(), status = character(),
    reason = character(), stringsAsFactors = FALSE)
  rownames(status_df) <- NULL
  list(scores = scores, status = status_df)
}

run_group_signatures <- function(obj, cfg, out_dir) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  if (!has_signatures(cfg)) {
    st <- data.frame(signature = NA_character_, status = "disabled",
                     reason = "signatures.enabled is FALSE or no sets/gmt_file configured",
                     stringsAsFactors = FALSE)
    utils::write.csv(st, file.path(out_dir, "signature_status.csv"), row.names = FALSE)
    return(list(status = st, by_cluster = data.frame()))
  }
  sets <- collect_signature_sets(cfg)
  res <- score_gene_signatures(obj, sets, assay = "RNA",
                               min_genes = cfg$signatures$min_genes,
                               ctrl = cfg$signatures$ctrl, seed = cfg$seed)
  utils::write.csv(res$status, file.path(out_dir, "signature_status.csv"), row.names = FALSE)
  gz <- gzfile(file.path(out_dir, "signature_scores.csv.gz"), "w")
  on.exit(close(gz), add = TRUE)
  utils::write.csv(res$scores, gz, row.names = FALSE)

  active_col <- obj@misc$pipeline$active_clusters
  if (is.null(active_col) || !active_col %in% names(obj[[]])) active_col <- "seurat_clusters"
  sig_cols <- setdiff(names(res$scores), "cell_id")
  by_cluster <- data.frame()
  if (length(sig_cols) && active_col %in% names(obj[[]])) {
    cl <- as.character(obj[[]][res$scores$cell_id, active_col])
    rows <- list()
    for (sc in sig_cols) {
      for (lv in sort(unique(cl))) {
        vals <- res$scores[[sc]][cl == lv]
        rows[[length(rows) + 1L]] <- data.frame(
          cluster = lv, signature = sc, n_cells = length(vals),
          mean_score = mean(vals, na.rm = TRUE),
          median_score = stats::median(vals, na.rm = TRUE),
          pct_positive = 100 * mean(vals > 0, na.rm = TRUE),
          stringsAsFactors = FALSE
        )
      }
    }
    by_cluster <- do.call(rbind, rows)
    utils::write.csv(by_cluster, file.path(out_dir, "signature_by_cluster.csv"), row.names = FALSE)
    if (requireNamespace("ggplot2", quietly = TRUE) && nrow(by_cluster)) {
      p <- ggplot2::ggplot(by_cluster, ggplot2::aes(x = signature, y = factor(cluster, levels = rev(sort(unique(cluster)))))) +
        ggplot2::geom_point(ggplot2::aes(size = pct_positive, colour = mean_score)) +
        ggplot2::scale_colour_gradient2(low = "#2166ac", mid = "#f7f7f7", high = "#b2182b", midpoint = 0, name = "Mean score") +
        ggplot2::scale_size_continuous(range = c(1.5, 8), name = "% > 0") +
        ggplot2::theme_minimal(base_size = 12) +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 35, hjust = 1),
                       plot.title = ggplot2::element_text(face = "bold")) +
        ggplot2::labs(title = "Gene signature scores by cluster", x = "Signature", y = "Cluster")
      ggplot2::ggsave(file.path(out_dir, "signature_dotplot.png"), p,
                      width = max(6, 2.5 + 0.8 * length(sig_cols)),
                      height = max(4.5, 2 + 0.45 * length(unique(by_cluster$cluster))),
                      dpi = 150, bg = "white", limitsize = FALSE)
    }
  }
  list(status = res$status, by_cluster = by_cluster)
}

# ---- Replicate-level differential composition (empirical-logit / arcsin-sqrt) ----
transform_proportions <- function(counts, totals, method = c("logit", "asin")) {
  method <- match.arg(method)
  totals_mat <- matrix(rep(totals, each = nrow(counts)), nrow = nrow(counts))
  if (method == "logit") {
    log((counts + 0.5) / (totals_mat - counts + 0.5))
  } else {
    asin(sqrt((counts + 0.375) / (totals_mat + 0.75)))
  }
}

run_composition_test <- function(cell_df, group_col, cfg, grouping_name = group_col) {
  cond_col <- cfg$composition$condition_col
  covars <- cfg$composition$covariates
  min_cells <- cfg$composition$min_cells_per_sample
  transform <- cfg$composition$transform

  required <- c("sample_id", cond_col, group_col)
  missing_cols <- setdiff(required, names(cell_df))
  if (length(missing_cols)) {
    return(list(
      status = data.frame(grouping = grouping_name, status = "skipped",
                          reason = paste("Missing columns:", paste(missing_cols, collapse = ", ")),
                          n_samples = 0L, n_groups = 0L, stringsAsFactors = FALSE),
      results = data.frame(), proportions = data.frame()
    ))
  }
  clean <- cell_df[!is.na(cell_df[[group_col]]) & nzchar(as.character(cell_df[[group_col]])) &
                   as.character(cell_df[[group_col]]) != "unassigned", , drop = FALSE]
  if (!nrow(clean)) {
    return(list(
      status = data.frame(grouping = grouping_name, status = "skipped",
                          reason = "No assigned cells for grouping",
                          n_samples = 0L, n_groups = 0L, stringsAsFactors = FALSE),
      results = data.frame(), proportions = data.frame()
    ))
  }
  totals_all <- table(clean$sample_id)
  keep_samples <- names(totals_all)[totals_all >= min_cells]
  clean <- clean[clean$sample_id %in% keep_samples, , drop = FALSE]
  sample_cols <- unique(c("sample_id", cond_col, intersect(c("donor_id", covars), names(clean))))
  sample_meta <- unique(clean[, sample_cols, drop = FALSE])
  sample_meta <- sample_meta[!duplicated(sample_meta$sample_id), , drop = FALSE]
  rownames(sample_meta) <- sample_meta$sample_id

  cond_counts <- table(sample_meta[[cond_col]])
  if (length(cond_counts) < 2L || any(cond_counts < 2L)) {
    return(list(
      status = data.frame(grouping = grouping_name, status = "skipped",
                          reason = paste0("Need >= 2 conditions with >= 2 samples (>= ", min_cells,
                                          " cells each); observed: ",
                                          paste(paste0(names(cond_counts), "=", as.integer(cond_counts)), collapse = ", ")),
                          n_samples = nrow(sample_meta), n_groups = length(unique(clean[[group_col]])),
                          stringsAsFactors = FALSE),
      results = data.frame(), proportions = data.frame()
    ))
  }

  cond_levels <- sort(unique(as.character(sample_meta[[cond_col]])))
  ref <- cfg$composition$reference
  if (!is.null(ref) && ref %in% cond_levels) {
    cond_levels <- c(ref, setdiff(cond_levels, ref))
  }
  sample_meta[[cond_col]] <- factor(as.character(sample_meta[[cond_col]]), levels = cond_levels)

  cats <- sort(unique(as.character(clean[[group_col]])))
  counts_mat <- matrix(0, nrow = length(cats), ncol = nrow(sample_meta),
                       dimnames = list(cats, sample_meta$sample_id))
  tab <- table(clean[[group_col]], clean$sample_id)
  counts_mat[rownames(tab), colnames(tab)] <- tab
  totals <- colSums(counts_mat)
  prop_mat <- sweep(counts_mat, 2, totals, "/")
  trans_mat <- transform_proportions(counts_mat, totals, method = transform)

  # Build proportions table
  prop_rows <- list()
  for (s in colnames(prop_mat)) {
    for (ct in rownames(prop_mat)) {
      prop_rows[[length(prop_rows) + 1L]] <- data.frame(
        grouping = grouping_name, category = ct, sample_id = s,
        condition = as.character(sample_meta[s, cond_col]),
        donor_id = if ("donor_id" %in% names(sample_meta)) as.character(sample_meta[s, "donor_id"]) else NA_character_,
        n_cells = as.integer(counts_mat[ct, s]), total_cells = as.integer(totals[s]),
        proportion = as.numeric(prop_mat[ct, s]), stringsAsFactors = FALSE
      )
    }
  }
  proportions <- do.call(rbind, prop_rows)

  # Filter usable covariates (must have >= 2 levels and not exhaust df)
  valid_covars <- character()
  for (cv in intersect(covars, names(sample_meta))) {
    if (length(unique(sample_meta[[cv]])) >= 2L) valid_covars <- c(valid_covars, cv)
  }

  terms <- c(cond_col, valid_covars)
  fml <- stats::as.formula(paste("y ~", paste(terms, collapse = " + ")))
  test_conds <- cond_levels[-1]

  res_rows <- list()
  for (tc in test_conds) {
    coef_name <- paste0(cond_col, tc)
    for (ct in cats) {
      df_lm <- sample_meta
      df_lm$y <- as.numeric(trans_mat[ct, sample_meta$sample_id])
      fit <- tryCatch(stats::lm(fml, data = df_lm), error = function(e) NULL)
      if (is.null(fit) || fit$df.residual < 1L) next
      sm <- summary(fit)$coefficients
      if (!coef_name %in% rownames(sm)) next
      est <- sm[coef_name, "Estimate"]
      se <- sm[coef_name, "Std. Error"]
      tval <- sm[coef_name, "t value"]
      pval <- sm[coef_name, "Pr(>|t|)"]
      ref_samples <- sample_meta$sample_id[sample_meta[[cond_col]] == cond_levels[1]]
      tst_samples <- sample_meta$sample_id[sample_meta[[cond_col]] == tc]
      mean_ref <- mean(prop_mat[ct, ref_samples])
      mean_tst <- mean(prop_mat[ct, tst_samples])
      lfc <- log2((mean_tst + 1e-4) / (mean_ref + 1e-4))
      # Paired donor consistency when donors appear in both conditions
      donor_cons <- NA_character_
      if ("donor_id" %in% names(sample_meta)) {
        shared_donors <- intersect(sample_meta$donor_id[sample_meta[[cond_col]] == cond_levels[1]],
                                   sample_meta$donor_id[sample_meta[[cond_col]] == tc])
        if (length(shared_donors) >= 2L) {
          diffs <- vapply(shared_donors, function(d) {
            s_ref <- sample_meta$sample_id[sample_meta$donor_id == d & sample_meta[[cond_col]] == cond_levels[1]]
            s_tst <- sample_meta$sample_id[sample_meta$donor_id == d & sample_meta[[cond_col]] == tc]
            mean(prop_mat[ct, s_tst]) - mean(prop_mat[ct, s_ref])
          }, numeric(1))
          n_same <- sum(sign(diffs) == sign(est))
          donor_cons <- paste0(n_same, "/", length(shared_donors))
        }
      }
      res_rows[[length(res_rows) + 1L]] <- data.frame(
        grouping = grouping_name, category = ct,
        contrast = paste0(tc, "_vs_", cond_levels[1]),
        transform = transform,
        mean_prop_ref = mean_ref, mean_prop_test = mean_tst,
        log2_fold_change = lfc, effect = est, se = se, t_stat = tval,
        pvalue = pval, donor_consistency = donor_cons,
        stringsAsFactors = FALSE
      )
    }
  }
  results <- if (length(res_rows)) do.call(rbind, res_rows) else data.frame()
  if (nrow(results)) {
    results$padj <- NA_real_
    for (ct_name in unique(results$contrast)) {
      idx <- results$contrast == ct_name
      results$padj[idx] <- stats::p.adjust(results$pvalue[idx], method = "BH")
    }
    results <- results[order(results$padj, results$pvalue), , drop = FALSE]
    rownames(results) <- NULL
  }
  status <- data.frame(
    grouping = grouping_name,
    status = if (nrow(results)) "completed" else "skipped",
    reason = if (nrow(results)) "" else "Insufficient residual degrees of freedom for linear model",
    n_samples = nrow(sample_meta),
    n_groups = length(cats),
    stringsAsFactors = FALSE
  )
  list(status = status, results = results, proportions = proportions)
}

run_group_composition <- function(obj, cfg, out_dir) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  if (!isTRUE(cfg$composition$enabled)) {
    st <- data.frame(grouping = NA_character_, status = "disabled",
                     reason = "composition.enabled is FALSE", n_samples = 0L, n_groups = 0L,
                     stringsAsFactors = FALSE)
    utils::write.csv(st, file.path(out_dir, "composition_status.csv"), row.names = FALSE)
    return(list(status = st, results = data.frame()))
  }
  meta <- obj[[]]
  active_col <- obj@misc$pipeline$active_clusters
  if (is.null(active_col) || !active_col %in% names(meta)) active_col <- "seurat_clusters"
  groupings <- c(active_clusters = active_col)
  for (ann_col in c("annotation_broad", "annotation_fine")) {
    if (ann_col %in% names(meta) && any(meta[[ann_col]] != "unassigned" & nzchar(as.character(meta[[ann_col]])))) {
      groupings[ann_col] <- ann_col
    }
  }
  statuses <- list(); results <- list(); proportions <- list()
  for (nm in names(groupings)) {
    out <- run_composition_test(meta, groupings[[nm]], cfg, grouping_name = nm)
    statuses[[nm]] <- out$status
    if (nrow(out$results)) results[[nm]] <- out$results
    if (nrow(out$proportions)) proportions[[nm]] <- out$proportions
  }
  status_df <- do.call(rbind, statuses); rownames(status_df) <- NULL
  results_df <- if (length(results)) do.call(rbind, results) else data.frame()
  props_df <- if (length(proportions)) do.call(rbind, proportions) else data.frame()
  utils::write.csv(status_df, file.path(out_dir, "composition_status.csv"), row.names = FALSE)
  if (nrow(results_df)) {
    rownames(results_df) <- NULL
    utils::write.csv(results_df, file.path(out_dir, "composition_results.csv"), row.names = FALSE)
    if (requireNamespace("ggplot2", quietly = TRUE)) {
      plot_df <- results_df
      plot_df$label <- paste0(plot_df$grouping, ": ", plot_df$category)
      plot_df$sig <- ifelse(!is.na(plot_df$padj) & plot_df$padj < 0.05, "FDR < 0.05", "ns")
      p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = effect, y = stats::reorder(label, effect), colour = sig)) +
        ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "#64748b") +
        ggplot2::geom_errorbarh(ggplot2::aes(xmin = effect - 1.96 * se, xmax = effect + 1.96 * se), height = 0.25) +
        ggplot2::geom_point(size = 2.8) +
        ggplot2::scale_colour_manual(values = c("FDR < 0.05" = "#b2182b", "ns" = "#475569"), name = NULL) +
        ggplot2::facet_wrap(~contrast, scales = "free_x") +
        ggplot2::theme_minimal(base_size = 12) +
        ggplot2::theme(plot.title = ggplot2::element_text(face = "bold")) +
        ggplot2::labs(title = "Replicate-level differential composition",
                      subtitle = paste0("Transform: ", cfg$composition$transform, " | 95% CI on sample-level model"),
                      x = paste0("Effect size (", cfg$composition$transform, " scale)"), y = NULL)
      ggplot2::ggsave(file.path(out_dir, "composition_effect_plot.png"), p,
                      width = 9, height = max(4, 1.5 + 0.35 * nrow(plot_df)), dpi = 150, bg = "white", limitsize = FALSE)
    }
  }
  if (nrow(props_df)) utils::write.csv(props_df, file.path(out_dir, "composition_proportions.csv"), row.names = FALSE)
  list(status = status_df, results = results_df)
}

# ---- SHA-256 fingerprinted annotation review & import ----
clustering_fingerprint <- function(obj, active_col = NULL) {
  if (is.null(active_col)) active_col <- obj@misc$pipeline$active_clusters
  if (is.null(active_col) || !active_col %in% names(obj[[]])) abort("Active cluster column not found for fingerprinting")
  cells <- sort(colnames(obj))
  clusters <- as.character(obj[[]][cells, active_col])
  digest::digest(list(active_col = active_col, cells = cells, clusters = clusters), algo = "sha256")
}

make_annotation_review <- function(obj, active_col, markers = data.frame()) {
  clusters <- sort(unique(as.character(obj[[active_col]][, 1])))
  counts <- table(as.character(obj[[active_col]][, 1]))
  top_m <- vapply(clusters, function(cl) {
    if (!nrow(markers) || !all(c("cluster", "symbol") %in% names(markers))) return("")
    sub <- markers[as.character(markers$cluster) == cl, , drop = FALSE]
    if (!nrow(sub)) return("")
    if ("avg_log2FC" %in% names(sub)) sub <- sub[order(-sub$avg_log2FC), , drop = FALSE]
    paste(utils::head(unique(sub$symbol), 5L), collapse = ";")
  }, character(1))
  data.frame(
    cluster = clusters,
    n_cells = as.integer(counts[clusters]),
    top_markers = unname(top_m),
    proposed_broad = "",
    proposed_fine = "",
    accepted_broad = "",
    accepted_fine = "",
    evidence = "",
    reviewer = "",
    review_date = "",
    clustering_fingerprint = clustering_fingerprint(obj, active_col),
    stringsAsFactors = FALSE
  )
}

apply_annotations <- function(run_dir, group = NULL) {
  bundle <- readRDS(file.path(run_dir, "report_data.rds"))
  group_root <- file.path(run_dir, "groups")
  groups <- if (!is.null(group)) group else list.dirs(group_root, recursive = FALSE, full.names = FALSE)
  if (!length(groups)) abort("No analysis groups found in ", run_dir)
  summaries <- list()
  for (g in groups) {
    gdir <- file.path(group_root, g)
    rds_path <- file.path(gdir, "seurat.rds")
    rev_path <- file.path(gdir, "annotation_review.csv")
    if (!file.exists(rds_path) || !file.exists(rev_path)) next
    obj <- readRDS(rds_path)
    rev <- utils::read.csv(rev_path, colClasses = "character", check.names = FALSE, na.strings = "")
    active_col <- obj@misc$pipeline$active_clusters
    expected_fp <- clustering_fingerprint(obj, active_col)
    if ("clustering_fingerprint" %in% names(rev)) {
      fps <- unique(rev$clustering_fingerprint[!is.na(rev$clustering_fingerprint) & nzchar(rev$clustering_fingerprint)])
      if (!length(fps) || !identical(fps, expected_fp)) {
        abort("Clustering fingerprint mismatch in ", rev_path,
              ": review sheet does not match the saved Seurat object clustering")
      }
    }
    clusters <- as.character(obj[[active_col]][, 1])
    if (!setequal(unique(clusters), rev$cluster)) {
      abort("Cluster IDs in ", rev_path, " do not match ", active_col)
    }
    broad_map <- stats::setNames(ifelse(is.na(rev$accepted_broad) | !nzchar(trimws(rev$accepted_broad)), "unassigned", trimws(rev$accepted_broad)), rev$cluster)
    fine_map <- stats::setNames(ifelse(is.na(rev$accepted_fine) | !nzchar(trimws(rev$accepted_fine)), "unassigned", trimws(rev$accepted_fine)), rev$cluster)
    obj$annotation_broad <- unname(broad_map[clusters])
    obj$annotation_fine <- unname(fine_map[clusters])
    obj@misc$pipeline$annotations_reviewed <- any(obj$annotation_broad != "unassigned" | obj$annotation_fine != "unassigned")
    atomic_rds(obj, rds_path)
    tab <- as.data.frame(table(annotation_broad = obj$annotation_broad, annotation_fine = obj$annotation_fine), stringsAsFactors = FALSE)
    tab <- tab[tab$Freq > 0, , drop = FALSE]
    names(tab)[names(tab) == "Freq"] <- "n_cells"
    tab$analysis_group <- g
    utils::write.csv(tab, file.path(gdir, "annotation_summary.csv"), row.names = FALSE)
    summaries[[g]] <- tab
    # Refresh composition & Loupe with reviewed annotations
    run_group_composition(obj, bundle$config, file.path(gdir, "composition"))
    if (isTRUE(bundle$config$loupe$enabled)) run_group_loupe(obj, file.path(gdir, "loupe"))
  }
  write_reports(run_dir)
  invisible(summaries)
}

# ---- 10x Loupe Browser exports (lossless barcode recovery) ----
recover_loupe_barcodes <- function(obj) {
  if ("barcode_original" %in% names(obj[[]])) {
    bc <- as.character(obj$barcode_original)
    if (!anyNA(bc) && all(nzchar(bc))) return(bc)
  }
  cells <- colnames(obj)
  if ("library_id" %in% names(obj[[]])) {
    libs <- as.character(obj$library_id)
    vapply(seq_along(cells), function(i) sub(paste0("^", libs[i], "_"), "", cells[i]), character(1))
  } else {
    cells
  }
}

run_group_loupe <- function(obj, out_dir) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  meta <- obj[[]]
  active_col <- obj@misc$pipeline$active_clusters
  if (is.null(active_col) || !active_col %in% names(meta)) active_col <- "seurat_clusters"
  umap_red <- paste0("umap.", sub("_clusters$", "", active_col))
  if (!umap_red %in% names(obj@reductions)) {
    umaps <- grep("^umap", names(obj@reductions), value = TRUE)
    umap_red <- if (length(umaps)) umaps[1] else NULL
  }
  barcodes <- recover_loupe_barcodes(obj)
  libs <- if ("library_id" %in% names(meta)) as.character(meta$library_id) else rep("library", ncol(obj))
  cat_cols <- intersect(c(active_col, "annotation_broad", "annotation_fine", "sample_id",
                          "donor_id", "condition", "batch_id", "tissue"), names(meta))
  manifest_rows <- list()
  for (lib in sort(unique(libs))) {
    idx <- which(libs == lib)
    safe_lib <- gsub("[^A-Za-z0-9._-]", "_", lib)
    cat_df <- data.frame(Barcode = barcodes[idx], stringsAsFactors = FALSE)
    for (col in cat_cols) cat_df[[col]] <- as.character(meta[idx, col])
    cat_path <- file.path(out_dir, paste0(safe_lib, "_loupe_categories.csv"))
    utils::write.csv(cat_df, cat_path, row.names = FALSE)

    umap_path <- NA_character_
    if (!is.null(umap_red)) {
      emb <- SeuratObject::Embeddings(obj[[umap_red]])[idx, 1:2, drop = FALSE]
      umap_df <- data.frame(Barcode = barcodes[idx], `UMAP-1` = emb[, 1], `UMAP-2` = emb[, 2],
                            check.names = FALSE, stringsAsFactors = FALSE)
      umap_path <- file.path(out_dir, paste0(safe_lib, "_loupe_umap.csv"))
      utils::write.csv(umap_df, umap_path, row.names = FALSE)
    }
    manifest_rows[[lib]] <- data.frame(
      library_id = lib, n_cells = length(idx),
      categories_file = basename(cat_path),
      umap_file = if (is.na(umap_path)) "" else basename(umap_path),
      stringsAsFactors = FALSE
    )
  }
  manifest <- do.call(rbind, manifest_rows); rownames(manifest) <- NULL
  utils::write.csv(manifest, file.path(out_dir, "loupe_export_manifest.csv"), row.names = FALSE)
  manifest
}

# ---- Run / LSF log inspection ----
inspect_run_logs <- function(run_dir) {
  warnings_file <- file.path(run_dir, "warnings.log")
  warn_lines <- if (file.exists(warnings_file)) {
    ln <- readLines(warnings_file, warn = FALSE)
    ln[nzchar(trimws(ln))]
  } else character()

  lsf_failures <- character()
  log_dirs <- unique(c(file.path(run_dir, "logs"), file.path(dirname(run_dir), "logs")))
  for (ld in log_dirs) {
    if (!dir.exists(ld)) next
    log_files <- list.files(ld, pattern = "\\.(err|out)$", full.names = TRUE)
    for (lf in log_files) {
      txt <- tryCatch(readLines(lf, warn = FALSE), error = function(e) character())
      if (any(grepl("Exited with exit code|TERM_MEMLIMIT|TERM_RUNLIMIT|Execution halted", txt))) {
        lsf_failures <- c(lsf_failures, basename(lf))
      }
    }
  }
  list(warning_count = length(warn_lines), warnings = utils::head(warn_lines, 20L),
       lsf_failed_logs = unique(lsf_failures))
}

# ---- Orchestrate downstream analytics across all groups ----
run_downstream_analytics <- function(run_dir) {
  bundle <- readRDS(file.path(run_dir, "report_data.rds"))
  cfg <- bundle$config
  group_root <- file.path(run_dir, "groups")
  groups <- list.dirs(group_root, recursive = FALSE, full.names = FALSE)
  if (!length(groups)) abort("No analyzed groups found in ", run_dir)
  if (exists("run_ambient_doublet_diagnostics", mode = "function")) {
    run_ambient_doublet_diagnostics(run_dir)
  }
  summary_out <- list()
  for (g in groups) {
    gdir <- file.path(group_root, g)
    rds_path <- file.path(gdir, "seurat.rds")
    if (!file.exists(rds_path)) next
    obj <- readRDS(rds_path)
    if (exists("run_cell_state_qc", mode = "function")) {
      cs_res <- run_cell_state_qc(obj, cfg, file.path(gdir, "cell_state_qc"))
      obj <- cs_res$object
      atomic_rds(obj, rds_path)
    }
    if (exists("run_secondary_cluster_qc", mode = "function")) {
      run_secondary_cluster_qc(obj, file.path(gdir, "secondary_qc"))
    }
    if (exists("run_integration_audit", mode = "function")) {
      run_integration_audit(obj, cfg, file.path(gdir, "integration_audit"))
    }
    sig_res <- run_group_signatures(obj, cfg, file.path(gdir, "signatures"))
    comp_res <- run_group_composition(obj, cfg, file.path(gdir, "composition"))
    pb_res <- if (exists("run_group_pseudobulk_de", mode = "function")) {
      run_group_pseudobulk_de(obj, cfg, file.path(gdir, "pseudobulk_de"))
    } else list(results = data.frame())
    pw_res <- if (exists("run_group_pathways", mode = "function")) {
      run_group_pathways(pb_res$results, cfg, file.path(gdir, "pathways"))
    } else list(results = data.frame())
    loupe_res <- if (isTRUE(cfg$loupe$enabled)) run_group_loupe(obj, file.path(gdir, "loupe")) else data.frame()
    if (exists("run_group_exports", mode = "function")) {
      run_group_exports(obj, cfg, file.path(gdir, "exports"))
    }
    summary_out[[g]] <- list(
      signatures_scored = sum(sig_res$status$status == "scored", na.rm = TRUE),
      composition_tests = nrow(comp_res$results),
      pseudobulk_de_genes = nrow(pb_res$results),
      pathways_tested = nrow(pw_res$results),
      loupe_libraries = nrow(loupe_res)
    )
  }
  write_json(summary_out, file.path(run_dir, "analytics_summary.json"))
  write_reports(run_dir)
  invisible(summary_out)
}
