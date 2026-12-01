# ---- advanced_analytics.R ----
# Additional scRNA-seq translational & diagnostic modules:
#   1. Replicate-level pseudobulk DE (DESeq2 with log2-CPM linear fallback) & preranked pathways (fgsea)
#   2. Quantitative pre- vs post-integration audit (k-NN batch mixing & condition entropy)
#   3. Diagnostic cell-cycle (S / G2M) & tissue-dissociation stress scoring (human + mouse)
#   4. Ambient RNA, doublet rate & secondary per-cluster QC diagnostics
#   5. Deterministic subsampling for fast smoke-test mode (-t <fraction>)
#   6. Lightweight SeuratScope (seurat_slim.rds) & Python Scanpy/AnnData bundle exports

# ---- 1. Deterministic subsampling for fast smoke-test runs ----
subsample_imported_library <- function(dat, fraction, seed = 42L, min_cells = 60L) {
  if (is.null(fraction) || !is.finite(fraction) || fraction >= 1) return(dat)
  n_total <- ncol(dat$counts)
  n_keep <- min(n_total, max(as.integer(min_cells), as.integer(ceiling(n_total * fraction))))
  if (n_keep >= n_total) return(dat)
  set.seed(seed)
  keep_idx <- sort(sample.int(n_total, size = n_keep, replace = FALSE))
  keep_bc <- colnames(dat$counts)[keep_idx]
  dat$counts <- dat$counts[, keep_idx, drop = FALSE]
  dat$qc <- dat$qc[match(keep_bc, dat$qc$barcode), , drop = FALSE]
  dat$cell_metadata <- dat$cell_metadata[match(keep_bc, dat$cell_metadata$barcode), , drop = FALSE]
  dat
}

# ---- 2. Replicate-level pseudobulk DE & preranked pathways ----
aggregate_pseudobulk <- function(obj, assay = "RNA_observed", group_col = NULL, sample_col = "sample_id") {
  use_assay <- if (assay %in% names(obj@assays)) assay else "RNA"
  counts <- SeuratObject::LayerData(obj, assay = use_assay, layer = "counts")
  meta <- obj[[]]
  if (!sample_col %in% names(meta)) abort("Missing sample column for pseudobulk: ", sample_col)
  samples <- as.character(meta[[sample_col]])
  if (is.null(group_col)) {
    groups <- rep("all_cells", ncol(counts))
  } else {
    groups <- as.character(meta[[group_col]])
  }
  valid <- !is.na(samples) & nzchar(samples) & !is.na(groups) & nzchar(groups) & groups != "unassigned"
  counts <- counts[, valid, drop = FALSE]
  samples <- samples[valid]
  groups <- groups[valid]
  meta_sub <- meta[valid, , drop = FALSE]

  subsets <- list()
  for (g in sort(unique(groups))) {
    idx <- which(groups == g)
    s_vec <- samples[idx]
    u_s <- sort(unique(s_vec))
    cell_counts <- as.integer(table(factor(s_vec, levels = u_s)))
    names(cell_counts) <- u_s
    # Sparse indicator matrix (cells x samples) for exact fast summation
    ind <- Matrix::sparseMatrix(i = seq_along(idx), j = match(s_vec, u_s), x = 1,
                                dims = c(length(idx), length(u_s)), dimnames = list(NULL, u_s))
    pb <- as.matrix(counts[, idx, drop = FALSE] %*% ind)
    smeta <- meta_sub[idx, , drop = FALSE]
    smeta <- smeta[!duplicated(smeta[[sample_col]]), , drop = FALSE]
    rownames(smeta) <- as.character(smeta[[sample_col]])
    smeta <- smeta[u_s, , drop = FALSE]
    smeta$n_cells <- cell_counts[u_s]
    subsets[[g]] <- list(counts = pb, sample_meta = smeta, assay_used = use_assay)
  }
  subsets
}

check_design_covariates <- function(smeta, cond_col, covars, policy = "strict") {
  usable <- character()
  dropped <- character()
  for (cv in intersect(covars, names(smeta))) {
    vals <- smeta[[cv]]
    if (length(unique(vals)) < 2L) {
      dropped <- c(dropped, paste0(cv, " (single level)"))
      next
    }
    test_fml <- stats::as.formula(paste("~", paste(c(cond_col, usable, cv), collapse = " + ")))
    mm <- stats::model.matrix(test_fml, data = smeta)
    if (qr(mm)$rank < ncol(mm)) {
      if (policy == "strict") {
        return(list(ok = FALSE, covariates = character(),
                    reason = paste0("Confounded covariate under strict covariate_policy: ", cv)))
      }
      dropped <- c(dropped, paste0(cv, " (confounded)"))
    } else {
      usable <- c(usable, cv)
    }
  }
  list(ok = TRUE, covariates = usable, dropped = dropped, reason = "")
}

run_pseudobulk_de_subset <- function(pb_counts, smeta, cfg, subset_label, feature_meta = NULL) {
  cond_col <- cfg$pseudobulk_de$condition_col
  min_cells <- cfg$pseudobulk_de$min_cells_per_sample
  min_samples <- cfg$pseudobulk_de$min_samples_per_group
  min_sum <- cfg$pseudobulk_de$min_count_sum
  covars <- cfg$pseudobulk_de$covariates
  policy <- cfg$pseudobulk_de$covariate_policy

  skip_out <- function(reason) {
    list(
      status = data.frame(subset = subset_label, status = "skipped", reason = reason,
                          engine = NA_character_, n_samples = nrow(smeta), n_genes = 0L,
                          n_sig_fdr05 = 0L, stringsAsFactors = FALSE),
      results = data.frame()
    )
  }

  if (!cond_col %in% names(smeta)) return(skip_out(paste("Missing condition column:", cond_col)))
  keep_s <- smeta$n_cells >= min_cells
  smeta <- smeta[keep_s, , drop = FALSE]
  pb_counts <- pb_counts[, rownames(smeta), drop = FALSE]
  cond_tab <- table(smeta[[cond_col]])
  if (length(cond_tab) < 2L || any(cond_tab < min_samples)) {
    return(skip_out(paste0("Need >= 2 conditions with >= ", min_samples, " samples (>= ", min_cells,
                           " cells); observed: ", paste(paste0(names(cond_tab), "=", as.integer(cond_tab)), collapse = ", "))))
  }

  cond_levels <- sort(unique(as.character(smeta[[cond_col]])))
  ref <- cfg$pseudobulk_de$reference
  if (!is.null(ref) && ref %in% cond_levels) cond_levels <- c(ref, setdiff(cond_levels, ref))
  smeta[[cond_col]] <- factor(as.character(smeta[[cond_col]]), levels = cond_levels)

  cov_check <- check_design_covariates(smeta, cond_col, covars, policy = policy)
  if (!cov_check$ok) return(skip_out(cov_check$reason))
  usable_covars <- cov_check$covariates

  keep_g <- rowSums(pb_counts) >= min_sum
  pb_counts <- pb_counts[keep_g, , drop = FALSE]
  if (nrow(pb_counts) < 2L) return(skip_out("Fewer than 2 genes pass min_count_sum"))

  fml <- stats::as.formula(paste("~", paste(c(usable_covars, cond_col), collapse = " + ")))
  mm <- stats::model.matrix(fml, data = smeta)
  if (nrow(smeta) - ncol(mm) < 1L) return(skip_out("Insufficient residual degrees of freedom"))

  test_conds <- cond_levels[-1]
  use_deseq2 <- requireNamespace("DESeq2", quietly = TRUE) &&
    all(abs(pb_counts - round(pb_counts)) < 1e-6)
  engine <- if (use_deseq2) "DESeq2" else "lm_logcpm_fallback"

  res_list <- list()
  if (use_deseq2) {
    dds <- suppressMessages(DESeq2::DESeqDataSetFromMatrix(
      countData = round(pb_counts), colData = smeta, design = fml
    ))
    dds <- tryCatch(suppressMessages(DESeq2::DESeq(dds, quiet = TRUE)), error = function(e) NULL)
    if (is.null(dds)) return(skip_out("DESeq2 model fitting failed"))
    for (tc in test_conds) {
      r <- as.data.frame(DESeq2::results(dds, contrast = c(cond_col, tc, cond_levels[1])))
      r$gene <- rownames(r)
      r$subset <- subset_label
      r$contrast <- paste0(tc, "_vs_", cond_levels[1])
      r$engine <- engine
      res_list[[tc]] <- r[, c("subset", "contrast", "gene", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj", "engine")]
    }
  } else {
    lib_sizes <- pmax(1, colSums(pb_counts))
    logcpm <- log2(sweep(pb_counts, 2, lib_sizes, "/") * 1e6 + 1)
    for (tc in test_conds) {
      coef_name <- paste0(cond_col, tc)
      rows <- lapply(seq_len(nrow(logcpm)), function(gi) {
        df_lm <- smeta
        df_lm$y <- as.numeric(logcpm[gi, rownames(smeta)])
        fit <- stats::lm(stats::update(fml, y ~ .), data = df_lm)
        sm <- summary(fit)$coefficients
        if (!coef_name %in% rownames(sm)) return(NULL)
        data.frame(
          subset = subset_label,
          contrast = paste0(tc, "_vs_", cond_levels[1]),
          gene = rownames(logcpm)[gi],
          baseMean = mean(pb_counts[gi, ]),
          log2FoldChange = unname(sm[coef_name, "Estimate"]),
          lfcSE = unname(sm[coef_name, "Std. Error"]),
          stat = unname(sm[coef_name, "t value"]),
          pvalue = unname(sm[coef_name, "Pr(>|t|)"]),
          engine = engine,
          stringsAsFactors = FALSE
        )
      })
      df_tc <- do.call(rbind, rows)
      if (!is.null(df_tc) && nrow(df_tc)) {
        df_tc$padj <- stats::p.adjust(df_tc$pvalue, method = "BH")
        res_list[[tc]] <- df_tc
      }
    }
  }

  results <- if (length(res_list)) do.call(rbind, res_list) else data.frame()
  if (nrow(results)) {
    if (!is.null(feature_meta) && "symbol" %in% names(feature_meta)) {
      results$symbol <- ifelse(results$gene %in% rownames(feature_meta),
                               feature_meta[results$gene, "symbol"], results$gene)
    } else {
      results$symbol <- results$gene
    }
    results <- results[order(results$padj, results$pvalue), , drop = FALSE]
    rownames(results) <- NULL
  }
  status <- data.frame(
    subset = subset_label,
    status = if (nrow(results)) "completed" else "skipped",
    reason = if (nrow(results)) paste(cov_check$dropped, collapse = "; ") else "No testable genes",
    engine = engine,
    n_samples = nrow(smeta),
    n_genes = nrow(pb_counts),
    n_sig_fdr05 = sum(!is.na(results$padj) & results$padj < 0.05),
    stringsAsFactors = FALSE
  )
  list(status = status, results = results)
}

run_group_pseudobulk_de <- function(obj, cfg, out_dir) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  if (!isTRUE(cfg$pseudobulk_de$enabled)) {
    st <- data.frame(subset = NA_character_, status = "disabled",
                     reason = "pseudobulk_de.enabled is FALSE", engine = NA_character_,
                     n_samples = 0L, n_genes = 0L, n_sig_fdr05 = 0L, stringsAsFactors = FALSE)
    utils::write.csv(st, file.path(out_dir, "pseudobulk_de_status.csv"), row.names = FALSE)
    return(list(status = st, results = data.frame()))
  }
  assay <- cfg$pseudobulk_de$assay
  fmeta <- tryCatch(obj[["RNA"]][[]], error = function(e) NULL)
  active_col <- obj@misc$pipeline$active_clusters
  if (is.null(active_col) || !active_col %in% names(obj[[]])) active_col <- "seurat_clusters"

  pb_all <- aggregate_pseudobulk(obj, assay = assay, group_col = NULL)
  pb_clusters <- aggregate_pseudobulk(obj, assay = assay, group_col = active_col)
  names(pb_clusters) <- paste0("cluster_", names(pb_clusters))
  all_subsets <- c(pb_all, pb_clusters)

  if ("annotation_broad" %in% names(obj[[]]) &&
      any(obj$annotation_broad != "unassigned" & nzchar(as.character(obj$annotation_broad)))) {
    pb_ann <- aggregate_pseudobulk(obj, assay = assay, group_col = "annotation_broad")
    names(pb_ann) <- paste0("broad_", names(pb_ann))
    all_subsets <- c(all_subsets, pb_ann)
  }

  statuses <- list(); results <- list()
  for (nm in names(all_subsets)) {
    sub <- all_subsets[[nm]]
    out <- run_pseudobulk_de_subset(sub$counts, sub$sample_meta, cfg, nm, feature_meta = fmeta)
    statuses[[nm]] <- out$status
    if (nrow(out$results)) results[[nm]] <- out$results
  }
  status_df <- do.call(rbind, statuses); rownames(status_df) <- NULL
  results_df <- if (length(results)) do.call(rbind, results) else data.frame()
  utils::write.csv(status_df, file.path(out_dir, "pseudobulk_de_status.csv"), row.names = FALSE)
  if (nrow(results_df)) {
    rownames(results_df) <- NULL
    utils::write.csv(results_df, file.path(out_dir, "pseudobulk_de_results.csv"), row.names = FALSE)
    if (requireNamespace("ggplot2", quietly = TRUE)) {
      vdf <- results_df[is.finite(results_df$log2FoldChange) & is.finite(results_df$pvalue), , drop = FALSE]
      if (nrow(vdf)) {
        vdf$neg_log10_p <- -log10(pmax(vdf$pvalue, 1e-300))
        vdf$sig <- ifelse(!is.na(vdf$padj) & vdf$padj < 0.05, "FDR < 0.05", "ns")
        p <- ggplot2::ggplot(vdf, ggplot2::aes(x = log2FoldChange, y = neg_log10_p, colour = sig)) +
          ggplot2::geom_point(alpha = 0.65, size = 1.4) +
          ggplot2::scale_colour_manual(values = c("FDR < 0.05" = "#b2182b", "ns" = "#64748b"), name = NULL) +
          ggplot2::facet_wrap(~subset, scales = "free") +
          ggplot2::theme_minimal(base_size = 11) +
          ggplot2::theme(plot.title = ggplot2::element_text(face = "bold")) +
          ggplot2::labs(title = "Replicate-level pseudobulk DE volcano plots",
                        x = "log2 Fold Change", y = "-log10(p-value)")
        ggplot2::ggsave(file.path(out_dir, "pseudobulk_volcano.png"), p,
                        width = 10, height = max(4.5, 2.5 * ceiling(length(unique(vdf$subset)) / 3)),
                        dpi = 150, bg = "white", limitsize = FALSE)
      }
    }
  }
  # Sample-level PCA on whole-group pseudobulk
  if (length(pb_all) && ncol(pb_all[[1]]$counts) >= 3L && requireNamespace("ggplot2", quietly = TRUE)) {
    mat <- pb_all[[1]]$counts
    sm <- pb_all[[1]]$sample_meta
    lib <- pmax(1, colSums(mat))
    lcpm <- log2(sweep(mat, 2, lib, "/") * 1e6 + 1)
    rv <- apply(lcpm, 1, stats::var)
    top_g <- order(rv, decreasing = TRUE)[seq_len(min(500L, sum(rv > 0)))]
    if (length(top_g) >= 2L) {
      pca <- stats::prcomp(t(lcpm[top_g, , drop = FALSE]), scale. = FALSE)
      ve <- round(100 * (pca$sdev^2 / sum(pca$sdev^2)), 1)
      pdf_pca <- data.frame(
        PC1 = pca$x[, 1], PC2 = pca$x[, 2],
        sample_id = rownames(pca$x),
        condition = as.character(sm[rownames(pca$x), cfg$pseudobulk_de$condition_col]),
        stringsAsFactors = FALSE
      )
      p_pca <- ggplot2::ggplot(pdf_pca, ggplot2::aes(x = PC1, y = PC2, colour = condition, label = sample_id)) +
        ggplot2::geom_point(size = 3.2) +
        ggplot2::geom_text(vjust = -0.7, size = 3, show.legend = FALSE) +
        ggplot2::theme_minimal(base_size = 12) +
        ggplot2::theme(plot.title = ggplot2::element_text(face = "bold")) +
        ggplot2::labs(title = "Sample-level pseudobulk PCA",
                      x = paste0("PC1 (", ve[1], "%)"), y = paste0("PC2 (", ve[2], "%)"))
      ggplot2::ggsave(file.path(out_dir, "pseudobulk_pca.png"), p_pca, width = 7, height = 5, dpi = 150, bg = "white")
    }
  }
  list(status = status_df, results = results_df)
}

run_group_pathways <- function(de_results, cfg, out_dir) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  if (!isTRUE(cfg$pathways$enabled) || is.null(cfg$pathways$gmt_file)) {
    st <- data.frame(subset = NA_character_, status = "disabled",
                     reason = "pathways.enabled is FALSE or pathways.gmt_file not set",
                     engine = NA_character_, n_pathways = 0L, n_sig_fdr05 = 0L, stringsAsFactors = FALSE)
    utils::write.csv(st, file.path(out_dir, "pathway_status.csv"), row.names = FALSE)
    return(list(status = st, results = data.frame()))
  }
  if (!is.data.frame(de_results) || !nrow(de_results)) {
    st <- data.frame(subset = NA_character_, status = "skipped",
                     reason = "No pseudobulk DE results available for pathway enrichment",
                     engine = NA_character_, n_pathways = 0L, n_sig_fdr05 = 0L, stringsAsFactors = FALSE)
    utils::write.csv(st, file.path(out_dir, "pathway_status.csv"), row.names = FALSE)
    return(list(status = st, results = data.frame()))
  }
  gmt <- read_gmt(cfg$pathways$gmt_file)
  use_fgsea <- requireNamespace("fgsea", quietly = TRUE)
  engine <- if (use_fgsea) "fgseaMultilevel" else "wilcox_rank_fallback"

  statuses <- list(); res_list <- list()
  keys <- unique(de_results[, c("subset", "contrast"), drop = FALSE])
  for (i in seq_len(nrow(keys))) {
    sub_nm <- keys$subset[i]; ctr <- keys$contrast[i]
    sub <- de_results[de_results$subset == sub_nm & de_results$contrast == ctr & is.finite(de_results$stat), , drop = FALSE]
    if (!nrow(sub)) next
    gene_col <- if ("symbol" %in% names(sub)) sub$symbol else sub$gene
    # Deduplicate by keeping largest |stat| per symbol
    ord <- order(abs(sub$stat), decreasing = TRUE)
    sub <- sub[ord, , drop = FALSE]; gene_col <- gene_col[ord]
    keep <- !duplicated(gene_col) & nzchar(gene_col)
    ranks <- stats::setNames(sub$stat[keep], gene_col[keep])
    ranks <- sort(ranks, decreasing = TRUE)

    if (use_fgsea) {
      set.seed(cfg$seed)
      fg <- suppressWarnings(fgsea::fgseaMultilevel(
        pathways = gmt, stats = ranks,
        minSize = cfg$pathways$min_size, maxSize = cfg$pathways$max_size
      ))
      df <- as.data.frame(fg[, c("pathway", "pval", "padj", "ES", "NES", "size")])
      names(df)[names(df) == "pval"] <- "pvalue"
    } else {
      pw_rows <- list()
      for (pw in names(gmt)) {
        in_set <- intersect(gmt[[pw]], names(ranks))
        if (length(in_set) < cfg$pathways$min_size || length(in_set) > cfg$pathways$max_size) next
        out_set <- setdiff(names(ranks), in_set)
        if (!length(out_set)) next
        wt <- suppressWarnings(stats::wilcox.test(ranks[in_set], ranks[out_set]))
        nes <- (mean(ranks[in_set]) - mean(ranks[out_set])) / max(stats::sd(ranks), 1e-6)
        pw_rows[[pw]] <- data.frame(pathway = pw, pvalue = wt$p.value, ES = nes, NES = nes,
                                    size = length(in_set), stringsAsFactors = FALSE)
      }
      df <- if (length(pw_rows)) do.call(rbind, pw_rows) else data.frame()
      if (nrow(df)) df$padj <- stats::p.adjust(df$pvalue, method = "BH")
    }
    if (nrow(df)) {
      df$subset <- sub_nm; df$contrast <- ctr; df$engine <- engine
      df <- df[order(df$padj, df$pvalue), , drop = FALSE]
      res_list[[paste(sub_nm, ctr, sep = "_")]] <- df
    }
    statuses[[paste(sub_nm, ctr, sep = "_")]] <- data.frame(
      subset = paste(sub_nm, ctr, sep = " | "),
      status = if (nrow(df)) "completed" else "skipped",
      reason = if (nrow(df)) "" else "No gene sets met min_size/max_size overlap",
      engine = engine, n_pathways = nrow(df),
      n_sig_fdr05 = if (nrow(df)) sum(!is.na(df$padj) & df$padj < 0.05) else 0L,
      stringsAsFactors = FALSE
    )
  }
  status_df <- if (length(statuses)) do.call(rbind, statuses) else data.frame(
    subset = NA_character_, status = "skipped", reason = "No ranked statistics available",
    engine = engine, n_pathways = 0L, n_sig_fdr05 = 0L, stringsAsFactors = FALSE)
  results_df <- if (length(res_list)) do.call(rbind, res_list) else data.frame()
  rownames(status_df) <- NULL
  utils::write.csv(status_df, file.path(out_dir, "pathway_status.csv"), row.names = FALSE)
  if (nrow(results_df)) {
    rownames(results_df) <- NULL
    utils::write.csv(results_df, file.path(out_dir, "pathway_results.csv"), row.names = FALSE)
  }
  list(status = status_df, results = results_df)
}

# ---- 3. Quantitative pre- vs post-integration audit (k-NN entropy) ----
compute_knn_entropy <- function(emb, labels, k = 30L, max_cells = 3000L, seed = 42L) {
  labels <- as.character(labels)
  u_lab <- unique(labels[!is.na(labels)])
  if (length(u_lab) < 2L || nrow(emb) < 4L) {
    return(list(median = NA_real_, mean = NA_real_, n_cells = nrow(emb)))
  }
  n <- nrow(emb)
  if (n > max_cells) {
    set.seed(seed)
    idx <- sort(sample.int(n, max_cells))
    emb <- emb[idx, , drop = FALSE]
    labels <- labels[idx]
    n <- max_cells
  }
  k_use <- min(as.integer(k), n - 1L)
  max_ent <- log(length(u_lab))
  if (requireNamespace("RANN", quietly = TRUE)) {
    nn <- RANN::nn2(emb, k = k_use + 1L)$nn.idx[, -1L, drop = FALSE]
  } else {
    dmat <- as.matrix(stats::dist(emb))
    nn <- t(apply(dmat, 1, function(r) order(r)[seq.int(2L, k_use + 1L)]))
  }
  ent <- vapply(seq_len(n), function(i) {
    p <- table(labels[nn[i, ]]) / k_use
    -sum(p * log(p)) / max_ent
  }, numeric(1))
  list(median = stats::median(ent), mean = mean(ent), n_cells = n)
}

run_integration_audit <- function(obj, cfg, out_dir) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  if (!isTRUE(cfg$integration_audit$enabled)) {
    return(data.frame())
  }
  batch_col <- cfg$integration$batch_variable
  meta <- obj[[]]
  k <- cfg$integration_audit$k_neighbors
  reds <- intersect(c("pca", "integrated.harmony", "integrated.rpca"), names(obj@reductions))
  rows <- list()
  for (r in reds) {
    emb <- SeuratObject::Embeddings(obj[[r]])
    b_ent <- if (batch_col %in% names(meta)) compute_knn_entropy(emb, meta[[batch_col]], k = k, seed = cfg$seed) else list(median = NA_real_, mean = NA_real_, n_cells = nrow(emb))
    c_ent <- if ("condition" %in% names(meta)) compute_knn_entropy(emb, meta$condition, k = k, seed = cfg$seed) else list(median = NA_real_, mean = NA_real_, n_cells = nrow(emb))
    rows[[r]] <- data.frame(
      reduction = r,
      batch_variable = batch_col,
      batch_entropy_median = b_ent$median,
      batch_entropy_mean = b_ent$mean,
      condition_entropy_median = c_ent$median,
      n_cells_evaluated = b_ent$n_cells,
      stringsAsFactors = FALSE
    )
  }
  audit <- if (length(rows)) do.call(rbind, rows) else data.frame()
  rownames(audit) <- NULL
  utils::write.csv(audit, file.path(out_dir, "integration_audit.csv"), row.names = FALSE)

  # Side-by-side UMAP comparison when baseline + integrated UMAPs exist
  umap_reds <- intersect(c("umap.baseline", "umap.harmony", "umap.rpca"), names(obj@reductions))
  if (length(umap_reds) && batch_col %in% names(meta) && requireNamespace("ggplot2", quietly = TRUE)) {
    plot_dfs <- lapply(umap_reds, function(ur) {
      emb <- SeuratObject::Embeddings(obj[[ur]])
      data.frame(UMAP_1 = emb[, 1], UMAP_2 = emb[, 2],
                 batch = as.character(meta[[batch_col]]),
                 reduction = ur, stringsAsFactors = FALSE)
    })
    pdf <- do.call(rbind, plot_dfs)
    p <- ggplot2::ggplot(pdf, ggplot2::aes(x = UMAP_1, y = UMAP_2, colour = batch)) +
      ggplot2::geom_point(alpha = 0.55, size = 0.7) +
      ggplot2::facet_wrap(~reduction, scales = "free") +
      ggplot2::theme_minimal(base_size = 11) +
      ggplot2::theme(plot.title = ggplot2::element_text(face = "bold")) +
      ggplot2::labs(title = paste("Integration audit by", batch_col), colour = batch_col)
    ggplot2::ggsave(file.path(out_dir, "integration_audit_umap.png"), p,
                    width = 5.5 * length(umap_reds), height = 4.8, dpi = 150, bg = "white", limitsize = FALSE)
  }
  audit
}

# ---- 4. Diagnostic cell-cycle & tissue-dissociation stress scoring ----
cell_state_gene_sets <- function(species = "human") {
  s_human <- c("MCM5", "PCNA", "TYMS", "FEN1", "MCM2", "MCM4", "RRM1", "UNG", "GINS2", "MCM6",
               "CDCA7", "DTL", "PRIM1", "UHRF1", "HELLS", "RFC2", "RPA2", "NASP", "RAD51AP1",
               "GMNN", "WDR76", "SLBP", "CCNE2", "UBR7", "POLD3", "MSH2", "ATAD2", "RAD51",
               "RRM2", "CDC45", "CDC6", "EXO1", "TIPIN", "DSCC1", "BLM", "CASP8AP2", "USP1",
               "CLSPN", "POLA1", "CHAF1B", "BRIP1", "E2F8")
  g2m_human <- c("HMGB2", "CDK1", "NUSAP1", "UBE2C", "BIRC5", "TPX2", "TOP2A", "NDC80", "CKS2",
                 "NUF2", "CKS1B", "MKI67", "TMPO", "CENPF", "TACC3", "SMC4", "CCNB2", "CKAP2L",
                 "CKAP2", "AURKB", "BUB1", "KIF11", "ANP32E", "TUBB4B", "GTSE1", "KIF20B",
                 "HJURP", "CDCA3", "CDC20", "TTK", "CDC25C", "KIF2C", "RANGAP1", "NCAPD2",
                 "DLGAP5", "CDCA2", "CDCA8", "ECT2", "KIF23", "HMMR", "AURKA", "PSRC1", "ANLN",
                 "LBR", "CKAP5", "CENPE", "CTCF", "NEK2", "G2E3", "GAS2L3", "CBX5", "CENPA")
  stress_human <- c("FOS", "FOSB", "JUN", "JUNB", "JUND", "ATF3", "EGR1", "HSPA1A", "HSPA1B",
                    "HSP90AA1", "HSP90AB1", "HSPB1", "DNAJB1", "IER2", "ZFP36", "DUSP1",
                    "SOCS3", "NFKBIA", "BTG2", "RHOB")
  to_species <- function(v) if (identical(species, "mouse")) paste0(substr(v, 1, 1), tolower(substr(v, 2, nchar(v)))) else v
  list(S_Phase = to_species(s_human), G2M_Phase = to_species(g2m_human), Dissociation_Stress = to_species(stress_human))
}

run_cell_state_qc <- function(obj, cfg, out_dir) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  if (!isTRUE(cfg$cell_state_qc$enabled)) return(list(object = obj, summary = data.frame()))
  sp <- if ("species" %in% names(obj[[]])) as.character(obj$species[1]) else "human"
  sets <- cell_state_gene_sets(sp)
  scored <- score_gene_signatures(obj, sets, assay = "RNA", min_genes = 2L, ctrl = 30L, seed = cfg$seed)
  sc <- scored$scores
  rownames(sc) <- sc$cell_id
  if ("S_Phase" %in% names(sc)) obj$S_score <- sc[colnames(obj), "S_Phase"] else obj$S_score <- NA_real_
  if ("G2M_Phase" %in% names(sc)) obj$G2M_score <- sc[colnames(obj), "G2M_Phase"] else obj$G2M_score <- NA_real_
  obj$cc_phase <- ifelse(is.na(obj$S_score) | is.na(obj$G2M_score), "Unscored",
    ifelse(obj$S_score <= 0 & obj$G2M_score <= 0, "G1",
      ifelse(obj$S_score > obj$G2M_score, "S", "G2M")))
  if ("Dissociation_Stress" %in% names(sc)) {
    st_val <- sc[colnames(obj), "Dissociation_Stress"]
    obj$dissociation_stress_score <- st_val
    cutoff <- stats::median(st_val, na.rm = TRUE) + 2 * stats::mad(st_val, na.rm = TRUE)
    obj$dissociation_stress_flag <- is.finite(st_val) & st_val > cutoff
  } else {
    obj$dissociation_stress_score <- NA_real_
    obj$dissociation_stress_flag <- FALSE
  }

  active_col <- obj@misc$pipeline$active_clusters
  if (is.null(active_col) || !active_col %in% names(obj[[]])) active_col <- "seurat_clusters"
  meta <- obj[[]]
  cl <- as.character(meta[[active_col]])
  rows <- lapply(sort(unique(cl)), function(lv) {
    sub <- meta[cl == lv, , drop = FALSE]
    data.frame(
      cluster = lv, n_cells = nrow(sub),
      pct_G1 = round(100 * mean(sub$cc_phase == "G1"), 1),
      pct_S = round(100 * mean(sub$cc_phase == "S"), 1),
      pct_G2M = round(100 * mean(sub$cc_phase == "G2M"), 1),
      median_stress_score = round(stats::median(sub$dissociation_stress_score, na.rm = TRUE), 3),
      pct_stress_flagged = round(100 * mean(isTRUE_vec(sub$dissociation_stress_flag)), 1),
      stringsAsFactors = FALSE
    )
  })
  summary_df <- do.call(rbind, rows)
  utils::write.csv(scored$status, file.path(out_dir, "cell_state_qc_status.csv"), row.names = FALSE)
  utils::write.csv(summary_df, file.path(out_dir, "cell_state_qc_by_cluster.csv"), row.names = FALSE)
  list(object = obj, summary = summary_df)
}

isTRUE_vec <- function(x) !is.na(x) & as.logical(x)

# ---- 5. Ambient RNA, doublet & secondary per-cluster QC diagnostics ----
run_secondary_cluster_qc <- function(obj, out_dir) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  meta <- obj[[]]
  active_col <- obj@misc$pipeline$active_clusters
  if (is.null(active_col) || !active_col %in% names(meta)) active_col <- "seurat_clusters"
  cl <- as.character(meta[[active_col]])

  cnt_col <- if ("corrected_n_counts" %in% names(meta)) "corrected_n_counts" else "nCount_RNA"
  feat_col <- if ("corrected_n_features" %in% names(meta)) "corrected_n_features" else "nFeature_RNA"
  mt_col <- if ("corrected_percent_mt" %in% names(meta)) "corrected_percent_mt" else if ("percent_mt" %in% names(meta)) "percent_mt" else NULL

  rows <- lapply(sort(unique(cl)), function(lv) {
    sub <- meta[cl == lv, , drop = FALSE]
    data.frame(
      cluster = lv, n_cells = nrow(sub),
      median_umis = round(stats::median(sub[[cnt_col]], na.rm = TRUE), 1),
      median_genes = round(stats::median(sub[[feat_col]], na.rm = TRUE), 1),
      median_mt_pct = if (!is.null(mt_col)) round(stats::median(sub[[mt_col]], na.rm = TRUE), 2) else NA_real_,
      median_contamination = if ("contamination" %in% names(sub)) round(stats::median(sub$contamination, na.rm = TRUE), 4) else NA_real_,
      median_doublet_score = if ("doublet_score" %in% names(sub)) round(stats::median(sub$doublet_score, na.rm = TRUE), 4) else NA_real_,
      pct_high_features_review = if ("high_features_review" %in% names(sub)) round(100 * mean(isTRUE_vec(sub$high_features_review)), 1) else NA_real_,
      stringsAsFactors = FALSE
    )
  })
  summary_df <- do.call(rbind, rows)
  utils::write.csv(summary_df, file.path(out_dir, "cluster_qc_summary.csv"), row.names = FALSE)

  if (requireNamespace("ggplot2", quietly = TRUE)) {
    long_parts <- list(
      data.frame(cluster = cl, metric = "UMIs (log10)", value = log10(pmax(1, meta[[cnt_col]])), stringsAsFactors = FALSE),
      data.frame(cluster = cl, metric = "Detected genes", value = meta[[feat_col]], stringsAsFactors = FALSE)
    )
    if (!is.null(mt_col)) long_parts[[length(long_parts) + 1L]] <- data.frame(cluster = cl, metric = "Mito %", value = meta[[mt_col]], stringsAsFactors = FALSE)
    if ("contamination" %in% names(meta) && any(is.finite(meta$contamination))) {
      long_parts[[length(long_parts) + 1L]] <- data.frame(cluster = cl, metric = "Ambient contamination", value = meta$contamination, stringsAsFactors = FALSE)
    }
    ldf <- do.call(rbind, long_parts)
    p <- ggplot2::ggplot(ldf, ggplot2::aes(x = factor(cluster, levels = sort(unique(cl))), y = value)) +
      ggplot2::geom_boxplot(fill = "#93c5fd", colour = "#1e3a5f", outlier.size = 0.5, outlier.alpha = 0.4) +
      ggplot2::facet_wrap(~metric, scales = "free_y", ncol = 2) +
      ggplot2::theme_minimal(base_size = 11) +
      ggplot2::theme(plot.title = ggplot2::element_text(face = "bold")) +
      ggplot2::labs(title = "Secondary per-cluster QC distributions", x = "Cluster", y = NULL)
    ggplot2::ggsave(file.path(out_dir, "cluster_qc_boxplots.png"), p, width = 10, height = 6.5, dpi = 150, bg = "white")
  }
  summary_df
}

run_ambient_doublet_diagnostics <- function(run_dir) {
  lib_root <- file.path(run_dir, "libraries")
  if (!dir.exists(lib_root)) return(data.frame())
  libs <- sort(list.dirs(lib_root, recursive = FALSE, full.names = FALSE))
  rows <- list()
  for (lib in libs) {
    lp <- file.path(lib_root, lib, "cell_ledger.csv")
    if (!file.exists(lp)) next
    led <- utils::read.csv(lp, stringsAsFactors = FALSE)
    assessed <- sum(isTRUE_vec(led$preliminary_pass))
    dbl <- sum(led$doublet_class == "doublet", na.rm = TRUE)
    obs_rate <- if (assessed > 0) 100 * dbl / assessed else NA_real_
    exp_rate <- if (assessed > 0) round(0.8 * (assessed / 1000), 2) else NA_real_
    rows[[lib]] <- data.frame(
      library_id = lib,
      ambient_method = if ("ambient_method" %in% names(led)) led$ambient_method[1] else NA_character_,
      assessed_cells = assessed,
      median_contamination = round(stats::median(led$contamination, na.rm = TRUE), 4),
      p90_contamination = round(as.numeric(stats::quantile(led$contamination, 0.9, na.rm = TRUE)), 4),
      observed_doublet_pct = round(obs_rate, 2),
      expected_10x_doublet_pct = exp_rate,
      stringsAsFactors = FALSE
    )
  }
  if (!length(rows)) return(data.frame())
  df <- do.call(rbind, rows); rownames(df) <- NULL
  utils::write.csv(df, file.path(run_dir, "ambient_doublet_summary.csv"), row.names = FALSE)
  df
}

# ---- 6. Lightweight SeuratScope & Python Scanpy/AnnData bundle exports ----
run_group_exports <- function(obj, cfg, out_dir) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  written <- character()
  if (isTRUE(cfg$export$seurat_slim)) {
    slim <- obj
    # Strip heavy scale.data layers and intermediate graphs for fast SeuratScope loading
    for (a in names(slim@assays)) {
      if ("scale.data" %in% SeuratObject::Layers(slim[[a]])) {
        slim[[a]]@layers[["scale.data"]] <- NULL
      }
    }
    slim@graphs <- list()
    slim_path <- file.path(out_dir, "seurat_slim.rds")
    atomic_rds(slim, slim_path)
    written <- c(written, slim_path)
  }
  if (isTRUE(cfg$export$scanpy_bundle)) {
    bdir <- file.path(out_dir, "scanpy_bundle")
    dir.create(bdir, recursive = TRUE, showWarnings = FALSE)
    write_mtx_gz <- function(mat, path) {
      tmp <- tempfile(fileext = ".mtx")
      on.exit(unlink(tmp), add = TRUE)
      Matrix::writeMM(methods::as(mat, "CsparseMatrix"), tmp)
      con_in <- file(tmp, "rb"); on.exit(close(con_in), add = TRUE)
      con_out <- gzfile(path, "wb"); on.exit(close(con_out), add = TRUE)
      writeBin(readBin(con_in, "raw", file.info(tmp)$size), con_out)
    }
    rna_counts <- SeuratObject::LayerData(obj, assay = "RNA", layer = "counts")
    write_mtx_gz(rna_counts, file.path(bdir, "matrix_rna.mtx.gz"))
    if ("RNA_observed" %in% names(obj@assays)) {
      obs_counts <- SeuratObject::LayerData(obj, assay = "RNA_observed", layer = "counts")
      write_mtx_gz(obs_counts, file.path(bdir, "matrix_observed.mtx.gz"))
    }
    fmeta <- tryCatch(obj[["RNA"]][[]], error = function(e) data.frame(row.names = rownames(rna_counts)))
    feat_df <- data.frame(
      seurat_id = rownames(rna_counts),
      feature_id = if ("feature_id" %in% names(fmeta)) fmeta[rownames(rna_counts), "feature_id"] else rownames(rna_counts),
      symbol = if ("symbol" %in% names(fmeta)) fmeta[rownames(rna_counts), "symbol"] else rownames(rna_counts),
      stringsAsFactors = FALSE
    )
    fcon <- gzfile(file.path(bdir, "features.tsv.gz"), "w")
    utils::write.table(feat_df, fcon, sep = "\t", quote = FALSE, row.names = FALSE)
    close(fcon)

    obs_df <- obj[[]]
    obs_df$cell_id <- rownames(obs_df)
    active_col <- obj@misc$pipeline$active_clusters
    umap_red <- if (!is.null(active_col)) paste0("umap.", sub("_clusters$", "", active_col)) else grep("^umap", names(obj@reductions), value = TRUE)[1]
    if (!is.null(umap_red) && !is.na(umap_red) && umap_red %in% names(obj@reductions)) {
      emb <- SeuratObject::Embeddings(obj[[umap_red]])
      obs_df$UMAP_1 <- emb[rownames(obs_df), 1]
      obs_df$UMAP_2 <- emb[rownames(obs_df), 2]
    }
    ocon <- gzfile(file.path(bdir, "obs.csv.gz"), "w")
    utils::write.csv(obs_df, ocon, row.names = FALSE)
    close(ocon)

    py_helper <- c(
      "\"\"\"Load a scrna-pipeline scanpy_bundle into an AnnData object.\"\"\"",
      "from pathlib import Path",
      "import anndata as ad",
      "import pandas as pd",
      "from scipy.io import mmread",
      "",
      "def load_anndata(bundle_dir: str) -> ad.AnnData:",
      "    p = Path(bundle_dir)",
      "    X = mmread(p / 'matrix_rna.mtx.gz').T.tocsr()",
      "    obs = pd.read_csv(p / 'obs.csv.gz').set_index('cell_id')",
      "    var = pd.read_csv(p / 'features.tsv.gz', sep='\\t').set_index('seurat_id')",
      "    adata = ad.AnnData(X=X, obs=obs, var=var)",
      "    obs_mtx = p / 'matrix_observed.mtx.gz'",
      "    if obs_mtx.exists():",
      "        adata.layers['observed_counts'] = mmread(obs_mtx).T.tocsr()",
      "    if {'UMAP_1', 'UMAP_2'}.issubset(obs.columns):",
      "        adata.obsm['X_umap'] = obs[['UMAP_1', 'UMAP_2']].to_numpy()",
      "    return adata"
    )
    writeLines(py_helper, file.path(bdir, "load_anndata.py"))
    written <- c(written, bdir)
  }
  written
}
