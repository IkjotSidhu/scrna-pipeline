html_escape <- function(x) {
  x <- gsub("&", "&amp;", as.character(x), fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  gsub(">", "&gt;", x, fixed = TRUE)
}
html_table <- function(x, limit = 100L) {
  if (!nrow(x)) return("<p>No rows.</p>")
  x <- head(x, limit)
  paste0("<table><thead><tr>", paste0("<th>", html_escape(names(x)), "</th>", collapse = ""),
    "</tr></thead><tbody>", paste(apply(x, 1, function(r)
      paste0("<tr>", paste0("<td>", html_escape(r), "</td>", collapse = ""), "</tr>")), collapse = ""), "</tbody></table>")
}
retention_table <- function(summary) {
  required <- c("library_id", "input_cells", "assessed", "predicted_doublets", "retained")
  for (column in setdiff(required, names(summary))) summary[[column]] <- NA_real_
  out <- summary[, required, drop = FALSE]
  out$assessed_percent <- 100 * out$assessed / out$input_cells
  out$doublet_percent <- 100 * out$predicted_doublets / out$assessed
  out$retained_percent <- 100 * out$retained / out$input_cells
  integer_columns <- c("input_cells", "assessed", "predicted_doublets", "retained")
  out[integer_columns] <- lapply(out[integer_columns], function(x)
    ifelse(is.na(x), "Unavailable", format(round(x), big.mark = ",", scientific = FALSE, trim = TRUE)))
  percentage_columns <- c("assessed_percent", "doublet_percent", "retained_percent")
  out[percentage_columns] <- lapply(out[percentage_columns], function(x)
    ifelse(is.na(x), "Unavailable", paste0(format(round(x, 1), nsmall = 1, trim = TRUE), "%")))
  names(out) <- c("Dataset", "Called cells", "Assessed after basic QC", "Predicted doublets",
    "Retained singlets", "Assessed (% called)", "Doublets (% assessed)", "Retained (% called)")
  out
}
qc_policy_table <- function(cfg) {
  if (is.null(cfg$qc)) return(data.frame())
  rules <- data.frame(
    Check = c("Minimum UMIs", "Minimum detected genes", "Mitochondrial RNA", "High detected genes", "Doublets"),
    Setting = c(paste0("< ", cfg$qc$min_counts, " UMIs"),
      paste0("< ", cfg$qc$min_features, " genes"),
      paste0("> ", cfg$qc$max_mt_percent, "% mitochondrial RNA"),
      paste0("> ", cfg$qc$high_features_review, " genes"),
      "scDblFinder prediction"),
    Action = c("Remove", "Remove", "Remove", "Review only", "Remove"),
    stringsAsFactors = FALSE
  )
  rules
}
quality_flag_table <- function(summary) {
  required <- c("library_id", "assessed", "high_features_review", "high_mt")
  if (length(setdiff(required, names(summary)))) return(data.frame())
  out <- summary[, required, drop = FALSE]
  for (column in c("high_features_review", "high_mt")) {
    out[[paste0(column, "_percent")]] <- 100 * out[[column]] / out$assessed
  }
  out <- out[, c("library_id", "high_features_review", "high_features_review_percent", "high_mt", "high_mt_percent")]
  out$high_features_review <- format(round(out$high_features_review), big.mark = ",", scientific = FALSE, trim = TRUE)
  out$high_mt <- format(round(out$high_mt), big.mark = ",", scientific = FALSE, trim = TRUE)
  for (column in c("high_features_review_percent", "high_mt_percent")) {
    out[[column]] <- ifelse(is.na(out[[column]]), "Unavailable",
      paste0(format(round(out[[column]], 1), nsmall = 1, trim = TRUE), "%"))
  }
  names(out) <- c("Dataset", "High-gene review flags", "High-gene flags (% assessed)",
    "High-mito failures", "High-mito failures (% assessed)")
  out
}
qc_comparison_table <- function(qc) {
  required <- c("library_id", "stage", "n_counts", "n_features")
  if (length(setdiff(required, names(qc)))) stop("QC report data are missing required columns", call. = FALSE)
  if (!"dataset_role" %in% names(qc)) qc$dataset_role <- "unspecified"
  if (!"tissue" %in% names(qc)) qc$tissue <- "unspecified"
  selected_stage <- if ("retained" %in% qc$stage) "retained" else "original"
  qc <- qc[qc$stage == selected_stage, , drop = FALSE]
  groups <- split(qc, qc$library_id, drop = TRUE)
  out <- do.call(rbind, lapply(groups, function(x) data.frame(
    dataset = x$library_id[1], role = x$dataset_role[1], tissue = x$tissue[1],
    cells = nrow(x),
    mean_counts = mean(x$n_counts), median_counts = median(x$n_counts),
    mean_features = mean(x$n_features), median_features = median(x$n_features),
    mean_mt_percent = mean(x$percent_mt), median_mt_percent = median(x$percent_mt))))
  out <- out[order(out$dataset), , drop = FALSE]
  numeric <- c("cells", "mean_counts", "median_counts", "mean_features", "median_features")
  out[numeric] <- lapply(out[numeric], function(x) format(round(x), big.mark = ",", scientific = FALSE, trim = TRUE))
  out[c("mean_mt_percent", "median_mt_percent")] <- lapply(out[c("mean_mt_percent", "median_mt_percent")],
    function(x) format(round(x, 1), nsmall = 1, trim = TRUE))
  rownames(out) <- NULL
  names(out) <- c("Dataset", "Role", "Tissue", "Final singlets", "Mean counts", "Median counts",
                  "Mean features", "Median features", "Mean mito %", "Median mito %")
  out
}
cellranger_qc_table <- function(metrics) {
  wanted <- c("Cells", "Mean reads per cell", "Median UMI counts per cell",
    "Median genes per cell", "Sequencing saturation", "Confidently mapped reads in cells",
    "Valid barcodes", "Q30 barcodes", "Q30 UMI", "Q30 RNA read")
  if (!nrow(metrics) || !all(c("library_id", "metric_name", "metric_value") %in% names(metrics)))
    return(data.frame())
  x <- metrics[metrics$metric_name %in% wanted, , drop = FALSE]
  if ("library_type" %in% names(x)) x <- x[x$library_type %in% c("", "Gene Expression"), , drop = FALSE]
  if (!nrow(x)) return(data.frame())
  x$metric_rank <- match(x$metric_name, wanted)
  x$category_rank <- ifelse(x$category == "Cells", 0L, 1L)
  x <- x[order(x$library_id, x$metric_rank, x$category_rank), , drop = FALSE]
  x <- x[!duplicated(x[c("library_id", "metric_name")]), c("library_id", "metric_name", "metric_value"), drop = FALSE]
  names(x) <- c("Dataset", "Cell Ranger metric", "Value")
  rownames(x) <- NULL
  x
}
write_reports <- function(run_dir, data_file = "report_data.rds", plot_dir = "plots") {
  need("jsonlite")
  bundle <- readRDS(file.path(run_dir, data_file))
  qc <- bundle$qc
  manifest_path <- file.path(run_dir, "samples.csv")
  legacy_role <- if (grepl("benchmark", bundle$project, ignore.case = TRUE)) "public_benchmark" else "study"
  if ((!"dataset_role" %in% names(qc) || !"tissue" %in% names(qc)) && file.exists(manifest_path)) {
    manifest <- utils::read.csv(manifest_path, stringsAsFactors = FALSE)
    match_row <- match(qc$library_id, manifest$library_id)
    if (!"dataset_role" %in% names(qc))
      qc$dataset_role <- if ("dataset_role" %in% names(manifest)) manifest$dataset_role[match_row] else legacy_role
    if (!"tissue" %in% names(qc)) qc$tissue <- manifest$tissue[match_row]
  }
  qc$library_id <- factor(qc$library_id)
  comparison <- qc_comparison_table(qc)
  retention <- retention_table(bundle$summary)
  policy <- qc_policy_table(bundle$config)
  flags <- quality_flag_table(bundle$summary)
  utils::write.csv(comparison, file.path(run_dir, "qc_comparison.csv"), row.names = FALSE)
  utils::write.csv(retention, file.path(run_dir, "cell_retention.csv"), row.names = FALSE)
  if (nrow(policy)) utils::write.csv(policy, file.path(run_dir, "qc_policy.csv"), row.names = FALSE)
  if (nrow(flags)) utils::write.csv(flags, file.path(run_dir, "quality_flags.csv"), row.names = FALSE)
  cellranger <- if (!is.null(bundle$cellranger_metrics)) bundle$cellranger_metrics else data.frame()
  cellranger_qc <- cellranger_qc_table(cellranger)
  if (nrow(cellranger_qc)) utils::write.csv(cellranger_qc, file.path(run_dir, "cellranger_qc.csv"), row.names = FALSE)
  status <- jsonlite::read_json(file.path(run_dir, "status.json"), simplifyVector = TRUE)
  header <- function(title) paste0('<!doctype html><html><head><meta charset="utf-8"><title>', title, '</title>',
    '<style>body{font:16px system-ui;max-width:1100px;margin:40px auto;padding:0 24px;color:#192b3b}table{border-collapse:collapse;width:100%;font-size:13px}th,td{padding:9px;border-bottom:1px solid #ddd;text-align:left}img{max-width:100%}code{background:#eee;padding:2px}h2{margin-top:38px}.note{background:#eff5fa;padding:16px}.warn{background:#fff4dc;padding:16px}</style></head><body>')
  technical <- paste0(header("Single-cell bioinformatics report"),
    '<h1>', html_escape(bundle$project), '</h1><p>Run status: <strong>', html_escape(status$status), '</strong></p>',
    '<div class="note">', if (bundle$mode == "qc") 'Input inspection only. Ambient correction and doublet removal have not run. This is not a final analysis.' else
      'Mandatory ambient correction and doublet removal completed. These are computational estimates, not proof that every contaminant or doublet was removed. Review diagnostics before biological interpretation.', '</div>',
    '<h2>Cell retention through filtering</h2><p>This shows how many Cell Ranger-called cells remain after basic QC, doublet assessment, and final filtering. Download the table as <a href="cell_retention.csv">CSV</a>.</p>',
    html_table(retention),
    '<p>Retained cells passed the configured QC rules and were classified as singlets. Ambient correction and doublet calls are estimates that should be reviewed in the saved cell-level files.</p>',
    if (nrow(policy)) paste0('<h2>QC policy used for this run</h2><p>These are explicit starting rules, saved with the run so they can be reviewed and changed. The high-gene rule is diagnostic only; it does not remove cells. Download the table as <a href="qc_policy.csv">CSV</a>.</p>', html_table(policy)) else '',
    if (nrow(flags)) paste0('<h2>QC flags to review</h2><p>High-gene cells are counted here for review alongside the doublet results. High mitochondrial RNA is an exclusion criterion in this initial policy. Download the table as <a href="quality_flags.csv">CSV</a>.</p>', html_table(flags)) else '',
    '<h2>Final-cell QC comparison</h2><p>All values below are from retained singlets only. Compare each study dataset with a compatible benchmark. Mean values make direct comparisons easy; medians describe the typical cell. Download the same table as <a href="qc_comparison.csv">CSV</a>.</p>',
    html_table(comparison),
    if (nrow(cellranger_qc)) paste0('<h2>10x sequencing and library QC</h2><p>These metrics come directly from the Cell Ranger <code>metrics_summary.csv</code> file. They are available only for captures where that file was supplied. Download the table as <a href="cellranger_qc.csv">CSV</a>.</p>', html_table(cellranger_qc)) else '',
    '<h2>Provenance and review</h2><p>See <a href="resolved_config.json">resolved configuration</a>, ',
    '<a href="samples.csv">sample manifest</a>, <a href="provenance.json">input fingerprints and versions</a>, and <a href="sessionInfo.txt">R session</a>.</p>',
    '<p>Annotation review sheets contain unassigned labels. No Biomni call or automatic cell-type assignment has been made.</p></body></html>')
  group_root <- file.path(run_dir, "groups")
  groups <- if (dir.exists(group_root)) sort(list.dirs(group_root, recursive = FALSE, full.names = FALSE)) else character()

  # Check whether reviewed annotations exist for any analysis group
  ann_tables <- list()
  for (g in groups) {
    ann_file <- file.path(group_root, g, "annotation_summary.csv")
    if (file.exists(ann_file)) {
      atab <- tryCatch(utils::read.csv(ann_file, check.names = FALSE, stringsAsFactors = FALSE), error = function(e) data.frame())
      if (nrow(atab) && any(atab$annotation_broad != "unassigned" | atab$annotation_fine != "unassigned")) {
        ann_tables[[g]] <- atab
      }
    }
  }
  biological_summary <- bundle$summary[, intersect(c("library_id", "tissue", "input_cells", "retained"), names(bundle$summary)), drop = FALSE]
  if (length(ann_tables)) {
    ann_all <- do.call(rbind, ann_tables); rownames(ann_all) <- NULL
    biological <- paste0(header("Single-cell biological review"),
      '<h1>', html_escape(bundle$project), ': biological review</h1>',
      '<div class="note">Reviewed cell-type annotations have been verified against the clustering SHA-256 fingerprint and applied. Technical QC is in the <a href="report-bioinformatics.html">bioinformatics report</a>.</div>',
      '<h2>Reviewed cell-type summary</h2>', html_table(ann_all),
      '<h2>Samples and retained cells</h2>', html_table(biological_summary), '</body></html>')
  } else {
    biological <- paste0(header("Single-cell biological review"),
      '<h1>', html_escape(bundle$project), ': biological review</h1>',
      '<div class="warn">No cell-type labels have been reviewed for this run. This report intentionally does not show UMAPs: a cluster map without marker or reference evidence is not an interpretation.</div>',
      '<h2>Samples and retained cells</h2>', html_table(biological_summary),
      '<p>Once marker-based or reference-assisted labels are reviewed, run <code>Rscript run.R annotate &lt;run-dir&gt;</code> to validate the clustering fingerprint and unlock cell-type summaries here. Technical QC is in the <a href="report-bioinformatics.html">bioinformatics report</a>.</p></body></html>')
  }

  # Searchable, fault-tolerant single-page report hub (report.html)
  hub_css <- paste(
    'body{font:15px/1.55 system-ui,-apple-system,sans-serif;max-width:1200px;margin:0 auto 48px;padding:0 20px;color:#1e293b;background:#f8fafc}',
    'header.topbar{position:sticky;top:0;z-index:20;background:rgba(15,23,42,0.95);color:#f8fafc;padding:12px 20px;margin:0 -20px 24px;display:flex;flex-wrap:wrap;gap:12px;align-items:center;justify-content:space-between;backdrop-filter:blur(6px)}',
    'header.topbar a{color:#bae6fd;text-decoration:none;font-weight:500}header.topbar a.pill{background:#1e293b;border:1px solid #334155;padding:3px 10px;border-radius:999px;font-size:13px}',
    '#scrna-filter{padding:6px 12px;border-radius:6px;border:1px solid #475569;background:#0f172a;color:#f8fafc;min-width:240px;font-size:13px}',
    'h1,h2,h3{line-height:1.25;color:#0f172a}a{color:#0369a1}',
    'section{background:white;padding:22px;margin:20px 0;border:1px solid #e2e8f0;border-radius:10px;box-shadow:0 1px 2px rgba(15,23,42,0.04)}',
    '.badge{display:inline-block;padding:2px 8px;border-radius:999px;font-size:12px;font-weight:600}',
    '.b-ok{background:#dcfce7;color:#166534}.b-fail{background:#fee2e2;color:#991b1b}.b-off{background:#f1f5f9;color:#64748b}.b-miss{background:#fef3c7;color:#92400e}',
    '.card-grid{display:grid;grid-template-columns:repeat(auto-fill,minmax(300px,1fr));gap:10px;margin:14px 0}',
    '.card{padding:12px 14px;border:1px solid #e2e8f0;border-radius:8px;background:#fcfdff;font-size:13px}',
    'table{border-collapse:collapse;width:100%;font-size:13px}th,td{padding:7px 9px;border-bottom:1px solid #e2e8f0;text-align:left;vertical-align:top}th{background:#f1f5f9}',
    'img{max-width:100%;height:auto;border-radius:4px;border:1px solid #e2e8f0}figure{margin:16px 0}figcaption{font-size:12px;color:#475569;margin-top:4px}',
    'details{margin:10px 0;padding:10px 14px;border:1px solid #e2e8f0;border-radius:8px;background:#fafcff}summary{cursor:pointer;font-weight:600}',
    '.notice{border-left:4px solid #0284c7;padding:12px 14px;background:#f0f9ff;border-radius:4px}',
    '.alert-fail{border-left:4px solid #dc2626;padding:12px 14px;background:#fef2f2;border-radius:4px;margin:12px 0}', sep = '')

  st_val <- as.character(status$status)[1]
  st_cls <- if (identical(st_val, "completed")) "b-ok" else if (identical(st_val, "failed")) "b-fail" else "b-miss"

  companion_defs <- list(
    list(file = "report-bioinformatics.html", label = "Bioinformatics report", desc = "Processing summary, cell retention, QC comparison, Cell Ranger metrics, and provenance."),
    list(file = "report-biologist.html", label = "Biological review report", desc = "Retained samples and fingerprinted biological conclusions when annotations are reviewed."),
    list(file = "report-qc-by-sample.html", label = "Visual QC by biological sample", desc = "UMI vs gene complexity, histograms, and violins per biological sample."),
    list(file = "report-qc-by-sequencing-run.html", label = "Visual QC by sequencing run", desc = "UMI vs gene complexity, histograms, and violins per sequencing batch."),
    list(file = "report-downstream-diagnostics.html", label = "PCA & clustree diagnostics", desc = "PC variance elbow plots and clustering resolution sweep (0.1 to 2.0).")
  )
  companion_cards <- vapply(companion_defs, function(d) {
    present <- file.exists(file.path(run_dir, d$file)) || d$file %in% c("report-bioinformatics.html", "report-biologist.html")
    b <- if (present) '<span class="badge b-ok">ready</span>' else '<span class="badge b-off">not generated</span>'
    lnk <- if (present) paste0('<a href="', d$file, '"><strong>', html_escape(d$label), '</strong></a>') else paste0('<strong>', html_escape(d$label), '</strong>')
    paste0('<div class="card searchable" data-search="', tolower(html_escape(paste(d$label, d$desc))), '">', lnk, ' ', b, '<p style="margin:6px 0 0;color:#475569">', html_escape(d$desc), '</p></div>')
  }, character(1))

  # Downstream analytics sections per group (signatures, composition, Loupe)
  analytics_parts <- character()
  for (g in groups) {
    gdir <- file.path(group_root, g)
    g_items <- character()
    add_csv <- function(rel_path, title) {
      fp <- file.path(gdir, rel_path)
      if (!file.exists(fp)) return(character())
      df <- tryCatch(utils::read.csv(fp, check.names = FALSE, stringsAsFactors = FALSE), error = function(e) data.frame())
      if (!nrow(df)) return(character())
      paste0('<details class="searchable" data-search="', tolower(html_escape(paste(g, title, rel_path))), '"><summary>',
             html_escape(title), ' (', nrow(df), ' rows)</summary><p><a href="groups/', html_escape(g), '/', html_escape(rel_path),
             '">Download CSV</a></p>', html_table(df, 40L), '</details>')
    }
    add_img <- function(rel_path, title) {
      fp <- file.path(gdir, rel_path)
      if (!file.exists(fp)) return(character())
      paste0('<figure class="searchable" data-search="', tolower(html_escape(paste(g, title, rel_path))), '"><a href="groups/',
             html_escape(g), '/', html_escape(rel_path), '"><img loading="lazy" src="groups/', html_escape(g), '/',
             html_escape(rel_path), '" alt="', html_escape(title), '"></a><figcaption>', html_escape(paste(g, "—", title)), '</figcaption></figure>')
    }
    g_items <- c(g_items,
      add_csv("secondary_qc/cluster_qc_summary.csv", "Secondary per-cluster QC summary"),
      add_img("secondary_qc/cluster_qc_boxplots.png", "Secondary per-cluster QC boxplots"),
      add_csv("cell_state_qc/cell_state_qc_by_cluster.csv", "Cell-cycle & tissue-dissociation stress QC by cluster"),
      add_csv("integration_audit/integration_audit.csv", "Integration audit (k-NN batch & condition entropy)"),
      add_img("integration_audit/integration_audit_umap.png", "Integration audit UMAP comparison"),
      add_csv("signatures/signature_status.csv", "Gene signature scoring status"),
      add_csv("signatures/signature_by_cluster.csv", "Gene signature scores by cluster"),
      add_img("signatures/signature_dotplot.png", "Gene signature dotplot"),
      add_csv("composition/composition_status.csv", "Differential composition status"),
      add_csv("composition/composition_results.csv", "Replicate-level differential composition results"),
      add_img("composition/composition_effect_plot.png", "Differential composition effect plot"),
      add_csv("pseudobulk_de/pseudobulk_de_status.csv", "Pseudobulk DE status & skip reasons"),
      add_csv("pseudobulk_de/pseudobulk_de_results.csv", "Replicate-level pseudobulk DE top results"),
      add_img("pseudobulk_de/pseudobulk_pca.png", "Sample-level pseudobulk PCA"),
      add_img("pseudobulk_de/pseudobulk_volcano.png", "Pseudobulk DE volcano plots"),
      add_csv("pathways/pathway_status.csv", "Preranked pathway enrichment status"),
      add_csv("pathways/pathway_results.csv", "Preranked pathway enrichment results"),
      add_csv("loupe/loupe_export_manifest.csv", "10x Loupe Browser export manifest"))
    if (length(g_items)) {
      analytics_parts <- c(analytics_parts, paste0('<h3>Analysis group: ', html_escape(g), '</h3>', paste(g_items, collapse = "")))
    }
  }
  amb_file <- file.path(run_dir, "ambient_doublet_summary.csv")
  amb_html <- if (file.exists(amb_file)) {
    adf <- tryCatch(utils::read.csv(amb_file, check.names = FALSE, stringsAsFactors = FALSE), error = function(e) data.frame())
    if (nrow(adf)) paste0('<details class="searchable" data-search="ambient doublet contamination soupx decontx"><summary>Ambient RNA &amp; doublet diagnostics (',
                          nrow(adf), ' libraries)</summary><p><a href="ambient_doublet_summary.csv">Download CSV</a></p>',
                          html_table(adf, 40L), '</details>') else ''
  } else ''
  tf_badge <- if (!is.null(bundle$config$test_fraction) && is.finite(bundle$config$test_fraction) && bundle$config$test_fraction < 1) {
    paste0(' <span class="badge b-miss">SMOKE TEST ', round(100 * bundle$config$test_fraction, 1), '%</span>')
  } else ''

  # Log & warning diagnostics
  log_info <- if (exists("inspect_run_logs", mode = "function")) inspect_run_logs(run_dir) else list(warning_count = 0L, warnings = character(), lsf_failed_logs = character())
  log_html <- character()
  if (length(log_info$lsf_failed_logs)) {
    log_html <- c(log_html, paste0('<div class="alert-fail"><strong>LSF failure markers detected</strong> in: ',
      paste0('<code>', html_escape(log_info$lsf_failed_logs), '</code>', collapse = ', '), '</div>'))
  }
  if (log_info$warning_count > 0L) {
    log_html <- c(log_html, paste0('<details><summary>Captured R warnings (', log_info$warning_count, ')</summary><ul>',
      paste0('<li><code>', html_escape(log_info$warnings), '</code></li>', collapse = ''), '</ul></details>'))
  } else if (!length(log_info$lsf_failed_logs)) {
    log_html <- c(log_html, '<p><span class="badge b-ok">clean</span> No captured R warnings or LSF failure markers detected.</p>')
  }

  filter_js <- paste(
    '<script>(function(){var inp=document.getElementById("scrna-filter");if(!inp)return;',
    'inp.addEventListener("input",function(){var q=inp.value.trim().toLowerCase();',
    'document.querySelectorAll(".searchable").forEach(function(el){',
    'var hay=(el.getAttribute("data-search")||el.textContent||"").toLowerCase();',
    'el.style.display=(!q||hay.indexOf(q)!==-1)?"":"none";});});})();</script>', sep = '')

  index <- paste0(
    '<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">',
    '<title>', html_escape(bundle$project), ' — scRNA-seq Report Hub</title><style>', hub_css, '</style></head><body>',
    '<header class="topbar"><div><strong>', html_escape(bundle$project), '</strong> ',
    '<a class="pill" href="#reports">Reports</a> <a class="pill" href="#retention">Retention</a> ',
    if (length(analytics_parts)) '<a class="pill" href="#analytics">Analytics</a> ' else '',
    '<a class="pill" href="#logs">Logs</a> <a class="pill" href="#provenance">Provenance</a></div>',
    '<input id="scrna-filter" type="search" placeholder="Filter reports, tables &amp; figures..." aria-label="Filter reports, tables and figures"></header>',
    '<h1>', html_escape(bundle$project), ' <span class="badge ', st_cls, '">', html_escape(st_val), '</span>', tf_badge, '</h1>',
    '<p class="notice">Mode: <strong>', html_escape(bundle$mode), '</strong> · Generated ', html_escape(format(Sys.time())),
    '. Review the table-first bioinformatics report and visual QC diagnostics before biological interpretation.</p>',
    '<section id="reports"><h2>Reports</h2><div class="card-grid">', paste(companion_cards, collapse = ""), '</div></section>',
    '<section id="retention" class="searchable" data-search="cell retention filtering singlets doublets"><h2>Cell retention overview</h2>',
    html_table(retention), amb_html, '</section>',
    if (length(analytics_parts)) paste0('<section id="analytics"><h2>Downstream analytics</h2>', paste(analytics_parts, collapse = ""), '</section>') else '',
    '<section id="logs"><h2>Run &amp; LSF diagnostics</h2>', paste(log_html, collapse = ""), '</section>',
    '<section id="provenance"><h2>Provenance</h2><p>',
    '<a href="resolved_config.json">resolved_config.json</a> · <a href="samples.csv">samples.csv</a> · ',
    '<a href="provenance.json">provenance.json</a> · <a href="sessionInfo.txt">sessionInfo.txt</a> · ',
    '<a href="capture_summary.csv">capture_summary.csv</a></p></section>',
    filter_js, '</body></html>'
  )
  writeLines(technical, file.path(run_dir, "report-bioinformatics.html"))
  writeLines(biological, file.path(run_dir, "report-biologist.html"))
  writeLines(index, file.path(run_dir, "report.html"))
  invisible(file.path(run_dir, c("report.html", "report-bioinformatics.html", "report-biologist.html")))
}
