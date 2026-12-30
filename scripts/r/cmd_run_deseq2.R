#!/usr/bin/env Rscript

# 役割:
#   genome ごとの deftable から検定 (標準は edgeR、--pipeline legacy は DESeq2) と、
#   rlog・PCA・相関・DEG クラスタを実行する。
# 入力:
#   deftable、genome 名、出力先、各種解析パラメータ。
# 出力:
#   DESeq2 結果、各種集計表、plots。

script_path <- grep("^--file=", commandArgs(), value = TRUE)[[1]]
script_dir <- dirname(normalizePath(sub("^--file=", "", script_path)))
analysis_root <- normalizePath(file.path(script_dir, "..", ".."), winslash = "/", mustWork = TRUE)
source(file.path(script_dir, "analysis_plot_spec.R"))
source(file.path(script_dir, "analysis_runtime.R"))
paths <- pic_runtime_paths(analysis_root)
biomart_lookup_file <- paths$biomart_lookup_file

source(file.path(script_dir, "deseq2_common.R"))
source(file.path(script_dir, "biomart_cache.R"))
source(file.path(script_dir, "deseq2_data.R"))
source(file.path(script_dir, "edger_data.R"))
source(file.path(script_dir, "plot_common.R"))
source(file.path(script_dir, "contrast_plots.R"))
source(file.path(script_dir, "dimension_plots.R"))

# --part (help/help_deseq2.txt):
#   all     … 全部 (既定)。threads > 1 なら rlog を fork した子で DESeq() と同時に回す。
#   fit     … カウント → サイズ因子 → 検定 → 表 (stats・UMI_count・normalizedCountTable・
#              DEG_count・DEG_normalizedCountTable・DEGList) と analysis_params。
#   rlog    … カウント → サイズ因子 → rlog(blind) → PCA・相関。fit を待たずに (同時に) 回せる。
#   cluster … fit と rlog の中間ファイルから DEGCluster_*。
# 部分の済んだ印と中間ファイルは <out-dir>/.pic_deseq2_parts_<project>/ (deseq2_common.R)。

# 検定の手法の記録 (レポートの Methods が読む)。
#   stats_method__<genome> = edgeR / DESeq2。legacy では書かない (行の無い出力は DESeq2 として読む)。
#   dispersion_method__・wald_minmu__ は DESeq2 で検定したときだけ、stats_min_count__・version__edger は edgeR のときだけ。
write_stats_method_params <- function(args) {
  key <- function(k) paste0(k, "__", args$genome)
  get0_global <- function(nm, default) if (exists(nm, envir = globalenv())) get(nm, envir = globalenv()) else default
  method <- get0_global("pic_stats_method", "DESeq2")
  if (identical(args$pipeline, "legacy")) {
    pic_remove_analysis_params(args$out_dir, key("stats_method"))
  } else {
    pic_write_analysis_param(args$out_dir, key("stats_method"), method)
  }
  if (identical(method, "edgeR")) {
    pic_remove_analysis_params(args$out_dir, key(c("dispersion_method", "wald_minmu")))
    pic_write_analysis_param(args$out_dir, key("stats_min_count"), PIC_EDGER_MIN_COUNT)
    pic_write_analysis_param(args$out_dir, "version__edger", as.character(utils::packageVersion("edgeR")))
  } else {
    pic_remove_analysis_params(args$out_dir, key("stats_min_count"))
    pic_write_analysis_param(args$out_dir, key("dispersion_method"), get0_global("pic_dispersion_method", "group"))
    pic_write_analysis_param(args$out_dir, key("wald_minmu"), signif(get0_global("pic_wald_minmu", 0.5), 4))
  }
}

# fit の表を書く。書いたファイルのパスと stats を返す。
write_fit_outputs <- function(args, deg_dir, mat, fit, contrasts, e2g, label, def = NULL) {
  # 採用したサイズ因子の方法をレポート用に記録する。
  # サンプルシートに複数 genome があると本関数は genome ごとに呼ばれるため、
  # キーに genome を含めないと後の genome が前の記録を上書きしてしまう。
  pic_write_analysis_param(
    args$out_dir, paste0("size_factor_method__", args$genome),
    if (exists("pic_size_factor_method", envir = globalenv())) {
      get("pic_size_factor_method", envir = globalenv())
    } else "ratio"
  )
  # libsize に切り替えた理由 (error / degenerate)。ratio のままなら行を置かない (前の実行の記録は消す)。
  sf_fallback <- if (exists("pic_size_factor_fallback", envir = globalenv())) {
    get("pic_size_factor_fallback", envir = globalenv())
  } else ""
  if (nzchar(sf_fallback)) {
    pic_write_analysis_param(args$out_dir, paste0("size_factor_fallback__", args$genome), sf_fallback)
  } else {
    pic_remove_analysis_params(args$out_dir, paste0("size_factor_fallback__", args$genome))
  }
  write_stats_method_params(args)
  # design と共変量 (--covariate) の記録。指定しないときは何も書かない (前の実行の記録があれば消す)。
  cov_keys <- paste0(c("deseq2_design__", "deseq2_covariates__", "deseq2_batch_removal__"), args$genome)
  if (length(args$covariates)) {
    pic_write_analysis_param(args$out_dir, cov_keys[[1]], pic_design_label(args$covariates))
    pic_write_analysis_param(args$out_dir, cov_keys[[2]], paste(args$covariates, collapse = ","))
    pic_write_analysis_param(args$out_dir, cov_keys[[3]], pic_remove_covariate_label(args$covariates))
  } else {
    pic_remove_analysis_params(args$out_dir, cov_keys)
  }
  message("[INFO] Building stats and summary tables")
  stats_tables <- build_stats_tables(fit$stats, contrasts, e2g, args$fdr)
  # pic mapping --count-mode exon+intron の出力 (counts_exon/・counts_intron/) があれば、
  # それぞれでも同じ検定を流して結果表に列を足す (有意の判定は合算のまま)。
  split_dirs <- if (!is.null(def)) pic_split_count_dirs(args$count_dir, def) else NULL
  ei_key <- paste0("deseq2_exon_intron__", args$genome)
  if (!is.null(split_dirs)) {
    stats_tables$stats <- add_exon_intron_columns(stats_tables$stats, split_dirs, def, contrasts, e2g,
                                                  args$covariates, args$fdr, args$threads, args$mem_gb,
                                                  args$pipeline)
    pic_write_analysis_param(args$out_dir, ei_key, "1")
  } else {
    pic_remove_analysis_params(args$out_dir, ei_key)
  }
  normcount <- build_normalized_counts(fit$dds, e2g)
  deg_count_summary <- build_deg_count_summary(stats_tables$stats, contrasts, args$fdr)

  # 注: deftable のコピー / Num_UMIs_genes は下流・レポートのいずれからも参照されないため書き出さない
  #     (ルートの deftable と mapping_sum で代替される)。
  files <- c(
    file.path(args$out_dir, sprintf("UMI_count_%s.csv", args$project_name)),
    file.path(args$out_dir, sprintf("stats_%s.csv", args$project_name)),
    file.path(args$out_dir, sprintf("normalizedCountTable_%s.csv", args$project_name))
  )
  pic_write_csv_atomic(mat, files[[1]])
  pic_write_csv_atomic(stats_tables$stats, files[[2]])
  pic_write_csv_atomic(normcount, files[[3]])

  if (nrow(deg_count_summary) > 0) {
    f <- file.path(deg_dir, sprintf("DEG_count_%s.csv", args$project_name))
    pic_write_csv_atomic(deg_count_summary, f)
    files <- c(files, f)
  }

  message("[INFO] Saving contrast-level tables")
  files <- c(files, save_contrast_plots(
    dds = fit$dds,
    label = label,
    stats = stats_tables$stats,
    contrasts = contrasts,
    normalized_count_table = normcount,
    out_dir = deg_dir,
    contrast_plot_dir = args$out_dir,
    project_name = args$project_name,
    fdr = args$fdr
  ))
  list(stats = stats_tables$stats, files = files)
}

# DEGCluster_* を書く。書いたファイルのパスを返す。
write_cluster_outputs <- function(args, deg_dir, degpattern) {
  if (nrow(degpattern$cluster_gene) > 0) {
    degpattern_dir <- file.path(deg_dir, sprintf("DEGCluster_%s", args$project_name))
    dir.create(degpattern_dir, recursive = TRUE, showWarnings = FALSE)
    files <- file.path(degpattern_dir, sprintf(c("DEGCluster_gene_for_ora_%s.csv", "DEGCluster_summary_%s.csv",
                                                 "DEGCluster_profile_%s.csv"), args$project_name))
    pic_write_csv_atomic(degpattern$cluster_gene, files[[1]])
    pic_write_csv_atomic(degpattern$cluster_summary, files[[2]])
    pic_write_csv_atomic(degpattern$cluster_profile, files[[3]])
    # 注: DEGCluster_merge_map はどこからも参照されないため書き出さない
    return(files)
  }
  message("[INFO] DEG clustering returned no cluster assignments")
  character(0)
}

# 共変量 (--covariate) の効果を除いた PCA・相関 (*covadj_*) を書き、補正した rlog 行列を返す
# (書いたファイルは attr "files")。共変量が無ければ、前の実行の *covadj_* を消して NULL を返す。
run_covadj_outputs <- function(args, dds, label, rlog_mat, e2g) {
  p <- args$project_name
  covadj_files <- c(file.path(args$out_dir, sprintf("PCA_%s", p),
                              sprintf(c("PCA_RegLog_covadj_%s.csv", "PCA_Variance_covadj_%s.csv", "PCA_rlogTop_covadj_%s.csv"), p)),
                    file.path(args$out_dir, sprintf("correlation_covadj_%s.csv", p)))
  if (length(args$covariates) == 0) {
    old <- covadj_files[file.exists(covadj_files)]
    if (length(old)) unlink(old)
    return(NULL)
  }
  message(sprintf("[INFO] Removing the effect of %s for PCA/correlation (limma::removeBatchEffect)",
                  paste(args$covariates, collapse = ", ")))
  rlog_adj <- pic_remove_covariate_effects(rlog_mat, label, args$covariates)
  files <- run_dimension_reduction_covadj(dds, label, args$out_dir, p, args$ntop, rlog_adj, e2g, args$covariates)
  attr(rlog_adj, "files") <- files
  rlog_adj
}

strip_files_attr <- function(x) { attr(x, "files") <- NULL; x }

save_rds_atomic <- function(x, path) {
  tmp <- pic_tmp_path(path)
  saveRDS(x, tmp, compress = FALSE)
  pic_commit_tmp(tmp, path)
}

load_count_matrix <- function(args, def, e2g) {
  message("[INFO] Building count matrix")
  umi <- load_umi_tables(def, args$count_dir)
  build_count_matrix(umi, e2g)
}

run_part_fit <- function(args, deg_dir, def, contrasts, e2g, key, parts_dir) {
  begin_part(parts_dir, "fit")
  mat <- load_count_matrix(args, def, e2g)
  prep <- build_deseq_dds(mat, def, args$covariates)
  message("[INFO] Running the statistics")
  fit <- fit_stats(prep$dds, contrasts, pipeline = args$pipeline, threads = args$threads, mem_gb = args$mem_gb)
  out <- write_fit_outputs(args, deg_dir, mat, fit, contrasts, e2g, prep$label, def)
  f_stats <- file.path(parts_dir, "fit_stats.rds")
  save_rds_atomic(as.data.frame(out$stats[, c("ens_gene", "padj")]), f_stats)
  write_part_marker(parts_dir, "fit", key, c(out$files, f_stats), fdr = args$fdr)
  message(sprintf("[INFO] --part fit completed (%s)", part_marker_path(parts_dir, "fit")))
}

run_part_rlog <- function(args, def, e2g, key, parts_dir) {
  begin_part(parts_dir, "rlog")
  mat <- load_count_matrix(args, def, e2g)
  prep <- build_deseq_dds(mat, def, args$covariates)
  message("[INFO] Computing rlog (blind)")
  rlog_mat <- compute_rlog_matrix(prep$dds)
  if (is.null(rlog_mat)) rlog_mat <- SummarizedExperiment::assay(DESeq2::rlog(prep$dds))  # 失敗ならエラーで止まる (all と同じ)
  message("[INFO] Running PCA/correlation")
  files <- run_dimension_reduction(
    dds = prep$dds, label = prep$label, out_dir = args$out_dir,
    project_name = args$project_name, ntop = args$ntop, rlog_mat = rlog_mat, e2g = e2g
  )
  rlog_adj <- run_covadj_outputs(args, prep$dds, prep$label, rlog_mat, e2g)
  files <- c(files, attr(rlog_adj, "files"))
  f_rlog <- file.path(parts_dir, "rlog.rds")
  rl <- list(rlog_mat = rlog_mat, label = prep$label)
  if (!is.null(rlog_adj)) rl$rlog_adj <- strip_files_attr(rlog_adj)
  save_rds_atomic(rl, f_rlog)
  write_part_marker(parts_dir, "rlog", key, c(files, f_rlog))
  message(sprintf("[INFO] --part rlog completed (%s)", part_marker_path(parts_dir, "rlog")))
}

run_part_cluster <- function(args, deg_dir, e2g, key, parts_dir) {
  require_part(parts_dir, "fit", key, args, fdr = args$fdr)
  require_part(parts_dir, "rlog", key, args)
  begin_part(parts_dir, "cluster")
  stats_min <- readRDS(file.path(parts_dir, "fit_stats.rds"))
  rl <- readRDS(file.path(parts_dir, "rlog.rds"))
  message("[INFO] Running DEG clustering on rlog matrix")
  degpattern <- build_degpattern_outputs(
    dds = NULL, label = rl$label, stats = stats_min, e2g = e2g, fdr = args$fdr,
    rlog_mat = if (!is.null(rl$rlog_adj)) rl$rlog_adj else rl$rlog_mat
  )
  files <- write_cluster_outputs(args, deg_dir, degpattern)
  write_part_marker(parts_dir, "cluster", key, c(files, part_marker_path(parts_dir, c("fit", "rlog"))), fdr = args$fdr)
  message(sprintf("[INFO] --part cluster completed (%s)", part_marker_path(parts_dir, "cluster")))
}

run_part_all <- function(args, deg_dir, def, contrasts, e2g, parts_dir) {
  # 部分ごとの印は、all の結果と食い違わないように消す (all は中間ファイルを作らない)。
  unlink(parts_dir, recursive = TRUE)
  mat <- load_count_matrix(args, def, e2g)
  prep <- build_deseq_dds(mat, def, args$covariates)
  mem <- deseq2_mem_estimate_gb(nrow(prep$dds), ncol(prep$dds))
  master_pid <- Sys.getpid()
  # rlog の子は worker 1 本 (親のほかに 1 スレッドと rlog の分のメモリ) として数える。
  rlog_job <- if (.Platform$OS.type == "unix" && args$threads >= 2L &&
                  args$mem_gb - mem$main >= mem$rlog_worker) {
    start_rlog_job(prep$dds, master_pid)
  } else NULL
  message("[INFO] Running the statistics")
  fit <- fit_stats(prep$dds, contrasts, pipeline = args$pipeline, threads = args$threads, mem_gb = args$mem_gb, master_pid = master_pid,
                   busy_threads = if (is.null(rlog_job)) 0L else 1L,
                   busy_gb = if (is.null(rlog_job)) 0 else mem$rlog_worker)
  out <- write_fit_outputs(args, deg_dir, mat, fit, contrasts, e2g, prep$label, def)
  message("[INFO] Collecting rlog (blind)")
  rlog_mat <- collect_rlog_matrix(fit$dds, rlog_job)
  # 共変量があれば、その効果を除いた rlog で DEG をクラスタに分ける (--part cluster と同じ)。
  rlog_adj <- if (length(args$covariates) && !is.null(rlog_mat)) {
    pic_remove_covariate_effects(rlog_mat, prep$label, args$covariates)
  } else NULL
  message("[INFO] Running DEG clustering on rlog matrix")
  degpattern <- build_degpattern_outputs(
    dds = fit$dds, label = prep$label, stats = out$stats, e2g = e2g, fdr = args$fdr,
    rlog_mat = if (!is.null(rlog_adj)) rlog_adj else rlog_mat
  )
  write_cluster_outputs(args, deg_dir, degpattern)
  message("[INFO] Running PCA/correlation")
  run_dimension_reduction(
    dds = fit$dds, label = prep$label, out_dir = args$out_dir,
    project_name = args$project_name, ntop = args$ntop, rlog_mat = rlog_mat, e2g = e2g
  )
  if (is.null(rlog_mat)) rlog_mat <- SummarizedExperiment::assay(DESeq2::rlog(fit$dds))  # run_dimension_reduction と同じ
  run_covadj_outputs(args, fit$dds, prep$label, rlog_mat, e2g)
}

main <- function() {
  args <- parse_deseq2_args(commandArgs(trailingOnly = TRUE))
  message(sprintf("[INFO] Loading required packages (--part %s)", args$part))
  load_required_packages(args$part, args$pipeline)
  pic_set_tmp_tag(args$part)
  dir.create(args$out_dir, recursive = TRUE, showWarnings = FALSE)
  # 平坦化 (deseq2/<genome>/ 廃止) に伴い、サブフォルダ名にも <run>_<genome>
  # suffix を付けて複数 genome 混在時の衝突を防ぐ。
  deg_dir <- file.path(args$out_dir, sprintf("DEG_%s", args$project_name))
  dir.create(deg_dir, recursive = TRUE, showWarnings = FALSE)
  parts_dir <- deseq2_parts_dir(args)
  pic_clean_stale_tmp(c(args$out_dir, file.path(dirname(args$out_dir), "summary")), args$part)

  message("[INFO] Reading deftable and preparing contrasts")
  def <- read_deftable(args$deftable)
  if (length(args$covariates)) {
    validate_covariates(def, args$covariates)   # 列が無い・値が空なら、重い処理の前に止める
    message(sprintf("[INFO] Covariates: %s (design %s)", paste(args$covariates, collapse = ", "),
                    pic_design_label(args$covariates)))
  }
  contrasts <- build_contrasts_from_deftable(def)
  key <- deseq2_input_key(args, def)
  message(sprintf("[INFO] Loading biomart cache for genome: %s", args$genome))
  e2g <- load_e2g_from_cache(args$genome, biomart_lookup_file)

  switch(args$part,
    fit = run_part_fit(args, deg_dir, def, contrasts, e2g, key, parts_dir),
    rlog = run_part_rlog(args, def, e2g, key, parts_dir),
    cluster = run_part_cluster(args, deg_dir, e2g, key, parts_dir),
    all = run_part_all(args, deg_dir, def, contrasts, e2g, parts_dir)
  )
  message("[INFO] DESeq2 workflow completed")
}

main()
