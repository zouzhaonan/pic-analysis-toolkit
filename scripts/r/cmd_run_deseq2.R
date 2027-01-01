#!/usr/bin/env Rscript

# 役割:
#   genome ごとの deftable から検定 (標準は edgeR、--pipeline legacy は DESeq2) と、
#   PCA・相関・DEG クラスタを実行する。
# 入力:
#   deftable、genome 名、出力先、各種解析パラメータ。
# 出力:
#   検定の結果と各種集計表。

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
source(file.path(script_dir, "legacy_deseq2.R"))
source(file.path(script_dir, "plot_common.R"))
source(file.path(script_dir, "contrast_plots.R"))
source(file.path(script_dir, "dimension_plots.R"))

# --part (help/help_deseq2.txt):
#   all     … 全部 (既定)。
#   fit     … カウント → 補正 → 検定 → 表 (stats・UMI_count・normalizedCountTable・
#              DEG_count・DEG_normalizedCountTable・DEGList) と analysis_params。
#   rlog    … カウント → 補正 → log の発現行列 (標準は log CPM、legacy は rlog) → PCA・相関。
#              fit を待たずに (同時に) 回せる。
#   cluster … fit と rlog の中間ファイルから DEGCluster_*。
# 部分の済んだ印と中間ファイルは <out-dir>/.pic_deseq2_parts_<project>/ (deseq2_common.R)。

# 補正と検定の記録 (レポートの Methods が読む)。キーは <名前>__<genome> (サンプルシートに複数 genome が
# あると genome ごとに呼ばれるため)。今回の値に無いキーは、前の実行の記録を消す。
STATS_PARAM_KEYS <- c("size_factor_method", "size_factor_fallback", "stats_method", "stats_min_count",
                      "stats_common_dispersion", "dispersion_method", "wald_minmu")
write_stats_params <- function(args, params) {
  key <- function(k) paste0(k, "__", args$genome)
  pic_remove_analysis_params(args$out_dir, key(setdiff(STATS_PARAM_KEYS, names(params))))
  for (k in names(params)) pic_write_analysis_param(args$out_dir, key(k), params[[k]])
  if (identical(params$stats_method, "edgeR")) {
    pic_write_analysis_param(args$out_dir, "version__edger", as.character(utils::packageVersion("edgeR")))
  }
}

# fit の表を書く。書いたファイルのパスと stats を返す。
write_fit_outputs <- function(args, deg_dir, mat, prep, fit, contrasts, e2g, def) {
  write_stats_params(args, c(prep$params, fit$params))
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
  split_dirs <- pic_split_count_dirs(args$count_dir, def)
  ei_key <- paste0("deseq2_exon_intron__", args$genome)
  if (!is.null(split_dirs)) {
    stats_tables$stats <- add_exon_intron_columns(stats_tables$stats, split_dirs, def, contrasts, e2g, args)
    pic_write_analysis_param(args$out_dir, ei_key, "1")
  } else {
    pic_remove_analysis_params(args$out_dir, ei_key)
  }
  normcount <- build_normalized_counts(prep$norm, e2g)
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
    stats = stats_tables$stats,
    contrasts = contrasts,
    normalized_count_table = normcount,
    out_dir = deg_dir,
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

# PCA と相関を書く。共変量 (--covariate) があれば、その効果を除いた版 (*covadj_*) も書き、無ければ前の実行の
# *covadj_* を消す。返り値: files と、DEG のクラスタ分けに使う log の発現行列 (共変量があれば除いたもの)。
write_dimension_outputs <- function(args, prep, log_expr, e2g) {
  message("[INFO] Running PCA/correlation")
  p <- args$project_name
  files <- run_dimension_reduction(log_expr, build_sample_correlation(prep$norm), prep$label, args$out_dir, p, args$ntop, e2g)
  if (length(args$covariates) == 0) {
    unlink(c(file.path(args$out_dir, sprintf("PCA_%s", p),
                       sprintf(c("PCA_RegLog_covadj_%s.csv", "PCA_Variance_covadj_%s.csv", "PCA_rlogTop_covadj_%s.csv"), p)),
             file.path(args$out_dir, sprintf("correlation_covadj_%s.csv", p))))
    return(list(files = files, log_expr = log_expr))
  }
  message(sprintf("[INFO] Removing the effect of %s for PCA/correlation (limma::removeBatchEffect)",
                  paste(args$covariates, collapse = ", ")))
  log_adj <- pic_remove_covariate_effects(log_expr, prep$label, args$covariates)
  files <- c(files, run_dimension_reduction_covadj(log_adj, prep$norm, prep$label, args$out_dir, p, args$ntop, e2g, args$covariates))
  list(files = files, log_expr = log_adj)
}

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
  prep <- prepare_stats(mat, def, args)
  message("[INFO] Running the statistics")
  out <- write_fit_outputs(args, deg_dir, mat, prep, fit_stats(prep, contrasts, args), contrasts, e2g, def)
  f_stats <- file.path(parts_dir, "fit_stats.rds")
  save_rds_atomic(as.data.frame(out$stats[, c("ens_gene", "padj")]), f_stats)
  write_part_marker(parts_dir, "fit", key, c(out$files, f_stats), fdr = args$fdr)
  message(sprintf("[INFO] --part fit completed (%s)", part_marker_path(parts_dir, "fit")))
}

run_part_rlog <- function(args, def, e2g, key, parts_dir) {
  begin_part(parts_dir, "rlog")
  prep <- prepare_stats(load_count_matrix(args, def, e2g), def, args)
  dim_out <- write_dimension_outputs(args, prep, log_expression(prep, args), e2g)
  f_rlog <- file.path(parts_dir, "rlog.rds")
  save_rds_atomic(list(log_expr = dim_out$log_expr, label = prep$label), f_rlog)
  write_part_marker(parts_dir, "rlog", key, c(dim_out$files, f_rlog))
  message(sprintf("[INFO] --part rlog completed (%s)", part_marker_path(parts_dir, "rlog")))
}

run_part_cluster <- function(args, deg_dir, e2g, key, parts_dir) {
  require_part(parts_dir, "fit", key, args, fdr = args$fdr)
  require_part(parts_dir, "rlog", key, args)
  begin_part(parts_dir, "cluster")
  rl <- readRDS(file.path(parts_dir, "rlog.rds"))
  message("[INFO] Running DEG clustering")
  files <- write_cluster_outputs(args, deg_dir, build_degpattern_outputs(
    rl$log_expr, rl$label, readRDS(file.path(parts_dir, "fit_stats.rds")), e2g, args$fdr))
  write_part_marker(parts_dir, "cluster", key, c(files, part_marker_path(parts_dir, c("fit", "rlog"))), fdr = args$fdr)
  message(sprintf("[INFO] --part cluster completed (%s)", part_marker_path(parts_dir, "cluster")))
}

run_part_all <- function(args, deg_dir, def, contrasts, e2g, parts_dir) {
  # 部分ごとの印は、all の結果と食い違わないように消す (all は中間ファイルを作らない)。
  unlink(parts_dir, recursive = TRUE)
  mat <- load_count_matrix(args, def, e2g)
  prep <- prepare_stats(mat, def, args)
  message("[INFO] Running the statistics")
  fit <- if (identical(args$pipeline, "legacy")) fit_deseq_with_rlog(prep, contrasts, args$threads, args$mem_gb)
         else c(fit_stats(prep, contrasts, args), list(log_expr = log_expression(prep, args)))
  out <- write_fit_outputs(args, deg_dir, mat, prep, fit, contrasts, e2g, def)
  dim_out <- write_dimension_outputs(args, prep, fit$log_expr, e2g)
  message("[INFO] Running DEG clustering")
  write_cluster_outputs(args, deg_dir, build_degpattern_outputs(dim_out$log_expr, prep$label, out$stats, e2g, args$fdr))
}

main <- function() {
  args <- parse_deseq2_args(commandArgs(trailingOnly = TRUE))
  message(sprintf("[INFO] Loading required packages (--part %s)", args$part))
  load_required_packages(args$part, args$pipeline)
  if (!identical(args$pipeline, "legacy") && (args$threads > 1L || is.finite(args$mem_gb))) {
    message("[INFO] --threads / --mem-gb は --pipeline legacy だけで使います (edgeR は 1 スレッドで数秒)。")
  }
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
  message("[INFO] pic deseq2 completed")
}

main()
