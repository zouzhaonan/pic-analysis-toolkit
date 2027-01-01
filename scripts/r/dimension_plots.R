# 役割:
#   PCA と sample correlation の元データ (CSV) を出力する。
#   静的な散布図 / 相関ヒートマップ画像はレポート (plotly / HTML) 側で CSV から
#   動的生成するため、ここでは生成しない。
# 入力:
#   補正した発現 (norm)・log の発現行列 (log_expr)・sample label。
# 出力:
#   PCA_RegLog_<project>.csv, PCA_Variance_<project>.csv, PCA_rlogTop_<project>.csv (gene, gene_name, サンプル…),
#   correlation_<project>.csv

# 補正した発現 (標準は CPM) の Pearson。相関は検体ごとの定数倍で変わらないので、補正の方法に依らない。
build_sample_correlation <- function(norm) {
  stats::cor(norm, method = "pearson", use = "pairwise.complete.obs")
}

save_correlation_outputs <- function(correlation_matrix, out_dir, project_name, tag = "") {
  f <- file.path(out_dir, sprintf("correlation_%s%s.csv", tag, project_name))
  pic_write_csv_atomic(
    tibble::rownames_to_column(as.data.frame(correlation_matrix), var = "sample"),
    f
  )
  invisible(f)
}

# レポートが「群の部分集合だけで PCA を引き直す」ために埋め込む log の発現行列の遺伝子数。
# ntop (=500) より多めに持たせる: 部分集合では分散上位に来る遺伝子が入れ替わるため、
# ブラウザ側で改めて上位 ntop を選び直せる余地が要る。
PCA_POOL_GENES <- 2000L

# 書いたファイルのパスを返す。log_expr は標準では log CPM、legacy では rlog(blind)。
# tag は共変量の効果を除いた版 (run_dimension_reduction_covadj) に使う。
run_dimension_reduction <- function(log_expr, cor_mat, label, out_dir, project_name, ntop, e2g = NULL, tag = "") {
  rld_df <- as.data.frame(log_expr)
  label_tbl <- tibble::as_tibble(label) |>
    dplyr::select("sample", "group")

  gene_var <- apply(rld_df, 1, var)
  ntop <- min(ntop, nrow(rld_df))
  top_idx <- rank(-gene_var, ties.method = "first") <= ntop
  rld_top <- rld_df[top_idx, , drop = FALSE]

  pca_res <- prcomp(t(rld_top), scale. = TRUE, center = TRUE)
  pca_var <- as.data.frame(summary(pca_res)$importance)
  pca_plot_dir <- file.path(out_dir, sprintf("PCA_%s", project_name))
  dir.create(pca_plot_dir, recursive = TRUE, showWarnings = FALSE)
  pca_df <- tibble::as_tibble(pca_res$x, rownames = "sample") |>
    dplyr::left_join(label_tbl, by = "sample")

  f_pca <- file.path(pca_plot_dir, sprintf("PCA_RegLog_%s%s.csv", tag, project_name))
  f_var <- file.path(pca_plot_dir, sprintf("PCA_Variance_%s%s.csv", tag, project_name))
  pic_write_csv_atomic(pca_df, f_pca)
  pic_write_csv_atomic(tibble::rownames_to_column(pca_var, "metric"), f_var)

  # 部分集合 PCA 用の log の発現行列。レポートはこれを埋め込み、選択された群のサンプルだけで
  # 分散上位 ntop を選び直し -> 中心化/標準化 -> PCA を引き直す (R の prcomp と同じ手順)。
  pool <- min(PCA_POOL_GENES, nrow(rld_df))
  pool_idx <- rank(-gene_var, ties.method = "first") <= pool
  rld_pool <- round(rld_df[pool_idx, , drop = FALSE], 3)
  f_top <- file.path(pca_plot_dir, sprintf("PCA_rlogTop_%s%s.csv", tag, project_name))
  # gene (ens_gene) のすぐ右に gene_name (deseq2_data.R の pic_gene_name_of)。
  top_tbl <- tibble::rownames_to_column(as.data.frame(rld_pool), "gene")
  top_tbl <- tibble::add_column(top_tbl, gene_name = pic_gene_name_of(top_tbl$gene, e2g), .after = "gene")
  pic_write_csv_atomic(top_tbl, f_top)

  f_cor <- save_correlation_outputs(cor_mat, out_dir, project_name, tag)
  invisible(c(f_pca, f_var, f_top, f_cor))
}

# 共変量 (--covariate) の効果を除いた PCA と相関。ファイル名に covadj_ を付ける:
#   PCA_<p>/PCA_RegLog_covadj_<p>.csv, PCA_Variance_covadj_<p>.csv, PCA_rlogTop_covadj_<p>.csv,
#   correlation_covadj_<p>.csv
# PCA: log の発現行列から limma::removeBatchEffect で共変量の効果を除いたもの (log_adj)。
# 相関: 補正なしの相関と同じ尺度にするため、log2(補正した発現 + 1) から共変量の効果を除き、
#       2^x - 1 に戻してから Pearson の相関をとる。
run_dimension_reduction_covadj <- function(log_adj, norm, label, out_dir, project_name, ntop, e2g, covariates) {
  lx <- log2(norm + 1)
  cor_adj <- build_sample_correlation(2^pic_remove_covariate_effects(lx, label, covariates) - 1)
  run_dimension_reduction(log_adj, cor_adj, label, out_dir, project_name, ntop, e2g, tag = "covadj_")
}
