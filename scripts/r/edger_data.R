# 役割:
#   標準の流れの統計。補正・検定・log の発現行列をすべて edgeR で作る。cmd_run_deseq2.R が読む。
#   prepare_stats() / fit_stats() が --pipeline で edgeR (ここ) と DESeq2 (legacy_deseq2.R) を分け、
#   返り値の形は同じなので、下流 (表・レポート・enrich) はどちらでも同じに動く。

# filterByExpr の min.count。既定の 10 は 10 万 UMI では 100 CPM に当たり厳しすぎるので 3 にする。
PIC_EDGER_MIN_COUNT <- 3

# カウント -> 補正。返り値: label (サンプルの表)、norm (補正した発現。全遺伝子)、params (記録する設定) など。
prepare_stats <- function(mat, def, args) {
  cd <- build_count_design(mat, def, args$covariates)
  if (identical(args$pipeline, "legacy")) prepare_deseq(cd) else prepare_edger(cd)
}

# 検定。list(stats = 比較ごとの表, params)。
fit_stats <- function(prep, contrasts, args) {
  if (identical(args$pipeline, "legacy")) fit_deseq(prep, contrasts, args$threads, args$mem_gb) else fit_edger(prep, contrasts)
}

# PCA と DEG クラスタに使う log の発現行列。
log_expression <- function(prep, args) {
  if (identical(args$pipeline, "legacy")) compute_rlog_matrix(prep$dds) else edgeR::cpm(prep$tested, log = TRUE)
}

# edgeR の手引きの順 (DGEList -> filterByExpr -> normLibSizes) で TMM の係数を求める。
# 検定しない遺伝子の CPM も同じ分母で出すため、ライブラリの大きさは総 UMI のままにする。
prepare_edger <- function(cd) {
  design <- stats::model.matrix(cd$design, cd$col_df)
  y <- edgeR::DGEList(cd$counts)
  keep <- edgeR::filterByExpr(y, design = design, min.count = PIC_EDGER_MIN_COUNT)
  message(sprintf("[INFO] edgeR: %d of %d genes tested (filterByExpr, min.count = %g)",
                  sum(keep), length(keep), PIC_EDGER_MIN_COUNT))
  if (!any(keep)) {
    stop("edgeR: no gene passes filterByExpr; the UMI counts are too low for a test.", call. = FALSE)
  }
  tested <- edgeR::normLibSizes(y[keep, , keep.lib.sizes = TRUE])
  y$samples <- tested$samples
  message(sprintf("[INFO] TMM normalization factors: %s", paste(sprintf("%.3f", y$samples$norm.factors), collapse = ", ")))
  list(label = cd$label, group_code = cd$group_code, design = design, keep = keep, tested = tested,
       norm = edgeR::cpm(y), params = list(size_factor_method = "TMM"))
}

# 反復があれば glmQLFit(robust = TRUE) + glmQLFTest。反復が無い (残差の自由度 0。n = 1 どうし) ときは、
# edgeR の手引き 2.12 の 3 の方法: 群の違いを無視した design (切片だけ) で共通の分散を見積もり、glmFit + glmLRT。
# 結果の列は DESeq2 の results() と同じ名前にする:
#   baseMean       … CPM の平均
#   log2FoldChange … logFC (分子 / 分母)
#   lfcSE          … NA (edgeR は出さない)
#   stat           … sign(logFC) * sqrt(F。反復が無いときは LR)。GSEA の順位に使う
#   pvalue / padj  … p と、検定した遺伝子の中での BH
# filterByExpr で落ちた遺伝子は行を残し、baseMean 以外を NA にする。log2FoldChange も NA にするのは、
# enrich が stat の無い遺伝子を log2FoldChange で順位に入れるため (stat の尺度と混ざってしまう)。
fit_edger <- function(prep, contrasts) {
  design <- prep$design
  params <- list(stats_method = "edgeR", stats_min_count = PIC_EDGER_MIN_COUNT)
  if (nrow(design) > ncol(design)) {
    fit <- edgeR::glmQLFit(prep$tested, design, robust = TRUE)
    test <- function(con) { t <- edgeR::glmQLFTest(fit, contrast = con)$table; t$stat2 <- t$F; t }
  } else {
    # interval は分散を探す範囲。既定 (0, 4) では、数千 UMI の検体で分散が 4 を超えると edgeR がエラーで止まる。
    y <- edgeR::estimateGLMCommonDisp(prep$tested, method = "deviance", robust = TRUE, subset = NULL, interval = c(0, 100))
    params$stats_common_dispersion <- signif(y$common.dispersion, 4)
    message(sprintf("[WARN] 反復が無いので、群の違いを無視して見積もった共通の分散 (%.3g) で検定します。p 値は見る場所の目印です。",
                    y$common.dispersion))
    fit <- edgeR::glmFit(y, design)
    test <- function(con) { t <- edgeR::glmLRT(fit, contrast = con)$table; t$stat2 <- t$LR; t }
  }
  group_vec <- function(group) {
    # design は処理対比 (最初の群が切片) なので、群の係数は group<水準>。最初の群は 0。
    v <- as.numeric(colnames(design) == paste0("group", prep$group_code[[group]]))
    if (!any(v != 0) && !identical(group, names(prep$group_code)[[1]])) {
      stop(sprintf("edgeR: group '%s' has no sample in the count matrix.", group), call. = FALSE)
    }
    v
  }
  one_result <- function(cv) {
    t <- test(group_vec(cv[[2]]) - group_vec(cv[[3]]))
    fill <- function(v) { out <- rep(NA_real_, length(prep$keep)); out[prep$keep] <- v; out }
    data.frame(
      baseMean = unname(rowMeans(prep$norm)),
      log2FoldChange = fill(t$logFC),
      lfcSE = NA_real_,
      stat = fill(sign(t$logFC) * sqrt(pmax(t$stat2, 0))),
      pvalue = fill(t$PValue),
      padj = fill(stats::p.adjust(t$PValue, method = "BH")),
      row.names = rownames(prep$norm)
    )
  }
  list(stats = lapply(contrasts, one_result), params = params)
}
