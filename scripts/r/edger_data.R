# 役割:
#   標準の流れの検定 (edgeR v4 の quasi-likelihood)。cmd_run_deseq2.R が deseq2_data.R の後に読む。
#   入力は build_deseq_dds() の dds (MT と全検体 0 の遺伝子を除いたカウント・design・サイズ因子)。
#   返り値の形は fit_deseq() と同じで、下流 (表・レポート・enrich) はどちらの手法でも同じに動く。

# filterByExpr の min.count。既定の 10 は 10 万 UMI では 100 CPM に当たり厳しすぎるので 3 にする。
PIC_EDGER_MIN_COUNT <- 3

# 検定。残差の自由度が無い (反復の無い n = 1 どうし) ときは edgeR の QL を当てはめられないので、
# どちらの流れでも fit_deseq() の n = 1 の処理 (変化の小さい遺伝子から分散の傾向を決める) を使う。
fit_stats <- function(dds, contrasts, pipeline = "standard", ...) {
  if (!identical(pipeline, "legacy")) {
    design <- pic_dds_design(dds)
    if (nrow(design) > qr(design)$rank) {
      assign("pic_stats_method", "edgeR", envir = globalenv())
      return(fit_edger(dds, contrasts, design))
    }
    message("[WARN] 反復が無い (残差の自由度 0) ので、edgeR ではなく DESeq2 の n = 1 の処理で計算します。")
  }
  assign("pic_stats_method", "DESeq2", envir = globalenv())
  fit_deseq(dds, contrasts, ...)
}

pic_dds_design <- function(dds) {
  stats::model.matrix(DESeq2::design(dds), as.data.frame(SummarizedExperiment::colData(dds)))
}

# glmQLFit(robust = TRUE) + glmQLFTest。サイズ因子は dds のもの (ratio。だめなら総 UMI) を使い、
# 有効ライブラリサイズ = サイズ因子 × 総 UMI の幾何平均 (サイズ因子の幾何平均で割ったもの) にする。
# 結果の列は DESeq2 の results() にそろえる:
#   baseMean       … 正規化カウントの平均 (DESeq2 と同じ定義)
#   log2FoldChange … edgeR の logFC (分子 / 分母)
#   lfcSE          … NA (edgeR は出さない)
#   stat           … sign(logFC) * sqrt(F)。GSEA の順位に使う
#   pvalue / padj  … QL F 検定の p と、検定した遺伝子の中での BH
# filterByExpr で落ちた遺伝子は行を残し、baseMean 以外を NA にする。log2FoldChange も NA にするのは、
# enrich が stat の無い遺伝子を log2FoldChange で順位に入れるため (F の尺度と混ざってしまう)。
fit_edger <- function(dds, contrasts, design = pic_dds_design(dds)) {
  counts <- DESeq2::counts(dds)
  sf <- DESeq2::sizeFactors(dds)
  lib <- pmax(colSums(counts), 1)
  eff <- sf * exp(mean(log(lib))) / exp(mean(log(sf)))

  y <- edgeR::DGEList(counts, lib.size = lib, group = NULL)
  y$samples$norm.factors <- eff / lib
  keep <- edgeR::filterByExpr(y, design = design, min.count = PIC_EDGER_MIN_COUNT)
  message(sprintf("[INFO] edgeR: %d of %d genes tested (filterByExpr, min.count = %g)",
                  sum(keep), length(keep), PIC_EDGER_MIN_COUNT))
  if (!any(keep)) {
    stop("edgeR: no gene passes filterByExpr; the UMI counts are too low for a test.", call. = FALSE)
  }
  fit <- edgeR::glmQLFit(y[keep, , keep.lib.sizes = TRUE], design, robust = TRUE)

  base_mean <- rowMeans(DESeq2::counts(dds, normalized = TRUE))
  group_code <- S4Vectors::metadata(dds)$pic_group_code   # 群名 -> design の水準名 (build_deseq_dds)
  group_vec <- function(group) {
    # design は処理対比 (最初の群が切片) なので、群の係数は group<水準>。最初の群は 0。
    v <- as.numeric(colnames(design) == paste0("group", group_code[[group]]))
    if (!any(v != 0) && !identical(group, names(group_code)[[1]])) {
      stop(sprintf("edgeR: group '%s' has no sample in the count matrix.", group), call. = FALSE)
    }
    v
  }
  one_result <- function(cv) {
    t <- edgeR::glmQLFTest(fit, contrast = group_vec(cv[[2]]) - group_vec(cv[[3]]))$table
    fill <- function(v) { out <- rep(NA_real_, nrow(counts)); out[keep] <- v; out }
    data.frame(
      baseMean = unname(base_mean),
      log2FoldChange = fill(t$logFC),
      lfcSE = NA_real_,
      stat = fill(sign(t$logFC) * sqrt(pmax(t$F, 0))),
      pvalue = fill(t$PValue),
      padj = fill(stats::p.adjust(t$PValue, method = "BH")),
      row.names = rownames(counts)
    )
  }
  list(dds = dds, stats = lapply(contrasts, one_result))
}
