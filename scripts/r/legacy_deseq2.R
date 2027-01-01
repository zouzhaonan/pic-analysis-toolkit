# 役割: --pipeline legacy の統計 (DESeq2)。標準の流れ (edger_data.R) からは呼ばない。
# 注記: 移行の間だけ残す。やめるときは、このファイルと、cmd_run_deseq2.R・deseq2_common.R・
#       report_legacy.R の legacy の枝を消し、DESeq2 を依存 (src/recipe/meta.yaml) から外す。

# サイズ因子を推定する。list(sf, params) を返す (params は summary/analysis_params.tsv に残す)。
#
# 既定は DESeq2 標準の ratio (median-of-ratios, estimateSizeFactors(type = "ratio"))。
# 次のどちらかのときだけ、機械的にライブラリサイズ (総 UMI) 正規化に切り替える。
#   - error: ratio が計算できない (全遺伝子のどこかの検体に 0 がある等で error、
#     または非有限・0 以下の値が出た)。
#   - degenerate: サイズ因子が深度差を反映していない (下の退化の検知に当たった)。
#     例: 2 検体・浅い UMI で同じカウントどうしの遺伝子が多いと、比の中央値が 1 の塊に
#     落ちて全検体ちょうど 1 になる。その状態では normalizedCountTable が生カウントと
#     同一になり、深いサンプルほど高発現に見えるバイアスが全遺伝子に入る。
# 以前の既定 poscounts は使わない。検出遺伝子数の多い検体ほど sf が小さく出て、比較の
# log2FC 全体が片寄るため (2026-12-16 の 30 件の比較で、ずれの中央値 ratio 0.075 / poscounts 0.346)。
pic_size_factors <- function(dds) {
  lib <- colSums(DESeq2::counts(dds))
  lib <- pmax(lib, 1)

  ratio_err <- NULL
  sf <- tryCatch(
    DESeq2::sizeFactors(DESeq2::estimateSizeFactors(dds, type = "ratio")),
    error = function(err) {
      ratio_err <<- conditionMessage(err)
      NULL
    }
  )
  if (is.null(ratio_err) && (is.null(sf) || any(!is.finite(sf)) || any(sf <= 0))) {
    ratio_err <- "サイズ因子に非有限または 0 以下の値"
  }

  degenerate <- FALSE
  if (is.null(ratio_err) && length(sf) >= 2) {
    # サイズ因子が深度差をどれだけ追随できているかで判定する。
    # 正常なら log(sizeFactor) は log(ライブラリサイズ) と同程度にばらつく。
    # 退化していると、深度が何倍違ってもサイズ因子はほぼ動かない。
    # (異常サンプル 1 本だけが外れる場合に単純な最大/最小比では検知できないため、
    #  ばらつきの比で判定する。)
    sd_sf <- stats::sd(log(sf))
    sd_lib <- stats::sd(log(lib))
    degenerate <- is.finite(sd_lib) && sd_lib > 0 &&
      (sd_sf < 1e-8 || (sd_lib > 0.1 && sd_sf < 0.2 * sd_lib))
  }

  reason <- ""
  if (!is.null(ratio_err)) {
    reason <- "error"
    message(
      "[WARN] ratio (median-of-ratios) のサイズ因子を計算できません (",
      gsub("[[:space:]]+", " ", trimws(ratio_err)), ")。",
      "ライブラリサイズ正規化に切り替えます。"
    )
  } else if (degenerate) {
    reason <- "degenerate"
    message(
      "[WARN] ratio (median-of-ratios) のサイズ因子がライブラリ深度を反映していません ",
      sprintf("(sizeFactor 比 %.2f / ライブラリサイズ比 %.2f)。",
              max(sf) / min(sf), max(lib) / min(lib)),
      "ライブラリサイズ正規化に切り替えます。"
    )
  }
  method <- if (nzchar(reason)) "libsize" else "ratio"
  if (nzchar(reason)) sf <- lib / exp(mean(log(lib)))
  message(sprintf("[INFO] size factor method: %s%s (sizeFactor %s)",
                  method, if (nzchar(reason)) paste0(" (fallback: ", reason, ")") else "",
                  paste(sprintf("%.3f", sf), collapse = ", ")))

  list(sf = sf, params = c(list(size_factor_method = method), if (nzchar(reason)) list(size_factor_fallback = reason)))
}

# build_count_design() のカウントと design から DESeqDataSet を作り、サイズ因子を確定させる。
# 設定済みなら DESeq() はサイズ因子を再推定しない。
prepare_deseq <- function(cd) {
  dds <- DESeq2::DESeqDataSetFromMatrix(countData = cd$counts, colData = cd$col_df, design = cd$design)
  sf <- pic_size_factors(dds)
  DESeq2::sizeFactors(dds) <- sf$sf
  list(label = cd$label, group_code = cd$group_code, dds = dds,
       norm = DESeq2::counts(dds, normalized = TRUE), params = sf$params)
}

# rlog (blind = TRUE) の行列。
compute_rlog_matrix <- function(dds) SummarizedExperiment::assay(DESeq2::rlog(dds, blind = TRUE))

# rlog (blind = TRUE) を fork した子で回し始める (--part all で threads > 1 のとき、DESeq() と同時に)。
# rlog は design を ~1 にして分散を推定し直すので、DESeq() の前の dds から作っても後の dds から
# 作っても同じ行列になる。
start_rlog_job <- function(dds, master_pid = Sys.getpid()) {
  force(master_pid)   # 既定値の評価を fork の前に (子の中で評価すると子の pid になる)
  parallel::mcparallel({
    pic_start_child_guard(master_pid)   # 親が殺されたら、rlog の途中でもこの子を止める 
    r <- compute_rlog_matrix(dds)
    pic_exit_if_orphaned(master_pid)    # 親が殺されていたら結果を送らずに終わる (analysis_runtime.R)
    r
  }, silent = TRUE)
}

# --part all: fit と rlog。threads とメモリに余裕があれば rlog を子で同時に回す
# (子は worker 1 本として数える)。子が落ちたらここで計算し直す (同じ行列)。
fit_deseq_with_rlog <- function(prep, contrasts, threads, mem_gb) {
  master_pid <- Sys.getpid()
  mem <- deseq2_mem_estimate_gb(nrow(prep$dds), ncol(prep$dds))
  job <- if (.Platform$OS.type == "unix" && threads >= 2L && mem_gb - mem$main >= mem$rlog_worker) {
    start_rlog_job(prep$dds, master_pid)
  } else NULL
  fit <- fit_deseq(prep, contrasts, threads, mem_gb, master_pid,
                   busy_threads = if (is.null(job)) 0L else 1L,
                   busy_gb = if (is.null(job)) 0 else mem$rlog_worker)
  rlog_mat <- if (!is.null(job)) parallel::mccollect(job, wait = TRUE)[[1]]
  fit$log_expr <- if (is.matrix(rlog_mat)) rlog_mat else compute_rlog_matrix(prep$dds)
  fit
}

# DESeq() と比較ごとの results()。
#   - results() は比較ごとに fork して並べる (比較どうしは独立。1 比較 1〜2 秒かかる)。
#     worker の数は pic_n_workers (threads・比較の数・メモリ) で決める。busy は同時に走っている
#     ほかの子 (rlog) の分: threads と mem_gb からその分を引く。
#   - DESeq() 自体の parallel = TRUE は使わない (36 サンプルで試すと、子に dds を渡す手間で 1 本より遅い)。
fit_deseq <- function(prep, contrasts, threads = 1L, mem_gb = Inf, master_pid = Sys.getpid(),
                      busy_threads = 0L, busy_gb = 0) {
  force(master_pid)   # 既定値の評価を fork の前に (子の中で評価すると子の pid になる)
  dds <- prep$dds
  group_code <- prep$group_code   # 群名 -> DESeq2 に渡した水準名 (build_count_design)
  deseq_fit <- tryCatch(
    DESeq2::DESeq(dds),
    error = function(err) err
  )

  if (inherits(deseq_fit, "error")) {
    no_rep_msg <- grepl(
      "estimation of dispersion is not possible",
      conditionMessage(deseq_fit),
      fixed = TRUE
    )
    if (!isTRUE(no_rep_msg)) {
      stop(deseq_fit)
    }

    nc <- DESeq2::counts(dds, normalized = TRUE)
    rng <- apply(log2(nc + 1), 1, function(x) diff(range(x)))
    ok <- rowMeans(nc) > 5
    stable <- ok & rng <= stats::quantile(rng[ok], 0.5)
    ref <- dds[stable, ]
    DESeq2::design(ref) <- ~1
    ref <- DESeq2::estimateDispersionsFit(DESeq2::estimateDispersionsGeneEst(ref))
    DESeq2::dispersions(dds) <- pmax(DESeq2::dispersionFunction(ref)(rowMeans(nc)), 1e-8)
    # mu の下限 (minmu) を「いちばん深いサンプルの 0.5 カウント」に合わせる。
    # DESeq2 の既定 minmu = 0.5 は生カウントの尺度なので、深さが大きく違う (n = 1 で
    # ライブラリサイズ正規化になったときなど) と、浅いサンプルの下限が正規化値で深いサンプルの
    # 1 カウントを上回り、浅いサンプルで 0 の遺伝子の LFC が逆向き (浅い側が高い) になる。
    # 深さがそろっていれば 0.5 のまま (既定と同じ)。
    sf <- DESeq2::sizeFactors(dds)
    minmu <- min(0.5, 0.5 * min(sf) / max(sf))
    dds <- DESeq2::nbinomWaldTest(dds, minmu = minmu)
    params <- list(dispersion_method = "stable_trend", wald_minmu = signif(minmu, 4))
  } else {
    dds <- deseq_fit
    params <- list(dispersion_method = "group", wald_minmu = 0.5)
  }

  one_result <- function(cv) {
    cv[2:3] <- unname(group_code[cv[2:3]])
    DESeq2::results(
      dds,
      contrast = cv,
      lfcThreshold = log2(1),
      independentFiltering = FALSE,
      cooksCutoff = FALSE
    )
  }
  mem <- deseq2_mem_estimate_gb(nrow(dds), ncol(dds))
  workers <- pic_n_workers(max(1L, threads - busy_threads), length(contrasts),
                           per_worker_gb = mem$results_worker, mem_gb = mem_gb - busy_gb, main_gb = mem$main)
  results_list <- if (workers > 1L && .Platform$OS.type == "unix") {
    message(sprintf("[INFO] results(): %d contrasts on %d workers", length(contrasts), workers))
    res <- parallel::mclapply(contrasts, function(cv) {
      pic_exit_if_orphaned(master_pid)
      r <- one_result(cv)
      pic_exit_if_orphaned(master_pid)
      r
    }, mc.cores = workers)
    bad <- vapply(res, function(r) !inherits(r, "DESeqResults"), logical(1))
    if (any(bad)) stop(sprintf("DESeq2::results failed for: %s (%s)", paste(names(contrasts)[bad], collapse = ", "),
                               paste(unique(vapply(res[bad], function(r) paste(as.character(r), collapse = " "), character(1))), collapse = " | ")),
                       call. = FALSE)
    res
  } else {
    lapply(contrasts, one_result)
  }

  list(stats = results_list, params = params)
}

# ---------------------------------------------------------------------------
# worker (fork する子) の数。
# 減らすのは次の 2 つだけ (決め打ちの上限は置かない):
#   1. 独立した仕事 (比較など) の数より多く作らない
#   2. 親 1 本 + worker 1 本あたりのメモリ × 本数 が mem_gb (--mem-gb / PIC_MEM_GB) を超えない
# ---------------------------------------------------------------------------
pic_n_workers <- function(threads, n_jobs, per_worker_gb, mem_gb = Inf, main_gb = 0) {
  n <- min(as.integer(threads), as.integer(n_jobs))
  if (is.finite(mem_gb)) {
    n <- min(n, floor((mem_gb - main_gb) / per_worker_gb))
  }
  max(1L, as.integer(n))
}

# メモリの目安 (GB)。カウント行列の大きさ (cells = 遺伝子数 × サンプル数 / 1e6) で決める。
# 根拠は ws で測った値 (2026-11-07。pic-downstream-20261107/deseq2/README.md):
#   - fork した子は、R の GC が親から受け継いだオブジェクトに印を付けるたびにそのページを写すので、
#     子 1 本でほぼ親のヒープ 1 つ分を持つ (smaps_rollup の Private で 0.4〜1.1 GB)。
#   - --part fit の cgroup memory.peak (--threads 1/2/4/8):
#       pic193_2 (33342 遺伝子 × 36、cells 1.20、15 比較): 1.33 / 3.03 / 5.03 / 8.34 GB
#         → results の worker 1 本あたり (peak - 1 本のとき) / 本数 = 0.85 / 0.93 / 0.88 GB
#       dev035 (32103 × 10、cells 0.32、28 比較): 1.42 / 2.78 / 4.46 / 3.66 GB → 0.68 / 0.76 / 0.28 GB
#   - rlog の子の Private: pic193_2 1.11 GB、dev035 0.73 GB。
# 余裕を持たせて上に丸めた式にしている (pic193_2 で main 1.76 / results 1.04 / rlog 1.18 GB)。
deseq2_mem_estimate_gb <- function(n_genes, n_samples) {
  cells <- as.numeric(n_genes) * as.numeric(n_samples) / 1e6
  list(
    main = 1.4 + 0.3 * cells,
    results_worker = 0.8 + 0.2 * cells,
    rlog_worker = 0.7 + 0.4 * cells
  )
}

# ---------------------------------------------------------------------------
# fork した子が、親が殺されたあとに残らないようにする見張り。
# 子が長く走るとき (rlog は十数秒) は、仕事の後の pic_exit_if_orphaned だけでは仕事が終わるまで残る。
# 小さな sh を裏で立て、親がいなくなったら子を SIGKILL する。子が先に終われば sh もすぐ終わる。
# ---------------------------------------------------------------------------
pic_start_child_guard <- function(master_pid) {
  me <- Sys.getpid()
  cmd <- sprintf(
    "while kill -0 %d 2>/dev/null && kill -0 %d 2>/dev/null; do sleep 1; done; kill -0 %d 2>/dev/null || kill -9 %d 2>/dev/null",
    as.integer(master_pid), me, as.integer(master_pid), me
  )
  system2("sh", c("-c", shQuote(cmd)), wait = FALSE, stdout = FALSE, stderr = FALSE)
  invisible(NULL)
}
