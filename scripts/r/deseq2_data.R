load_umi_tables <- function(def, count_dir) {
  if (!dir.exists(count_dir)) {
    stop(sprintf("Count directory was not found: %s", count_dir), call. = FALSE)
  }

  normalize_count_table <- function(tbl, path_label) {
    nm <- tolower(colnames(tbl))
    gene_idx <- which(nm %in% c("ens_gene", "gene", "feature", "gene_id"))
    cell_idx <- which(nm %in% c("barcode", "cell", "cell_barcode"))
    count_idx <- which(nm %in% c("count", "counts", "umi", "umi_count"))

    if (length(gene_idx) == 0 || length(cell_idx) == 0 || length(count_idx) == 0) {
      stop(
        sprintf(
          "Invalid count table format: %s (required columns for gene/cell/count were not found)",
          path_label
        ),
        call. = FALSE
      )
    }

    tibble::tibble(
      ens_gene = as.character(tbl[[gene_idx[[1]]]]),
      barcode = as.character(tbl[[cell_idx[[1]]]]),
      count = suppressWarnings(as.numeric(tbl[[count_idx[[1]]]]))
    ) |>
      dplyr::filter(!is.na(.data$ens_gene), .data$ens_gene != "", !is.na(.data$barcode), .data$barcode != "")
  }

  umi <- def |>
    dplyr::distinct(.data$count_prefix) |>
    dplyr::mutate(
      count_file = file.path(count_dir, paste0(.data$count_prefix, ".txt.gz")),
      data = purrr::map(
        .data$count_file,
        ~ {
          raw_tbl <- suppressMessages(readr::read_tsv(
            .x,
            show_col_types = FALSE,
            progress = FALSE
          ))
          normalize_count_table(raw_tbl, .x)
        }
      )
    ) |>
    tidyr::unnest("data")

  umi |>
    dplyr::inner_join(
      dplyr::select(def, "count_prefix", "barcode", "sample"),
      by = c("count_prefix", "barcode")
    ) |>
    dplyr::select(-"count_prefix", -"barcode")
}

# ens_gene -> 遺伝子名 (biomart の ext_gene)。ens_gene ごとに空でない最初の ext_gene を使い、
# 名前の無い ID は ID をそのまま入れる (UMI_count の ext_gene = coalesce(ext_gene, ens_gene) と同じ扱い)。
# ext_gene を持たない表 (PCA_rlogTop・DEGCluster_profile) に gene_name の列を足すのに使う。
pic_gene_name_of <- function(ids, e2g) {
  ids <- as.character(ids)
  if (is.null(e2g) || nrow(e2g) == 0) return(ids)
  e <- as.character(e2g$ens_gene)
  v <- as.character(e2g$ext_gene)
  ok <- !is.na(e) & e != "" & !is.na(v) & v != ""
  e <- e[ok]
  v <- v[ok]
  keep <- !duplicated(e)
  dplyr::coalesce(v[keep][match(ids, e[keep])], ids)
}

# 遺伝子名の列 (name_col) が空 (NA・""・空白のみ) の行を、その行の ID (id_col、ens_gene) で埋める。
# 出力の表 (stats・normalizedCountTable・DEG_normalizedCountTable・DEGCluster_gene_for_ora) で
# UMI_count・pic_gene_name_of と同じ規則にする (名前の無い ID は ID をそのまま名前にする)。
# どちらかの列が無い表はそのまま返す。
pic_fill_gene_name <- function(df, name_col = "ext_gene", id_col = "ens_gene") {
  if (is.null(df) || !all(c(name_col, id_col) %in% colnames(df))) return(df)
  v <- as.character(df[[name_col]])
  empty <- is.na(v) | trimws(v) == ""
  if (any(empty)) {
    v[empty] <- as.character(df[[id_col]])[empty]
    df[[name_col]] <- v
  }
  df
}

build_count_matrix <- function(umi, e2g) {
  # 遺伝子 × サンプルに足し上げて横に広げる。data.table で行う (dplyr の group_by + pivot_wider と
  # 同じ表: 行は ens_gene を C ロケールで並べた順、列はその並びで最初に出てくるサンプルの順、無い組は 0)。
  dt <- data.table::data.table(
    ens_gene = as.character(umi$ens_gene),
    sample = as.character(umi$sample),
    count = as.numeric(umi$count)
  )
  dt <- dt[!is.na(ens_gene) & ens_gene != "" & !is.na(sample) & sample != ""]
  agg <- dt[, list(count = sum(count, na.rm = TRUE)), keyby = c("ens_gene", "sample")]
  if (nrow(agg) == 0) {
    sample_mat <- tibble::tibble(ens_gene = character())
  } else {
    sample_cols <- unique(agg$sample)
    wide <- data.table::dcast(agg, ens_gene ~ sample, value.var = "count", fill = 0)
    data.table::setcolorder(wide, c("ens_gene", sample_cols))
    sample_mat <- tibble::as_tibble(as.data.frame(wide, stringsAsFactors = FALSE))
  }

  if (nrow(sample_mat) == 0) {
    return(tibble::tibble(
      ens_gene = character(),
      ext_gene = character(),
      biotype = character(),
      chr = character()
    ))
  }

  if (nrow(e2g) == 0) {
    return(
      sample_mat |>
        dplyr::mutate(
          ext_gene = .data$ens_gene,
          biotype = NA_character_,
          chr = NA_character_,
          .after = "ens_gene"
        )
    )
  }

  # ens_gene ごとに、空でない最初の ext_gene / biotype / chr (左結合に使うだけなので行の順は問わない)。
  e <- data.table::data.table(
    ens_gene = as.character(e2g$ens_gene),
    ext_gene = as.character(e2g$ext_gene),
    biotype = as.character(e2g$biotype),
    chr = as.character(e2g$chr)
  )
  e <- e[!is.na(ens_gene) & ens_gene != ""]
  ids <- unique(e$ens_gene)
  first_nonempty <- function(col) {
    v <- e[[col]]
    ok <- !is.na(v) & v != ""
    hit <- e$ens_gene[ok]
    keep <- !duplicated(hit)
    v[ok][keep][match(ids, hit[keep])]
  }
  e2g_uniq <- tibble::tibble(
    ens_gene = ids,
    ext_gene = first_nonempty("ext_gene"),
    biotype = first_nonempty("biotype"),
    chr = first_nonempty("chr")
  )

  sample_mat |>
    dplyr::left_join(e2g_uniq, by = "ens_gene") |>
    dplyr::mutate(ext_gene = dplyr::coalesce(.data$ext_gene, .data$ens_gene)) |>
    dplyr::relocate(
      dplyr::all_of(c("ext_gene", "biotype", "chr")),
      .after = "ens_gene"
    )
}

format_group_label <- function(group_name) {
  label <- as.character(group_name)
  label <- tolower(label)
  gsub("[[:space:]]+", "_", label)
}

format_contrast_label <- function(numerator, denominator) {
  paste0(format_group_label(numerator), " / ", format_group_label(denominator))
}

# summary/analysis_params.tsv に key<TAB>value を追記/更新する。
pic_write_analysis_param <- function(out_dir, key, value) {
  f <- file.path(dirname(normalizePath(out_dir, mustWork = FALSE)),
                 "summary", "analysis_params.tsv")
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  rows <- if (file.exists(f)) {
    tryCatch(utils::read.delim(f, stringsAsFactors = FALSE), error = function(e) NULL)
  } else NULL
  if (is.null(rows) || !all(c("key", "value") %in% names(rows))) {
    rows <- data.frame(key = character(0), value = character(0), stringsAsFactors = FALSE)
  }
  rows <- rows[rows$key != key, , drop = FALSE]
  rows <- rbind(rows, data.frame(key = key, value = as.character(value),
                                 stringsAsFactors = FALSE))
  tmp <- pic_tmp_path(f)   # 一時ファイル -> rename (書きかけを残さない。deseq2_common.R)
  utils::write.table(rows, tmp, sep = "\t", quote = FALSE, row.names = FALSE)
  pic_commit_tmp(tmp, f)
}

# pic_design_levels (design に渡す水準名) は deseq2_common.R。

# summary/analysis_params.tsv から key を消す。どれも無ければファイルに触らない
# (共変量を指定しない実行で、前の実行の共変量の記録を残さないため。無ければ前と同じバイト列のまま)。
pic_remove_analysis_params <- function(out_dir, keys) {
  f <- file.path(dirname(normalizePath(out_dir, mustWork = FALSE)), "summary", "analysis_params.tsv")
  if (!file.exists(f)) return(invisible(FALSE))
  rows <- tryCatch(utils::read.delim(f, stringsAsFactors = FALSE), error = function(e) NULL)
  if (is.null(rows) || !all(c("key", "value") %in% names(rows)) || !any(rows$key %in% keys)) return(invisible(FALSE))
  rows <- rows[!rows$key %in% keys, , drop = FALSE]
  tmp <- pic_tmp_path(f)
  utils::write.table(rows, tmp, sep = "\t", quote = FALSE, row.names = FALSE)
  pic_commit_tmp(tmp, f)
  invisible(TRUE)
}

# カウント行列 (UMI_count の表) から、検定に使うカウント (MT と全検体 0 の遺伝子を除く)・サンプルの表・
# design の式を作る。fit と rlog の両方がこれから始める。
# covariates (--covariate) を渡すと design を ~ <共変量…> + group にする (deseq2_common.R)。
build_count_design <- function(mat, def, covariates = character(0)) {
  mat_filtered <- mat |>
    dplyr::filter(.data$chr != "MT" | is.na(.data$chr)) |>
    dplyr::filter(dplyr::if_any(-(1:4), ~ .x > 0))

  count_matrix <- as.matrix(dplyr::select(mat_filtered, -(1:4)))
  if (ncol(count_matrix) == 0 || nrow(count_matrix) == 0) {
    stop(
      "Count matrix is empty after merging deftable and count files. Check count_prefix/barcode consistency.",
      call. = FALSE
    )
  }
  mode(count_matrix) <- "numeric"
  rownames(count_matrix) <- mat_filtered$ens_gene

  label <- def |>
    dplyr::distinct(.data$sample, .data$group) |>
    dplyr::filter(.data$sample %in% colnames(count_matrix))

  label$group <- factor(label$group, levels = unique(label$group))
  label_df <- as.data.frame(label)
  rownames(label_df) <- label_df$sample
  if (length(covariates)) {
    cov_tbl <- validate_covariates(def, covariates)
    for (cv in covariates) label_df[[cv]] <- cov_tbl[[cv]][match(label_df$sample, cov_tbl$sample)]
  }

  # 群名が R の名前として正しくないとき (+ - などを含む) だけ、design には g1, g2, … の符号を渡す
  # (群名は label にそのまま残し、比較は検定のときに group_code で符号に直す)。
  levels_orig <- levels(label_df$group)
  levels_code <- pic_design_levels(levels_orig)
  col_df <- label_df
  if (!identical(levels_code, levels_orig)) {
    col_df$group <- factor(levels_code[match(as.character(label_df$group), levels_orig)], levels = levels_code)
  }

  design <- ~group
  if (length(covariates)) {
    # 共変量は因子。列名・水準名が R の名前として正しくなければ cov1… / c1… の符号を渡す
    # (群名と同じ理由。表示と label には元の名前を残す)。
    cov_names <- pic_covariate_design_names(covariates)
    if (anyDuplicated(cov_names)) {
      stop(sprintf("--covariate %s: please rename the columns (internal names clash: %s).",
                   paste(covariates, collapse = ","), paste(cov_names, collapse = ",")), call. = FALSE)
    }
    cov_fac <- list()
    for (k in seq_along(covariates)) {
      v <- as.character(label_df[[covariates[[k]]]])
      lv <- unique(v)
      if (length(lv) < 2) {
        stop(sprintf("--covariate %s has only one value (%s) among the samples; it cannot be a covariate.",
                     covariates[[k]], lv), call. = FALSE)
      }
      if (all(grepl("^[-+]?[0-9.]+([eE][-+]?[0-9]+)?$", lv))) {
        message(sprintf("[INFO] --covariate %s: numeric values are treated as categories (factor), not as a continuous variable.",
                        covariates[[k]]))
      }
      code <- pic_design_levels(lv, prefix = "c")
      cov_fac[[cov_names[[k]]]] <- factor(code[match(v, lv)], levels = code)
    }
    col_df <- col_df[, c("sample", "group"), drop = FALSE]
    for (cn in cov_names) col_df[[cn]] <- cov_fac[[cn]]
    check_covariate_design(col_df, cov_names, covariates)
    design <- stats::as.formula(paste("~", paste(c(cov_names, "group"), collapse = " + ")))
    message(sprintf("[INFO] design: %s", pic_design_label(covariates)))
  }

  list(counts = count_matrix[, label_df$sample, drop = FALSE], col_df = col_df, design = design,
       group_code = stats::setNames(levels_code, levels_orig), label = label_df)
}

build_stats_tables <- function(results_list, contrasts, e2g, fdr) {
  annotate <- function(df) {
    if (nrow(e2g) == 0) {
      return(df)
    }
    dplyr::left_join(
      df,
      dplyr::distinct(
        e2g,
        .data$ens_gene,
        .data$ext_gene,
        .data$biotype,
        .data$chr
      ),
      by = "ens_gene"
    )
  }

  stats <- purrr::imap(results_list, function(res, contrast_name) {
    contrast_values <- contrasts[[contrast_name]]
    display_label <- format_contrast_label(
      contrast_values[[2]],
      contrast_values[[3]]
    )

    tibble::as_tibble(res, rownames = "ens_gene") |>
      dplyr::mutate(aspect = display_label, .before = 1) |>
      annotate() |>
      dplyr::relocate(
        dplyr::any_of(c("ens_gene", "ext_gene", "biotype", "chr")),
        .after = "aspect"
      ) |>
      pic_fill_gene_name()
  }) |>
    dplyr::bind_rows() |>
    dplyr::arrange(is.na(.data$pvalue), .data$pvalue)

  list(stats = stats)
}

build_normalized_counts <- function(norm, e2g) {
  normcount <- tibble::as_tibble(norm, rownames = "ens_gene")

  if (nrow(e2g) > 0) {
    normcount <- dplyr::left_join(
      normcount,
      dplyr::distinct(
        e2g,
        .data$ens_gene,
        .data$ext_gene,
        .data$biotype,
        .data$chr
      ),
      by = "ens_gene"
    )
    normcount <- dplyr::relocate(
      normcount,
      dplyr::any_of(c("ext_gene", "biotype", "chr")),
      .after = "ens_gene"
    )
    normcount <- pic_fill_gene_name(normcount)
  }

  normcount
}

build_deg_count_summary <- function(stats, contrasts, fdr) {
  contrast_names <- names(contrasts)
  if (length(contrast_names) == 0) {
    return(tibble::tibble())
  }

  purrr::imap_dfr(contrasts, function(contrast_values, contrast_name) {
    display_label <- format_contrast_label(
      contrast_values[[2]],
      contrast_values[[3]]
    )
    up_count <- sum(
      stats$aspect == display_label &
        stats$padj < fdr &
        stats$log2FoldChange > 0,
      na.rm = TRUE
    )
    down_count <- sum(
      stats$aspect == display_label &
        stats$padj < fdr &
        stats$log2FoldChange < 0,
      na.rm = TRUE
    )

    tibble::tibble(
      contrast = c(display_label, display_label),
      biased_group = c(contrast_values[[2]], contrast_values[[3]]),
      deg_count = c(up_count, down_count)
    )
  })
}

# log_expr は log の発現行列 (標準は log CPM、legacy は rlog)。
build_degpattern_outputs <- function(
  log_expr,
  label,
  stats,
  e2g,
  fdr,
  min_cluster_size = 5L
) {
  deg_genes <- stats |>
    dplyr::filter(
      !is.na(.data$ens_gene),
      .data$ens_gene != "",
      !is.na(.data$padj),
      .data$padj < fdr
    ) |>
    dplyr::pull(.data$ens_gene) |>
    unique()

  if (length(deg_genes) == 0) {
    return(list(
      cluster_gene = tibble::tibble(),
      cluster_summary = tibble::tibble(),
      cluster_profile = tibble::tibble(),
      plot = NULL
    ))
  }

  deg_genes <- intersect(deg_genes, rownames(log_expr))
  if (length(deg_genes) == 0) {
    return(list(
      cluster_gene = tibble::tibble(),
      cluster_summary = tibble::tibble(),
      cluster_profile = tibble::tibble(),
      plot = NULL
    ))
  }

  mat <- log_expr[deg_genes, , drop = FALSE]
  sample_meta <- label |>
    dplyr::select("sample", "group") |>
    dplyr::distinct()
  sample_meta <- as.data.frame(sample_meta, stringsAsFactors = FALSE)
  rownames(sample_meta) <- sample_meta$sample
  available_samples <- intersect(colnames(mat), rownames(sample_meta))
  mat <- mat[, available_samples, drop = FALSE]
  sample_meta <- sample_meta[available_samples, , drop = FALSE]
  sample_meta$group <- as.character(sample_meta$group)
  if (ncol(mat) < 2 || nrow(sample_meta) < 2) {
    return(list(
      cluster_gene = tibble::tibble(),
      cluster_summary = tibble::tibble(),
      cluster_profile = tibble::tibble(),
      plot = NULL
    ))
  }

  group_names <- unique(sample_meta$group)
  group_profile <- vapply(
    group_names,
    function(grp) {
      cols <- rownames(sample_meta)[sample_meta$group == grp]
      rowMeans(mat[, cols, drop = FALSE], na.rm = TRUE)
    },
    numeric(nrow(mat))
  )
  # vapply は FUN.VALUE の長さが 1 (= DEG がちょうど 1 遺伝子) のとき matrix ではなく
  # vector を返すため、そのままでは次元が 遺伝子 × 群 にならない。明示的に整形する。
  group_profile <- matrix(
    group_profile,
    nrow = nrow(mat),
    ncol = length(group_names),
    dimnames = list(rownames(mat), group_names)
  )

  if (nrow(group_profile) == 0 || ncol(group_profile) == 0) {
    return(list(
      cluster_gene = tibble::tibble(),
      cluster_summary = tibble::tibble(),
      cluster_profile = tibble::tibble(),
      plot = NULL
    ))
  }

  cluster_ids <- rep(1L, nrow(group_profile))
  names(cluster_ids) <- rownames(group_profile)
  if (nrow(group_profile) >= 2 && ncol(group_profile) >= 2) {
    cor_mat <- suppressWarnings(stats::cor(
      t(group_profile),
      use = "pairwise.complete.obs",
      method = "pearson"
    ))
    cor_mat[is.na(cor_mat)] <- 0
    diag(cor_mat) <- 1
    hc <- stats::hclust(stats::as.dist(1 - cor_mat), method = "average")
    max_k <- max(1L, floor(nrow(group_profile) / max(1L, as.integer(min_cluster_size))))
    k <- min(max_k, 12L)
    k <- max(k, 1L)
    cluster_ids <- stats::cutree(hc, k = k)
  }

  cluster_tbl <- tibble::tibble(
    ens_gene = names(cluster_ids),
    cluster_num = as.integer(cluster_ids)
  )
  cluster_size_tbl <- cluster_tbl |>
    dplyr::count(.data$cluster_num, name = "n_genes")
  valid_clusters <- cluster_size_tbl |>
    dplyr::filter(.data$n_genes >= as.integer(min_cluster_size)) |>
    dplyr::pull(.data$cluster_num)
  if (length(valid_clusters) > 0) {
    cluster_tbl <- cluster_tbl |>
      dplyr::filter(.data$cluster_num %in% valid_clusters)
  } else {
    cluster_tbl <- cluster_tbl
  }

  if (nrow(cluster_tbl) == 0) {
    return(list(
      cluster_gene = tibble::tibble(),
      cluster_summary = tibble::tibble(),
      cluster_profile = tibble::tibble(),
      plot = NULL
    ))
  }

  cluster_gene <- cluster_tbl |>
    dplyr::transmute(
      ens_gene = as.character(.data$ens_gene),
      cluster_id = paste0("cluster_", as.character(.data$cluster_num))
    ) |>
    dplyr::filter(
      !is.na(.data$ens_gene),
      .data$ens_gene != "",
      !is.na(.data$cluster_id),
      .data$cluster_id != ""
    ) |>
    dplyr::distinct(.data$cluster_id, .data$ens_gene)

  if (nrow(cluster_gene) == 0) {
    return(list(
      cluster_gene = tibble::tibble(),
      cluster_summary = tibble::tibble(),
      cluster_profile = tibble::tibble(),
      plot = NULL
    ))
  }

  if (nrow(e2g) > 0) {
    cluster_gene <- cluster_gene |>
      dplyr::left_join(
        dplyr::distinct(
          e2g,
          .data$ens_gene,
          .data$ext_gene,
          .data$biotype,
          .data$chr
        ),
        by = "ens_gene"
      ) |>
      dplyr::relocate(
        dplyr::any_of(c("ext_gene", "biotype", "chr")),
        .after = "ens_gene"
      ) |>
      pic_fill_gene_name()
  }

  profile_long <- tibble::as_tibble(mat, rownames = "ens_gene") |>
    tidyr::pivot_longer(
      cols = -"ens_gene",
      names_to = "sample",
      values_to = "rlog_expr"
    ) |>
    dplyr::left_join(
      cluster_gene |> dplyr::select("cluster_id", "ens_gene"),
      by = "ens_gene"
    ) |>
    dplyr::left_join(tibble::as_tibble(sample_meta), by = "sample") |>
    dplyr::filter(!is.na(.data$cluster_id), !is.na(.data$group))

  merge_similar_clusters <- function(profile_df, threshold = 0.9) {
    if (nrow(profile_df) == 0) {
      return(tibble::tibble(
        cluster_id = character(),
        merged_cluster_id = character()
      ))
    }

    mean_tbl <- profile_df |>
      dplyr::group_by(.data$cluster_id, .data$group) |>
      dplyr::summarise(
        v = mean(.data$rlog_expr, na.rm = TRUE),
        .groups = "drop"
      )
    mat_mean <- stats::xtabs(v ~ cluster_id + group, data = mean_tbl)
    ids <- rownames(mat_mean)
    if (length(ids) <= 1) {
      return(tibble::tibble(cluster_id = ids, merged_cluster_id = ids))
    }

    cor_mat <- suppressWarnings(stats::cor(
      t(mat_mean),
      use = "pairwise.complete.obs",
      method = "pearson"
    ))
    cor_mat[is.na(cor_mat)] <- 0

    # Build connected components for pairs with high profile correlation.
    neighbors <- lapply(seq_along(ids), function(i) {
      which(cor_mat[i, ] >= threshold)
    })
    visited <- rep(FALSE, length(ids))
    comp_id <- integer(length(ids))
    comp <- 0L
    for (i in seq_along(ids)) {
      if (visited[i]) {
        next
      }
      comp <- comp + 1L
      q <- i
      visited[i] <- TRUE
      comp_id[i] <- comp
      while (length(q) > 0) {
        cur <- q[[1]]
        q <- q[-1]
        for (nxt in neighbors[[cur]]) {
          if (!visited[nxt]) {
            visited[nxt] <- TRUE
            comp_id[nxt] <- comp
            q <- c(q, nxt)
          }
        }
      }
    }

    pick_rep <- function(v) {
      nums <- suppressWarnings(as.integer(sub(
        "^.*_([0-9]+)$",
        "\\1",
        v,
        perl = TRUE
      )))
      if (all(is.na(nums))) {
        return(sort(v)[[1]])
      }
      v[[order(ifelse(is.na(nums), Inf, nums), v)[[1]]]]
    }

    comp_tbl <- tibble::tibble(cluster_id = ids, comp = comp_id) |>
      dplyr::group_by(.data$comp) |>
      dplyr::mutate(merged_cluster_id = pick_rep(.data$cluster_id)) |>
      dplyr::ungroup() |>
      dplyr::select("cluster_id", "merged_cluster_id")

    comp_tbl
  }

  merge_map <- merge_similar_clusters(profile_long, threshold = 0.9)

  cluster_gene <- cluster_gene |>
    dplyr::left_join(merge_map, by = "cluster_id") |>
    dplyr::mutate(
      cluster_id = dplyr::if_else(
        !is.na(.data$merged_cluster_id) & .data$merged_cluster_id != "",
        .data$merged_cluster_id,
        .data$cluster_id
      )
    ) |>
    dplyr::select(-dplyr::any_of("merged_cluster_id")) |>
    dplyr::group_by(.data$cluster_id, .data$ens_gene) |>
    dplyr::slice_head(n = 1) |>
    dplyr::ungroup()

  profile_long <- profile_long |>
    dplyr::left_join(merge_map, by = "cluster_id") |>
    dplyr::mutate(
      cluster_id = dplyr::if_else(
        !is.na(.data$merged_cluster_id) & .data$merged_cluster_id != "",
        .data$merged_cluster_id,
        .data$cluster_id
      )
    ) |>
    dplyr::select(-dplyr::any_of("merged_cluster_id"))

  cluster_summary <- cluster_gene |>
    dplyr::group_by(.data$cluster_id) |>
    dplyr::summarise(
      gene_count = dplyr::n_distinct(.data$ens_gene),
      .groups = "drop"
    ) |>
    dplyr::arrange(.data$cluster_id)

  group_levels <- unique(as.character(sample_meta$group))
  cluster_profile <- profile_long |>
    dplyr::mutate(group = factor(.data$group, levels = group_levels)) |>
    dplyr::mutate(gene_name = pic_gene_name_of(.data$ens_gene, e2g), .after = "ens_gene")

  # 注: 図 (ggplot) はレポートが DEGCluster_profile から描くので、ここでは作らない。
  list(
    cluster_gene = cluster_gene,
    cluster_summary = cluster_summary,
    cluster_profile = cluster_profile,
    plot = NULL,
    merge_map = merge_map
  )
}

# ---------------------------------------------------------------------------
# pic mapping --count-mode exon+intron の補助: エキソンだけ・イントロンだけの表での検定
# ---------------------------------------------------------------------------

# <count_dir>_exon/ と <count_dir>_intron/ に deftable の全サンプルの表があれば、その 2 つのパス。無ければ NULL。
pic_split_count_dirs <- function(count_dir, def) {
  base <- sub("/+$", "", count_dir)
  dirs <- c(exon = paste0(base, "_exon"), intron = paste0(base, "_intron"))
  pref <- unique(def$count_prefix)
  ok <- all(vapply(dirs, function(d) all(file.exists(file.path(d, paste0(pref, ".txt.gz")))), logical(1)))
  if (ok) dirs else NULL
}

# 1 つの表 (エキソンだけ・イントロンだけ) で、合算と同じ design・比較・手法の検定を流す。
# 補正の係数はその表だけで決める。
pic_fit_part_stats <- function(count_dir, def, contrasts, e2g, args) {
  mat <- build_count_matrix(load_umi_tables(def, count_dir), e2g)
  fit <- fit_stats(prepare_stats(mat, def, args), contrasts, args)
  purrr::imap_dfr(fit$stats, function(res, cn) {
    cv <- contrasts[[cn]]
    tibble::tibble(aspect = format_contrast_label(cv[[2]], cv[[3]]), ens_gene = rownames(res),
                   log2FoldChange = as.numeric(res$log2FoldChange), padj = as.numeric(res$padj))
  })
}

# 合算の DEG を、エキソンだけ・イントロンだけの結果で分ける (合算で DEG でない遺伝子は NA)。
#   discordant            … どちらかが合算と逆向きに有意
#   both / exon_only / intron_only … 合算と同じ向きに有意なのが両方 / エキソンだけ / イントロンだけ
#   intron_fraction_shift … どちらも有意でなく、イントロンの log2FC が合算の向きに合算の半分に満たない
#                           (群全体のイントロンの割合の差による見かけの変化の疑い)
#   weak                  … どちらも有意でない (上に当たらないもの)
pic_exon_intron_class <- function(lfc, padj, e_lfc, e_padj, i_lfc, i_padj, fdr) {
  s <- sign(lfc)
  deg <- !is.na(padj) & padj < fdr & !is.na(lfc)
  es <- !is.na(e_padj) & e_padj < fdr & !is.na(e_lfc)
  isg <- !is.na(i_padj) & i_padj < fdr & !is.na(i_lfc)
  e_same <- es & sign(e_lfc) == s
  i_same <- isg & sign(i_lfc) == s
  shift <- !is.na(i_lfc) & i_lfc * s < abs(lfc) / 2
  cls <- ifelse((es & !e_same) | (isg & !i_same), "discordant",
         ifelse(e_same & i_same, "both",
         ifelse(e_same, "exon_only",
         ifelse(i_same, "intron_only",
         ifelse(shift, "intron_fraction_shift", "weak")))))
  ifelse(deg, cls, NA_character_)
}

# 合算の stats に exon_log2FC / exon_padj / intron_log2FC / intron_padj / exon_intron_class を足す。
add_exon_intron_columns <- function(stats, split_dirs, def, contrasts, e2g, args) {
  for (part in c("exon", "intron")) {
    message(sprintf("[INFO] Running the statistics on %s-only counts (%s)", part, split_dirs[[part]]))
    ps <- pic_fit_part_stats(split_dirs[[part]], def, contrasts, e2g, args)
    names(ps)[3:4] <- paste0(part, c("_log2FC", "_padj"))
    stats <- dplyr::left_join(stats, ps, by = c("aspect", "ens_gene"))
  }
  stats$exon_intron_class <- pic_exon_intron_class(
    stats$log2FoldChange, stats$padj, stats$exon_log2FC, stats$exon_padj,
    stats$intron_log2FC, stats$intron_padj, args$fdr)
  stats
}
