# 役割: 整形/エスケープ・group 色/名・パレット・ファイル登録・選択 UI 等の共通ヘルパ。
# 注記: report_build.R を責務別に分割したファイル。cmd_build_report.R が
#       report_build.R (ローダ) 経由で source する。単体では動作しない。

# 平坦化した deseq2/ 配下の suffix (<run>_<genome>) 付きサブフォルダのパス。
# deseq2/<genome>/ の genome ネストを廃した代わりに、フォルダ名で genome を識別する。
deg_dir_of        <- function(deseq2_dir, project) file.path(deseq2_dir, sprintf("DEG_%s", project))
degcluster_dir_of <- function(deseq2_dir, project) file.path(deg_dir_of(deseq2_dir, project), sprintf("DEGCluster_%s", project))
# cluster ごとの遺伝子数 (DEGCluster_summary の gene_count)。cluster_id -> 数 の名前付きベクトル。無ければ NULL。
# Cluster expression profiles と ORA の dot plot の見出し "c1 (2432)" の括弧の数に使う。
pic_cluster_gene_counts <- function(deseq2_dir, project) {
  if (is.null(deseq2_dir)) return(NULL)
  f <- file.path(degcluster_dir_of(deseq2_dir, project), sprintf("DEGCluster_summary_%s.csv", project))
  if (!file.exists(f)) return(NULL)
  summ <- tryCatch(suppressMessages(readr::read_csv(f, show_col_types = FALSE, progress = FALSE)), error = function(e) NULL)
  if (is.null(summ) || !all(c("cluster_id", "gene_count") %in% colnames(summ))) return(NULL)
  stats::setNames(summ$gene_count, as.character(summ$cluster_id))
}
pca_dir_of        <- function(deseq2_dir, project) file.path(deseq2_dir, sprintf("PCA_%s", project))

# 正規表現の特殊文字をエスケープ (project 名をファイル名の型に埋め込むため)。
pic_re_escape <- function(x) gsub("([.|()^${}+*?\\[\\]\\\\])", "\\\\\\1", x, perl = TRUE)

# aggregate_profile の CSV (この project のもの。無ければ従来どおり summary/ の全部)。
pic_aggregate_csvs <- function(base_dir, project = NULL) {
  csvs <- pic_list_summary(base_dir, "^aggregate_profile_.*\\.csv$")
  if (!is.null(project)) {
    hit <- csvs[basename(csvs) == sprintf("aggregate_profile_%s.csv", project)]
    if (length(hit) > 0) csvs <- hit
  }
  sort(csvs, method = "radix")
}

# pic report が HTML に埋め込む表 (= Downloads に並べる表) の一覧。out_dir からの相対パスで返す。
# パイプラインの出力の決まった場所・決まった名前だけを組み立てる。--out-dir は走査しない。
# ここに無いファイル (sample sheet・中間ファイル・他のツールの出力など) は
# Downloads にも埋め込みにも入れない (register_file がこの一覧で弾く)。
#   summary/  mapping_sum__<run>.tsv, deftable_<project>.tsv, aggregate_profile_<project>.csv
#   deseq2/   stats_ / correlation_ / UMI_count_ / normalizedCountTable_<project>.csv,
#             PCA_<p>/PCA_RegLog_ / PCA_Variance_<p>.csv,
#             DEG_<p>/DEGCluster_<p>/DEGCluster_profile_<p>.csv
#   enrich/   GSEA/<method>/GSEA_<method>_<contrast>_<project>.csv
#   (ORA は method ごとの結合 CSV をレポートの中で作る: register_virtual_file)
# xenograft では画分ごとに base_dir = <out_dir>/<frac> で呼び、分類サマリを別に足す。
pic_report_defined_files <- function(desc, base_dir, out_dir) {
  p <- desc$project; d <- desc$deseq2_dir
  abs <- c(
    utils::head(pic_list_summary(base_dir, "^mapping_sum__.*\\.tsv$"), 1),
    pic_project_deftable(base_dir, p),
    pic_aggregate_csvs(base_dir, p),
    file.path(pca_dir_of(d, p), sprintf(c("PCA_RegLog_%s.csv", "PCA_Variance_%s.csv"), p)),
    # 共変量 (pic deseq2 --covariate) の効果を除いた版。無ければ下の file.exists で落ちる
    file.path(pca_dir_of(d, p), sprintf(c("PCA_RegLog_covadj_%s.csv", "PCA_Variance_covadj_%s.csv"), p)),
    file.path(d, sprintf(c("correlation_%s.csv", "UMI_count_%s.csv", "normalizedCountTable_%s.csv", "stats_%s.csv"), p)),
    file.path(d, sprintf("correlation_covadj_%s.csv", p)),
    file.path(degcluster_dir_of(d, p), sprintf("DEGCluster_profile_%s.csv", p)),
    vapply(pic_gsea_csvs(desc$enrich_dir, p), function(x) x$csv, character(1)))
  abs <- abs[file.exists(abs) & !dir.exists(abs)]
  unique(vapply(abs, report_rel_path, character(1), base = out_dir, USE.NAMES = FALSE))
}

# 一覧 (options pic.report.defined) に足す / 一覧にあるか。
pic_report_define_files <- function(rels) {
  options(pic.report.defined = unique(c(getOption("pic.report.defined"), rels)))
}
pic_report_file_defined <- function(rel) {
  !is.null(rel) && nzchar(rel) && rel %in% getOption("pic.report.defined")
}

# 集計/中間テーブル (mapping_sum, deftable, aggregate_profile) は base_dir/summary/ に
# 集約される。新レイアウト (summary/) を優先し、無ければ base_dir 直下 (旧レイアウト) も
# 探すことで既存出力とも互換を保つ。full.names の結果を返す。
pic_list_summary <- function(base_dir, pattern) {
  hits <- list.files(file.path(base_dir, "summary"), pattern = pattern, full.names = TRUE)
  if (length(hits) == 0) hits <- list.files(base_dir, pattern = pattern, full.names = TRUE)
  sort(hits, method = "radix")
}

# 役割:
#   解析出力ディレクトリ (mapping / deseq2 / enrich) を読み取り、
#   自己完結型の HTML レポートを 1 ファイル生成する補助関数群。
# 入力:
#   <out-dir> 配下の mapping_sum__*.tsv, deseq2/stats_*.csv 等 (決まった場所だけ。pic_report_defined_files)。
# 出力:
#   <out-dir>/report_<project>.html (plotly + 画像を base64 で内包)。
# 注記:
#   PCA / heatmap / MA / volcano は plotly でインタラクティブ (hover でラベル)。
#   mapping QC は CSS で 100% 積み上げ棒 + データバー表。enrich plot は再生成して内包。

# ---------------------------------------------------------------------------
# 小物
# ---------------------------------------------------------------------------

html_escape <- function(x) {
  x <- as.character(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub('"', "&quot;", x, fixed = TRUE)
  x
}

fmt_int <- function(x) {
  formatC(round(as.numeric(x)), format = "d", big.mark = ",")
}

fmt_ratio <- function(x, digits = 1) {
  formatC(as.numeric(x), format = "f", digits = digits)
}

# project フォルダ (report 出力先) から見た相対パス。
report_rel_path <- function(path, base) {
  if (is.null(base) || !nzchar(base) || is.null(path) || !nzchar(path)) return("")
  p <- tryCatch(normalizePath(path, winslash = "/", mustWork = FALSE), error = function(e) path)
  b <- tryCatch(normalizePath(base, winslash = "/", mustWork = FALSE), error = function(e) base)
  b2 <- paste0(b, "/")
  if (startsWith(p, b2)) substring(p, nchar(b2) + 1) else basename(p)
}

# group 表示切替パネル (plotly 用: trace を on/off)。
group_toggle_panel <- function(group_pal) {
  if (is.null(group_pal) || length(group_pal) == 0) return("")
  items <- vapply(names(group_pal), function(g) sprintf(
    '<label class="pic-tgl"><input type="checkbox" class="pic-gtoggle" data-group="%s" checked><span class="pic-swatch" style="background:%s"></span>%s</label>',
    html_escape(g), unname(group_pal[[g]]), html_escape(g)), character(1))
  paste0('<h4>Groups</h4><div class="pic-tgl-list">', paste(items, collapse = ""), '</div>')
}

# sample 表示切替パネル (HTML テーブル用: 行/列を隠す)。ラベルは group 配色。
# data-sgroup にそのサンプルの group を持たせておくと、group を外したときに
# 対応するサンプル行を無効化 (グレーアウト) できる (report.js が使う)。
sample_toggle_panel <- function(samples, group_map = NULL, group_pal = NULL) {
  if (length(samples) == 0) return("")
  scol <- function(s) sample_color(s, group_map, group_pal)
  grpof <- function(s) if (!is.null(group_map) && s %in% names(group_map)) group_map[[s]] else s
  items <- vapply(samples, function(s) sprintf(
    '<label class="pic-tgl" data-sgroup="%s"><input type="checkbox" class="pic-stoggle" data-sample="%s" checked><span style="color:%s;font-weight:600">%s%s</span></label>',
    html_escape(grpof(s)), html_escape(s), scol(s), pic_batch_badge(s), html_escape(s)), character(1))
  paste0('<h4>Samples</h4><div class="pic-tgl-list">', paste(items, collapse = ""), '</div>')
}

# PCA の点に添える replicate 番号。sample 名の末尾 "_<数字>" をそのまま使い、
# 数字で終わらない名前には与えられた順の連番を割り当てる。
pic_replicate_labels <- function(samples) {
  pos <- regexpr("[0-9]+$", samples)
  out <- rep(NA_character_, length(samples))
  out[pos > 0] <- regmatches(samples, pos)
  miss <- is.na(out)
  if (any(miss)) out[miss] <- as.character(seq_len(sum(miss)))
  out
}

# PCA 用の group -> sample 階層パネル。group 行は折りたたみの見出しであり、
# 同時に配下サンプルを一括 on/off するトグルでもある。実際の計算対象はサンプル側の
# チェックだけで決まるので、group を外したあとに個別サンプルを選び直せる
# (group のチェックは配下の状態から checked / indeterminate が自動で決まる)。
#
# 全タブ共通のサンプル除外 (report.js の picExcl*) もこのパネルで操作する。どのタブの
# パネルを触っても、除外の状態は 1 つにまとめられ、全タブのパネルと図に反映される。
#
# group_only = TRUE: group だけを選ぶ木 (サンプルの行・開閉の矢印を出さない)。DEG の M-A / Volcano と
# Enrichment のように、結果が group 単位で個々のサンプルを外しても意味がないタブ用。除外の状態は
# ほかのタブと同じ 1 つで、group は配下のサンプルが 1 つでも残っていれば「含む」(チェックあり) と表示し、
# チェックを外すと配下を全部外す (report.js の exSyncTrees / pic-tree-gonly)。
group_sample_tree_panel <- function(samples, groups, group_pal = NULL, group_map = NULL, group_only = FALSE) {
  if (length(samples) == 0 || length(samples) != length(groups)) return("")
  ug <- unique(groups)
  if (!is.null(group_pal)) ug <- pic_reorder_vec(ug, names(group_pal))
  if (isTRUE(group_only)) {
    blocks <- vapply(ug, function(g) {
      n <- sum(groups == g)
      sw <- if (!is.null(group_pal) && g %in% names(group_pal))
        sprintf('<span class="pic-swatch" style="background:%s"></span>', unname(group_pal[[g]])) else ""
      sprintf(paste0('<label class="pic-tree-g pic-tree-g1">',
                     '<input type="checkbox" class="pic-gtoggle" data-group="%s" checked>',
                     '%s<span class="pic-tree-name">%s</span><span class="pic-tree-n">%d</span></label>'),
              html_escape(g), sw, html_escape(g), n)
    }, character(1))
    return(paste0('<h4>Groups</h4><div class="pic-tree pic-tree-gonly">', paste(blocks, collapse = ""), '</div>'))
  }
  blocks <- vapply(ug, function(g) {
    idx <- which(groups == g)
    sw <- if (!is.null(group_pal) && g %in% names(group_pal))
      sprintf('<span class="pic-swatch" style="background:%s"></span>', unname(group_pal[[g]])) else ""
    kids <- vapply(idx, function(i) {
      s <- samples[[i]]
      sprintf(paste0('<label class="pic-tgl"><input type="checkbox" class="pic-stoggle" ',
                     'data-sample="%s" data-sgroup="%s" checked>',
                     '<span style="color:%s;font-weight:600">%s%s</span></label>'),
              html_escape(s), html_escape(g), sample_color(s, group_map, group_pal),
              pic_batch_badge(s), html_escape(s))
    }, character(1))
    # summary 内は label で包まない: label だとチェックと折りたたみが同時に起きるため、
    # チェックボックスは単独で置き (JS が click を stopPropagation)、名前部分の
    # クリックだけが開閉に効くようにする。
    # 既定は折りたたみ (open を付けない): group 一覧を一望でき、必要な群だけ開く。
    sprintf(paste0('<details class="pic-tree-g"><summary>',
                   '<span class="pic-tree-arrow"></span>',
                   '<input type="checkbox" class="pic-gtoggle" data-group="%s" checked>',
                   '%s<span class="pic-tree-name">%s</span>',
                   '<span class="pic-tree-n">%d</span>',
                   '</summary><div class="pic-tree-s">%s</div></details>'),
            html_escape(g), sw, html_escape(g), length(idx), paste(kids, collapse = ""))
  }, character(1))
  paste0('<h4>Groups</h4><div class="pic-tree">', paste(blocks, collapse = ""), '</div>')
}

# 「ここで選択」を明示する目立つ案内バッジ。
pick_hint <- function(text) {
  sprintf('<div class="pic-pick"><span class="pic-pick-ic">&#128071;</span><span>%s</span></div>', text)
}

# サブタブ内タイトル行 (左=タイトル / 右=アクションボタン群)。title は HTML 済み。
sub_head <- function(title_html, ...) {
  actions <- paste(c(...), collapse = "")
  sprintf('<div class="pic-sub-hd"><h3>%s</h3><span class="pic-sub-hd-actions">%s</span></div>',
          title_html, actions)
}

# HTML 要素 (id=cap_id) を PNG 画像でダウンロードするボタン。
png_button <- function(cap_id, name) {
  sprintf('<button class="pic-png-btn" type="button" data-cap="%s" data-name="%s">Download PNG</button>',
          html_escape(cap_id), html_escape(name))
}

# 画面に出す遺伝子のラベル: 遺伝子名 (ext_gene) を前面に、名前が空 (NA・""・空白) なら ID で埋める
# (deseq2 の出力と同じ規則。古い出力に空の ext_gene が残っていても同じ見え方にする)。
pic_gene_label <- function(name, id) {
  id <- as.character(id)
  if (is.null(name)) return(id)
  nm <- as.character(name)
  miss <- is.na(nm) | !nzchar(trimws(nm))
  nm[miss] <- id[miss]
  nm
}

# ファイル名 (相対パス) から、その中身の短い説明を返す。
file_desc <- function(rel) {
  b <- basename(rel)
  d <- function(...) paste0(...)
  cpm <- isTRUE(getOption("pic.report.cpm"))
  logx <- if (cpm) "log2 CPM" else "regularized-log transform"
  if (grepl("^xenograft_classify_summary", b)) return("Xenograft read classification summary (per-sample genome split: graft/host/both/neither/ambiguous).")
  if (grepl("^mapping_sum", b)) return("Per-sample mapping/QC summary (read fate, total reads, UMIs, genes).")
  if (grepl("^sample_sheet", b)) return("Input sample sheet (fastq prefix, barcode, sample, group).")
  if (grepl("^deftable", b)) return("Sample definition table (count prefix, sample, group).")
  if (grepl("^Num_UMIs_genes", b)) return("Per-sample UMI and detected-gene counts.")
  if (grepl("^UMI_count", b)) return("Raw UMI count matrix (genes × samples).")
  if (grepl("^normalizedCountTable", b)) return(if (cpm) "Counts per million, TMM-normalized (genes × samples)." else "Size-factor normalized counts (genes × samples).")
  if (grepl("^DEG_normalizedCountTable", b)) return(d(if (cpm) "CPM" else "Normalized counts", " restricted to DEGs (heatmap input)."))
  if (grepl("^stats", b)) return("Differential-expression statistics for all contrasts.")
  if (grepl("^correlation_covadj_", b)) return("Sample-to-sample correlation matrix, covariate effect removed.")
  if (grepl("^correlation", b)) return("Sample-to-sample correlation matrix.")
  if (grepl("PCA_RegLog_covadj_", b)) return(d("PCA sample coordinates (", logx, "), covariate effect removed."))
  if (grepl("PCA_RegLog", b)) return(d("PCA sample coordinates (", logx, ")."))
  if (grepl("PCA_Variance_covadj_", b)) return("PCA variance explained per component, covariate effect removed.")
  if (grepl("PCA.*[Vv]ar", b) || grepl("variance", b)) return("PCA variance explained per component.")
  if (grepl("DEGCluster_profile", b)) return("Per-cluster gene expression profile (values by group).")
  if (grepl("DEGCluster_gene_for_ora", b)) return("Gene-to-cluster assignment used as ORA input.")
  if (grepl("DEGCluster_merge_map", b)) return("Mapping of merged DEG clusters.")
  if (grepl("DEGCluster_summary", b)) return("DEG cluster summary (size and membership per cluster).")
  if (grepl("DEGCluster", b)) return("DEG clustering result.")
  if (grepl("^DEGList|DEG_", b)) return("Differentially expressed gene list.")
  if (grepl("aggregate_profile", b)) return("Gene-body aggregation profile (TSS→TES metagene).")
  m <- regmatches(b, regexpr("^GSEA_([A-Za-z0-9]+)_(.+?)_", b, perl = TRUE))
  if (grepl("^GSEA_", b)) {
    mm <- regmatches(b, regexec("^GSEA_([A-Za-z0-9]+)_(.+)_[^_]+_[^_]+\\.csv$", b))[[1]]
    if (length(mm) >= 3) return(d("GSEA result — ", mm[[2]], ", contrast ", gsub("_vs_", " / ", mm[[3]]), "."))
    return("GSEA enrichment result.")
  }
  if (grepl("^ORA_", b)) {
    mm <- regmatches(b, regexec("^ORA_([A-Za-z0-9]+)_", b))[[1]]
    if (length(mm) >= 2) return(d("ORA result — ", mm[[2]], " (all clusters combined)."))
    return("ORA enrichment result (all clusters).")
  }
  mm <- regmatches(b, regexec("^([A-Za-z0-9]+)_cluster_([0-9]+)_", b))[[1]]
  if (length(mm) >= 3) return(d("ORA result — ", mm[[2]], ", cluster ", mm[[3]], "."))
  if (grepl("\\.txt\\.gz$|counts", rel)) return("Per-sample gene count table.")
  "Source data table."
}

# 相対パスからカタログ用のカテゴリ (見出し + 対応タブ id) を返す。タブ順に並べる。
# rel の分類。enrich は enrich/GSEA (パス)、aggregate は aggregate_profile_* (basename)、
# xenograft は <frac>/... の画分プレフィックスで判定。
# xenograft (先頭が graft//host/) では title に画分を付けて Downloads で区別する。
file_category <- function(rel) {
  b <- basename(rel)
  if (grepl("^xenograft_classify_summary", b)) return(list(key = "split", title = "Genome split", tab = "genomesplit"))
  frac <- if (grepl("^(graft|host)/", rel)) sub("^(graft|host)/.*$", "\\1", rel) else ""
  base <-
    if (grepl("enrich", rel, fixed = TRUE) && grepl("(^|/)GSEA/", rel)) list(key = "gsea", title = "Enrichment — GSEA", tab = "enrich")
    else if (grepl("enrich", rel, fixed = TRUE) && grepl("(^|/)ORA/", rel)) list(key = "ora", title = "Enrichment — ORA", tab = "enrich")
    else if (grepl("^aggregate_profile", b)) list(key = "agg", title = "Aggregation", tab = "qc")
    else if (grepl("correlation", b)) list(key = "cor", title = "Sample Correlation", tab = "cor")
    else if (grepl("PCA", b)) list(key = "pca", title = "PCA", tab = "pca")
    else if (grepl("^stats|DEG", b)) list(key = "deg", title = "Differential Expression", tab = "deg")
    else if (grepl("UMI_count|normalizedCountTable", b)) list(key = "expr", title = "Count Table", tab = "expr")
    else list(key = "mapping", title = "Mapping", tab = "qc")
  if (nzchar(frac)) base$title <- sprintf("%s — %s", base$title, frac)
  base
}

# 埋め込みファイルの id (HTML の data-file と JS の参照に使う)。英数字以外を「_」にまとめるだけだと、
# 群名に + - を含むとき「label-_tuc+_vs_label+_tuc-」も「label+_tuc-_vs_label-_tuc+」も
# 「label_tuc_vs_label_tuc_」になり、別の比較のファイルが同じ id になる (最初の 1 つしか
# 埋め込まれず、どの比較の Download も同じ CSV になる)。英数字と _ . / 以外の文字は
# 「x<16 進の文字コード>」に置き換えてから まとめる (+ -> x2B, - -> x2D)。
# 英数字と _ . / だけのパスでは今までと同じ id になる。
pic_report_file_id <- function(rel) {
  if (grepl("[^A-Za-z0-9_./]", rel)) {
    ch <- strsplit(enc2utf8(rel), "")[[1]]
    bad <- !grepl("^[A-Za-z0-9_./]$", ch)
    ch[bad] <- vapply(ch[bad], function(c) paste0("x", paste(sprintf("%X", utf8ToInt(c)), collapse = "")), character(1))
    rel <- paste(ch, collapse = "")
  }
  gsub("[^A-Za-z0-9]+", "_", rel)
}

# ファイル (相対パス) を gzip+base64 で埋め込みレジストリに登録し、id を返す。
register_file <- function(rel) {
  reg <- getOption("pic.report.reg"); proj <- getOption("pic.report.projdir")
  if (is.null(reg) || is.null(proj) || is.null(rel) || !nzchar(rel)) return(NULL)
  if (!pic_report_file_defined(rel)) return(NULL)   # 定義した表だけ (pic_report_defined_files)
  if (is.null(reg$files)) reg$files <- list()
  id <- pic_report_file_id(rel)
  if (!is.null(reg$files[[id]])) return(id)
  abs <- file.path(proj, rel)
  if (!file.exists(abs) || dir.exists(abs)) return(NULL)
  # 先に並べて作ってあればそれを使う (report_parallel.R の pic_report_prefetch_gz)
  cache <- getOption("pic.report.gz_cache")
  gz <- if (!is.null(cache) && exists(abs, envir = cache, inherits = FALSE)) get(abs, envir = cache, inherits = FALSE)
        else pic_report_file_gz(abs)
  if (is.null(gz)) return(NULL)
  cat_i <- file_category(rel)
  # 中身は CSV にそろえてある (pic_report_dl_bytes) ので、名前も .tsv / .txt は .csv にする
  reg$files[[id]] <- list(name = pic_report_dl_name(rel), path = rel, desc = file_desc(rel),
                          cat = cat_i$title, tab = cat_i$tab, gz = gz)
  id
}

# メモリ上の文字列を仮想ファイルとして埋め込み登録し、id を返す (ORA 結合 CSV 用)。
register_virtual_file <- function(rel, content, desc = NULL) {
  reg <- getOption("pic.report.reg")
  if (is.null(reg) || is.null(content)) return(NULL)
  if (is.null(reg$files)) reg$files <- list()
  id <- pic_report_file_id(rel)
  if (!is.null(reg$files[[id]])) return(id)
  gz <- tryCatch(jsonlite::base64_enc(memCompress(pic_csv_bom(charToRaw(enc2utf8(content))), "gzip")), error = function(e) NULL)
  if (is.null(gz)) return(NULL)
  cat_i <- file_category(rel)
  reg$files[[id]] <- list(name = basename(rel), path = rel,
                          desc = if (!is.null(desc)) desc else file_desc(rel),
                          cat = cat_i$title, tab = cat_i$tab, gz = gz)
  id
}

# 元データのダウンロードボタン。ファイルを HTML に埋め込み、クリックで DL (自己完結)。
src_note <- function(rel) {
  id <- register_file(rel)
  if (is.null(id)) return("")
  ext <- toupper(tools::file_ext(pic_report_dl_name(rel)))
  label <- if (nzchar(ext)) sprintf("Download %s", ext) else "Download"
  sprintf('<span class="pic-src"><a class="pic-dlcsv" role="button" tabindex="0" data-file="%s">%s</a></span>',
          id, html_escape(label))
}

# group 名をその group 色に対応させる (大文字小文字は無視)。無ければ NULL。
group_color <- function(g, group_pal) {
  if (is.null(group_pal)) return(NULL)
  idx <- match(tolower(g), tolower(names(group_pal)))
  if (!is.na(idx)) unname(group_pal[[idx]]) else NULL
}

# group 色 (大文字小文字は無視)。見つからなければ default。
group_color_or <- function(g, group_pal, default = "#1f2933") {
  col <- group_color(g, group_pal)
  if (!is.null(col)) col else default
}

# group 名 -> deftable どおりの正規名 (大文字小文字は無視)。見つからなければそのまま。
group_name_of <- function(g, group_pal) {
  if (is.null(group_pal)) return(g)
  idx <- match(tolower(g), tolower(names(group_pal)))
  if (!is.na(idx)) names(group_pal)[[idx]] else g
}

# --- batch (sample_sheet の batch 列) の表現 --------------------------------
# group の「色相」はそのままに、batch を「濃淡」と「塗り / 白抜き」で区別する。
# batch 情報が無いレポートでは全ての関数が従来どおりの見た目を返す。
PIC_BATCH <- new.env(parent = emptyenv())

pic_set_batch_info <- function(map = NULL, levels = NULL) {
  assign("map", map, envir = PIC_BATCH)
  assign("levels", levels, envir = PIC_BATCH)
}
pic_batch_map <- function() if (exists("map", envir = PIC_BATCH)) get("map", envir = PIC_BATCH) else NULL
pic_batch_levels <- function() if (exists("levels", envir = PIC_BATCH)) get("levels", envir = PIC_BATCH) else NULL
pic_has_batch <- function() {
  m <- pic_batch_map()
  !is.null(m) && length(m) > 0 && length(unique(as.character(m))) > 1
}
pic_batch_of <- function(s) {
  m <- pic_batch_map()
  if (is.null(m) || !(s %in% names(m))) NA_character_ else unname(as.character(m[[s]]))
}
pic_batch_index <- function(s) {
  b <- pic_batch_of(s); lv <- pic_batch_levels()
  if (is.na(b) || is.null(lv)) return(NA_integer_)
  i <- match(b, lv)
  if (is.na(i)) NA_integer_ else i
}

# batch ごとの濃淡 (正=白方向 / 負=黒方向)、ラベル用グリフ、plotly マーカー記号。
PIC_BATCH_SHADE  <- c(0, 0.40, -0.35, 0.62, -0.55, 0.22)
PIC_BATCH_GLYPH  <- c("\u25CF", "\u25CB", "\u25C6", "\u25C7", "\u25A0", "\u25A1")
PIC_BATCH_SYMBOL <- c("circle", "circle-open", "diamond", "diamond-open", "square", "square-open")
pic_batch_pick <- function(v, i) v[[((i - 1L) %% length(v)) + 1L]]

# hex 色を白 (f>0) / 黒 (f<0) 方向に |f| の割合だけ寄せる。
pic_shade <- function(hex, f) {
  if (is.null(hex) || is.na(hex) || !nzchar(hex) || substr(hex, 1, 1) != "#") return(hex)
  if (identical(f, 0)) return(hex)
  v <- grDevices::col2rgb(hex)[, 1]
  target <- if (f >= 0) 255 else 0
  o <- v + (target - v) * abs(f)
  grDevices::rgb(o[[1]], o[[2]], o[[3]], maxColorValue = 255)
}

# group 色を、そのサンプルの batch に応じた濃淡へ変換する。
pic_batch_shade_color <- function(col, s) {
  if (!pic_has_batch()) return(col)
  i <- pic_batch_index(s)
  if (is.na(i)) return(col)
  pic_shade(col, pic_batch_pick(PIC_BATCH_SHADE, i))
}

# サンプル名の前に付ける batch バッジ (塗り丸 / 白丸 / 菱形 ...)。
pic_batch_badge <- function(s, col = NULL) {
  if (!pic_has_batch()) return("")
  i <- pic_batch_index(s)
  if (is.na(i)) return("")
  sprintf('<span class="pic-bbadge" style="color:%s" title="batch: %s">%s</span>',
          if (is.null(col)) "currentColor" else col,
          html_escape(pic_batch_of(s)), pic_batch_pick(PIC_BATCH_GLYPH, i))
}

# batch の凡例 (バッジ + batch 名)。batch が無ければ "".
pic_batch_legend <- function() {
  if (!pic_has_batch()) return("")
  lv <- pic_batch_levels()
  items <- vapply(seq_along(lv), function(i) sprintf(
    '<span class="pic-legend-item">%s%s</span>',
    sprintf('<span class="pic-bbadge">%s</span>', pic_batch_pick(PIC_BATCH_GLYPH, i)),
    html_escape(lv[[i]])), character(1))
  sprintf('<div class="pic-legend" style="margin-left:0;margin-bottom:6px"><span class="pic-legend-item" style="color:var(--muted)">batch:</span>%s</div>',
          paste(items, collapse = ""))
}

# sample -> その group 色 (group_map 経由)。見つからなければ default。
# batch があれば、その batch に応じた濃淡へ変換して返す。
sample_color <- function(s, group_map, group_pal, default = "#333333") {
  g <- if (!is.null(group_map) && s %in% names(group_map)) group_map[[s]] else s
  col <- if (!is.null(group_pal) && g %in% names(group_pal)) unname(group_pal[[g]]) else default
  pic_batch_shade_color(col, s)
}

# group_pal が無ければ groups から生成し、欠けている group を補完したパレットを返す。
ensure_palette <- function(group_pal, groups) {
  pal <- if (!is.null(group_pal)) group_pal else group_palette(groups)
  miss <- setdiff(groups, names(pal))
  if (length(miss) > 0) pal <- c(pal, group_palette(miss))
  pal
}

# group 名を group 色の <span> で装飾 (plotly の name/legend でも色付き文字になる)。
group_span <- function(g, group_pal) {
  col <- group_color(g, group_pal)
  if (!is.null(col)) sprintf('<span style="color:%s">%s</span>', col, html_escape(g)) else html_escape(g)
}

# "a_vs_b" 形式の contrast を group 色付きの "a / b" にする。
color_vs_contrast <- function(cf, group_pal) {
  parts <- strsplit(cf, "_vs_", fixed = TRUE)[[1]]
  paste(vapply(parts, function(p) group_span(p, group_pal), character(1)),
        collapse = ' <span style="color:var(--muted)">/</span> ')
}

# contrast 名 ("groupA / groupB") の各 group をその group 色で装飾する。
color_contrast <- function(contrast, group_pal) {
  if (is.null(contrast) || !nzchar(contrast)) return(html_escape(contrast))
  parts <- trimws(strsplit(contrast, "/", fixed = TRUE)[[1]])
  gl <- if (!is.null(group_pal)) tolower(names(group_pal)) else character(0)
  colored <- vapply(parts, function(p) {
    idx <- match(tolower(p), gl)
    col <- if (!is.na(idx)) unname(group_pal[[idx]]) else NULL
    if (!is.null(col)) sprintf('<span style="color:%s;font-weight:700">%s</span>', col, html_escape(p))
    else html_escape(p)
  }, character(1))
  paste(colored, collapse = ' <span style="color:var(--muted)">/</span> ')
}

# 複数ブロックをチェックボックスで表示選択する UI。既定は先頭のみ表示。
# items: list(list(id=, label=, html=, checked=logical), ...)
# ブロックが 1 つだけなら選択 UI は付けずにそのまま表示する。
# ctrl_extra: 左パネルの先頭に置く HTML (サンプル除外のパネルなど)。既定 "" で従来どおり。
# method_src = TRUE: 選択 (見出し + ラジオ) を .pic-method-src で包む。report.js がこれを隠し、
#   タブの見出しの右に置くリスト (select) から操作する (Enrichment の method)。
build_select_group <- function(items, prefix = "", ctrl_title = NULL, view_header = "", ctrl_extra = "",
                               method_src = FALSE) {
  items <- Filter(function(it) !is.null(it$html) && nzchar(it$html), items)
  if (length(items) == 0) return(if (nzchar(prefix) || nzchar(view_header))
    sprintf('<div class="pic-select-item">%s%s</div>', view_header, prefix) else "")
  rname <- paste0("sel_", gsub("[^A-Za-z0-9_]", "", items[[1]]$id))
  bar <- vapply(items, function(it) {
    ck <- if (isTRUE(it$checked)) " checked" else ""
    sprintf('<label class="pic-select-chk"><input type="radio" name="%s" data-target="%s"%s>%s</label>',
            rname, html_escape(it$id), ck, html_escape(it$label))
  }, character(1))
  blk <- vapply(items, function(it) {
    hid <- if (isTRUE(it$checked)) "" else " hidden"
    sprintf('<div class="pic-select-item" id="%s"%s>%s</div>', html_escape(it$id), hid, it$html)
  }, character(1))
  head_html <- if (!is.null(ctrl_title)) sprintf('<h4>%s</h4>', html_escape(ctrl_title)) else ""
  sel_html <- paste0(head_html, '<div class="pic-select-bar">', paste(bar, collapse = ""), '</div>')
  if (isTRUE(method_src))
    sel_html <- sprintf('<div class="pic-method-src" data-title="%s">%s</div>',
                        html_escape(if (is.null(ctrl_title)) "Method" else ctrl_title), sel_html)
  # 左 = ラジオ選択 / 右 = タイトル行 + (prefix +) 選択ブロック
  # 左の並び: ctrl_extra (群とサンプルの除外) を一番上、その下に選択
  paste0('<div class="pic-selgrid"><div class="pic-selgrid-ctrl"><!--SUBNAV-->', ctrl_extra, sel_html, '</div><div class="pic-selgrid-view">', view_header, prefix,
         paste(blk, collapse = ""), '</div></div>')
}

# contrast を group×group の行列で選ばせる UI。
# 各セル (group i × group j) に、その 2 群の比較があれば DEG 数 + チェックボックス。
# entries: list(list(aspect=, count=, checked=, attr=))
#   attr は checkbox に付与する属性 (例: 'data-target="id"' や 'data-axis="r" data-key="k"')。
# groups: 表示順の group ベクトル (contrast は大文字小文字を無視して照合)。
build_group_matrix <- function(entries, groups, group_pal = NULL, show_count = TRUE, radio_name = NULL) {
  if (length(groups) < 2 || length(entries) == 0) return("")
  gl <- tolower(groups)
  cellmap <- list()
  for (e in entries) {
    sp <- strsplit(e$aspect, " / ", fixed = TRUE)[[1]]
    a <- tolower(trimws(sp[[1]])); b <- if (length(sp) >= 2) tolower(trimws(sp[[2]])) else ""
    ia <- match(a, gl); ib <- match(b, gl)
    if (is.na(ia) || is.na(ib)) next
    # tooltip 用の表示名は deftable どおりの casing (contrast データは小文字化されている)
    e$aspect_disp <- if (length(sp) >= 2) paste0(groups[[ia]], " / ", groups[[ib]]) else groups[[ia]]
    cellmap[[paste0(min(ia, ib), "_", max(ia, ib))]] <- e
  }
  if (length(cellmap) == 0) return("")
  # DEG 数を白→赤のヒートマップ色に (数値は出さず色で多寡を示す)。sqrt スケールで低値も視認可能に。
  cnt_of <- function(e) suppressWarnings(as.numeric(e$count))
  vmax <- suppressWarnings(max(vapply(cellmap, function(e) { v <- cnt_of(e); if (is.finite(v)) v else NA_real_ }, numeric(1)), na.rm = TRUE))
  heat_col <- function(v) {
    if (!is.finite(v) || !is.finite(vmax) || vmax <= 0) return(NA_character_)
    t <- sqrt(max(0, min(1, v / vmax)))
    mix <- function(a, b) round(a + t * (b - a))
    sprintf("rgb(%d,%d,%d)", mix(255, 178), mix(255, 24), mix(255, 43))  # #ffffff -> #b2182b
  }
  hcol <- function(g) group_color_or(g, group_pal)
  n <- length(groups)
  # 上三角 (row < col) だけに比較があるので、最初の群の列と最後の群の行は出さない (いつも空になるため)
  col_idx <- seq_len(n)[-1L]
  row_idx <- seq_len(n - 1L)
  ths <- paste(vapply(col_idx, function(j)
    sprintf('<th class="pic-cmx-h"><span style="color:%s">%s</span></th>', hcol(groups[[j]]), html_escape(groups[[j]])),
    character(1)), collapse = "")
  header <- sprintf('<tr><th class="pic-cmx-corner"></th>%s</tr>', ths)
  rows_html <- character(0)
  for (i in row_idx) {
    rh <- sprintf('<th class="pic-cmx-rh"><span style="color:%s">%s</span></th>', hcol(groups[[i]]), html_escape(groups[[i]]))
    cs <- character(0)
    for (j in col_idx) {
      # 各比較は上三角 (row < col) の 1 セルにのみ表示し、重複を避ける
      e <- if (i < j) cellmap[[paste0(i, "_", j)]] else NULL
      if (is.null(e)) { cs <- c(cs, '<td class="pic-cmx-empty"></td>'); next }
      ck <- if (isTRUE(e$checked)) " checked" else ""
      # 選ばれているマス (pic-cmx-sel) は内側の枠で示す。report.js が選び替えのたびに付け直す
      sel_cls <- if (isTRUE(e$checked)) " pic-cmx-sel" else ""
      cnt <- if (show_count && !is.null(e$count) && is.finite(suppressWarnings(as.numeric(e$count))))
               sprintf('<span class="pic-cmx-n">%s</span>', fmt_int(e$count)) else ""
      inp <- if (!is.null(radio_name)) sprintf('type="radio" name="%s"', html_escape(radio_name)) else 'type="checkbox"'
      cv <- cnt_of(e); col <- heat_col(cv)
      bg <- if (!is.na(col)) sprintf(' style="background:%s"', col) else ""
      hcls <- if (!is.na(col)) " pic-cmx-heat" else ""
      disp <- if (!is.null(e$aspect_disp)) e$aspect_disp else e$aspect
      ttl <- if (is.finite(cv)) sprintf("%s — %s DEGs", disp, fmt_int(cv)) else disp
      cs <- c(cs, sprintf('<td class="pic-cmx-cell%s%s" title="%s"%s><label>%s<input %s %s%s aria-label="%s"></label></td>',
                          hcls, sel_cls, html_escape(ttl), bg, cnt, inp, e$attr, ck, html_escape(disp)))
    }
    rows_html <- c(rows_html, sprintf('<tr>%s%s</tr>', rh, paste(cs, collapse = "")))
  }
  cls <- if (show_count) "pic-cmatrix" else "pic-cmatrix pic-cmx-nocount"
  sprintf('<div class="pic-cmx-wrap"><table class="%s"><thead>%s</thead><tbody>%s</tbody></table></div>',
          cls, header, paste(rows_html, collapse = ""))
}

# 2 軸 (行 = contrast, 列 = method) をチェックボックスで選び、両方選択のセルのみ表示。
# row_groups を渡すと、行 (contrast) の選択を group×group 行列で提示する。
build_matrix_group <- function(rows, cols, cell_html, row_title = "Comparison", col_title = "Method",
                               row_groups = NULL, row_counts = NULL, group_pal = NULL, view_header = "",
                               id_prefix = "", ctrl_extra = "") {
  if (length(rows) == 0 || length(cols) == 0) return("")
  first_row <- rows[[1]]$key
  first_col <- cols[[1]]
  # 行 (contrast) セレクタ: group 行列 or 線形バー。radio name は id_prefix で一意化
  # (xenograft で graft/host の GSEA 行列が同名ラジオになり相互干渉するのを防ぐ)
  rname <- paste0(id_prefix, "gseacon_", gsub("[^A-Za-z0-9_]", "", rows[[1]]$key))
  gm <- ""
  if (!is.null(row_groups) && length(row_groups) >= 2) {
    entries <- lapply(seq_along(rows), function(i) list(
      aspect = rows[[i]]$label,
      count = if (!is.null(row_counts)) row_counts[[rows[[i]]$key]] else NULL,
      checked = (i == 1L),
      attr = sprintf('data-axis="r" data-key="%s"', html_escape(rows[[i]]$key))))
    gm <- build_group_matrix(entries, row_groups, group_pal, show_count = FALSE, radio_name = rname)
  }
  row_sel <- if (nzchar(gm)) gm else {
    row_bar <- vapply(seq_along(rows), function(i) {
      ck <- if (i == 1L) " checked" else ""
      sprintf('<label class="pic-select-chk"><input type="radio" name="%s" data-axis="r"%s data-key="%s">%s</label>',
              rname, ck, html_escape(rows[[i]]$key), html_escape(rows[[i]]$label))
    }, character(1))
    sprintf('<div class="pic-select-bar"><span class="pic-select-lbl">%s:</span>%s</div>',
            html_escape(row_title), paste(row_bar, collapse = ""))
  }
  cname <- paste0(id_prefix, "gseameth_", gsub("[^A-Za-z0-9_]", "", cols[[1]]))
  col_bar <- vapply(seq_along(cols), function(i) {
    ck <- if (i == 1L) " checked" else ""
    sprintf('<label class="pic-select-chk"><input type="radio" name="%s" data-axis="c"%s data-key="%s">%s</label>',
            cname, ck, html_escape(cols[[i]]), html_escape(cols[[i]]))
  }, character(1))
  cells <- character(0)
  for (r in rows) {
    for (co in cols) {
      h <- cell_html(r$key, co)
      if (is.null(h) || !nzchar(h)) next
      vis <- (r$key == first_row && co == first_col)
      hid <- if (vis) "" else " hidden"
      cells <- c(cells, sprintf('<div class="pic-select-item" data-r="%s" data-c="%s"%s>%s</div>',
                                html_escape(r$key), html_escape(co), hid, h))
    }
  }
  if (length(cells) == 0) return("")
  # 左 (.pic-matrix-sel) = Comparison(行列) (+ 隠した Method)、右 = プロット
  comp_hdr <- if (nzchar(gm)) sprintf('<h4>%s</h4>', html_escape(row_title)) else ""
  # 列 (method) の選択は .pic-method-src で包む。report.js が隠し、タブの見出しの右のリストから操作する。
  # 左の並び: ctrl_extra (群とサンプルの除外) を一番上、その下に Comparison
  sprintf(paste0('<div class="pic-matrix"><div class="pic-matrix-sel"><!--SUBNAV-->%s%s%s',
                 '<div class="pic-method-src" data-title="%s"><h4>%s</h4><div class="pic-select-bar">%s</div></div></div>',
                 '<div class="pic-matrix-cells">%s%s</div></div>'),
          ctrl_extra, comp_hdr, row_sel, html_escape(col_title), html_escape(col_title), paste(col_bar, collapse = ""),
          view_header, paste(cells, collapse = ""))
}

# plot 仕様を共有レジストリ env に登録する
pic_report_registry <- function() {
  reg <- new.env(parent = emptyenv())
  reg$plots <- list()
  reg$expr <- list()   # 遺伝子発現データ (id -> normalized counts など)
  reg$pca <- list()    # 部分集合 PCA 用の log の発現行列 (id -> samples/groups/mat)
  reg$meta <- NULL     # サンプル除外の状態の鍵などに使う情報 (project / out_dir など。PIC_META)
  reg
}

register_plot <- function(reg, id, spec) {
  reg$plots[[id]] <- spec
  invisible(id)
}


# --- 共変量 (pic deseq2 --covariate) の補正なし / 効果を除いた版の切り替え ------------------
# raw_html (補正なし) と adj_html (*covadj_* から作った同じ節) を並べ、切り替えのボタンを置く。
# ボタンは DEG の「Heatmap | M-A / Volcano」と同じ部品 (.pic-subtabs / .pic-subtabbtn) で作り、
# pic_tab_panel がタブの見出し (タイトルの隣) へ移す (.pic-covsel が目印。data-sub は付けない)。
# adj は最初は隠す。説明文 (pic-note) は raw の分だけ残す (タブの info に集める)。
# 見出しの右に移るダウンロード・PNG ボタンには data-covview を付け、表示中の版の分だけ見せる (report.js)。
# adj_html が空なら raw_html をそのまま返す (共変量の無い解析では何も変わらない)。
# 表示の名前は、ほかのタブ名と同じく頭を大文字にする (列名 donor -> "Donor effect removed")。
pic_ucfirst <- function(x) sub("^(.)", "\\U\\1", x, perl = TRUE)
pic_covadj_views <- function(raw_html, adj_html, covariates = NULL) {
  if (is.null(adj_html) || !nzchar(adj_html) || is.null(raw_html) || !nzchar(raw_html)) return(raw_html)
  lab <- if (length(covariates)) paste(pic_ucfirst(covariates), collapse = " + ") else "Covariate"
  nm <- if (length(covariates)) paste(covariates, collapse = " + ") else "covariate"
  mark <- function(h, view, hide) {
    st <- if (hide) ' style="display:none"' else ""
    h <- gsub('<a class="pic-dlcsv', sprintf('<a data-covview="%s"%s class="pic-dlcsv', view, st), h, fixed = TRUE)
    gsub('<button class="pic-png-btn"', sprintf('<button data-covview="%s"%s class="pic-png-btn"', view, st), h, fixed = TRUE)
  }
  adj_html <- gsub('<p class="pic-note">.*?</p>', '', adj_html, perl = TRUE)
  sel <- sprintf(paste0(
    '<nav class="pic-subtabs pic-covsel" aria-label="Covariate">',
    '<button class="pic-subtabbtn pic-covsel-btn active" type="button" data-covsel="raw">Uncorrected</button>',
    '<button class="pic-subtabbtn pic-covsel-btn" type="button" data-covsel="adj">%s effect removed</button></nav>'),
    html_escape(lab))
  note <- sprintf(paste0(
    '<p class="pic-note"><b>Uncorrected / %s effect removed:</b> the statistical design includes %s as a covariate. ',
    '&ldquo;%s effect removed&rdquo; shows the same view after removing the %s effect with ',
    '<code>limma::removeBatchEffect</code> (group differences kept); the DEG statistics are the same in both.</p>'),
    html_escape(lab), html_escape(nm), html_escape(lab), html_escape(nm))
  paste0(note, sel,
         '<div class="pic-covview" data-covview="raw">', mark(raw_html, "raw", FALSE), '</div>',
         '<div class="pic-covview" data-covview="adj" hidden>', mark(adj_html, "adj", TRUE), '</div>')
}
