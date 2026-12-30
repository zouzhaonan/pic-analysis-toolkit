# 役割: CSS/JS・タブ/ページ組み立て・Overview/Downloads・orchestration・xenograft。
# 注記: report_build.R を責務別に分割したファイル。cmd_build_report.R が
#       report_build.R (ローダ) 経由で source する。単体では動作しない。

# ---------------------------------------------------------------------------
# CSS / JS
# ---------------------------------------------------------------------------

report_css <- function() {
  paste(readLines(file.path(pic_report_asset_dir(), "report.css"), warn = FALSE, encoding = "UTF-8"), collapse = "\n")
}

# ---------------------------------------------------------------------------
# メイン: 1 プロジェクトの HTML を生成
# ---------------------------------------------------------------------------

pic_report_asset_dir <- function() {
  getOption("pic.report.asset_dir", default = ".")
}

# DEG 数 (contrast -> 合計) を DEG_count.csv から取得。無ければ stats から算出する。
# (通常レポート / xenograft 画分の両経路で共通)
resolve_deg_counts <- function(desc, stats, fdr) {
  dc <- pic_load_deg_counts(desc$deseq2_dir, desc$project)
  if (is.null(dc)) {
    dc <- list()
    for (a in unique(stats$aspect)) dc[[a]] <- sum(stats$aspect == a & !is.na(stats$padj) & stats$padj < fdr)
  }
  dc
}

# msum から sample->group 対応と group 配色を得る。列が無ければ両方 NULL。
# (通常レポート / xenograft 画分の両経路で共通)
group_map_pal <- function(msum, group_order) {
  if (is.null(msum) || !all(c("sample", "group") %in% colnames(msum))) return(list(map = NULL, pal = NULL))
  gmap <- stats::setNames(as.character(msum$group), as.character(msum$sample))
  go <- if (!is.null(group_order)) pic_reorder_vec(unique(as.character(msum$group)), group_order)
        else unique(as.character(msum$group))
  list(map = gmap, pal = group_palette(go))
}

# 解析タブ (QC/Aggregation/Correlation/PCA/DEG/Expression/Enrichment) を組み立てて
# data_tabs (build_tabs 入力) を返す。id_prefix を付けると section / sub / plot の
# ID が prefix 付きになり、同一ページに複数 (xenograft の graft/host) を共存できる。
# base_dir: mapping_sum / aggregate が置かれるディレクトリ (通常は out_dir、画分では frac_dir)。
build_analysis_data_tabs <- function(reg, desc, base_dir, out_dir, id_prefix, fdr,
                                     msum, group_map, group_pal, sample_order, group_order,
                                     stats, deg_counts, tmp_dir) {
  sid <- function(k) paste0(id_prefix, k)
  project <- desc$project

  # 節ごとの組み立てと GSEA / ORA の CSV 読み・spec 作りを並べて回す (report_parallel.R)。
  # 各節は自分の新しいレジストリに登録し、下で 1 本のときと同じ順 (QC, Aggregation, RIN, Correlation,
  # PCA, heatmap, MA/volcano, Expression, Enrichment) に入れ直す。
  msum_file <- { mf <- pic_list_summary(base_dir, "^mapping_sum__.*\\.tsv$"); if (length(mf) > 0) mf[[1]] else "" }
  # 全タブ共通のサンプル除外パネル (group -> sample の階層。report.js が状態を 1 つにまとめる)。
  # mapping_sum (この project のサンプルに絞り、sample_sheet 順に並べたもの) から作る。
  # mapping_sum が無ければ "" (各節は従来の group トグル / PCA は rlog 行列のサンプルで作る)。
  tree <- if (!is.null(msum) && all(c("sample", "group") %in% colnames(msum)))
    group_sample_tree_panel(as.character(msum$sample), as.character(msum$group), group_pal, group_map) else ""
  tree_or_null <- if (nzchar(tree)) tree else NULL
  # DEG の M-A / Volcano と Enrichment は group だけを選ぶ木 (結果が group 単位で、個々のサンプルの除外は効かない)
  tree_g <- if (nzchar(tree))
    group_sample_tree_panel(as.character(msum$sample), as.character(msum$group), group_pal, group_map, group_only = TRUE) else ""
  count_mode <- pic_param(pic_read_analysis_params(base_dir), "count_mode", "exon")
  sec_jobs <- list(
    # 1. Mapping QC
    qc = function(r) if (!is.null(msum)) section_mapping_qc(msum, sid("qc"), "1. Mapping QC", report_rel_path(msum_file, out_dir), group_map, group_pal, count_mode) else "",
    # Aggregation (TSS-TES)
    agg = function(r) build_aggregate_html(r, base_dir, id_prefix, out_dir, sample_order, group_pal, project = project),
    # RNA integrity (QC の節ができるときだけ作る。QC の節が空かどうかは、捨てるレジストリで QC を作って確かめる)
    rin = function(r) {
      if (is.null(msum)) return("")
      q <- (function() {
        old <- options(pic.report.reg = pic_report_registry()); on.exit(options(old))
        section_mapping_qc(msum, sid("qc"), "1. Mapping QC", report_rel_path(msum_file, out_dir), group_map, group_pal, count_mode)
      })()
      if (!nzchar(q)) return("")
      build_rin_html(r, pic_report_run_name(out_dir), id_prefix, project = project, base_dir = base_dir)
    },
    # 2. Sample correlation
    # 共変量 (pic deseq2 --covariate) の効果を除いた版 (*covadj_*) があれば、切り替えて見られるようにする
    cor = function(r) pic_covadj_views(
      build_correlation_html(r, desc$deseq2_dir, project, group_map, group_pal, sample_order, id_prefix, out_dir),
      build_correlation_html(r, desc$deseq2_dir, project, group_map, group_pal, sample_order, id_prefix, out_dir,
                             tag = "covadj_", id_suffix = "__adj"),
      getOption("pic.report.covariates")),
    # 3. PCA (群/サンプルの選択パネルに使う samples / groups も返す)
    pca = function(r) {
      h <- build_pca_plots(r, desc$deseq2_dir, project, group_pal, id_prefix, out_dir)
      h <- pic_covadj_views(h, build_pca_plots(r, desc$deseq2_dir, project, group_pal, id_prefix, out_dir,
                                               tag = "covadj_", id_suffix = "__adj"),
                            getOption("pic.report.covariates"))
      pp <- r$pca[[sid("pca")]]
      list(html = h, has_pp = !is.null(pp) && length(pp$samples) > 0,
           samples = if (!is.null(pp)) unlist(pp$samples), groups = if (!is.null(pp)) unlist(pp$groups))
    },
    # 4. DEG (heatmap + MA/volcano)
    hm = function(r) build_heatmap_html(desc$deseq2_dir, project, group_map, group_pal, out_dir, sample_order, id_prefix, deg_counts,
                                        ctrl_html = tree_or_null),
    contrast = function(r) build_contrast_plots(r, stats, deg_counts, fdr, id_prefix, report_rel_path(desc$stats_csv, out_dir), group_order, group_pal,
                                                ctrl_html = tree_g),
    # 5. Gene expression (normalized counts, interactive)
    expr = function(r) build_expression_section(r, desc$deseq2_dir, project, group_map, group_pal, stats, sid("expr"), sid("expr"), "5. Gene Expression", out_dir, sample_order, group_order,
                                                ctrl_html = tree_or_null)
  )
  jobs <- lapply(sec_jobs, pic_report_section_job)
  # 6. Enrichment の重い所 (CSV 1 本ずつの読みと spec) も同じ並びに入れる。GSEA は束にする。
  gcsvs <- pic_gsea_csvs(desc$enrich_dir, project)
  omdirs <- pic_ora_mdirs(desc$enrich_dir)
  n_g <- length(gcsvs)
  gbins <- if (n_g > 0) {
    gsz <- as.numeric(file.info(vapply(gcsvs, function(g) g$csv, character(1)))$size); gsz[is.na(gsz)] <- 0
    pic_report_chunks(gsz + 1e4, max(1L, pic_report_threads()))
  } else list()
  gjobs <- lapply(gbins, function(idx) { force(idx); function()
    lapply(gcsvs[idx], function(g) pic_gsea_job(g$csv, g$method, group_pal, out_dir)) })
  ora_cluster_n <- pic_cluster_gene_counts(desc$deseq2_dir, project)
  ojobs <- lapply(omdirs, function(m) { force(m); function() pic_ora_item(m, project, cluster_n = ora_cluster_n) })
  all_jobs <- c(jobs, gjobs, ojobs)
  n_s <- length(jobs)
  # 先に始める順: heatmap (行の hclust が一番長い)、Expression、MA/volcano、enrichment、残りの節
  first <- match(c("hm", "expr", "contrast"), names(jobs))
  start_order <- c(first, n_s + seq_along(c(gjobs, ojobs)), setdiff(seq_len(n_s), first))
  res <- pic_report_run_jobs(all_jobs, order = start_order)
  sec <- res[seq_len(n_s)]; names(sec) <- names(jobs)
  pre <- list(gsea = vector("list", n_g), ora = res[n_s + length(gjobs) + seq_along(ojobs)])
  gz_cache <- pic_report_gz_cache()
  for (b in seq_along(gbins)) {
    for (k in seq_along(gbins[[b]])) {
      jr <- res[[n_s + b]][[k]]
      pre$gsea[gbins[[b]][[k]]] <- list(jr$item)
      if (!is.null(jr$gz)) assign(jr$gz$key, jr$gz$gz, envir = gz_cache)
    }
  }

  # 1 本のときと同じ順にレジストリへ入れ直す
  sec_qc <- sec$qc$value
  merge_order <- c("qc", "agg", if (nzchar(sec_qc)) "rin", "cor", "pca", "hm", "contrast", "expr")
  for (k in merge_order) pic_report_reg_merge(reg, sec[[k]]$reg)

  # Aggregation (TSS-TES) は QC タブ内の 3 つ目のサブタブとして提示する。
  # QC セクション末尾に sub_head 付きで差し込むと、pic_tab_panel の marker 分割が
  # そのままサブタブ化してくれる (Read distribution / Sequencing depth と同じ扱い)。
  # aggregate をスキップした genome では agg_html が空になり、サブタブも出ない。
  agg_html <- sec$agg$value
  qc_subs <- list(
    list(label = "Read distribution", id = sid("qc-readdist"), marker = ""),
    list(label = "Sequencing depth",  id = sid("qc-depth"),    marker = '<div class="pic-sub-hd"><h3>Sequencing depth'))
  sec_agg <- ""
  if (nzchar(agg_html)) {
    if (nzchar(sec_qc)) {
      sec_qc <- sub('</section>[[:space:]]*$',
                    paste0(sub_head("Aggregation"), agg_html, '</section>'), sec_qc)
      qc_subs <- c(qc_subs, list(list(label = "Aggregation", id = sid("qc-aggregate"),
                                      marker = '<div class="pic-sub-hd"><h3>Aggregation')))
    } else {
      # mapping_sum が無く QC セクションを作れない場合のみ、独立セクションとして残す。
      sec_agg <- paste0(sprintf('<section id="%s"><h2>Aggregation</h2>', sid("aggregate")), agg_html, '</section>')
    }
  }

  # RNA integrity (TapeStation RINe) は QC タブの先頭のサブタブ。RIN データセットのフォルダに
  # run 名で始まるデータがあるときだけ、QC セクションの見出し直後に差し込む。
  # 後ろの Read distribution は目印コメントで切り分ける (先頭 sub の marker は "")。
  rin_html <- if (nzchar(sec_qc)) sec$rin$value else ""
  if (nzchar(rin_html)) {
    rin_end <- "<!--pic-qc-rin-end-->"
    m <- regexpr("</h2>", sec_qc, fixed = TRUE)
    h2_end <- m + attr(m, "match.length")
    sec_qc <- paste0(substr(sec_qc, 1, h2_end - 1), sub_head("RNA integrity"), rin_html, rin_end,
                     substring(sec_qc, h2_end))
    qc_subs[[1]]$marker <- rin_end
    qc_subs <- c(list(list(label = "RNA integrity", id = sid("qc-rin"), marker = "")), qc_subs)
  }

  # 2. Sample correlation
  cor_html <- sec$cor$value
  sec_cor <- if (nzchar(cor_html)) paste0(sprintf('<section id="%s"><h2>2. Sample Correlation</h2>', sid("cor")), cor_html, '</section>') else ""

  # 3. PCA
  pca_html <- sec$pca$value$html
  sec_pca <- paste0(sprintf('<section id="%s"><h2>3. PCA</h2>', sid("pca")),
                    if (!is.null(pca_html)) pca_html else "<p>No PCA data.</p>",
                    '</section>')

  # 4. DEG (heatmap + MA/volcano)
  hm_html <- sec$hm$value
  contrast_html <- sec$contrast$value
  sec_deg <- paste0(sprintf('<section id="%s"><h2>4. Differential Expression (FDR = %s)</h2>', sid("deg"), format(fdr, trim = TRUE)),
                    if (!is.null(hm_html)) hm_html else "",
                    contrast_html,
                    '</section>')

  # 5. Gene expression (normalized counts, interactive)
  sec_expr <- sec$expr$value

  # 6. Enrichment (section_enrichment は id="enrich" を埋め込むので prefix 付けは後処理)
  sec_enrich <- section_enrichment(desc$enrich_dir, project, tmp_dir, deg_counts, desc$deseq2_dir, group_pal, "6. Enrichment", out_dir, id_prefix, reg, group_order, pre = pre,
                                   tree_html = tree_g)
  if (is.null(sec_enrich)) sec_enrich <- ""
  sec_enrich <- sub('<section id="enrich">', sprintf('<section id="%s">', sid("enrich")), sec_enrich, fixed = TRUE)

  # 全タブで同じサンプル除外パネルを使う (mapping_sum が無いときだけ従来の group トグル)。
  grp_panel <- if (nzchar(tree)) tree else group_toggle_panel(group_pal)
  # PCA は group / sample の階層で計算対象を選べるようにする
  # (特定のサンプルを外れ値として除いたときの主成分を確かめられる)。
  pca_pp <- sec$pca$value
  pca_ctrl <- if (nzchar(tree)) tree
  else if (isTRUE(pca_pp$has_pp))
    group_sample_tree_panel(pca_pp$samples, pca_pp$groups, group_pal, group_map)
  else grp_panel
  list(
    list(html = sec_qc, label = "QC", shared_controls = grp_panel, subs = qc_subs),
    # Aggregation は通常 QC タブへ統合され sec_agg は "" になる (build_tabs が空タブを除外)。
    # xenograft レポートが keys で添字参照するため、エントリ自体は残す。
    list(html = sec_agg,    label = "Aggregation", controls = grp_panel),
    list(html = sec_cor,    label = "Correlation", controls = grp_panel),
    # PCA のトグルは「表示の on/off」ではなく「PCA の計算対象」を選ぶ (report.js が再計算する)
    list(html = sec_pca,    label = "PCA",         controls = pca_ctrl),
    list(html = sec_deg, label = "DEG", subs = list(
      list(label = "Heatmap",     id = sid("deg-heatmap"),   marker = ""),
      list(label = "M-A / Volcano", id = sid("deg-mavolcano"), marker = '<div class="pic-degsel'))),
    list(html = sec_expr,   label = "Expression"),
    list(html = sec_enrich, label = "Enrichment", subs = list(
      list(label = "GSEA", id = sid("enrich-gsea"), marker = ""),
      list(label = "ORA",  id = sid("enrich-ora"),  marker = '<div class="pic-enrich-ora">')))
  )
}

build_report_for_project <- function(desc, out_dir, msum, asset_dir) {
  options(pic.report.asset_dir = asset_dir)
  fdr <- pic_plot_spec()$defaults$fdr
  project <- desc$project
  # project = <run>_<genome>。deseq2/ は平坦化済みなので run は mapping_sum から、
  # genome は sample_sheet の genome 列 (無ければ project から run 接頭辞を除去) で解決する。
  run <- pic_report_run_name(out_dir)
  if (!nzchar(run)) run <- project
  # 1 run に複数 genome があると mapping_sum / sample_sheet / aggregate は run 共通なので、
  # この project (= genome) の deftable に載っているサンプルに絞って使う。
  proj_samples <- pic_project_samples(out_dir, project)
  genome <- pic_report_genome_of(out_dir, project, samples = proj_samples)
  # pic deseq2 --covariate の列名 (Correlation / PCA の切り替えの表示に使う)。無ければ NULL。
  cov_rec <- pic_param(pic_read_analysis_params(out_dir), paste0("deseq2_covariates__", genome))
  options(pic.report.covariates = if (nzchar(cov_rec)) strsplit(cov_rec, ",", fixed = TRUE)[[1]] else NULL)
  reg <- pic_report_registry()
  # src_note / register_file が参照する埋め込みレジストリと基準ディレクトリ
  options(pic.report.reg = reg, pic.report.projdir = out_dir)
  # 埋め込む表 (= Downloads) は決まった場所・名前のものだけ
  options(pic.report.defined = pic_report_defined_files(desc, out_dir, out_dir))

  stats <- suppressMessages(readr::read_csv(desc$stats_csv, show_col_types = FALSE, progress = FALSE))
  stats <- as.data.frame(stats, check.names = FALSE)

  # DEG 数 (contrast -> 合計) を DEG_count.csv から取得 (なければ stats から)
  deg_counts <- resolve_deg_counts(desc, stats, fdr)

  tmp_dir <- file.path(tempdir(), paste0("picreport_", project))
  dir.create(tmp_dir, recursive = TRUE, showWarnings = FALSE)

  # sample_sheet の順を正順とする (なければ mapping_sum の順)。
  sheet <- pic_read_sample_sheet(out_dir, samples = proj_samples)
  # sample_sheet に batch 列があれば、ラベル / マーカーの batch 表現を有効にする。
  pic_set_batch_info(if (!is.null(sheet)) sheet$batch else NULL,
                     if (!is.null(sheet)) sheet$batch_levels else NULL)
  # sample_sheet が無ければ deftable の行順を使う (mapping_sum はアルファベット順なので、
  # そちらにフォールバックすると実験の並びが崩れる)。
  ord <- if (!is.null(sheet)) sheet else pic_order_from_deftable(out_dir, project)
  sample_order <- if (!is.null(ord)) ord$samples else NULL
  group_order  <- if (!is.null(ord) && length(ord$groups) > 0) ord$groups else NULL
  if (!is.null(msum) && !is.null(proj_samples) && "sample" %in% colnames(msum)) {
    msum <- msum[as.character(msum$sample) %in% proj_samples, , drop = FALSE]
  }
  if (!is.null(msum)) msum <- pic_reorder_rows(msum, "sample", sample_order)

  # サンプル -> グループの対応とグループ配色 (PCA / heatmap で共有)
  mp <- group_map_pal(msum, group_order)
  group_map <- mp$map
  group_pal <- mp$pal

  data_tabs <- build_analysis_data_tabs(reg, desc, out_dir, out_dir, "", fdr,
                                        msum, group_map, group_pal, sample_order, group_order,
                                        stats, deg_counts, tmp_dir)
  # report.js が使う情報: 「Download CSV (selected)」のファイル名 (project) など。
  # (状態は保存しないので、localStorage の鍵には使わない)
  reg$meta <- list(
    project = project, run = run, genome = genome,
    out_dir = tryCatch(normalizePath(out_dir, winslash = "/", mustWork = FALSE), error = function(e) out_dir))
  overview_sec  <- build_overview_section(run, genome, params = pic_read_analysis_params(out_dir))
  downloads_sec <- build_downloads_section(data_tabs, run, genome, group_pal)
  tb <- build_tabs(c(list(list(html = overview_sec, label = "Overview")),
                     data_tabs,
                     list(list(html = downloads_sec, label = "Downloads"))))
  out_html <- file.path(out_dir, sprintf("report_%s.html", project))
  render_report_page(run, tb$bar, tb$panels, reg, asset_dir, out_html)
  unlink(tmp_dir, recursive = TRUE)
  options(pic.report.gz_cache = NULL)
  out_html
}

# 文字列から source (pic-src) を抽出し、除去後の HTML と結合 src を返す。
pic_pull_src <- function(s) {
  srcs <- unique(unlist(regmatches(s, gregexpr('<span class="pic-src">.*?</a></span>', s, perl = TRUE))))
  list(src = paste(srcs, collapse = ""),
       html = gsub('<span class="pic-src">.*?</a></span>', '', s, perl = TRUE))
}

# 文字列から説明文 (<p class="pic-note">) を抽出し、除去後の HTML と結合 desc を返す。
pic_pull_notes <- function(s) {
  notes <- unlist(regmatches(s, gregexpr('<p class="pic-note">.*?</p>', s, perl = TRUE)))
  desc <- if (length(notes) > 0) paste(sub('<p class="pic-note">', '<p>', notes), collapse = "") else ""
  list(desc = desc, html = gsub('<p class="pic-note">.*?</p>', '', s, perl = TRUE))
}

# 長い文字列 (heatmap の節は数十 MB) を、文字ではなくバイトの位置で切り出す。
# UTF-8 の substr / substring は先頭から 1 文字ずつ数えるので 1 回に秒単位かかる。切る位置は ASCII の目印の
# 前後だけなので、バイトで切っても文字で切ったのと同じ文字列になる。encoding の印は元のまま戻す。
pic_bsubstr <- function(s, first, last) {
  enc <- Encoding(s)
  b <- s; Encoding(b) <- "bytes"
  r <- substr(b, first, last)
  Encoding(r) <- enc
  r
}

# sub('^<section[^>]*><h2>.*?</h2>', '', s) と同じ結果を、正規表現を長い文字列に通さずに返す。
# 「<section」で始まり、最初の「>」の直後が「<h2>」で、その後に「</h2>」があれば、最初の「</h2>」までを除く。
pic_strip_section_head <- function(s) {
  if (!startsWith(s, "<section")) return(s)
  gt <- regexpr(">", s, fixed = TRUE, useBytes = TRUE)
  if (gt < 0 || !identical(pic_bsubstr(s, gt, gt + 4L), "><h2>")) return(s)
  rest <- pic_bsubstr(s, gt + 5L, nchar(s, type = "bytes"))
  e <- regexpr("</h2>", rest, fixed = TRUE, useBytes = TRUE)
  if (e < 0) return(s)
  pic_bsubstr(rest, e + 5L, nchar(rest, type = "bytes"))
}

# sub('</section>[[:space:]]*$', '', s) と同じ結果を、末尾だけを見て返す。末尾 4096 バイト (文字の途中で切らない)
# のうち 11 文字目より後に空白でない文字があれば、一致は必ずその末尾の中に収まるので、末尾だけに同じ sub をかける。
pic_strip_section_tail <- function(s) {
  nb <- nchar(s, type = "bytes")
  if (nb <= 4096L) return(sub('</section>[[:space:]]*$', '', s))
  cut <- nb - 4096L
  # UTF-8 の続きのバイト (0x80-0xBF) から始めないよう、文字の頭まで進める
  while (cut < nb && {
    by <- as.integer(charToRaw(pic_bsubstr(s, cut + 1L, cut + 1L)))
    length(by) == 1L && by >= 0x80 && by <= 0xBF
  }) cut <- cut + 1L
  tail <- pic_bsubstr(s, cut + 1L, nb)
  if (!grepl("[^[:space:]]", substr(tail, 11L, nchar(tail)))) return(sub('</section>[[:space:]]*$', '', s))
  tail2 <- sub('</section>[[:space:]]*$', '', tail)
  if (identical(tail2, tail)) s else paste0(pic_bsubstr(s, 1L, cut), tail2)
}

# <section id><h2>title</h2>inner</section> から (id, title, inner) を取り出す。
# 説明文・source は inner に残し pic_tab_panel 側で処理する。
pic_extract_section <- function(sec_html) {
  id <- regmatches(sec_html, regexpr('(?<=<section id=")[^"]+', sec_html, perl = TRUE))
  title <- regmatches(sec_html, regexpr('(?<=<h2>).*?(?=</h2>)', sec_html, perl = TRUE))
  inner <- pic_strip_section_head(sec_html)
  inner <- pic_strip_section_tail(inner)
  list(id = id, title = title, inner = inner)
}

info_badge <- function(desc) {
  if (!nzchar(desc)) return("")
  sprintf('<span class="pic-info" tabindex="0">i<span class="pic-info-pop">%s</span></span>', desc)
}

# inner を markers (各 sub の開始文字列。先頭は "") で分割してチャンクを返す。
# 位置はバイトで数える (目印は ASCII なので文字で数えたのと同じところで切れる。pic_bsubstr)。
pic_split_inner <- function(inner, markers) {
  pos <- vapply(markers, function(mk) {
    if (!nzchar(mk)) return(1L)
    p <- regexpr(mk, inner, fixed = TRUE, useBytes = TRUE)[[1]]; if (p < 0) NA_integer_ else as.integer(p)
  }, integer(1))
  n <- length(markers)
  nb <- nchar(inner, type = "bytes")
  ends <- c(pos[-1], nb + 1L)
  vapply(seq_len(n), function(i) {
    s <- pos[[i]]; e <- ends[[i]]
    if (is.na(s)) return("")
    if (is.na(e)) e <- nb + 1L
    pic_bsubstr(inner, s, e - 1L)
  }, character(1))
}

# 1 タブを組み立てる。subs 指定時はセクション内サブタブ、無ければ通常 (左=controls / 右=view)。
# subs: list(list(label=, id=, marker=), ...)。shared_controls 指定時は左パネルを共有し
# サブタブは右ビューのみ切替。無指定時はサブパネルを丸ごと切替。
pic_tab_panel <- function(sec_html, active = FALSE, controls = "", subs = NULL, shared_controls = "") {
  x <- pic_extract_section(sec_html)
  if (is.null(subs)) {
    n <- pic_pull_notes(x$inner)
    info <- info_badge(n$desc)
    p <- pic_pull_src(n$html)
    # 共変量の切り替え (pic_covadj_views の .pic-covsel) はタイトルの隣 (info の右) へ移す
    covsel <- unlist(regmatches(p$html, regexpr('<nav class="pic-subtabs pic-covsel".*?</nav>', p$html, perl = TRUE)))
    if (length(covsel)) p$html <- sub('<nav class="pic-subtabs pic-covsel".*?</nav>', '', p$html, perl = TRUE)
    info <- paste0(info, paste(covsel, collapse = ""))
    # ヘッダ右のアクション (例: correlation の PNG ボタン) を source の隣へ移す
    acts <- unique(unlist(regmatches(p$html, gregexpr('<span class="pic-headact">.*?</span>', p$html, perl = TRUE))))
    inner2 <- gsub('<span class="pic-headact">.*?</span>', '', p$html, perl = TRUE)
    acts_html <- gsub('</?span[^>]*>', '', paste(acts, collapse = ""))  # ラッパ span を除去
    head_right <- if (nzchar(p$src) || nzchar(acts_html))
      sprintf('<div class="pic-head-right">%s%s</div>', p$src, acts_html) else ""
    pane_cls <- if (nzchar(controls)) "pic-2pane" else "pic-2pane pic-1pane"
    ctrl <- if (nzchar(controls)) sprintf('<aside class="pic-ctrl">%s</aside>', controls) else ""
    return(sprintf('<section class="pic-tab%s" id="%s"><div class="pic-tab-head"><h2>%s</h2>%s%s</div><div class="%s">%s<div class="pic-view">%s</div></div></section>',
                   if (active) " active" else "", x$id, x$title, info, head_right, pane_cls, ctrl, inner2))
  }
  # サブタブ (View) はタブの見出しの右に横並びのボタンで置く (左のカラムには置かない)。
  # その右の .pic-head-methods には、report.js が method の選択リスト (Enrichment) を置く。
  chunks <- pic_split_inner(x$inner, vapply(subs, function(s) s$marker, character(1)))
  # 各サブタブの説明文を抽出し、どの View にかかるかを明記して info バッジに集約
  desc_parts <- character(0)
  for (i in seq_along(subs)) {
    pn <- pic_pull_notes(chunks[[i]])
    chunks[[i]] <- gsub("<!--SUBNAV-->", "", pn$html, fixed = TRUE)
    if (nzchar(pn$desc))
      desc_parts <- c(desc_parts, sprintf('<p class="pic-pop-sub">%s</p>%s', html_escape(subs[[i]]$label), pn$desc))
  }
  info <- info_badge(paste(desc_parts, collapse = ""))
  btns <- vapply(seq_along(subs), function(i) sprintf(
    '<button class="pic-subtabbtn%s" type="button" data-sub="%s">%s</button>',
    if (i == 1L) " active" else "", subs[[i]]$id, html_escape(subs[[i]]$label)), character(1))
  subnav <- sprintf('<nav class="pic-subtabs" aria-label="View">%s</nav><div class="pic-head-methods"></div>',
                    paste(btns, collapse = ""))
  if (nzchar(shared_controls)) {
    # QC など: 左パネル (.pic-ctrl) に共有コントロール、右にサブパネル
    panels <- vapply(seq_along(subs), function(i) sprintf(
      '<div class="pic-subpanel%s" id="%s">%s</div>', if (i == 1L) " active" else "", subs[[i]]$id, chunks[[i]]), character(1))
    body <- sprintf('<div class="pic-2pane"><aside class="pic-ctrl">%s</aside><div class="pic-view">%s</div></div>',
                    shared_controls, paste(panels, collapse = ""))
  } else {
    # DEG/Enrichment: サブパネルを丸ごと切り替える
    panels <- vapply(seq_along(subs), function(i)
      sprintf('<div class="pic-subpanel%s" id="%s">%s</div>', if (i == 1L) " active" else "", subs[[i]]$id, chunks[[i]]),
      character(1))
    body <- sprintf('<div class="pic-subbody">%s</div>', paste(panels, collapse = ""))
  }
  # ヘッダ: タイトル -> (info) -> View のボタン -> method のリスト
  sprintf('<section class="pic-tab%s" id="%s"><div class="pic-tab-head"><h2>%s</h2>%s%s</div>%s</section>',
          if (active) " active" else "", x$id, x$title, info, subnav, body)
}

# タブ html から source ファイルのパス一覧を取得する。
pic_tab_src_paths <- function(tab_html) {
  paths <- unique(regmatches(tab_html, gregexpr('(?<=<a class="pic-dlcsv" href=")[^"]+', tab_html, perl = TRUE))[[1]])
  if (length(paths) <= 1) return(paths)
  # 同一ディレクトリに多数 (>=3) のファイルがある場合はフォルダにまとめる (GSEA/ORA の大量 CSV 対策)
  collapse_once <- function(ps) {
    d <- dirname(ps)
    cnt <- table(d)
    unique(vapply(seq_along(ps), function(i)
      if (d[[i]] != "." && cnt[[d[[i]]]] >= 3L) d[[i]] else ps[[i]], character(1)))
  }
  repeat {
    nxt <- collapse_once(paths)
    if (identical(sort(nxt), sort(paths))) break
    paths <- nxt
  }
  paths
}

# Overview セクション。解析パイプラインを Materials & Methods 風のフローチャート
# (各ステップの使用ツール + パラメータ + 再現用コード) で提示する。
# summary/analysis_params.tsv (mapping / deseq2 が書く) を key -> value の list で返す。
# 無い場合 (旧バージョンの出力) は空 list を返し、従来の既定表記にフォールバックする。
pic_read_analysis_params <- function(out_dir) {
  f <- file.path(out_dir, "summary", "analysis_params.tsv")
  if (!file.exists(f)) return(list())
  tbl <- tryCatch(utils::read.delim(f, stringsAsFactors = FALSE, colClasses = "character"),
                  error = function(e) NULL)
  if (is.null(tbl) || !all(c("key", "value") %in% names(tbl))) return(list())
  stats::setNames(as.list(tbl$value), tbl$key)
}

pic_param <- function(params, key, default = "") {
  v <- params[[key]]
  if (is.null(v) || is.na(v)) default else as.character(v)
}

build_overview_section <- function(run, genome, pre_steps = list(), extra_tools = character(0),
                                   params = list()) {
  code_block <- function(txt) sprintf('<pre class="pic-code">%s</pre>', txt)
  # ツールバッジ: name|version を 1 つの monospace バッジ "name version" にまとめる。
  tools_html <- function(ts) paste(vapply(ts, function(t) {
    p <- strsplit(t, "|", fixed = TRUE)[[1]]
    label <- if (length(p) >= 2) paste0(p[[1]], " ", p[[2]]) else p[[1]]
    sprintf('<span class="pic-tool">%s</span>', html_escape(label))
  }, character(1)), collapse = "")
  step <- function(n, name, desc, code)  # ツールはステップに書かず冒頭にまとめる
    sprintf(paste0('<div class="pic-flow-step"><div class="pic-flow-head"><span class="pic-flow-n">%s</span>',
                   '<h3>%s</h3></div><p>%s</p>%s</div>'),
            n, name, desc, code)
  arrow <- '<div class="pic-flow-arrow">&#9660;</div>'
  # 記録した引数 ("--a 1 --b 2") を、コードの枠に収まるよう 2 つずつ折り返す。
  wrap_args <- function(x) {
    if (!nzchar(x)) return("")
    opts <- strsplit(trimws(x), " (?=--)", perl = TRUE)[[1]]
    rows <- split(opts, (seq_along(opts) - 1L) %/% 2L)
    paste(vapply(rows, function(r) paste0("    ", html_escape(paste(r, collapse = " ")), " \\\n"), character(1)), collapse = "")
  }
  # どちらの流れの出力か (pipeline・stats_method__<genome> の行が無い出力は legacy / DESeq2)。
  legacy <- identical(pic_param(params, "pipeline", "legacy"), "legacy")
  edger <- identical(pic_param(params, paste0("stats_method__", genome)), "edgeR")
  # 全ステップで使用するツール + バージョンを 1 箇所にまとめて表示 (extra_tools は先頭に)。
  # 版は mapping / deseq2 が記録した version__<ツール>。記録が無ければ recipe (src/recipe/meta.yaml) の版。
  ver <- function(label, key, default) {
    v <- pic_param(params, paste0("version__", key))
    paste0(label, "|", if (nzchar(v)) v else default)
  }
  tools_block <- sprintf('<div class="pic-flow-tools"><span class="pic-flow-tools-lbl">Tools</span>%s</div>',
    tools_html(c(extra_tools,
                 if (legacy) legacy_align_tools()
                 else c(ver("cutadapt", "cutadapt", "5.2"), ver("STAR", "star", "2.7.11b")),
                 ver("samtools", "samtools", "1.23.1"), ver("featureCounts", "featurecounts", "2.1.1"),
                 ver("UMI-tools", "umi_tools", "1.1.6"),
                 if (edger) ver("edgeR", "edger", "4.4.0"), "DESeq2|1.46.0", "R|4.4.3")))

  # 1 本でも 2^29 bp を超える染色体があると BAI を作れないので mapping は CSI (-c) にする。
  # analysis_params に bam_index=csi があるときだけ表示を変える (通常のゲノムは従来どおり)。
  idx_opt <- if (identical(pic_param(params, "bam_index"), "csi")) " -c" else ""
  align_step <- if (legacy) legacy_align_step(params, genome, idx_opt, code_block) else {
    star_args <- pic_param(params, "star_args")
    # RT プライマー由来の読みの除去 (workflow_mapping.sh の filter_primer_derived_reads)。行ったときだけ書く。
    primer <- identical(pic_param(params, "filter_primer_reads", "0"), "1")
    list(name = "Trimming &amp; Alignment",
      desc = paste0(if (primer) 'Discard reads derived from the RT primer (sample barcode immediately followed by eight or more T). ' else '',
                    'Trim low-quality 3&#39; ends, the PIC adapter, poly(A) tails and, for short cDNAs, the poly(A) followed by the ',
                    'reverse complement of the sample barcode (<code>cutadapt</code>; reads shorter than 20&nbsp;nt are dropped), ',
                    'then align single-end to the <code>STAR</code> index, which includes the splice junctions of the gene annotation.'),
      code = code_block(sprintf(paste0(
if (primer) paste0(
'<span class="c"># BARCODE = sample barcode; drop reads containing BARCODE + TTTTTTTT</span>\n',
'gzip -dc demux/${sample}.fastq.gz | paste - - - - |\n',
'    awk -F\'\\t\' -v b=${BARCODE} \'!index($2, b "TTTTTTTT")\' |\n',
'    tr \'\\t\' \'\\n\' | gzip &gt; filter/${sample}.fastq.gz\n') else '',
'<span class="c"># BARCODE_RC = reverse complement of the sample barcode</span>\n',
'cutadapt --nextseq-trim=20 -a GATCGTCGGACT -a AAAAAAAAAAAA${BARCODE_RC} --poly-a -m 20 \\\n',
if (primer) '    -o trim/${sample}.fq.gz filter/${sample}.fastq.gz\n' else '    -o trim/${sample}.fq.gz demux/${sample}.fastq.gz\n',
'STAR --genomeDir star_index/%s --readFilesIn trim/${sample}.fq.gz --readFilesCommand gzip -dc \\\n',
'%s',
'    --outSAMtype BAM Unsorted --outFileNamePrefix map/${sample}.\n',
'samtools sort -o map/${sample}.bam map/${sample}.Aligned.out.bam\n',
'samtools index%s map/${sample}.bam'), html_escape(genome), wrap_args(star_args), idx_opt)))
  }

  # 実際に採用したサイズ因子の方法を反映する (deseq2_data.R の pic_set_size_factors)。
  # 既定は ratio (DESeq2 標準の median-of-ratios)。ratio が error か退化 (深度を反映しない) のときは
  # libsize (総 UMI) に切り替わり、その理由が size_factor_fallback__<genome> に残る。
  # genome 別キーを優先し、旧出力 (genome 非依存キー) にはフォールバックする。
  # キーの無い旧出力は poscounts の時代のものなので poscounts と表示する。
  sf_method <- pic_param(params, paste0("size_factor_method__", genome),
                         pic_param(params, "size_factor_method", "poscounts"))
  sf_fallback <- pic_param(params, paste0("size_factor_fallback__", genome), "")
  blind_disp <- identical(pic_param(params, paste0("dispersion_method__", genome), "group"), "stable_trend")
  sf_note <- ""
  if (identical(sf_method, "libsize")) {
    sf_label <- "library-size"
    why <- switch(sf_fallback,
      error = "median-of-ratios size factors could not be computed",
      degenerate = "median-of-ratios size factors did not track sequencing depth",
      "")
    sf_note <- if (nzchar(why)) {
      paste0(' Size factors were set from total UMI counts because the ', why, '.')
    } else ""
    sf_code <- paste0(
if (nzchar(why)) sprintf('<span class="c"># %s -&gt; library-size normalization</span>\n', why) else '',
'lib &lt;- colSums(counts(dds))\n',
'sizeFactors(dds) &lt;- lib / exp(mean(log(lib)))\n',
if (blind_disp) '' else 'dds &lt;- DESeq(dds)\n')
  } else if (identical(sf_method, "poscounts")) {
    sf_label <- "poscounts"
    sf_code <- if (blind_disp) 'dds &lt;- estimateSizeFactors(dds, type = "poscounts")\n'
               else 'dds &lt;- DESeq(dds, sfType = "poscounts")\n'
  } else {
    sf_label <- "median-of-ratios"
    sf_code <- if (blind_disp) 'dds &lt;- estimateSizeFactors(dds)  <span class="c"># median-of-ratios (type = "ratio")</span>\n'
               else 'dds &lt;- DESeq(dds)  <span class="c"># median-of-ratios size factors (sfType = "ratio")</span>\n'
  }
  # n = 1 の Wald 検定で使った mu の下限 (deseq2_data.R の fit_deseq)。記録の無い旧出力は既定 0.5。
  wald_minmu <- suppressWarnings(as.numeric(pic_param(params, paste0("wald_minmu__", genome), "0.5")))
  if (!is.finite(wald_minmu)) wald_minmu <- 0.5
  low_minmu <- blind_disp && wald_minmu < 0.5
  if (blind_disp) {
    sf_code <- paste0(sf_code,
'nc &lt;- counts(dds, normalized = TRUE)\n',
'rng &lt;- apply(log2(nc + 1), 1, function(x) diff(range(x)))\n',
'ok &lt;- rowMeans(nc) &gt; 5\n',
'ref &lt;- dds[ok &amp; rng &lt;= quantile(rng[ok], 0.5), ]\n',
'design(ref) &lt;- ~1\n',
'ref &lt;- estimateDispersionsFit(estimateDispersionsGeneEst(ref))\n',
'dispersions(dds) &lt;- dispersionFunction(ref)(rowMeans(nc))\n',
if (low_minmu) sprintf('dds &lt;- nbinomWaldTest(dds, minmu = %s)  # 0.5 &times; min/max size factor\n', format(wald_minmu))
else 'dds &lt;- nbinomWaldTest(dds)\n')
  }
  blind_desc <- if (blind_disp) {
    paste0(' With no replicates (n&nbsp;=&nbsp;1 per group), the dispersion trend is fitted on the most stable half ',
           'of expressed genes (smallest between-sample change, mean normalized count &gt;&nbsp;5) and applied to all genes.',
           if (low_minmu) sprintf(paste0(' Because sequencing depth differs between samples, the lower bound on fitted counts ',
                                         '(<code>minmu</code>) is set to the equivalent of 0.5 count in the deepest library (minmu&nbsp;=&nbsp;%s) instead of the default 0.5, ',
                                         'so that a gene absent from a shallow sample is not given a fold change in the wrong direction.'),
                                  format(wald_minmu)) else '')
  } else ""

  # DESeq2 の design / batch 補正を analysis_params から反映する
  # (deseq2 が記録していない旧出力では従来どおり ~group として表示)。
  ds_design <- pic_param(params, paste0("deseq2_design__", genome),
                         pic_param(params, "deseq2_design", "~group"))
  ds_batch <- pic_param(params, paste0("deseq2_batch_levels__", genome),
                        pic_param(params, "deseq2_batch_levels", ""))
  ds_bcorr <- pic_param(params, paste0("deseq2_batch_removal__", genome),
                        pic_param(params, "deseq2_batch_removal", ""))
  # pic deseq2 --covariate の列 (例 "donor")。記録があれば batch の古いキーより優先する。
  ds_covs <- pic_param(params, paste0("deseq2_covariates__", genome), "")
  cov_names <- if (nzchar(ds_covs)) strsplit(ds_covs, ",", fixed = TRUE)[[1]] else character(0)
  has_batch_design <- nzchar(ds_batch) && length(cov_names) == 0
  # 共変量 (pic deseq2 --covariate) は design の式 (~donor + group など) と coldata のコードにだけ書く
  batch_desc <- if (length(cov_names)) {
    ""
  } else if (has_batch_design) {
    sprintf(' Batch (<b>%s</b>) is included as a covariate, so group effects are estimated adjusted for it.',
            html_escape(ds_batch))
  } else ""
  batch_vis <- if (length(cov_names)) {
    ""
  } else if (nzchar(ds_bcorr)) {
    sprintf(paste0(' For the PCA / sample-correlation / DEG-cluster views the batch component is additionally',
                   ' removed from the rlog matrix with <code>%s</code> (group differences are preserved by',
                   ' passing the group design); the statistics above are unaffected by this step.'),
            html_escape(ds_bcorr))
  } else ""
  coldata_code <- if (length(cov_names)) {
    rn <- ifelse(make.names(cov_names) == cov_names, cov_names, paste0("`", cov_names, "`"))
    paste0(
      paste(sprintf('%s &lt;- c(...)\n', vapply(rn, html_escape, character(1))), collapse = ""),
      sprintf('coldata &lt;- data.frame(%s, group = factor(grp), row.names = colnames(umi_counts))\n',
              paste(sprintf('%s = factor(%s)', vapply(rn, html_escape, character(1)), vapply(rn, html_escape, character(1))), collapse = ", ")))
  } else if (has_batch_design) {
    lv <- trimws(strsplit(ds_batch, ",", fixed = TRUE)[[1]])
    paste0(
      sprintf('bat &lt;- c(%s, ...)  <span class="c"># one per sample</span>\n',
              paste(sprintf('"%s"', vapply(lv, html_escape, character(1))), collapse = ", ")),
      'coldata &lt;- data.frame(group = factor(grp), batch = factor(bat), row.names = colnames(umi_counts))\n')
  } else {
    'coldata &lt;- data.frame(group = factor(grp), row.names = colnames(umi_counts))\n'
  }

  # featureCounts の数え方 (pic mapping --count-mode。記録の無い旧出力は exon)。
  count_mode <- pic_param(params, "count_mode", "exon")
  assign_step <- if (identical(count_mode, "exon+intron")) {
    list(name = "Read-to-Gene Assignment",
      desc = paste0('<code>featureCounts</code> on the forward/sense strand (<code>-s 1</code>) to exons; reads overlapping no exon are then ',
                    'assigned to introns (gene body minus all exons on the same strand), so each gene is counted from exonic and intronic reads. ',
                    'Only uniquely mapped reads that overlap a single gene are counted. ',
                    'The gene id is stored in each read&#39;s <code>XT</code> tag.'),
      code = code_block(sprintf(paste0(
'featureCounts -s 1 -t exon -g gene_id -a %s.gtf -R BAM \\\n',
'    -o count/${sample}.fc.tsv map/${sample}.bam\n',
'samtools view -b -d XS:Unassigned_NoFeatures map/${sample}.bam.featureCounts.bam |\n',
'    samtools view -b -x XS -x XN -x XT -o map/${sample}.nofeature.bam -\n',
'samtools view -b -e \'[XS] != "Unassigned_NoFeatures"\' \\\n',
'    -o map/${sample}.exon.bam map/${sample}.bam.featureCounts.bam\n',
'featureCounts -s 1 -F SAF -a %s.introns.saf -R BAM \\\n',
'    -o count/${sample}.intron.fc.tsv map/${sample}.nofeature.bam\n',
'samtools cat map/${sample}.exon.bam map/${sample}.nofeature.bam.featureCounts.bam |\n',
'    samtools sort -o map/${sample}.assigned.bam -\n',
'samtools index%s map/${sample}.assigned.bam'), html_escape(genome), html_escape(genome), idx_opt)))
  } else {
    gb <- identical(count_mode, "genebody")
    list(name = "Read-to-Gene Assignment",
      desc = paste0('<code>featureCounts</code> on the forward/sense strand (<code>-s 1</code>)',
                    if (gb) ' to whole gene bodies (exons and introns)' else ' to exons',
                    '; only uniquely mapped reads that overlap a single gene are counted. The gene id is stored in each read&#39;s <code>XT</code> tag.'),
      code = code_block(sprintf(paste0(
'featureCounts -s 1 -t %s -g gene_id -a %s.gtf -R BAM \\\n',
'    -o count/${sample}.fc.tsv map/${sample}.bam\n',
'samtools sort -o map/${sample}.assigned.bam map/${sample}.bam.featureCounts.bam\n',
'samtools index%s map/${sample}.assigned.bam'), if (gb) "gene" else "exon", html_escape(genome), idx_opt)))
  }
  # exon+intron: エキソンだけ・イントロンだけの表でも同じ検定を流し、DEG を分けた (pic deseq2 が記録する)。
  ei_desc <- if (identical(pic_param(params, paste0("deseq2_exon_intron__", genome)), "1")) {
    paste0(' Exon-only and intron-only UMI counts were each analysed the same way with their own size factors, and each DEG is classed as ',
           '<b>both</b>, <b>exon_only</b> or <b>intron_only</b> (significant in the same direction in both or one), <b>discordant</b> (significant in the opposite direction), ',
           '<b>intron_fraction_shift</b> (neither significant and the intron log<sub>2</sub>FC below half the combined one in its direction) or <b>weak</b> (otherwise).')
  } else ""

  # edgeR: 低カウントの遺伝子のフィルタ・有効ライブラリサイズ・検定 (scripts/r/edger_data.R の fit_edger と同じ)。
  edger_desc <- ""
  if (edger) {
    min_count <- html_escape(pic_param(params, paste0("stats_min_count__", genome), "3"))
    edger_desc <- sprintf(paste0(' Genes with too few counts are not tested (<code>filterByExpr(min.count = %s)</code>); their fold changes and p-values are left empty. ',
                                 'The signed root of the F statistic (<code>stat</code>) ranks the genes for GSEA.'), min_count)
    test_code <- paste0(
sprintf('design &lt;- model.matrix(%s, coldata)\n', html_escape(ds_design)),
'lib &lt;- colSums(umi_counts)\n',
if (identical(sf_method, "libsize")) 'sf &lt;- lib / exp(mean(log(lib)))  <span class="c"># total UMI</span>\n'
else 'sf &lt;- DESeq2::estimateSizeFactorsForMatrix(umi_counts)  <span class="c"># median-of-ratios</span>\n',
'eff &lt;- sf * exp(mean(log(lib))) / exp(mean(log(sf)))  <span class="c"># effective library size</span>\n',
'y &lt;- DGEList(umi_counts, lib.size = lib)\n',
'y$samples$norm.factors &lt;- eff / lib\n',
sprintf('keep &lt;- filterByExpr(y, design = design, min.count = %s)\n', min_count),
'fit &lt;- glmQLFit(y[keep, , keep.lib.sizes = TRUE], design, robust = TRUE)\n',
'<span class="c"># for each pairwise group contrast (A vs B):</span>\n',
'res &lt;- glmQLFTest(fit, contrast = A_minus_B)$table\n',
'res$stat &lt;- sign(res$logFC) * sqrt(res$F)\n',
'res$padj &lt;- p.adjust(res$PValue, "BH")')
  } else {
    test_code <- paste0(
sprintf('dds &lt;- DESeqDataSetFromMatrix(umi_counts, coldata, design = %s)\n', html_escape(ds_design)),
sf_code,
'<span class="c"># for each pairwise group contrast (A vs B):</span>\n',
'res &lt;- results(dds, contrast = c("group", "A", "B"),\n',
'               independentFiltering = FALSE, cooksCutoff = FALSE)')
  }

  step_defs <- c(pre_steps, list(
    align_step,

    assign_step,

    list(name = "UMI Counting",
      desc = 'Collapse UMIs per gene (<code>XT</code>) per barcode with <code>UMI-tools</code> (exact-<code>unique</code> method).',
      code = code_block(paste0(
'umi_tools count ', html_escape(pic_param(params, "umi_args", "--method=unique --per-gene --per-cell --gene-tag=XT")), ' \\\n',
'    -I map/${sample}.assigned.bam -S count/${sample}.umi.tsv'))),

    list(name = "Differential Expression",
      desc = paste0('Join the per-sample UMI counts into a genes&times;samples matrix and run ',
                    if (edger) '<code>edgeR</code> (quasi-likelihood F-test, <code>glmQLFit(robust = TRUE)</code>): '
                    else '<code>DESeq2</code>: ',
                    '<code>', html_escape(ds_design), '</code> design, <b>', sf_label, '</b> size factors, ',
                    'all pairwise group contrasts, DEGs at <code>padj&nbsp;&lt;&nbsp;0.1</code>.', edger_desc,
                    sf_note, blind_desc, batch_desc, batch_vis, ei_desc),
      code = code_block(paste0(
'<span class="c"># R</span>\n',
'grp &lt;- c("Cntl_Nega","Cntl_Nega","Cntl_Nega", "Cntl_Posi","Cntl_Posi","Cntl_Posi", ...)  <span class="c"># one per sample</span>\n',
coldata_code,
test_code)))
  ))
  steps <- vapply(seq_along(step_defs), function(i) {
    d <- step_defs[[i]]; step(as.character(i), d$name, d$desc, d$code)
  }, character(1))

  overview <- sprintf(paste0('<p class="pic-ov-intro">This self-contained report presents the <b>PIC</b> ',
    '(photo-isolation chemistry) 3&prime;-biased RNA-seq run <b>%s</b>, mapped to <b>%s</b>.</p>'),
    html_escape(run), html_escape(genome))
  pipe_intro <- '<p class="pic-flow-sub">Starting from the demultiplexed per-sample FASTQ. Run each command per sample.</p>'
  sprintf(paste0('<section id="overview"><h2>Overview</h2>%s',
                 '<h3 class="pic-flow-title">Analysis Pipeline</h3>%s%s<div class="pic-flow">%s</div></section>'),
          overview, pipe_intro, tools_block, paste(steps, collapse = arrow))
}

# Downloads セクション。定義した表 (pic_report_defined_files) と ORA の結合 CSV を
# カテゴリ別 (折りたたみ) に列挙。各ファイルは HTML 埋め込み・クリックで DL。
build_downloads_section <- function(tabs, run, genome, group_pal = NULL, geno_map = NULL) {
  proj <- getOption("pic.report.projdir")
  if (!is.null(proj)) {
    def <- getOption("pic.report.defined")
    pic_report_prefetch_gz(def)   # gzip+base64 を並べて先に作る (登録の順は下の for のまま)
    for (rel in def) register_file(rel)
  }
  reg <- getOption("pic.report.reg")
  files <- if (!is.null(reg) && !is.null(reg$files)) reg$files else list()
  proj_name <- paste0(genome, "_", run)

  dl_btn <- function(i, label) sprintf('<a class="pic-dlcsv pic-ov-dl" role="button" tabindex="0" data-file="%s">%s</a>', i, label)
  ext_label <- function(name) { ext <- toupper(tools::file_ext(name)); if (nzchar(ext)) sprintf("Download %s", ext) else "Download" }
  file_li <- function(i) {
    f <- files[[i]]
    sprintf('<li>%s<span class="pic-ov-desc">%s</span></li>',
            dl_btn(i, ext_label(f$name)), html_escape(f$desc))
  }

  # 2 欄グリッド (行優先) の並び: 左=Mapping/Aggregation/Count Table/GSEA、右=PCA/Correlation/Diff/ORA
  order_cats <- c("Mapping", "PCA", "Aggregation", "Sample Correlation",
                  "Count Table", "Differential Expression",
                  "Enrichment — GSEA", "Enrichment — ORA")
  # xenograft では "… — graft/host" 接尾辞が付く。base 部で並べ、画分は graft->host。
  ct_base <- function(ct) sub(" — (graft|host)$", "", ct)
  ct_frac <- function(ct) if (grepl(" — graft$", ct)) 1L else if (grepl(" — host$", ct)) 2L else 0L
  meth_of <- function(i) { segs <- strsplit(files[[i]]$path, "/", fixed = TRUE)[[1]]
    gi <- which(segs %in% c("GSEA", "ORA")); if (length(gi) && gi[[1]] < length(segs)) segs[[gi[[1]] + 1L]] else "?" }
  cats <- unique(vapply(files, function(f) f$cat, character(1)))
  cats <- cats[order(vapply(cats, ct_frac, integer(1)),
                     vapply(cats, function(ct) { r <- match(ct_base(ct), order_cats); if (is.na(r)) length(order_cats) + 1L else r }, integer(1)),
                     cats, method = "radix")]

  secs <- character(0); sec_cts <- character(0)
  for (ct in cats) {
    ids <- names(files)[vapply(files, function(f) identical(f$cat, ct), logical(1))]
    if (length(ids) == 0) next
    tab <- files[[ids[[1]]]]$tab
    open_this <- !(ct_base(ct) %in% c("Enrichment — GSEA", "Enrichment — ORA"))
    if (identical(ct_base(ct), "Enrichment — GSEA")) {
      meth_order <- strsplit(pic_plot_spec()$defaults$enrich_methods_csv, ",", fixed = TRUE)[[1]]
      order_meths <- function(ms) c(meth_order[meth_order %in% ms], sort(setdiff(ms, meth_order), method = "radix"))
      meth <- vapply(ids, meth_of, character(1))
      subs <- character(0)
      for (mth in order_meths(unique(meth))) {
        mids <- ids[meth == mth]
        clis <- vapply(mids, function(i) {
          cf <- sub(paste0("^GSEA_", mth, "_"), "", files[[i]]$name)
          cf <- sub(paste0("_", proj_name, ".csv"), "", cf, fixed = TRUE)
          sprintf('<li>%s<span class="pic-ov-fname">%s</span></li>', dl_btn(i, "Download CSV"), color_vs_contrast(cf, group_pal))
        }, character(1))
        subs <- c(subs, sprintf('<details class="pic-ov-sub"><summary>%s <span class="pic-ov-n">(%d)</span></summary><ul class="pic-ov-list">%s</ul></details>',
                                html_escape(mth), length(mids), paste(clis, collapse = "")))
      }
      body <- paste(subs, collapse = "")
    } else if (identical(ct_base(ct), "Enrichment — ORA")) {
      # ORA は method ごとに 1 本の結合 CSV。method 順に並べ、名前 + Download を列挙
      meth_order <- strsplit(pic_plot_spec()$defaults$enrich_methods_csv, ",", fixed = TRUE)[[1]]
      order_meths <- function(ms) c(meth_order[meth_order %in% ms], sort(setdiff(ms, meth_order), method = "radix"))
      meth <- vapply(ids, meth_of, character(1))
      lis <- unlist(lapply(order_meths(unique(meth)), function(mth) {
        vapply(ids[meth == mth], function(i)
          sprintf('<li>%s<span class="pic-ov-desc">%s</span></li>',
                  dl_btn(i, "Download CSV"), html_escape(mth)), character(1))
      }))
      body <- sprintf('<ul class="pic-ov-list">%s</ul>', paste(lis, collapse = ""))
    } else {
      ids <- ids[order(vapply(ids, function(i) files[[i]]$name, character(1)), method = "radix")]
      ids <- ids[!duplicated(vapply(ids, function(i) files[[i]]$name, character(1)))]  # 同名は 1 つに
      body <- sprintf('<ul class="pic-ov-list">%s</ul>', paste(vapply(ids, file_li, character(1)), collapse = ""))
    }
    jump <- if (!is.null(tab) && nzchar(tab)) sprintf('<a class="pic-ov-jump" data-target="%s" tabindex="0">open tab &rarr;</a>', tab) else ""
    # xenograft は画分名にゲノムを併記 (例 "Mapping — host (mm10)")
    ct_disp <- ct
    frac_of_ct <- if (grepl(" — graft$", ct)) "graft" else if (grepl(" — host$", ct)) "host" else ""
    if (nzchar(frac_of_ct) && !is.null(geno_map) && frac_of_ct %in% names(geno_map) && nzchar(geno_map[[frac_of_ct]]))
      ct_disp <- sprintf("%s (%s)", ct, geno_map[[frac_of_ct]])
    # GSEA/ORA 以外は展開、GSEA/ORA は畳む
    sec <- sprintf('<details class="pic-ov-sec"%s><summary><span class="pic-ov-cat">%s</span>%s</summary>%s</details>',
                   if (open_this) " open" else "", html_escape(ct_disp), jump, body)
    secs <- c(secs, sec); sec_cts <- c(sec_cts, ct)
  }
  fr <- vapply(sec_cts, ct_frac, integer(1))
  if (!any(fr > 0L)) {
    # 通常レポート: 2 欄グリッド
    return(sprintf('<section id="downloads"><h2>Downloads</h2><div class="pic-ov-groups pic-ov-2col">%s</div></section>',
                   paste(secs, collapse = "")))
  }
  # xenograft: Genome split を上部 (全幅) に、graft/host は 2 欄でゲノム切替
  split_i <- which(sec_cts == "Genome split")
  graft_i <- which(fr == 1L); host_i <- which(fr == 2L)
  top <- if (length(split_i)) sprintf('<div class="pic-dl-top">%s</div>', paste(secs[split_i], collapse = "")) else ""
  grid <- function(sel) sprintf('<div class="pic-ov-groups pic-ov-2col">%s</div>', paste(secs[sel], collapse = ""))
  graft_block <- sprintf('<div class="pic-geno-dl" data-geno="graft">%s</div>', grid(graft_i))
  host_block  <- sprintf('<div class="pic-geno-dl" data-geno="host" hidden>%s</div>', grid(host_i))
  sprintf('<section id="downloads"><h2>Downloads</h2>%s%s%s</section>', top, graft_block, host_block)
}

# タブバー + パネルを組み立てる。tabs: list(list(html=, label=, controls=, subs=, shared_controls=))。
# 各 tab は任意で target (ボタンの data-target。未指定なら section id)、active (既定は先頭)、
# prebuilt (TRUE なら html は pic_tab_panel 済みとして 1 ボタン複数セクションに使う) を持てる。
# extra_nav: タブボタンの後に付ける追加ナビ HTML。
build_tabs <- function(tabs, extra_nav = "") {
  tabs <- Filter(function(t) nzchar(t$html), tabs)
  if (length(tabs) == 0) return(list(bar = "", panels = ""))
  btns <- character(0); panels <- character(0)
  for (i in seq_along(tabs)) {
    t <- tabs[[i]]
    active <- if (!is.null(t$active)) isTRUE(t$active) else (i == 1L)
    target <- if (!is.null(t$target)) t$target else regmatches(t$html, regexpr('(?<=<section id=")[^"]+', t$html, perl = TRUE))
    btns <- c(btns, sprintf('<button class="pic-tabbtn%s" type="button" data-target="%s">%s</button>',
                            if (active) " active" else "", target, html_escape(t$label)))
    panels <- c(panels, if (isTRUE(t$prebuilt)) t$html else pic_tab_panel(t$html, active,
                                      controls = if (!is.null(t$controls)) t$controls else "",
                                      subs = t$subs,
                                      shared_controls = if (!is.null(t$shared_controls)) t$shared_controls else ""))
  }
  list(bar = paste0(paste(btns, collapse = ""), extra_nav),
       panels = paste(panels, collapse = "\n"))
}

# HTML ページを組み立てて書き出す (plotly を内包)。
render_report_page <- function(title, nav_html, body_html, reg, asset_dir, out_html, extra_nav = "") {
  # pic_to_json は jsonlite::toJSON(x, auto_unbox = TRUE, null = "null", na = "null", digits = d) と
  # 同じ文字列を返す (長さ 1 の値のリストをまとめて書くので数十倍速い。report_json.R)。
  plots_json <- pic_to_json(reg$plots, digits = 6)
  expr_json <- pic_to_json(if (length(reg$expr) > 0) reg$expr else stats::setNames(list(), character(0)), digits = 6)
  # 部分集合 PCA 用の rlog 行列 (群を選び直して主成分を引き直すために使う)
  pca_json <- pic_to_json(if (length(reg$pca) > 0) reg$pca else stats::setNames(list(), character(0)), digits = 4)
  # 埋め込みファイル (zlib+base64。register_file が作ったもの) — DL 用。1 本ずつ実行されない script 要素に入れる
  file_blocks <- if (length(reg$files) > 0) vapply(names(reg$files), function(id) {
    f <- reg$files[[id]]
    pic_z_block(paste0("pic-f-", id), f$gz, c(`data-n` = f$name))
  }, character(1)) else character(0)
  plotly_js <- paste(readLines(file.path(asset_dir, "plotly.min.js"), warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  meta_json <- if (is.null(reg$meta)) "null" else
    jsonlite::toJSON(reg$meta, auto_unbox = TRUE, null = "null", na = "null")
  # 大きな表 (DEG の heatmap など) の HTML も縮めて、開いたときに戻す
  zb <- pic_z_fragments(body_html)
  # plotly の js と図・発現・PCA の JSON は縮めた塊にする (report_data.js が展開して PIC_PLOTS などに入れる)
  data_blocks <- c(
    pic_z_block("pic-z-plotly", pic_z_b64(plotly_js)),
    pic_z_block("pic-z-PIC_PLOTS", pic_z_b64(plots_json)),
    pic_z_block("pic-z-PIC_EXPR", pic_z_b64(expr_json)),
    pic_z_block("pic-z-PIC_PCA", pic_z_b64(pca_json)),
    zb$blocks)
  page <- paste0(
    '<!DOCTYPE html><html lang="ja"><head><meta charset="utf-8">',
    '<meta name="viewport" content="width=device-width, initial-scale=1">',
    '<title>pic report — ', html_escape(title), '</title>',
    '<style>', report_css(), '</style>',
    '</head><body>',
    # ナビバー左端にレポート名 (ただの文字)、区切り線、右側にタブを両端揃え
    '<nav class="pic-tabs"><span class="pic-brand">', html_escape(title), ' Report</span>',
    '<div class="pic-tabbtns">', nav_html, '</div>', extra_nav, '</nav>',
    '<main class="pic-main">', zb$html, '</main>',
    paste(data_blocks, collapse = ""),
    paste(file_blocks, collapse = ""),
    # 縮めた塊の展開 (picData / picFileBlob / picReady)。report.js より前に置く
    '<script>', report_data_js(), '</script>',
    # サンプル除外の状態の鍵などに使う情報 (xenograft など無いときは null)
    '<script>var PIC_META=', meta_json, ';</script>',
    '<script>', report_runtime_js(), '</script>',
    '</body></html>'
  )
  writeLines(page, out_html, useBytes = TRUE)
  out_html
}

# ---------------------------------------------------------------------------
# xenograft 統合レポート (分類 QC + graft/host 2 画分を 1 ファイルに)
# ---------------------------------------------------------------------------

# 分類カテゴリの配色 (host/graft/both/neither/ambiguous)
PIC_XENO_COLORS <- c(
  graft = "#70AD47", host = "#ED7D31", both = "#5B9BD5",
  ambiguous = "#7030A0", neither = "#A6A6A6"
)

# 分類サマリ TSV から「Genome split」タブ (2 ゲノムへの振り分け割合) を作る。
# Read distribution と同じ 2 ペイン設計 (左に group トグル、行は data-group + 色付きラベル)。
# geno_map: c(graft="hg38", host="mm10") — 凡例ラベル用。group_map/group_pal/sample_order で
# サンプルの色・並び・group トグル対応。
section_genome_split <- function(summary_df, src = "", geno_map = NULL,
                                 group_map = NULL, group_pal = NULL, sample_order = NULL) {
  cats <- names(PIC_XENO_COLORS)
  have <- all(cats %in% colnames(summary_df))
  cat_label <- function(cc) if (!is.null(geno_map) && cc %in% names(geno_map) && nzchar(geno_map[[cc]]))
    sprintf("%s (%s)", cc, geno_map[[cc]]) else cc
  scol <- function(s) sample_color(s, group_map, group_pal)
  grpof <- function(s) if (!is.null(group_map) && s %in% names(group_map)) group_map[[s]] else s
  note <- paste0('<p class="pic-note">Each library was split between the two reference genomes with ',
                 '<b>xengsort</b>. Each bar is one sample (100&thinsp;% stacked): <b>graft</b> / <b>host</b> are reads ',
                 'assigned uniquely to each genome; <b>both</b> map to either, <b>ambiguous</b> are undecided, ',
                 '<b>neither</b> map to no genome. A clean split is dominated by graft + host.</p>')
  parts <- c('<section id="genomesplit"><h2>Genome split</h2>', note, src_note(src))
  if (!have) {
    parts <- c(parts, '<p>classification summary not found.</p></section>')
    return(paste(parts, collapse = "\n"))
  }
  samples <- as.character(summary_df$sample)
  ord <- if (!is.null(sample_order)) order(match(samples, sample_order)) else seq_along(samples)
  ruler <- '<div class="pic-bar-ruler"><span>0%</span><span>20%</span><span>40%</span><span>60%</span><span>80%</span><span>100%</span></div>'
  rows <- character(0); grp_prev <- NULL
  for (i in ord) {
    sample <- samples[[i]]
    g_cur <- grpof(sample)
    sep_cls <- if (!is.null(grp_prev) && !identical(g_cur, grp_prev)) " pic-grp-start" else ""
    grp_prev <- g_cur
    vals <- vapply(cats, function(cc) suppressWarnings(as.numeric(summary_df[[cc]][[i]])), numeric(1))
    vals[!is.finite(vals)] <- 0
    tot <- sum(vals); if (tot <= 0) tot <- 1
    segs <- character(0)
    for (cc in cats) {
      pct <- 100 * vals[[cc]] / tot
      if (pct <= 0) next
      tip <- sprintf("%s: %s (%.1f%%)", cat_label(cc), fmt_int(vals[[cc]]), pct)
      segs <- c(segs, sprintf('<div class="pic-seg" style="width:%.4f%%;background:%s" title="%s — %s"></div>',
                              pct, PIC_XENO_COLORS[[cc]], html_escape(sample), html_escape(tip)))
    }
    rows <- c(rows, sprintf('<div class="pic-bar-row%s" data-group="%s"><div class="pic-bar-label" style="color:%s;font-weight:600">%s</div><div class="pic-bar-track">%s</div></div>',
                            sep_cls, html_escape(g_cur), scol(sample), html_escape(sample), paste(segs, collapse = "")))
  }
  legend <- vapply(cats, function(cc) sprintf('<span class="pic-legend-item"><span class="pic-swatch" style="background:%s"></span>%s</span>',
                                              PIC_XENO_COLORS[[cc]], html_escape(cat_label(cc))), character(1))
  parts <- c(parts,
    sprintf('<div class="pic-legend" style="margin-left:0;margin-bottom:6px">%s</div>', paste(legend, collapse = "")),
    '<div class="pic-bars">', ruler, paste(rows, collapse = "\n"), '</div>',
    '</section>')
  paste(parts, collapse = "\n")
}

# 画分の genome 名を解決する (見出しに含めるため)。
fraction_genome <- function(out_dir, frac_key, desc) {
  sheet <- file.path(out_dir, sprintf("sample_sheet_%s.tsv", frac_key))
  if (file.exists(sheet)) {
    df <- tryCatch(suppressMessages(readr::read_tsv(sheet, show_col_types = FALSE, progress = FALSE)), error = function(e) NULL)
    if (!is.null(df) && "genome" %in% colnames(df) && nrow(df) > 0) {
      g <- as.character(df$genome[[1]])
      if (!is.na(g) && nzchar(g)) return(g)
    }
  }
  b <- basename(desc$deseq2_dir)
  if (nzchar(b) && b != "deseq2") return(b)
  ""
}

# 1 画分 (graft/host) の解析タブ (data_tabs) を id_prefix "<frac>__" 付きで構築する。
# 戻り値: list(key, genome, data_tabs) または NULL (DESeq2 出力なし)。
build_fraction_analysis <- function(reg, frac_key, out_dir, frac_dir, tmp_dir) {
  projs <- pic_report_discover_projects(frac_dir)
  if (length(projs) == 0) return(NULL)
  desc <- projs[[1]]
  fdr <- pic_plot_spec()$defaults$fdr
  id_prefix <- paste0(frac_key, "__")
  genome <- fraction_genome(out_dir, frac_key, desc)

  stats <- suppressMessages(readr::read_csv(desc$stats_csv, show_col_types = FALSE, progress = FALSE))
  stats <- as.data.frame(stats, check.names = FALSE)
  deg_counts <- resolve_deg_counts(desc, stats, fdr)

  pic_report_define_files(pic_report_defined_files(desc, frac_dir, out_dir))

  sheet <- pic_read_sample_sheet(out_dir, frac_key)
  # 画分側も sample_sheet_<frac>.tsv が無ければ deftable の行順にフォールバックする。
  ord <- if (!is.null(sheet)) sheet else pic_order_from_deftable(frac_dir)
  sample_order <- if (!is.null(ord)) ord$samples else NULL
  group_order  <- if (!is.null(ord) && length(ord$groups) > 0) ord$groups else NULL

  msum <- NULL; group_map <- NULL; group_pal <- NULL
  msum_files <- pic_list_summary(frac_dir, "^mapping_sum__.*\\.tsv$")
  if (length(msum_files) > 0) {
    msum <- pic_reorder_rows(read_mapping_sum(msum_files[[1]]), "sample", sample_order)
    mp <- group_map_pal(msum, group_order); group_map <- mp$map; group_pal <- mp$pal
  }

  data_tabs <- build_analysis_data_tabs(reg, desc, frac_dir, out_dir, id_prefix, fdr,
                                        msum, group_map, group_pal, sample_order, group_order,
                                        stats, deg_counts, tmp_dir)
  list(key = frac_key, genome = genome, data_tabs = data_tabs,
       group_pal = group_pal, group_map = group_map, sample_order = sample_order)
}

# out_dir 配下に xenograft 分類結果 (classify summary + graft/host) があるか
pic_is_xenograft_out <- function(out_dir) {
  s <- list.files(out_dir, pattern = "^xenograft_classify_summary__.*\\.tsv$", full.names = TRUE)
  length(s) > 0 && (dir.exists(file.path(out_dir, "graft")) || dir.exists(file.path(out_dir, "host")))
}

# xenograft レポート用の Overview。通常 Overview (Analysis Pipeline 含む) を再利用し、
# 冒頭の intro のみ xenograft 用 (2 ゲノム + xengsort split + ゲノム切替の案内) に差し替える。
build_overview_section_xeno <- function(run, fr_list, params = list()) {
  base_genome <- if (length(fr_list) > 0) fr_list[[1]]$genome else ""
  # index 名は STAR と同様に模式的に <graft>_on_<host> で示す
  graft_g <- if (!is.null(fr_list[["graft"]])) fr_list[["graft"]]$genome else "graft"
  host_g  <- if (!is.null(fr_list[["host"]]))  fr_list[["host"]]$genome  else "host"
  idx_name <- sprintf("%s_on_%s", graft_g, host_g)
  # パイプライン先頭に xengsort によるゲノム振り分けステップを追加 (実コマンド)
  xengsort_step <- list(
    name = "Genome split",
    desc = 'Classify each demultiplexed read to the <b>graft</b> or <b>host</b> genome with <code>xengsort</code>; each fraction is then mapped to its own reference by the steps below (run per genome).',
    code = paste0('<pre class="pic-code">xengsort classify --index ', html_escape(idx_name), ' --fastq demux/${sample}.fastq.gz \\\n',
                  '    -o xengsort/${sample} --mode count\n',
                  '<span class="c"># writes xengsort/${sample}-{graft,host,both,neither,ambiguous}.fq.gz</span></pre>'))
  base <- build_overview_section(run, base_genome, pre_steps = list(xengsort_step),
                                 extra_tools = "xengsort|2.2.0", params = params)  # <section><h2>Overview</h2><intro><h3>Analysis Pipeline</h3>...
  xeno_intro <- sprintf(paste0('<p class="pic-ov-intro">This self-contained report presents the <b>PIC</b> ',
    '(photo-isolation chemistry) 3&prime;-biased RNA-seq run <b>%s</b>, a <b>xenograft</b> library.</p>'),
    html_escape(run))
  # <h2>Overview</h2> と <h3 class="pic-flow-title"> の間 (= 元の intro) を差し替え
  marker <- '<h3 class="pic-flow-title">'
  segs <- strsplit(base, marker, fixed = TRUE)[[1]]
  paste0('<section id="overview"><h2>Overview</h2>', xeno_intro, marker, paste(segs[-1], collapse = marker))
}

build_xenograft_report <- function(out_dir, asset_dir) {
  options(pic.report.asset_dir = asset_dir)
  reg <- pic_report_registry()
  # Downloads の埋め込み・相対パス基準
  options(pic.report.reg = reg, pic.report.projdir = out_dir)

  summary_files <- sort(list.files(out_dir, pattern = "^xenograft_classify_summary__.*\\.tsv$", full.names = TRUE), method = "radix")
  # 埋め込む表: 分類サマリ + 画分ごとの定義した表 (build_fraction_analysis で足す)
  options(pic.report.defined = report_rel_path(summary_files[[1]], out_dir))
  run <- sub("\\.tsv$", "", sub("^xenograft_classify_summary__", "", basename(summary_files[[1]])))
  summary_df <- suppressMessages(readr::read_tsv(summary_files[[1]], show_col_types = FALSE, progress = FALSE))
  summary_df <- as.data.frame(summary_df, check.names = FALSE)

  tmp_dir <- file.path(tempdir(), paste0("picxenoreport_", run))

  # 各画分の解析タブを構築 (graft を先に)
  fr_list <- list()
  for (frac in c("graft", "host")) {
    if (!dir.exists(file.path(out_dir, frac))) next
    tf <- file.path(tmp_dir, frac); dir.create(tf, recursive = TRUE, showWarnings = FALSE)
    fa <- build_fraction_analysis(reg, frac, out_dir, file.path(out_dir, frac), tf)
    if (!is.null(fa)) fr_list[[frac]] <- fa
  }
  first_geno <- if (length(fr_list) > 0) names(fr_list)[[1]] else "graft"
  geno_map <- vapply(fr_list, function(fa) fa$genome, character(1))  # c(graft="hg38", host="mm10")

  keys <- c("qc", "aggregate", "cor", "pca", "deg", "expr", "enrich")

  # mapping / deseq2 は画分ごとに流すので、設定の記録は <画分>/summary/ にある (Overview は 1 つ目の画分で書く)。
  xeno_params <- pic_read_analysis_params(out_dir)
  if (length(xeno_params) == 0 && length(fr_list) > 0) xeno_params <- pic_read_analysis_params(file.path(out_dir, first_geno))

  # --- 通常レポートと同じ build_tabs 経路でタブを組み立てる ---
  # 各 tab は prebuilt (pic_tab_panel 済み) + target (論理キー) で 1 ボタンに対応。
  # 解析タブは graft/host の 2 セクションを 1 タブに束ね、JS のゲノム切替で出し分ける。
  tabs <- list(list(target = "overview", label = "Overview", active = TRUE, prebuilt = TRUE,
                    html = pic_tab_panel(build_overview_section_xeno(run, fr_list, xeno_params), active = TRUE)))

  # Genome split (Read distribution と同じ 2 ペイン: 左に group トグル)
  gsplit_pal <- if (length(fr_list) > 0) fr_list[[1]]$group_pal else NULL
  gsplit_map <- if (length(fr_list) > 0) fr_list[[1]]$group_map else NULL
  gsplit_ord <- if (length(fr_list) > 0) fr_list[[1]]$sample_order else NULL
  gs <- section_genome_split(summary_df, report_rel_path(summary_files[[1]], out_dir), geno_map,
                             gsplit_map, gsplit_pal, gsplit_ord)
  tabs <- c(tabs, list(list(target = "genomesplit", label = "Genome split", prebuilt = TRUE,
                            html = pic_tab_panel(gs, active = FALSE, controls = group_toggle_panel(gsplit_pal)))))

  # 解析タブ: 論理キーごとに両画分の <section id="<frac>__<key>"> を 1 タブに束ねる
  for (ki in seq_along(keys)) {
    k <- keys[[ki]]; sec_html <- character(0); label <- NULL
    for (frac in names(fr_list)) {
      t <- fr_list[[frac]]$data_tabs[[ki]]
      if (is.null(t) || !nzchar(t$html)) next
      if (is.null(label)) label <- t$label
      sec_html <- c(sec_html, pic_tab_panel(t$html, active = FALSE,
                                            controls = if (!is.null(t$controls)) t$controls else "",
                                            subs = t$subs,
                                            shared_controls = if (!is.null(t$shared_controls)) t$shared_controls else ""))
    }
    if (length(sec_html) > 0)
      tabs <- c(tabs, list(list(target = k, label = label, prebuilt = TRUE, html = paste(sec_html, collapse = ""))))
  }

  # Downloads (定義した表: 分類サマリ + graft/host 両方)
  merged_tabs <- if (length(fr_list) > 0) fr_list[[1]]$data_tabs else list()
  dl <- build_downloads_section(merged_tabs, run, if (length(fr_list) > 0) fr_list[[1]]$genome else "", NULL, geno_map)
  tabs <- c(tabs, list(list(target = "downloads", label = "Downloads", prebuilt = TRUE,
                            html = pic_tab_panel(dl, active = FALSE))))

  # ゲノム切替コントロール (navbar 右端 = render の extra_nav)
  geno_btns <- vapply(names(fr_list), function(frac) {
    fa <- fr_list[[frac]]
    lab <- sprintf("%s%s", frac, if (nzchar(fa$genome)) sprintf(" (%s)", fa$genome) else "")
    sprintf('<button class="pic-genobtn%s" type="button" data-geno="%s">%s</button>',
            if (frac == first_geno) " active" else "", html_escape(frac), html_escape(lab))
  }, character(1))
  geno_switch <- if (length(geno_btns) > 0) sprintf('<div class="pic-genoswitch">%s</div>', paste(geno_btns, collapse = "")) else ""

  tb <- build_tabs(tabs)
  out_html <- file.path(out_dir, sprintf("report_%s.html", run))
  render_report_page(run, tb$bar, tb$panels, reg, asset_dir, out_html, extra_nav = geno_switch)
  unlink(tmp_dir, recursive = TRUE)
  out_html
}

pic_load_deg_counts <- function(deseq2_dir, project) {
  f <- file.path(deg_dir_of(deseq2_dir, project), sprintf("DEG_count_%s.csv", project))
  if (!file.exists(f)) return(NULL)
  d <- suppressMessages(readr::read_csv(f, show_col_types = FALSE, progress = FALSE))
  if (!all(c("contrast", "deg_count") %in% colnames(d))) return(NULL)
  agg <- stats::aggregate(deg_count ~ contrast, data = d, FUN = sum)
  out <- as.list(stats::setNames(agg$deg_count, agg$contrast))
  out
}

report_data_js <- function() {
  paste(readLines(file.path(pic_report_asset_dir(), "report_data.js"), warn = FALSE, encoding = "UTF-8"), collapse = "\n")
}

report_runtime_js <- function() {
  paste(readLines(file.path(pic_report_asset_dir(), "report.js"), warn = FALSE, encoding = "UTF-8"), collapse = "\n")
}

