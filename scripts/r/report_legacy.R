# 役割: --pipeline legacy (Trim Galore -> HISAT2 -> DESeq2) の出力と、標準の流れを TMM に揃える前の出力
#       (edgeR + DESeq2 のサイズ因子) のレポートに書く Methods の部分。
# 注記: 移行の間だけ残す。やめるときは、このファイルと report_build.R の一覧・
#       build_overview_section() の legacy と tmm でない枝を消す (古い出力のレポートも作れなくなる)。

legacy_align_tools <- function() c("Trim Galore|0.6.10", "HISAT2|2.2.1")

# 「Adapter Trimming & Alignment」の段。idx_opt は samtools index の引数 (" -c" か "")。
legacy_align_step <- function(params, genome, idx_opt, code_block) {
  # 実際に使った hisat2 オプションを再現する (未記録の旧出力では既定設定として表示)。
  hisat2_opts <- ""
  if (identical(pic_param(params, "hisat2_very_sensitive"), "1")) {
    hisat2_opts <- paste0(hisat2_opts, " --very-sensitive")
  }
  score_min <- pic_param(params, "hisat2_score_min")
  if (nzchar(score_min)) hisat2_opts <- paste0(hisat2_opts, " --score-min ", score_min)
  align_note <- if (nzchar(hisat2_opts)) {
    sprintf(' Alignment sensitivity was raised with <code>%s</code>.', html_escape(trimws(hisat2_opts)))
  } else {
    ' HISAT2 defaults (<code>--score-min L,0,-0.2</code>) were used.'
  }
  list(name = "Adapter Trimming &amp; Alignment",
    desc = paste0('Trim the 3&#39; PIC adapter (<code>Trim Galore</code>), then align single-end to the ',
                  '<code>HISAT2</code> index.', align_note),
    code = code_block(sprintf(paste0(
'trim_galore -a GATCGTCGGACT -o trim/ demux/${sample}.fastq.gz\n',
'hisat2 -x hisat2_index/%s%s -U trim/${sample}_trimmed.fq.gz -S map/${sample}.sam\n',
'samtools sort -o map/${sample}.bam map/${sample}.sam\n',
'samtools index%s map/${sample}.bam'), html_escape(genome), html_escape(hisat2_opts), idx_opt)))
}

# 「Differential Expression」の段の説明とコード。design_html は html にした design の式。
legacy_stats_step <- function(params, genome, design_html) {
  # 実際に採用したサイズ因子の方法を反映する (legacy_deseq2.R の pic_size_factors)。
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
  # n = 1 の Wald 検定で使った mu の下限 (legacy_deseq2.R の fit_deseq)。記録の無い旧出力は既定 0.5。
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

  if (identical(pic_param(params, paste0("stats_method__", genome)), "edgeR")) {
    method_desc <- '<code>edgeR</code> (quasi-likelihood F-test, <code>glmQLFit(robust = TRUE)</code>): '
    min_count <- html_escape(pic_param(params, paste0("stats_min_count__", genome), "3"))
    edger_desc <- sprintf(paste0(' Genes with too few counts are not tested (<code>filterByExpr(min.count = %s)</code>); their fold changes and p-values are left empty. ',
                                 'The signed root of the F statistic (<code>stat</code>) ranks the genes for GSEA.'), min_count)
    code <- paste0(
sprintf('design &lt;- model.matrix(%s, coldata)\n', design_html),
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
    method_desc <- '<code>DESeq2</code>: '
    edger_desc <- ""
    code <- paste0(
sprintf('dds &lt;- DESeqDataSetFromMatrix(umi_counts, coldata, design = %s)\n', design_html),
sf_code,
'<span class="c"># for each pairwise group contrast (A vs B):</span>\n',
'res &lt;- results(dds, contrast = c("group", "A", "B"),\n',
'               independentFiltering = FALSE, cooksCutoff = FALSE)')
  }
  list(desc = paste0(method_desc, '<code>', design_html, '</code> design, <b>', sf_label, '</b> size factors, ',
                     'all pairwise group contrasts, DEGs at <code>padj&nbsp;&lt;&nbsp;0.1</code>.',
                     edger_desc, sf_note, blind_desc),
       code = code)
}
