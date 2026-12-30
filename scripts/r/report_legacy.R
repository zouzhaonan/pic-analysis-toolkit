# 役割: --pipeline legacy (Trim Galore -> HISAT2) の出力のレポートに書く Methods の部分。
# 注記: 移行の間だけ残す。やめるときは、このファイルと report_build.R の一覧・
#       build_overview_section() の legacy の枝を消す (古い出力のレポートも作れなくなる)。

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
