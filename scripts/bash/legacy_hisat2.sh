#!/usr/bin/env bash

# 役割:
#   --pipeline legacy (Trim Galore -> HISAT2。統計は DESeq2) のうち、hisat2 に依存する部分だけを
#   集めたもの。新しい流れ (cutadapt -> STAR -> edgeR) への移行の間の確認用で、今後やめる。
#   ここの外から呼ぶのは次だけ (legacy をやめるときは、このファイルと呼び出しの行を消す):
#     legacy_hisat2_default_options / legacy_hisat2_set_option / legacy_hisat2_finish_options (cli_primary.sh)
#     legacy_validate_hisat2_index (core_genome_registry.sh)
#     legacy_build_hisat2_index・legacy_fasta_from_hisat2_index (cmd_build_genome.sh)
#     legacy_trim_reads・legacy_align_reads・legacy_write_analysis_params (workflow_mapping.sh)
#   ほかに hisat2 の文言を読むのは scripts/awk/mapping_sum.awk の hisat2_log() と
#   scripts/r/report_legacy.R。

# hisat2 の --score-min。
# PIC の Read2 は先頭 6 塩基が RT プライマーのランダムヘキサマー由来で構造的に
# 非鋳型のため、hisat2 の既定 L,0,-0.2 (81bp で予算 -16.2) では soft clip だけで
# 予算を使い切り、ミスマッチ 1 個で脱落する。実測で unmapped 38-45% -> 1.3-1.7%、
# UMI 2.4-2.8 倍。よって L,0,-1 を pic の既定とする。
# hisat2 本来の既定に戻す場合は --hisat2-score-min L,0,-0.2 を明示する。
declare -gr PIC_DEFAULT_HISAT2_SCORE_MIN="L,0,-1"

legacy_hisat2_default_options() {
  HISAT2_VERY_SENSITIVE=0
  HISAT2_SCORE_MIN="$PIC_DEFAULT_HISAT2_SCORE_MIN"
  LEGACY_HISAT2_OPTION=""
}

legacy_hisat2_set_option() {
  LEGACY_HISAT2_OPTION="$1"
  case "$1" in
  --hisat2-very-sensitive) HISAT2_VERY_SENSITIVE=1 ;;
  --hisat2-score-min) HISAT2_SCORE_MIN="${2:-}" ;;
  esac
}

# hisat2 のオプションは legacy でだけ効く。黙って無視しないように止める。
legacy_hisat2_finish_options() {
  local pipeline="$1"
  if [[ -n "$LEGACY_HISAT2_OPTION" && "$pipeline" != "legacy" ]]; then
    handle_error "${LEGACY_HISAT2_OPTION} needs --pipeline legacy (the standard pipeline maps with STAR)."
    exit 1
  fi
}

pic_get_hisat2_index_prefix() {
  local genome_name="$1"
  printf "%s\n" "$(pic_resolve_lib_dir)/hisat2_index/${genome_name}/genome"
}

legacy_validate_hisat2_index() {
  local genome_name="$1" idx
  idx="$(pic_get_hisat2_index_prefix "$genome_name")"
  if [[ ! -f "${idx}.1.ht2" && ! -f "${idx}.1.ht2l" ]]; then
    handle_error "HISAT2 index was not found for '${genome_name}': ${idx}.1.ht2"
    return 1
  fi
}

legacy_build_hisat2_index() {
  local genome_name="$1" fasta_path="$2" threads="$3" index_prefix
  index_prefix="$(pic_get_hisat2_index_prefix "$genome_name")"
  mkdir -p "$(dirname "$index_prefix")"
  log_info "Building HISAT2 index for ${genome_name}"
  hisat2-build -q -p "$threads" "$fasta_path" "$index_prefix"
}

# pic のライブラリは FASTA を持たないので、STAR index を作るときに FASTA が手元に無ければ、
# 既にある hisat2 の index から配列を取り出す (pic build-star-index で --fasta を省いたとき)。
legacy_fasta_from_hisat2_index() {
  local genome_name="$1" out="$2" prefix inspect=hisat2-inspect-s
  legacy_validate_hisat2_index "$genome_name" || return 1
  log_info "Extracting the genome sequence from the HISAT2 index of ${genome_name}"
  prefix="$(pic_get_hisat2_index_prefix "$genome_name")"
  # 入口の hisat2-inspect (python) は imp を使うため Python 3.12 以降で動かない。実体を直接呼ぶ。
  if [[ -e "${prefix}.1.ht2l" ]]; then inspect=hisat2-inspect-l; fi
  "$inspect" "$prefix" >"$out"
}

legacy_trim_reads() {
  trim_galore -j "$THREADS" -o "$TMP_DIR" -a "$PIC_TRIM_ADAPTER" \
    --no_report_file --suppress_warn "$INPUT_FASTQ" >>"$MAPPING_JOB_LOG" 2>&1
}

legacy_align_reads() {
  local genome_name="$1"
  local hisat2_args=()
  local view_args=()
  local hisat2_index_prefix

  hisat2_index_prefix="$(pic_get_hisat2_index_prefix "$genome_name")"

  if [[ "$HISAT2_VERY_SENSITIVE" = 1 ]]; then
    hisat2_args+=(--very-sensitive)
  fi

  # --score-min のみを緩める運用 (--very-sensitive より高速で効果は同等)。
  # --very-sensitive と併用された場合は、後から渡すこちらが優先される。
  if [[ -n "${HISAT2_SCORE_MIN:-}" ]]; then
    hisat2_args+=(--score-min "$HISAT2_SCORE_MIN")
  fi

  # exon+intron: hisat2 の XS:A (スプライスの鎖) と XN:i を外す。featureCounts -R BAM は
  # XS:Z (割り当ての結果) と XN を後ろに足すだけなので、残すと XS が 2 つになり、
  # samtools view -d XS:Unassigned_NoFeatures で 2 段目の読みを選べない。
  if [[ "${COUNT_MODE:-exon}" = "exon+intron" ]]; then
    view_args+=(-x XS -x XN)
  fi

  # --mm: 索引をメモリマップで読む。同時に走る hisat2 (--jobs や --sample を並べたとき) が
  # 索引をページキャッシュで共有するので、1 本ごとに索引分 (mm10 で約 4 GB) を持たなくなる。
  # 実測 (mm10, 4.9M reads, -p 8): RssAnon 3971 -> 97 MB/本、4 本同時で 15.9 -> 0.4 GB。
  # 時間は同等以下 (4 本同時 74 -> 66 秒)、整列結果 (並べ替えた SAM 本体) は同一。
  {
    hisat2 -p "$THREADS" --mm \
      -x "$hisat2_index_prefix" \
      "${hisat2_args[@]}" \
      -U "${MAPPING_JOB_PREFIX}_trimmed.fq.gz" \
      --summary-file "${MAPPING_JOB_SUMMARY}" |
      samtools view -@ "$THREADS" -huS "${view_args[@]}" |
      samtools sort -@ "$THREADS" -o "${MAPPING_JOB_PREFIX}.bam"
  } >>"$MAPPING_JOB_LOG" 2>&1
}

# summary/analysis_params.tsv の行 (この流れだけの版と同じ中身・同じ順。pipeline の行は書かない =
# 行の無い出力は legacy として読む)。
legacy_write_analysis_params() {
  printf "hisat2_very_sensitive\t%s\n" "$HISAT2_VERY_SENSITIVE"
  printf "hisat2_score_min\t%s\n" "${HISAT2_SCORE_MIN:-}"
  printf "filter_primer_reads\t%s\n" "${FILTER_PRIMER_READS:-0}"
  printf "trim_adapter\t%s\n" "$PIC_TRIM_ADAPTER"
}
