#!/usr/bin/env bash

# 役割:
#   pic のオプションに使う初期値をまとめ、実行時に使う
#   ディレクトリや参照先を設定する。

declare -gr PIC_DEFAULT_THREADS=8
# pic mapping で同時に走らせるサンプル (mapping ジョブ) の数。
# 各ジョブは --threads を丸ごと使うので、総スレッド数は jobs x threads になる。
# 1 ジョブは 8 スレッドより上でほぼ速くならないため、コア数に余裕があるときは
# threads を上げるより jobs を増やす。既定 1 は従来どおりの逐次実行。
declare -gr PIC_DEFAULT_MAPPING_JOBS=1
declare -gr PIC_DEFAULT_SKIP_DEMUX=0
declare -gr PIC_DEFAULT_SIMULATION_MODE=0
# 解析の流れ (--pipeline)。
#   standard : cutadapt -> STAR -> featureCounts -> umi_tools。統計は edgeR (既定)
#   legacy   : Trim Galore -> HISAT2 -> featureCounts -> umi_tools。統計は DESeq2
#              (移行の間の確認用。hisat2 に依存する部分は legacy_hisat2.sh)
declare -gr PIC_DEFAULT_PIPELINE="standard"
# 3' アダプタ (どちらの流れも同じ)
declare -gr PIC_TRIM_ADAPTER="GATCGTCGGACT"
# STAR の整列の設定 (1 か所で決め、analysis_params に記録する)。
declare -gar PIC_STAR_ARGS=(--outFilterMultimapNmax 100 --winAnchorMultimapNmax 200
  --outSAMmultNmax -1 --outSAMunmapped Within --outSAMattributes NH HI AS nM MD)
# RT プライマー由来リード (自バーコード + polyT) の除去。常時実行。
# インサートを持たない空のライブラリ分子で、中身がほぼ polyT のため A/T リッチ座位に
# 偽陽性で貼りつき、バーコード特異的な偽遺伝子を生む。誤除去の危険は無視できる
# (生物学的配列が [自バーコード 6 塩基][T x8] になる確率は 81bp 全体で約 3e-7)。
declare -gr PIC_DEFAULT_FILTER_PRIMER_READS=1
# featureCounts での数え方 (--count-mode)。
#   exon        : エキソンに重なる読みを数える (従来どおり。-t exon -g gene_id)
#   genebody    : 遺伝子の全長 (GTF の gene 行) に重なる読みを数える (-t gene)
#   exon+intron : エキソンで数え、どのエキソンにも重ならない読みをイントロン
#                 (gene body − 同じ鎖の全エキソン) で数え足す
declare -gr PIC_DEFAULT_COUNT_MODE="exon"
declare -gr PIC_DEFAULT_OUTPUT_DIR=""
declare -gr PIC_DEFAULT_SAMPLE_SHEET=""
declare -gr PIC_DEFAULT_DEMUX_FASTQ_DIR=""
declare -gr PIC_DEFAULT_RAW_FASTQ_DIR=""

pic_default_run_name() {
  local chars='abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789'
  local result=""
  local i idx

  for i in {1..8}; do
    idx=$((RANDOM % ${#chars}))
    result+="${chars:idx:1}"
  done

  printf "%s\n" "$result"
}

# 役割:
#   pic を動かすときに使うディレクトリや参照先をまとめて設定する。
# 入力:
#   出力ディレクトリ、sample sheet、thread 数、各フラグ、
#   run 名、必要なら入力に使う demux 済み FASTQ ディレクトリ、
#   mapping の同時ジョブ数、featureCounts の数え方、解析の流れ (standard / legacy)。
# 出力:
#   グローバル変数を設定する。

init_config() {
  local output_dir="$1"
  local sample_sheet="$2"
  local threads="$3"
  local skip_demux="$4"
  local simulation_mode="$5"
  local run_name="$6"
  local requested_demux_fastq_dir="${7:-}"
  local raw_fastq_dir="${8:-}"
  local demux_layout="${9:-nested}"
  local filter_primer_reads="${10:-0}"
  local mapping_jobs="${11:-1}"
  local count_mode="${12:-$PIC_DEFAULT_COUNT_MODE}"
  local pipeline="${13:-$PIC_DEFAULT_PIPELINE}"

  declare -gr SKIP_DEMUX="$skip_demux"
  declare -gr SIMULATION_MODE="$simulation_mode"
  declare -gr PIPELINE="$pipeline"
  declare -gr FILTER_PRIMER_READS="$filter_primer_reads"
  declare -gr COUNT_MODE="$count_mode"
  declare -gr LIB_DIR="$(pic_resolve_lib_dir)"
  declare -gr PIC_GENOME_MAP_FILE="${LIB_DIR}/register/genome_map.tsv"

  declare -gr PIC_DIR="$PIC_ROOT"
  declare -gr OUTPUT_DIR="$output_dir"
  declare -gr RUN_NAME="$run_name"
  declare -gr BAM_DIR="$output_dir/bam"
  # umi_bam は bw 生成後は不要なので専用フォルダを作らず tmp 扱い (finalize で破棄)。
  # TMP_DIR とその下を指す変数 (UMI_BAM_DIR / FORMATTED_SAMPLE_SHEET /
  # JOB_QUEUE) は読み取り専用にしない。pic mapping --sample / --collect が
  # tmp/<sample>/ などに付け替える (use_sample_workspace)。
  declare -g UMI_BAM_DIR="$output_dir/tmp/umi_bam"
  declare -gr BIGWIG_DIR="$output_dir/bw"
  declare -g TMP_DIR="$output_dir/tmp"
  declare -gr COUNTS_DIR="$output_dir/counts"
  # --count-mode exon+intron のときだけ使う。エキソンだけ・イントロンだけで数えた UMI の表
  # (pic deseq2 が見つけると、それぞれでも DESeq2 を流して結果表に列を足す)。
  declare -gr COUNTS_EXON_DIR="$output_dir/counts_exon"
  declare -gr COUNTS_INTRON_DIR="$output_dir/counts_intron"
  declare -gr LOG_DIR="$output_dir/log"
  # 集計/中間テーブル (mapping_sum, deftable, aggregate_profile) の集約先。
  # root 直下の散らばりを避けるため summary/ にまとめる。
  declare -gr SUMMARY_DIR="$output_dir/summary"

  declare -gr SAMPLE_SHEET="$sample_sheet"
  declare -gr RAW_FASTQ_DIR="$raw_fastq_dir"
  declare -gr MAP_SUMMARY="${SUMMARY_DIR}/mapping_sum__${run_name}.tsv"
  declare -gr DEFTABLE_DIR="${SUMMARY_DIR}"
  declare -g FORMATTED_SAMPLE_SHEET="${TMP_DIR}/formatted_sample"
  declare -g JOB_QUEUE="${TMP_DIR}/job_queue"

  declare -gr MAP_SUMMARY_AWK="${PIC_DIR}/scripts/awk/mapping_sum.awk"
  declare -gr PREPARE_JOB_QUEUE_AWK="${PIC_DIR}/scripts/awk/map_prepare_job_queue.awk"
  declare -gr GENERATE_DEFTABLES_AWK="${PIC_DIR}/scripts/awk/summarize_generate_deftables.awk"
  declare -gr EXTRACT_SAMPLE_SHEET_GENOMES_AWK="${PIC_DIR}/scripts/awk/validate_extract_sample_sheet_genomes.awk"
  declare -gr PLOT_SIM_SCRIPT="${PIC_DIR}/scripts/r/pic_plot_sim.R"

  local resolved_demux_fastq_dir="${output_dir}/demux"
  if [[ "$demux_layout" = "flat" ]]; then
    resolved_demux_fastq_dir="$output_dir"
  fi
  if [[ "$SKIP_DEMUX" = 1 ]]; then
    # このモードでは、既に demux 済みの FASTQ ディレクトリを入力に使う。
    resolved_demux_fastq_dir="$requested_demux_fastq_dir"
  fi

  declare -gr DEMUX_FASTQ_DIR="$resolved_demux_fastq_dir"
  declare -gr TOTAL_READS="${DEMUX_FASTQ_DIR}/total_reads"
  declare -gr THREADS="$threads"
  declare -gr MAPPING_JOBS="$mapping_jobs"
}

init_prepare_config() {
  local genome_name="$1"
  local fasta_path="$2"
  local gtf_path="$3"
  local fasta_source="$4"
  local gtf_source="$5"
  local threads="$6"
  local pipeline="${7:-$PIC_DEFAULT_PIPELINE}"
  local star_sa_sparse="${8:-1}"
  local star_ram_gb="${9:-48}"

  declare -gr PIPELINE="$pipeline"
  declare -gr PREPARE_STAR_SA_SPARSE="$star_sa_sparse"
  declare -gr PREPARE_STAR_RAM_GB="$star_ram_gb"
  declare -gr LIB_DIR="$(pic_resolve_lib_dir)"
  declare -gr PIC_GENOME_MAP_FILE="${LIB_DIR}/register/genome_map.tsv"
  declare -gr PREPARE_GENOME="$genome_name"
  declare -gr PREPARE_FASTA="$fasta_path"
  declare -gr PREPARE_GTF="$gtf_path"
  declare -gr PREPARE_FASTA_SOURCE="$fasta_source"
  declare -gr PREPARE_GTF_SOURCE="$gtf_source"
  declare -gr PREPARE_THREADS="$threads"
}
