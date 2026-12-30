#!/usr/bin/env bash

set_mapping_mode() {
  if [[ "$PIC_MAPPING_MODE" != "bulk" ]]; then
    handle_error "--sample, --collect and --resume cannot be combined."
    exit 1
  fi
  PIC_MAPPING_MODE="$1"
}

set_demux_mode() {
  if [[ "$PIC_DEMUX_MODE" != "all" ]]; then
    handle_error "--prefix and --collect cannot be combined."
    exit 1
  fi
  PIC_DEMUX_MODE="$1"
}

parse_pic_common_long_options() {
  local subcommand="${1:-}"
  shift || true

  local allow_run_name=0
  local allow_demux_fastq=0
  local allow_simulation=0
  local allow_mapping_options=0
  local allow_jobs=0
  local allow_sample_mode=0
  local allow_demux_mode=0

  case "$subcommand" in
  mapping)
    allow_jobs=1
    allow_sample_mode=1
    allow_run_name=1
    allow_demux_fastq=1
    allow_simulation=1
    allow_mapping_options=1
    ;;
  demux) allow_demux_mode=1 ;;
  esac

  PIC_WANT_HELP=0
  PIC_OUTPUT_DIR=""
  PIC_SAMPLE_SHEET=""
  PIC_THREADS="$PIC_DEFAULT_THREADS"
  PIC_MAPPING_JOBS="$PIC_DEFAULT_MAPPING_JOBS"
  PIC_SKIP_DEMUX="$PIC_DEFAULT_SKIP_DEMUX"
  PIC_SIMULATION_MODE="$PIC_DEFAULT_SIMULATION_MODE"
  PIC_PIPELINE="$PIC_DEFAULT_PIPELINE"
  legacy_hisat2_default_options
  PIC_FILTER_PRIMER_READS="$PIC_DEFAULT_FILTER_PRIMER_READS"
  PIC_COUNT_MODE="$PIC_DEFAULT_COUNT_MODE"
  PIC_DEMUX_FASTQ_DIR="$PIC_DEFAULT_DEMUX_FASTQ_DIR"
  PIC_RAW_FASTQ_DIR="$PIC_DEFAULT_RAW_FASTQ_DIR"
  PIC_DEMUX_LAYOUT=""
  PIC_RUN_NAME="$(pic_default_run_name)"
  # pic mapping の動き方。bulk = 従来の一括 (既定)。
  # sample = --sample <S> (1 サンプルだけ)、collect = --collect (集計だけ)、
  # resume = --resume (済んだサンプルを飛ばして一括)。
  PIC_MAPPING_MODE="bulk"
  PIC_MAPPING_SAMPLE=""
  # pic demux の動き方。all = 全 prefix を振り分けてまとめる (既定)。
  # prefix = --prefix <P> (1 つの prefix だけ part を書く)、collect = --collect (part をまとめる)。
  PIC_DEMUX_MODE="all"
  PIC_DEMUX_PREFIX=""

  case "$subcommand" in
  mapping) PIC_DEMUX_LAYOUT="nested" ;;
  demux) PIC_DEMUX_LAYOUT="flat" ;;
  esac

  while [[ $# -gt 0 ]]; do
    case "$1" in
    --out-dir)
      PIC_OUTPUT_DIR="${2:-}"
      shift 2
      ;;
    --sample-sheet)
      PIC_SAMPLE_SHEET="${2:-}"
      shift 2
      ;;
    --threads)
      PIC_THREADS="${2:-}"
      shift 2
      ;;
    --jobs)
      if [[ "$allow_jobs" != 1 ]]; then
        handle_error "--jobs is not supported for ${subcommand}."
        exit 1
      fi
      PIC_MAPPING_JOBS="${2:-}"
      shift 2
      ;;
    --demux-fastq-dir)
      if [[ "$allow_demux_fastq" != 1 ]]; then
        handle_error "--demux-fastq-dir is not supported for ${subcommand}."
        exit 1
      fi
      PIC_DEMUX_FASTQ_DIR="${2:-}"
      PIC_SKIP_DEMUX=1
      shift 2
      ;;
    --raw-fastq-dir)
      PIC_RAW_FASTQ_DIR="${2:-}"
      shift 2
      ;;
    --run-name)
      if [[ "$allow_run_name" != 1 ]]; then
        handle_error "--run-name is not supported for ${subcommand}."
        exit 1
      fi
      PIC_RUN_NAME="${2:-}"
      shift 2
      ;;
    --simulation)
      if [[ "$allow_simulation" != 1 ]]; then
        handle_error "--simulation is not supported for ${subcommand}."
        exit 1
      fi
      PIC_SIMULATION_MODE=1
      shift
      ;;
    --pipeline)
      if [[ "$allow_mapping_options" != 1 ]]; then
        handle_error "--pipeline is not supported for ${subcommand}."
        exit 1
      fi
      PIC_PIPELINE="${2:-}"
      validate_pipeline_name "$PIC_PIPELINE"
      shift 2
      ;;
    --hisat2-very-sensitive | --hisat2-score-min)   # legacy だけ (legacy_hisat2.sh)
      if [[ "$allow_mapping_options" != 1 ]]; then
        handle_error "$1 is not supported for ${subcommand}."
        exit 1
      fi
      legacy_hisat2_set_option "$1" "${2:-}"
      [[ "$1" = "--hisat2-score-min" ]] && shift
      shift
      ;;
    --count-mode)
      if [[ "$allow_mapping_options" != 1 ]]; then
        handle_error "--count-mode is not supported for ${subcommand}."
        exit 1
      fi
      PIC_COUNT_MODE="${2:-}"
      case "$PIC_COUNT_MODE" in
      exon | genebody | exon+intron) ;;
      *)
        handle_error "--count-mode must be exon, genebody or exon+intron: ${PIC_COUNT_MODE}"
        exit 1
        ;;
      esac
      shift 2
      ;;
    --barcode-first)
      # read1 が barcode(6) + UMI(6) 並びのライブラリ用。
      # 既定は PIC 標準の UMI(6) + barcode(6)。
      PIC_BARCODE_FIRST=1
      shift
      ;;
    --prefix)
      if [[ "$allow_demux_mode" != 1 ]]; then
        handle_error "$1 is not supported for ${subcommand}."
        exit 1
      fi
      PIC_DEMUX_PREFIX="${2:-}"
      if [[ -z "$PIC_DEMUX_PREFIX" ]]; then
        handle_error "--prefix requires a fastq_prefix (column 1 of the sample sheet)."
        exit 1
      fi
      set_demux_mode prefix
      shift 2
      ;;
    --collect)
      # demux では part をまとめる、mapping では集計だけをする。
      if [[ "$allow_demux_mode" = 1 ]]; then
        set_demux_mode collect
      elif [[ "$allow_sample_mode" = 1 ]]; then
        set_mapping_mode collect
      else
        handle_error "$1 is not supported for ${subcommand}."
        exit 1
      fi
      shift
      ;;
    --sample)
      if [[ "$allow_sample_mode" != 1 ]]; then
        handle_error "$1 is not supported for ${subcommand}."
        exit 1
      fi
      PIC_MAPPING_SAMPLE="${2:-}"
      if [[ -z "$PIC_MAPPING_SAMPLE" ]]; then
        handle_error "--sample requires a sample name."
        exit 1
      fi
      set_mapping_mode sample
      shift 2
      ;;
    --resume)
      if [[ "$allow_sample_mode" != 1 ]]; then
        handle_error "$1 is not supported for ${subcommand}."
        exit 1
      fi
      set_mapping_mode resume
      shift
      ;;
    --help)
      PIC_WANT_HELP=1
      return 0
      ;;
    *)
      handle_error "Unknown option: $1"
      exit 1
      ;;
    esac
  done

  legacy_hisat2_finish_options "$PIC_PIPELINE"

  if [[ "$PIC_MAPPING_MODE" != "bulk" ]]; then
    validate_sample_mode_arguments \
      "$PIC_MAPPING_MODE" "$PIC_SKIP_DEMUX" "$PIC_SIMULATION_MODE" "$PIC_MAPPING_SAMPLE"
  fi

  validate_common_arguments \
    "$PIC_THREADS" \
    "$PIC_OUTPUT_DIR" \
    "$PIC_SAMPLE_SHEET" \
    "$PIC_SKIP_DEMUX" \
    "$PIC_DEMUX_FASTQ_DIR" \
    "$PIC_RUN_NAME" \
    "$PIC_RAW_FASTQ_DIR" \
    "$PIC_MAPPING_JOBS"

  init_config \
    "$PIC_OUTPUT_DIR" \
    "$PIC_SAMPLE_SHEET" \
    "$PIC_THREADS" \
    "$PIC_SKIP_DEMUX" \
    "$PIC_SIMULATION_MODE" \
    "$PIC_RUN_NAME" \
    "$PIC_DEMUX_FASTQ_DIR" \
    "$PIC_RAW_FASTQ_DIR" \
    "$PIC_DEMUX_LAYOUT" \
    "$PIC_FILTER_PRIMER_READS" \
    "$PIC_MAPPING_JOBS" \
    "$PIC_COUNT_MODE" \
    "$PIC_PIPELINE"
}

run_primary_family_subcommand() {
  local subcommand="$1"
  shift || true

  if [[ $# -eq 0 ]]; then
    show_help_for_subcommand "$subcommand"
    return 0
  fi

  parse_pic_common_long_options "$subcommand" "$@"
  if [[ "$PIC_WANT_HELP" = 1 ]]; then
    show_help_for_subcommand "$subcommand"
    return 0
  fi

  case "$subcommand" in
  mapping)
    case "$PIC_MAPPING_MODE" in
    sample) run_sample_mapping_command "$PIC_MAPPING_SAMPLE" ;;
    collect) run_collect_mapping_command ;;
    resume) run_resume_mapping_command ;;
    *) run_primary_command ;;
    esac
    ;;
  demux) run_demux_command ;;
  *)
    handle_error "Unsupported subcommand: ${subcommand}"
    exit 1
    ;;
  esac
}

run_build_genome_subcommand() {
  if [[ $# -eq 0 ]]; then
    show_help_for_subcommand build-genome
    return 0
  fi

  local genome_name=""
  local fasta_path=""
  local gtf_path=""
  local fasta_source="unspecified"
  local gtf_source="unspecified"
  local threads="$PIC_DEFAULT_THREADS"
  local pipeline="$PIC_DEFAULT_PIPELINE" star_sa_sparse=1 star_ram_gb=48

  while [[ $# -gt 0 ]]; do
    case "$1" in
    --genome)
      genome_name="${2:-}"
      shift 2
      ;;
    --fasta)
      fasta_path="${2:-}"
      shift 2
      ;;
    --gtf)
      gtf_path="${2:-}"
      shift 2
      ;;
    --fasta-source)
      fasta_source="${2:-}"
      shift 2
      ;;
    --gtf-source)
      gtf_source="${2:-}"
      shift 2
      ;;
    --threads)
      threads="${2:-}"
      shift 2
      ;;
    --pipeline)
      pipeline="${2:-}"
      validate_pipeline_name "$pipeline"
      shift 2
      ;;
    --star-sa-sparse)
      star_sa_sparse="${2:-}"
      shift 2
      ;;
    --star-ram-gb)
      star_ram_gb="${2:-}"
      shift 2
      ;;
    --help)
      show_help_for_subcommand build-genome
      return 0
      ;;
    *)
      handle_error "Unknown option: $1"
      exit 1
      ;;
    esac
  done

  if [[ -z "$genome_name" || -z "$fasta_path" || -z "$gtf_path" ]]; then
    handle_error "build-genome requires --genome, --fasta and --gtf."
    exit 1
  fi
  if [[ ! -f "$fasta_path" ]]; then
    handle_error "FASTA not found: ${fasta_path}"
    exit 1
  fi
  if [[ ! -f "$gtf_path" ]]; then
    handle_error "GTF not found: ${gtf_path}"
    exit 1
  fi

  validate_star_index_options "$threads" "$star_sa_sparse" "$star_ram_gb"

  init_prepare_config \
    "$genome_name" \
    "$(resolve_existing_path "$fasta_path")" \
    "$(resolve_existing_path "$gtf_path")" \
    "$fasta_source" \
    "$gtf_source" \
    "$threads" \
    "$pipeline" \
    "$star_sa_sparse" \
    "$star_ram_gb"

  debug_log "STEP=run_build_genome_subcommand"
  debug_kv "arg.genome" "$genome_name"
  debug_kv "input.fasta" "$fasta_path"
  debug_kv "input.gtf" "$gtf_path"
  debug_kv "arg.fasta_source" "$fasta_source"
  debug_kv "arg.gtf_source" "$gtf_source"
  debug_kv "arg.threads" "$threads"

  run_build_genome_command
}

# 登録済みのゲノムに STAR index だけを足す (GTF・chrom.sizes・hisat2 の index には触らない)。
run_build_star_index_subcommand() {
  if [[ $# -eq 0 ]]; then
    show_help_for_subcommand build-star-index
    return 0
  fi

  local genome_name="" fasta_path=""
  local threads="$PIC_DEFAULT_THREADS" star_sa_sparse=1 star_ram_gb=48

  while [[ $# -gt 0 ]]; do
    case "$1" in
    --genome)
      genome_name="${2:-}"
      shift 2
      ;;
    --fasta)
      fasta_path="${2:-}"
      shift 2
      ;;
    --threads)
      threads="${2:-}"
      shift 2
      ;;
    --star-sa-sparse)
      star_sa_sparse="${2:-}"
      shift 2
      ;;
    --star-ram-gb)
      star_ram_gb="${2:-}"
      shift 2
      ;;
    --help)
      show_help_for_subcommand build-star-index
      return 0
      ;;
    *)
      handle_error "Unknown option: $1"
      exit 1
      ;;
    esac
  done

  if [[ -z "$genome_name" ]]; then
    handle_error "build-star-index requires --genome."
    exit 1
  fi
  if [[ -n "$fasta_path" && ! -f "$fasta_path" ]]; then
    handle_error "FASTA not found: ${fasta_path}"
    exit 1
  fi
  validate_star_index_options "$threads" "$star_sa_sparse" "$star_ram_gb"

  init_prepare_config "$genome_name" "$fasta_path" "$(pic_get_gtf_path "$genome_name")" "" "" \
    "$threads" standard "$star_sa_sparse" "$star_ram_gb"
  run_build_star_index_command
}
