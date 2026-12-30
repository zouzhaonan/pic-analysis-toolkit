#!/usr/bin/env bash

# 役割:
#   build-genome サブコマンド本体。FASTA と GTF から STAR index を作り、
#   genome 参照情報を register する。--pipeline legacy のときは STAR の代わりに HISAT2 index を作る。
#   build-star-index は、登録済みのゲノムに STAR index だけを足す。
# 入力:
#   genome 名、fasta/gtf の path と source 情報。
# 出力:
#   star_index/<genome>/、GTF の写しとイントロンの SAF (--count-mode exon+intron 用)、
#   register/genome_map.tsv。

# 既にある STAR index は上書きしない。
refuse_existing_star_index() {
  local dir
  dir="$(pic_get_star_index_dir "$1")"
  if [[ -e "$dir" ]]; then
    handle_error "STAR index already exists and is not overwritten: ${dir}"
    handle_error "Remove it first, or use another --genome name."
    exit 1
  fi
}

# STAR index を作る。<dir>.building.<pid>/ に作り、終わってから <dir>/ に改名する (作りかけを残さない)。
#   --genomeSAindexNbases・--genomeChrBinNbits は STAR の手引きの式で決める
#     (min(14, log2(長さ)/2 - 1)、min(18, log2(長さ / 配列の数)))。ヒト・マウスでは STAR の既定と同じ 14・18。
#   --sjdbOverhang 80 = Read2 の長さ (81) - 1。
# 使い方: pic_build_star_index <genome> <fasta> <gtf (.gz 可)>
pic_build_star_index() {
  local genome_name="$1" fasta_path="$2" gtf_path="$3"
  local dir work nbases binbits gtf_plain
  dir="$(pic_get_star_index_dir "$genome_name")"
  work="${dir}.building.$$"
  mkdir -p "$work"

  gtf_plain="$gtf_path"
  if [[ "$gtf_path" == *.gz ]]; then
    gtf_plain="${work}/annotation.gtf"
    gzip -cd "$gtf_path" >"$gtf_plain"
  fi
  read -r nbases binbits < <(awk '
    /^>/ { n++; next } { len += length($0) }
    END {
      a = int(log(len) / log(2) / 2 - 1); if (a > 14) a = 14; if (a < 1) a = 1
      b = int(log(len / n) / log(2)); if (b > 18) b = 18; if (b < 7) b = 7
      print a, b
    }' "$fasta_path")

  log_info "Building STAR index for ${genome_name}: ${dir}"
  if ! STAR --runMode genomeGenerate --runThreadN "$PREPARE_THREADS" --genomeDir "$work" \
    --genomeFastaFiles "$fasta_path" --sjdbGTFfile "$gtf_plain" --sjdbOverhang 80 \
    --genomeSAindexNbases "$nbases" --genomeChrBinNbits "$binbits" \
    --genomeSAsparseD "$PREPARE_STAR_SA_SPARSE" \
    --limitGenomeGenerateRAM "$((PREPARE_STAR_RAM_GB * 1000000000))" \
    --outTmpDir "${work}/_STARtmp" --outFileNamePrefix "${work}/" >&2 ||
    ! pic_star_index_ready "$work"; then
    handle_error "Failed to build the STAR index for ${genome_name}."
    rm -rf "$work"
    return 1
  fi
  if [[ "$gtf_plain" != "$gtf_path" ]]; then rm -f "$gtf_plain"; fi
  mv "$work" "$dir"
}

run_build_star_index_command() {
  local genome_name="$PREPARE_GENOME" fasta_path="$PREPARE_FASTA" extracted=""

  if ! pic_is_genome_registered "$genome_name" || [[ ! -f "$PREPARE_GTF" ]]; then
    handle_error "Genome '${genome_name}' is not registered. Use pic build-genome."
    exit 1
  fi
  refuse_existing_star_index "$genome_name"
  mkdir -p "${LIB_DIR}/star_index"
  if [[ -z "$fasta_path" ]]; then
    extracted="${LIB_DIR}/star_index/${genome_name}.fa.tmp.$$"
    fasta_path="$extracted"
    legacy_fasta_from_hisat2_index "$genome_name" "$fasta_path" || {
      handle_error "Pass the genome FASTA with --fasta."
      rm -f "$extracted"
      exit 1
    }
  fi
  local status=0
  pic_build_star_index "$genome_name" "$fasta_path" "$PREPARE_GTF" || status=1
  if [[ -n "$extracted" ]]; then rm -f "$extracted"; fi
  [[ "$status" = 0 ]] || exit 1
  log_info "STAR index is ready: $(pic_get_star_index_dir "$genome_name")"
}

run_build_genome_command() {
  local genome_name="$PREPARE_GENOME"
  local fasta_path="$PREPARE_FASTA"
  local gtf_path="$PREPARE_GTF"
  local fasta_source="$PREPARE_FASTA_SOURCE"
  local gtf_source="$PREPARE_GTF_SOURCE"
  local prepare_threads="$PREPARE_THREADS"
  local gtf_copy_path chromsize_copy_path

  # 何も書く前に確かめる
  [[ "$PIPELINE" = "legacy" ]] || refuse_existing_star_index "$genome_name"

  ensure_pic_genome_map_file

  gtf_copy_path="${LIB_DIR}/gtf/${genome_name}.gtf"
  if [[ "$gtf_path" == *.gz ]]; then
    gtf_copy_path="${gtf_copy_path}.gz"
  fi
  chromsize_copy_path="${LIB_DIR}/chrom_size/${genome_name}.chrom.sizes"

  mkdir -p "$(dirname "$gtf_copy_path")" "$(dirname "$chromsize_copy_path")"

  if [[ "$PIPELINE" = "legacy" ]]; then
    legacy_build_hisat2_index "$genome_name" "$fasta_path" "$prepare_threads"
  else
    pic_build_star_index "$genome_name" "$fasta_path" "$gtf_path"
  fi

  log_info "Copying GTF to ${gtf_copy_path}"
  cp -f "$gtf_path" "$gtf_copy_path"
  log_info "Building intron SAF: $(pic_get_intron_saf_path "$genome_name")"
  pic_build_intron_saf "$gtf_copy_path" "$(pic_get_intron_saf_path "$genome_name")"
  log_info "Generating chrom.sizes with faSize: ${chromsize_copy_path}"
  faSize -detailed -tab "$fasta_path" > "$chromsize_copy_path"

  register_pic_genome_entry \
    "$genome_name" \
    "$fasta_source" \
    "$gtf_source"

  log_info "Registered genome '${genome_name}' in ${PIC_GENOME_MAP_FILE}"
}
