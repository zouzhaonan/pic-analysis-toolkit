#!/usr/bin/env bash

# 役割:
#   pic が使う genome ごとの参照ファイル登録を管理する。
# 入力:
#   genome 名と map TSV。
# 出力:
#   参照先 path の取得、登録一覧表示、map TSV 更新。

pic_genome_map_header() {
  printf "genome\tfasta_source\tgtf_source\n"
}

pic_effective_genome_map_file() {
  if [[ -n "${PIC_GENOME_MAP_FILE:-}" ]]; then
    printf "%s\n" "$PIC_GENOME_MAP_FILE"
  else
    printf "%s\n" "$(pic_resolve_lib_dir)/register/genome_map.tsv"
  fi
}

ensure_pic_genome_map_file() {
  local map_file
  local header_line
  local awk_dir
  awk_dir="${PIC_ROOT}/scripts/awk"
  map_file="$(pic_effective_genome_map_file)"
  mkdir -p "$(dirname "$map_file")"
  if [[ ! -f "$map_file" ]]; then
    pic_genome_map_header > "$map_file"
    return 0
  fi

  header_line="$(head -n 1 "$map_file" | tr -d '\r')"
  if [[ "$header_line" == *"\\t"* ]]; then
    awk -f "${awk_dir}/genome_map_fix_escaped_tabs.awk" \
      "$map_file" > "${map_file}.tmp"
    mv "${map_file}.tmp" "$map_file"
    header_line="$(head -n 1 "$map_file" | tr -d '\r')"
  fi

  if [[ "$header_line" != $'genome\tfasta_source\tgtf_source' ]]; then
    awk -f "${awk_dir}/genome_map_migrate_columns.awk" \
      "$map_file" > "${map_file}.tmp"
    mv "${map_file}.tmp" "$map_file"
  fi
}

read_pic_map_value() {
  local genome_name="$1"
  local column_name="$2"
  local map_file
  map_file="$(pic_effective_genome_map_file)"

  [[ -f "$map_file" ]] || return 0

  awk -F '\t' -v target="$genome_name" -v colname="$column_name" '
    BEGIN { gsub(/\r/, "", target) }
    NR == 1 {
      for (i = 1; i <= NF; i++) {
        if ($i == colname) {
          col = i
          break
        }
      }
      next
    }
    {
      g = $1
      gsub(/\r/, "", g)
    }
    col > 0 && g == target {
      v = $col
      gsub(/\r/, "", v)
      print v
      exit
    }
  ' "$map_file"
}

register_pic_genome_entry() {
  local genome_name="$1"
  local fasta_source="$2"
  local gtf_source="$3"
  local map_file
  local awk_dir
  awk_dir="${PIC_ROOT}/scripts/awk"
  map_file="$(pic_effective_genome_map_file)"

  ensure_pic_genome_map_file

  awk \
    -v genome="$genome_name" \
    -v fasta_src="$fasta_source" \
    -v gtf_src="$gtf_source" \
    -f "${awk_dir}/genome_map_upsert_entry.awk" \
    "$map_file" > "${map_file}.tmp"

  mv "${map_file}.tmp" "$map_file"
}

# STAR index の置き場。<PIC_LIB>/star_index/<genome>/ に STAR が作るファイル
# (Genome・SA・SAindex・genomeParameters.txt …) がそのまま入る (--genomeDir に渡すディレクトリ)。
# hisat2 の index (<PIC_LIB>/hisat2_index/<genome>/) とは別の場所なので、既存のライブラリは変わらない。
pic_get_star_index_dir() {
  local genome_name="$1"
  printf "%s\n" "$(pic_resolve_lib_dir)/star_index/${genome_name}"
}

# STAR index がそろっているか (作りかけは置かない。cmd_build_genome.sh が別名で作ってから置き換える)。
pic_star_index_ready() {
  local dir="$1" f
  for f in Genome SA SAindex genomeParameters.txt chrNameLength.txt; do
    [[ -s "${dir}/${f}" ]] || return 1
  done
}

pic_get_gtf_path() {
  local genome_name="$1"
  local mapped
  mapped="$(pic_resolve_lib_dir)/gtf/${genome_name}.gtf"
  if [[ -f "${mapped}.gz" ]]; then
    printf "%s\n" "${mapped}.gz"
    return 0
  fi
  printf "%s\n" "$mapped"
}

# --count-mode exon+intron で使うイントロンの SAF (featureCounts -F SAF)。
pic_get_intron_saf_path() {
  local genome_name="$1"
  printf "%s\n" "$(pic_resolve_lib_dir)/gtf/${genome_name}.introns.saf"
}

# GTF からイントロンの SAF を作る: 遺伝子ごとの gene body (gene 行。無ければその遺伝子の
# エキソンの端から端) から、同じ鎖のすべての遺伝子のエキソンを除いた区間。GeneID は gene_id。
# 一時ファイルに書いてから置き換えるので、同時に呼ばれても壊れたファイルは残らない。
# 使い方: pic_build_intron_saf <gtf (.gz 可)> <出力の SAF>
pic_build_intron_saf() {
  local gtf="$1" out="$2" work
  work="$(mktemp -d "${out}.work.XXXXXX")" || return 1
  if ! {
    gzip -cdf "$gtf" | awk -F'\t' -v OFS='\t' -v genes="${work}/genes.bed" -v exons="${work}/exons.bed" '
      $3 != "gene" && $3 != "exon" { next }
      {
        if (!match($9, /(^|;)[ ]*gene_id "[^"]*"/)) next
        g = substr($9, RSTART, RLENGTH); sub(/.*gene_id "/, "", g); sub(/"$/, "", g)
      }
      $3 == "gene" { print $1, $4 - 1, $5, g, ".", $7 > genes; has[g] = 1; next }
      {
        print $1, $4 - 1, $5, ".", ".", $7 > exons
        k = g SUBSEP $1 SUBSEP $7
        if (!(k in s) || $4 - 1 < s[k]) s[k] = $4 - 1
        if ($5 > e[k]) e[k] = $5
      }
      END {
        for (k in s) {
          split(k, p, SUBSEP)
          if (!(p[1] in has)) print p[2], s[k], e[k], p[1], ".", p[3] > genes
        }
      }' &&
      LC_ALL=C sort -k1,1 -k2,2n "${work}/genes.bed" >"${work}/genes.sorted.bed" &&
      LC_ALL=C sort -k1,1 -k2,2n "${work}/exons.bed" |
      bedtools merge -s -c 6 -o distinct -i - |
        awk -F'\t' -v OFS='\t' '{ print $1, $2, $3, ".", ".", $4 }' >"${work}/exons.merged.bed" &&
      bedtools subtract -s -a "${work}/genes.sorted.bed" -b "${work}/exons.merged.bed" |
      awk -F'\t' -v OFS='\t' 'BEGIN { print "GeneID", "Chr", "Start", "End", "Strand" }
        { print $4, $1, $2 + 1, $3, $6 }' >"${work}/introns.saf" &&
      mv "${work}/introns.saf" "${out}.tmp.$$" &&
      mv "${out}.tmp.$$" "$out"
  }; then
    rm -rf "$work"
    return 1
  fi
  rm -rf "$work"
}

# イントロンの SAF が無い (または GTF より古い) ときに作る。build-genome より前に入れた
# ゲノム (hg38・mm10 など) でも、初めて --count-mode exon+intron で数えるときにここで作られる。
pic_ensure_intron_saf() {
  local genome_name="$1" gtf saf
  gtf="$(pic_get_gtf_path "$genome_name")"
  saf="$(pic_get_intron_saf_path "$genome_name")"
  if [[ -s "$saf" && ! "$gtf" -nt "$saf" ]]; then
    return 0
  fi
  log_info "Building intron SAF for ${genome_name}: ${saf}"
  pic_build_intron_saf "$gtf" "$saf" || {
    handle_error "Failed to build intron SAF for ${genome_name}: ${saf}"
    return 1
  }
}

pic_get_chromsize_path() {
  local genome_name="$1"
  printf "%s\n" "$(pic_resolve_lib_dir)/chrom_size/${genome_name}.chrom.sizes"
}

pic_is_genome_registered() {
  local genome_name="$1"
  local map_file
  map_file="$(pic_effective_genome_map_file)"
  [[ -f "$map_file" ]] || return 1
  awk -F '\t' -v target="$genome_name" '
    BEGIN { gsub(/\r/, "", target) }
    NR>1 {
      g = $1
      gsub(/\r/, "", g)
      if (g == target) { found=1; exit }
    }
    END{exit(found?0:1)}
  ' "$map_file"
}

pic_validate_registered_genome() {
  local genome_name="$1"
  local star_dir gtf chrom
  local map_file
  map_file="$(pic_effective_genome_map_file)"

  gtf="$(pic_get_gtf_path "$genome_name")"
  chrom="$(pic_get_chromsize_path "$genome_name")"

  if ! pic_is_genome_registered "$genome_name"; then
    handle_error "Genome '${genome_name}' is not registered in ${map_file}."
    handle_error "Register it with: pic build-genome --genome ${genome_name} --fasta <path> --gtf <path>"
    return 1
  fi

  if [[ "${PIPELINE:-$PIC_DEFAULT_PIPELINE}" = "legacy" ]]; then
    legacy_validate_hisat2_index "$genome_name" || return 1
  else
    star_dir="$(pic_get_star_index_dir "$genome_name")"
    if ! pic_star_index_ready "$star_dir"; then
      handle_error "STAR index was not found for '${genome_name}': ${star_dir}"
      handle_error "Build it with: pic build-star-index --genome ${genome_name} [--fasta <path>]"
      return 1
    fi
  fi

  if [[ ! -f "$gtf" ]]; then
    handle_error "GTF was not found for '${genome_name}': ${gtf}"
    return 1
  fi

  if [[ ! -f "$chrom" ]]; then
    handle_error "chrom size file was not found for '${genome_name}': ${chrom}"
    return 1
  fi

  return 0
}

print_registered_pic_genomes() {
  local genomes
  local map_file
  map_file="$(pic_effective_genome_map_file)"
  echo "Registered pic genomes:"

  if [[ ! -f "$map_file" ]]; then
    echo "  (none)"
    return 0
  fi

  genomes="$(awk -F '\t' 'NR > 1 { g=$1; gsub(/\r/, "", g); if (g != "") print g }' "$map_file" | sort -u)"
  if [[ -z "$genomes" ]]; then
    echo "  (none)"
    return 0
  fi

  while IFS= read -r genome_name; do
    [[ -z "$genome_name" ]] && continue
    echo "  - ${genome_name}"
  done <<< "$genomes"
}
