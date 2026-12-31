#!/usr/bin/env bash

# mapping workflow:
# sample sheet formatting -> optional demux -> mapping/count -> UMI count -> summary -> bigwig

format_sample_sheet() {
  debug_log "STEP=format_sample_sheet"
  debug_kv "input.sample_sheet" "$SAMPLE_SHEET"
  debug_kv "output.formatted_sample_sheet" "$FORMATTED_SAMPLE_SHEET"
  {
    printf "%s\t%s\t%s\t%s\t%s\n" "fastq_prefix" "genome" "barcode" "sample" "group"
    # group の後ろの追加の列 (donor など。deftable に写して pic deseq2 --covariate で使う) は
    # mapping では使わない。job_queue は 6 列目に読みの数を足すので、ここで 5 列にそろえる。
    tr -d "\015" <"$SAMPLE_SHEET" | awk -F"\t" -v OFS="\t" 'NR==1{
      if (tolower($1)=="fastq_prefix" && tolower($2)=="genome" && tolower($3)=="barcode" && tolower($4)=="sample" && tolower($5)=="group") next
    } { if (NF > 5) print $1, $2, $3, $4, $5; else print }'
  } >"$FORMATTED_SAMPLE_SHEET"
  debug_kv "result.rows" "$(($(wc -l <"$FORMATTED_SAMPLE_SHEET") - 1))"
}

demux_fastq_path() {
  local sample_name="$1"

  if [[ "$SIMULATION_MODE" = 1 ]]; then
    printf "%s/%s_all.fastq.gz\n" "$DEMUX_FASTQ_DIR" "$sample_name"
    return 0
  fi

  printf "%s/%s.fastq.gz\n" "$DEMUX_FASTQ_DIR" "$sample_name"
}

mapping_output_stem() {
  local sample_name="$1"
  local read_limit="$2"

  if [[ "$SIMULATION_MODE" = 1 ]]; then
    printf "%s_%s\n" "$sample_name" "$read_limit"
    return 0
  fi

  printf "%s\n" "$sample_name"
}

prepare_job_queue() {
  debug_log "STEP=prepare_job_queue"
  debug_kv "input.formatted_sample_sheet" "$FORMATTED_SAMPLE_SHEET"
  debug_kv "input.total_reads" "$TOTAL_READS"
  debug_kv "input.awk" "$PREPARE_JOB_QUEUE_AWK"
  debug_kv "output.job_queue" "$JOB_QUEUE"
  awk -F"\t" -v OFS="\t" -v sim_mode="$SIMULATION_MODE" \
    -v total_reads="$TOTAL_READS" -f "$PREPARE_JOB_QUEUE_AWK" \
    "$FORMATTED_SAMPLE_SHEET" >"$JOB_QUEUE"
  debug_kv "result.job_rows" "$(wc -l <"$JOB_QUEUE")"
}

read_mapping_job() {
  local job_id="$1"
  sed -n "${job_id}p" "$JOB_QUEUE" | cut -f2,4,6
}

build_mapping_paths() {
  local sample_name="$1"
  local read_limit="$2"
  local output_stem

  output_stem="$(mapping_output_stem "$sample_name" "$read_limit")"
  # scratch (fastq/bam/feature.tsv 等) は tmp/、診断ログは log/ に分離する。
  MAPPING_JOB_PREFIX="${TMP_DIR}/${output_stem}"
  MAPPING_JOB_LOG="${LOG_DIR}/${output_stem}.mapping_tools.log"
  MAPPING_JOB_SUMMARY="${LOG_DIR}/${output_stem}.mapping.log"
  MAPPING_JOB_FC_SUMMARY="${LOG_DIR}/${output_stem}.feature.tsv.summary"
  # --count-mode exon+intron の 2 段目 (イントロン) の summary
  MAPPING_JOB_FC_INTRON_SUMMARY="${LOG_DIR}/${output_stem}.intron.feature.tsv.summary"
  OUTPUT_BAM="${BAM_DIR}/${output_stem}.bam"
  INPUT_FASTQ="$(demux_fastq_path "$sample_name")"
}

reset_mapping_job_log() {
  : >"$MAPPING_JOB_LOG"
}

show_mapping_job_log_tail() {
  local sample_name="$1"
  local read_limit="$2"

  handle_error "Mapping failed for ${sample_name} (read count: ${read_limit})."
  handle_error "See log: ${MAPPING_JOB_LOG}"
  tail -n 20 "$MAPPING_JOB_LOG" >&2
}

prepare_mapping_input_fastq() {
  local read_limit="$1"

  if [[ "$read_limit" != "all" ]]; then
    seqkit head -n "$read_limit" "$INPUT_FASTQ" -o "${MAPPING_JOB_PREFIX}.fastq.gz"
    INPUT_FASTQ="${MAPPING_JOB_PREFIX}.fastq.gz"
  fi
}

# サンプルの barcode (カンマ連結)。複数 barcode を 1 サンプルに合算する場合は
# sample_sheet に同名の行が複数あるので、その全 barcode を集める。
sample_barcodes() {
  local sample_name="$1"
  awk -F'\t' -v s="$sample_name" 'NR>1 && $4==s && !seen[$3]++ {printf "%s%s", (n++ ? "," : ""), $3}' "$FORMATTED_SAMPLE_SHEET"
}

# RT プライマー由来リードを除去する。
#
# RT プライマーは [Read1部位][UMI 6][バーコード 6][tt][dT 22][V] という構造で、
# プライマーダイマー等が R2 として読まれると
#   [UMI 6][自分のバーコード][polyT...]
# という配列になる。中身がほぼ polyT なのでゲノムの A/T リッチ座位に貼りつき、
# 同一バーコードのリードが同一座位に集中するため、バーコード特異的な偽遺伝子を生む。
# 3' アダプタの trim では捕捉できないので、ここで明示的に落とす。
# 実測では全リードの約 1% がこれに該当する。
filter_primer_derived_reads() {
  local sample_name="$1"
  local barcode filtered

  [[ "${FILTER_PRIMER_READS:-0}" = 1 ]] || return 0
  barcode="$(sample_barcodes "$sample_name")"
  if [[ -z "$barcode" ]]; then
    printf "[WARN] barcode not found for %s; skip primer-read filter\n" "$sample_name" >>"$MAPPING_JOB_LOG"
    return 0
  fi

  # trim_galore (legacy) は入力ファイル名から出力名 (<base>_trimmed.fq.gz) を決めるため、
  # フィルタ後のファイルは ${MAPPING_JOB_PREFIX}.fastq.gz に揃える必要がある。
  # 入力が既に同じパス (simulation の subsample 済み) の場合に備えて一時ファイル経由で置き換える。
  filtered="${MAPPING_JOB_PREFIX}.fastq.gz"
  # 注: awk の変数名に log は使えない (GNU awk の組み込み関数と衝突する)。
  #     集計値は stderr に出し、bash 側でログへ追記する。
  # 判定パターンは各リード自身の barcode (read 名末尾の _<barcode>_<umi>) から作る。
  # 合算サンプルでも、barcode 別に処理した場合と同じリードだけが落ちる。
  # read 名から barcode が取れない / sample の barcode でない場合は全 barcode で判定する。
  gzip -cd "$INPUT_FASTQ" |
    awk -v bcs="$barcode" '
      BEGIN { nb = split(bcs, bl, ","); for (i = 1; i <= nb; i++) ok[bl[i]] = 1 }
      { h = $0; getline s; getline p; getline q
        total++
        split(h, hf, " "); nt = split(hf[1], tk, "_")
        rb = nt >= 3 ? tk[nt - 1] : ""
        hit = 0
        if (rb in ok) hit = index(s, rb "TTTTTTTT") > 0
        else for (i = 1; i <= nb && !hit; i++) hit = index(s, bl[i] "TTTTTTTT") > 0
        if (hit) { removed++; next }
        print h; print s; print p; print q }
      END { printf("[INFO] primer-derived reads removed: %d / %d (%.2f%%)\n",
                   removed, total, total ? 100 * removed / total : 0) > "/dev/stderr" }
    ' 2>>"$MAPPING_JOB_LOG" | pigz -p "$THREADS" >"${filtered}.tmp"
  mv "${filtered}.tmp" "$filtered"

  INPUT_FASTQ="$filtered"
}

# trim。標準は cutadapt。出力は ${MAPPING_JOB_PREFIX}_trimmed.fq.gz。
run_trim_reads() {
  if [[ "$PIPELINE" = "legacy" ]]; then
    legacy_trim_reads
  else
    run_cutadapt "$@"
  fi
}

# アダプタ・poly(A) と、短い cDNA の後ろに残る「poly(A) + その検体の barcode の逆相補」を切る。
# --poly-a は末尾の A しか切らないので、poly(A) の後ろに barcode と UMI が続く読みは
# -a A12<barcode の逆相補> で切る。複数 barcode を合算したサンプルでは barcode ごとに 1 つ渡す。
run_cutadapt() {
  local sample_name="$1"
  local barcode adapters=()

  while IFS= read -r barcode; do
    [[ -n "$barcode" ]] || continue
    adapters+=(-a "AAAAAAAAAAAA$(printf "%s" "$barcode" | rev | tr ACGT TGCA)")
  done < <(sample_barcodes "$sample_name" | tr ',' '\n'; echo)

  cutadapt -j "$THREADS" --nextseq-trim=20 -a "$PIC_TRIM_ADAPTER" "${adapters[@]}" --poly-a -m 20 \
    -o "${MAPPING_JOB_PREFIX}_trimmed.fq.gz" "$INPUT_FASTQ" >>"$MAPPING_JOB_LOG" 2>&1
}

cleanup_subsampled_fastq() {
  local read_limit="$1"

  if [[ "$read_limit" != "all" ]]; then
    rm -f "$INPUT_FASTQ"
  fi
}

# 使ったツールの版 (key は version__<ツール>)。レポートの Tools に出す。
write_tool_versions() {
  printf "version__cutadapt\t%s\n" "$(cutadapt --version 2>/dev/null || true)"
  printf "version__star\t%s\n" "$(STAR --version 2>/dev/null || true)"
  printf "version__samtools\t%s\n" "$(samtools --version 2>/dev/null | awk 'NR == 1 { print $2 }' || true)"
  printf "version__featurecounts\t%s\n" "$(featureCounts -v 2>&1 | awk '$1 == "featureCounts" { sub(/^v/, "", $2); print $2 }' || true)"
  printf "version__umi_tools\t%s\n" "$(umi_tools --version 2>/dev/null | awk '{ print $NF }' || true)"
}

# 実行時パラメータを summary/analysis_params.tsv に key<TAB>value で記録する。
# HTML レポートがこれを読み、Materials & Methods に実際のコマンドを表示する。
write_analysis_params() {
  local f="${SUMMARY_DIR}/analysis_params.tsv"
  {
    printf "key\tvalue\n"
    if [[ "$PIPELINE" = "legacy" ]]; then
      legacy_write_analysis_params
    else
      printf "pipeline\t%s\n" "$PIPELINE"
      printf "filter_primer_reads\t%s\n" "${FILTER_PRIMER_READS:-0}"
      printf "trim_adapter\t%s\n" "$PIC_TRIM_ADAPTER"
      printf "umi_args\t%s\n" "${PIC_UMI_ARGS[*]}"
      printf "star_args\t%s\n" "${PIC_STAR_ARGS[*]}"
      write_tool_versions
    fi
    printf "featurecounts_strand\t%s\n" "1"
    printf "count_mode\t%s\n" "${COUNT_MODE:-exon}"
    # 大きな染色体で CSI にしたときだけ書く (BAI の通常のゲノムではこの行は無く、従来と同じ)。
    if compgen -G "${BAM_DIR}/*.bam.csi" >/dev/null; then
      printf "bam_index\t%s\n" "csi"
    fi
  } >"$f"
}

# 整列。標準は STAR。出力は ${MAPPING_JOB_PREFIX}.bam (位置で並べ替え済み) と log/<stem>.mapping.log。
run_alignment() {
  if [[ "$PIPELINE" = "legacy" ]]; then
    legacy_align_reads "$@"
  else
    run_star_alignment "$@"
  fi
}

# STAR の BAM は一意の読みの MAPQ が 255、NH が当たった場所の数。多重の読みは場所ごとに 1 行書かれ、
# featureCounts が NH を見て捨てる (-M を付けない)。XS は付かない (--outSAMattributes に入れない) ので、
# featureCounts -R BAM が足す XS:Z とぶつからない。
# Log.final.out を log/<stem>.mapping.log に置く (mapping_sum.awk が読む)。
run_star_alignment() {
  local genome_name="$1"
  local star_prefix="${MAPPING_JOB_PREFIX}.star."

  # 前に止まった STAR の一時ディレクトリが残っていると STAR は始まらない。
  safe_rm_rf "${star_prefix}_STARtmp"
  {
    STAR --runThreadN "$THREADS" \
      --genomeDir "$(pic_get_star_index_dir "$genome_name")" \
      --readFilesIn "${MAPPING_JOB_PREFIX}_trimmed.fq.gz" --readFilesCommand gzip -dc \
      "${PIC_STAR_ARGS[@]}" \
      --outSAMtype BAM Unsorted --outStd BAM_Unsorted \
      --outFileNamePrefix "$star_prefix" |
      samtools sort -@ "$THREADS" -o "${MAPPING_JOB_PREFIX}.bam" -
  } >>"$MAPPING_JOB_LOG" 2>&1 || {
    [[ ! -f "${star_prefix}Log.out" ]] || tail -n 20 "${star_prefix}Log.out" >>"$MAPPING_JOB_LOG"
    return 1
  }
  mv "${star_prefix}Log.final.out" "$MAPPING_JOB_SUMMARY"
}

run_feature_counts() {
  local genome_name="$1"
  local gtf_path
  local fc_args=()

  gtf_path="$(pic_get_gtf_path "$genome_name")"
  # genebody: GTF の gene 行 (遺伝子の全長) に重なる読みを数える。
  if [[ "${COUNT_MODE:-exon}" = "genebody" ]]; then
    fc_args+=(-t gene)
  fi

  # featureCounts は summary を -o の隣 (tmp/) に書くため、生成後に log/ へ移す
  # (count 本体 .feature.tsv は scratch なので tmp/ のまま cleanup で破棄)。
  featureCounts -T "$THREADS" -s1 "${fc_args[@]}" -a "$gtf_path" \
    -o "${MAPPING_JOB_PREFIX}.feature.tsv" -R BAM "${MAPPING_JOB_PREFIX}.bam" \
    >>"$MAPPING_JOB_LOG" 2>&1 || return 1
  mv "${MAPPING_JOB_PREFIX}.feature.tsv.summary" "${MAPPING_JOB_FC_SUMMARY}"
  MAPPING_JOB_COUNTED_BAM="${MAPPING_JOB_PREFIX}.bam.featureCounts.bam"

  if [[ "${COUNT_MODE:-exon}" = "exon+intron" ]]; then
    run_intron_feature_counts "$genome_name" || return 1
  fi
}

# exon+intron の 2 段目。どのエキソンにも重ならなかった読み (Unassigned_NoFeatures) だけを、
# タグを外してイントロンの SAF で数える。1 段目のほかの読みと合わせて 1 つの BAM にする
# (umi_tools は遺伝子 (XT) ごとに UMI をまとめるので、同じ分子のエキソンとイントロンの読みは 1 つに数えられる)。
# あわせて、エキソンだけ・イントロンだけの UMI の表も作る (counts_exon/・counts_intron/)。
run_intron_feature_counts() {
  local genome_name="$1"
  local saf stem p="$MAPPING_JOB_PREFIX"

  saf="$(pic_get_intron_saf_path "$genome_name")"
  pic_ensure_intron_saf "$genome_name" >>"$MAPPING_JOB_LOG" 2>&1 || return 1
  stem="$(basename "$p")"

  {
    # 2 段目へ渡す読みと、それ以外 (1 段目の結果のまま残す読み) に分ける
    # (-U で 1 回に分けると、その出力が圧縮されない BAM になり tmp を大きく使う)。
    samtools view -@ "$THREADS" -u -d XS:Unassigned_NoFeatures "${p}.bam.featureCounts.bam" |
      samtools view -@ "$THREADS" -b -x XS -x XN -x XT -o "${p}.nofeature.bam" - &&
      samtools view -@ "$THREADS" -b -e '[XS] != "Unassigned_NoFeatures"' \
        -o "${p}.exon.bam" "${p}.bam.featureCounts.bam" &&
      featureCounts -T "$THREADS" -s1 -F SAF -a "$saf" \
        -o "${p}.intron.feature.tsv" -R BAM "${p}.nofeature.bam" &&
      mv "${p}.intron.feature.tsv.summary" "$MAPPING_JOB_FC_INTRON_SUMMARY" &&
      samtools cat -o "${p}.counted.bam" "${p}.exon.bam" "${p}.nofeature.bam.featureCounts.bam"
  } >>"$MAPPING_JOB_LOG" 2>&1 || return 1
  MAPPING_JOB_COUNTED_BAM="${p}.counted.bam"

  # エキソンだけ (1 段目の Assigned)・イントロンだけ (2 段目の Assigned) の UMI の表
  mkdir -p "$COUNTS_EXON_DIR" "$COUNTS_INTRON_DIR"
  count_assigned_part "${p}.exon.bam" "${p}.part_exon.bam" "${COUNTS_EXON_DIR}/${stem}.txt" || return 1
  count_assigned_part "${p}.nofeature.bam.featureCounts.bam" "${p}.part_intron.bam" \
    "${COUNTS_INTRON_DIR}/${stem}.txt" || return 1
}

# BAM のうち Assigned の読みだけを並べ替えて umi_tools count (pic の数え方と同じ引数) にかける。
count_assigned_part() {
  local in_bam="$1" tmp_bam="$2" out_table="$3"
  {
    samtools view -@ "$THREADS" -u -d XS:Assigned "$in_bam" |
      samtools sort -@ "$THREADS" -o "$tmp_bam" - &&
      index_bam "$tmp_bam"
  } >>"$MAPPING_JOB_LOG" 2>&1 || return 1
  run_umi_count_for_bam "$tmp_bam" "$out_table" && [[ -s "$out_table" ]]
}

# BAM の索引を作る。BAI は 2^29 (536,870,912) bp より先の位置を持てないので、
# 参照配列 (@SQ LN) にそれ以上長いものがある BAM (例: Pleurodeles waltl aPleWal1 の
# 1 Gb を超える染色体) だけ CSI (samtools index -c, <bam>.csi) にする。
# それ以外 (mouse・human など) は従来どおり BAI (<bam>.bai) で、出力は変わらない。
# 読む側 (umi_tools / pysam・samtools) は .bai と .csi のどちらも自動で探す。
# 使い方: index_bam <bam> [samtools index に足す引数 ...]
BAI_MAX_REF_LEN=536870912

bam_max_ref_len() {
  samtools view -H "$1" | awk -F'\t' '$1 == "@SQ" {
    for (i = 2; i <= NF; i++) if ($i ~ /^LN:/) { l = substr($i, 4) + 0; if (l > m) m = l }
  } END { printf "%.0f\n", m + 0 }'
}

bam_needs_csi() {
  local max_len
  max_len="$(bam_max_ref_len "$1")" || return 1
  [[ -n "$max_len" ]] && (( max_len >= BAI_MAX_REF_LEN ))
}

index_bam() {
  local bam="$1"
  shift
  if bam_needs_csi "$bam"; then
    rm -f "${bam}.bai"
    samtools index -c "$@" "$bam"
  else
    rm -f "${bam}.csi"
    samtools index "$@" "$bam"
  fi
}

finalize_mapping_bam() {
  samtools sort -@ "$THREADS" -o "$OUTPUT_BAM" \
    "${MAPPING_JOB_COUNTED_BAM:-${MAPPING_JOB_PREFIX}.bam.featureCounts.bam}" >>"$MAPPING_JOB_LOG" 2>&1
  index_bam "$OUTPUT_BAM" -@ "$THREADS" >>"$MAPPING_JOB_LOG" 2>&1
}

cleanup_mapping_job_files() {
  rm -f "${MAPPING_JOB_PREFIX}".star.{Log.out,Log.progress.out,Log.std.out,SJ.out.tab}
  rm -f "${MAPPING_JOB_PREFIX}"{.fastq.gz,.fastq.gz.tmp,_trimmed.fq.gz,.bam.featureCounts.bam,.bam,.feature.tsv}
  # exon+intron の 2 段目の中間物
  rm -f "${MAPPING_JOB_PREFIX}"{.exon.bam,.nofeature.bam,.nofeature.bam.featureCounts.bam,.counted.bam,.intron.feature.tsv} \
    "${MAPPING_JOB_PREFIX}".part_{exon,intron}.bam{,.bai,.csi}
}

run_single_mapping_job() {
  local genome_name="$1"
  local sample_name="$2"
  local read_limit="$3"

  build_mapping_paths "$sample_name" "$read_limit"
  reset_mapping_job_log
  log_info "Mapping ${sample_name} (read count: ${read_limit})"
  debug_log "STEP=run_single_mapping_job sample=${sample_name}"
  debug_kv "arg.genome" "$genome_name"
  debug_kv "arg.read_limit" "$read_limit"
  debug_kv "input.fastq" "$INPUT_FASTQ"
  debug_kv "output.bam" "$OUTPUT_BAM"
  debug_kv "output.job_log" "$MAPPING_JOB_LOG"

  prepare_mapping_input_fastq "$read_limit" || {
    show_mapping_job_log_tail "$sample_name" "$read_limit"
    return 1
  }

  filter_primer_derived_reads "$sample_name"

  run_trim_reads "$sample_name" || {
    cleanup_subsampled_fastq "$read_limit"
    show_mapping_job_log_tail "$sample_name" "$read_limit"
    return 1
  }

  cleanup_subsampled_fastq "$read_limit"
  run_alignment "$genome_name" || {
    show_mapping_job_log_tail "$sample_name" "$read_limit"
    return 1
  }

  run_feature_counts "$genome_name" || {
    show_mapping_job_log_tail "$sample_name" "$read_limit"
    return 1
  }

  finalize_mapping_bam || {
    show_mapping_job_log_tail "$sample_name" "$read_limit"
    return 1
  }

  cleanup_mapping_job_files
  debug_log "RESULT=run_single_mapping_job sample=${sample_name} status=ok"
}

# 並列実行用の 1 ジョブ分。バックグラウンドのサブシェルで動くので、
# MAPPING_JOB_PREFIX などのグローバル変数はジョブごとに独立している。
# 一時ファイル (tmp/<stem>.*)・ログ (log/<stem>.*)・bam/<stem>.bam は
# stem (= sample、simulation では sample_point) ごとに別名なので衝突しない。
# 終了コードは wait -n だと取りこぼしうる (先に終わったジョブ) ため、
# ジョブごとの status ファイルに書き、全ジョブ終了後にまとめて確かめる。
run_mapping_job_in_background() {
  local job_id="$1"
  local status_file="$2"
  local genome_name sample_name read_limit status=0

  read -r genome_name sample_name read_limit < <(read_mapping_job "$job_id")
  # 逐次実行 (|| return 1) と同じく、失敗は戻り値で判定する。
  run_single_mapping_job "$genome_name" "$sample_name" "$read_limit" || status=$?
  printf "%s\n" "$status" >"$status_file"
  return "$status"
}

# 1 つでも失敗したジョブがあれば (status ファイルが無い = 異常終了も含む) 真。
mapping_jobs_failed() {
  local status_dir="$1"
  local job_count="$2"
  local job_id status

  for job_id in $(seq "$job_count"); do
    [[ -f "${status_dir}/${job_id}" ]] || return 0
    status="$(<"${status_dir}/${job_id}")"
    [[ "$status" = 0 ]] || return 0
  done
  return 1
}

exec_mapping_jobs_in_parallel() {
  local job_count="$1"
  local status_dir="${TMP_DIR}/mapping_job_status"
  local job_id failed=0

  debug_kv "arg.jobs" "$MAPPING_JOBS"
  mkdir -p "$status_dir"
  for job_id in $(seq "$job_count"); do
    # 空き枠ができるまで待つ。終了コードは status ファイルで拾うので wait -n の値は見ない。
    while (( $(jobs -pr | wc -l) >= MAPPING_JOBS )); do
      wait -n || true
    done
    # 失敗が出たら新しいジョブは始めない (実行中のものは最後まで待つ)。
    if grep -qvx 0 "$status_dir"/* 2>/dev/null; then
      failed=1
      break
    fi
    run_mapping_job_in_background "$job_id" "${status_dir}/${job_id}" &
  done
  wait || true

  if [[ "$failed" = 1 ]] || mapping_jobs_failed "$status_dir" "$job_count"; then
    handle_error "One or more mapping jobs failed (jobs=${MAPPING_JOBS})."
    return 1
  fi
  rm -rf "$status_dir"
}

exec_mapping_jobs() {
  local job_count job_id genome_name sample_name read_limit

  job_count="$(wc -l <"$JOB_QUEUE")"
  debug_log "STEP=exec_mapping_jobs"
  debug_kv "input.job_queue" "$JOB_QUEUE"
  debug_kv "arg.job_count" "$job_count"
  # --jobs 2 以上ならサンプルを同時に mapping する。1 (既定) は従来どおり逐次。
  if (( ${MAPPING_JOBS:-1} > 1 )); then
    exec_mapping_jobs_in_parallel "$job_count" || return 1
    debug_log "RESULT=exec_mapping_jobs status=ok"
    return 0
  fi
  for job_id in $(seq "$job_count"); do
    read -r genome_name sample_name read_limit < <(read_mapping_job "$job_id")
    run_single_mapping_job "$genome_name" "$sample_name" "$read_limit" || return 1
  done
  debug_log "RESULT=exec_mapping_jobs status=ok"
}

# --count-mode に要る参照を、mapping を並べる前に 1 回だけ確かめる / 作る。
prepare_count_mode_references() {
  local genome_name gtf
  case "${COUNT_MODE:-exon}" in
  exon+intron)
    while IFS= read -r genome_name; do
      pic_ensure_intron_saf "$genome_name" || return 1
    done < <(cut -f2 "$JOB_QUEUE" | sort -u)
    ;;
  genebody)
    while IFS= read -r genome_name; do
      gtf="$(pic_get_gtf_path "$genome_name")"
      # awk が途中で抜けると gzip が SIGPIPE で止まる (pipefail で失敗扱いになる) ので || true
      if ! { gzip -cdf "$gtf" 2>/dev/null || true; } | awk -F'\t' '$3 == "gene" { found = 1; exit } END { exit !found }'; then
        handle_error "--count-mode genebody needs gene lines in the GTF: ${gtf}"
        return 1
      fi
    done < <(cut -f2 "$JOB_QUEUE" | sort -u)
    ;;
  esac
}

map_and_count_feature() {
  prepare_job_queue
  prepare_count_mode_references || return 1
  exec_mapping_jobs
}

# UMI のまとめ方。数えるとき (umi_tools count) と bigWig の重複除去 (umi_tools dedup) の両方に使う。
# 変えるときはここだけを変える (レポートの Methods は analysis_params の umi_args から書く)。
# 今は 遺伝子 (XT) × barcode × UMI の完全一致。座標は使わない (IVT 後の hexamer で同じ分子の位置がずれるため)。
declare -gar PIC_UMI_ARGS=(--method=unique --per-gene --per-cell --gene-tag=XT)

run_umi_count_for_bam() {
  local input_bam="$1"
  local output_table="$2"

  umi_tools count "${PIC_UMI_ARGS[@]}" --log2stderr \
    -I "$input_bam" -S "$output_table" >/dev/null 2>&1
}

umi_count() {
  local bam_path output_table failed=0

  if ! command -v umi_tools >/dev/null 2>&1; then
    handle_error "umi_tools not found. Install it into the pic environment: conda install -c bioconda umi_tools"
    exit 1
  fi

  while IFS= read -r bam_path; do
    wait_for_available_slot "$THREADS" || return 1
    output_table="${COUNTS_DIR}/$(basename "${bam_path%.bam}.txt")"
    run_umi_count_for_bam "$bam_path" "$output_table" &
  done < <(find "$BAM_DIR" -name "*.bam")

  wait

  # 背景の job の失敗は wait では拾えないので、表ができたかで確かめる。
  while IFS= read -r bam_path; do
    output_table="${COUNTS_DIR}/$(basename "${bam_path%.bam}.txt")"
    if [[ ! -s "$output_table" ]]; then
      handle_error "UMI counting failed for $(basename "${bam_path%.bam}")."
      failed=1
    fi
  done < <(find "$BAM_DIR" -name "*.bam")
  [[ "$failed" = 0 ]] || exit 1
}

generate_deftables() {
  debug_log "STEP=generate_deftables"
  debug_kv "input.sample_sheet" "$SAMPLE_SHEET"
  debug_kv "input.counts_dir" "$COUNTS_DIR"
  debug_kv "input.awk" "$GENERATE_DEFTABLES_AWK"
  debug_kv "output.deftable_dir" "$DEFTABLE_DIR"
  mkdir -p "$DEFTABLE_DIR"

  tr -d "\015" <"$SAMPLE_SHEET" |
    awk -F"\t" -v OFS="\t" \
      -v counts_dir="$COUNTS_DIR" \
      -v deftable_dir="$DEFTABLE_DIR" \
      -v run_name="$RUN_NAME" \
      -v sim_mode="$SIMULATION_MODE" \
      -f "$GENERATE_DEFTABLES_AWK"
  debug_log "RESULT=generate_deftables status=ok"
}

mapping_sum() {
  debug_log "STEP=mapping_sum"
  debug_kv "input.total_reads" "$TOTAL_READS"
  debug_kv "input.counts_dir" "$COUNTS_DIR"
  debug_kv "input.job_queue" "$JOB_QUEUE"
  debug_kv "input.awk" "$MAP_SUMMARY_AWK"
  debug_kv "output.map_summary" "$MAP_SUMMARY"
  {
    # exon+intron では ambiguity と assigned の間に intron (イントロンで数えた読み) の列が入る。
    # assigned はエキソンで数えた読み、nofeatures はどちらにも当たらなかった読み。
    if [[ "${COUNT_MODE:-exon}" = "exon+intron" ]]; then
      printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
        "sample" "group" "barcode" "total" "trimmed" "unmapped" "multimapping" "nofeatures" \
        "ambiguity" "intron" "assigned" "umis" "genes" "umis/genes" "assigned/umis"
    else
      printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
        "sample" "group" "barcode" "total" "trimmed" "unmapped" "multimapping" "nofeatures" \
        "ambiguity" "assigned" "umis" "genes" "umis/genes" "assigned/umis"
    fi

    awk -F"\t" -v OFS="\t" -v count_mode="${COUNT_MODE:-exon}" \
      -v log_dir="$LOG_DIR" -v count_dir="$COUNTS_DIR" \
      -v job_queue="$JOB_QUEUE" -f "$MAP_SUMMARY_AWK" \
      "$TOTAL_READS" | sort -k1,1n -k5,5n | cut -f2-
  } >"$MAP_SUMMARY"
  debug_kv "result.map_summary_rows" "$(wc -l <"$MAP_SUMMARY")"

  if [[ "$SIMULATION_MODE" = 1 ]]; then
    Rscript "$PLOT_SIM_SCRIPT" \
      "$MAP_SUMMARY" "$OUTPUT_DIR" >/dev/null 2>&1
  fi
}

chrom_sizes_file() {
  local genome_name="$1"
  pic_get_chromsize_path "$genome_name"
}

has_chrom_sizes_for_genome() {
  local genome_name="$1"
  [[ -f "$(chrom_sizes_file "$genome_name")" ]]
}

list_missing_chrom_sizes_genomes() {
  local genome_name

  cut -f2 "$JOB_QUEUE" | sort -u | while IFS= read -r genome_name; do
    if ! has_chrom_sizes_for_genome "$genome_name"; then
      printf "%s\n" "$genome_name"
    fi
  done
}

can_generate_bigwig() {
  [[ -f "$JOB_QUEUE" ]] || return 1
  [[ -z "$(list_missing_chrom_sizes_genomes)" ]]
}

run_umi_dedup() {
  local input_bam="$1"
  local output_bam="$2"

  umi_tools dedup "${PIC_UMI_ARGS[@]}" --log2stderr \
    -I "$input_bam" -S "$output_bam" >/dev/null 2>&1
}

index_umi_bam() {
  local umi_bam="$1"
  index_bam "$umi_bam" >/dev/null 2>&1
}

convert_to_umi() {
  local source_bam input_bam output_bam source_pattern

  if [[ "$SIMULATION_MODE" = 1 ]]; then
    source_pattern="*_all.bam"
  else
    source_pattern="*.bam"
  fi

  while IFS= read -r source_bam; do
    wait_for_available_slot "$THREADS" || return 1
    input_bam="$source_bam"
    if [[ "$SIMULATION_MODE" = 1 ]]; then
      output_bam="${UMI_BAM_DIR}/$(basename "${source_bam/_all.bam/_umi.bam}")"
    else
      output_bam="${UMI_BAM_DIR}/$(basename "${source_bam%.bam}")_umi.bam"
    fi
    run_umi_dedup "$input_bam" "$output_bam" &
  done < <(find "$BAM_DIR" -name "$source_pattern")
  wait || return 1

  while IFS= read -r output_bam; do
    wait_for_available_slot "$THREADS" || return 1
    index_umi_bam "$output_bam" &
  done < <(find "$UMI_BAM_DIR" -name "*_umi.bam")

  wait
}

# 重複を除いた bam の coverage を CPM にして bw/<name> を作る。4 つ目より後ろは bedtools genomecov に足す引数。
coverage_to_bw() {
  local umi_bam="$1" count="$2" sizes="$3" name="$4"
  shift 4

  bedtools genomecov -split -bg "$@" -ibam "$umi_bam" | awk -v count="$count" '{
    $4 = $4 * 1000000 / count
    print
  }' | sort -k1,1 -k2,2n | sed 's/chrMT/chrM/g' >"$TMP_DIR/$name.bg" || return 1

  # bedGraphToBigWig は空の入力で失敗する。その鎖の読みが無ければ、値 0 の 1 塩基だけを書く。
  if [[ "$count" != 0 && ! -s "$TMP_DIR/$name.bg" ]]; then
    awk -v OFS="\t" 'NR == 1 { print $1, 0, 1, 0 }' "$sizes" >"$TMP_DIR/$name.bg"
  fi

  bedGraphToBigWig "$TMP_DIR/$name.bg" "$sizes" "$BIGWIG_DIR/$name" || return 1
  rm -f "$TMP_DIR/$name.bg"
}

# 1 サンプルの bigWig を 3 本作る: 両鎖の合算と、+ 鎖・- 鎖の別。
# 読みの向きは遺伝子の向きと同じ (featureCounts -s 1) なので、plus は + 鎖、minus は - 鎖の遺伝子の発現。
# どれも値は正で、CPM の分母は同じ (そのサンプルの重複を除いた全読み数)。plus と minus を足すと合算になる。
single_bam_to_bw() {
  local job_id="$1"
  local umi_bam count genome sample sizes

  read -r genome sample < <(
    sed -n "${job_id}p" "$JOB_QUEUE" | cut -f2,4
  )

  umi_bam="${UMI_BAM_DIR}/${sample}_umi.bam"
  count=$(samtools view -c "$umi_bam")
  sizes="$(chrom_sizes_file "$genome")"

  coverage_to_bw "$umi_bam" "$count" "$sizes" "${sample}_umi.cpm.bw" || return 1
  coverage_to_bw "$umi_bam" "$count" "$sizes" "${sample}_umi.cpm.plus.bw" -strand + || return 1
  coverage_to_bw "$umi_bam" "$count" "$sizes" "${sample}_umi.cpm.minus.bw" -strand - || return 1
}

bam_to_bw() {
  local job_queue

  mkdir -p "$TMP_DIR" "$BIGWIG_DIR"
  job_queue="$(wc -l <"$JOB_QUEUE")"
  run_numbered_jobs_in_parallel "$THREADS" "$job_queue" single_bam_to_bw
}

bam_to_cpm_bw() {
  convert_to_umi
  bam_to_bw
}

run_primary_command() {
  debug_log "STEP=run_primary_command"
  debug_kv "arg.output_dir" "$OUTPUT_DIR"
  debug_kv "arg.sample_sheet" "$SAMPLE_SHEET"
  debug_kv "arg.run_name" "$RUN_NAME"
  debug_kv "arg.threads" "$THREADS"
  debug_kv "arg.jobs" "$MAPPING_JOBS"
  debug_kv "arg.skip_demux" "$SKIP_DEMUX"
  debug_kv "arg.input_fastq_dir" "$DEMUX_FASTQ_DIR"
  log_info "Validating inputs"
  validate_inputs
  validate_sample_sheet_genome_registration
  log_info "Preparing workspace"
  prepare_workspace_for_run
  # 実行時パラメータを記録する。HTML レポートの Materials & Methods は
  # このファイルを読んで、実際に使ったコマンドを表示する。
  write_analysis_params
  # scratch の tmp/ は関数終了時 (成功・失敗どちらでも) に掃除する。診断ログは
  # log/ に直接書かれるため、失敗しても log/ は残る。
  trap 'safe_rm_rf "$TMP_DIR"' RETURN
  log_info "Formatting sample sheet"
  format_sample_sheet

  if [[ "$SKIP_DEMUX" = 0 ]]; then
    log_info "Running demux by barcode"
    split_fq_by_barcode
  fi

  log_info "Running mapping and counting"
  map_and_count_feature
  # 索引の種類 (bai / csi) は bam ができてから分かるので、ここで書き直す。
  write_analysis_params
  log_info "Running UMI counting"
  umi_count
  log_info "Generating deftables and mapping summary"
  generate_deftables
  mapping_sum

  if can_generate_bigwig; then
    log_info "Generating BigWig files"
    bam_to_cpm_bw
  else
    handle_error "Skipping BigWig generation because one or more chrom size files are missing."
    handle_error "Run mapping again after preparing the required chrom size files."
  fi

  log_info "Finalizing outputs"
  finalize_outputs
  debug_log "RESULT=run_primary_command status=ok"
}

# ---------------------------------------------------------------------------
# サンプル単位の mapping (pic mapping --sample / --collect / --resume)
#
# 1 サンプルの仕事 (除去 -> trim -> 整列 -> featureCounts -> sort/index ->
# UMI 数え -> dedup -> BigWig) を、ほかのサンプルと独立に回せるようにする。
# 呼ぶコマンドと引数は一括の pic mapping と同じなので、出力も同じになる。
#
# - 作業ファイルは tmp/<sample>/ に分ける。一括の tmp/ は RETURN trap と
#   finalize_outputs で丸ごと消えるので、同じ out-dir で別々のサンプルを
#   同時に処理するには、サンプルごとの場所が要る。
# - 済んだ印は log/<sample>.done。bam・索引 (bai か csi)・counts・bw ができたあと最後に書く。
#   印があるサンプルは何もしない。無いサンプルは、途中の出力を消してからやり直す。
# - 既存の bam/・counts/・log/ は消さない (prepare_workspace_for_run を呼ばない)。
# - 集計 (deftable・mapping_sum・analysis_params・counts の圧縮) は --collect で 1 回だけ行う。
# ---------------------------------------------------------------------------

sample_done_marker() {
  local sample_name="$1"
  printf "%s/%s.done\n" "$LOG_DIR" "$sample_name"
}

# tmp/ の下を指す変数を、そのサンプル専用の場所に付け替える。
# サブシェルの中で呼ぶこと (呼んだシェルの TMP_DIR などが変わる)。
use_sample_workspace() {
  local sample_name="$1"

  TMP_DIR="${OUTPUT_DIR}/tmp/${sample_name}"
  UMI_BAM_DIR="${TMP_DIR}/umi_bam"
  FORMATTED_SAMPLE_SHEET="${TMP_DIR}/formatted_sample"
  JOB_QUEUE="${TMP_DIR}/job_queue"
}

# --collect / --resume が sample sheet の整形と job_queue に使う場所。
# sample 名は "." で始まれないので、サンプルの作業場所とはぶつからない。
use_collect_workspace() {
  use_sample_workspace ".collect"
}

# 印の無いサンプルの、途中で止まったかもしれない出力を消す。
# 名前を 1 つずつ書き、ほかのサンプルのファイルには触れない。
reset_sample_outputs() {
  local sample_name="$1"

  safe_rm_rf "$TMP_DIR"
  rm -f "${BAM_DIR}/${sample_name}.bam" "${BAM_DIR}/${sample_name}.bam.bai" "${BAM_DIR}/${sample_name}.bam.csi" \
    "${BAM_DIR}/${sample_name}.bam.tmp."*.bam \
    "${COUNTS_DIR}/${sample_name}.txt" "${COUNTS_DIR}/${sample_name}.txt.gz" \
    "${BIGWIG_DIR}/${sample_name}_umi.cpm.bw" \
    "${BIGWIG_DIR}/${sample_name}_umi.cpm.plus.bw" "${BIGWIG_DIR}/${sample_name}_umi.cpm.minus.bw" \
    "${LOG_DIR}/${sample_name}.mapping_tools.log" "${LOG_DIR}/${sample_name}.mapping.log" \
    "${LOG_DIR}/${sample_name}.feature.tsv.summary" "$(sample_done_marker "$sample_name")" \
    "${LOG_DIR}/${sample_name}.intron.feature.tsv.summary" \
    "${COUNTS_EXON_DIR}/${sample_name}.txt" "${COUNTS_EXON_DIR}/${sample_name}.txt.gz" \
    "${COUNTS_INTRON_DIR}/${sample_name}.txt" "${COUNTS_INTRON_DIR}/${sample_name}.txt.gz"
}

# 整形した sample sheet から job_queue を作る (サンプルの並びは sample sheet の順)。
prepare_sample_mode_queue() {
  mkdir -p "$TMP_DIR"
  format_sample_sheet
  prepare_job_queue
}

list_samples_without_done_marker() {
  local sample_name
  while IFS= read -r sample_name; do
    [[ -f "$(sample_done_marker "$sample_name")" ]] || printf "%s\n" "$sample_name"
  done < <(cut -f4 "$JOB_QUEUE")
}

write_sample_done_marker() {
  local sample_name="$1"
  local genome_name="$2"
  local marker

  marker="$(sample_done_marker "$sample_name")"
  {
    printf "sample\t%s\n" "$sample_name"
    printf "genome\t%s\n" "$genome_name"
    printf "count_mode\t%s\n" "${COUNT_MODE:-exon}"
    [[ "$PIPELINE" = "legacy" ]] || printf "pipeline\t%s\n" "$PIPELINE"
    printf "finished_at\t%s\n" "$(date '+%Y-%m-%dT%H:%M:%S%z')"
    printf "pic_version\t%s\n" "$(cat "${PIC_ROOT}/VERSION" 2>/dev/null || echo unknown)"
  } >"${marker}.tmp"
  mv "${marker}.tmp" "$marker"
}

# 1 サンプル分を処理する。サブシェルで動くので、TMP_DIR の付け替えは呼び出し元に漏れない。
# 戻り値: 0 = 済んだ (もともと済んでいた場合も含む)、1 = 失敗。
process_single_sample() (
  sample_name="$1"
  use_sample_workspace "$sample_name"

  if [[ -f "$(sample_done_marker "$sample_name")" ]]; then
    log_info "Skipping ${sample_name}: already done ($(sample_done_marker "$sample_name"))"
    exit 0
  fi

  reset_sample_outputs "$sample_name"
  mkdir -p "$TMP_DIR" "$UMI_BAM_DIR" "$BAM_DIR" "$COUNTS_DIR" "$LOG_DIR" "$BIGWIG_DIR"
  # 成功でも失敗でも、このサンプルの作業場所だけを消す。
  trap 'safe_rm_rf "$TMP_DIR"' EXIT

  prepare_sample_mode_queue
  awk -F'\t' -v s="$sample_name" '$4 == s' "$JOB_QUEUE" >"${JOB_QUEUE}.one"
  mv "${JOB_QUEUE}.one" "$JOB_QUEUE"
  if [[ ! -s "$JOB_QUEUE" ]]; then
    handle_error "Sample not found in sample sheet: ${sample_name}"
    exit 1
  fi

  read -r genome_name _ read_limit < <(read_mapping_job 1)

  run_single_mapping_job "$genome_name" "$sample_name" "$read_limit" || exit 1

  log_info "Counting UMIs for ${sample_name}"
  output_bam="${BAM_DIR}/${sample_name}.bam"
  if ! run_umi_count_for_bam "$output_bam" "${COUNTS_DIR}/${sample_name}.txt" ||
    [[ ! -s "${COUNTS_DIR}/${sample_name}.txt" ]]; then
    handle_error "UMI counting failed for ${sample_name}."
    exit 1
  fi

  if can_generate_bigwig; then
    log_info "Generating BigWig for ${sample_name}"
    if ! run_umi_dedup "$output_bam" "${UMI_BAM_DIR}/${sample_name}_umi.bam" ||
      ! index_umi_bam "${UMI_BAM_DIR}/${sample_name}_umi.bam"; then
      handle_error "UMI dedup failed for ${sample_name}."
      exit 1
    fi
    single_bam_to_bw 1
    if [[ ! -s "${BIGWIG_DIR}/${sample_name}_umi.cpm.bw" ||
      ! -s "${BIGWIG_DIR}/${sample_name}_umi.cpm.plus.bw" ||
      ! -s "${BIGWIG_DIR}/${sample_name}_umi.cpm.minus.bw" ]]; then
      handle_error "BigWig generation failed for ${sample_name}."
      exit 1
    fi
  else
    handle_error "Skipping BigWig for ${sample_name} because the chrom size file is missing."
  fi

  write_sample_done_marker "$sample_name" "$genome_name"
  log_info "Done ${sample_name}"
)

# pic mapping --sample <S>
run_sample_mapping_command() {
  local sample_name="$1"

  debug_log "STEP=run_sample_mapping_command sample=${sample_name}"
  validate_inputs
  validate_sample_sheet_genome_registration
  mkdir -p "$OUTPUT_DIR" "$LOG_DIR" "$BAM_DIR" "$COUNTS_DIR" "$BIGWIG_DIR"
  process_single_sample "$sample_name"
}

# 全サンプルの印がそろっていれば集計する。一括の pic mapping が最後に作るもの
# (summary/analysis_params.tsv・deftable・mapping_sum、counts の圧縮) を同じ形で作る。
collect_mapping_outputs() {
  local missing sample_name

  missing="$(list_samples_without_done_marker)"
  if [[ -n "$missing" ]]; then
    handle_error "Samples not finished yet (no ${LOG_DIR}/<sample>.done):"
    printf "%s\n" "$missing" >&2
    return 1
  fi

  # 済んだサンプルの数え方 (.done の count_mode。無い古い印は exon) と流れ (pipeline。無い印は legacy) が、
  # 今の --count-mode / --pipeline と同じか。
  local mismatch
  mismatch="$(while IFS= read -r sample_name; do
    awk -F'\t' -v s="$sample_name" -v want="${COUNT_MODE:-exon}" -v wantp="$PIPELINE" '
      $1 == "count_mode" { m = $2 } $1 == "pipeline" { p = $2 }
      END {
        if (m == "") m = "exon"
        if (p == "") p = "legacy"
        if (m != want || p != wantp) print s " (--count-mode " m " --pipeline " p ")"
      }' \
      "$(sample_done_marker "$sample_name")"
  done < <(cut -f4 "$JOB_QUEUE"))"
  if [[ -n "$mismatch" ]]; then
    handle_error "These samples were processed with other settings (now: --count-mode ${COUNT_MODE:-exon} --pipeline ${PIPELINE}):"
    printf "%s\n" "$mismatch" >&2
    return 1
  fi

  mkdir -p "$SUMMARY_DIR" "$DEFTABLE_DIR"
  write_analysis_params

  # 前に --collect を済ませていると counts は .txt.gz になっている。mapping_sum は .txt を読むので戻す。
  while IFS= read -r sample_name; do
    if [[ -f "${COUNTS_DIR}/${sample_name}.txt" ]]; then
      rm -f "${COUNTS_DIR}/${sample_name}.txt.gz"
    elif [[ -f "${COUNTS_DIR}/${sample_name}.txt.gz" ]]; then
      pigz -d -p 1 "${COUNTS_DIR}/${sample_name}.txt.gz"
    fi
  done < <(cut -f4 "$JOB_QUEUE")

  log_info "Generating deftables and mapping summary"
  generate_deftables
  mapping_sum

  if can_generate_bigwig; then
    # 鎖別の bigWig を作る前の版で済んだサンプルは、済んだものとして扱う (作り直さない)。
    while IFS= read -r sample_name; do
      [[ -s "${BIGWIG_DIR}/${sample_name}_umi.cpm.plus.bw" && -s "${BIGWIG_DIR}/${sample_name}_umi.cpm.minus.bw" ]] ||
        log_info "No strand-specific BigWig for ${sample_name} (finished by an earlier version of pic); kept as is"
    done < <(cut -f4 "$JOB_QUEUE")
  else
    handle_error "Skipping BigWig generation because one or more chrom size files are missing."
    handle_error "Run mapping again after preparing the required chrom size files."
  fi

  log_info "Finalizing outputs"
  finalize_outputs
  # 一括と同じく tmp/ を残さない。--collect は全サンプルが済んでから呼ぶので、
  # ほかのサンプルの作業場所を消すことはない。
  safe_rm_rf "${OUTPUT_DIR}/tmp"
}

# pic mapping --collect
run_collect_mapping_command() {
  debug_log "STEP=run_collect_mapping_command"
  validate_inputs
  validate_sample_sheet_genome_registration
  mkdir -p "$OUTPUT_DIR" "$LOG_DIR"
  use_collect_workspace
  prepare_sample_mode_queue
  collect_mapping_outputs || {
    safe_rm_rf "$TMP_DIR"
    exit 1
  }
}

# pic mapping --resume: 済んだサンプルを飛ばし、残りを --jobs 本ずつ並べてから集計する。
# 失敗したサンプルがあっても、ほかのサンプルは最後まで回す (どれも次の --resume で再開できる)。
run_resume_mapping_command() {
  local sample_name failed

  debug_log "STEP=run_resume_mapping_command"
  validate_inputs
  validate_sample_sheet_genome_registration
  mkdir -p "$OUTPUT_DIR" "$LOG_DIR" "$BAM_DIR" "$COUNTS_DIR" "$BIGWIG_DIR"
  use_collect_workspace
  prepare_sample_mode_queue
  prepare_count_mode_references || exit 1

  while IFS= read -r sample_name; do
    while (( $(jobs -pr | wc -l) >= MAPPING_JOBS )); do
      wait -n || true
    done
    process_single_sample "$sample_name" &
  done < <(list_samples_without_done_marker)
  wait || true

  failed="$(list_samples_without_done_marker)"
  if [[ -n "$failed" ]]; then
    handle_error "Mapping failed for:"
    printf "%s\n" "$failed" >&2
    handle_error "Run the same command again to retry only these samples."
    safe_rm_rf "$TMP_DIR"
    exit 1
  fi

  collect_mapping_outputs || exit 1
}
