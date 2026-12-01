#!/usr/bin/awk

# 役割:
#   mapping log、featureCounts の結果、UMI count をまとめて、
#   sample ごとの集計結果を1行ずつ作る。
# 入力:
#   stdin から受け取る total_reads table。
#   変数: job_queue, log_dir, count_dir, count_mode (exon+intron のときは intron の列を足す)。
# 出力:
#   mapping と UMI の指標をまとめたタブ区切りの集計行。

BEGIN {
  # job_queue は sample_sheet から生成されるので、その行順が sample_sheet の並び。
  # sample 名でソートすると実験の並びが崩れるため、順序番号を持ち回して
  # 呼び出し側 (workflow_mapping.sh) がこれでソートできるようにする。
  nord = 0
  while ((getline < job_queue) > 0) {
    barcode[$4] = $3
    group[$4] = $5
    if (!($4 in ord)) ord[$4] = ++nord
    points[$4] = points[$4] ? points[$4] "," $6 : $6
  }
  close(job_queue)
} {
  sample = $1
  split(points[sample], point_arr, ",")

  for (i=1; i<=length(point_arr); i++) {
    point = point_arr[i]
    total = point == "all" ? $2 : point

    for (key in reads) delete reads[key]
    for (key in reads2) delete reads2[key]
    trimmed = multi = 0
    umis = genes = 0

    # simulation では sample_point、通常モードでは sample を使う。
    stem = (point == "all") ? sample : sample "_" point
    mapping_log = log_dir "/" stem ".mapping.log"
    feature_sum = log_dir "/" stem ".feature.tsv.summary"
    intron_sum = log_dir "/" stem ".intron.feature.tsv.summary"
    umi_count = count_dir "/" stem ".txt"
    umis = genes = 0

    while ((getline < mapping_log) > 0) {
      if ($0 ~ " reads; of these:") {
        gsub(" reads; of these:", "")
        trimmed = total - $0
      } else if ($0 ~ "aligned >1 times") {
        split($0, parts, " \\(")
        gsub(/ +/, "", parts[1])
        multi = parts[1]
      }
    }

    while ((getline < feature_sum) > 0) {
      gsub("Unassigned_", "", $1)
      reads[$1] = $2
    }
    # exon+intron: 2 段目 (1 段目の NoFeatures をイントロンで数えたもの) の summary
    if (count_mode == "exon+intron") {
      while ((getline < intron_sum) > 0) {
        gsub("Unassigned_", "", $1)
        reads2[$1] = $2
      }
      close(intron_sum)
    }

    # count 表は gene x cell(barcode)。複数 barcode を合算したサンプルでは同じ gene が
    # barcode ごとに複数行出るので、genes は重複を除いて数える。
    for (key in seen_gene) delete seen_gene[key]
    while ((getline < umi_count) > 0) {
      # ヘッダー (gene cell count) は文字列比較で $3 > 0 が真になり 1 遺伝子多く数えていた。
      if ($1 == "gene" && $3 == "count") continue
      if ($3 > 0) {
        umis += $3
        if (!($1 in seen_gene)) {
          seen_gene[$1] = 1
          genes++
        }
      }
    }

    close(mapping_log)
    close(feature_sum)
    close(umi_count)
 
    # 追加の指標として、1遺伝子あたりの UMI 数などを計算する。
    umi_per_gene = genes > 0 ? umis/genes : "NA"
    ass_per_umis = umis > 0 ? reads["Assigned"]/umis : "NA"

    if (count_mode == "exon+intron") {
      # nofeatures = エキソンにもイントロンにも当たらなかった読み、ambiguity = 2 段の合計、
      # assigned/umis はエキソンとイントロンの Assigned の合計で割る。
      ass_per_umis = umis > 0 ? (reads["Assigned"] + reads2["Assigned"])/umis : "NA"
      print ord[sample], sample, group[sample], barcode[sample], total, trimmed, reads["Unmapped"], multi, \
            reads2["NoFeatures"] + 0, reads["Ambiguity"] + reads2["Ambiguity"], reads2["Assigned"] + 0, reads["Assigned"], \
            umis, genes, umi_per_gene, ass_per_umis
      continue
    }

    # 先頭列は sample_sheet 順のソートキー。呼び出し側が cut で落とす。
    # simulation mode では 1 sample から point ごとに複数行出るが、その並びは
    # total (=サブサンプリングのリード数) の数値昇順で揃える (呼び出し側の第 2 キー)。
    print ord[sample], sample, group[sample], barcode[sample], total, trimmed, reads["Unmapped"], multi, \
          reads["NoFeatures"], reads["Ambiguity"], reads["Assigned"], \
          umis, genes, umi_per_gene, ass_per_umis
  }

}
