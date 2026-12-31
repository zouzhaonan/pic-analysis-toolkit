#!/usr/bin/env bash
# 人工のゲノムで build-genome と mapping を通す。使い方: test_mapping.sh <作業フォルダ>
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
pic="$here/../bin/pic"
w="$1"
mkdir -p "$w/lib"
export PIC_LIB="$w/lib"
fail() { echo "[NG] $*" >&2; exit 1; }
same() { diff "$1" "$2" >&2 || fail "$3"; echo "[ok] $3"; }

python3 "$here/make_toy.py" "$w"
"$pic" build-genome --genome toy --fasta "$w/toy.fa" --gtf "$w/toy.gtf" --threads 2 --star-ram-gb 4 >"$w/build.log" 2>&1 ||
  { tail -n 20 "$w/build.log"; fail "build-genome"; }
[[ ! -e "$w/lib/hisat2_index" ]] || fail "build-genome made a hisat2 index"
[[ -z "$(find "$w/lib/star_index" -name '*.building.*' -o -name '_STARtmp')" ]] || fail "leftovers in star_index"
echo "[ok] build-genome makes only the STAR index"
if "$pic" build-star-index --genome toy --fasta "$w/toy.fa" >"$w/again.log" 2>&1; then fail "an existing STAR index was overwritten"; fi
grep -q "not overwritten" "$w/again.log" || fail "message for an existing index"
echo "[ok] an existing STAR index is not overwritten"

map() { # map <out> [options]
  local out="$1"; shift
  "$pic" mapping --sample-sheet "$w/sheet.tsv" --demux-fastq-dir "$w/demux" --out-dir "$out" --run-name t --threads 2 "$@" \
    >"$out.log" 2>&1 || { tail -n 30 "$out.log"; fail "mapping $*"; }
}
# bigWig の 1 塩基ごとの値 (chrA 60 kb、chrB 20 kb)
awk 'BEGIN { OFS = "\t"; n["chrA"] = 60000; n["chrB"] = 20000
  for (c in n) for (i = 0; i < n[c]; i++) print c, i, i + 1, c ":" i }' >"$w/bases.bed"
bases() { bigWigAverageOverBed "$1" "$w/bases.bed" /dev/stdout 2>/dev/null | cut -f1,4 | LC_ALL=C sort; }
strands() { # strands <out> <sample>: 位置・合算・plus・minus の表を <out>.<sample>.tsv に作り、和を確かめる
  local b="$1/bw/$2_umi.cpm" f
  for f in "$b.bw" "$b.plus.bw" "$b.minus.bw"; do [[ -s "$f" ]] || fail "no $f"; done
  join -t $'\t' <(bases "$b.bw") <(join -t $'\t' <(bases "$b.plus.bw") <(bases "$b.minus.bw")) >"$1.$2.tsv"
  awk -F'\t' '{ d = $3 + $4 - $2; if (d < 0) d = -d; if ($3 < 0 || $4 < 0 || d > 1e-5 * $2) bad++; t += $2 }
    END { exit !(NR == 80000 && t > 0 && !bad) }' "$1.$2.tsv" || fail "plus + minus != both ($1 $2)"
}
table() { gzip -dc "$1/counts/s1.txt.gz" | awk 'NR > 1 { print $1 "\t" $3 }' | LC_ALL=C sort; }

map "$w/exon"
table "$w/exon" >"$w/got.exon.tsv"
same "$w/expected.exon.tsv" "$w/got.exon.tsv" "UMI counts (exon)"
cut -f4-10 "$w/exon/summary/mapping_sum__t.tsv" | sed -n 2p >"$w/got.fate.tsv"
same "$w/expected.fate.exon.tsv" "$w/got.fate.tsv" "read fates (total, trimmed, unmapped, multi, no feature, ambiguous, assigned)"
[[ ! -e "$w/exon/tmp" ]] || fail "tmp/ is left"
[[ "$(ls "$w/exon/bw" | wc -l)" -eq 3 ]] || fail "bw/ does not have 3 files"
strands "$w/exon" s1
echo "[ok] 3 bigWigs, plus + minus = both, no leftovers"
# G1 (+) は plus だけ、G2 (-) は minus だけ。遺伝子に割り当てた読みだけなので、G1 の逆鎖の読みは入らない。
awk -F'[:\t]' '$1 == "chrA" && $2 >= 1000 && $2 < 3500 { a += $4; b += $5 }
    $1 == "chrA" && $2 >= 10000 && $2 < 12500 { c += $4; d += $5 }
  END { exit !(a > 0 && b == 0 && c == 0 && d > 0) }' "$w/exon.s1.tsv" || fail "strand of the bigWigs"
echo "[ok] plus = + strand genes, minus = - strand genes"

mkdir -p "$w/both_only/bw" "$w/both_only/summary"
cp "$w/exon/bw/s1_umi.cpm.bw" "$w/both_only/bw/"
cp "$w/exon/summary/"deftable* "$w/both_only/summary/"
for d in exon both_only; do
  "$pic" aggregate --out-dir "$w/$d" --run-name t --threads 2 >"$w/$d.aggregate.log" 2>&1 || { tail "$w/$d.aggregate.log"; fail "aggregate"; }
  cat "$w/$d/summary/"aggregate_profile* >"$w/$d.profile"
done
same "$w/both_only.profile" "$w/exon.profile" "aggregate does not change with the strand bigWigs"

map "$w/gb" --count-mode genebody
table "$w/gb" >"$w/got.genebody.tsv"
same "$w/expected.genebody.tsv" "$w/got.genebody.tsv" "UMI counts (genebody)"
map "$w/ei" --count-mode exon+intron
table "$w/ei" >"$w/got.ei.tsv"
same "$w/expected.genebody.tsv" "$w/got.ei.tsv" "UMI counts (exon+intron)"

"$pic" mapping --sample-sheet "$w/sheet.tsv" --demux-fastq-dir "$w/demux" --out-dir "$w/one" --run-name t --threads 2 --sample s1 >"$w/one.log" 2>&1 || fail "--sample"
if "$pic" mapping --sample-sheet "$w/sheet.tsv" --demux-fastq-dir "$w/demux" --out-dir "$w/one" --run-name t --collect --count-mode genebody >>"$w/one.log" 2>&1; then
  fail "--collect accepted another --count-mode"
fi
"$pic" mapping --sample-sheet "$w/sheet.tsv" --demux-fastq-dir "$w/demux" --out-dir "$w/one" --run-name t --collect >>"$w/one.log" 2>&1 || fail "--collect"
same "$w/exon/summary/mapping_sum__t.tsv" "$w/one/summary/mapping_sum__t.tsv" "--sample + --collect gives the same summary"
strands "$w/one" s1
echo "[ok] --sample makes the 3 bigWigs"

# 鎖別の bigWig が無い、前の版で済んだ結果: 作り直さず、止まらない
mkdir -p "$w/old_strand"
mv "$w/one/bw/"*.plus.bw "$w/one/bw/"*.minus.bw "$w/old_strand/"
cksum "$w/one/bam/s1.bam" "$w/one/bw/"* "$w/one/log/s1.done" >"$w/old.before"
ls -l "$w/one/bam" "$w/one/bw" >>"$w/old.before"
for o in "--sample s1" "--collect" "--resume"; do
  # shellcheck disable=SC2086
  "$pic" mapping --sample-sheet "$w/sheet.tsv" --demux-fastq-dir "$w/demux" --out-dir "$w/one" --run-name t $o >"$w/old.log" 2>&1 ||
    { tail "$w/old.log"; fail "$o on a result without the strand bigWigs"; }
done
grep -q "No strand-specific BigWig for s1" "$w/old.log" || fail "message for a result without the strand bigWigs"
{ cksum "$w/one/bam/s1.bam" "$w/one/bw/"* "$w/one/log/s1.done"; ls -l "$w/one/bam" "$w/one/bw"; } >"$w/old.after"
same "$w/old.before" "$w/old.after" "a result without the strand bigWigs is kept as is"

# + 鎖の読みだけのサンプル (最初の 70 本は G1)
mkdir -p "$w/plus_only"
gzip -dc "$w/demux/s1.fastq.gz" | awk 'NR <= 280' | gzip >"$w/plus_only/s1.fastq.gz"
printf "s1\t70\n" >"$w/plus_only/total_reads"
"$pic" mapping --sample-sheet "$w/sheet.tsv" --demux-fastq-dir "$w/plus_only" --out-dir "$w/po" --run-name t --threads 2 --sample s1 >"$w/po.log" 2>&1 ||
  { tail -n 30 "$w/po.log"; fail "a sample with reads on one strand only"; }
strands "$w/po" s1
awk -F'\t' '$4 != 0 { exit 1 }' "$w/po.s1.tsv" || fail "minus is not 0"
echo "[ok] a sample with reads on one strand only"

if "$pic" mapping --sample-sheet "$w/sheet.tsv" --demux-fastq-dir "$w/demux" --out-dir "$w/x" --pipeline legacy >"$w/x.log" 2>&1; then
  fail "legacy ran without a hisat2 index"
fi
grep -q "HISAT2 index was not found" "$w/x.log" || fail "message for a missing hisat2 index"
if "$pic" mapping --sample-sheet "$w/sheet.tsv" --demux-fastq-dir "$w/demux" --out-dir "$w/x" --hisat2-very-sensitive >"$w/y.log" 2>&1; then
  fail "a hisat2 option was accepted by the standard pipeline"
fi
echo "[ok] legacy-only options and index are checked"

mkdir -p "$w/empty"
cp "$w/demux/s1.fastq.gz" "$w/empty/"
gzip </dev/null >"$w/empty/s2.fastq.gz"
printf "s1\t136\ns2\t0\n" >"$w/empty/total_reads"
{ cat "$w/sheet.tsv"; printf "lib1\ttoy\tTCGAAG\ts2\tg\n"; } >"$w/sheet2.tsv"
"$pic" mapping --sample-sheet "$w/sheet2.tsv" --demux-fastq-dir "$w/empty" --out-dir "$w/em" --run-name t --threads 2 >"$w/em.log" 2>&1 ||
  { tail -n 30 "$w/em.log"; fail "a sample without reads"; }
table "$w/em" >"$w/got.em.tsv"
same "$w/expected.exon.tsv" "$w/got.em.tsv" "a sample without reads does not stop the run"

# legacy を消すときは、ここから下も消す
mkdir -p "$w/lib_legacy"
PIC_LIB="$w/lib_legacy" "$pic" build-genome --pipeline legacy --genome toy --fasta "$w/toy.fa" --gtf "$w/toy.gtf" --threads 2 >"$w/build_legacy.log" 2>&1 ||
  fail "build-genome --pipeline legacy"
PIC_LIB="$w/lib_legacy" "$pic" build-star-index --genome toy --threads 2 --star-ram-gb 4 >"$w/from_hisat2.log" 2>&1 ||
  { tail -n 20 "$w/from_hisat2.log"; fail "STAR index from the hisat2 index"; }
cmp "$w/lib/star_index/toy/SA" "$w/lib_legacy/star_index/toy/SA" || fail "STAR index from the hisat2 index"
echo "[ok] build-star-index without --fasta (sequence from the hisat2 index)"
PIC_LIB="$w/lib_legacy" map "$w/legacy" --pipeline legacy
[[ -s "$w/legacy/counts/s1.txt.gz" ]] || fail "legacy mapping"
strands "$w/legacy" s1
! grep -q "^pipeline" "$w/legacy/summary/analysis_params.tsv" || fail "legacy writes the previous analysis_params.tsv"
echo "[ok] legacy mapping"
