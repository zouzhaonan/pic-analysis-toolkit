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
table() { gzip -dc "$1/counts/s1.txt.gz" | awk 'NR > 1 { print $1 "\t" $3 }' | LC_ALL=C sort; }

map "$w/exon"
table "$w/exon" >"$w/got.exon.tsv"
same "$w/expected.exon.tsv" "$w/got.exon.tsv" "UMI counts (exon)"
cut -f4-10 "$w/exon/summary/mapping_sum__t.tsv" | sed -n 2p >"$w/got.fate.tsv"
same "$w/expected.fate.exon.tsv" "$w/got.fate.tsv" "read fates (total, trimmed, unmapped, multi, no feature, ambiguous, assigned)"
[[ -s "$w/exon/bw/s1_umi.cpm.bw" ]] || fail "no bigWig"
[[ ! -e "$w/exon/tmp" ]] || fail "tmp/ is left"
echo "[ok] bigWig, no leftovers"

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
! grep -q "^pipeline" "$w/legacy/summary/analysis_params.tsv" || fail "legacy writes the previous analysis_params.tsv"
echo "[ok] legacy mapping"
