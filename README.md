# PIC analysis toolkit

## 概要 / Overview

PIC analysis toolkit は、PIC RNA-seq データの一次解析から統計解析・enrichment・HTML レポートまでを一連で実行できます。

PIC analysis toolkit is a command-line workflow for analyzing PIC RNA-seq data, covering primary processing through statistical and enrichment analysis and an HTML report.

```bash
pic all --sample-sheet sample.tsv --raw-fastq-dir fastq/ --out-dir out/ --run-name test
```

## 注意事項 / Notes

- Apple Silicon Mac (osx-arm64) と Linux (x86_64) で動作確認しています。/ Tested on Apple Silicon Mac (osx-arm64) and Linux (x86_64).
- **⚠️ 1.5.0 から OS ごとのパッケージになり、Intel Mac 用はありません。Windows では動きません。/ Since 1.5.0 the package is built per OS; there is no Intel Mac build. Windows is not supported. ⚠️**
- conda が必要です（[Miniforge](https://github.com/conda-forge/miniforge) を推奨）。/ Requires conda ([Miniforge](https://github.com/conda-forge/miniforge) recommended).
- ネット接続が必要です（インストール、リファレンスの取得、`pic chipatlas`、`pic enrich --prepare-libs` などで外部のサーバーにつなぎます）。/ Requires an internet connection (installation, reference download, `pic chipatlas`, `pic enrich --prepare-libs`, etc. access external servers).
- `conda activate pic` を忘れると、Linux では groff の `pic` が動きます。/ Without `conda activate pic`, Linux runs groff's `pic` instead.

## ダウンロードとインストール / Download and Install

[Download Page](https://github.com/zouzhaonan/pic-analysis-toolkit/releases/latest) から最新版の `pic-channel.zip` をダウンロードし、解凍後に [導入方法](docs/導入方法.md) にしたがってインストールしてください。

Download the latest `pic-channel.zip` from the [Download Page](https://github.com/zouzhaonan/pic-analysis-toolkit/releases/latest), unzip it, then follow the [Installation Guide](docs/INSTALLATION_GUIDE.md).

## 出力 / Output

`pic all` は `--out-dir` に次を作ります（`<run>_<genome>` はゲノムごと）。/ `pic all` writes the following to `--out-dir` (one `<run>_<genome>` per genome).

| 場所 / Location | 中身 / Contents |
| --- | --- |
| `bw/` | サンプルごとの CPM の bigWig: `<sample>_umi.cpm.bw`（両鎖の合算）、`<sample>_umi.cpm.plus.bw`（+ 鎖の遺伝子）、`<sample>_umi.cpm.minus.bw`（− 鎖の遺伝子）。値はどれも正で、plus + minus = 合算 / CPM bigWig per sample: both strands, + strand genes, − strand genes (all positive; plus + minus = both) |
| `summary/` | mapping_sum, deftable, aggregate_profile |
| `deseq2/` | 検定の結果 / statistics (`stats_<run>_<genome>.csv`, `DEG_<run>_<genome>/` ...) |
| `enrich/` | ORA/GSEA の結果 / ORA/GSEA results (`ORA/<method>/`, `GSEA/<method>/`) |
| `report_<run>_<genome>.html` | 自己完結の HTML レポート / self-contained HTML report |

レポートの RIN タブは、使う TapeStation の泳動フォルダを `pic report --rin-run-dir <dir>`（複数可）で渡したときだけ出ます。ポジティブコントロールは `--rin-pc-dir` / `--rin-pc-hs-dir` で渡します。pic はフォルダを探しません（`pic all` にも同じ引数を渡せます）。/ The RIN tab appears only when the TapeStation run folder(s) are given with `pic report --rin-run-dir <dir>` (repeatable); positive controls are given with `--rin-pc-dir` / `--rin-pc-hs-dir`. pic does not search for them (`pic all` accepts the same options).

## 解析の流れ / Pipeline (`--pipeline`)

既定は cutadapt → STAR → featureCounts（同じ向きの exon）→ UMI-tools で数え、補正（TMM）・検定（quasi-likelihood）・発現の値（CPM。PCA と DEG クラスタは log2 CPM）はすべて edgeR で計算します。反復の無い比較（n = 1）は、群の違いを無視して見積もった分散で検定します（p 値は見る場所の目印）。ゲノムごとに STAR index（`<PIC_LIB>/star_index/<genome>/`）が要ります。登録済みのゲノムには `pic build-star-index --genome <name>` で足せます。整列にはヒト・マウスで約 30 GB のメモリを使います。以前の流れ（Trim Galore → HISAT2 → DESeq2）は、移行の間の確認用に `--pipeline legacy` で残しています（今後やめる予定）。/ By default reads are processed with cutadapt → STAR → featureCounts (exons on the same strand) → UMI-tools and analysed with edgeR only: TMM normalization, quasi-likelihood tests, and CPM expression values (log2 CPM for PCA and DEG clusters). Comparisons without replicates (n = 1) use a dispersion estimated by ignoring the groups (the p-values only mark where to look). Each genome needs a STAR index (`<PIC_LIB>/star_index/<genome>/`); add one to a registered genome with `pic build-star-index --genome <name>`. Mapping needs about 30 GB of memory for human or mouse. The previous pipeline (Trim Galore → HISAT2 → DESeq2) is kept as `--pipeline legacy` for checks during the transition and will be removed.

## 共変量 / Covariates (`--covariate`)

検定の design は既定で `~group` です。ドナーなどの共変量を入れたいときだけ、`pic deseq2` / `pic all` に `--covariate <列>`（繰り返し・カンマ区切り可）を渡します。例: `--covariate donor` で design は `~donor + group` になります（比較は従来どおり group の全ペア）。列はサンプルシートの `group` の後ろに見出し付きで置きます。指定した design はレポートの Materials & Methods に出ます。群名には `+` `-` も使えます。詳細は `pic deseq2 --help` / `pic all --help`。 / The design is `~group` by default. Pass `--covariate <column>` (repeatable or comma-separated) to `pic deseq2` / `pic all` only when you want a covariate such as donor; e.g. `--covariate donor` gives `~donor + group` (contrasts remain all group pairs). Put the column after `group` in the sample sheet with a header. The design used is shown in the report's Materials & Methods. Group names may contain `+` and `-`. See `pic deseq2 --help` / `pic all --help`.

## イントロンも数える / Counting introns (`--count-mode`)

既定ではエキソンに重なる読みだけを数えます。`pic all` / `pic mapping` に `--count-mode exon+intron` を渡すと、どのエキソンにも重ならない読みを、イントロン（gene body から同じ鎖の全エキソンを除いた区間）でも数えて遺伝子に足します（pre-mRNA の読みも数える）。イントロンの SAF は GTF から 1 度だけ作ります（`lib/gtf/<genome>.introns.saf`）。エキソンだけ・イントロンだけの表も作り、`pic deseq2` はそれぞれの log2FC・padj と DEG の分類（`exon_intron_class`）を stats の表に足します（有意の判定は合算のまま）。`--count-mode genebody` は遺伝子の全長（`-t gene`）で数えます。/ By default only reads overlapping exons are counted. With `--count-mode exon+intron` (`pic all` / `pic mapping`), reads overlapping no exon are also counted on introns (gene body minus all exons on the same strand), so pre-mRNA reads are included. The intron SAF is built once from the GTF (`lib/gtf/<genome>.introns.saf`). Exon-only and intron-only tables are also written, and `pic deseq2` adds their log2FC, padj and a DEG class (`exon_intron_class`) to the stats table (significance is still from the combined counts). `--count-mode genebody` counts whole gene bodies (`-t gene`).

## ChIP-Atlas (`pic chipatlas`)

`pic all` の後に、比較ごとの ChIP-Atlas の Enrichment Analysis (EA) と PAGE を DDBJ の WABI で回し、WABI が返す tsv と html をそのまま保存できます（`pic chipatlas --help`）。/ After `pic all`, `pic chipatlas` runs ChIP-Atlas Enrichment Analysis (EA) and PAGE per comparison on DDBJ WABI and saves the tsv and html returned by WABI as-is (see `pic chipatlas --help`).

- EA は比較 A vs B の DEG を「A で高い」「B で高い」に分け、互いを背景にします。全遺伝子を背景にすると組織そのものの性質（脳なら脳関連の feature）が前に出ますが、互いを背景にすると、処理（薬など）で乗り方が変わった feature だけが残ります。両方に同じだけ乗る feature が目立たないのは正しい挙動です。/ EA splits the DEGs of A vs B into "higher in A" and "higher in B" and uses each as the other's background. Against all genes, the tissue's own character dominates; against each other, only features whose binding differs between the two sides remain. Features shared equally by both sides do not stand out, by design.
- DEG の数で足切りはしません（片方が 0 個のときだけ、計算できないので飛ばして理由を `run/jobs.tsv` に残します）。WABI のログに各リストの遺伝子数が出るので、少ない集合はそれを見て解釈します。/ No cut-off on the number of DEGs (an EA is skipped only when one side is empty, with the reason in `run/jobs.tsv`); gene counts are in the WABI log.
- PAGE は生カウント表を渡し、全比較で回します。列を「分母 → 分子」の順に渡すので、本家の FE > 1 が分子で高い向きです。/ PAGE takes the raw count table and runs for every comparison; columns are passed denominator first, so FE > 1 means higher in the numerator.
- 既定の実験の種類は TFs and others / Histone / ATAC-Seq、細胞は All cell types、閾値 100、TSS±5 kb。WABI への同時本数は既定で制限しません。/ Defaults: TFs and others / Histone / ATAC-Seq, All cell types, threshold 100, TSS ±5 kb, no limit on concurrent WABI jobs.

## チュートリアル / Documentation

### 1) セットアップ / Setup

- 日本語: [導入方法](docs/導入方法.md)
- English: [Installation Guide](docs/INSTALLATION_GUIDE.md)

### 2) テストデータで実行 / End-to-end pipeline test

`pic all` 1 本で最後まで実行し、HTML レポートを開きます。/ Run everything with a single `pic all` and open the HTML report.

- 日本語: [実行例](docs/実行例.md)
- English: [Pipeline Test](docs/pipeline_test.md)

### 3) 新規ゲノム導入 / Add a new genome

- 日本語: [新規ゲノム導入](docs/新規ゲノム導入.md)
- English: [Add New Genome](docs/ADD_NEW_GENOME.md)
