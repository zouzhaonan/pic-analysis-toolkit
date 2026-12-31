# tests

pic の conda 環境で動かす。人工の小さなゲノムだけを使い、`PIC_LIB` は一時フォルダに作る（本物のライブラリには触らない）。

```bash
bash tests/run.sh            # 全部
bash tests/run.sh --keep     # 一時フォルダを残す
```

- `test_mapping.sh` … `pic build-genome` → `pic mapping`（標準の流れ。hisat2 の index は作らない）で、答えの分かる読みが想定どおりに数えられるか。bigWig 3 本（合算・plus・minus）の和と向き、片方の鎖だけの検体、鎖別の無い前の結果を開き直したときも見る。
- `test_stats.R` … edgeR の結果が手順どおりの計算と一致するか、反復の無い n = 1 が legacy と同じか。
