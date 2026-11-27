[English Version](./README.md)

# performance テスト

解析を実行し、時間・メモリ・並列スケーリングを測る。
解の正しさは確かめない。合否も決めず、大きな劣化を目立たせて示す。
測った値は、同じ機械で別の版と比べたときにだけ意味を持つ。

## 実行のしかた

`benchmark` ビルドターゲットが、現在のソースと比較対象を別々のディレクトリでビルドし、同じケースを順に実行して比べる。
結果は `build/benchmark-results/` に JSON で残る。

```
make -C build benchmark                             # HEAD から到達できる最新のタグと比べる
BENCHMARK_REF=master make -C build benchmark        # 比較対象を指定する
BENCHMARK_CASE=10_contact_2tubes BENCHMARK_MODE=serial make -C build benchmark
BENCHMARK_FAIL_ON_REGRESSION=1 make -C build benchmark  # 重大な劣化でターゲットを失敗させる
```

環境変数の一覧と閾値は `benchmark.pl` にある。

## 測り方の考え方

- 両方の版に、同じ入力と同じソルバー設定を与える。版の違い以外で時間が変わらないようにするためである
- 測るのはソルバーの実行時間で、入力の準備と領域分割は含めない
- 短いケースは繰り返して中央値で比べ、すべての試行のログを残す

## ケース

`cases.json` で、`tutorial/` のケースから測るものを選び、ソルバーの設定を上書きする。
項目の意味は `benchmark.pl` にある。
ケースは、性能に効く処理（ソルバー、接触、材料の非線形など）を通り、比べられる長さで終わるものを選ぶ。
