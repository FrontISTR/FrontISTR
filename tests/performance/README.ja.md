[English Version](./README.md)

# performance テスト

解析を実行して、時間・メモリ・並列スケーリングを測るテストです。
解の正しさは確かめず、合否も決めません。別の版と比べて大きな劣化があれば、それを目立たせて示します。
測定値は、同じ計算機で別の版と比べたときにだけ意味を持ちます。

## 実行方法

`benchmark` ビルドターゲットで実行する。現在のソースと比較対象の版をそれぞれビルドし、同じケースを実行して比べる。
結果は `build/benchmark-results/` に JSON で出力される。

```
make -C build benchmark                                   # 直近のタグと比べる
BENCHMARK_REF=master make -C build benchmark              # 比較対象の版を指定する
BENCHMARK_CASE=10_contact_2tubes make -C build benchmark  # ケースを選ぶ
BENCHMARK_FAIL_ON_REGRESSION=1 make -C build benchmark    # 重大な劣化でターゲットを失敗させる
```

環境変数、`cases.json` の項目、劣化と判定する閾値は `benchmark.pl` の冒頭にある。

## 測定の方法

- 両方の版に同じ入力と同じソルバー設定を与え、版の違い以外で時間が変わらないようにする。
- ソルバーの実行時間を測る。入力の準備と領域分割の時間は含めない。
- 短いケースは複数回実行し、中央値で比べる。

## ケース

- 測定するケースは `cases.json` で `tutorial/` から選び、必要に応じてソルバーの設定を上書きする。
- ソルバー、接触、非線形材料など、性能に影響する処理を通るケースを選ぶ。
