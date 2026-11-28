[English Version](./README.md)

# performance テスト

解析を実行して、時間・メモリ・並列スケーリングを測る。
解が正しいかどうかは確かめず、合否も決めない。別の版と比べて大きな劣化があれば、それが目立つように示す。
測った値は同じ機械で別の版と比べたときにだけ意味を持つ。

## 実行のしかた

`benchmark` ビルドターゲットを使う。現在のソースと比較する版をそれぞれビルドし、同じケースを実行して比べる。
結果は `build/benchmark-results/` に JSON で残る。

```
make -C build benchmark                                   # 直近のタグと比べる
BENCHMARK_REF=master make -C build benchmark              # 比べる版を指定する
BENCHMARK_CASE=10_contact_2tubes make -C build benchmark  # ケースを選ぶ
BENCHMARK_FAIL_ON_REGRESSION=1 make -C build benchmark    # 重大な劣化でターゲットを失敗させる
```

環境変数、`cases.json` の項目、劣化と判定する閾値は `benchmark.pl` の冒頭にまとめてある。

## 測り方

版の違い以外で時間が変わらないように、両方の版に同じ入力と同じソルバー設定を与える。
測るのはソルバーの実行時間で、入力の準備や領域分割の時間は含めない。短いケースは数回繰り返し、中央値で比べる。

## ケース

測るケースは `cases.json` で `tutorial/` から選び、必要ならソルバーの設定を上書きする。
ソルバー、接触、材料の非線形など、性能に効く処理を通るケースを選ぶ。
