[English Version](./README.md)

# performance テスト

時間・メモリ・並列スケーリングを測り、別の版と比べる。
解の正しさは見ない。合否も出さず、大きな劣化を目立たせる。

## 実行のしかた

```
make -C build benchmark                                   # 直近のタグと比べる
BENCHMARK_REF=master make -C build benchmark              # 比べる版を指定する
BENCHMARK_CASE=10_contact_2tubes make -C build benchmark  # ケースを選ぶ
BENCHMARK_FAIL_ON_REGRESSION=1 make -C build benchmark    # 重大な劣化で失敗させる
```

2つの版を別々にビルドし、同じケースを実行して比べる。結果は `build/benchmark-results/` に JSON で残る。
環境変数、`cases.json` の項目、閾値は `benchmark.pl` の冒頭にある。

## 測り方

- 両方の版に、同じ入力とソルバー設定を与える
- 測るのはソルバーの実行時間（入力の準備と領域分割は除く）
- 短いケースは繰り返し、中央値で比べる

## ケース

`cases.json` で、`tutorial/` から測るケースを選ぶ。ソルバーの設定もここで上書きする。
選ぶのは、性能に効く処理（ソルバー、接触、非線形材料など）を通るケースである。
