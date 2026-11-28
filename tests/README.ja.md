[English Version](./README.md)

# テスト

FrontISTR のテストは、ソースの変更によって機能、解の正しさ、性能が損なわれていないことを確かめるためのものです。
ctest に登録したテストは、変更のたびに CI で実行されます。

## カテゴリ

テストの確認内容と合否の判定方法に応じて以下の通りディレクトリを分ける。

| ディレクトリ | 確認内容 | 合否の判定方法 |
|:--|:--|:--|
| [`unit/`](unit/README.ja.md) | 関数やモジュールの振る舞い | テストプログラム自身が判定する |
| [`feature/`](feature/README.ja.md) | 利用者から見える機能（入力の診断、リスタート、MPI での結果の再現など） | 登録済みの参照解との一致 |
| [`numerical/`](numerical/README.ja.md) | 数値解の精度や性質 | 解析解などの参照値との、許容差の範囲での一致 |
| [`performance/`](performance/README.ja.md) | 時間・メモリ・並列スケーリング | 前の版との比較（合否は決めない） |

分類は、使ったモデルや解析の種類ではなく、テストで何を確かめるかで決める。
テストが失敗したときに、何が壊れたのかをカテゴリから読み取れるようにするためである。
たとえば接触の例題で収束判定を確かめるテストは、収束判定のテストとして扱う。

feature と numerical はどちらも解析を実行するが、合否の根拠が異なる。
feature の参照解は FrontISTR 自身の出力なので、結果が以前と変わっていないことしか示せない。
解の正しさを示すには、FrontISTR とは独立した参照値と比べる numerical のテストが必要になる。

`_archive/` のケースは登録しない。

## テストを追加する場合

### 追加する基準

次の変更では、テストを追加する。

- 機能・キーワード・パラメータの追加
- 不具合の修正。不具合を再現するケースを追加し、修正前の版で失敗することも確かめる
- 要素・材料・解法の精度の主張
- 性能に影響する変更。performance で前の版と比べ、既存のケースで差が見えないときだけケースを追加する

追加するテストは、次を満たすようにする。

- 1つのケースで確かめることは1つにし、その内容を制御ファイルやプログラムの冒頭に書く
- 対象の処理を壊したときに失敗することを、一度確かめておく
- unit・feature・numerical のケースは数秒で終わる規模にする

次のケースは追加しない。

- 既存のケースと同じことしか確かめないもの
- 合否の根拠を説明できないもの
- 実行に時間のかかるもの（performance を除く）

### 追加先の選び方

追加先のカテゴリは、確かめたい内容で上の表から選ぶ。
迷いやすいのは feature と numerical で、FrontISTR とは独立した参照値と比べられるなら numerical、そうでなければ feature とする。
カテゴリの中のフォルダの選び方は、各カテゴリの README に従う。

### 参照するファイル

| ファイル | 内容 |
|:--|:--|
| 各カテゴリの README | フォルダの構成とケースの作り方 |
| `tests/test.sh` の冒頭 | ケースのフォルダに用意するファイルと、その効果 |
| `tests/compare_res.pl` の冒頭 | 参照解との比べ方 |
| `tests/compare_expected.pl` の冒頭 | numerical の `expected.txt` の書式 |
| `tests/create_reference.sh` | 参照解の作り方 |
| `tests/CMakeLists.txt` | テストを登録する条件 |
| `tests/performance/benchmark.pl` の冒頭 | ベンチマークの環境変数、`cases.json` の項目、閾値 |

## 実行方法

unit・feature・numerical のテストは ctest で実行する。
テスト名は `test_<実行モード>_<tests からの相対パス>`、ラベルは `<tests からの相対パス>,<実行モード>` とし（例：`test_serial_feature/analysis/eigen/exJ` と `feature/analysis/eigen/exJ,serial`）、`-L` でカテゴリ、フォルダ、実行モードを選べるようにする。

```
ctest                       # すべて
ctest -L '^feature/'        # カテゴリを選ぶ
ctest -L analysis/eigen     # フォルダを選ぶ
ctest -L ',serial$'         # 実行モードを選ぶ（serial / openmp / mpi / hybrid）
ctest --output-on-failure   # 失敗したテストの出力を表示する
```

`test.sh` で実行するテストは、入力と結果を `run_test/<テスト名>/<日時>/` に残す。
performance は ctest に登録せず、`benchmark` ビルドターゲットで実行する。
