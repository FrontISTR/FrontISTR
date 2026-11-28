[English Version](./README.md)

# feature テスト

fistr1 などを実行して、利用者から見える機能が仕様どおりに動くことを確かめるテストです。
入力の診断、リスタート、MPI での結果の再現もここに含めます。

## 合否の決め方

- fistr1 が正常に終了し、結果が登録済みの参照解と一致すれば合格とする。比較方法は `tests/compare_res.pl` の冒頭にある。
- 参照解は FrontISTR 自身の出力なので、登録するときに結果の妥当性を人が確認する。確認の方法（手計算、理論値との比較など）は制御ファイルの冒頭に書く。
- 参照解を作り直すのは、結果が変わった理由を説明できる場合に限る。

## フォルダの構成

フォルダは FrontISTR のソースの構成に対応させる。ソースを変更したときに、確かめるべきケースをフォルダからたどれるようにするためである。

| フォルダ | 対応するソース | 確かめる機能 |
|:--|:--|:--|
| `analysis/` | `fistr1/src/analysis/` | 解析の種類ごとの機能 |
| `lib/` | `fistr1/src/lib/` | 要素と材料 |
| `solver/` | `hecmw1/src/solver/` | 線形ソルバー |
| `input/` | `fistr1/src/common/` | 入力ファイルの診断 |

特定のライブラリを必要とする機能は `with_<ライブラリ名>/`（`with_mkl/` など）に分ける。
これらはそのライブラリを有効にしたビルドでだけ登録される。

## ケースの作り方

- ケースのフォルダにメッシュと制御ファイルを用意すると、`tests/test.sh` がメッシュごとに fistr1 を実行して参照解と比べる。参照解は `tests/create_reference.sh` で作る。
- リスタートなど実行方法を変えるときは、決まった名前のファイルをケースのフォルダに追加する。使えるファイルとその効果は `tests/test.sh` の冒頭に一覧がある。新しい実行方法が必要なときは、ケース専用のスクリプトを書かずに、この一覧にファイルを1つ加える。
- 条件を変えたケースは、基準のケースから1つの条件だけを変えて作る。`analysis/freq/` は条件ごとにフォルダを分けた例である。

リスタートを確かめるケースの例を示す。
`_half.cnt` と `_restart.cnt` があると、通常の実行に加えてリスタートを挟んだ実行も行い、同じ参照解と比べる。

```
analysis/interaction/contact_restart_fric/
  contact_restart_fric.msh
  contact_restart_fric.cnt
  contact_restart_fric.res.0.*          参照解
  contact_restart_fric_half.cnt         途中まで解いてリスタートファイルを書く
  contact_restart_fric_restart.cnt      リスタートファイルを読んで続きを解く
```
