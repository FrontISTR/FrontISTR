[English Version](./README.md)

# feature テスト

fistr1 などを実行し、利用者から見える機能を確かめる。

## 合否

fistr1 が正常に終わり、結果が参照解と一致すれば合格とする。

参照解は FrontISTR 自身の出力である。登録するときに、人が結果の妥当さを確かめる。
どう確かめたか（手計算、理論値など）は、制御ファイルの冒頭に書く。
参照解を作り直すのは、結果が変わった理由を説明できるときだけにする。

## 構成

フォルダは FrontISTR のソースの構成に合わせる。変えたソースから、確かめるケースを探せるようにするためである。

| フォルダ | ソース | 内容 |
|:--|:--|:--|
| `analysis/` | `fistr1/src/analysis/` | 解析の種類ごとの機能 |
| `lib/` | `fistr1/src/lib/` | 要素と材料 |
| `solver/` | `hecmw1/src/solver/` | 線形ソルバー |
| `input/` | `fistr1/src/common/` | 入力ファイルの診断 |

特定のライブラリが要る機能は、`with_<ライブラリ名>/` に置く（`with_mkl/` など）。
そのライブラリを有効にしたビルドでだけ登録される。

## ケースの作り方

フォルダにメッシュと制御ファイルを置くと、`tests/test.sh` がメッシュごとに fistr1 を実行し、参照解と比べる。

```
analysis/interaction/contact_restart_fric/
  contact_restart_fric.msh
  contact_restart_fric.cnt
  contact_restart_fric.res.0.*          参照解（tests/create_reference.sh で作る）
  contact_restart_fric_half.cnt         途中まで解き、リスタートファイルを書く
  contact_restart_fric_restart.cnt      それを読んで続きを解く
```

実行のしかたは、この `_half.cnt` と `_restart.cnt` のように、決まった名前のファイルを置いて変える。
この例では、通常の実行のあとにリスタートでも解き、同じ参照解と比べる。
置けるファイルの一覧は `tests/test.sh` の冒頭にある。
足りないときは `test.sh` に足す。ケースごとのスクリプトは書かない。

条件を変えたケースは、基準のケースから1つだけ変える。`analysis/freq/` がその例である。
