[English Version](./README.md)

# numerical テスト

解析を実行して、数値解の精度や性質を FrontISTR とは独立した参照値と比べるテストです。
結果の変化を検出する feature と違い、このテストの合格は、その問題を FrontISTR が正しく解けることの根拠になります。

## 参照値

参照値には次のものを使う。

- 解析解（はり理論、Hertz の接触理論など）
- 公表されたベンチマークの目標値（NAFEMS など）
- 解が満たすべき性質（反力と荷重のつり合い、メッシュを細かくしたときの収束の次数、パッチテストなど）

ほかのソフトウェアで解いた値は、許容差の根拠を示せないため参照値に使わない。

## フォルダの構成

- 問題ごとに `<解析の種類>/<問題>/` のフォルダを作る。解析の種類は `static`、`eigen`、`dynamic`、`heat` などとする。
- 問題の名前は物理を表す英語とし（例：`cantilever_tip_load`）、確立したベンチマークはその番号とする（例：`nafems_le1`）。
- 形状、境界条件、荷重、材料が異なれば参照値も変わるので、別の問題とする。
- 要素とメッシュの細かさだけが異なるものは、同じ問題の変種とする。変種のメッシュには要素番号で名前を付け、メッシュの細かさを変えて並べるときは `361_h1.msh`、`361_h2.msh` のように段階を付ける。
- 線形ソルバーだけを変えたケースは、numerical には置かず `feature/solver/` に置く。

```
numerical/static/cantilever_tip_load/
  expected.txt         参照値と許容差
  361.msh  361.cnt     変種
  741.msh  741.cnt
  ...
```

## expected.txt

問題ごとに、比べる値を `expected.txt` に書く。次は `static/cantilever_tip_load/expected.txt` を簡略化したものである。

```
# Cantilever, L = 10, b = h = 1, E = 4000, tip load P = 1
#   delta = P L^3 / (3 E I) = 1.0
# Shear adds 0.8 % to the solid elements; 2 % covers it and the discretization error.
#
# variant  step  item            at      reference  tolerance
6??        1     DISPLACEMENT.3  maxabs  1.0        0.1%
3??        1     DISPLACEMENT.3  maxabs  1.0        2%
```

- コメント以外の1行が1つの比較で、列は左から変種・ステップ・量・場所・参照値・許容差である。`3??` は名前が3で始まる変種、`maxabs` は全節点での絶対値の最大を表す。書式の詳細は `tests/compare_expected.pl` の冒頭にある。
- 冒頭のコメントには、問題の条件、参照値の式と出典、許容差の大きさの理由を書く。理由のない許容差では、テストが何を保証するのか分からない。
- 参照値に届かない変種（粗いメッシュの低次要素など）は、許容差を広げて含めない。メッシュを細かくするか、feature で扱う。
- 参照解（res）は置かない。合否は `expected.txt` だけで決める。結果の変化を検出するケースは feature に置く。

## ドキュメントとの対応

frontistr_documents の検証の章で、ここにある問題を1つずつ説明する。
問題の背景、図、変種ごとの結果はそちらに書く。
