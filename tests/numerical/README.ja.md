[English Version](./README.md)

# numerical テスト

解析を実行して、数値解の精度や性質を FrontISTR の外から持ってきた参照値と比べる。
テストが通れば、その問題を FrontISTR が正しく解けることの根拠になる。
この点で、結果の変化を見つけるための feature とは役割が違う。

## 参照値にできるもの

参照値には次のものを使う。

- 解析解（はり理論、Hertz の接触理論など）
- 公表されたベンチマークの目標値（NAFEMS など）
- 解が満たすべき性質（反力と荷重のつり合い、メッシュを細かくしたときの収束の次数、パッチテストなど）

ほかのソフトウェアで解いた値は、許容差の根拠を示せないので参照値にしない。

## 構成

問題ごとにフォルダを作り、`<解析の種類>/<問題>/` に置く。次は片持ちはりの先端荷重の問題である。

```
numerical/static/cantilever_tip_load/
  expected.txt         参照値と許容差
  361.msh  361.cnt     変種（要素番号で名前を付ける）
  741.msh  741.cnt
  ...
```

解析の種類は `static`、`eigen`、`dynamic`、`heat` などとする。
問題の名前は物理を表す英語にし（例：`cantilever_tip_load`）、確立したベンチマークはその番号を名前にする（例：`nafems_le1`）。

形状、境界条件、荷重、材料が変われば参照値も変わるので、別の問題にする。
要素、メッシュの細かさ、ソルバーのように近似のしかただけが変わるものは、同じ問題の中の変種にする。
メッシュの細かさを変えて並べるときは、`361_h1.msh`、`361_h2.msh` のように段階を添える。

## expected.txt

問題のフォルダには比べる値を書いた `expected.txt` を置く。次は `static/cantilever_tip_load/expected.txt` を短くしたものである。

```
# Cantilever, L = 10, b = h = 1, E = 4000, tip load P = 1
#   delta = P L^3 / (3 E I) = 1.0
# Shear adds 0.8 % to the solid elements; 2 % covers it and the discretization error.
#
# variant  step  item            at      reference  tolerance
6??        1     DISPLACEMENT.3  maxabs  1.0        0.1%
3??        1     DISPLACEMENT.3  maxabs  1.0        2%
```

コメント以外の1行が1つの比較で、列は左から変種・ステップ・量・場所・参照値・許容差である。
`3??` は名前が3で始まる変種を、`maxabs` は全節点での絶対値の最大を表す。書式の詳細は `tests/compare_expected.pl` の冒頭にある。

冒頭のコメントには、問題の条件、参照値を導いた式と出典、許容差をその大きさにした理由を書く。
理由のない許容差は、広げればいつでも通ってしまうからである。

粗いメッシュの低次要素のように参照値に届かない変種は、許容差を広げて入れるのではなく、メッシュを細かくするか feature に置く。

## 参照解との併用

問題のフォルダに参照解（res）も置けば、feature と同じように結果の変化も検出できる。

## ドキュメントとの対応

frontistr_documents の検証の章では、ここにある問題を1つずつ説明する。
問題の背景や図、変種ごとの結果の一覧はそちらに書く。
