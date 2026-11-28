[English Version](./README.md)

# numerical テスト

解の精度や性質を、FrontISTR の外から持ってきた参照値と比べて確かめる。
通れば、その問題を FrontISTR が正しく解けている根拠になる。

## 参照値

参照値にしてよいのは次の3つである。

- 解析解（はり理論、Hertz の接触理論など）
- 公表されたベンチマークの目標値（NAFEMS など）
- 解が満たすべき性質（つり合い、メッシュ収束の次数、パッチテストなど）

ほかのソフトで解いた値は使わない。

## 構成

```
numerical/<解析の種類>/<問題>/
  expected.txt                    参照値と許容差
  <要素番号>.msh, .cnt            変種
  <要素番号>_h<段階>.msh, .cnt    メッシュの細かさを変えた変種
```

例：`numerical/static/cantilever_tip_load/361.msh`

- 解析の種類：`static`、`eigen`、`dynamic`、`heat` など
- 問題の名前：物理を表す英語（例：`cantilever_tip_load`）。ベンチマークは番号（例：`nafems_le1`）

参照値が変わるなら、別の問題にする（形状、境界条件、荷重、材料）。
近似のしかただけが変わるなら、同じ問題の変種にする（要素、メッシュ、ソルバー）。

## expected.txt

`static/cantilever_tip_load/expected.txt` を短くしたもの：

```
# Cantilever, L = 10, b = h = 1, E = 4000, tip load P = 1
#   delta = P L^3 / (3 E I) = 1.0
# Shear adds 0.8 % to the solid elements; 2 % covers it and the discretization error.
#
# variant  step  item            at      reference  tolerance
6??        1     DISPLACEMENT.3  maxabs  1.0        0.1%
3??        1     DISPLACEMENT.3  maxabs  1.0        2%
```

1行が1つの比較である。`3??` は名前が3で始まる変種、`maxabs` は絶対値の最大を表す。
書式の詳細は `tests/compare_expected.pl` の冒頭にある。

冒頭のコメントには、参照値の式と出典、許容差の理由を書く。
理由のない許容差は、広げればいつでも通ってしまう。

参照値に届かない変種は、許容差を広げて入れない。メッシュを細かくするか、feature に置く。

## 参照解（res）

res も置けば、feature と同じく結果の変化も見つけられる。

## ドキュメント

frontistr_documents の検証の章で、ここの問題を1つずつ説明する。図や変種ごとの結果はそちらに書く。
