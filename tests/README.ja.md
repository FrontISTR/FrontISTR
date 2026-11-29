[English Version](./README.md)

テストの実行方法
-----------------

[ctest][ctest]を使います。
FrontISTRプロジェクト自体を[cmake][cmake]で次の様にビルドしたと想定します

```
git clone https://gitlab.com/FrontISTR-Commons/FrontISTR
cd FrontISTR   # このディレクトリの事を以降 FRONTISTR_HOME と呼びます
cmake . -Bbuild
cmake --build build/ -j $(nproc)
```

これで `${FRONTISTR_HOME}/build` 以下に `fistr1` 等の実行バイナリが生成されています。
この状態で

```
cd build/
ctest
```

これで全てのテストが実行されます。

### テストのラベル

テストはラベルによって管理されていて、並列化について以下のラベルが存在します

ラベルはビルド種別ではなく実行モードを表します。CMakeは `WITH_MPI` と
`WITH_OPENMP` に応じて実行可能なモードだけを登録し、`serial` は常に登録します。
`with_mumps/*` と `with_mkl/*` は対応するソルバが有効な場合だけ登録します。
非MPIビルドではシリアル版MUMPS、`with_mkl/*` のMPI実行ではCluster PARDISOを
確認します。`with_refiner/*` はREVOCAP_Refinerが有効な場合（`WITH_REFINER`）
だけ登録します。`unit/saamg` はSA-AMG前処理の各処理を `fistr1` を介さずに確かめる
単体テストで、LAPACKが有効（`WITH_LAPACK`）でWindows向けでないビルドだけ登録します。
1プロセスで実行するテストなので、登録するモードは `serial` と `openmp` だけです。
`unit/directmf` はDIRECTmfソルバの単体テストで、同じ条件で登録します。
ただしMPIのテスト `mpi` はMPIありのビルドの全モードに登録し、
`mpi` モードでは4プロセスで実行する `mpi_np4` も登録します。
`unit/input` は `analysis/inp/standalone_static` のメッシュに解析条件を書き足した
inpファイルで `fistr1` を実行し、停止すべき入力を含めて入力の診断を確かめるテストで、
すべてのビルドの `serial` に登録します。
`unit/curing` は硬化材料の反応速度式の積分を解析解と比べる単体テストで、
すべてのビルドの `serial` と `openmp` に登録します。
CTestは実行時にライブラリを検出せず、生成済みのテスト一覧を使うため、
ビルド設定を変更した場合はCMakeを再実行してください。

| label | OpenMP | MPI |
|:------|:------:|:---:|
|serial | OFF    | OFF |
|openmp | ON     | OFF |
|mpi    | OFF    | ON  |
|hybrid | ON     | ON  |

これらのラベルが付いたテストだけを実行するには例えば

```
ctest -L mpi
```

の様に `-L` (`--label-regex`) を付けて実行します。

テストには並列化に関するものの他に以下に説明するように `target` によるものがあります。
テストは下記の節で説明されているように [cmake][cmake] によって自動的に追加されますが、
例えば `${FRONTISTR_HOME}/tests/analysis/eigen/exJ/` ディレクトリにあるテストには
`${FRONTISTR_HOME}/tests/` からの相対パスをそのまま文字列として用いて `analysis/eigen/exJ` というラベルを付けます
このディレクトリにあるテストだけを実行するには次の様にします

```
ctest -L analysis/eigen/exJ
```

また `-L` は部分マッチで選択出きるので、

```
ctest -L analysis
```

とすれば `${FRONTISTR_HOME}/tests/analysis` 以下の全てのテストを実行します。
　
### 出力の調整

`ctest` の一般的な使い方として、

```
ctest -V
```

は全ての出力を表示、

```
ctest --output-on-failure
```

は失敗したテストの結果のみ出力を表示します。詳しくは `ctest -h` を確認してください。

ベンチマーク
------------

`benchmark` ビルドターゲットは、現在のソースと比較対象を別々のビルド
ディレクトリでビルドし、4つのtutorialを実行して、比較結果を
`build/benchmark-results/` 以下のJSONへ保存します。各リビジョンには一時
worktreeを使い、未コミットの変更があれば現在の作業ツリーを測定して、その
状態をJSONに記録します。両バイナリには同じ現行tutorial入力とソルバ設定を
使用します。回帰CTestは実行しません。計測は入力準備、MPI領域分割、求解、
出力を含む実時間です。正常完了を確認しますが、参照解との比較は行いません。
管理スクリプトはPerlのコアモジュールだけを使用します。Perlは既存テストの
`compare_res.pl` でも使用されています。

```
make -C build benchmark
BENCHMARK_REF=v5.5.0 make -C build benchmark
BENCHMARK_REF=master make -C build benchmark
BENCHMARK_CASE=10_contact_2tubes BENCHMARK_MODE=serial make -C build benchmark
```

比較対象のデフォルトは、現在のHEADから到達可能な最新タグです。両コミット
には、起動元ビルドのCMakeキャッシュにある内部変数以外の全項目（コンパイラ、
フラグ、依存ライブラリのパス、プロジェクトオプションなど）を同じように適用
します。追加のconfigure引数は `BENCHMARK_CMAKE_ARGS` で指定できます。

コミットと環境フィンガープリントが一致すれば、以前の結果をbaselineとして
利用できます。

```
BENCHMARK_REF=v5.5.0 \
BENCHMARK_BASELINE_JSON=build/benchmark-results/previous.json \
make -C build benchmark
```

大きな性能劣化は強調表示しますが、デフォルトではターゲットを失敗させません。
重大な劣化を失敗にするには `BENCHMARK_FAIL_ON_REGRESSION=1` を指定します。
実行失敗は常にターゲットを失敗させます。

対象は `19_conrod`（CG/ML）、`15_eigen_spring`（MUMPS）、
`10_contact_2tubes`（CG/SSOR）、`05_plastic_cylinder`（既存のCG/SSOR）です。
ソルバ設定の変更は作業用コピーだけに適用します。全4件にはMLとMUMPSが必要です。
無効なライブラリを必要とするケースは理由を表示して省略します。
`BENCHMARK_CASE` で1件を明示選択した場合は、必要なライブラリが無効なら失敗します。
`BENCHMARK_MODE` はserial/openmp/mpi/hybrid
を指定でき、省略時はビルドモードに従います。プロセス数・スレッド数は各1または2です。
ソルバと領域分割にはそれぞれ180秒のタイムアウトを設けます。

GitLab CIではUbuntu 24.04の4ビルド成果物を再利用し、比較元も同じ4構成でビルドします。
有効な9通りのビルド×実行モードを各1ジョブに展開します。serial/openmpビルドは
2tubesと塑性円柱、ML・MUMPSが有効なmpi/hybridビルドは4ケースすべてを実行し、
計測は合計9ジョブで、各ジョブ内の2〜4ケースは順に測定します。
MPI実行では各tutorialのメッシュを2領域に分割し、
OpenMP実行では2スレッドを使います。
各ジョブ内では旧版→新版を同じRunner上で順に測定し、JSONと実行ログを保存します。
通常の回帰テストのビルドマトリクスは従来通りです。
　
テストの追加方法
-----------------

テストは [cmake][cmake] が `${FRONTISTR_HOME}/tests/` ディレクトリ以下にあるメッシュデータ(`*.msh`、または `TYPE=INP` で読む `*.inp`)を自動的に走査して、
発見したものを自動的に登録します。
このテストは信頼できるリファレンスと現在のソースコードに基づく `fistr1` での計算結果を比較して、
それが十分に小さいかどうかを判定します。

したがって、テストを新たに追加するには

1. `${FRONTISTR_HOME}/tests` 以下に新たにディレクトリを作成する
    - analysis, lib, solver配下に作成されたディレクトリは常にテスト実行対象となります
    - with_[mkl|mumps|ml]配下に作成されたディレクトリはcmakeオプション-DWITH_[MKL|MUMPS|ML]がONのときにテスト実行対象となります
    - _archive配下に作成されたディレクトリはテスト対象に含まれません
2. `*.msh` ファイル（または `*.inp` ファイル）、`*.cnt` ファイルを追加する
    - 同名の `*.cnt` ファイルが無い `*.inp` ファイルは、そのファイル自体を解析制御ファイルとして実行します
3. `${FRONTISTR_HOME}/tests/create_reference.sh` でリファレンスデータを生成する
4. 計算結果が妥当かどうかを手動で確認する

というプロセスを経ます。

`create_reference.sh` の実行には`${FRONTISTR_HOME}/build/fistr/fistr1`をデフォルトで利用しますので事前にビルドが必要です。
`create_reference_docker.sh` の実行にはFrontISTRの公式リリースのコンテナイメージを用いるので
[Docker][docker] の実行権限が必要です。

### 周波数応答解析のテスト

周波数応答解析（`!SOLUTION,TYPE=DYNAMIC` で `!DYNAMIC` の1行目第2項が `2`）は、
先に実行した固有値解析の固有モードを重ね合わせて応答を求めます。
`<メッシュ名>.msh` と同じディレクトリに `<メッシュ名>_eigen.cnt` を置くと、
`test.sh` と `create_reference.sh` は周波数応答解析の前に固有値解析を実行し、
その出力を次のように受け渡します。

| 受け渡すもの | ファイル名 |
|:-------------|:-----------|
| 固有値（ログ）       | `eigen_0.log` |
| 固有ベクトル（結果） | `<メッシュ名>_eigen.res` |
| 時刻歴の出力先       | `<メッシュ名>_dyna.res` |

したがって `<メッシュ名>.cnt` の `!EIGENREAD` にはログファイルとして `eigen_0.log` を指定します。
リファレンスとの比較は、周波数掃引の結果 `<メッシュ名>.res.0.*` と
時刻歴の結果 `<メッシュ名>_dyna.res.0.*` の両方について行われます。

`${FRONTISTR_HOME}/tests/analysis/freq` 配下のテストは、変化させる条件ごとにディレクトリを分けています。
テストケースを追加するときは、確認したい条件のディレクトリに追加し、
それ以外の条件は下記の基準構成のままにすることで、変化させた条件の影響だけが現れるようにします。

| ディレクトリ | 変化させる条件 | ケース |
|:-------------|:---------------|:-------|
| `element`  | 要素タイプ | `FQ341` `FQ342` `FQ351` `FQ352` `FQ361` `FQ362` |
| `load`     | `!FLOAD`   | `FQL01` 実部、`FQL02` 虚部、`FQL03` 複数群・複数自由度の複素荷重、`FQL04` 面群への面荷重 |
| `boundary` | `!BOUNDARY`、`!FACCELERATION` | `FQB01` 片持ち、`FQB02` すべり支持を追加、`FQB03` 両端拘束、`FQB04` 片持ちの自由端に加速度入力、`FQB05` 片持ちの固定端に加速度入力（支持点加振） |
| `modal`    | 減衰とモード範囲 | `FQM01` 質量比例減衰、`FQM02` 質量+剛性比例減衰、`FQM03` `!EIGENREAD` を2次モードから |
| `output`   | `!OUTPUT_RES` | `FQO01` 節点ひずみと主値、`FQO02` 要素値 |

基準構成は、361要素の 1.0 x 0.2 x 0.1 の片持ちはりを `FIX` で固定し、
`LOADP` にz方向の荷重を与え、5モード、レイリー減衰 alpha=0・beta=1.0E-4、
250Hzまでを5点で掃引するものです。

応答は複素数なので、結果ファイルの各項目はラベルに `_real`・`_imag` を付けて2組出力されます。


[cmake]: https://cmake.org/cmake/help/latest/manual/cmake.1.html
[ctest]: https://cmake.org/cmake/help/latest/manual/ctest.1.html
[docker]: https://www.docker.com/
