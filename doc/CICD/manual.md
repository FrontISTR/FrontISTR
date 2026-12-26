# FrontISTR CD/CI マニュアル

## 概要

GitLabを使用して、FrontISTRプロジェクトに対して包括的なCI/CD（継続的インテグレーションと継続的デリバリー）環境が構築されている。
この環境は、コードの変更ごとにソフトウェアのビルド、テスト、パッケージング、ドキュメント作成、そしてリリースまでの一連のプロセスを自動化している。
以下に、このCI/CD環境の概要を簡潔に説明する。

### ビルド環境の準備
<dl>
  <dt>Dockerイメージの作成と保管：</dt>
  <dd>GitLabのコンテナレジストリに、ビルド環境として利用される複数のDockerイメージが保存されている。
      これらのイメージは、異なるバージョンのUbuntuやライブラリを基盤とし、それぞれ到底のビルドタスクに適合するように構成されている。</dd>
</dl>

### CI/CDのフロー
<dl>
  <dt>ビルドステージ：</dt>
  <dd>Merge Requestでの手動の開始、masterとタグへのpush、日次・週次のスケジュールで、Dockerイメージを利用してプロジェクトのビルドが実行される。
      ビルド結果はアーティファクトとして保存され、後続のステージで利用される。</dd>
  <dt>テストステージ：</dt>
  <dd>ビルド結果に対して、様々なテストケールが実行される。
      これにより、変更がプロジェクトの安定性や互換性に影響を与えないことが確認される。</dd>
  <dt>ドキュメント生成：</dt>
  <dd>doxygenを利用し、APIドキュメントが自動生成される。
      これに加えて、マニュアルのリダイレクト設定も行われる。</dd>
  <dt>パッケージング：</dt>
  <dd>Debianパッケージ、Dockerコンテナ、Windowsバイナリが生成され、それぞれ適切な場所に保存される。</dd>
  <dt>デプロイ：</dt>
  <dd>上記のすべてのステージを経た後、成果物がGitLab Pagesを通じてWeb上に公開される。
      これにより、ユーザーは新しいバージョンのFrontISTRを容易に入手できる。</dd>
</dl>

### Webサーバーにおける定期更新
* Webサーバー上では、crondを利用して定期的にFrontISTRリポジトリがpullされ、新たなタグが存在すれば、パッケージングプロセスが実行される。
  これにより、ダウンロードリストも自動で更新される。

このようにして、FrontISTRの開発プロセス全体が、効率的で一貫性のある方法で、自動化されている。
これにより開発者はコードの品質向上に集中でき、ユーザーには安定したソフトウェアが提供される。


## gitlabでやっていることの詳細

### ビルド環境となるDockerイメージの保管
* イメージの作成、gitlabのコンテナレジストリへのpushは各Makefileでローカルから行える(pushにはDeveloper以上の権限が必要)。パッケージの更新があったときなどに限りたまにmakeすればよい。
  * docker/ci/Makefile
  * docker/binary/x86_64-w64-mingw32/Makefile
* 各イメージがCI/CDにおいてビルド環境として利用される。
* docker/ci
  * CIの中でのビルド環境となるDockerイメージを作成するためのディレクトリ
  * Makefile
    * make allでruntime, build, documentのDockerイメージがビルドされる
    * runtime と build は、{metis5(無印), metis4} と ubuntu2204, metis5 と {ubuntu2404, ubuntu2604} の組合せで、各4つのイメージを作成
  * Dockerfile.ubuntu2204
    * 環境を構築するための手順が記載されている
    * x86_64環境ではMKLをインストール、その他の環境ではOpenBLASをインストール
  * runtimeイメージ
    * fistr1, hecmw_part1などの実行時に必要な依存ライブラリのみをインストールしたubuntu環境
    * CIのdocker/fistr1の配布用イメージ作成に利用される
    * {metis5 & ubuntu2204} 以外は使われていない
  * buildイメージ
    * FrontISTRのビルドに必要なコンパイラ等の開発ツール、ライブラリ、へッダー等をインストールしたubuntu環境
    * runtimeイメージをベースとして、差分を追加インストールする形で作成される
    * CIのbuildやdocker/fistr1のビルド環境として利用される
  * build-metis4イメージ
    * buildでmetisをv4にしたもの
    * metis4のダウンロードURL([https://github.com/CIBC-Internal/metis-4.0.3.git](https://github.com/CIBC-Internal/metis-4.0.3.git))は非公式のものなので、リンク切れに注意
    * CIの中では使われていない
  * documentイメージ
    * doxygen実行用に必要なツールをインストールしたubuntu環境
* docker/binary/x86_64-w64-mingw32
  * Ubuntu上でWindowsバイナリをビルドするための、クロスコンパイル環境のDockerイメージを作成するためのディレクトリ
  * Makefile
    * serial と thread の共通イメージ (base:serial, base:thread) の作成
    * serial, thread, process, hybrid の各サブディレクトリでのmake
  * Dockerfile
    * 共通イメージの作成方法を記述
  * serial, thread
    * MPI並列なしの場合のビルド環境イメージ作成
    * {openblas, mkl} と {デフォルト, trilinosをv12にしたもの, metisをv4にしたもの} の各組合せで作成
  * process, hybrid
    * MPI並列ありの場合のビルド環境イメージ作成
    * {msmpi, impi} と {openblas, mkl} と {デフォルト, trilinosをv12にしたもの, metisをv4にしたもの} の各組合せについて作成
  * 作った全てのイメージを実際にCIの中で使っているわけではない。 実際に使われているのは以下の3つ：
    * thread:openblas
    * hybrid:msmpi_openblas
    * hybrid:impi_mkl
  * metis4のダウンロードURL([https://github.com/mfem/tpls/raw/gh-pages/metis-4.0.3.tar.gz](https://github.com/mfem/tpls/raw/gh-pages/metis-4.0.3.tar.gz))は非公式のものなので、リンク切れに注意


### パイプラインで実行されること
.gitlab-ci.yml に記述されている (全部で20分ぐらいかかる)

* パイプラインが起動する場面
  * Merge Requestの作成・更新：自動では何も動かない。開始を待つパイプラインが用意されるだけで、ジョブは手動で始める。レビューが済んでからマージの前に1回、Pipelines → Run pipeline でパイプラインを作り直し、手動ジョブ start/ubuntu2404 でUbuntu 24.04のビルドとテストを起動する。最新のコミットでこれが成功するまで、マージできない。Ubuntu 22.04・26.04とベンチマークは任意で、手動ジョブ start/ubuntu2204・start/ubuntu2604・start/benchmark で起動する（ベンチマークには start/ubuntu2404 も要る）。メンバー以外のforkからのMerge Requestではパイプラインが用意されないが、起動のしかたは同じ（手順は CONTRIBUTING.md）
  * masterへのpush（マージを含む）：Ubuntu 24.04のserialのビルドとテストを1本ずつ行う（Quick test）
  * 日次のスケジュール（Daily build）では、Ubuntu 22.04・24.04・26.04の各4構成をビルドし、その成果物で回帰テストを実行する。全27ジョブの合格を確認してから、開発版のパッケージ・Dockerイメージ・Doxygenドキュメントを公開する
  * 週次のスケジュール（Weekly test）では、Ubuntu 24.04で対象と比較先を各4構成ビルドし、ベンチマーク9ジョブを実行する。回帰テストや公開は行わない
  * タグへのpush：pages以外の下のジョブをすべて行う
  * 手動（New pipeline）でmasterを選んだとき：下のジョブをすべて行い、公開もする。定期実行が使えないときの復旧に使う
  * master以外のブランチ（fugakuなどの長く使うブランチも含む）へのpushでは起動しない。要るときは Build → Pipelines → New pipeline でブランチを選ぶ

* ジョブの選び方
  * `workflow:rules` が、場面ごとに `PIPELINE_JOBS`（動かすジョブの組）と `PIPELINE_NAME`（パイプラインの名前）を決める。各ジョブの `rules` は `PIPELINE_JOBS` を見る
  * ジョブを足すときは `rules` を必ず付ける。付けないと、Merge Requestでは動かず、更新確認だけのパイプラインや簡易テストでは動いてしまう
  * Merge Requestで動かすビルドを足すときは、`needs` に `start/*` のジョブを `optional: true` で指定する。`.build` と `.benchmark-build` は `needs: []` なので、指定しないと手動の開始を待たずに動く
  * 週次の `PIPELINE_JOBS` は `benchmark` のみ。ベンチマークに必要な `build/ubuntu2404` もこの条件で起動する

* 補足情報
  * artifacts で指定したパスは、そのジョブの成果物として保存される。
    * 参考: GitLab Docsの[Job artifactsに関する記述](https://docs.gitlab.com/ee/ci/jobs/job_artifacts.html)
      > Jobs downloads all artifacts from the completed jobs in previous stages by default.
  * needsで指定したジョブの artifacts は複製されて受け継がれる。
    * 参考：GitLab Docsの[needsに関する記述](https://docs.gitlab.com/ee/ci/yaml/?query=needs)
      > When a job uses needs, it no longer downloads all artifacts from previous stages by default,
      > because jobs with needs can start before earlier stages complete.
      > With needs you can only download artifacts from the jobs listed in the needs configuration.
* build
  * Dockerイメージ(build:ubuntu2204, build:ubuntu2404 or build:ubuntu2604) の中でmakeする。
    * build ディレクトリをアーティファクトとして残す。
  * build/{serial,openmp,mpi,hybrid}/{ubuntu2204,ubuntu2404,ubuntu2604} (4x3=12種類)
    * 以上12個のジョブを動かす。
    * それぞれ対応するdockerイメージを利用する。
* test
  * Dockerイメージ(build:ubuntu2204, build:ubuntu2404 or build:ubuntu2604) の中でテストを実施する。
  * test/serial/serial/{ubuntu2204,ubuntu2404,ubuntu2604} (3通り)
  * test/openmp/{serial,openmp}/{ubuntu2204,ubuntu2404,ubuntu2604} (6通り)
  * test/mpi/{serial,mpi}/{ubuntu2204,ubuntu2404,ubuntu2604} (6通り)
  * test/hybrid/{serial,openmp,mpi,hybrid}/{ubuntu2204,ubuntu2404,ubuntu2604} (12通り)
    * 以上27個のジョブを動かす。
    * それぞれ対応するdockerイメージを利用する。
    * needs で対応する build ジョブを指定している。
      * 対応する build ジョブのあとに実行される。
      * アーティファクトに build ステージの成果物があるのでそれを利用しテストを行う。
  * テストの詳細は[tests/README.ja.md](https://gitlab.com/FrontISTR-Commons/FrontISTR/-/blob/master/tests/README.ja.md?ref_type=heads)
* document
  * doxygen
    * APIドキュメントの生成
    * アーティファクトの public/doxygen ディレクトリに書き出す。
    * document:latest イメージを実行環境として使う。
    * [FrontISTR Documents](https://frontistr-commons.gitlab.io/FrontISTR/)
  * ユーザマニュアルは FrontISTR_manual リポジトリで管理・公開されており([FrontISTR Manual](https://manual.frontistr.com/))、本リポジトリでは何も行わない。
* package
  * Debian package, Docker container, Windows binary の生成を行う。
  * docker/fistr1
    * docker/container/Makefile を実行
      * docker/container/Dockerfile に基づいてdockerイメージをビルド、gitlabのコンテナレジストリへpush
    * [Docker が入った Docker イメージ](https://hub.docker.com/_/docker)を実行環境として使う。(Docker in Docker)
  * x86_64-w64-mingw32
    * registry.gitlab.com/frontistr-commons/frontistr/x86_64-w64-mingw32/thread, hybrid 等の Docker コンテナ内で Windows  用にクロスコンパイルする。
    * x86_64-w64-mingw32/thread-openblas
    * x86_64-w64-mingw32/hybrid-msmpi-openblas
    * x86_64-w64-mingw32/hybrid-impi-mkl_intelthread
      * 以上3つのジョブを動かす。
      * それぞれ対応するdockerイメージを利用する
      * 計3種類のzipファイルがアーティファクトの public/release/x86_64-w64xy-mingw32/ ディレクトリに保存される。
  * deb/{serial,openmp,mpi,hybrid}/{ubuntu2204,ubuntu2404,ubuntu2604}
    * 以上12個のジョブを動かす。
    * needs で対応する build ジョブを指定している。
      * ビルド結果を適宜利用している。
    * cpack により Debian package を作成する。計12種類のdebファイルがアーティファクトの public/release/deb ディレクトリに保存される。
    * 日次の回帰テストとパッケージ作成には、同じOS・構成のビルド成果物を使う。生成したdebファイルをインストールしてテストする工程は含まない
  * 依存ライブラリ
    * docker/fistr1とx86_64-w64-mingw32の各3種については、次表のとおり。
      ![library dependency](library_dependency.png)
* deploy
  * pages(masterの日次と、masterを選んだ手動実行でのみ実行)
    * document, packageにおける成果物(publicディレクトリ)をそのまま保持
      * document ステージで生成した doxygen
      * package ステージで生成した Debian package や Windows binary
    * Windows binary の古いリンクからのリダイレクトを public/_redirects に追記
    * gitlab-pagesの機能でpublicディレクトリが永続化され、中身がwebに公開される


### 日次・週次の定期実行
スケジュールのパイプライン（Daily check・Weekly check）は、まず `schedule/check` で更新の有無を調べ、要るときだけ子パイプラインで実際の処理を行う。判定は `.gitlab/schedule.sh` が行い、子パイプラインの定義は、更新があれば `.gitlab/schedule-run.yml`、無ければ `.gitlab/schedule-skip.yml` を使う。

| 状態 | 子パイプライン | 親の結果 |
| --- | --- | --- |
| 初回、または対象のコミットが、同じ種別で最後に成功したコミットと違う（失敗・中断の後と、masterを前のコミットに戻した後を含む） | Daily build・Weekly test | 子の結果と同じ |
| 対象のコミットが、同じ種別で最後に成功したコミットと同じ | Daily skip・Weekly skip（理由を表示するだけ） | 成功 |
| 履歴を読めない | なし | 失敗 |

* 対象は、パイプラインができた時点のmasterのコミットである。途中でmasterが進んでも変わらない
* 成功の履歴は、Daily build・Weekly testという名前の子パイプラインの成功だけを見る。日次と週次、簡易テスト、手動実行、省略は互いに影響しない
* 履歴は公開APIを認証なしで読むので、トークンは要らない。プロジェクトかパイプラインを非公開にすると、判定が失敗する
* 対象のコミット・前回成功したコミット・その間の変更へのリンクは、`schedule/check` のログに出る

#### 日次の公開条件

日次の各debパッケージは対応するビルドが終わり次第、回帰テストと並行して作成できる。公開は次の条件を満たすまで行わない。

* `docker/fistr1` は、子パイプラインの定義 `.gitlab/schedule-run.yml` で3つの `test/ubuntu*` ジョブを `needs` に指定し、各OSの9ジョブすべての成功を待つ。テスト結果のファイルは取得しない。タグと手動実行の依存関係は従来どおり
* `pages` はdeployステージで、回帰テスト・パッケージ作成・Dockerの公開を含む前段の全ジョブの成功を待つ
* 回帰テストが1件でも失敗するとDockerとPagesの公開を止め、親パイプラインも失敗する。前回の成功とコミットが異なる限り、次回の日次でも実行する

#### スケジュールの登録
Build → Pipeline schedules → New schedule で2件を登録する。

| 項目 | 日次 | 週次 |
| --- | --- | --- |
| Description | Daily build | Weekly test |
| Interval Pattern | `0 3 * * *` | `0 9 * * 1` |
| Cron timezone | Asia/Tokyo | Asia/Tokyo |
| Target branch | master | master |
| Variables | `SCHEDULE_TYPE` = `daily` | `SCHEDULE_TYPE` = `weekly` |

* `SCHEDULE_TYPE` が無いか、`daily`・`weekly` 以外のときは、パイプラインができない
* 所有者は、masterへマージできる人（Maintainer以上）にする。パイプラインは所有者の権限で動き、所有者がプロジェクトを離れると止まる
* 週次を平日の朝にするのは、失敗したときにビルドの成果物（100分で消える）が残っているうちに流し直せるようにするため

#### 失敗したとき
* 一時的な失敗：子パイプラインを開き、失敗したジョブだけを Retry する。すべて成功すれば、子も親も成功になり、成功の履歴に入る
* 失敗したジョブより後のジョブ（`pages` など）だけを Retry しても動かず（skipped）、親が「実行中」のまま残ることがある。先に失敗したジョブを Retry する。迷うときは、子の結果で判断する
* ビルドから100分を過ぎたとき：成果物が消えているので、次のようにする
  * 日次：次の項の方法で、全体をやり直す。失敗したテストだけを流し直しても、公開するパッケージが消えていると `pages` が失敗する
  * 週次：同じ構成の `build` と `baseline` を先に Retry し、終わってから失敗した `benchmark` を Retry する
* まとめてやり直すとき：Pipeline schedules の ▶（Run）を押す。そのときのmasterが対象になる
* 古い版への巻き戻りの防止：masterのDockerイメージは、日次（Daily check）と手動実行のうち最も新しいパイプラインと同じコミットのときだけ公開できる。古い方の `docker/fistr1` を Retry すると失敗し、Pagesも新しい公開を上書きできない。週次、masterへのpush、タグはこの比較に入らない
* 何もしなくても、次の予定時刻にもう一度実行される。masterに更新が無くても、成功するまで毎回やり直す
* すぐに直せないとき：日次のスケジュールを止める（Pipeline schedules の編集画面で Activated を外す）。止めないと、直るまで1日に約330分の計算時間を使い続ける。止めている間は開発版が更新されず、実行漏れの確認は `missing` になる。直したら Activated に戻し、▶ で成功を確かめる

日次の回帰テストまたは週次のベンチマークが失敗したら、CI担当は次のことを行う。

1. 失敗したジョブのログを見る。テストは失敗したケースの出力、ベンチマークは基準版との比較がログに出る。結果のファイル（`run_test`、`build/benchmark-results`）は1週間残る
2. `schedule/check` のログにあるリンクで、前回の合格からの変更を見る
3. 担当者を付けたIssueを作り、失敗したジョブと変更のリンクを書く
4. 修正後、回帰テストのIssueは Daily build、ベンチマークのIssueは Weekly test の成功を確認してから閉じる。Quick test の成功だけでは閉じない

週次のベンチマークは、既定で直近のタグと比べる。対象コミットにタグが付いているときは、タグのパイプラインと同様に、最初の親コミットからたどれる直近のタグと比べる。プロジェクトの変数 `BENCHMARK_FAIL_ON_REGRESSION` が1なので、criticalの低下で失敗し、warningは記録だけになる。

#### 失敗の通知（Slack）
Settings → Integrations → GitLab for Slack app で設定する。

* Trigger の Pipeline を有効にし、開発チャンネルを書く
* Notify only broken pipelines を有効にし、Notify only when pipeline status changes は無効にする（続けて失敗したときも知らせるため）
* Branches for which notifications are to be sent は Default branch にする
* 子が失敗すると親も失敗するので、通知が2件届くことがある。Job も有効だと、失敗したジョブごとにも届く

疎通は、Test settings で確かめる。実際の失敗で確かめるときは、変数に `SCHEDULE_TYPE` = `daily` と `CI_API_V4_URL` = `https://invalid.invalid` を書いた一時的なスケジュールを作って ▶ を押す。`schedule/check` だけが失敗する。確かめたら、スケジュールを消し、日次のスケジュールの ▶ を押す。

#### 実行漏れの確認
計算時間の枠切れやスケジュールの停止では、ジョブが始まらず、通知も来ないことがある。GitLabの外のサーバーのcronなどから、予定時刻の数時間後に次を流す（curlとjqが要る）。引数は、何時間前までに始まったものを見るかである。

```sh
SCHEDULE_TYPE=daily sh .gitlab/schedule.sh status 12
SCHEDULE_TYPE=weekly sh .gitlab/schedule.sh status 12
```

| 出力 | 意味 | 終了コード |
| --- | --- | --- |
| passed | 実際の処理が成功した | 0 |
| skipped | 更新が無いので省略した | 0 |
| failed | 失敗か取り消し | 1 |
| unfinished | 始まっていないか、終わっていない | 1 |
| missing | 予定の時間にパイプラインができていない | 1 |


## web server でやっていることの詳細
* crondにて、一定時間おきにFrontISTRレポジトリをpullし、vA.B.C.D形式の新たなタグがあれば上の package と同じプロセスが実行される。
  * .gitlab-ci.ymlでやっていることをBashスクリプトでやっている感じ。
* [ダウンロードページ](https://www.frontistr.com/download/) のダウンロードリストも同様に作成している。
  ![download list](download_list.png)


## 確認したいこと
* webサーバの[Downloadページ](https://www.frontistr.com/download/)の修正について
  * [Ubuntu debのダウンロードリンクが誤っている](https://gitlab.com/FrontISTR-Commons/FrontISTR/-/issues/560)
* Githubへのミラーのタイミング
  * [参考](https://docs.gitlab.com/ee/user/project/repository/mirror/)
* Windows版でMKLをリンクする際に難しかったことは？
* Windows用ビルド環境イメージは、全てを使っているわけではない？
* Webサーバー上にあるCDのスクリプトはバージョン管理している？
* GitLab CIでの成果物をWebサーバーで流用できない？
  * パラメータを変えたいと思ったときにGitLab CIとWebサーバーの両方で作業をする必要があり、大変
* Webサーバでやっていることに「Push built container to Gitlab Registry」とあるが、本当？ なぜ？
* 変更した場合のテスト方法は？
* Webサーバにログインできるのは誰？どの範囲でアカウントを共有してよい？


## 解読用の参考リンク集
* GitLab CI/CD パイプライン設定リファレンス
  * [.gitlab-ci.ymlキーワードリファレンス](https://gitlab-docs.creationline.com/ee/ci/yaml/)
  * [CI/CD YAML syntax reference](https://docs.gitlab.com/ee/ci/yaml/)
* [Dockerfile リファレンス 書式](https://docs.docker.jp/engine/reference/builder.html#builder-format)
* [コンテナレジストリー](https://gitlab.com/FrontISTR-Commons/FrontISTR/container_registry)
* [Intel MPI Compilation Command Options -echo -show -show_env](https://www.intel.com/content/www/us/en/docs/mpi-library/developer-reference-linux/2021-8/compilation-command-options.html#GUID-6C61B7A6-3074-4CA9-ACA3-58CFD15A8437)
* [How to compile and run a simple MS-MPI program](https://learn.microsoft.com/ja-jp/archive/blogs/windowshpc/how-to-compile-and-run-a-simple-ms-mpi-program)
