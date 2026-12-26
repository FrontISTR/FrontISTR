# Contributing to FrontISTR

Thank you for your interest in contributing to FrontISTR.
Development takes place on GitLab: https://gitlab.com/FrontISTR-Commons/FrontISTR

## Reporting a bug / requesting a feature

- Open an Issue on GitLab.
- Attaching a minimal input set (mesh `*.msh` and control `*.cnt`) that reproduces the issue helps us a lot.

## Contributing a change (bug fix / new feature)

1. Fork the repository on GitLab and create a branch.
2. Make your change. If it adds or changes behavior, please update the documentation as well: https://gitlab.com/FrontISTR-Commons/frontistr_documents
3. Build and run the tests:
   ```sh
   mkdir build && cd build
   cmake .. && make -j$(nproc)
   ctest
   ```
   The same tests run in CI, so please make sure they pass.
4. Adding a small model (mesh / cnt) under `tests/` helps keep your change covered: a case that exercises a new feature, or the input that reproduced a fixed bug kept as a regression test. Encouraged, not required.
5. Open a Merge Request against `master`.

## CI

CI runs on Merge Requests and is started by hand. Pushing to a branch does not start it.

- Opening or updating a Merge Request does not start the builds and tests. It only prepares a pipeline that waits to be started. The same applies to Drafts and to Merge Requests from a member's fork. For a Merge Request from anyone else's fork, not even the pipeline is prepared.
- Run CI once, after the review is done and before merging, not on every push. A project member (Developer role or higher) starts it as in step 2 for reviewers below.
- `start/ubuntu2404` builds and tests on Ubuntu 24.04 (serial, OpenMP, MPI and hybrid). The Merge Request needs this to pass on the latest commit, so run it again if you push after that. If only `master` has moved on, you can merge without running it again. For a change that concerns the OS, compilers, libraries or performance, also run or ask for the manual jobs `start/ubuntu2204`, `start/ubuntu2604` and `start/benchmark` (Ubuntu 22.04, Ubuntu 26.04 and the benchmark). The benchmark uses the Ubuntu 24.04 build, so it needs `start/ubuntu2404` as well.
- After the merge, only a serial build and test run on `master`. Once a day, all configurations are built and tested on Ubuntu 22.04, 24.04 and 26.04, and the development version is published if all tests pass. The benchmark runs once a week. Both run only if `master` has changed or the last run failed.
- To run CI on a branch without a Merge Request, select the branch in **Build → Pipelines → New pipeline**. In a fork, this uses the fork's compute minutes.

For reviewers:

1. Before starting the pipeline for a fork, review the changes to the CI settings (`.gitlab-ci.yml`, `.ubuntu*.yml`) and to the scripts they call (`.gitlab/` and others). For a private fork, you need access to the fork.
2. After the review, open **Pipelines** in the Merge Request, select **Run pipeline** (for a fork, accept the warning), and run the manual job `start/ubuntu2404` in the new pipeline. A new pipeline is needed because the one prepared at the push tests the change merged with `master` as it was then.
3. Before merging, check that a pipeline in this project passed on the latest commit.

## Review

How Merge Requests are reviewed, and what reviewers check, is described in [REVIEWING.md](REVIEWING.md).

## Where new code goes

Each file holds roughly one module, and each directory has a clear role: analysis-type-specific drivers live under `fistr1/src/analysis/`, reusable analysis parts (elements, material models, contact, ...) live in `lib/`, and control-file I/O and setup live in `common/`. Following the existing layout keeps a change easy to review and to build on.

If you are not sure where something belongs, that is fine — open the Merge Request anyway and we will help you place it. Finding the right boundary is part of review, not something you need to settle first.

Contributors are listed in `CONTRIBUTORS.txt` — feel free to add your name.

---

# FrontISTR への貢献

FrontISTR への貢献に興味を持っていただきありがとうございます。
開発は GitLab で行っています: https://gitlab.com/FrontISTR-Commons/FrontISTR

## バグ報告・機能要望

- GitLab で Issue を立ててください。
- 問題を再現する最小の入力（メッシュ `*.msh`・制御 `*.cnt`）を添えていただけると助かります。

## 変更の提案（バグ修正・新機能）

1. GitLab でリポジトリを fork し、ブランチを作成する。
2. 変更を行う。挙動の追加・変更を伴う場合はドキュメントも更新する: https://gitlab.com/FrontISTR-Commons/frontistr_documents
3. ビルドしてテストを実行する:
   ```sh
   mkdir build && cd build
   cmake .. && make -j$(nproc)
   ctest
   ```
   同じテストが CI でも実行されるので、パスすることを確認してください。
4. `tests/` に小さなモデル（mesh / cnt）を追加すると、変更がカバーされ続けます。新機能を動かすケースや、バグを再現した入力を回帰テストとして残すかたちです。必須ではありませんが、ぜひ。
5. `master` 向けに Merge Request を作成する。

## CI

CI は Merge Request ごとに手動で始めます。ブランチへの push だけでは起動しません。

- Merge Request を作成・更新しても、ビルドとテストは自動では始まりません。開始を待つパイプラインが用意されるだけです。Draft も、メンバーの fork からの Merge Request も同じです。メンバーでない方の fork からの Merge Request では、パイプラインも用意されません。
- CI は、push のたびではなく、レビューが済んでからマージの前に1回実行します。プロジェクトのメンバー（Developer 以上）が、下のレビュー担当の手順2で始めます。
- `start/ubuntu2404` を実行すると、Ubuntu 24.04 でビルドとテスト（serial・OpenMP・MPI・hybrid）を行います。マージには、最新のコミットでこれが通ることが必要なので、実行した後に push したときは、もう一度実行してください。`master` が進んだだけなら、実行し直さなくてもマージできます。OS・コンパイラ・ライブラリ・性能に関わる変更では、手動ジョブ `start/ubuntu2204`・`start/ubuntu2604`・`start/benchmark`（Ubuntu 22.04・Ubuntu 26.04・ベンチマーク）も実行するか、実行を依頼してください。ベンチマークは Ubuntu 24.04 のビルドを使うので、`start/ubuntu2404` の実行も必要です。
- マージ後の `master` では、serial のビルドとテストだけが動きます。1日に1回、Ubuntu 22.04・24.04・26.04 の全構成をビルドしてテストし、すべて通れば開発版を公開します。ベンチマークは週に1回です。どちらも、`master` に更新があったときと、前回失敗したときだけ動きます。
- Merge Request 無しでブランチの CI を動かすときは、**Build → Pipelines → New pipeline** でブランチを選びます。fork では、fork の計算時間を使います。

レビュー担当の方へ：

1. fork のパイプラインを起動する前に、CI の設定（`.gitlab-ci.yml`・`.ubuntu*.yml`）と、そこから呼ぶスクリプト（`.gitlab/` など）の変更を確認します。非公開の fork では、その fork の閲覧権限が必要です。
2. レビューが済んだら、Merge Request の **Pipelines** で **Run pipeline** を選び（fork では警告に同意します）、新しくできたパイプラインの手動ジョブ `start/ubuntu2404` を実行します。push のときに用意されたパイプラインは、その時点の `master` と合わせた版で動くので、作り直します。
3. マージの前に、最新のコミットでこのプロジェクトのパイプラインが成功したことを確認します。

## レビュー

Merge Request のレビューの進め方と確認することは、[REVIEWING.ja.md](REVIEWING.ja.md) にまとめています。

## 新しいコードの置き場所

1ファイルはおおよそ1モジュール、ディレクトリごとに役割が分かれています。解析種別ごとのドライバは `fistr1/src/analysis/` に、解析のパーツ（要素・構成則・接触など）は `lib/` に、制御ファイルの入出力やセットアップは `common/` に置きます。既存の構成にならうと、レビューも以後の拡張もしやすくなります。

置き場所に迷っても大丈夫です。まず Merge Request を出していただければ、一緒に置き場所を考えます。適切な境界を見つけるのはレビューの一部で、最初に決めきる必要はありません。

貢献者は `CONTRIBUTORS.txt` に記載されます。お名前を追加していただいて構いません。
