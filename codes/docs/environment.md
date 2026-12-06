# 専用環境と Notebook カーネルの構築

2026年12月2日の0.3.0で`codes`・`data/日付`・`workdir/日付`の配置と日付・天体指定を追加した。現在の起動・配置・設定は[日付単位の処理](nightly_extraction.md)を参照。以下の単画像設定や数値処理の説明も利用できる。

更新日 2026年12月2日

Python 3.12系の専用環境をプロジェクト直下の`.venv`に作り、解析・Notebook・テストをこの環境へ揃える。依存パッケージと間接依存は`uv.lock`で固定する。配布するのはソース・`pyproject.toml`・`uv.lock`・`.python-version`・構築スクリプトであり、各PCで環境を再作成する。

## 初回の構築

先に[uvの公式インストール手順](https://docs.astral.sh/uv/getting-started/installation/)でuvを用意する。このプロジェクトではuv 0.11.28で構築を確認した。

プロジェクトのディレクトリで実行する。

```bash
bash scripts/setup_environment.sh
```

このコマンドは次の処理を行う。

1. `uv sync --locked --all-extras`で`.venv`を構築・同期する。
2. プロジェクトをeditable形式でインストールする。
3. 専用Pythonを使うカーネルを`kops-analysis`という名前でユーザー領域に登録する。

表示名は **Python (KOPS analysis)**。登録先はLinuxでは通常`~/.local/share/jupyter/kernels/kops-analysis`で、他のカーネルは変更しない。同名のカーネルが別環境を指している場合は停止する。登録を分ける場合は`bash scripts/setup_environment.sh --name 別名 --display-name 表示名`を使い、Notebookでもそのカーネルを選ぶ。

Python 3.12がないPCではuvが適合するPythonを取得する場合がある。初回のPython・パッケージ取得にはネットワークが必要。既存のシステムPythonやconda環境へのパッケージ追加は行わない。

`--locked`は依存宣言とロックの不一致をエラーにし、構築時に勝手に依存を更新しない。uvの環境同期とロックの意味は[公式仕様](https://docs.astral.sh/uv/concepts/projects/sync/)を参照。

## Notebook を開く

```bash
uv run --locked --all-extras jupyter lab notebooks/02_extract_1d.ipynb
```

カーネル欄で **Python (KOPS analysis)** を選ぶ。Notebookの最初のコードセルが`sys.executable`と`sys.prefix`を表示し、このプロジェクトの`.venv`か確認する。別環境では、専用カーネルを選ぶよう説明して停止する。ソースディレクトリを`sys.path`へ足して、別環境から読み込めてしまう方式は使わない。

登録したカーネルはPythonのisolated modeを使い、ユーザーの`PYTHONPATH`やユーザーsite-packagesが解析へ混入することを抑える。プロジェクトの場所は登録時に設定するため、配布先で元の開発PCの絶対パスを使う必要はない。

既存のJupyterやVS Codeからも登録したカーネルを選べる。[IPythonのカーネル登録仕様](https://ipython.readthedocs.io/en/stable/install/kernel_install.html)、[uvのJupyter連携](https://docs.astral.sh/uv/guides/integration/jupyter/)も参照。

## CLI とテストも同じ環境を使う

```bash
uv run --locked --all-extras python scripts/extract_1d.py --config configs/extract_j00191270.yaml
uv run --locked --all-extras python -m pytest -q
```

設定例の出力先は`../workdir/261130`。既存成果物は上書きしないため、再抽出時は`--output-dir`で新しい場所を指定する。

Notebookを新しいカーネルで先頭から実行する確認コマンドは次のとおり。

```bash
uv run --locked --all-extras python scripts/check_notebook.py \
  --output test_outputs/notebook_checks/run01.ipynb
```

同じ設定のCLI成果物を先に作った場合は`--require-cli-match`を追加すると数値一致も検証する。チェックはNotebookの所在とは異なる一時作業ディレクトリで実行し、診断画像と実行済みコピーを保存する。実行済みコピーも上書きしないので、再確認時は新しい出力名を指定する。


## VS Code のカーネル候補に出ない場合

カーネル登録後も、VS Codeに以前のPythonが選ばれている場合がある。最初のカーネル一覧は最近使ったものだけの場合があるため、右上のカーネル選択から「Select Another Kernel...」を選び、「Jupyter Kernels」または「Python Environments」を開く。

一覧に専用環境が見つからない場合は、コマンドパレットの「Python: Select Interpreter」から「Enter interpreter path...」を選び、開発先の `.venv/bin/python` を指定する。このPCでは `/home/sotagoto/coding/KOPS_analysis_pipeline/codes/.venv/bin/python`。その後Notebookのカーネル選択で、その環境を選ぶ。

プロジェクトの `.vscode/settings.json` に既定のPythonと環境探索範囲を設定した。この設定を使う場合は `KOPS_analysis_pipeline`またはその`codes`をフォルダとして開く。別フォルダのワークスペースで外部Notebookを開いている場合、そのプロジェクト設定は適用されない。登録済みカーネルとNotebookで実際に選択されている環境は別なので、最初のセルが表示するPythonパスも確認する。[VS Code公式のカーネル選択手順](https://code.visualstudio.com/docs/datascience/jupyter-kernel-management)

## 配布先で変更するもの

配布先ではソース一式を置いて構築スクリプトを実行し、`configs/`の`input`と`read_only_root`を自分の観測データに合わせる。比較灯の`trace_from`も保存先に合わせる。私有の観測データや`.venv`、ユーザー領域の`kernel.json`そのものは配布物に含めない。実データがない環境では、私有データとの比較テストはskipする。

開発先を移動・複製した場合は、移動先で専用環境を再作成してカーネルも登録し直す。カーネルに保存されるPythonパスは、登録したPCの専用環境への絶対パスである。

## 依存を変更する場合

新しい依存は`pyproject.toml`と`uv.lock`に反映し、環境同期後にテストとNotebookを再実行する。ライブラリを更新する場合は`uv lock --upgrade-package パッケージ名`などを明示的に使う。通常の利用者は配布されたロックを保持して`--locked`で実行する。

同期状態は`uv sync --locked --all-extras --check`で確認できる。今回の専用環境では43テストとNotebook全8コードセルの実行が成功し、CLIとの数値一致を確認した。実行環境の記録は`test_outputs/specreduce/environment.json`に保存している。

specreduceを導入した0.2.0への更新後は `uv sync --locked --all-extras` を実行し、開いているNotebookのカーネルを再起動する。このPCの専用環境は同期済み。

## 開いているカーネルに古いKOPSが残る場合

Notebookの起動セルはKOPSの各モジュールを依存順に再読み込みし、KOPSとspecreduceの版を表示する。ソース変更後も、最初のセルから全セルを再実行すれば更新された定義から入力・trace・抽出結果を作り直せる。途中のセルだけを実行した場合は古い状態が残り得る。依存パッケージを更新した場合は、カーネルの再起動も行う。

`AttributeError: 'Trace' object has no attribute 'metadata'` とともに `Trace: legendre` が出る場合は、更新前のtrace実装をカーネルが保持している。更新後は `Trace: specreduce.FitTrace` と表示される。Notebookの保存ファイルも更新されているので、エディタに古い内容が残る場合はファイルを開き直す。

## codesへの移動後にPython 3.12.3を使用できないと表示される場合

VS Codeに移動前のPython環境の選択が残る場合がある。この開発環境では、ルートの`.venv`を`codes/.venv`への互換symlinkにし、以前のPythonパスも現在の専用環境へ接続した。独立した環境を二つ作ったわけではない。Notebookのkernelspecも`kops-analysis`へ修正した。

VS Codeのコマンドパレットで`Developer: Reload Window`を実行し、`codes/notebooks/02_extract_1d.ipynb`を開いて`Python (KOPS analysis)`を選ぶ。現在のPythonは`codes/.venv/bin/python`。登録済みカーネルと、旧パスを使ったカーネルの両方でNotebook全8セル・CLIとの数値一致を確認した。
