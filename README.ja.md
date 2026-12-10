# Protein Interface Analysis (PTI) — PyMOL タンパク質界面解析プラグイン

[English](README.md) | [简体中文](README.zh-CN.md) | **日本語**

**PyMOL ≥ 2.4.0** 向けの Qt GUI プラグインです。「2 つの分子を読み込む → 界面残基を自動検出 → 水素結合・塩橋・疎水性界面・π–π スタッキングを描画 → 透明 PNG を出力」という一連の流れを自動化します。

**v1.2.0 が対応する組み合わせ：**

| A 側 | B 側 | 典型的な用途 |
|---|---|---|
| タンパク質 | タンパク質／ペプチド | タンパク質–タンパク質複合体 |
| タンパク質／核酸 | リガンド（HETATM） | タンパク質–低分子、タンパク質–補因子 |
| タンパク質 | 核酸（DNA/RNA） | タンパク質–DNA、タンパク質–RNA |
| タンパク質／核酸／リガンド | 水、イオン | 結晶水／金属イオンの界面 |

既定の動作：**水素結合は 5.0 Å**、界面残基は自動検出してラベル付け、**ネイティブ π–π スタッキングは有効**。塩橋と疎水性接触は既定で無効。しきい値は **3.0 / 2.5 Å** に切り替え可能です。

---

## 1. 機能一覧

| 機能 | 既定 | 説明 |
|---|---|---|
| 界面残基の自動検出 | 有効 | 分子オブジェクトがちょうど 2 つのとき、QTimer が 0.8 秒ごとに確認して自動解析。界面残基ごとにラベルを 1 つ付与 |
| 水素結合 | 有効、5.0 Å | 重原子間距離 + 供与体／受容体 + 角度で判定。タンパク質・核酸・リガンド・水に対応 |
| 塩橋 | 無効 | タンパク質の荷電基、核酸のリン酸、リガンドのカルボン酸／リン酸酸素、金属イオン。既定 4.0 Å |
| 疎水性界面 | 無効 | タンパク質側鎖炭素 + 核酸／リガンドの炭素。既定 4.0 Å、オレンジの点線 |
| π–π スタッキング | 有効、5.5 Å | ネイティブな幾何判定（Phe/Tyr/Trp/His + 核酸塩基）。リガンド環は外部 PLIP で補完可能 |
| 透明 PNG | ワンクリック | 1600×1200、150 dpi、RGBA、四隅の alpha=0 |
| CSV / PSE | ワンクリック | 相互作用の一覧表 + 再現可能なセッション |
| 結果なしの通知 | 内蔵 | しきい値内に相互作用がない場合に明示。例外は送出しない |
| オブジェクト数の検証 | 内蔵 | 分子オブジェクトが 0／1／3 個以上のときはメッセージを出して停止 |

---

## 2. ファイル構成とモジュールの役割

```text
pymol-pti/
├─ pymol_pti/                  # プラグインパッケージ（ZIP 内の唯一の最上位ディレクトリ）
│  ├─ __init__.py              # メニュー、PyMOL コマンド、自動解析タイマー
│  ├─ gui.py                   # Qt GUI パネル
│  ├─ controller.py            # オブジェクト検証、解析の編成、要約、自動解析
│  ├─ core.py                  # 純 Python の幾何／化学カーネル（PyMOL 非依存）
│  ├─ pymol_io.py              # PyMOL の読み書き、選択、ラベル、距離オブジェクト、表示
│  ├─ render.py                # 透明 PNG/CSV/PSE の書き出し
│  ├─ plip_bridge.py           # 任意の外部 PLIP 呼び出しと XML 解析
│  └─ constants.py             # バージョン、色、しきい値、残基分類表
├─ pti_plugin.py               # 互換用エントリーポイント
├─ install.py                  # PyMOL startup へのインストール／アンインストール
├─ tests/                      # ヘッドレス／GUI 受け入れ試験
├─ testdata/1YCR.pdb           # タンパク質–ペプチドの試験データ
├─ test_output/                # 試験生成物（リリース ZIP には含めない）
└─ dist/                       # リリース ZIP
```

### 2.1 モジュールの役割

- **`__init__.py`**：`__init_plugin__` がメニュー `PluginQt > Protein Interface Analysis (PTI)` を登録し、5 つのコマンドと 0.8 秒の自動解析タイマーを開始。Qt メニュー API が使えない場合は従来の `app.menuBar` にフォールバックし、それも失敗しても `pti_panel` は利用可能。
- **`gui.py`**：オブジェクトのドロップダウン、しきい値のドロップダウン、塩橋／疎水性／π–π／ラベル／自動解析のチェックボックス、任意の PLIP パス、出力設定、ボタン、ログ、ステータスバー。
- **`controller.py`**：唯一の編成レイヤー。「分子オブジェクトがちょうど 2 つ」を検証し、`core.analyze` を呼び、必要なら PLIP で補完し、`pymol_io.apply_result` と `render.export_bundle` を実行して、`STATE` と人間向けの要約を保持。
- **`core.py`**：`AtomRecord` のリストを受け取る純 Python カーネル。グリッド近傍探索、界面残基、水素結合、塩橋、疎水性接触、π–π 幾何。PyMOL を import しないため単体テスト可能。
- **`pymol_io.py`**：オブジェクトの発見と分類、`AtomRecord` の読み取り、`PTI_*` の選択／距離オブジェクト／ラベル／CGO 表示、後片付け。
- **`render.py`**：透明レイトレンダリング、構図合わせ、PNG/CSV/PSE。書き出し失敗は警告に降格。
- **`plip_bridge.py`**：外部 PLIP 環境の検出、`plip.plipcmd` の実行、`report.xml` の `pi_stack` 解析、オブジェクト A/B への対応付け。PLIP はプラグインに同梱されません。
- **`constants.py`**：バージョン、しきい値、色、残基分類、供与体／受容体の表、π 環テンプレート、オブジェクト接頭辞。

---

## 3. インストール

### 方法 A：一括インストーラ（推奨）

リポジトリのルートで実行します（`<PyMOL インストール先>` は実際のパスに置き換えてください。Windows では通常 `C:\Program Files\PyMOL` または `C:\Users\<ユーザー名>\PyMOL` です）：

```powershell
& "<PyMOL インストール先>\python.exe" .\install.py
```

引数なしの場合、`install.py` はインストール先の startup ディレクトリを自動検出します：

```text
<PyMOL インストール先>\Lib\site-packages\pmg_tk\startup
```

対象ディレクトリを明示することもできます：`& "<PyMOL インストール先>\python.exe" .\install.py --dir "<startup ディレクトリ>"`。

インストール後に PyMOL を再起動すると、メニューが次のように現れます：

```text
Plugin > PluginQt > Protein Interface Analysis (PTI)
```

> 本機では PyMOL 2.4 の `pymol.plugins.get_startup_path(True)` が空リストを返し、`%APPDATA%\pymol\startup` を単独で用意しても必ず読み込まれるとは限りません。そのため `install.py` はインストール先の `pmg_tk/startup` を優先して調べ、見つからない場合にのみ `%APPDATA%\pymol\startup` へフォールバックしてメッセージを出します。

### 方法 B：Plugin Manager で ZIP をインストール

1. `dist/pymol_pti-1.2.0.zip` を入手します。
2. `Plugin > Plugin Manager > Install New Plugin` を開きます。
3. ZIP を選択します。ZIP 内には `__init__.py` を含む単一の最上位パッケージ `pymol_pti/` だけが入っています。
4. PyMOL を再起動します。

### 方法 C：手動コピー

```powershell
Copy-Item -Recurse -Force .\pymol_pti `
  "<PyMOL インストール先>\Lib\site-packages\pmg_tk\startup\pymol_pti"
```

`__pycache__` はコピーしないでください。

### アンインストール

```powershell
& "<PyMOL インストール先>\python.exe" .\install.py --uninstall
```

または startup 配下の `pymol_pti` フォルダを削除して再起動します。

---

## 4. クイックスタート

### 4.1 分子オブジェクトを 2 つ用意する

プラグインは**分子オブジェクトがちょうど 2 つ**であることを要求し、オブジェクト名に空白や特殊文字は使えません。4 種類の組み合わせすべてに対応します：

```text
# タンパク質–タンパク質／ペプチド（2 オブジェクト）
load complex.pdb, raw
create receptor, raw and chain A
create peptide,  raw and chain B
delete raw

# タンパク質–リガンド（タンパク質 1 オブジェクト、リガンド 1 オブジェクト）
load protein.pdb, receptor
load ligand.pdb,  ligand

# タンパク質–核酸
load protein.pdb, protein
load dna.pdb,     dna

# タンパク質–水／イオン
load complex.pdb, raw
create protein, raw and polymer
create waters,  raw and resn HOH
create ions,    raw and resn ZN+MG+CA+NA+CL
delete raw
```

複合体が**1 つのオブジェクト**（タンパク質＋リガンド／水／イオンが同一 PDB 内）である場合は、先に 2 つに分割します：

```text
create receptor, 1ABC and polymer
create ligand,   1ABC and resn LIG
# または create waters, 1ABC and resn HOH
delete 1ABC
```

> プラグインは 1 つのオブジェクト内の複数分子を自動分割しません。これは「オブジェクト数がちょうど 2 つでなければ解析を停止する」という受け入れ条件を守るためです。

### 4.2 GUI での流れ（推奨）

1. 2 つのオブジェクト（例：`receptor`、`ligand`）を読み込みます。
2. メニュー `Plugin > PluginQt > Protein Interface Analysis (PTI)` でパネルを開きます。
3. 既定値のまま使います：5.0 Å、塩橋／疎水性は未チェック、`界面残基にラベル`・`π–π スタッキング`・`自動解析` はチェック済み。
4. 読み込みから 0.8 秒以内に自動解析が走ります。**解析してラベル付け** を押しても実行できます。
5. **ワンクリック解析＋画像出力** を押すと PNG/CSV/PSE が得られます。
6. 3 Å／2.5 Å が必要なら、ドロップダウンを切り替えて再解析します。
7. 塩橋／疎水性が必要なら、チェックを入れて再解析します。
8. リガンドの π–π が必要なら、PLIP を有効にして元の複合体 PDB を指定し、手動で解析します。

既定の出力先は `%USERPROFILE%\PTI_output` です。ファイル名を空にすると `PTI_<オブジェクトA>_<オブジェクトB>.png` になります。

### 4.3 コマンドでの流れ

```text
pti_panel

# 現在のちょうど 2 つのオブジェクトを自動取得。既定は 5 Å 水素結合 + ネイティブ π–π
pti_analyze

# オブジェクト指定、5 Å、水素結合オン、塩橋オフ、疎水性オフ、ラベルオン
pti_analyze receptor, ligand, 5.0, 1, 0, 0, 1

# 3 Å + 塩橋 + 疎水性 + ラベル
pti_analyze receptor, ligand, 3.0, 1, 1, 1, 1

# 解析してそのまま指定ディレクトリへ出力
pti_analyze receptor, ligand, 2.5, 1, 0, 0, 1, 1, C:/figures

# 現在のビューだけを透明 PNG として書き出す
pti_export C:/figures/view.png

pti_auto 0
pti_summary
pti_clear
```

引数の順序：

```text
pti_analyze [objA], [objB], [cutoff], [hbonds], [salt], [hydrophobic],
            [label], [export], [outdir], [width], [height], [dpi],
            [pi], [plip], [plip_pdb]
```

真偽値は `1/0`。`objA/objB` を空にすると現在の 2 つの分子オブジェクトを自動で使います。`pi=1` でネイティブ π–π が有効、`plip=1` はローカルに PLIP が必要で、`plip_pdb` には元の複合体 PDB を指定するのが望ましいです。

---

## 5. 主要な関数とパラメーター

### 5.1 `core.AnalysisOptions`

| パラメーター | 既定 | 意味 |
|---|---|---|
| `cutoff` | `5.0` | 水素結合の重原子間距離の上限（Å）。5.0/3.0/2.5 のみ許可 |
| `interface_cutoff` | `None` | 界面残基の接触しきい値。`None` は `max(4.0, cutoff)` |
| `salt_cutoff` | `4.0` | 塩橋を形成する荷電基間の距離の上限 |
| `hydrophobic_cutoff` | `4.0` | 疎水性の炭素–炭素距離の上限 |
| `find_hbonds` | `True` | 水素結合を探すか |
| `find_salt` | `False` | 塩橋を探すか |
| `find_hydrophobic` | `False` | 疎水性接触を探すか |
| `hbond_min_angle` | `110.0` | 水素がある場合の D-H…A 最小角度 |
| `hbond_heavy_min_angle` | `90.0` | 水素がない場合の X-D…A 最小角度 |
| `label_interface` | `True` | 残基ラベルを描くか |
| `find_pi` | `False`（カーネル）／`True`（GUI/CLI） | π–π スタッキングを探すか |
| `pi_cutoff` | `5.5` | 芳香環の重心間距離の上限 |
| `pi_parallel_angle` | `30.0` | 平行スタッキングの法線角度の上限 |
| `pi_t_angle` | `60.0` | T 字型スタッキングの法線角度の下限 |
| `pi_max_offset` | `2.0` | 平行スタッキングの横方向オフセットの上限 |
| `pi_planarity` | `0.35` | 環原子の共平面 RMS の上限 |
| `use_plip` | `False` | 外部 PLIP で π–π を補完するか |
| `plip_pdb` | `None` | PLIP への PDB 入力。空なら一時的に書き出す |

### 5.2 `core.analyze(atoms_a, atoms_b, options=None, obj_a="A", obj_b="B")`

```python
result.iface_a / result.iface_b        # set[ResidueKey]
result.hbonds                          # list[Interaction]
result.salt_bridges                    # list[Interaction]
result.hydrophobic_contacts            # list[HydrophobicContact]
result.pi_stacks                       # list[PiStack]
result.stats                           # 原子数、接触ペア数、所要時間、種類別件数、PLIP 件数
result.warnings                        # list[str]
result.total_interactions
result.obj_a / result.obj_b / result.options
```

`PiStack`：`ring_a`/`ring_b`（`Ring`）、`distance`、`angle`、`offset`、`geometry`（`parallel`/`t-shaped`/`parallel (PLIP)`/`t-shaped (PLIP)`）、`source`。

### 5.3 `controller.analyze(...)`

```python
controller.analyze(obj_a=None, obj_b=None, options=None,
                   export=False, outdir=None, basename=None,
                   width=1600, height=1200, dpi=150, save_session=True)
```

- まず `resolve_pair()` で「分子オブジェクトがちょうど 2 つ」を検証し、原子を読み、`core` を実行し、必要なら PLIP を走らせ、描画し、必要なら書き出します。
- ユーザーが直せる問題は `core.AnalysisError` を送出し、GUI が捕捉してダイアログを表示します。
- 書き出しの失敗は警告に降格し、解析結果を止めません。
- 自動解析では PLIP を強制的に無効化します（PLIP は数秒かかることがあり、0.8 秒のポーリングには向かないため）。

### 5.4 `render.export_bundle(...)`

```python
render.export_bundle(result, outdir, basename=None,
                     width=1600, height=1200, dpi=150,
                     save_session=True, transparent=True)
```

`{"png": ..., "csv": ..., "pse": ..., "warnings": [...]}` を返します。PNG は `ray_opaque_background=0` と白の `bg_rgb` で実現し、CSV は UTF-8（BOM 付き）で書き出します。

### 5.5 PyMOL オブジェクト名

| オブジェクト | 内容 |
|---|---|
| `PTI_complex` | 2 つのオブジェクトを統合した複製（構図／出力用） |
| `PTI_iface_A` / `PTI_iface_B` | 界面残基の選択 |
| `PTI_Hbonds` / `PTI_hbond_0001...` | 水素結合の集約／個別 |
| `PTI_salt_*` / `PTI_salt_bridges` | 塩橋の個別／集約 |
| `PTI_hydrophobic_*` / `PTI_hydrophobic` | 疎水性接触の個別／集約 |
| `PTI_PiStacks` | π–π 重心の CGO 集約（マゼンタの点線 + 小球） |

---

## 6. 判定ルール（検証可能）

### 6.1 界面残基

- 2 つのオブジェクトの**すべての重原子**を読みます。タンパク質、核酸、リガンド、水、イオンのいずれも片側になれます。
- `max(4.0, cutoff)` を接触しきい値とし、B 側にグリッドを構築して A 側の各原子で近傍を検索します。
- 重原子対の距離がしきい値以下なら、両側の残基を界面に計上します。
- 残基は `(resn, resi, ins_code, chain, segi)` で重複排除し、残基ごとにラベルを 1 つ（`CA` を優先、なければ最初の重原子）付けます。書式は `RES`+`resi`。

### 6.2 水素結合

- タンパク質：主鎖 N（Pro を除く）と側鎖の供与体、O/S の受容体。`CYS/SG` は弱い供与体／受容体。
- 核酸：塩基の N6/N1/N2/N3/N4 が供与体、N1/N3/N7/O2/O4/O6 が受容体。リン酸／糖の O は受容体。糖ヒドロキシルの O は明示的な H がある場合のみ供与体。
- 水：O は受容体。明示的な H がある場合のみ供与体。
- リガンド：N を汎用の供与体、N/O/S を受容体とする。O/S は明示的な H がある場合のみ供与体。
- イオンは水素結合に関与しません。ログにその旨を記します。
- 距離 ≤ `cutoff`。水素がある場合は D-H…A ≥ 110°、ない場合は X-D…A ≥ 90°。重原子の隣接がない場合は距離のみで記録し、その旨を付けます。
- 強度：≤3.2 Å strong、≤4.0 Å moderate、それ以外は weak。

### 6.3 塩橋（任意）

- タンパク質：`ASP OD1/OD2`、`GLU OE1/OE2`、C 末端の `O/OXT` が負。`LYS NZ`、`ARG NE/NH1/NH2`、`HIS ND1/NE2`、N 末端の `N` が正。
- 核酸：`OP1/OP2/O1P/O2P/O3P` を −1 として扱います。
- 金属イオン：`ION_CHARGES` による形式電荷。
- リガンド：`LIGAND_NEGATIVE_OXYGENS` にある O を −1 として扱います。これは名前によるヒューリスティックで、形式電荷は読みません。
- 距離 ≤ `salt_cutoff` かつ電荷が逆。同一残基対では最も近い 1 件だけを残します。

### 6.4 疎水性界面（任意）

- タンパク質側鎖の炭素、核酸の炭素、リガンドの炭素が関与できます。水とイオンは除外。
- 炭素–炭素距離 ≤ `hydrophobic_cutoff`。同一残基対で重複排除し、最も近い 1 件を残します。
- オレンジの点線で、疎水性パッチを素早く見つけるための表示であり、分子表面ではありません。

### 6.5 π–π スタッキング

**ネイティブな幾何判定**（既定）：

- タンパク質の Phe/Tyr/Trp/His と核酸のプリン／ピリミジン環。環テンプレートの原子名で座標を取り、重心、SVD 平面、法線を計算します。
- 重心間距離 ≤ `pi_cutoff=5.5 Å`、環原子の共平面 RMS ≤ `0.35 Å`。
- 平行：法線角度 ≤ 30° かつ横方向オフセット ≤ 2.0 Å。T 字型：法線角度 ≥ 60°。
- リガンドの芳香環は原子名から推測しません（PDB では結合次数が欠けていることが多いため）。したがってネイティブ解析がリガンドの π–π を捏造することはありません。

**外部 PLIP による補完**（任意）：

- ローカルに PLIP 環境が必要です。プラグインは `PTI_PLIP_PYTHON` → `~/plip-env/python.exe` → `plip` コマンドの順で探します。
- GUI で「外部 PLIP で π–π を補完」を有効にし、**元の複合体 PDB を指定することを優先**してください。PyMOL が一時的に書き出した PDB はリガンドの CONECT／芳香性を失うことがあり、PLIP が芳香環を飽和環と誤判定する原因になります。
- PLIP は `plip.plipcmd -f complex.pdb -x -s --nohydro` として実行し、`report.xml` の `pi_stack` を読みます。`type=P` は平行、`type=T` は T 字型として記録します。
- 結果はネイティブの π–π と統合して重複排除します。PLIP の失敗は警告のみで、ネイティブ解析を止めません。

---

## 7. 出力

```text
PTI_<A>_<B>.png    1600×1200 RGBA、透明背景
PTI_<A>_<B>.csv    相互作用の一覧（UTF-8 BOM）
PTI_<A>_<B>.pse    解析後の PyMOL セッション
```

PNG の実測値：RGBA、四隅 `(255,255,255,0)`、分子領域の alpha=255、構図 `buffer=1.2`。

> **ライセンスに関する注意**：未許諾／評価版の PyMOL は、レイトレンダリング画像に Schrödinger の評価版透かし（ウォーターマーク）を重ねることがあります。これは PyMOL のライセンス上の挙動であり、プラグインが描画したものではありません。アルファチャンネル自体は影響を受けません。きれいな図が必要な場合は許諾済みの PyMOL を使用してください。

---

## 8. エッジケースとメッセージ

| 状況 | 動作 |
|---|---|
| 分子オブジェクトが 0 個 | 「分子オブジェクトが検出されません」と表示し、解析しない |
| 分子オブジェクトが 1 個 | 1 個しか検出されない旨を表示。ちょうど 2 個が必要 |
| 分子オブジェクトが 3 個以上 | N 個検出したと表示して停止。余分なオブジェクトの削除を求める |
| オブジェクト名に空白／特殊文字 | 警告に列挙。`rename` して再試行 |
| しきい値内に相互作用なし | 「相互作用が見つかりません」とダイアログ表示。界面残基は界面しきい値で引き続きラベル付けされる旨を明記 |
| 構造に `resn/resi` がない | `AnalysisError` を送出し、欠落フィールドを示してその回の解析を停止 |
| 水素原子がない | 通常どおり解析し、重原子距離と X-D…A 角度で判定した旨を表示 |
| `CA` を持たないタンパク質界面残基 | 最初の重原子でラベル付けし、スキップしない |
| リガンドの電荷が不明 | 塩橋は名前ヒューリスティック。形式電荷の確認をログで促す |
| リガンド環をネイティブに認識できない | ネイティブではスキップして通知。PLIP を有効にし元の PDB を指定可能 |
| PLIP が未インストール | インストール方法／パスを案内。ネイティブ π–π は継続 |
| PLIP 入力に芳香性がない | 元の PDB への変更を案内。例外は送出しない |
| 出力ディレクトリに書き込めない | 解析結果は保持し、書き出しの警告をログに表示 |

---

## 9. テストと受け入れ試験

本機（PyMOL 2.4.0 / Python 3.7.7 / Windows）での実測：

```text
tests/test_headless.py     ALL 86 CHECKS PASSED
tests/gui_default.py       PASS（既定 5.0 / salt off / hydro off / labels on、自動解析 result=True, hbonds=8）
tests/test_plip_bridge.py  1EVE：parallel (PLIP) 2 件、3.88/4.12 Å
install.py --dry-run       pmg_tk/startup を検出
install.py --dir <temp>    8 ファイルをコピー、__pycache__ なし
```

主要な実測値（1YCR、鎖 A = MDM2（85 aa）、鎖 B = p53 ペプチド（13 aa））：

| 項目 | 5.0 Å | 3.0 Å | 2.5 Å |
|---|---:|---:|---:|
| 界面残基 A / B | 24 / 11 | 17 / 11 | 17 / 11 |
| 水素結合 | 8 | 0 | 0 |
| 塩橋（有効時） | 1 | — | — |
| 疎水性接触（有効時） | 10 対 / 23 原子 | — | — |

カバレッジ：リガンド／核酸／水／イオンの 4 種類の界面、ネイティブ π–π の平行／T 字型、核酸環、PLIP XML の解析と A/B 対応付け。

再実行：

```powershell
$env:PYTHONIOENCODING = 'utf-8'
& "<PyMOL インストール先>\python.exe" -u -m pymol -cq .\tests\test_headless.py
```

---

## 10. 既知の制限

- **独立した分子オブジェクトが 2 つ**必要です。1 つのオブジェクト内にあるタンパク質＋リガンド／水／イオンは、先に `create` で分割してください。
- リガンドの形式電荷は読まず、塩橋は原子名のヒューリスティックを使います。厳密な電荷状態には外部ツールでの前処理が必要です。
- 水素原子を生成せず、プロトン化／互変異性も扱いません。水素がない場合の水素結合は幾何的な近似です。
- 水が供与体になるには明示的な H が必要です。結晶水には通常 H がないため、主に受容体として働きます。
- 金属配位結合は本プラグインの塩橋／水素結合ではありません。現状は電荷と距離による塩橋のヒントのみを出します。
- ネイティブ π–π はタンパク質／核酸のテンプレート環のみを認識します。リガンド環には PLIP の補完が必要です。
- PLIP は任意の外部依存で、プラグインには同梱されません。その環境は利用者が用意する必要があります。
- 評価版 PyMOL の透かしはプラグイン側では除去できません。

## 11. バージョン履歴

- `1.2.0` — ネイティブ π–π スタッキングと任意の PLIP 補完を追加。ヘッドレス受け入れ試験 86 項目。ドキュメント更新。
- `1.1.0` — タンパク質–タンパク質／リガンド／核酸／水–イオンに対応。ヘッドレス受け入れ試験 68 項目。
- `1.0.0` — 最初のインストール可能版（タンパク質–タンパク質）。

## 12. ライセンスと配布物

コードは **BSD 3-Clause License** で提供されます（`LICENSE` を参照）。PyMOL 自身が使う PyQt のエコシステムと互換です。

| ファイル | 説明 |
|---|---|
| `pymol_pti/` | プラグインパッケージ（`__init__.py` を含む 8 つの `.py` モジュール） |
| `install.py` | インストール／アンインストールスクリプト |
| `dist/pymol_pti-1.2.0.zip` | PyMOL Plugin Manager 用パッケージ |
| `tests/test_headless.py` | ヘッドレス受け入れ試験 86 項目 |
| `testdata/1YCR.pdb` | タンパク質–ペプチドの受け入れ試験データ |
| `test_output/` | 試験／出力の生成物（実行時に生成、バージョン管理外） |
