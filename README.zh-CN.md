# Protein Interface Analysis (PTI) — PyMOL 蛋白互作分析插件

[English](README.md) | **简体中文** | [日本語](README.ja.md)

面向 **PyMOL ≥ 2.4.0** 的 Qt GUI 插件：把「导入两个分子 → 自动找界面残基 → 画氢键/盐桥/疏水界面/π–π 堆积 → 出透明 PNG」整条流程自动化。

**v1.2.0 支持：**

| A 侧 | B 侧 | 典型用途 |
|---|---|---|
| 蛋白 | 蛋白/多肽 | 蛋白–蛋白复合物 |
| 蛋白/核酸 | 配体（HETATM） | 蛋白–小分子、蛋白–辅因子 |
| 蛋白 | 核酸（DNA/RNA） | 蛋白–DNA、蛋白–RNA |
| 蛋白/核酸/配体 | 水、离子 | 晶体水/金属离子界面 |

默认行为：**5.0 Å 氢键**、自动查找并标注界面残基、**原生 π–π 堆积开启**；盐桥和疏水界面默认关闭；阈值可切到 **3.0 / 2.5 Å**。

---

## 1. 功能一览

| 功能 | 默认 | 说明 |
|---|---|---|
| 自动界面残基 | 开 | 恰好两个分子对象时，QTimer 每 0.8 s 检查并自动分析；每个界面残基一个标签 |
| 氢键 | 开，5.0 Å | 重原子距离 + 供体/受体 + 角度；支持蛋白、核酸、配体、水 |
| 盐桥 | 关 | 蛋白带电基团、核酸磷酸、配体羧酸/磷酸氧、金属离子；默认 4.0 Å |
| 疏水界面 | 关 | 蛋白侧链碳 + 核酸/配体碳；默认 4.0 Å，橙色虚线 |
| π–π 堆积 | 开，5.5 Å | 原生几何判定（Phe/Tyr/Trp/His + 核酸碱基）；配体环可选用外部 PLIP 补充 |
| 透明 PNG | 一键 | 1600×1200、150 dpi、RGBA，四角 alpha=0 |
| CSV / PSE | 一键 | 互作明细表 + 可复现会话 |
| 无结果提示 | 内置 | 阈值内没有互作时明确说明，不抛异常 |
| 对象数校验 | 内置 | 0/1/≥3 个分子对象时中文提示并停止 |

---

## 2. 文件组成与模块职责

```text
pymol-pti/
├─ pymol_pti/                  # 插件包（ZIP 的唯一顶层目录）
│  ├─ __init__.py              # 菜单、PyMOL 命令、自动分析定时器
│  ├─ gui.py                   # Qt GUI 面板
│  ├─ controller.py            # 对象校验、分析编排、摘要、自动分析
│  ├─ core.py                  # 纯 Python 几何/化学内核（不依赖 PyMOL）
│  ├─ pymol_io.py              # PyMOL 读写、选择、标签、距离线、显示
│  ├─ render.py                # 透明 PNG/CSV/PSE 导出
│  ├─ plip_bridge.py           # 可选外部 PLIP 调用与 XML 解析
│  └─ constants.py             # 版本、颜色、阈值、残基分类表
├─ pti_plugin.py               # 兼容入口
├─ install.py                  # 安装/卸载到 PyMOL startup
├─ tests/                      # 无头/有头验收
├─ testdata/1YCR.pdb           # 蛋白–多肽测试数据
├─ test_output/                # 测试产物（不进入发布 ZIP）
└─ dist/                       # 发布 ZIP
```

### 2.1 模块职责

- **`__init__.py`**：`__init_plugin__` 注册菜单 `PluginQt > Protein Interface Analysis (PTI)`，注册 5 个命令，启动 0.8 s 自动分析定时器；Qt 菜单 API 不可用时回退到传统 `app.menuBar`，仍失败可用 `pti_panel`。
- **`gui.py`**：对象下拉、阈值下拉、盐桥/疏水/π–π/标签/自动分析复选框、PLIP 可选路径、输出设置、按钮、日志和状态栏。
- **`controller.py`**：唯一的编排层；校验“恰好两个分子对象”、调用 `core.analyze`、可选 PLIP 补充、`pymol_io.apply_result`、`render.export_bundle`，维护 `STATE` 和中文摘要。
- **`core.py`**：纯 Python 内核，输入 `AtomRecord` 列表；网格近邻、界面残基、氢键、盐桥、疏水接触、π–π 几何；不 import PyMOL，可单测。
- **`pymol_io.py`**：对象发现与分类、`AtomRecord` 读取、`PTI_*` 选择/距离对象/标签/CGO 显示、清理。
- **`render.py`**：透明 ray 渲染、取景、PNG/CSV/PSE；导出失败降级为 warning。
- **`plip_bridge.py`**：发现外部 PLIP 环境、运行 `plip.plipcmd`、解析 `report.xml` 的 `pi_stack`，映射回对象 A/B。PLIP 不随插件分发。
- **`constants.py`**：版本、阈值、颜色、残基分类、供体/受体表、π 环模板、对象前缀。

---

## 3. 安装

### 方式 A：一键安装脚本（推荐）

在仓库根目录执行（把 `<PyMOL安装目录>` 换成本机实际路径；Windows 示例为
`C:\Program Files\PyMOL` 或 `C:\Users\<用户名>\PyMOL`）：

```powershell
& "<PyMOL安装目录>\python.exe" .\install.py
```

不带参数时 `install.py` 会自动探测安装目录下的 startup 目录：

```text
<PyMOL安装目录>\Lib\site-packages\pmg_tk\startup
```

也可显式指定目标目录：`& "<PyMOL安装目录>\python.exe" .\install.py --dir "<startup 目录>"`。

安装后重启 PyMOL，菜单出现：

```text
Plugin > PluginQt > Protein Interface Analysis (PTI)
```

> PyMOL 2.4 的 `pymol.plugins.get_startup_path(True)` 在本机返回空列表，`%APPDATA%\pymol\startup` 单独存在也不一定被加载。`install.py` 优先探测安装目录下的 `pmg_tk/startup`，找不到才回退 `%APPDATA%\pymol\startup` 并提示。

### 方式 B：Plugin Manager 安装 ZIP

1. 取得 `dist/pymol_pti-1.2.0.zip`。
2. `Plugin > Plugin Manager > Install New Plugin`。
3. 选择 ZIP；ZIP 内只有一个顶层包 `pymol_pti/`，含 `__init__.py`。
4. 重启 PyMOL。

### 方式 C：手动复制

```powershell
Copy-Item -Recurse -Force .\pymol_pti `
  "<PyMOL安装目录>\Lib\site-packages\pmg_tk\startup\pymol_pti"
```

不要复制 `__pycache__`。

### 卸载

```powershell
& "<PyMOL安装目录>\python.exe" .\install.py --uninstall
```

或手动删除 startup 下的 `pymol_pti` 文件夹并重启。

---

## 4. 快速使用

### 4.1 准备两个分子对象

插件要求**恰好两个分子对象**，对象名不能有空格/特殊字符。四类组合都支持：

```text
# 蛋白–蛋白/多肽（两个对象）
load complex.pdb, raw
create receptor, raw and chain A
create peptide,  raw and chain B
delete raw

# 蛋白–配体（蛋白一个对象、配体一个对象）
load protein.pdb, receptor
load ligand.pdb,  ligand

# 蛋白–核酸
load protein.pdb, protein
load dna.pdb,     dna

# 蛋白–水/离子
load complex.pdb, raw
create protein, raw and polymer
create waters,  raw and resn HOH
create ions,    raw and resn ZN+MG+CA+NA+CL
delete raw
```

如果复合物是**一个对象**（蛋白+配体/水/离子在同一个 PDB 里），先拆成两个对象：

```text
create receptor, 1ABC and polymer
create ligand,   1ABC and resn LIG
# 或 create waters, 1ABC and resn HOH
delete 1ABC
```

> 插件不自动拆分同一对象内的多个分子；这是为了遵守“对象数必须恰好为两个，否则停止分析”的验收边界。

### 4.2 GUI 流程（推荐）

1. 载入两个对象（如 `receptor`、`ligand`）。
2. 菜单 `Plugin > PluginQt > Protein Interface Analysis (PTI)` 打开面板。
3. 保持默认：5.0 Å、盐桥/疏水不勾选、`标注界面残基`、`π–π 堆积`、`自动分析` 勾选。
4. 载入后 0.8 s 内自动分析；也可点 **分析并标注**。
5. 点 **一键分析并出图** → PNG/CSV/PSE。
6. 需要 3 Å / 2.5 Å：下拉切换后重新分析。
7. 需要盐桥/疏水：勾选后重新分析。
8. 需要配体 π–π：勾选 PLIP 并指定原始复合物 PDB，然后手动分析。

默认输出目录 `%USERPROFILE%\PTI_output`；文件名留空自动为 `PTI_<对象A>_<对象B>.png`。

### 4.3 命令流程

```text
pti_panel

# 自动取当前恰好两个对象，默认 5 Å 氢键 + 原生 π–π
pti_analyze

# 指定对象、5 Å、氢键开、盐桥关、疏水关、标签开
pti_analyze receptor, ligand, 5.0, 1, 0, 0, 1

# 3 Å + 盐桥 + 疏水 + 标签
pti_analyze receptor, ligand, 3.0, 1, 1, 1, 1

# 分析并直接出图到指定目录
pti_analyze receptor, ligand, 2.5, 1, 0, 0, 1, 1, C:/figures

# 只导出当前视图为透明 PNG
pti_export C:/figures/view.png

pti_auto 0
pti_summary
pti_clear
```

参数顺序：

```text
pti_analyze [objA], [objB], [cutoff], [hbonds], [salt], [hydrophobic],
            [label], [export], [outdir], [width], [height], [dpi],
            [pi], [plip], [plip_pdb]
```

布尔值用 `1/0`；`objA/objB` 留空时自动取当前两个分子对象。`pi=1` 默认开启原生 π–π；`plip=1` 需要本机安装 PLIP，`plip_pdb` 建议给原始复合物 PDB。

---

## 5. 关键函数与参数

### 5.1 `core.AnalysisOptions`

| 参数 | 默认 | 含义 |
|---|---|---|
| `cutoff` | `5.0` | 氢键重原子距离上限（Å）；只允许 5.0/3.0/2.5 |
| `interface_cutoff` | `None` | 界面残基接触阈值；`None` = `max(4.0, cutoff)` |
| `salt_cutoff` | `4.0` | 盐桥带电基团距离上限 |
| `hydrophobic_cutoff` | `4.0` | 疏水碳–碳距离上限 |
| `find_hbonds` | `True` | 是否找氢键 |
| `find_salt` | `False` | 是否找盐桥 |
| `find_hydrophobic` | `False` | 是否找疏水 |
| `hbond_min_angle` | `110.0` | 有氢时 D-H…A 最小角度 |
| `hbond_heavy_min_angle` | `90.0` | 无氢时 X-D…A 最小角度 |
| `label_interface` | `True` | 是否画残基标签 |
| `find_pi` | `False`（内核）/ `True`（GUI/CLI） | 是否找 π–π 堆积 |
| `pi_cutoff` | `5.5` | 芳环质心距离上限 |
| `pi_parallel_angle` | `30.0` | 平行堆积最大法线夹角 |
| `pi_t_angle` | `60.0` | T 型堆积最小法线夹角 |
| `pi_max_offset` | `2.0` | 平行堆积最大横向偏移 |
| `pi_planarity` | `0.35` | 环原子共面 RMS 上限 |
| `use_plip` | `False` | 是否用外部 PLIP 补充 π–π |
| `plip_pdb` | `None` | PLIP 输入 PDB；留空则临时导出 |

### 5.2 `core.analyze(atoms_a, atoms_b, options=None, obj_a="A", obj_b="B")`

```python
result.iface_a / result.iface_b        # set[ResidueKey]
result.hbonds                          # list[Interaction]
result.salt_bridges                    # list[Interaction]
result.hydrophobic_contacts            # list[HydrophobicContact]
result.pi_stacks                       # list[PiStack]
result.stats                           # 原子数、接触对数、耗时、分类计数、PLIP 计数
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

- 先 `resolve_pair()` 校验“恰好两个分子对象”；再读原子、跑 `core`、可选 PLIP、绘图、可选导出。
- 用户可修复的问题抛 `core.AnalysisError`（中文）；GUI 捕获后弹窗。
- 导出失败降级为 warning，不阻断分析结果。
- 自动分析强制关闭 PLIP（PLIP 可能耗时数秒，不适合 0.8 s 轮询）。

### 5.4 `render.export_bundle(...)`

```python
render.export_bundle(result, outdir, basename=None,
                     width=1600, height=1200, dpi=150,
                     save_session=True, transparent=True)
```

返回 `{"png": ..., "csv": ..., "pse": ..., "warnings": [...]}`。PNG 由 `ray_opaque_background=0` + 白色 `bg_rgb` 实现；CSV 用 UTF-8 BOM。

### 5.5 PyMOL 对象命名

| 对象 | 内容 |
|---|---|
| `PTI_complex` | 两个对象合并副本（取景/出图） |
| `PTI_iface_A` / `PTI_iface_B` | 界面残基选择 |
| `PTI_Hbonds` / `PTI_hbond_0001...` | 氢键汇总/单条 |
| `PTI_salt_*` / `PTI_salt_bridges` | 盐桥单条/汇总 |
| `PTI_hydrophobic_*` / `PTI_hydrophobic` | 疏水接触单条/汇总 |
| `PTI_PiStacks` | π–π 质心 CGO 汇总（品红虚线 + 小球） |

---

## 6. 判定规则（可复核）

### 6.1 界面残基

- 读取两个对象的**全部重原子**；蛋白、核酸、配体、水、离子都可作为一侧。
- 以 `max(4.0, cutoff)` 为接触阈值，B 侧建网格，A 侧逐原子查邻域。
- 任一重原子对距离 ≤ 阈值 → 两侧残基计入界面。
- 残基按 `(resn, resi, ins_code, chain, segi)` 去重；每个残基一个标签（优先 `CA`，否则首个重原子），格式 `RES`+`resi`。

### 6.2 氢键

- 蛋白：主链 N（Pro 除外）/侧链供体，O/S 受体；`CYS/SG` 弱供体/受体。
- 核酸：碱基 N6/N1/N2/N3/N4 供体、N1/N3/N7/O2/O4/O6 受体；磷酸/糖 O 受体；糖羟基 O 仅在显式 H 时供体。
- 水：O 受体；只有显式 H 时才是供体。
- 配体：N 作为通用供体，N/O/S 作为受体；O/S 仅在显式 H 时供体。
- 离子不参与氢键，日志会说明。
- 距离 ≤ `cutoff`；有氢时 D-H…A ≥110°，无氢时 X-D…A ≥90°；无重原子邻居时按距离-only 记录并标注。
- 强度：≤3.2 Å strong，≤4.0 Å moderate，其余 weak。

### 6.3 盐桥（可选）

- 蛋白：`ASP OD1/OD2`、`GLU OE1/OE2`、C 端 `O/OXT` 为负；`LYS NZ`、`ARG NE/NH1/NH2`、`HIS ND1/NE2`、N 端 `N` 为正。
- 核酸：`OP1/OP2/O1P/O2P/O3P` 为 −1。
- 金属离子：按 `ION_CHARGES` 取形式电荷。
- 配体：`LIGAND_NEGATIVE_OXYGENS` 中的 O 按 −1；这是名称启发式，不读取形式电荷。
- 距离 ≤ `salt_cutoff` 且电荷相反；同一残基对只保留最近一条。

### 6.4 疏水界面（可选）

- 蛋白侧链碳、核酸碳、配体碳均可参与；水/离子排除。
- 碳–碳距离 ≤ `hydrophobic_cutoff`；同一残基对去重，保留最近一条。
- 橙色虚线，用于快速定位疏水补丁，不是分子表面。

### 6.5 π–π 堆积

**原生几何**（默认）：

- 蛋白 Phe/Tyr/Trp/His 与核酸嘌呤/嘧啶环；按环模板原子名取坐标，计算质心、SVD 平面、法线。
- 质心距 ≤ `pi_cutoff=5.5 Å`；环原子共面 RMS ≤ `0.35 Å`。
- 平行：法线夹角 ≤30° 且横向偏移 ≤2.0 Å；T 型：法线夹角 ≥60°。
- 配体芳香环不按原子名猜测（PDB 常缺键级），因此原生分析不虚构配体 π–π。

**外部 PLIP 补充**（可选）：

- 需要本机有 PLIP 环境；插件按 `PTI_PLIP_PYTHON` → `~/plip-env/python.exe` → `plip` 命令顺序查找。
- GUI 勾选“使用外部 PLIP 补充 π–π”，并**优先指定原始复合物 PDB**。PyMOL 临时导出的 PDB 可能丢失配体 CONECT/芳香性，导致 PLIP 把芳环误判为饱和环。
- PLIP 以 `plip.plipcmd -f complex.pdb -x -s --nohydro` 运行，读取 `report.xml` 的 `pi_stack`；`type=P` 记为平行，`type=T` 记为 T 型。
- 结果与原生 π–π 合并去重；PLIP 失败只记 warning，不阻断原生分析。

---

## 7. 输出

```text
PTI_<A>_<B>.png    1600×1200 RGBA，透明背景
PTI_<A>_<B>.csv    互作明细（UTF-8 BOM）
PTI_<A>_<B>.pse    分析后的 PyMOL 会话
```

PNG 实测：RGBA；四角 `(255,255,255,0)`；分子区域 alpha=255；取景 `buffer=1.2`。

> **许可证提示**：未授权/评估版 PyMOL 可能在 ray 渲染图中叠加 Schrödinger 评估水印。这是 PyMOL 许可证行为，不是插件绘制内容；透明通道本身不受影响。需要干净出图请使用已授权的 PyMOL。

---

## 8. 边界情况与提示

| 情况 | 行为 |
|---|---|
| 0 个分子对象 | 提示“未检测到分子对象”，不分析 |
| 1 个分子对象 | 提示只检测到 1 个，需要恰好两个 |
| ≥3 个分子对象 | 提示检测到 N 个并停止；要求删除多余对象 |
| 对象名含空格/特殊字符 | 列在警告中；请 `rename` 后重试 |
| 阈值内无互作 | 弹窗“未找到任何互作”，说明界面残基仍按界面阈值标注 |
| 结构缺 `resn/resi` | `AnalysisError`，指出缺失字段，停止该次分析 |
| 无氢原子 | 正常分析，提示按重原子距离与 X-D…A 角度判定 |
| 无 `CA` 的蛋白界面残基 | 用首个重原子标注，不跳过 |
| 配体电荷未知 | 盐桥按名称启发式，日志提示核对形式电荷 |
| 配体环无法原生识别 | 原生跳过并提示；可开 PLIP 并指定原始 PDB |
| PLIP 未安装 | 提示安装命令/路径；原生 π–π 继续 |
| PLIP 输入无芳香性 | 提示改用原始 PDB；不抛异常 |
| 导出目录不可写 | 分析结果保留，导出 warning 显示在日志 |

---

## 9. 测试与验收

本机（PyMOL 2.4.0 / Python 3.7.7 / Windows）实测：

```text
tests/test_headless.py     ALL 86 CHECKS PASSED
tests/gui_default.py       PASS（默认 5.0 / salt off / hydro off / labels on；自动分析 result=True, hbonds=8）
tests/test_plip_bridge.py  1EVE：2 条 parallel (PLIP)，3.88/4.12 Å
install.py --dry-run       检测到 pmg_tk/startup
install.py --dir <temp>    复制 8 个文件，无 __pycache__
```

关键实测数据（1YCR，链 A=MDM2（85 aa），链 B=p53 肽（13 aa））：

| 项目 | 5.0 Å | 3.0 Å | 2.5 Å |
|---|---:|---:|---:|
| 界面残基 A / B | 24 / 11 | 17 / 11 | 17 / 11 |
| 氢键 | 8 | 0 | 0 |
| 盐桥（开启时） | 1 | — | — |
| 疏水接触（开启时） | 10 对 / 23 原子 | — | — |

测试覆盖：配体/核酸/水/离子四类界面、原生 π–π 平行/T 型、核酸环、PLIP XML 解析与 A/B 映射。

复跑：

```powershell
$env:PYTHONIOENCODING = 'utf-8'
& "<PyMOL安装目录>\python.exe" -u -m pymol -cq .\tests\test_headless.py
```

---

## 10. 已知限制

- 必须**两个独立分子对象**；同一对象内的蛋白+配体/水/离子需先 `create` 拆分。
- 配体形式电荷不读取，盐桥用原子名启发式；严格电荷态需外部工具预处理。
- 不生成氢原子、不做质子化/互变异构；无氢时氢键为几何近似。
- 水作为供体需要显式 H；晶体水通常没有 H，因此主要作为受体。
- 金属配位键不是本插件的盐桥/氢键；当前只按电荷距离给出盐桥提示。
- 原生 π–π 只识别蛋白/核酸的模板环；配体环需 PLIP 补充。
- PLIP 是外部可选依赖，不随插件分发；其安装环境需用户自备。
- 评估版 PyMOL 的水印无法由插件去除。

## 11. 版本

- `1.2.0` — 新增原生 π–π 堆积与可选 PLIP 补充；86 项无头验收；文档更新。
- `1.1.0` — 支持蛋白–蛋白/配体/核酸/水–离子；68 项无头验收。
- `1.0.0` — 首个可安装版本（蛋白–蛋白）。

## 12. 许可与交付

代码采用 **BSD 3-Clause License**，见 `LICENSE`；与 PyMOL 使用的 PyQt 生态兼容。

| 文件 | 说明 |
|---|---|
| `pymol_pti/` | 插件包（8 个 `.py` 模块含 `__init__.py`） |
| `install.py` | 安装/卸载脚本 |
| `dist/pymol_pti-1.2.0.zip` | PyMOL Plugin Manager 安装包 |
| `tests/test_headless.py` | 86 项无头验收 |
| `testdata/1YCR.pdb` | 蛋白–多肽验收数据 |
| `test_output/` | 测试/导出产物（运行时生成，不纳入版本库） |
