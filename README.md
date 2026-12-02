# 斑马鱼分节时钟

QCB2026 期末干实验。我们从斑马鱼单细胞的延迟负反馈出发，研究相邻细胞如何经 Delta–Notch 协调节拍，以及这种局域耦合如何在细胞群中形成同步和行波。

## 2026-12-02 更新

新增转录／翻译反应链与动画，更新 Lewis 单细胞相图和参数扫描图。可用同一组 Lewis 参数比较固定延迟与反应链，也可直接用现有归档重画两张扫描图。[更新日志](CHANGELOG.md) · [详细运行说明](experiments/wp1_single_cell/lewis2003/README.md)

## 从这里开始

1. **看项目。** [组员版研究设计 PDF](report/斑马鱼分节时钟-小组研究设计.pdf)介绍三个研究板块。[可编辑研究设计](references/literature_notes/研究设计.md)供讨论时补充和修改。
2. **看已有结果。** [Lewis 图 3C–E 的时序、相图和新版扫描图](results/figures/lewis2003/README.md)已生成，另有[级联反应的算例与动画](results/figures/reaction_chain/README.md)。现有 [100 点一维和 4,000 点二维扫描汇总](results/statistics/lewis2003/README.md)来自固定延迟模型。
3. **选一项一起做。** 从下表选感兴趣的方向。在相应 Issue 里留言认领并说明准备先核对什么，也可以在群里提出想做的问题。需要跑代码时看[运行示例](#运行示例)和 [Lewis 操作说明](experiments/wp1_single_cell/lewis2003/README.md)。

## 可认领的第一轮任务

| 任务 | 第一份可复核的成果 |
| --- | --- |
| [WP0 · Webb 真实轨迹首检](data/raw/webb2016/README.md) | 从同一培养批次取两条扣背景的 Her1-YFP 时序，交一张标注时间单位的图和可回查原表的字段说明 |
| [WP1 · 核验 Lewis 边界与级联对照](experiments/wp1_single_cell/README.md) | 从叠有理论首失稳线的二维图选点复算，并比较同均值下固定延迟与反应链的时序 |
| [WP2 · 两细胞文献基准](experiments/wp2_coupling/README.md) | 核对 Lewis 图 4 的方程和参数，先交一份带出处的参数表及无耦合时的相位漂移对照 |
| [WP3 · 局域相位链基准](experiments/wp3_population/README.md) | 用 Morelli 相位模型做一维均匀链的有无耦合对照，检查共同频率与解析式是否一致 |

四项可以分别启动。首次提交可以是一张图、一份数据或参数核对表，附命令、参数和来源。代码和结果可走分支与 Pull Request，问题与讨论记在对应 Issue。跨工作包要交接的变量和文件见 [实验路线](experiments/README.md)。

## Python 环境

项目使用 Python 3.14 和仓库根目录下的 `.venv`。可以使用 Miniconda 提供的 Python 3.14。首次配置时，在 PowerShell 中把下面的路径换成你电脑上的 Python 3.14 解释器路径。已有 `.venv` 时可直接检查版本。

Windows 下建议把仓库克隆到层级较少的工作目录，扫描归档的文件名较长。

```powershell
$python314 = '你的 Python 3.14 解释器的完整路径'
& $python314 --version
& $python314 -m venv .venv
```

用项目自己的解释器检查版本。读取 Excel、绘图和运行 notebook 所需的包列在 [requirements.txt](requirements.txt) 中，可以按下面的命令安装。

```powershell
.\.venv\Scripts\python.exe --version
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
```

## 运行示例

从仓库根目录任选一条命令，生成 Lewis 3C 的时序与相图、运行 10 级反应链，或用共享汇总重画二维扫描图。新图写到本地 `results/local/`。扫描和动画命令见 [WP1 操作说明](experiments/wp1_single_cell/lewis2003/README.md)。

```powershell
.\.venv\Scripts\python.exe -B -m experiments.wp1_single_cell.lewis2003.main --a 4.5 --output-dir results/local/checks/lewis_3c
.\.venv\Scripts\python.exe -B -m experiments.wp1_single_cell.lewis2003.main_chain --n-m 10 --n-p 10 --output-dir results/local/checks/chain
.\.venv\Scripts\python.exe -B -m experiments.wp1_single_cell.lewis2003.plot_translation_delay results/statistics/lewis2003/translation_delay_scan_20261127_112134_164529 --output results/local/checks/translation_delay_scan.png
```

## 目录导航

| 目录 | 保存什么 |
| --- | --- |
| [references](references/README.md) | BibTeX、研究设计、文献与数据入口 |
| [configs](configs/README.md) | 记录这次采用的参数、初始条件和扫描设置。实际运行的快照随结果归档 |
| [data](data/README.md) | 用作研究输入的文献原始数据及由它整理出的表，如 Webb 荧光轨迹 |
| [src](src/README.md) | 按单细胞、胞间耦合、群体动力学和共用分析保存可在多处调用的代码 |
| [experiments](experiments/README.md) | 按研究任务组织入口，负责选择参数或数据、调用模型、跑扫描和出图 |
| [notebooks](notebooks/README.md) | 探索性数据核对与绘图草稿 |
| [results](results/README.md) | 由模型或数据分析生成的图、汇总表、轨迹和运行记录 |
| [report](report/README.md) | 组员版 PDF 和汇报定稿 |

Lewis 固定延迟和转录／翻译反应链均可运行。其他研究方向的目录和文件提供分工入口及实现计划。组员可以先从对应工作包开工，等同一段逻辑在多项实验中可复用时，再放入 `src`。新增文件沿用仓库内相对路径，个人环境、缓存和大批量复跑输出留在本地。
