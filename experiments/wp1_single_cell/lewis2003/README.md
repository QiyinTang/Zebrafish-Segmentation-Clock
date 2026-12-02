# 单细胞固定延迟与反应链实验

这里可运行 Lewis 2003 的固定延迟模型，也可用两条串联反应链分别表示转录和翻译的延迟。[模型与分类函数](../../../src/single_cell/README.md) · [固定延迟扫描归档](../../../results/statistics/lewis2003/README.md) · [固定延迟图](../../../results/figures/lewis2003/README.md) · [反应链图与动画](../../../results/figures/reaction_chain/README.md)

**2026-12-02 更新**　加入反应链求解、单点复跑和动画。两个模型共用时序／相图的绘制与末段分类，专用扫描支持选择模型并写出理论参考表。[本轮变更与核验](../../../CHANGELOG.md)

## 代码入口

| 文件 | 输入与作用 | 输出 |
| --- | --- | --- |
| [main.py](main.py) | 单点复跑，默认固定延迟、a=4.5。可用 --model chain 切换 | mRNA–蛋白时序与相图，终端打印状态、趋势、振幅和周期等指标 |
| [main_chain.py](main_chain.py) | 反应链单点复跑，默认空中间级、转录和翻译各 10 级。用 --n-m、--n-p 调级数 | 与 main.py 采用同一套图和分类 |
| [plot_single_cell.py](plot_single_cell.py) | 接收数值时间轴、mRNA 和蛋白轨迹 | 新版时序及相图的共用绘图函数 |
| [animate_chain.py](animate_chain.py) | 模拟并读取中间级存量，从末级计算成熟通量 | MP4 和 GIF，含各级进度、通量和时间序列 |
| [scan.py](scan.py) | 通用等间距参数网格。每个 --range 接受参数名、起点、终点和点数。使用固定仿真时长 | 每行一个组合，mRNA 与蛋白指标各有前缀 |
| [scan_translation.py](scan_translation.py) | 固定转录/翻译延迟为 12/2.8 min，扫描 100 个翻译速率 | 独立运行归档和蛋白汇总 |
| [scan_translation_delay.py](scan_translation_delay.py) | 同一翻译速率轴加 40 个总延迟值 | 4,000 组合的运行归档和蛋白汇总 |
| [scan_archive.py](scan_archive.py) | 逐点保存轨迹及特征，或读已有点重新分类。默认使用存档特征，--from-traces 改从降采样时序提取 | run.json、time.npy、每个点的 NPZ、summary.csv 或独立的重分析表 |
| [plot_translation.py](plot_translation.py) | 读取一维归档目录或汇总 CSV | 蛋白末段极值、振幅、周期和平均量四联图，叠加 DDE 线性理论参考 |
| [plot_translation_delay.py](plot_translation_delay.py) | 读取二维归档目录或汇总 CSV | 状态、周期、振幅和平均蛋白量热图，叠加 DDE 临界线 |
| [project_paths.py](project_paths.py) | 定位共享归档和本地运行目录 | 统一绘图默认输入和脚本直接运行时的导入路径 |
| [__init__.py](__init__.py) | 将这些命令放在同一 Python 包下 | 用 -m 形式启动时由 Python 导入 |

## 单点模拟与重画共享图

从仓库根目录使用 PowerShell 和项目的 Python 3.14 `.venv`。前两条绘图命令分别将 Lewis 图 3C 的两种视图、图 3D 的纯时序写到本地。把参数改为 `--a 0.225` 可复跑图 3E。后两条命令指定共享归档，适合和仓库里的扫描图直接对照。[环境配置](../../../README.md#python-环境)

```powershell
$py = '.\.venv\Scripts\python.exe'
& $py -B -m experiments.wp1_single_cell.lewis2003.main --a 4.5 --output-dir results/local/checks/lewis_3c
& $py -B -m experiments.wp1_single_cell.lewis2003.main --a 0.45 --output results/local/checks/lewis_3d.png
& $py -B -m experiments.wp1_single_cell.lewis2003.plot_translation results/statistics/lewis2003/translation_alpha_scan_20261127_112046_508691 --output results/local/checks/translation_scan.png
& $py -B -m experiments.wp1_single_cell.lewis2003.plot_translation_delay results/statistics/lewis2003/translation_delay_scan_20261127_112134_164529 --output results/local/checks/translation_delay_scan.png
```

也可以直接运行绘图文件，例如用 VS Code 的“运行 Python 文件”。请选项目的 `.venv` 解释器。下面的命令从仓库根目录运行，明确指定归档和导出路径。

```powershell
& $py -B experiments/wp1_single_cell/lewis2003/plot_translation.py
```

两个扫描绘图命令都会打印实际所读的 CSV。省略输入时，从本地跑出的归档和共享归档中选时间戳最新、已有 `summary.csv` 的运行。省略 `--output` 则打开图窗。[共享图与数据对应表](../../../results/figures/lewis2003/README.md)

单点命令的 `--output-dir` 同时保存时序图和相图组合图，例如 `a_4.5_time_series.png` 与 `a_4.5_time_phase.png`。`--output` 将纯时序保存到指定 PNG。两个参数都省略时，单点脚本把两张图写到 `results/local/lewis2003/figures/` 并打开图窗。扫描绘图使用 `--output` 时保存 180 dpi PNG。

## 反应链复跑

每条链包含 $N$ 个同速率步骤，平均延迟为 $\tau$，每级速率为 $N/\tau$。在平均延迟固定时，线性链的等待时间分布随级数上升而收窄。零延迟直接接到成熟产物。默认从空中间级开始。`main.py --model chain` 和扫描入口还接受 `--chain-history constant`，按初始 mRNA、蛋白对应的常量通量填充各级。反应链用自适应 RK45 积分，`--dt` 指输出采样间隔。固定延迟模型的同一参数指欧拉步长。

以下两次运行都取 `a=4.5`，两链平均延迟固定为 12 和 2.8 min。两次分别设定 4 级与 10 级，终端会打印实际仿真时长及蛋白分类。分类在默认图示窗口内未确定时，脚本会延长模拟，图仍按设定时窗显示。[对应静态图](../../../results/figures/reaction_chain/README.md#静态对照)

```powershell
& $py -B -m experiments.wp1_single_cell.lewis2003.main_chain --a 4.5 --n-m 4 --n-p 4 --output-dir results/local/checks/chain4
& $py -B -m experiments.wp1_single_cell.lewis2003.main_chain --a 4.5 --n-m 10 --n-p 10 --output-dir results/local/checks/chain10
```

### 导出动画

重新导出需在项目 `.venv` 加装 `imageio-ffmpeg`。下面的命令用 Lewis 参数生成 120 min 的模拟、5 秒的预览，同时写出 `chain_preview.mp4` 和 `chain_preview.gif`。`--t-max` 与 `--start` 用模拟时间（min），`--seconds` 与 `--fps` 控制视频播放。`--stage-view` 可选 `both`、`profile` 或 `heatmap`。[共享视频与各组参数](../../../results/figures/reaction_chain/README.md#动画)

```powershell
& $py -m pip install imageio-ffmpeg
& $py -B -m experiments.wp1_single_cell.lewis2003.animate_chain --n-m 10 --n-p 10 --t-max 120 --seconds 5 --output results/local/checks/chain_preview
```

## 扫描设置与复跑

- 翻译比 $\alpha=a/4.5$ 对数等距取 0.01–1，因此 $a$ 覆盖 0.045–4.5。$a$ 的单位为蛋白分子数／mRNA 分子／min。二维的 $\tau=\tau_m+\tau_p$ 取 0–40 min，并固定两段延迟比例为 12:2.8。网格通常不会落在文献的精确 $a$ 值上。
- DDE 专用扫描用显式欧拉、线性延迟插值与常数零历史，步长为 0.01 min。两种模型的专用扫描均每 0.1 min 归档一帧，初始仿真时长取 $\max(1000,12(2\tau+20))$ min。未确定点从相同初始条件重跑，时长加倍到至多 16,000 min。
- 全量扫描前可先用通用入口试少量组合。通用入口分别分析两条序列。专用扫描在判稳态时同时核对 mRNA 和蛋白的理论平衡。正式重跑专用网格默认写到本地忽略的 results/local/lewis2003。
- 用于文献对照的参数在[课程台账](../../../configs/lewis2003.yaml)。脚本沿用迁入代码中的参数定义，运行归档记录实际设置。复算个别点时以该点 NPZ 的 parameters 为准，按 simulation_time 和 run.json 的 dt 设置。三种文献速率可以直接通过 main.py 参数运行。

先用 `scan.py` 跑两个点。以下反应链小扫只改变转录级数，翻译级数保持 10。输出是快速对照 CSV，专用绘图入口读取的是下面两种专用扫描生成的汇总格式。

```powershell
& $py -B -m experiments.wp1_single_cell.lewis2003.scan --range a 0.225 0.45 2 --t-max 300 --output results/local/lewis2003/quick.csv
& $py -B -m experiments.wp1_single_cell.lewis2003.scan --model chain --range n_m 4 10 2 --n-p 10 --t-max 300 --output results/local/lewis2003/chain_quick.csv
```

运行完整固定延迟网格时使用专用入口。

```powershell
& $py -B -m experiments.wp1_single_cell.lewis2003.scan_translation
& $py -B -m experiments.wp1_single_cell.lewis2003.scan_translation_delay
```

以下命令先跑 10 级反应链的一维专用网格，再重画最新的反应链一维归档。二维对应入口为 `scan_translation_delay` 和 `plot_translation_delay`，参数用法相同。

```powershell
& $py -B -m experiments.wp1_single_cell.lewis2003.scan_translation --model chain --n-m 10 --n-p 10
& $py -B -m experiments.wp1_single_cell.lewis2003.plot_translation --model chain --output results/local/checks/chain_translation.png
```

两类反应链专用归档分别以 `chain_translation_alpha_scan_` 和 `chain_translation_delay_scan_` 开头。`--model chain` 让绘图脚本自动选择反应链归档，也可直接传入要查看的归档目录。图中理论虚线用于对照固定延迟 DDE 的首个线性失稳边界。目前共享目录已有固定延迟的完整网格和反应链的单点算例。

每个专用归档的 `run.json` 保存实际网格、模型、求解器和分类阈值。`summary.csv` 供绘图，`time.npy` 和逐点 NPZ 供复查。新跑的专用扫描另写理论表，固定延迟为 `theory.csv`，反应链为 `dde_reference_theory.csv`。二维归档的这张表每个 $\alpha$ 一行，保存该翻译速率对应的临界总延迟。

重分析时将要复查的归档复制到本地工作区，并把目录传给下面的命令。它会在该目录写入独立的 summary_reanalyzed CSV。加 --from-traces 后改用间隔 0.1 min 的轨迹重新提取特征，数值可与原步长特征不同。

```powershell
& $py -B -m experiments.wp1_single_cell.lewis2003.scan_archive 'results/local/lewis2003/你的归档目录'
```

分类结果来自有限观察窗。讨论边界时应同时看 state、trend 和 reason，并对边界附近加长时窗、减小步长、检查初值或对照线性稳定性。关于三个文献条件的重跑及归档完整度，见[结果与核验记录](../../../results/statistics/lewis2003/README.md)。[Lewis 2003 式（2A–B）与图 3C–E](https://mcb.berkeley.edu/courses/mcb137/exercises/Lewis%20%282003%29.pdf)
