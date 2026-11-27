# Lewis 2003 单细胞时序与参数扫描

求解和分类函数放在 [src/single_cell](../../../src/single_cell/README.md)，这里负责运行和绘图。共享归档见[扫描数据](../../../results/statistics/lewis2003/README.md)，原始时序图和用归档重新生成的扫描图见[结果图](../../../results/figures/lewis2003/README.md)。

## 代码入口

| 文件 | 输入与作用 | 输出 |
| --- | --- | --- |
| [main.py](main.py) | 选一组参数，默认 a=0.20，支持 --a、--t-max 和 --dt | mRNA/蛋白时序和末段蛋白分类。--output 保存图，否则显示 |
| [scan.py](scan.py) | 通用等间距参数网格。每个 --range 接受参数名、起点、终点和点数。使用固定仿真时长 | 每行一个组合，mRNA 与蛋白指标各有前缀 |
| [scan_translation.py](scan_translation.py) | 固定转录/翻译延迟为 12/2.8 min，扫描 100 个翻译速率 | 独立运行归档和蛋白汇总 |
| [scan_translation_delay.py](scan_translation_delay.py) | 同一翻译速率轴加 40 个总延迟值 | 4,000 组合的运行归档和蛋白汇总 |
| [scan_archive.py](scan_archive.py) | 逐点保存轨迹及特征，或读已有点重新分类。默认使用存档特征，--from-traces 改从降采样时序提取 | run.json、time.npy、每个点的 NPZ、summary.csv 或独立的重分析表 |
| [plot_translation.py](plot_translation.py) | 读取一维归档目录或汇总 CSV | 个人版样式的蛋白末段极值、振幅、周期和平均量四联图 |
| [plot_translation_delay.py](plot_translation_delay.py) | 读取二维归档目录或汇总 CSV | 状态、周期、振幅、平均蛋白量四张热图。用 --output 保存为 200 dpi PNG |
| [project_paths.py](project_paths.py) | 定位共享归档和本地运行目录 | 统一绘图默认输入和脚本直接运行时的导入路径 |
| [__init__.py](__init__.py) | 将这些命令放在同一 Python 包下 | 用 -m 形式启动时由 Python 导入 |

从共享项目根目录运行以下 PowerShell 命令。依赖见[环境说明](../../../README.md#python-环境)。绘图入口使用 NumPy、pandas 和 Matplotlib，求解与分类使用 NumPy 和 SciPy。

```powershell
$py = '.\.venv\Scripts\python.exe'
& $py -B -m experiments.wp1_single_cell.lewis2003.main --a 4.5
& $py -B -m experiments.wp1_single_cell.lewis2003.main --a 0.45
& $py -B -m experiments.wp1_single_cell.lewis2003.main --a 0.225
& $py -B -m experiments.wp1_single_cell.lewis2003.plot_translation
& $py -B -m experiments.wp1_single_cell.lewis2003.plot_translation_delay
```

也可以直接运行绘图文件，例如用 VS Code 的“运行 Python 文件”。请选项目的 `.venv` 解释器。下面的命令从仓库根目录运行，明确指定归档和导出路径。

```powershell
& $py -B experiments/wp1_single_cell/lewis2003/plot_translation.py results/statistics/lewis2003/translation_alpha_scan_20261127_112046_508691 --output results/local/checks/translation_scan.png
```

两个绘图命令都会打印实际所读的 CSV。省略输入时，从本地跑出的归档和共享归档中选时间戳最新、已有 `summary.csv` 的运行。复现仓库里的图片时，请使用[图表说明](../../../results/figures/lewis2003/README.md)列出的对应汇总。

## 扫描设置与复跑

- 翻译比 $\alpha=a/4.5$ 对数等距取 0.01–1，因此 $a$ 覆盖 0.045–4.5。$a$ 的单位为蛋白分子数／mRNA 分子／min。二维的 $\tau=\tau_m+\tau_p$ 取 0–40 min，并固定两段延迟比例为 12:2.8。网格通常不会落在文献的精确 $a$ 值上。
- 积分用显式欧拉、线性延迟插值与常数零历史。步长 0.01 min，轨迹归档每 0.1 min 存一帧。初始仿真时长取 $\max(1000,12(2\tau+20))$ min。未确定点从相同零历史重跑，时长加倍到至多 16,000 min。
- 全量扫描前可先用通用入口试少量组合。通用入口分别分析两条序列。专用扫描在判稳态时同时核对 mRNA 和蛋白的理论平衡。正式重跑专用网格默认写到本地忽略的 results/local/lewis2003。
- 用于文献对照的参数在[课程台账](../../../configs/lewis2003.yaml)。脚本沿用迁入代码中的参数定义，运行归档记录实际设置。复算个别点时以该点 NPZ 的 parameters 为准，按 simulation_time 和 run.json 的 dt 设置。三种文献速率可以直接通过 main.py 参数运行。

```powershell
& $py -B -m experiments.wp1_single_cell.lewis2003.scan --range a 0.225 0.45 2 --t-max 300 --output results/local/lewis2003/quick.csv
& $py -B -m experiments.wp1_single_cell.lewis2003.scan_translation
& $py -B -m experiments.wp1_single_cell.lewis2003.scan_translation_delay
```

重分析时将要复查的归档复制到本地工作区，并把目录传给下面的命令。它会在该目录写入独立的 summary_reanalyzed CSV。加 --from-traces 后改用间隔 0.1 min 的轨迹重新提取特征，数值可与原步长特征不同。

```powershell
& $py -B -m experiments.wp1_single_cell.lewis2003.scan_archive 'results/local/lewis2003/你的归档目录'
```

分类结果来自有限观察窗。讨论边界时应同时看 state、trend 和 reason，并对边界附近加长时窗、减小步长、检查初值或对照线性稳定性。关于三个文献条件的重跑及归档完整度，见[结果与核验记录](../../../results/statistics/lewis2003/README.md)。[Lewis 2003 式（2A–B）与图 3C–E](https://mcb.berkeley.edu/courses/mcb137/exercises/Lewis%20%282003%29.pdf)
