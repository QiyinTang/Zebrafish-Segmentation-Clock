# Lewis 2003 参数扫描归档

两组数据是个人项目 SingleCellOscillation 于 2026-11-27 完成的 v2 固定延迟 DDE 模拟。保留原运行 ID、完整参数网格、原汇总与逐点文件编号。早期 v1 的固定 1,000 min 扫描及重分析表留在个人项目。[反应链单点结果](../../figures/reaction_chain/README.md)

**2026-12-02 更新**　两份原 `summary.csv` 继续用于重画扫描图。图上的理论边界由新版脚本按 `run.json` 的基准参数计算，旧归档可以直接传给绘图入口。[新版图与对应数据](../../figures/lewis2003/README.md) · [重画命令](../../../experiments/wp1_single_cell/lewis2003/README.md#单点模拟与重画共享图)

| 归档 | 汇总行数 | 周期候选 | 稳态候选 | 未确定 | 共享轨迹 |
| --- | ---: | ---: | ---: | ---: | --- |
| [一维翻译速率](translation_alpha_scan_20261127_112046_508691/README.md) | 100 | 59 | 40 | 1 | 全部 100 点 |
| [二维翻译速率与延迟](translation_delay_scan_20261127_112134_164529/README.md) | 4,000 | 2,050 | 1,933 | 17 | 11 个代表点 |

## 文件和字段

| 文件或字段 | 含义 |
| --- | --- |
| run.json | 网格、参数、零历史、仿真时长策略、积分步长、归档与分类版本、阈值 |
| time.npy | 运行中最长的降采样时间轴，单位 min。单点按该点轨迹长度取前缀 |
| point_*.npz | parameters 和 coordinates 为 JSON 字符串。m、p 是降采样的 mRNA 和蛋白分子量。mrna_* 和 protein_* 为原积分步长提取的特征 |
| summary.csv | 专用扫描的蛋白指标，每行对应一个网格组合。alpha 无量纲，tau 用 min，二维 a=4.5×alpha |
| state、trend、reason | 分类、末段振幅趋势、首个未满足的判据或通过判据。趋于衰减记录在 trend，未满足稳态/周期条件时 state 保持 undetermined |
| mean、minimum、maximum | 周期候选用最近六个完整周期的时间加权均值及极值。其他状态使用末段窗口 |
| amplitude、observed_amplitude | amplitude 为周期半峰峰值的均值，稳态候选赋 0，未确定时为 NaN。observed_amplitude 为末段有限窗口的半峰峰值 |
| period、peak_interval | period 只在周期候选时给出，取完整周期均值。peak_interval 是近段峰间隔中位数，可用于诊断衰减等情况 |
| n_cycles_used、period_cv、amplitude_drift、center_drift | 末段周期数、周期变异系数、振幅与周期中心的变化，供判断是否接近稳定 |
| relative_amplitude、amplitude_ratio | 前者是 amplitude 除以平均量绝对值（分母加 10⁻¹²）。后者是末段观测振幅除以序列前半段振幅，供观察衰减 |
| simulation_time、attempts | 采用的仿真时长和包括初次在内的尝试次数 |

v2 的稳态候选要求 mRNA 与蛋白在末段 max(200, 4τ) min 内都接近理论平衡。每条序列的允许偏差取 0.001 倍平衡量绝对值与 10⁻⁶ 中较大者。周期候选以最后六个完整蛋白周期为准，周期变异系数不超过 1%，振幅跨度和周期中心跨度各不超过平均振幅的 2%，并要求最近的峰靠近窗口末端。精确阈值见各次 run.json。[分类代码](../../../src/single_cell/dde_analysis.py)

使用 NumPy 的 load 函数时可设 allow_pickle=False。若重分析共享二维归档，只会重算 11 个已附轨迹，完整图仍读取原有 4,000 行汇总。[归档读写与重分析入口](../../../experiments/wp1_single_cell/lewis2003/scan_archive.py)

## 核验口径

迁入文件逐份与个人项目比对 SHA-256。按原步长存下的特征重分析全部 100 个一维点与共享的 11 个二维点，并检查对应状态、趋势和数值指标。完整二维网格的状态数和无重复坐标由原汇总检查，逐点重积分可用[扫描入口](../../../experiments/wp1_single_cell/lewis2003/README.md)执行。

Lewis 图 3C–E 的三个精确翻译速率另作单点重跑。表中周期只列持续振荡候选的蛋白周期，时间单位为 min。

| 条件 | 步长 0.01 | 步长 0.005 | 1,000 min 结果 |
| --- | ---: | ---: | --- |
| 3C，a=4.5 | 49.245 | 49.242 | 持续振荡候选 |
| 3D，a=0.45 | 45.655 | 45.651 | 持续振荡候选 |
| 3E，a=0.225 | — | — | 衰减趋势。以步长 0.01 延长至 2,000 min 后为稳态候选 |

正常组的模拟周期约 49.25 min，原文给出约 47 min。减半步长后差异仍存在，具体来源待核。图见[时序与扫描图](../../figures/lewis2003/README.md)。分类是数值候选，线性失稳边界与非线性分岔仍需另作验证。[Lewis 原文](https://mcb.berkeley.edu/courses/mcb137/exercises/Lewis%20%282003%29.pdf)
