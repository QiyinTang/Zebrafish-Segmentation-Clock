# 参数和实验配置

| 文件 | 使用场景 | 目前状态 |
| --- | --- | --- |
| [lewis2003.yaml](lewis2003.yaml) | Lewis 式（2A–B）及 Figure 3C–E | 参数台账。迁入脚本使用其 Python 参数定义，实际扫描设定见[运行归档](../results/statistics/lewis2003/README.md) |
| [stochastic.yaml](stochastic.yaml) | 稳定极限环、稳定焦点与随机对照 | 候选机制已登记，强度、重复数和种子待定 |
| [notch_coupling.yaml](notch_coupling.yaml) | Lewis 图 4 和项目简化两细胞对照 | 转导参数待核。图 4 的异源二聚体振荡器另按原文登记，现有单细胞配置用于项目简化对照 |
| [phase_network.yaml](phase_network.yaml) | 最近邻链与通信时滞 | 网络形式已登记，边界、权重、群体参数和初始历史待核 |

每组配置先记录模型版本、参数符号和单位，附论文式号、图号或补充材料位置。按论文值、由数据估计的值、为对照设定的值分别标注。对参数扫描记录变化量和固定量。对随机模拟记录种子、重复数、采样间隔和截窗。对延迟系统记录完整的历史约定。计划中的 null 参数先确认再用于运行。首轮核对从 [WP1 复现条件](../experiments/wp1_single_cell/README.md)和 [文献索引](../references/README.md)开始。
