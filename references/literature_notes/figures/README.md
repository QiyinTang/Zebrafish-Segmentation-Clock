# 研究设计配图

| 图 | 如何阅读 | 对应工作 |
| --- | --- | --- |
| [线性稳定性图](linear-stability-map.png) | 横轴总延迟，纵轴翻译速率。曲线给出 Lewis 平衡点的首失稳边界，3C–E 为论文参数位置 | [WP1](../../../experiments/wp1_single_cell/README.md) 先做时域复现，再比较理论边界与模拟振荡区域 |
| [延迟分布图](delay-distributions.png) | 固定等待和 1、4、16 级等速率串联各取平均 12 min。级数增加时等待时间更集中 | [反应链实现](../../../src/single_cell/README.md) 用同均值和稳态反馈条件检验动力学差异 |

这些图用于解释设计中的理论和参数。实验产生的时序、参数扫描图和真实数据图保存到 [results/figures](../../../results/figures/README.md)。
