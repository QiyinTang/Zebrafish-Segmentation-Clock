# Lewis 单细胞时序与扫描图

以下三张为模拟时序 PNG，按对应的 Lewis 2003 Figure 3 面板命名。横轴为 min，上下分别是 mRNA 与蛋白分子数。各图纵轴范围不同，比较振幅时请读取坐标或计算值。

| 时序 | 翻译速率 a | 图中读出的行为 |
| --- | ---: | --- |
| [图 3C 对应时序](lewis_3c_source.png) | 4.5 | 启动后进入持续振荡 |
| [图 3D 对应时序](lewis_3d_source.png) | 0.45 | 有较长瞬态，随后持续振荡 |
| [图 3E 对应时序](lewis_3e_source.png) | 0.225 | 振幅逐渐衰减，早期仍可见多拍振荡 |

新版图在同一张图中展示 mRNA 与蛋白时序和相平面轨迹。图中的红色标记对应末段的完整周期或数值上趋于稳定的平衡点。可对照 [3C 相图](lewis_3c_time_phase.png)、[3D 相图](lewis_3d_time_phase.png)和 [3E 相图](lewis_3e_time_phase.png)。另有 [3C 新版纯时序图](lewis_3c_time_series.png)。

两张新版扫描图使用同一批 v2 固定延迟汇总 CSV。横轴是相对翻译速率 $\alpha=a/4.5$，二维图的纵轴是总延迟，单位为 min。二维振幅和平均量使用平方根颜色刻度，色条数字仍用原单位。空白周期表示该格未得到周期候选。状态色块展示有限时窗分类，红色标记来自固定延迟平衡点的首个线性失稳条件。

- [一维扫描图](translation_scan.png) · [对应汇总](../../statistics/lewis2003/translation_alpha_scan_20261127_112046_508691/summary.csv)。迁入自 `translation_hopf.png`，加入平衡蛋白量、临界翻译率和临界周期。
- [二维扫描图](translation_delay_scan.png) · [对应汇总](../../statistics/lewis2003/translation_delay_scan_20261127_112134_164529/summary.csv)。迁入自 `translation_delay_hopf.png`，在振荡状态、周期、振幅和平均蛋白量图上叠加理论临界线。

[时序和扫描绘图命令](../../../experiments/wp1_single_cell/lewis2003/README.md) · [论文原图](https://mcb.berkeley.edu/courses/mcb137/exercises/Lewis%20%282003%29.pdf)
