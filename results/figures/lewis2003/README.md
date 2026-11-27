# Lewis 单细胞时序与扫描图

以下三张为模拟时序 PNG，按对应的 Lewis 2003 Figure 3 面板命名。横轴为 min，上下分别是 mRNA 与蛋白分子数。各图纵轴范围不同，比较振幅时请读取坐标或计算值。

| 时序 | 翻译速率 a | 图中读出的行为 |
| --- | ---: | --- |
| [图 3C 对应时序](lewis_3c_source.png) | 4.5 | 启动后进入持续振荡 |
| [图 3D 对应时序](lewis_3d_source.png) | 0.45 | 有较长瞬态，随后持续振荡 |
| [图 3E 对应时序](lewis_3e_source.png) | 0.225 | 振幅逐渐衰减，早期仍可见多拍振荡 |

以下两张扫描图对应共享的汇总 CSV。横轴是相对翻译速率 $\alpha=a/4.5$，二维图的纵轴是总延迟 min。二维振幅和平均量使用平方根颜色刻度，色条数字仍用原单位。缺失或留空的周期表示该格未得到周期候选。状态色块用于显示有限时窗分类，临界线仍需另作验证。

- [一维扫描图](translation_scan.png) · [对应汇总](../../statistics/lewis2003/translation_alpha_scan_20261127_112046_508691/summary.csv)。从共享的 v2 汇总按个人版布局重画。周期面板按有周期估计的点自动设置横轴范围。
- [二维扫描图](translation_delay_scan.png) · [对应汇总](../../statistics/lewis2003/translation_delay_scan_20261127_112134_164529/summary.csv)。使用个人项目 2026-11-27 导出的 `plot_translation_delay2.png`，分辨率为 2,300 × 1,600。

[时序和扫描绘图命令](../../../experiments/wp1_single_cell/lewis2003/README.md) · [论文原图](https://mcb.berkeley.edu/courses/mcb137/exercises/Lewis%20%282003%29.pdf)
