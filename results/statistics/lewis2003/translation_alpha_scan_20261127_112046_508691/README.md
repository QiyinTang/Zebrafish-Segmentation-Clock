# 一维翻译速率扫描

2026-11-27 自适应扫描的完整归档。固定 $\tau_m=12$ min、$\tau_p=2.8$ min，100 个对数等距的 $\alpha\in[0.01,1]$，$a=4.5\alpha$。每个点从零历史开始，步长 0.01 min。

- [run.json](run.json) 记录网格、默认参数与阈值。
- [summary.csv](summary.csv) 给出 100 个点的蛋白分类与指标，筛选未确定点可查看 state 和 reason。
- [time.npy](time.npy) 与 100 份 point_*.npz 构成完整归档。编号 00000–00099 按 $\alpha$ 递增，对应汇总的数据行顺序。见[首点示例](point_00000.npz)和[末点示例](point_00099.npz)。

[上级归档字段说明](../README.md) · [生成脚本](../../../../experiments/wp1_single_cell/lewis2003/scan_translation.py) · [一维扫描图](../../../figures/lewis2003/translation_scan.png)
