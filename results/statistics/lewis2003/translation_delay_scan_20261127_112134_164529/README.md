# 二维翻译速率与总延迟扫描

2026-11-27 自适应扫描。100 个对数等距 $\alpha\in[0.01,1]$ 与 40 个等距 $\tau\in[0,40]$ min 组合。总延迟按 12:2.8 分配给转录和翻译延迟。

- [run.json](run.json) 与 [summary.csv](summary.csv) 保留完整 4,000 组合，足够重画状态、周期、振幅和平均量热图。汇总中每个固定 $\tau$ 块内按 $\alpha$ 递增。
- [shared_points.csv](shared_points.csv) 索引 11 份已附 NPZ，保留原网格编号和精确坐标。包括零延迟、接近 14.8 min、40 min 的对照及三个未确定点。
- [time.npy](time.npy) 是原归档的最长降采样时间轴，各点取与轨迹等长的前缀。逐点重分析以该目录内实际有的轨迹为准。完整 4,000 份 NPZ 保存在个人项目原运行目录，约 759 MiB。

[上级归档字段说明](../README.md) · [生成脚本](../../../../experiments/wp1_single_cell/lewis2003/scan_translation_delay.py) · [二维扫描图](../../../figures/lewis2003/translation_delay_scan.png)
