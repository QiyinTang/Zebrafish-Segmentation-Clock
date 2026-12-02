# 单细胞模型实现

[WP1 路线](../../experiments/wp1_single_cell/README.md)指定复现图、机制对照和数据目标。这里记录各模块的实现顺序和最小验算。

| 文件 | 内容 | 最小检查 |
| --- | --- | --- |
| [dde.py](dde.py) | **已实现** Lewis 式（2A–B）的数值模型。ModelParameters 定义参数，equilibrium 求平衡，simulate 输入两个常数历史并用显式欧拉与延迟线性插值返回 t、mRNA、蛋白 | 已复跑图 3C–E 三档并对比两档步长。完整验证见[归档核验](../../results/statistics/lewis2003/README.md) |
| [dde_analysis.py](dde_analysis.py) | **已实现** 峰、完整周期和尾窗特征提取，以及基于 mRNA/蛋白的稳态候选和蛋白的周期候选分类 | v2 用末段平衡偏差和六个完整周期检查。v1 分类保留供读取旧存档 |
| [reaction_chain.py](reaction_chain.py) | **已实现** 转录和翻译的级联 ODE。分别输入级数与平均延迟，可返回各级存量。末级乘以转移速率得到成熟通量 | 对照个人版 4 级和 10 级的完整数组，另核对恒定平衡初始化与零延迟旁路 |
| [dde_theory.py](dde_theory.py) | **已实现** 固定延迟 DDE 的平衡点、首个线性失稳延迟和临界周期 | 提供一维临界翻译率和二维临界线。反应链图上以虚线标为 DDE 参考 |
| [stochastic.py](stochastic.py) | 待实现以稳定焦点和极限环为对照的随机模型，随后区分启动子与计数涨落 | 零噪声回到相应确定性行为，种子可重跑。分子计数模型保持非负。存在待完成反应时，用延迟事件或显式反应链建模 |
| [stuart_landau.py](stuart_landau.py) | 待实现 Hopf 正规形附近的振幅–相位对照。可从 $\dot z=(\mu+i\omega_0)z-(\beta+i\chi)\lvert z\rvert^2z$ 起步 | $\beta>0$、$\mu>0$ 时半径趋向 $\sqrt{\mu/\beta}$。$\mu<0$ 时确定性轨道向原点衰减 |

## 2026-12-02 更新

- `reaction_chain.py` 复用固定延迟模型的 `ModelParameters`。调用 `simulate_chain()` 得到相同顺序的三组数组 `time, mrna, protein`，设置 `return_intermediates=True` 会追加两条链按“级数 × 时间”排列的存量数组。动画使用这些数组计算末级通量。
- `dde_theory.py` 从固定延迟平衡点得到无量纲反馈增益 $-af'(p^*)/(bc)$，据此计算首个临界总延迟和相应周期。`translation_hopf()` 在固定总延迟下求临界翻译速率比。对应绘图脚本在实验目录。[调用入口与命令](../../experiments/wp1_single_cell/lewis2003/README.md)

数值输出保留时间、mRNA/蛋白符号与单位，另记步长、延迟插值和截窗条件。向两细胞模块提供一整周期的采样和一致的相位零点。若后续计算使用 DDE，连同覆盖所需延迟的状态历史交接。

[Lewis 2003](https://doi.org/10.1016/S0960-9822(03)00534-7) · [线性链方法](https://pmc.ncbi.nlm.nih.gov/articles/PMC6800873/) · [Baron 与 Galla 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6893488/)
