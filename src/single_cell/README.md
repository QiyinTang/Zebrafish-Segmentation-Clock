# 单细胞模型实现

[WP1 路线](../../experiments/wp1_single_cell/README.md)指定复现图、机制对照和数据目标。这里记录各模块的实现顺序和最小验算。

| 文件 | 内容 | 最小检查 |
| --- | --- | --- |
| [dde.py](dde.py) | **已实现** Lewis 式（2A–B）的数值模型。ModelParameters 定义参数，equilibrium 求平衡，simulate 输入两个常数历史并用显式欧拉与延迟线性插值返回 t、mRNA、蛋白 | 已复跑图 3C–E 三档并对比两档步长。完整验证见[归档核验](../../results/statistics/lewis2003/README.md) |
| [dde_analysis.py](dde_analysis.py) | **已实现** 峰、完整周期和尾窗特征提取，以及基于 mRNA/蛋白的稳态候选和蛋白的周期候选分类 | v2 用末段平衡偏差和六个完整周期检查。v1 分类保留供读取旧存档 |
| [reaction_chain.py](reaction_chain.py) | 待实现用等速率串联 ODE 替换单个成熟等待环节。若最后一级存量为 $x_q$，成熟通量是 $rx_q$ | $q=1$ 时脉冲响应为指数，固定平均等待时间时增大 $q$ 后核变窄。比较时为反应链选用与 DDE 历史相容的初值 |
| [stochastic.py](stochastic.py) | 待实现以稳定焦点和极限环为对照的随机模型，随后区分启动子与计数涨落 | 零噪声回到相应确定性行为，种子可重跑。分子计数模型保持非负。存在待完成反应时，用延迟事件或显式反应链建模 |
| [stuart_landau.py](stuart_landau.py) | 待实现 Hopf 正规形附近的振幅–相位对照。可从 $\dot z=(\mu+i\omega_0)z-(\beta+i\chi)\lvert z\rvert^2z$ 起步 | $\beta>0$、$\mu>0$ 时半径趋向 $\sqrt{\mu/\beta}$。$\mu<0$ 时确定性轨道向原点衰减 |

数值输出保留时间、mRNA/蛋白符号与单位，另记步长、延迟插值和截窗条件。向两细胞模块提供一整周期的采样和一致的相位零点。若后续计算使用 DDE，连同覆盖所需延迟的状态历史交接。

[Lewis 2003](https://doi.org/10.1016/S0960-9822(03)00534-7) · [线性链方法](https://pmc.ncbi.nlm.nih.gov/articles/PMC6800873/) · [Baron 与 Galla 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6893488/)
