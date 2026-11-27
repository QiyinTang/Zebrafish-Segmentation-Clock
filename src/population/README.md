# 局域网络模型实现

四个模块均待实现。按空间拓扑、相位对照、时滞和空间读出的顺序推进。[WP3 实验路线](../../experiments/wp3_population/README.md)

| 文件 | 任务 | 最小检查 |
| --- | --- | --- |
| [spatial_network.py](spatial_network.py) | 生成一维最近邻边权及坐标。参数中明确开链/环、端点和行归一 | 两端及内部的邻居数、非邻居零权重及非孤立行权重和 |
| [kuramoto.py](kuramoto.py) | 实现无延迟的正弦相位基准，保留无耦合及确定性对照 | 无耦合时相位速度等于固有频率。相同频率的同相初值维持同相 |
| [delayed_coupling.py](delayed_coupling.py) | 给定相位历史，延迟查询邻居相位。历史和插值使用一致的相位约定 | 零延迟时对照无延迟实现。均匀同相分支的频率与 [Morelli 理论](https://pmc.ncbi.nlm.nih.gov/articles/PMC2689616/) 的方程根一致 |
| [phase_field.py](phase_field.py) | 从位置与时序估计相位梯度、传播方向、速度和波长 | 用已知 $\theta(x,t)=kx+\Omega t$ 的样例检验梯度 $k$、波长 $2\pi/\lvert k\rvert$ 和等相位线速度 $-\Omega/k$，并处理 $k=0$ |

每组模型保存同一套节点、边权、固有频率、初相位和时间网格。显式分子和相位模型的观测通过[共用分析](../analysis/README.md)比较。涉及随机模拟时，记录初值和驱动噪声的来源、种子及是否配对。
