# 胞间耦合实现

三个模块均待实现。[WP2 路线](../../experiments/wp2_coupling/README.md)定义文献基准、扫描条件和数据读出。

1. [delta_notch.py](delta_notch.py) 维护两细胞显式方程。记录哪个变量代表发送端配体、哪个输入激活接收端的 her 转录，以及每段显式处理和剩余时滞。先测试断开细胞间传递后能否复现同参数的孤立轨迹，再查互换细胞编号后结果是否对应。
2. [prc.py](prc.py) 在已确认稳定的周期轨道上定义相位网格、扰动方向、幅度和恢复窗口。远期相位差相对于同初始相位的无扰动轨道测量。减小幅度、延长恢复时间检验结果。若处理 DDE，记录扰动的整个历史及数值定义。
3. [phase_reduction.py](phase_reduction.py) 对 $Z(\theta)^\mathsf{T} B[X_0(\theta),X_0(\theta+\psi)]$ 取周期平均，再计算常数和第一谐波。以 $2\pi$ 周期网格检查首尾连续性，用已知纯正弦函数检查拟合与符号。用留出条件比较锁相、周期、圆周相位偏差与恢复时间。

相位统一用 rad，时间用 min。记录角频率单位 rad/min、相位零点及 $\psi=\theta_{\rm sender}-\theta_{\rm receiver}$。交给群体模块时提供采样网格、谐波系数、耦合幅度约定及验证范围。核对 $H$ 所含动力学过程，避免同一通信效应在网络模型中重复引入。[相位约化](https://arxiv.org/abs/1704.03293) · [显式转导参考](https://pmc.ncbi.nlm.nih.gov/articles/PMC3046134/)
