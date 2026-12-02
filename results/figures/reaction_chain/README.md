# 转录与翻译反应链结果

转录和翻译分别通过一条线性反应链。链中的末级转移通量生成成熟 mRNA 或蛋白。下面的结果均从空中间级、零成熟 mRNA 和蛋白起步。[模型说明](../../../src/single_cell/README.md) · [复跑与导出命令](../../../experiments/wp1_single_cell/lewis2003/README.md)

## 静态对照

两张图使用相同的 Lewis 基准参数。翻译速率 $a=4.5$，两条链的平均延迟分别为 12 和 2.8 min。

| 图 | 转录级数 | 翻译级数 |
| --- | ---: | ---: |
| [4 级时序](chain_a4.5_nm4_np4_time_series.png) | 4 | 4 |
| [10 级时序](chain_a4.5_nm10_np10_time_series.png) | 10 | 10 |

## 动画

三段 MP4 记录 0–1,000 min 的模拟，展示各级存量、成熟通量和成熟分子时序。最大转录速率 $k=33$，半最大抑制对应的蛋白量 $p_0=40$。延迟单位为 min，降解速率 $b$ 和 $c$ 的单位为 min⁻¹。

| 视频 | 翻译速率 $a$ | Hill 指数 $n$ | 两链级数 | 平均延迟 $(\tau_m,\tau_p)$ | 降解速率 $(b,c)$ |
| --- | ---: | ---: | ---: | --- | --- |
| [Lewis 基准参数](lewis_parameters_nm10_np10.mp4) | 4.5 | 2 | 10 / 10 | 12 / 2.8 | 0.23 / 0.23 |
| [80 级算例，a=20](example_a20_nm80_np80.mp4) | 20 | 1.8 | 80 / 80 | 19 / 19 | 0.10 / 0.25 |
| [80 级算例，a=8.5](example_a8.5_nm80_np80.mp4) | 8.5 | 2.2 | 80 / 80 | 23 / 28 | 0.08 / 0.10 |

各行对应一组模拟参数。评价级数的影响时可用上面的两张静态图，或将动画命令的其他参数设为相同值。共享动画采用体积较小的 MP4，导出脚本也能生成 GIF。

按表中参数重新生成动画时，可将列分别传给 `--a`、`--hill-n`、`--n-m`／`--n-p`、`--tau-m`／`--tau-p` 和 `--b`／`--c`。例如，下面从仓库根目录运行 `a=20` 的 80 级算例，输出同一组参数的 MP4 与 GIF。[依赖安装与短预览](../../../experiments/wp1_single_cell/lewis2003/README.md#导出动画)

```powershell
.\.venv\Scripts\python.exe -B -m experiments.wp1_single_cell.lewis2003.animate_chain --a 20 --hill-n 1.8 --n-m 80 --n-p 80 --tau-m 19 --tau-p 19 --b 0.10 --c 0.25 --t-max 1000 --output results/local/checks/chain_a20
```
