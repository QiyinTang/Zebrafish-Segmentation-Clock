# 更新日志

## 2026-12-02 · 单细胞反应链与绘图更新

本轮迁入转录和翻译反应链、相图和新版参数扫描图。组员可以在同一套 Lewis 参数下比较固定延迟与分布式延迟，也可以直接用共享归档重画固定延迟扫描图。[运行说明](experiments/wp1_single_cell/lewis2003/README.md)

### 新增

- `reaction_chain.py` 用两条独立的串联反应链分别描述转录和翻译。`main_chain.py` 提供单点运行入口，可分别设置转录和翻译级数。`animate_chain.py` 展示中间级存量、成熟通量和成熟 mRNA／蛋白时序。[模型代码索引](src/single_cell/README.md) · [4 级、10 级时序与三段 MP4](results/figures/reaction_chain/README.md)
- `dde_theory.py` 计算固定延迟模型的平衡点、首个线性失稳边界和临界周期。二维图的临界线对应固定延迟模型，反应链绘图会将它标为 DDE 参考。[理论代码](src/single_cell/dde_theory.py) · [扫描图说明](results/figures/lewis2003/README.md)

### 更新

- `main.py` 的默认翻译速率由 `0.20` 改为 Lewis 图 3C 对应的 `4.5`。使用 `--a 0.20` 可显式运行旧设定。`--output` 仍可保存单张时序图，`--output-dir` 同时写出纯时序图和含相轨迹的组合图。新增的 `plot_single_cell.py` 供两类模型共用。[单点复跑命令](experiments/wp1_single_cell/lewis2003/README.md#单点模拟与重画共享图)
- `scan.py`、`scan_translation.py` 和 `scan_translation_delay.py` 接受 `--model chain`，默认仍采用固定延迟。专用扫描在 `run.json` 里记录模型、求解器和反应链设置，输出汇总、轨迹与理论参考表。[扫描与归档说明](experiments/wp1_single_cell/lewis2003/README.md#扫描设置与复跑)
- 一维和二维绘图脚本继续支持指定归档目录或 CSV，默认按所选模型查找最近有汇总的本地或共享归档。新版固定延迟扫描图直接使用已有 v2 汇总。Lewis 图 3C–E 的新版时序与相图一并收录。[固定延迟图与所用归档](results/figures/lewis2003/README.md)


## 2026-11-27 · 固定延迟扫描基线

个人项目完成 Lewis 单细胞模型的 v2 确定性扫描。共享版收录 100 个翻译速率点及 4,000 个翻译速率与总延迟组合的汇总，附一维全部轨迹和二维代表轨迹。三档文献条件的步长对照、分类阈值和归档字段见同一入口。[数据与核验记录](results/statistics/lewis2003/README.md)
