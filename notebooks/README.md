# 探索笔记本

这里存用于快速看数据和解释中间结果的 notebook。当前尚无 notebook。第一份建议做 [Webb 同批两轨迹首检](../data/raw/webb2016/README.md)，随后按需求做模型轨迹与相位读出的诊断。

1. 开头说明问题、论文附件号、文件版本和样本选择。使用项目的 Python 3.14 `.venv` 内核，从 [环境说明](../README.md#python-环境)安装依赖。
2. 展示列映射、时间单位、缺测和样本数，先画原始信号及关注的对照，再解释变换和阈值如何影响结果。共用指标从 [src/analysis](../src/analysis/README.md)调用。
3. 用于汇报的图表需从 [experiments](../experiments/README.md)的入口重建。运行记录保留 notebook 用于诊断的问题以及对应配置和图表。
