# 点调整 F1 的精确随机基线

[阅读报告](report.md) · [看固定与扫描预算曲线](results/scan.svg) · [直接查概率](results/summary.csv)

本目录用 Python 3.12 标准库运行，保留默认断言。

```powershell
python -B .\code\pa.py
```

默认重建 results，可另传输出目录。四组穷举合计 126000 个排列。200 时点、40 个异常点的随机排名，整段长 40 时扫描达到 0.95 的概率约 67.65%，拆成 4 段各 10 时约 0.97%。独立均匀排名假设至关重要。

- summary.csv 有 28 行，fixed5、scan5、best_fixed、scan_all 为精确分数，p5、pbest、pscan 为小数。最佳固定概率若有平局取最早预算。
- paths.csv 有 5600 行，fixed、first、scan 分别是固定、首次和累计过线概率。split.csv 为 80 组两段长度敏感性结果，need_both 指该门槛下必须命中两段。
- scan.svg 只画前 30 个预算，完整数据覆盖 1 至 200。raw 指不做事件扩张。含斜杠的概率应按文本导入，避免表格软件将其识别成日期。

自定义实验可在脚本中调用 paths(N, L, t)，其中 L 为正整数段长列表，t 使用 Fraction 分数。返回列表第一个元素对应预算 1。
