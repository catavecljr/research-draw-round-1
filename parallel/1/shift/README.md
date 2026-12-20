# 固定测试分布的稳健秩

在本目录用 Python 3.10+ 运行，无外部依赖。保留断言。

```powershell
python -B code/exact.py
python -B code/check_beta.py
```

生成 [24 个风险区间](results/grid.json)、[12 组最小秩证据](results/design.json) 和 [风险图](results/risk.svg)。第二条命令独立复核 20 个线性段区间并生成 [渐近趋势表](results/limit.json)。上下界以字符串保存，避免导入时立即变成二进制浮点数。t_feasible 是截断段的可行分位点，event_upper 是极限事件界向上舍入值。

[报告](report.md) 给出精确最坏分布、样本量严格单调性与非饱和段渐近常数。99 点、预算 0.1 时，名义秩 90 的最坏误覆盖率约 18.56%，秩 96 才能保证不超过 10%。所指为连续分数、独立校准、预先选定测试律的边际风险。
