# 复现 Good–Turing 风险计算

在本目录使用 Python 3.12.10 和 mpmath 1.3.0，保留断言。

```powershell
python -B code/bounds.py
python -B code/risk.py
python -B code/figure.py
```

- [报告](report.md)证明 n≥1000m 下最坏分布有一个大原子、其余等重。固定 m 时最优小原子的期望计数在 m=17 与 18 之间改变逼近黄金比的方向。
- bounds 使用分数验证数值界，预期输出 constant checks PASS。risk 独立检查 [480 行网格](results/exact_grid.csv)（最后一列为 n² 倍风险），并产生 [35 行驻点实验](results/expansion.csv)。风险函数和最坏分布的严格论证在正文。
- expansion 的 x 为期望计数。first 和 second 分别为 n² 倍风险的一项、两项近似。second_resid_per_symbol 为两项近似的有符号残差除以 k=m−1。scaled_risk_resid 再乘 n²/k²。scaled_x_resid 是位置残差乘 n²/k²。abs_slope 是 n² 倍风险沿等重直线的斜率绝对值。n/m=100 的行只表示局部驻点。
- [图](results/residuals.svg)选取 m=10 的绝对误差，数据来自高精度实验，脚本无需联网。
