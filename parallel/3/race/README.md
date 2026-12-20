# 独立偏币模式竞赛

[报告](report.md) 证明 HTTH 对 THHT 有两个严格极值，HT 对 HHTT 有三个。前一构造可推广到任意不小于 4 的偶数长度，保证至少两个极值。最大词长 4 内不存在多次赢家翻转。

在本目录运行。实测 Python 3.12.10 和 SymPy 1.14.0，保持断言启用。

```powershell
python -B code/race.py
python -B code/check.py
```

先生成 [117 个等价类的多项式表](results/classes.csv)，再以首次出现递推检查 435 对模式在三个偏置上的取值。两次运行均应以 PASS 结束。生成的图与数据分别为[等长图](results/equal.svg)、[等长表](results/equal.csv)、[异长图](results/unequal.svg)、[异长表](results/unequal.csv)。图表是浮点展示，根数来自精确多项式运算。

读取系数表时按空格拆分为升幂整数系数，令 x=p/(1−p)，还原 W=(1+P(x)/Q(x))/2。代表的交换及取补规则见报告第 3 节。恒平局行的 flips 和 extrema 均留空。
