# 共形模型选择的有限样本基准

在本目录运行 Python 3.12 标准库脚本，保留断言。

    python -B code/exact.py

预期输出 direct row enumeration OK 120 和 n=99 的六行结果。results/fractions.csv 是精确值，coverage.csv 仅用于显示。m=2 的界宽为零，m=3、n=99 的界宽约 4.41×10⁻¹⁰。两端结论依赖各行独立、同一行各列均匀的假设。图由轮目录的 render.py 重绘。
