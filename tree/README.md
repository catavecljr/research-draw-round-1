# 树的独立集计数

在本目录运行，Python 3.12，符号步骤另用 SymPy 1.14.0。不要加 -O，保留断言。

    python -B code/tree.py
    python -B code/check.py
    python -B code/ray.py
    python -B code/grid.py
    python -B code/convex.py
    python -B code/certificate.py

首步覆盖 results/summary.csv 和 failures.csv。第二步重建完整树，核对 1,210 条负值及小规模输入，保存 witness.json、neighbors.csv。第三步导出 identity.txt（未乘 4）和 ray.csv。预期 66 点只有一行负值，对称线 a=9…24 为负。grid.py 分类 169 对参数，convex.py 验证一般差分并产生系数证书。单独运行 certificate.py 即可从核心顶点子集重建 320 项多项式、检查 504 个非零系数和 169 组分类，只需标准库及交付数据。图由轮目录的 render.py 重绘。
