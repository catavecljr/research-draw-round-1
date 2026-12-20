# MNW 对 EFX 的局部紧界

[阅读完整证明](report.md) · [最坏情形的切换图](results/branches.svg) · [有理见证](results/local.csv)

在本目录用 Python 3.12 标准库运行，不加 -O。

```powershell
python -B .\code\mnw.py
```

脚本默认重建本目录 results，可另传输出文件夹。两人 2232786 个有序估值矩阵，2911623 次非平凡检查，3811 次达到局部界。225 个有理构造中有 136 个否定“只有一件高价最坏”的初猜。严格推导见报告，枚举负责核验。

- profiles.csv 按物品数、整数上限、对方件数减一 m、局部跨度 D 分组。witness 末尾整数的第 g 个二进制位为 1 即第一人得到第 g 件，最低位对应首件。
- local.csv 给出第三节构造参数。sharp 表示达到所有分支的最小值，beats_r1 表示比只取第一分支更差。重复参数保留，不代表互不同构实例。
- sharp.csv 逐行给出统一界实例的全部八种分法乘积。branches.csv 和 branches.svg 是 m=4 的浮点示意。除绘图外使用整数或 Fraction。

适用条件为正可加估值，最优解保留所有平局。局部紧性和同时限定两行全局跨度的紧性适用范围不同。
