# 双频轨道的维数证书

在本目录运行，Python 3.10+，勿加 -O。

```powershell
python -B code/verify.py
```

只需标准库与 [proof.json](results/proof.json)。核验 8 棵覆盖树、769 组有理权重及 90 条四维见证不等式，生成 [checked.json](results/checked.json)。权重存为 [有向对编号, 分子]，按 i 再 j 从 0 排序并跳过 i=j。分母为 10 的 12 次方。树节点 [i,j,左,右] 为平分边，长度为 10 的数组是叶块的证书索引。

如要从头搜索，在本目录先运行 `python -B code/build.py` 再运行核验器。搜索依赖 NumPy、SciPy，本机版本 2.5.3、1.17.1。不同 LP 版本可能选择不同权重，重建会覆盖原证书。批次根目录的审计脚本在临时副本里重建。

[报告](report.md) 证明了指定十步双频族至少需要四维。一般二维周期猜想仍未解决。
