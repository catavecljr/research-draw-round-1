# 复现 Heawood 均衡细分

在本目录依次执行。实测 Python 3.12.10、NumPy 2.5.3。脚本均写入本项目 results，单线程即可。使用正常 Python 模式，勿以 -O 跳过断言。

```powershell
python -B code/search.py
python -B code/exceptions.py
python -B code/verify.py
python -B code/figure.py
```

[报告](report.md)给出数学论证。预期第一步找到 18 个负系数格，第二步两行 neither 都为 0，第三步显示 PASS。r=9、12 各有一次最优者切换。其余组在开区间内有统一最优者。

- [summary.json](results/summary.json) 给出从低位到高位的边序、低失效率代表和负格见证。第 i 边长当且仅当 (mask >> i) & 1 等于 1。
- [coefficients.csv](results/coefficients.csv) 逐步记录筛选。winner 是当前字典序幸存者的系数，max 是整组独立最大值，remaining 是本步之后的数量。
- [shift.csv](results/shift.csv) 和 [exception_checks.csv](results/exception_checks.csv) 记录逐系数支配。负格本身不能证明切换。
- [ties.npz](results/ties.npz) 以 r 的十进制字符串作键。[cover.npz](results/cover.npz) 的 A9、B9、A12、B12 是全部并列掩码，cover9 和 cover12 依次按组内掩码升序列出支配码，1 表示 A，2 表示 B，3 表示二者。
- [differences.json](results/differences.json) 按 q 降幂含前导零。[thresholds.csv](results/thresholds.csv) 的 lo、hi 为分数，图见 [switch.svg](results/switch.svg)。
