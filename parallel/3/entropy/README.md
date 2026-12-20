# 三插入信道

[报告](report.md) 给出对接收长度 n≥7 的全长证明稿。证明含有限整数检查，尚未外审。三删除方向仍待研究。

在本目录用 Python 3.12 运行，无第三方依赖。保持断言启用。

```powershell
python -B code/prove.py
python -B code/audit.py
python -B code/groups.py
```

主程序生成 [bridge.csv](results/bridge.csv) 和 [small.csv](results/small.csv)。前者按 n、相邻重复数 d 记录排除手段。run_tail 含本行及所有更大 d，one_analytic 使用报告第 4 节，jensen 是式 (2)，dp 是段长动态规划，direct 对剩余词精确计数。后者按长度给出最小乘积、全部最优词及严格次优示例。词列按文本读取，保留前导零。

第二个程序独立重算 8,211 个无序分拆，核对 634 个待验词，并输出[熵差图](results/gaps.svg)。第三个程序复查 665 个单缺陷分段的掩码组。三个程序应分别以 PASS 结束。完整日志在批次的 [02_攻关记录](../../02_攻关记录/README.md)。
