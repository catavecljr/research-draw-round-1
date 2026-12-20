# Primorial thresholds in the lonely runner spectrum under one-speed replacements

Haoqin Zhang (张皓钦), Shanghai Jiao Tong University. Preprint, 21 December 2026.

[Zenodo v1 · 10.5281/zenodo.25458894](https://doi.org/10.5281/zenodo.25458894) · [Paper](primorial-thresholds.pdf) · [Typst source](paper.typ) · [Peak enumeration](finite.txt) · [Interval certificates](intervals.txt)

## 主要结果

从 1 到 n 中删去一个速度，补入大于 n 的整数。若最大孤独度的既约值为 s/d < 1/n，定义偏差 k = d − ns。对每个 k ≥ 2，首次能做到的维数恰为不超过 2k 的素数乘积再加一。此结论仅限单项替换。论文还给出维数自然密度的前两项及跨维有理数构造。

例如 n = 211，删去 210，分别添加 1470 或 1260，就能得到偏差 4 或 5。两例的最大孤独度分别为 7/1481、6/1271。

## Reproduce Section 6

Use Python 3.12 with the standard library and assertions enabled. From this directory run

    python -B finite.py
    python -B intervals.py

Compare stdout line by line with the corresponding text files. The first program prints the number of triples and deletion pairs, followed by n, r, w, ML and a maximizing time for each exception. The last line counts auxiliary upper-half checks (including n = 2). The second program independently intersects rational intervals for the 133 cases, then prints k, supporting dimensions through 10,000, dimensions with offset 1, and the difference. The last zero row is a boundary check. The additional scans are not used to extrapolate the threshold.

Compile paper.typ with Typst 0.15.2, Libertinus Serif and SimSun for the Chinese name. The earlier exploratory notes in the parent directory use a narrower parameter range and a different notation. The preprint supersedes those notes for the one-entry problem.

OpenAI Codex assisted with mathematical development, writing and verification. DeepSeek assisted with batch computation code. This manuscript has not been peer reviewed.

