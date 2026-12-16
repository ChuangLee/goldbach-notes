# X73 率失真上界交接入口

2026-12-16 [B]。本目录旧稿与旧索引保持原样。最新一般上界用 [RATE.md](RATE.md)，前一版通道及估计只作独立比较。下界使用 [AND.md](../X73/AND.md)，无放回共同值域的归约使用 [APPLICATIONS.md](../X73/APPLICATIONS.md) 的 A1，把其中 C0 替换为 T2。

| 入口 | 内容 | 状态 |
|---|---|---|
| [RATE.md](RATE.md) | T1 的 Hilbert 最优指数、T2 的列概率上界、T3–T13 逐层通道与谱证明 | 推过 |
| [RATE-AUDIT.md](RATE-AUDIT.md) | 从 T2 倒推，检查同一终叶标签、交叉叶、带权投影、窗口、巨坐标与极小能量。R3 给显式常数 | 推过 |
| [RATE-CHECKS.md](RATE-CHECKS.md) | 可解析最优通道、纯与分数前缀树、大投影族、三类去条件例、典型读数 | 数值 |
| [rate_replay.py](rate_replay.py) 和 [rate_replay.json](rate_replay.json) | 独立重放，原例、迁移例、负例和断言均在程序内 | 数值 |
| [RATE-SOURCES.md](RATE-SOURCES.md) | T3、T7 直接先例、Bregman 重构、随机链、群卷积应用，含 URL、页码和检索边界 | 摘读与推过 |
| [CSP-SOURCES.md](../X73/CSP-SOURCES.md) 与 [CSP-INDEX.md](../X73/CSP-INDEX.md) | Max-k-CSP 既有结果、单对数冲突、下界原例、A1 的全样本复算及旧代码入口 | 前一版交接 |

记 $s$ 为行数，$m$ 为行动数，$B$ 为列端行动数。T1 是 $O(\sqrt{s\log(2m)})$，T2 是 $O(\sqrt{s\log(2B)\log(2m)\log(2mB)})$。A1 取 $B=1+2dm^{k-1}$，得 $d$ 个坐标共同值域的期望 Hausdorff 距离至多
\[
 C k^{3/2}\sqrt{\frac{\log(2B)\log(2m)\log(2mB)}q}.
\]
标量常成功概率的估值用 $O(k^5\log^3(2m)/\epsilon^2)$ 个变量，若总体更小则直接使用全部。固定 $k$ 的一般谓词估值，与 D5 的 $\Omega(\log^2 m/\epsilon^2)$ 在字母表上差一次对数。上述比较只针对一般绝对误差估值，非负损失的相对估计与可满足性测试使用独立论证。

## 重放

~~~sh
cd experiments/X83
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B rate_replay.py | cmp - rate_replay.json
shasum -a 256 rate_replay.py rate_replay.json RATE.md
~~~

Mac 的 Python 3.9.6、NumPy 2.0.2 下，两次输出逐字节相同。校验值如下。

~~~text
b29cfaa660b5d33e3b281e7e58b1a763617aab1e7f8b3c0696e9a1f3272ac838  rate_replay.py
f4d4f8cf399c183560e92f85d6e5ac3461bcfdf4d6f47c2c8dbef8226c4eda86  rate_replay.json
bedc7e22c3f5c9179ac16ce8938d561b7e3193912bdf3b26b12e5acc1847765f  RATE.md
~~~

浮点库改变时先看程序断言。数值程序分开验证真实最优通道和任意后验树的代数关系。大规模重复行和 Walsh 负例通过精确重数计算，实际展开的规模另见复算文。
