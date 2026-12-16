# X100　确定性快速分解

[B] 2026-12-16 · [结果与状态](../../experiments/X100/RESULTS.md) · [前例](surveys/X100-factor.json)

## X100　保留要联合决定的量

[推过] 将四坐标系数的每个前缀视为一整张试验表。每个测试只要求几条仿射整数线上的平方自由光滑性和同余，保住所有测试的均值即可。对照 [X97](research-X97.md)，如果先删除联合项，就不能从两份边际恢复原得分。

[推过] [两轮收缩](../../experiments/X100/CONTRACTION.md)先把大端口留在外面。内层每包只跨两个组。记下实际总权，再令那两个组共用同一个序号。外层高精度按位写成生成函数。得到[等差计数](../../experiments/X100/SMOOTH.md)和[每个输入的确定性位时间](../../experiments/X100/FACTOR.md)草稿。取 \(L=\log N,z=\log L\)，\(\log T=O(L^{2/3}z^{1/6})\)。使用 Dirichlet GRH 和固定整数标记的矩及提取命题。

[数值] 入口为仓库根目录的 `python3.11 -B experiments/X100/replay.py`。三个 1024 行实例使用 14、18、18 个有效叶子。去掉有序、精确预算、共同原始位、联合测试中的任一种各有反例或单独的必要性说明。

[灵感] [短窗](../../experiments/X100/moment/short-window.md)考察同一剩余类的近邻变化；[单谓词](../../experiments/X100/inverse/ONE-PREDICATE.md)把所有输入干扰合到一个算术查询。两种额外猜想分别定价。下一步保留模数的真实来源与同信息对照。

## 补篇 · 一次只留一个分支

沿用 Dirichlet GRH 可先固定约 49% 的低位。若再接[工作引理 D](../../experiments/X100/windows/LIFT.md)，任意整数确定性分解的位时间变成 \(L_N[1/3,O(1)]\)。[实际地址](../../experiments/X100/windows/README.md) · [完全分歧锚](../../experiments/X100/anchor/README.md) · [图谱](surveys/X100-lift.json) · [X104](research-X104.md)。
