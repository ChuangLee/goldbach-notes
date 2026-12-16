# X104 · 让一个未知素因子上的运算自行熄灭

[B] 2026-12-16。中观取舍。先用狄利克雷 GRH 等上游结果。后续可以直接读取[路线表](paths.json)。

## 一　给分解换一个目标

[推过] 设输入为奇合数 \(N\)。试除小素数，素数与素数幂单独处理。挑一个小负基本判别式 \(\Delta<-4\)，让 \(N\) 的两个不同素因子中，\(p\) 在相应二次域中惰性，\(q\) 分裂。两者都未知。狄利克雷 GRH 下，对两二次特征之积用[陪集最小素数界](https://www.math.ksu.edu/about/personal/xiannan/papers/QuaResL1ver2Sound.pdf#page=3)（模 \(6pq\)，指数 2），枚举 \(|\Delta|\ll\log^2 N\) 即可。可从负素数取基本判别式，调整模 4 时乘的 4 不改符号。构造[希尔伯特类多项式](https://arxiv.org/abs/0903.2785)，在模 \(N\) 添一个形式根 \(j\)，取这个 \(j\) 的复乘曲线 \(y^2=f(x)=x^3+Ax+B\)。

[Deuring 约化](https://iacr.org/archive/eurocrypt2020/12105411/12105411.pdf#page=21)把两个符号变成两种运算。用曲线的不变导子
\[
 \partial x=2y,\qquad \partial y=f'(x).
\]
在 \(p\) 侧，\(\partial^p=0\)。在 \(q\) 侧，\(\partial^q=h_q\partial\)，其中 [Hasse 不变量](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/7398F4C0CFA138C6C5CAA4C16ABD2415/S0010437X22007308a.pdf/the-spectral-p-adic-jacquet-langlands-correspondence-and-a-question-of-serre.pdf#page=19) \(h_q\ne0\)。这和 [A 的 R38](../R38/RESULTS.md) 从 RH 材料读出的导子规律汇合。**直接用公开的 \(N\) 作步数。走过临界点后，一边始终为零，另一边在非零倍数意义下循环。**

### 只需一个余数

写 \(\partial^N x=2yP_N(x)\)。要求的是一次 \(P_N(a)\bmod N\)，其中 \(a\) 为随机整数。在 \(p\) 侧整式为零。在 \(q\) 侧，步数 \(N\) 折回奇数 \(r=1+((N-1)\bmod(q-1))\)，只差非零倍数。由原点的极阶，\(\partial^r x\) 的首项系数为带符号的 \((r+1)!\)，而 \(r\le q-2\)。故 \(P_r\) 次数 \((r-1)/2<q/2\)，随机代入至少一半机会存活。这个判断也适用于 \(N\) 有重素因子的情形。

曲线在类多项式的商环里统一写出。先以 \(H_\Delta(0)H_\Delta(1728)\) 与 \(N\) 做 gcd，分裂侧的普通约化保留极大整环，故对见证 \(\Delta\) 不会在该侧碰到这两个特殊值。若有坏分母就直接分裂。取 \(P_N(a)\) 的 \(\deg H_\Delta\) 次幂消掉重根产生的幂零元，再用全部坐标与 \(N\) 做共同 gcd。算到此余数所需的代价，就是这条路线主要的未知量。

## 二　同一差异的三个入口

| 入口 | 怎么让一边消失 | 还要付的代价 |
|---|---|---|
| [形式群](ENTRY.md) | 倍点映射的首项在 \(p^2\) 和 \(q\) 尺度分开，适用于平衡半素数 | 读很长的初始零段 |
| [不变微分](direct/DECISION.md) | Cartier 在超奇异侧杀掉全部指定次数 | 取一个代数级数的远项 |
| 不变导子 | 任意足够长的迭代都保留局部差异 | 只在一个点上检测长迭代 |

[推过] 第二行可统一写成固定次数的代数函数。取 \(x=t^{-2},\ t=T/(1-uT)\)，记
\[
 C_N(u)=[T^{N-1}]\frac{1-uT}
 {\sqrt{(1-uT)^6+A T^4(1-uT)^2+B T^6}}.
\]
由 [Cartier 公式](https://cs.uwaterloo.ca/~eschost/publications/cartier.pdf)，对 \(\ell\mid N\) 在剩余域有 \(C_N=h_\ell C_{N/\ell}^{\,\ell}\)。在普通侧剥完 \(\ell\) 后，剩余次数参数 \(m\) 的首项是 \(m u^{m-1}\)，非零。取一个小扩张中的随机 \(u\) 可避免整条多项式在小域上同为零。第一行需要位置，第二行需要一次特定取样，第三行允许任意充分晚的时刻。

## 三　决定方向的对照

* [推过] [固定双数域的短乘积](inverse/CLOSURE.md)给出共同高度、列数和模数间的制约。再接通常的余范数光滑性估计，就会出现 \((\log T)^3\gtrsim\log N\)。固定场和共同高度的假设很关键。[跨场下送](prior/direction.md)也可能原样保留范数。保留[局部能同时提升、全图无法提升的三元关系](inverse/CLOSURE.md)作为另一条越界猜想。
* [推过] 最便宜的对照是 \(\prod_{i=1}^N(i^2-\Delta)\bmod N\)。它在分裂侧归零，惰性侧是单位。连普通二项式都能编码分解，[Dutta 等](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.CCC.2021.25)已研究相关电路问题。把答案写成一个系数本身没有速度收益。
* [灵感] 优先寻找能一次跨过许多步、保留局部消失信息的运算。只追能用 \(\log N\) 描述而又能求出模 \(N\) 坐标的量。若一个提议需要先知道 \(p\)、读全段或只返回全局真假，就回到上一层换对象。当前得到的是两种分解归约，尚未从它们推出新的时间主幂。
