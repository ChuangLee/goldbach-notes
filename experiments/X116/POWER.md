# 多项式有几个根，就把相应的频率放在第几组

[B] **推过** 归约、反向例与不同中心的平均。**灵感** 指定中心的算术估计。允许单个坏地址、多条坏进程和短算法能认出的坏种子。以下只在一次表示中分组。分解程序不用计算任何 Fourier 系数。

## 一条关于整数表的估计

令 \(L=\log N,\ z=\log L,\ H=L^{1/3}z^{2/3},\ V=L^{2/3}z^{1/3}\)。沿用 [X100 的固定带](../X100/FACTOR.md)，\(\log B\asymp H\)。对 \(H\le b\le O(V)\) 个二进位，考察一个函数
\[
 f(x)=b_{B,K}(a+q\,\operatorname{bin}(x)),\qquad
 \operatorname{bin}(x)=\sum_{i=0}^{b-1}2^i x_i .
\]
整数参数有 \(O(V)\) 位，\(K>0\)。只在绝对值非零、平方自由、素因子都在 \((\sqrt B,B]\) 且不整除 K 时取 1。可以只取下文真正要估计的区间。

对 \(u\in\mathbb F_2^b\)，用归一化的 \(\widehat f(u)=2^{-b}\sum_x(-1)^{u\cdot x} f(x)\)。把 u 读成二元多项式 \(p_u(T)=\sum_i u_i T^i\) 的系数列。取 \(Q=2^s,\ s=\lceil2\log_2 b\rceil\)。对 \(u\ne0\) 记 \(r(u)=\#\{a\in\mathbb F_Q:p_u(a)=0\}\)，不计重数。写
\[
 c_j=\sum_{\substack{u\ne0\\r(u)=j}}\widehat f(u),\qquad
 \mathcal V(f)=\sum_{j=1}^{b-1}|c_j| .                                \tag{1}
\]
只在组间取绝对值，没有根的一组免费。

**工作引理 R。** 对这些 f 有 \(\mathcal V(f)\le e^{O(H)}\)。

**推过。** 假定 R，直接采用 Dirichlet GRH 和 X100 的数域筛输入，则所有整数的完整分解都有统一的经典确定性 \(e^{O(H)}\) 位时间算法。若只得 \(\log(1+\mathcal V)\le W\)，时间为 \(e^{O(H+W)}\)，取覆盖各递归规模的上包络。

## 如何使用

用 [Alon–Goldreich–Håstad–Peralta 幂构造，§5，构造 3 与命题 3](https://johanhastad.se/almostindep.pdf#page=10)。按确定基表示 \(\mathbb F_Q\)。遍历 \(a,y\in\mathbb F_Q\)，取
\[
                  g(a,y)_i=\langle a^i,y\rangle_{\mathbb F_2},
                    \quad 0\le i<b .
\]
约定 \(0^0=1\)。每一非平凡频率在表上的均值为 \(r(u)/Q\)，先对 y 求和即得。故取 t 份独立表的逐位异或，精确误差是
\[
 \mathbb E f(g_1\oplus\cdots\oplus g_t)-\mathbb E f(U_b)
       =\sum_{j=1}^{b-1}c_j(j/Q)^t,\qquad
 |\text{误差}|\le b^{-t}\mathcal V(f).                            \tag{2}
\]
取 \(t=\lceil(W+C H)/\log b\rceil\)，\(C\) 固定且足够大。表有 \(Q^{2t}=\exp(O(W+H))\) 个带重数的地址。连同构造有限域、试除给出的素数带、取精确有理均值，位时间同阶。可计算的上界未知时从小到大尝试 t，最后仍可扫描。所有输出都走原来验阶与验因子步骤。

对任意连续地址区间，按长度的二进展开拆成至多 \(O(V)\) 段，把起点并入 a，各段按长度加权。少于 H 位时直接扫描。于是能到任意 \(e^{-CH}\) 的加法精度。沿 [X100 平行四边形内格与逐层压缩](../X100/moment/short-window.md#4内格只付一次轴长)在**原盒**上做。根同余、同场双标记及两场之间的积只用这些一元均值。误差付给 \(e^{O(H)}\) 个系数和每层的消元。分裂沿 [C4](../X100/FACTOR.md)。无须得到满足 R 的证明才能执行候选程序。

## 同一个条件的另外两种用法

* 对每个输入与目标，只取一个布尔表 f，指示原始四坐标的 [TryPair 在时限内给出验证通过的正偶阶倍数](../X100/FACTOR.md)。此时 b 是总随机位数 \(O(V)\)，均值 \(1-o(1)\)。若只对这个 f 有 (1) 的 \(e^{O(H)}\) 界，则按 (2) 枚举，至少一个通过。也可用原非负得分本身，对它不要求布尔值。
* 对 [Cogentic 随机分解稿](https://github.com/google-research/google-research/blob/master/cogentic_research_papers/integer_factorization/README.md#L3-L24) 设定时钟 \(b=\lceil\exp(107H)\rceil\)，取可计算等价包络，令 f 指示在 b 步内产出正确完整分解，未读位忽略。原期望界与 Markov 给 \(\mathbb E f=1-o(1)\)。**若仅这个特定程序的 \(\mathcal V(f)\) 至多是 b 的固定次幂，则取常数份幂表就够。** 这一路直接接随机分解稿，保留该稿自己的数学输入。此处 b 比第一条长得多，两种 R 分开看。

## 条件的价钱

把 f 的中心挪至 h，得到 \(f_h(x)=f(h\oplus x)\)。不同频率的符号在 h 上正交。于是
\[
 \mathbb E_h\sum_j|c_j(f_h)|^2\le\operatorname{Var} f,\qquad
 \mathbb E_h \mathcal V(f_h)^2\le b\operatorname{Var} f .
\]
这甚至允许保留任何一张给定的真整数表。可同时给每个目标的 \(e^{O(H)}\) 个固定测试求一个好中心。固定零中心的算术规律独立列为 R。中心和表若同时平移，不能拿这个平均证明 R。

当 f 只读 r 个独立二元线性观测，或是这类表的线性组合且系数绝对和为 D，\(\mathcal V(f)\le D2^{r/2}\)（各项模至多 1），因为单项谱支撑至多 \(2^r\)。还有一类大谱表同样可过。在偶数 b 上取
\(f(x)=(1+(-1)^{x_0x_1+\cdots+x_{b-2}x_{b-1}})/2\)。
任何平移的普通 Fourier 绝对和都至少 \(2^{b/2-1}\)。上式说明至少一半中心的分组和至多 \(\sqrt b\)。区分两种估计有实际量级差别。

**推过，受限反向。** 一份字 \(g(a,y)\) 满足阶至多 s 的二元线性递推，特征多项式可取 a 的最小多项式。t 份异或的递推取乘积即可。对 \(r=\lfloor b/4\rfloor\)，令 f 接受所有线性递推阶大于 r 的串。用线性方程判定，见[线性复杂度背景](https://www.math.ias.edu/~goresky/pdf/algebraic0.pdf#page=294)。每个至多 r 阶的串可用 r 个初始位与 r 个系数写出（补到 r 阶），故 \(\mathbb E f\ge1-2^{-b/2}\)。若 \(t=\lfloor r/s\rfloor\)，表上 f 恒为零。由 (2) 反推
\[
                   \mathcal V(f)\ge(1-2^{-b/2})b^t
                              =\exp(\Omega(b)).
\]
所以极高的真成功率和多项式时间验证都不足以保证 R。只依赖外部成功率的去随机化会遇到这一实质障碍。即使验算器额外拒绝一个随机概率极小的模式，也可能完全改变短表上的表现。

## 和现成工具的关系

若 G 是把全部幂表当列的矩阵，\(\widehat{f(G\,\cdot\,)}\) 的非零谱位于 \(G^\top u\)，其二进权重是 \((Q^2-Qr(u))/2\)。因此 (1) 就是把这个提升表按 Fourier 次数分层，在**一个给定点**取各层的代数和，再跨层取绝对值。分层量已有[硬币问题](https://arxiv.org/pdf/1906.03743)与[按任一层构造分数伪随机生成器](https://arxiv.org/pdf/2008.01316#page=4)等前例。这里用的是幂表将同根数强制投到同层的等式，针对单个原始算术表，无须对所有变量限制封闭。R 本身需要新的算术信息。
