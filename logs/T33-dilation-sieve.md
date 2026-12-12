固定 \(w\) 的伸缩协方差有闭式。\(D_w\) 是有界的 \(P\) 周期函数，在偶类上均值为零，题定的 \(C_w(k)\) 和 \(V_w\) 都存在。**整周期闭式与 L18 短窗高通的数值明显不同；把公式用于 L18 的实际窗口，全部 23 个已报条目都复现到三位小数。** [结论笔记](/root/ai-workspace/article/goldbach/notes/49-dilation-covariance.md) · [实验与复现](/root/ai-workspace/article/goldbach/experiments/T33-dilation-sieve/RESULTS.md)

### 固定 \(w\) 的闭式

`[猜想]`（完整证明草稿，待独立审稿）令 \(Q=P/2\)，求和遍历所有 \(d\mid Q\) 上的本原奇 Dirichlet 特征 \(\chi\)，在非单位上取 \(\chi=0\)。对奇素数置
\[
t_p=\frac{p^2-3p+3}{p(p-1)},\qquad u_p=\frac{p-1}{p}.
\]
定义
\[
S_\chi=\sum_{1\le a<d}(a/d-1/2)\overline{\chi(a)},\qquad
T_\chi=4|S_\chi|^2
 \prod_{p\mid d}\frac1{p(p-1)}
 \prod_{p\mid Q/d}t_p
 \prod_{p\mid P/d}|1-\chi(p)|^2 .
\]
令 \(g=(k,Q)\)。原始 \(D_w\) 的三个二阶矩为
\[
\begin{aligned}
V_w&=\sum_\chi T_\chi,\\
C_w(k)&=\left(\prod_{p\mid g}\frac{u_p}{t_p}\right)
                 \sum_\chi T_\chi\Re\chi(k),\\
W_w(k)&=\left(\prod_{p\mid g}\frac1{t_p}\right)
                 \sum_{\chi:\,(d,k)=1}T_\chi .
\end{aligned}
\]
其中 \(W_w(k)\) 是同一批偶数上 \(D_w(kN)\) 的方差，故 \(f_w(k)=C_w(k)/\sqrt{V_wW_w(k)}\)，限两方差非零。容斥给出两个端点锯齿，单位群的特征正交消去交叉项，伸缩留下乘子 \(\chi(k)\)。式 (14) 还给出了只含除数和经典 Dedekind 和的有理闭式。[完整证明](/root/ai-workspace/article/goldbach/proofs/T33-dilation-covariance.md)

### \(w=100\) 逐项核对

`[数值证据]` \(m(N)=M(N)/N\)。整周期两列由闭式数值积分得到，一倍标准误约为 \(0.0016\)–\(0.0022\)。A、B 分别是 \([4,8]\times10^5\)、\([8,12]\times10^5\)。末两列列出 L18 读数，独立的整数生成函数计算在每一格均得到相同的千分位。B 窗的 \(15N\) 超出原数据上界。

| \(k\) | 整周期 \(D\) | 整周期 \(D/\sqrt m\) | L18 A | L18 B |
|---:|---:|---:|---:|---:|
| 2 | −0.2507 | −0.2506 | −0.156 | −0.155 |
| 3 | −0.2460 | −0.2348 | −0.168 | −0.164 |
| 5 | −0.3054 | −0.3024 | −0.219 | −0.212 |
| 7 | −0.3314 | −0.3297 | −0.205 | −0.196 |
| 11 | −0.3575 | −0.3574 | −0.182 | −0.193 |
| 13 | −0.3650 | −0.3646 | −0.193 | −0.195 |
| 4 | −0.1232 | −0.1234 | −0.095 | −0.102 |
| 8 | −0.0628 | −0.0625 | −0.029 | −0.030 |
| 9 | −0.0757 | −0.0722 | −0.054 | −0.053 |
| 6 | +0.0601 | +0.0575 | +0.029 | +0.049 |
| 10 | +0.0767 | +0.0757 | +0.004 | +0.005 |
| 15 | +0.0744 | +0.0702 | +0.061 | — |

**差异在高通前已经出现。** \(V_{100}\) 的积分值为 \((3.136\pm0.010)\times10^9\)。仅用一、两个素模的投影，有理算术就给出整周期均方根严格大于 \(2254\)，而 A、B 窗内最大的 \(|D|\) 分别不到 \(470,734\)。高通又给频率 \(j\) 乘上 \(1-\cos(2\pi jH/P)\)，其相关涉及九个错位交叉矩。只将 \(H=30030\) 加倍，A 窗 \(k=5\) 的放大读数就从 \(-0.2186\) 变为 \(-0.1940\)。因此 \(1.5\) 不能通用地还原原始相关。L18 另删去粗糙数 \(1\)，对表内读数的影响至多 \(0.00056\)。[窗口与高通证明](/root/ai-workspace/article/goldbach/proofs/T33-windows-and-shifts.md)

小周期核对中，\(w=7,11\) 的有理闭式与整数穷举给出**完全相同**的 \(V,C,W\)，特征闭式的全部非退化相关与穷举相差至多 \(4.45\times10^{-16}\)。[核对代码](/root/ai-workspace/article/goldbach/experiments/T33-dilation-sieve/verify.py)

### 三个问题

1. **符号、幂和分层。** `[已证伪]` \(f_7(5)=+0.22848\) 排除了普遍负号，\(w=100\) 的负值及较大素数处趋平与单相位权 \(|1-z|^2/|1-z/p|^2\) 的负第一 Fourier 系数相容，而闭式对 \(p^j,pq\) 分别取 \(\Re(\chi(p)^j),\Re(\chi(p)\chi(q))\)，并给出整周期两层同号、\(p\mid N\) 层绝对值至少一样大，例如 \(p=3\) 为 \(-0.337\) 对 \(-0.194\)。
2. **随机平移。** `[已证伪]` 原点只通过同余对 \(a\equiv0\pmod d,\ a\equiv N\pmod e\) 进入，改成 \(c,N-c\) 会移动端点与伸缩相位，但 \(w=3,k=2\) 的两种非零平移都恰给 Pearson \(+1\)，对它们取期望仍是 \(+1\)。
3. **增长筛深与素数。** `[猜想]` 取 \(Y=P(w)\to\infty\) 时，相位模型预测 \(f(2)\to-1/4\)、奇素数 \(f(p)\to-(1-1/p)^2\sqrt{p/[2(3p-4)]}\)，而在 \(N\in[Y,2Y]\) 上统一取平方根筛深、共用中心与尺度且滤后方差非退化时，粗糙数与素数的相关之差趋零，因此短窗素数读数约 \(-0.1\) 与后一种比较相容。[增长筛深的量词与均方界](/root/ai-workspace/article/goldbach/proofs/T33-windows-and-shifts.md:60)

**文献结论。** `[已知定理+出处]` Salazar 已研究同一个受限互素表示计数，命题 4.4 给出仿射周期性，定理 4.7 给出一条只剩模 3 特征的子列。Louboutin–Munsch 已给出扭曲 \(L(1,\chi)\) 二阶矩与 Dedekind 和的联系。Halupczok 的结果是受限 Goldbach 误差的均方上界，Montgomery–Soundararajan 研究短区间素数中心矩。以上均读到原文。本次检索未找到这里对**全部导子的筛权、\(N\mapsto kN\) 交叉矩及分层排序**的等价陈述。[Salazar](https://arxiv.org/pdf/2609.22305) · [Louboutin–Munsch §3.3](https://arxiv.org/pdf/2205.01024) · [Halupczok 定理 5](https://arxiv.org/pdf/1212.4406) · [Montgomery–Soundararajan](https://arxiv.org/pdf/math/0409258)