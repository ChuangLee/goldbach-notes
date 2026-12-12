# T19 · 逐点二元 CK 给出的 Ω 阶梯高度

**在 Dirichlet GRH 下，每个预先指定的常数 $A>0$ 都可取 $K_A(N)=\lfloor A\log\log N\rfloor$。** 见证可取 $N=p+u$，其中 $p$ 是素数，$\Omega(u)=1+k\lceil(\log\log N)/k\rceil$。对解析起点作对角化，还得到一个 $K(N)/\log\log N\to\infty$ 的阶梯函数。逐点 CK 的**混合**版本在素数端作 Vaughan 分拆，在补数端用 $z^{\Omega}$ 抽标记，并保留 I 型的正主项。直接将两端的 $\lambda$ 都换成复相位，在第二步已出现新长变量。本轮没有得出全体有序表示的 $N/k^2$ 渐近式。[高度及起点](../proofs/T19-height.md) · [混合 CK 一致估计的原声明](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/KcOmegaTargetModmV2/TypeIIZ.lean#L1225-L1238)

记 $C_k(N)$ 为正整数有序表示 $a+b=N$ 中两端的 $\Omega$ 均同余于 $1\bmod k$ 的个数，$R_k(N)$ 表示 $C_k(N)>0$。~~所有新推导均为 [猜想]（待独立审稿）~~ **R6 审稿后（2026-12-11）**：固定 $A$ 的精确层见证、$K(N)/\log\log N\to\infty$（无速率）及八份 proofs/T19-*.md 的主命题升级为 `[本工程已证]`，条件 Dirichlet GRH，[依赖预印本: 逐点二元 CK] [依赖预印本: K3 复权混合 CK]；外部源码只作静态审读、未编译。**仍是 [猜想]/未证**：两端非平凡复相位的逐点抵消、$C_4(N)\sim N/16$、动模数 $C_k\sim N/k^2$、每个偶目标的成对密度平方律、任何指定增长率的 $K(N)$。详见 codex-tasks/R6-report.md 末两节。

| 范围 | 结论 | 依据与状态 |
|---|---|---|
| 纯相位终定理 | $k=2$ 的有序计数 $(N-1)/4+o(N)$ | GRH，[依赖预印本: 逐点二元 CK]，原 $\lambda\lambda$ 界与单和。Mangerel 1.2 另给 GRH 下充分大偶数的 $R_2$，1.3 的四模式有光滑例外，均只涉及二色。[工程 §1](06-corradi-katai-transfer.md) · [Mangerel 原文](../refs/mangerel-2412.17199.txt#L80) |
| 每个固定 $k$，包括 3、4 | $\#\{p<N:\Omega(N-p)\equiv1\bmod k\}\sim\pi(N)/k$，逐 $N$ | GRH，[依赖预印本: K3 复权混合 CK] [依赖预印本: 逐点二元 CK]。这是现成的固定模数声明，取正性即给 $R_k$。另可由已审读的 K3 固定层取 $j=1+k\lceil7/k\rceil\ge8$，如 $k=4$ 取 $j=9$。[固定模数声明](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/KcOmegaTargetModmV2.lean#L693-L708) · [固定层的工程核查](../codex-tasks/R4-report.md#L83) |
| $k\le A\log\log N,\ Q(\max(2,A))<3$ | 稀疏典型层有带主项的估计，$R_k(N)$ 同时成立 | GRH，同上两项依赖。由原 $N/\log^3 N$ 声明直接推得，推导写全，草稿。可取 $A=4$。 |
| 任意固定 $A$，以及末尾的统一 $K$ | 同时成立 $R_k(N)$ | GRH，同上两项依赖。重新组装公开的自由指数不等式，证明写全，草稿。外部终定理没有直接宣称这个范围。 |
| 两端复相位的完整逐点消去。指定 $k=\lfloor(\log\log N)\log\log\log N\rfloor$ 的全偶数下界 | 尚缺估计 | 猜想。末尾列出该指定增长率下的误差缺口。 |

## 1　$k=4$ 的逐步核对

写 $F_z(n)=z^{\Omega(n)}$，非平凡相位 $z,w\in\{i,-1,-i\}$，$G_{z,w}(N)=\sum_{a+b=N}F_z(a)F_w(b)$。以下 $r$ 专指标记数，$k$ 专指颜色模数。原证明除①–④外，还须使用 §2⑤ 的优、劣弧预算。[原 CK 各步](06-corradi-katai-transfer.md)

**① 掩码和例外。** $1=T(b)+T(a)E(b)+E(a)E(b)$ 仍为逐对恒等式。交换端点也要交换权。两侧都命中不足 $3r$ 个不同带时，Brun 筛按两个禁余类计数，原 $O_{\varepsilon,r}(N(\log N)^{-1+\varepsilon})$ 界照用，因为 $|F_zF_w|=1$。这里可移用的是基数部分。原文对于前两块任意对数幂的符号估计另有②–⑤的假设。[依赖预印本: 逐点二元 CK]

**② 公因子、平方自由部分和第一断点。** 取 $d=(a,N),h=N/d$，提出 $(zw)^{\Omega(d)}$。原带均不含 $p\mid N$，这一相位不改变命中。光滑部分过大和粗素数平方的绝对值误差可以搬运。在任何粗素数 $p$ 上，$F_i(p)=i$ 已违反这一步用的“粗糙平方自由数上等于 $\mu$”。精确修正为 $F_z=\lambda F_{-z}$。乘进粗糙 Vaughan 式后，$\mu(d_1)\mu(d_2)$ 及原来无权的长变量分别取得自己的 $F_{-z}$ 因子。对 $q=s d_1d_2$，新的 I 型行含

$$
\sum_{m\in I}\mathbf1_{\rm coprime,rough}(m)\,F_{-z}(m)\,
       \mathbf1_{J,\rm avoid}(h-qm) F_w(h-qm).
$$

对 $(i,i),(i,-i)$，任何方向都出现非恒定的长变量。对 $(i,-1)$，分解 $\lambda$ 的方向长变量为一，但反射侧 $F_i$ 有主项。分解 $F_i$ 的方向仍有新长变量。典型掩码只保证某一端命中。劣弧的粗数支撑和系数模长可以保留，优弧中指定的粗 Möbius 系数则也随分解端扭转。[代换、系数及原接口](../proofs/T19-extraction.md)

**③ 应替换的一维输入。** Euler 积为 $L(s,\chi)^z H_z(s,\chi)$，辅助积在 $\Re s>1/2$ 正则。对非主特征，在 Dirichlet GRH 下取从右半平面延拓的解析对数。两圆上的 Borel–Carathéodory 与三圆估计给 $|\log L(\sigma+it,\chi^*)|\ll(1+\log(q(2+|t|)))^\theta,\ \theta<1,\ 3/4\le\sigma\le2$。Perron 遂给非主特征的 $x^{3/4+\eta}[qb(2+|t|)]^\eta$ 界，包括互素限制。主特征处必须保留分支积分或相应的单位类均值。真实 $F_i$ 在 $q=b=1,t=0$ 的和为 $c_i x(\log x)^{i-1}+O(x/\log^2 x)$，$c_i\ne0$。模长 $\sim |c_i|x/\log x$ 逐点反驳旧的全特征幂次界，亦反驳任意高对数幂的无主项替换。这是原解析接口内的反例，无须假造乘性函数。无权长变量时，复权混合 CK 有“粗进展和减主特征”的替代式。它允许单调的长变量测试。②的 $F_{-z}(m)$ 不在该接口中。优弧还需要相应的扭转粗和与带符号特征均方，单个非主特征界不能代付。[扭转界、非零常数、区间反例](../proofs/T19-character-sums.md) · [混合版进展式](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/KcOmegaTargetModmV2/TypeICharZ.lean#L756-L783)

**④ 复数 Cauchy–Schwarz 与 Ramaré。** 每个活跃带抽一个素数，积 $a_0$ 有 $\Omega(a_0)=r$，故抽出后的权为 $w^rF_w(u)$ 乘余掩码，与所选 $a_0$ 无关。平方后出现 $\alpha_m\overline{\alpha_{m'}}\beta_n\overline{\beta_{n'}}$，常相位乘其共轭等于一。两次碰撞 $h-mn=a_0u,\ h-m'n'=b_0u$ 消去同一个 $u$，仍有 $b_0mn-a_0m'n'=h(b_0-a_0)$。这一步对三类配对均闭合。实际需要的抵消还取决于②③给它的系数和优弧。[抽取证明](../proofs/T19-extraction.md)

**逐项结算主特征。** $S_z(x)=\sum_{n\le x}F_z(n)$，$U_z(h)=\sum_{u<h,(u,h)=1} F_z(u)$。一端平凡的项在 $16C_4(N)$ 中合为 $4\Im S_i(N-1)-2S_{-1}(N-1)$。两端分解到各单位群上的主投影恰为

$$
P_{z,w}(N)=\sum_{\substack{dh=N\\h>1}}
    (zw)^{\Omega(d)}\frac{U_z(h)U_w(h)}{\varphi(h)},\qquad
U_{\pm i}(h)=c_{\pm i}h(\log h)^{\pm i-1}
       \prod_{p\mid h}(1-(\pm i)/p)
       +O\!\left(\frac{h(\log\log(10h))^2}{\log^2 h}\right).
$$

故两端 $z,w=\pm i$ 时 $P_{z,w}\ll N(\log\log(10N))^4/\log^2 N$，有一端为 $-1$ 且两端非平凡时有任意固定对数幂节省。全平凡项精确为 $N-1$。所有这些主投影合给 $(N-1)/16+O(N/\log N)$，不会消去 $N/16$。取 $(i,-i),h=N=2^\nu$，非主特征乘积逐项取模再除以 $\varphi(h)$ 渐近于 $N/2$。纯权的 $C_4(N)\sim N/16$ 仍缺带 $\chi(-1)$ 的抵消。[主投影的首项、余项和 Parseval 障碍](../proofs/T19-principal.md)

## 2　给 $R_4$、固定 $k$ 及动 $k$ 的正见证

第一端为素数的见证已满足 $R_k$ 对该端的要求。混合 CK 在这一端分解真实的 $\Lambda$，于是自由变量是常数权或对数权，粗 Möbius 仍出现在原优弧所需的位置。反射端 $F_z$ 的③主项被算出，④的相位 $z^r$ 保留。对固定 $k=4$，冻结的模数声明直接给 $(1+o(1))\pi(N)/4$ 个这样的素数。性质 $R_4$ 因而有完整的条件推导，即使全体两非平凡项的渐近仍缺失。[依赖预印本: 逐点二元 CK] [依赖预印本: K3 复权混合 CK] [固定 $k$ 的一手声明](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/KcOmegaTargetModmV2.lean#L693-L708)

令 $L=\log N,\ T=\log L,\ W=\lfloor N^{1/40}\rfloor,\ Z=\lfloor e^{L^{63/128}}\rfloor$。K3 在所有 $|z|=1$ 的**同一个起点**后，将粗糙的 $\Lambda(n)z^{\Omega(N-n)}$ 典型和与

$$
\sum_{\substack{1\le u<N-W\\(u,N)=1}}
 \mathfrak S(Nu) I(u) z^{\Omega(u)}
$$

相比较。这里 $I$ 指示所用的典型集，$\mathfrak S(Nu)\ge2C_2>0$。原声明对全典型集给误差 $N/L^3$。新推导对一个指定图式 $I=I_{r(D)}$ 给误差 $N/L^D$，任意 $D\ge1$ 必须先固定。证明文件列出每一个指数如何吸收盒数、开平方及边界误差。取单个 Fourier 系数，或在 $k$ 次单位根上平均，都只付同一个绝对误差。实际比较的是同一目标上的稀疏类与上述局部主项。[混合比较与参数核算](../proofs/T19-mixed-typical.md)

取 $v=k\lceil T/k\rceil$。在指定的 $3r$ 个带各选一个素数，另选 $v-3r$ 个不同的小素因子，最后乘一个大素数。这给出 $(N/4,N/2]$ 中 $\Omega(u)=v+1$ 的单位整数。其模型总质量至少 $c_{A,r} N L^{-Q(v/T)}T^{-C_{A,r}}$，对 $2\le k\le AT$ 一致，且 $1\le v/T\le\max(2,A)$。固定 $D>Q(\max(2,A))$ 即可使投影误差及真素数幂 $O(\sqrt N L^2)$ 都比这个主项小。对素数端带 $\log p$ 的典型稀疏计数由此有相对 $o(1)$ 的渐近，见证的另一端确是合数。被舍去的双例外块无需与这个正子集进行带符号相减。[典型层的逐点计数](../proofs/T19-typical-layer.md) · [抽系数与去素数幂](../proofs/T19-height.md)

对固定 $k$，一个充分起点是 $\max\{Y_A,\lceil e^{e^{k/A}}\rceil\}$，其中 $Y_A$ 仅依赖任意预先给定的 $A>0$。特别地，最小起点满足 $\log\log N_0(k)=o(k)$。本文未数值化 $Y_A$。

## 3　密度启发式和方法的交界

**最低频率。** 固定 $k$ 时非平凡单和的最慢衰减指数是 $1-\cos(2\pi/k)$（$k=2$ 的首系数为零），这个指数随 $k$ 增大约为 $2\pi^2/k^2$。更直接地，令 $\zeta=e^{2\pi i/k}$，有 $0\le1-G_{\zeta,\bar\zeta}(N)/(N-1)\ll T/k^2$。所以在 $k/\sqrt T\to\infty$ 时一个真正的两端非平凡相关已经渐近于 $N$。稀疏投影中的非零频率不能一律删去。[方差与反射证明](../proofs/T19-low-frequency.md)

**单点。** 对计重数的 $\Omega$，$\Omega=\lfloor AT\rfloor+1$ 的相对密度为 $L^{-I(A)+o(1)}$。$0<A\le2$ 时 $I(A)=Q(A)$，$A\ge2$ 时 $I(A)=A\log 2-1$。转折来自 $2$ 的高幂。$A>1$ 时首个合数层实现整个合数部分的指数。$A<1$ 时还可能由更高倍的层主导。若形式上继续平方，连这个算式的上支交点也变为 $3/(2\log2)\approx2.1640$。[单点指数的证明](../proofs/T19-omega-tail.md)

**成对。** $4\mid a,4\mid N-a$ 在 $N\equiv2\bmod4$ 不可能，在 $4\mid N$ 时两者等价。这个依赖能改变密度指数。取 $A=9/4$，有一条偶目标子列的双合数精确层密度指数至多为 $A\log2-2(\sqrt2-1)\approx0.73115$，平方模型预报的指数为 $2I(A)\approx1.11916$。证明先给两个加数同乘 $2^s$，再在其总和的倍数类中计数。对于**所有**充分大偶数，§2 的 $A=4$ 已直接否定“$2.1555\ldots$ 是 CK 存在性天花板”。[成对指数反例](../proofs/T19-omega-tail.md) · [全偶数正见证](../proofs/T19-height.md)

**障碍表 B1–B7。**

| 障碍 | 本次的检验 |
|---|---|
| B1 | 单和首次出现恰一整个 $\log N$ 节省的是四阶相位，最小 $k=4$，其后在 $4\mid k$ 也出现。这个分支项小于 $N/16$。当 $k\ge\lceil\log_2N\rceil-1$ 时，类 1 只含素数，原圆法“缺一个 log”的障碍完整重现。此时 CK 的双例外预算 $N/L^{1-\varepsilon}$ 比通常的未加权二素数尺度 $N/L^2$ 多 $L^{1+\varepsilon}$（有界奇异级数族）。加权的 Parseval 预算是 $N L$。典型混合引理依靠合数端的多个标记，不能产生这个纯素数主项。 |
| B2 | 把素数端换成 $\Lambda^\sharp$。① 掩码和例外基数仍成立，加权误差另付模长。② 假权缺少真实 $\Lambda$ 的 Vaughan 恒等式。③ 匹配的 I 型测试仍通过，不能由此推出指定粗系数的优弧界。④ 补数端若保留 $F_z$，其抽取等式、共轭平方及行列式仍成立，但假权侧不能提供盒界要求的 II 型系数。若在假权自身一侧抽取，也无恒定素数乘子的保证。要求假权支撑点充当素数端并满足类 1 时，每个偶 $k$（包括 2、4）计数恒零，因为其支撑的 $\Omega$ 为偶数。无权 $R_k$ 本身只读取真实整数。 |
| B3 | 只用 Dirichlet GRH 处理非主扭转、混合 I 型和指定的优弧，与固定目标的 CK 劣弧高矩配合。单用 GRH 的一维界再取绝对值会遇到 §1 的 $N/2$ 障碍。 |
| B4 | 若改为 $mn+2=a_0u,\ m'n'+2=b_0u$，只得 $b_0mn-a_0m'n'=2(a_0-b_0)$。原劣弧要求模 $h$ 与区间长度同级（在这里取 $h=N$），用 $h\mid b_0mn-a_0m'n'$ 锁定同一格。固定移位只给模 2，无法调用这一条盒界。 |
| B5–B7 | B5 不以描述长度推导相关。B6 用正整数构造给每个目标的主项下界，数值和独立密度模型均不作前提。B7 的固定起点线性递推未使用，平均来自同一目标的算术标记。 |

[数值证据] 在 $10^6,10^7$，模 4 有序计数分别为 47,120、467,375，对应均匀基准的 0.7539、0.7478 倍。另含两个 $2p$、二幂和多小素因子的目标，列出全部计数与素数端子计数。[42 组结果及复算](../experiments/T19-height/RESULTS.md)

**当前命题。** [猜想]（待独立审稿），条件推导写全。[依赖预印本: 逐点二元 CK] [依赖预印本: K3 复权混合 CK]。$Y_j$ 取 §2 对 $A=j$ 的解析充分起点，$X_0=3,\ X_j=\max(X_{j-1}+1,Y_j,\lceil e^{e^j}\rceil)$。$N\ge X_1$ 时置 $K(N)=\lfloor T\max\{j\in\mathbb N:j\ge1,\ X_j\le N\}\rfloor$，较小 $N$ 置 2。于是

$$
\boxed{\begin{gathered}
\mathrm{GRH}_{\rm Dirichlet}\ \Longrightarrow\
\left(\lim_{N\to\infty}K(N)/\log\log N=+\infty\right)\ \land\\
\Big[\exists N_0\in\mathbb N\quad
\forall N\in 2\mathbb N\cap[N_0,\infty)\quad
\forall k\in\mathbb Z\cap[2,K(N)]\\
\exists p\in\mathbb P\quad\exists u\in\mathbb Z_{\ge1}\quad
\big(p+u=N\ \land\ \Omega(u)=1+k\lceil(\log\log N)/k\rceil\big)\Big].
\end{gathered}}
$$

这给 $R_k(N)$，可取 $N_0=X_1$。完全显式的高度族为对每个**固定** $A>0$ 取 $\lfloor A T\rfloor$，起点允许依赖 $A$。

**当前卡点。** 欲指定更快的高度，例如 $k_*=\lfloor T\log T\rfloor$，缺少随 $N$ 选取有效标记数后，对所有 $2\le k\le k_*$ 都有 $|V[1\bmod k]-M[1\bmod k]|+2\sqrt N L^2<M[1\bmod k]$ 的逐目标比较。左边第二项覆盖真素数幂，方括号表示已投影到对应余类。具体地，典型掩码排除素数层，对 $k=k_*$ 的主项有 $M[1\bmod k]\ll T^{O(1)}(3/2)^{-k}N L^{1/2}=o_D(N/L^D)$ 对每个固定 $D$ 成立。这里用了 $\mathfrak S(Nu)\ll T^{O(1)}$（对 $Nu\le N^2$ 用 Mertens）及 $(3/2)^{\Omega}$ 的单点矩。现有“先固定 $D$，再给 $r(D),X_D$”没有给让误差小于这项质量的指定速率。[固定指数的量词](../proofs/T19-mixed-typical.md) · [单点矩](../proofs/T19-omega-tail.md)
