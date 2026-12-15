# 逐中心量词与条件上的完整独立

## 公开陈述

[推过] X57 在一个任意固定的正长度内窗，对每个充分大偶数 $N$，要求正比例的奇数 $n$ 使 $n,N-n$ 都有超过 $N^{.761}$ 的素因子。SINGLE、BEYOND 只用给定的短集合分离、Bettin–Chandee 的三线性界及 Lichtman 的双线性估计。下列结论在量词上须分开。

* [Pouly，Reflected Liouville correlations and joint smoothness laws](https://hexagonmath.org/pdf/2611.01210v1#page=3)，定理 1.2 和第 54 页推论 8.7 的门槛仅在 $[0,1/4]$。这两个结论均以标记估计为前提。第 55–56 页列出解析依赖，并将第 6–7 节列为候选证明。级别更高的是它的第 36–37 页抽象命题 7.1。下节证明，在该命题及其组素数输入成立时，直接选新的协变源即可推出 X57 的大因子阈值，甚至给出整个联合分布。
* [Howe、Huffman、Kohlmeyer、Kruer](https://hexagonmath.org/pdf/2611.00787v1#page=59) 的命题 8.5 在粗中心上用一个加权主项取得两端光滑的存在性。第 2 页引理 2.2 将此转回任意中心。主项中保留了每个组都有素因子的限制，源为固定光滑指标，中心先要求 $N^\varepsilon$-粗。文中第 3 页定理 3.2 引用所有 Dirichlet 特征的 $7/8$ 无零半平面。所读结论没有给 X57 的大因子正比例。
* [Jain，Sums of Integers with Small Prime Factors](https://arxiv.org/pdf/2611.21136#page=1) 的主目标是光滑分拆，两端均给素因子上界。[Taylor 的固定奇次数命题](https://hexagonmath.org/pdf/2612.00982v1#page=1) 条件性给出 $N=p+m$，$\Omega(m)=27$，一次存在性及范围与这里不同。
* [相邻数联合 Dickman 的资料页](https://erdosproblems.ai/wiki/library/arithmetic_functions/openai_2026_joint_dickman_law_consecutive_integers) 把其量词列为 $n,n+1$。只查了资料页，原文入口本次未能打开。固定移位无法直接替代 $N-n$。SINGLE 第一段另核对 Fouvry–Radziwiłł、Pascadi 对大余数的适用范围。检索的题名和摘要、逐条原文阅读范围见 sources.json。

## 从候选命题 7.1 推出整个联合形状律

[推过，条件] 以下只假设 [Pouly 第 36–37 页候选命题 7.1](https://hexagonmath.org/pdf/2611.01210v1#page=36) 对文中第 2–3 节的每个规则染色及允许的中心 $T$ 成立，包含 (7.1) 所需的素数估计。其量词允许实协变源 $F$ 随总尺度改变，要求一致有界，对每个 $Q$-光滑 $d$ 满足 $F(dn)=F(n)$，并满足 (7.3) 的单变量消去。文中命题 2.2 限定三种源，本节直接使用较广的命题 7.1。

令 $L=\log N$，$\ell=\log L$，$Q=\exp(L^{.49})$，$B=\exp(L^{.26})$，$D_Q=\prod_{p\le Q}(1-1/p)$。写 $n=n^\flat n^\sharp$，第一因子是全部 $Q$-光滑部分。固定 $k$ 个对数区间 $I_j\subset[\delta,1]$，$\delta>0$。取
$$
 A(n)=\sum_{p_1,\ldots,p_k\mid n}^{\ne}\prod_j 1_{I_j}(\log p_j/L),
 \qquad g=*_{j=1}^k (1_{I_j}(t)/t),
$$
前面选择有序且不同的素数，后面是实线上的加法卷积。对超大输入把 $A$ 截顶在 $(3/\delta)^k$，在 $n\le e^{2L}$ 不起作用。$g$ 有界且有界变差，支撑在 $[k\delta,k]$。定义
$$
 M(x)=\frac1{D_Q L}
 \sum_{r\ge1,\ P^-(r)>Q}\frac1r\,
    g\left(\frac{\log(x/r)}L\right)
 \quad(e^{L/2}\le x\le e^{2L}),
 \qquad F(n)=A(n)-M(n^\sharp).
$$
范围外 $M=0$。取 $P^-(1)=\infty$。因 $Q<N^\delta$，协变性精确成立。以下所有常数可依赖固定区间。

用 [Pouly 引理 5.1 和式 (5.4)](https://hexagonmath.org/pdf/2611.01210v1#page=16)。在 $1\le t\le e^{2L}$ 上有粗数调和和
$$
 \sum_{r\le t,\ P^-(r)>Q}1/r=D_Q\log t+O(L^{.49}\ell^2).
$$
分部求和得
$$
 M(x)=\int_0^{\log x/L}g(z)dz+O(L^{-.02}\ell^2).                       \tag{10}
$$
$M$ 一致有界，其总变差也由 $\operatorname{Var}(g)$ 乘归一化的粗数调和和控制。

核对 (7.3)。固定任意 $A_0,B_0,C$，$e^{3L/4}\le Z\le e^{5L/4}$，取 $|c|\le L^{B_0}$，$w$ 支撑在 $[Z/C,CZ]$，上界与总变差之和至多 $L^{B_0}$。先按 $d=n^\flat$ 分解。$d>\exp(L^{.49}\ell^2)$ 部分由引理 5.1 可省任意对数幂。每个其余 $d$，令 $w_d(x)=w(dx)$。在粗数上展开 $A$，写 $n/d=rp_1\cdots p_k$。允许重复素数只增 $O((Z/d)L^{O(1)}N^{-\delta})$，由 $\sum_{p\ge N^\delta}p^{-2}$ 得出。依次用素数定理把每个 $p_j$ 换成 $dt/\log t$，固定其余变量时以分部求和控制，误差合计 $O_J((Z/d)L^{-J})$，$J$ 任意固定。每次替换后的另外几个素因子只需素数倒数和，$r$ 最多另付一份 $O(L)$。令 $t_j=e^{L z_j}$，再令 $x=r e^{L\sum z_j}$，主项正好为
$$
 D_Q\int w_d(x) M(x)\,dx.
$$
$Z/d$ 大于固定正幂，粗数计数的任意对数幂精度和 $M$ 有界变差可把这个积分重新换成 $\sum_{P^-(r)>Q}w_d(r)M(r)$。故
$$
 \sum_n F(n)c(n^\flat)w(n)\ll_{A_0,B_0,C} Z L^{-A_0}.
$$
这就是 (7.3)。这里 $k=1$ 的核同样有界变差，端点按半开区间处理。

命题 7.1 取 $A=1$ 即给 (2.11) 的形式。使用 [命题 3.4 的染色去权](https://hexagonmath.org/pdf/2611.01210v1#page=11) 与 [命题 4.2 的公因子分层](https://hexagonmath.org/pdf/2611.01210v1#page=14)。去权只要求源函数一致有界、与染色无关。分层 $n=du,N=dT$ 时忽略 $d>\exp(L^{.20})$，其余 $F(du)=F(u)$。目标观测 $Y_{\rm tgt}$ 保留所有组外素因子，故任意固定截断形状函数 $G(\pi_{N-n})$ 都可读出。额外的奇数限制由 $B$ 以下的因子读出。对剩余普通整数，$n^\flat\le\exp(L^{.49}\ell^2)$ 且 $n\asymp N$ 时，(10) 使中心一致趋向 $\int_0^1g$，即 PROJECT 的单端阶乘矩。故两边所有固定截断的混合阶乘矩均分离。由截断后点数有界以及边际，得整个联合律为两份独立的 $\mathrm{PD}(1)$。

特别地，每个固定 $\alpha,\beta\in(1/2,1)$、固定内窗 $I$，用 $k=1$ 就有
$$
 \#\{n\text{ 奇}: n/N\in I,\ P^+(n)>N^\alpha,\ P^+(N-n)>N^\beta\}
 =\tfrac12 |I|(\log\alpha)(\log\beta)N+o(N)
$$
对每个趋于无穷的偶整数成立。这里用的是固定正幂分割。目标为素数时，原标记权在没有组内因子的地址恰为零，去权的普通密度误差也不足以读素数层。
